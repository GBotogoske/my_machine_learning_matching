#include <iostream>
#include <string>
#include <vector>
#include <algorithm>
#include <unordered_map>
#include <set>
#include <cmath>
#include <filesystem>
#include <sstream>
#include <iomanip>
#include <map>

#include "TFile.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TH2F.h"
#include "TCanvas.h"
#include "TSystem.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TPad.h"
#include "TGraph.h"
#include "TLegend.h"
#include "TObject.h"
#include "Rtypes.h"

namespace fs = std::filesystem;

// 1 TPC tick = 512 ns = 0.512 us
// 1 PDS tick = 16 ns
const double TPC_TICK_US = 0.512;
const double TIME_MIN_TICKS_T0 = -6000.0;
const double TIME_MAX_TICKS_T0 =  6000.0;

// Hit colors using the flags file:
//   selected by passes_paint_selection() -> color cycle by track
//   otherwise                           -> pink
const int HIT_COLOR_GOOD_DT = kRed + 1; // used only as reference/legend color
const int HIT_COLOR_BAD_DT  = kPink + 6;

struct TrackKey
{
    int run = 0;
    int event = 0;
    int track = 0;
    int type = 0;

    bool operator==(TrackKey const& o) const
    {
        return run == o.run &&
               event == o.event &&
               track == o.track &&
               type == o.type;
    }
};

struct TrackKeyHash
{
    std::size_t operator()(TrackKey const& k) const noexcept
    {
        std::size_t h = 1469598103934665603ull;

        auto mix = [&](std::size_t x)
        {
            h ^= x + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
        };

        mix((std::size_t)k.run);
        mix((std::size_t)k.event);
        mix((std::size_t)k.track);
        mix((std::size_t)k.type);

        return h;
    }
};

struct EventKey
{
    int run = 0;
    int event = 0;

    bool operator==(EventKey const& o) const
    {
        return run == o.run && event == o.event;
    }

    bool operator<(EventKey const& o) const
    {
        if (run != o.run) return run < o.run;
        return event < o.event;
    }
};

struct EventKeyHash
{
    std::size_t operator()(EventKey const& k) const noexcept
    {
        std::size_t h = 1469598103934665603ull;

        auto mix = [&](std::size_t x)
        {
            h ^= x + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
        };

        mix((std::size_t)k.run);
        mix((std::size_t)k.event);

        return h;
    }
};

using EntryIndex = std::unordered_map<EventKey, std::vector<Long64_t>, EventKeyHash>;

struct TrackHits
{
    double length = 0.0;
    double minHitTime = 1e30;

    std::vector<float> x[8][3]; // wire
    std::vector<float> y[8][3]; // tick
};

struct FlagInfo
{
    bool found = false;

    int flashID = -1;
    double deltat = 1e30;
    double scoreData = -1e30;

    // Information read from the flags/treeTML tree.
    // Used in the legend for selected tracks/slices.
    double energy = 1e30;
    double charge = 1e30;
    double light  = 1e30;
    double vis    = 1e30;

    // Geometry cuts read from flags/treeTML.
    double zmax = 1e30;
    double zmin = 1e30;
    double ymax = 1e30;
    double ymin = 1e30;
};

struct BeamInfo
{
    bool found = false;
    bool has_beam_product = false;

    int n_beam_events = 0;
    int timing_trigger = -999;

    double tof = -999.0;
    int tof_chan = -999;

    int n_multiple_tofs = 0;
    std::vector<double> multiple_tofs;

    int n_multiple_tof_chans = 0;
    std::vector<int> multiple_tof_chans;

    bool is_matched = false;
    int n_beam_tracks = 0;

    int high_pressure_ckov = -999;
    int low_pressure_ckov  = -999;

    int n_reco_beam_momenta = 0;
    std::vector<double> reco_beam_momenta;
};

using BeamInfoMap = std::unordered_map<EventKey, BeamInfo, EventKeyHash>;

std::string format_double_vector(std::vector<double> const& v)
{
    if (v.empty()) return "none";

    std::ostringstream ss;
    ss << "[";

    for (size_t i = 0; i < v.size(); ++i)
    {
        if (i > 0) ss << ", ";
        ss << std::fixed << std::setprecision(2) << v[i];
    }

    ss << "]";
    return ss.str();
}

std::string format_int_vector(std::vector<int> const& v)
{
    if (v.empty()) return "none";

    std::ostringstream ss;
    ss << "[";

    for (size_t i = 0; i < v.size(); ++i)
    {
        if (i > 0) ss << ", ";
        ss << v[i];
    }

    ss << "]";
    return ss.str();
}

std::string format_mev(double x)
{
    if (!std::isfinite(x) || std::abs(x) > 1e29) return "N/A";

    std::ostringstream ss;
    ss << std::fixed << std::setprecision(3) << x;
    return ss.str();
}

double calc_energy_from_flags(FlagInfo const& info)
{
    if (!std::isfinite(info.charge) || std::abs(info.charge) > 1e29) return 1e30;
    if (!std::isfinite(info.light)  || std::abs(info.light)  > 1e29) return 1e30;
    if (!std::isfinite(info.vis)    || std::abs(info.vis)    > 1e29) return 1e30;
    if (info.vis == 0.0) return 1e30;

    // Correct energy used for the legend:
    // E = (0.85*charge + light/(0.45*vis_light))*19.6e-6
    // Here info.vis stores vis_light when that branch exists.
    return (0.85 * info.charge + info.light / (0.45 * info.vis)) * 19.6e-6;
}

bool valid_flag_value(double x)
{
    return std::isfinite(x) && std::abs(x) < 1e29;
}

bool passes_paint_selection(FlagInfo const& info)
{
    // Requested selection:
    // scoreData>0.0 && zmax<400 && zmin<50 && ymax<500 && ymin>50
    // && vis_light>0 && abs(flashTime)<5
    // && 2500 < Ecalc(Q+L) < 6000
    //
    // Ecalc(Q+L) = (0.85*charge + light/(0.45*vis_light))*19.6e-6
    double eCalc = calc_energy_from_flags(info);

    return valid_flag_value(info.scoreData) && info.scoreData > 0.0 &&
           valid_flag_value(info.zmax)      && info.zmax < 400.0 &&
           valid_flag_value(info.zmin)      && info.zmin < 50.0 &&
           valid_flag_value(info.ymax)      && info.ymax < 500.0 &&
           valid_flag_value(info.ymin)      && info.ymin > 50.0 &&
           valid_flag_value(info.vis)       && info.vis > 0.0 &&
           valid_flag_value(info.deltat)    && std::abs(info.deltat) < 5.0 &&
           valid_flag_value(eCalc)          && eCalc > 2500.0 && eCalc < 6000.0;
}

std::string paint_selection_text()
{
    return "scoreData > 0, zmax < 400, zmin < 50, ymax < 500, ymin > 50, vis_light > 0, |flashTime| < 5, 2500 < Ecalc(Q+L) < 6000";
}

bool has_branch(TTree* t, const char* name)
{
    return t && t->GetBranch(name);
}

bool can_read_wire_tree(TTree* tw)
{
    if (!tw) return false;

    return has_branch(tw, "run")   &&
           has_branch(tw, "event") &&
           has_branch(tw, "tpc")   &&
           has_branch(tw, "plane") &&
           has_branch(tw, "wire")  &&
           has_branch(tw, "adc");
}

bool can_read_track_tree(TTree* tt)
{
    if (!tt) return false;

    return has_branch(tt, "run")      &&
           has_branch(tt, "event")    &&
           has_branch(tt, "length")   &&
           has_branch(tt, "trackID")  &&
           has_branch(tt, "type")     &&
           has_branch(tt, "hitTime")  &&
           has_branch(tt, "hitTPC")   &&
           has_branch(tt, "hitPlane") &&
           has_branch(tt, "hitWire");
}

BeamInfo get_beam_info(TTree* tb, int runSel, int evtSel)
{
    BeamInfo info;

    if (!tb) return info;

    TTreeReader rB(tb);

    TTreeReaderValue<unsigned int> runB(rB, "run");
    TTreeReaderValue<unsigned long long> evtB(rB, "event");

    TTreeReaderValue<bool> hasBeam(rB, "has_beam_product");
    TTreeReaderValue<int> nBeamEvents(rB, "n_beam_events");

    TTreeReaderValue<int> timingTrigger(rB, "timing_trigger");

    TTreeReaderValue<double> tof(rB, "tof");
    TTreeReaderValue<int> tofChan(rB, "tof_chan");

    TTreeReaderValue<int> nMultipleTOFs(rB, "n_multiple_tofs");
    TTreeReaderValue<std::vector<double>> multipleTOFs(rB, "multiple_tofs");

    TTreeReaderValue<int> nMultipleTOFChans(rB, "n_multiple_tof_chans");
    TTreeReaderValue<std::vector<int>> multipleTOFChans(rB, "multiple_tof_chans");

    TTreeReaderValue<bool> isMatched(rB, "is_matched");
    TTreeReaderValue<int> nBeamTracks(rB, "n_beam_tracks");

    TTreeReaderValue<int> highCKov(rB, "high_pressure_ckov");
    TTreeReaderValue<int> lowCKov(rB, "low_pressure_ckov");

    TTreeReaderValue<int> nMom(rB, "n_reco_beam_momenta");
    TTreeReaderValue<std::vector<double>> mom(rB, "reco_beam_momenta");

    while (rB.Next())
    {
        if ((int)(*runB) != runSel) continue;
        if ((int)(*evtB) != evtSel) continue;

        info.found = true;
        info.has_beam_product = *hasBeam;

        info.n_beam_events = *nBeamEvents;
        info.timing_trigger = *timingTrigger;

        info.tof = *tof;
        info.tof_chan = *tofChan;

        info.n_multiple_tofs = *nMultipleTOFs;
        info.multiple_tofs = *multipleTOFs;

        info.n_multiple_tof_chans = *nMultipleTOFChans;
        info.multiple_tof_chans = *multipleTOFChans;

        info.is_matched = *isMatched;
        info.n_beam_tracks = *nBeamTracks;

        info.high_pressure_ckov = *highCKov;
        info.low_pressure_ckov  = *lowCKov;

        info.n_reco_beam_momenta = *nMom;
        info.reco_beam_momenta = *mom;

        return info;
    }

    return info;
}

std::unordered_map<TrackKey, FlagInfo, TrackKeyHash>
read_flags(TTree* tf)
{
    std::unordered_map<TrackKey, FlagInfo, TrackKeyHash> flagsByTrack;

    if (!tf) return flagsByTrack;

    if (!tf->GetBranch("flashTime"))
    {
        std::cerr << "WARNING: flags tree does not have branch 'flashTime'. "
                  << "All hits will be pink." << std::endl;
        return flagsByTrack;
    }

    TTreeReader rF(tf);

    TTreeReaderValue<int> run(rF, "run");
    TTreeReaderValue<int> event(rF, "event");
    TTreeReaderValue<int> trackID(rF, "trackID");
    TTreeReaderValue<int> type(rF, "type");

    TTreeReaderValue<double> deltat(rF, "flashTime");

    TTreeReaderValue<int>* flashID = nullptr;
    TTreeReaderValue<double>* scoreData = nullptr;
    TTreeReaderValue<double>* energy = nullptr;
    TTreeReaderValue<double>* charge = nullptr;
    TTreeReaderValue<double>* light = nullptr;
    TTreeReaderValue<double>* vis = nullptr;
    TTreeReaderValue<double>* zmax = nullptr;
    TTreeReaderValue<double>* zmin = nullptr;
    TTreeReaderValue<double>* ymax = nullptr;
    TTreeReaderValue<double>* ymin = nullptr;

    if (tf->GetBranch("flashID"))
    {
        flashID = new TTreeReaderValue<int>(rF, "flashID");
    }

    if (tf->GetBranch("scoreData"))
    {
        scoreData = new TTreeReaderValue<double>(rF, "scoreData");
    }

    if (tf->GetBranch("Energy"))
    {
        energy = new TTreeReaderValue<double>(rF, "Energy");
    }
    else
    {
        std::cerr << "WARNING: flags tree does not have branch 'Energy'." << std::endl;
    }

    if (tf->GetBranch("charge"))
    {
        charge = new TTreeReaderValue<double>(rF, "charge");
    }
    else
    {
        std::cerr << "WARNING: flags tree does not have branch 'charge'." << std::endl;
    }

    if (tf->GetBranch("light"))
    {
        light = new TTreeReaderValue<double>(rF, "light");
    }
    else
    {
        std::cerr << "WARNING: flags tree does not have branch 'light'." << std::endl;
    }

    if (tf->GetBranch("vis_light"))
    {
        vis = new TTreeReaderValue<double>(rF, "vis_light");
    }
    else if (tf->GetBranch("vis"))
    {
        // Backward-compatible fallback, in case this file still uses the old name.
        vis = new TTreeReaderValue<double>(rF, "vis");
    }
    else
    {
        std::cerr << "WARNING: flags tree does not have branch 'vis' or 'vis_light'." << std::endl;
    }

    if (tf->GetBranch("zmax"))
    {
        zmax = new TTreeReaderValue<double>(rF, "zmax");
    }
    else
    {
        std::cerr << "WARNING: flags tree does not have branch 'zmax'." << std::endl;
    }

    if (tf->GetBranch("zmin"))
    {
        zmin = new TTreeReaderValue<double>(rF, "zmin");
    }
    else
    {
        std::cerr << "WARNING: flags tree does not have branch 'zmin'." << std::endl;
    }

    if (tf->GetBranch("ymax"))
    {
        ymax = new TTreeReaderValue<double>(rF, "ymax");
    }
    else
    {
        std::cerr << "WARNING: flags tree does not have branch 'ymax'." << std::endl;
    }

    if (tf->GetBranch("ymin"))
    {
        ymin = new TTreeReaderValue<double>(rF, "ymin");
    }
    else
    {
        std::cerr << "WARNING: flags tree does not have branch 'ymin'." << std::endl;
    }

    while (rF.Next())
    {
        TrackKey k;
        k.run   = *run;
        k.event = *event;
        k.track = *trackID;
        k.type  = *type;

        FlagInfo info;
        info.found = true;
        info.deltat = *deltat;

        if (flashID)
        {
            info.flashID = **flashID;
        }

        if (scoreData)
        {
            info.scoreData = **scoreData;
        }

        if (energy) info.energy = **energy;
        if (charge) info.charge = **charge;
        if (light)  info.light  = **light;
        if (vis)    info.vis    = **vis;
        if (zmax)   info.zmax   = **zmax;
        if (zmin)   info.zmin   = **zmin;
        if (ymax)   info.ymax   = **ymax;
        if (ymin)   info.ymin   = **ymin;

        auto it = flagsByTrack.find(k);

        bool replace = false;

        if (it == flagsByTrack.end())
        {
            replace = true;
        }
        else
        {
            bool newPass = passes_paint_selection(info);
            bool oldPass = passes_paint_selection(it->second);

            // If multiple rows exist for the same run/event/track/type, prefer
            // an entry that actually passes the paint selection. This makes the
            // behavior equivalent to applying the selection to treeTML entries.
            if (newPass && !oldPass)
            {
                replace = true;
            }
            else if (newPass == oldPass)
            {
                if (scoreData)
                {
                    replace = (info.scoreData > it->second.scoreData);
                }
                else
                {
                    replace = (std::abs(info.deltat) < std::abs(it->second.deltat));
                }
            }
        }

        if (replace)
        {
            flagsByTrack[k] = info;
        }
    }

    delete flashID;
    delete scoreData;
    delete energy;
    delete charge;
    delete light;
    delete vis;
    delete zmax;
    delete zmin;
    delete ymax;
    delete ymin;

    return flagsByTrack;
}

int color_from_flags(
    TrackKey const& k,
    std::unordered_map<TrackKey, FlagInfo, TrackKeyHash> const& flagsByTrack
)
{
    auto it = flagsByTrack.find(k);

    if (it == flagsByTrack.end())
    {
        return HIT_COLOR_BAD_DT;
    }

    if (passes_paint_selection(it->second))
    {
        return HIT_COLOR_GOOD_DT;
    }

    return HIT_COLOR_BAD_DT;
}

void collect_events_from_tree(
    TTree* t,
    std::set<std::pair<int, int>>& events
)
{
    if (!t) return;
    if (!has_branch(t, "run") || !has_branch(t, "event")) return;

    TTreeReader r(t);

    TTreeReaderValue<int> run(r, "run");
    TTreeReaderValue<int> evt(r, "event");

    while (r.Next())
    {
        events.insert({*run, *evt});
    }
}

EventKey event_key_from_pair(std::pair<int, int> const& ev)
{
    return EventKey{ev.first, ev.second};
}

bool is_allowed_event(
    int run,
    int event,
    std::set<std::pair<int, int>> const* allowedEvents
)
{
    if (!allowedEvents) return true;
    return allowedEvents->count({run, event}) > 0;
}

std::set<std::pair<int, int>> collect_paint_selection_events_from_flags(
    std::unordered_map<TrackKey, FlagInfo, TrackKeyHash> const& flagsByTrack
)
{
    std::set<std::pair<int, int>> events;

    for (auto const& kv : flagsByTrack)
    {
        TrackKey const& k = kv.first;
        FlagInfo const& info = kv.second;

        if (passes_paint_selection(info))
        {
            events.insert({k.run, k.event});
        }
    }

    return events;
}

EntryIndex build_event_index_int(
    TTree* t,
    std::string const& label,
    std::set<std::pair<int, int>> const* allowedEvents = nullptr
)
{
    EntryIndex index;

    if (!t) return index;
    if (!has_branch(t, "run") || !has_branch(t, "event"))
    {
        std::cerr << "WARNING: cannot build index for " << label
                  << " because run/event branch is missing." << std::endl;
        return index;
    }

    int run = 0;
    int event = 0;

    // Read only run/event while building the index.
    // This avoids decompressing the large waveform/vector branches.
    t->SetBranchStatus("*", 0);
    t->SetBranchStatus("run", 1);
    t->SetBranchStatus("event", 1);

    t->SetBranchAddress("run", &run);
    t->SetBranchAddress("event", &event);

    Long64_t nEntries = t->GetEntries();

    for (Long64_t i = 0; i < nEntries; ++i)
    {
        t->GetEntry(i);

        if (!is_allowed_event(run, event, allowedEvents)) continue;

        EventKey ek{run, event};
        index[ek].push_back(i);
    }

    // Clear temporary branch addresses and re-enable all branches.
    t->ResetBranchAddresses();
    t->SetBranchStatus("*", 1);

    std::cout << "Built " << label << " event index: "
              << index.size() << " events, "
              << nEntries << " entries scanned" << std::endl;

    return index;
}

std::set<std::pair<int, int>> collect_events_from_index(EntryIndex const& index)
{
    std::set<std::pair<int, int>> events;

    for (auto const& kv : index)
    {
        events.insert({kv.first.run, kv.first.event});
    }

    return events;
}

BeamInfoMap build_beam_info_map(
    TTree* tb,
    std::set<std::pair<int, int>> const* allowedEvents = nullptr
)
{
    BeamInfoMap out;
    if (!tb) return out;

    TTreeReader rB(tb);

    TTreeReaderValue<unsigned int> runB(rB, "run");
    TTreeReaderValue<unsigned long long> evtB(rB, "event");

    TTreeReaderValue<bool> hasBeam(rB, "has_beam_product");
    TTreeReaderValue<int> nBeamEvents(rB, "n_beam_events");
    TTreeReaderValue<int> timingTrigger(rB, "timing_trigger");
    TTreeReaderValue<double> tof(rB, "tof");
    TTreeReaderValue<int> tofChan(rB, "tof_chan");
    TTreeReaderValue<int> nMultipleTOFs(rB, "n_multiple_tofs");
    TTreeReaderValue<std::vector<double>> multipleTOFs(rB, "multiple_tofs");
    TTreeReaderValue<int> nMultipleTOFChans(rB, "n_multiple_tof_chans");
    TTreeReaderValue<std::vector<int>> multipleTOFChans(rB, "multiple_tof_chans");
    TTreeReaderValue<bool> isMatched(rB, "is_matched");
    TTreeReaderValue<int> nBeamTracks(rB, "n_beam_tracks");
    TTreeReaderValue<int> highCKov(rB, "high_pressure_ckov");
    TTreeReaderValue<int> lowCKov(rB, "low_pressure_ckov");
    TTreeReaderValue<int> nMom(rB, "n_reco_beam_momenta");
    TTreeReaderValue<std::vector<double>> mom(rB, "reco_beam_momenta");

    while (rB.Next())
    {
        int run = (int)(*runB);
        int event = (int)(*evtB);

        if (!is_allowed_event(run, event, allowedEvents)) continue;

        BeamInfo info;
        info.found = true;
        info.has_beam_product = *hasBeam;
        info.n_beam_events = *nBeamEvents;
        info.timing_trigger = *timingTrigger;
        info.tof = *tof;
        info.tof_chan = *tofChan;
        info.n_multiple_tofs = *nMultipleTOFs;
        info.multiple_tofs = *multipleTOFs;
        info.n_multiple_tof_chans = *nMultipleTOFChans;
        info.multiple_tof_chans = *multipleTOFChans;
        info.is_matched = *isMatched;
        info.n_beam_tracks = *nBeamTracks;
        info.high_pressure_ckov = *highCKov;
        info.low_pressure_ckov = *lowCKov;
        info.n_reco_beam_momenta = *nMom;
        info.reco_beam_momenta = *mom;

        out[EventKey{run, event}] = info;
    }

    std::cout << "Built beam event map: "
              << out.size() << " events" << std::endl;

    return out;
}

// ======================================================================
// Colors for selected tracks
// ======================================================================
bool is_paint_selection(
    TrackKey const& k,
    std::unordered_map<TrackKey, FlagInfo, TrackKeyHash> const& flagsByTrack
)
{
    auto it = flagsByTrack.find(k);

    if (it == flagsByTrack.end()) return false;

    // Paint selected tracks with different colors using the requested flags/treeTML selection.
    return passes_paint_selection(it->second);
}

int paint_selection_color_from_index(int i)
{
    static std::vector<int> colors = {
        kRed + 1,
        kBlue + 1,
        kGreen + 2,
        kMagenta + 1,
        kCyan + 2,
        kOrange + 7,
        kViolet + 1,
        kAzure + 2,
        kTeal + 3,
        kPink + 7,
        kSpring + 5,
        kGray + 2
    };

    if (colors.empty()) return kRed + 1;
    return colors[(size_t)i % colors.size()];
}

std::vector<TrackKey>
build_paint_selection_ordered_keys(
    std::unordered_map<TrackKey, TrackHits, TrackKeyHash> const& hitsByTrack,
    std::unordered_map<TrackKey, FlagInfo, TrackKeyHash> const& flagsByTrack
)
{
    std::vector<TrackKey> goodKeys;
    goodKeys.reserve(hitsByTrack.size());

    for (auto const& kv : hitsByTrack)
    {
        TrackKey const& k = kv.first;

        if (!is_paint_selection(k, flagsByTrack)) continue;
        goodKeys.push_back(k);
    }

    // Deterministic order: first by track minimum time, then trackID/type.
    std::sort(
        goodKeys.begin(),
        goodKeys.end(),
        [&](TrackKey const& a, TrackKey const& b)
        {
            double ta = 1e30;
            double tb = 1e30;

            auto ia = hitsByTrack.find(a);
            auto ib = hitsByTrack.find(b);

            if (ia != hitsByTrack.end()) ta = ia->second.minHitTime;
            if (ib != hitsByTrack.end()) tb = ib->second.minHitTime;

            if (ta != tb) return ta < tb;
            if (a.track != b.track) return a.track < b.track;
            return a.type < b.type;
        }
    );

    return goodKeys;
}

std::unordered_map<TrackKey, int, TrackKeyHash>
build_paint_selection_color_map(std::vector<TrackKey> const& goodKeys)
{
    std::unordered_map<TrackKey, int, TrackKeyHash> colorByTrack;

    for (size_t i = 0; i < goodKeys.size(); ++i)
    {
        colorByTrack[goodKeys[i]] = paint_selection_color_from_index((int)i);
    }

    return colorByTrack;
}

// ======================================================================
// Plot ONE event
// Now saves only 2 figures per event:
//   1) APAs/TPCs 1 and 5, 3 x 2 layout = planes U,V,C x APAs
//   2) APAs/TPCs 2 and 6, 3 x 2 layout = planes U,V,C x APAs
// ======================================================================
void plot_one_event(
    TTree* tw,
    TTree* tt,
    std::vector<Long64_t> const& wireEntries,
    std::vector<Long64_t> const& trackEntries,
    BeamInfo const& beamInfo,
    std::unordered_map<TrackKey, FlagInfo, TrackKeyHash> const& flagsByTrack,
    int runSel,
    int evtSel,
    fs::path outDirPath,
    bool useT0Position = false,
    float lengthCut = 0.0,
    bool onlyPlotEventsWithPaintSelection = true
)
{
    float thrPlane[3] = {50.0, 50.0, 18.0};

    bool const useWire = can_read_wire_tree(tw);

    int maxWire[8][3];
    int maxTick[8][3];

    for (int T = 0; T < 8; ++T)
    {
        for (int P = 0; P < 3; ++P)
        {
            maxWire[T][P] = -1;
            maxTick[T][P] = -1;
        }
    }

    // ============================================================
    // First loop: find ADC histogram sizes.
    // Fast version: only loop over entries belonging to this event.
    // ============================================================
    if (useWire)
    {
        int run = 0;
        int evt = 0;
        std::vector<int>* tpc = nullptr;
        std::vector<int>* plane = nullptr;
        std::vector<int>* wire = nullptr;
        std::vector<short>* adc = nullptr;

        tw->SetBranchStatus("*", 0);
        tw->SetBranchStatus("run", 1);
        tw->SetBranchStatus("event", 1);
        tw->SetBranchStatus("tpc", 1);
        tw->SetBranchStatus("plane", 1);
        tw->SetBranchStatus("wire", 1);
        tw->SetBranchStatus("adc", 1);

        tw->SetBranchAddress("run", &run);
        tw->SetBranchAddress("event", &evt);
        tw->SetBranchAddress("tpc", &tpc);
        tw->SetBranchAddress("plane", &plane);
        tw->SetBranchAddress("wire", &wire);
        tw->SetBranchAddress("adc", &adc);

        for (Long64_t entry : wireEntries)
        {
            tw->GetEntry(entry);
            if (run != runSel || evt != evtSel) continue;
            if (!tpc || !plane || !wire || !adc) continue;

            int nTicks = (int)adc->size();
            if (nTicks <= 0) continue;

            int nMap = std::min({
                (int)tpc->size(),
                (int)plane->size(),
                (int)wire->size()
            });

            for (int i = 0; i < nMap; ++i)
            {
                int T = (*tpc)[i];
                int P = (*plane)[i];
                int W = (*wire)[i];

                if (T < 0 || T >= 8) continue;
                if (P < 0 || P >= 3) continue;
                if (W < 0) continue;

                maxWire[T][P] = std::max(maxWire[T][P], W);
                maxTick[T][P] = std::max(maxTick[T][P], nTicks);
            }
        }
    }

    // ============================================================
    // Create ADC histograms when available
    // ============================================================
    TH2F* h[8][3] = {{nullptr}};

    for (int T = 0; T < 8; ++T)
    {
        for (int P = 0; P < 3; ++P)
        {
            if (maxWire[T][P] < 0 || maxTick[T][P] <= 0) continue;

            int nX = maxWire[T][P] + 1;
            int nY = maxTick[T][P];

            std::string name =
                "h_tpc" + std::to_string(T) +
                "_p" + std::to_string(P) +
                "_run" + std::to_string(runSel) +
                "_evt" + std::to_string(evtSel);

            std::string title =
                "Run " + std::to_string(runSel) +
                " Event " + std::to_string(evtSel) +
                " - APA/TPC " + std::to_string(T) +
                " Plane " + std::to_string(P) +
                ";wire;tick;ADC";

            h[T][P] = new TH2F(
                name.c_str(),
                title.c_str(),
                nX, 0, nX,
                nY, 0, nY
            );

            h[T][P]->SetDirectory(nullptr);
        }
    }

    // ============================================================
    // Second loop: fill the ADC event display.
    // Fast version: only loop over entries belonging to this event.
    // ============================================================
    if (useWire)
    {
        int run = 0;
        int evt = 0;
        std::vector<int>* tpc = nullptr;
        std::vector<int>* plane = nullptr;
        std::vector<int>* wire = nullptr;
        std::vector<short>* adc = nullptr;

        tw->SetBranchStatus("*", 0);
        tw->SetBranchStatus("run", 1);
        tw->SetBranchStatus("event", 1);
        tw->SetBranchStatus("tpc", 1);
        tw->SetBranchStatus("plane", 1);
        tw->SetBranchStatus("wire", 1);
        tw->SetBranchStatus("adc", 1);

        tw->SetBranchAddress("run", &run);
        tw->SetBranchAddress("event", &evt);
        tw->SetBranchAddress("tpc", &tpc);
        tw->SetBranchAddress("plane", &plane);
        tw->SetBranchAddress("wire", &wire);
        tw->SetBranchAddress("adc", &adc);

        for (Long64_t entry : wireEntries)
        {
            tw->GetEntry(entry);
            if (run != runSel || evt != evtSel) continue;
            if (!tpc || !plane || !wire || !adc) continue;

            int nTicks = (int)adc->size();
            if (nTicks <= 0) continue;

            int nMap = std::min({
                (int)tpc->size(),
                (int)plane->size(),
                (int)wire->size()
            });

            double sum = 0.0;
            for (short s : *adc) sum += (double)s;

            float mean = (float)(sum / nTicks);

            for (int i = 0; i < nMap; ++i)
            {
                int T = (*tpc)[i];
                int P = (*plane)[i];
                int W = (*wire)[i];

                if (T < 0 || T >= 8) continue;
                if (P < 0 || P >= 3) continue;
                if (!h[T][P]) continue;
                if (W < 0 || W > maxWire[T][P]) continue;

                float thr = thrPlane[P];

                for (int tick = 0; tick < nTicks; ++tick)
                {
                    float v = (float)(*adc)[tick] - mean;
                    float bit = (std::abs(v) > thr) ? 1.0f : 0.2f;

                    int xbin = W + 1;
                    int ybin = tick + 1;

                    float old = h[T][P]->GetBinContent(xbin, ybin);
                    if (bit > old)
                    {
                        h[T][P]->SetBinContent(xbin, ybin, bit);
                    }
                }
            }
        }
    }

    if (useWire)
    {
        tw->ResetBranchAddresses();
        tw->SetBranchStatus("*", 1);
    }

    // ============================================================
    // Read hits from track_tree.
    // Fast version: only loop over entries belonging to this event.
    // ============================================================
    std::unordered_map<TrackKey, TrackHits, TrackKeyHash> hitsByTrack;

    if (!can_read_track_tree(tt))
    {
        std::cerr << "ERROR: track_tree does not have the expected branches." << std::endl;
    }
    else
    {
        int runH = 0;
        int evtH = 0;
        double lengthH = 0.0;
        int trackID = 0;
        int tracktype = 0;
        std::vector<float>* hitTime = nullptr;
        std::vector<int>* hitTPC = nullptr;
        std::vector<int>* hitPlane = nullptr;
        std::vector<int>* hitWire = nullptr;

        tt->SetBranchStatus("*", 0);
        tt->SetBranchStatus("run", 1);
        tt->SetBranchStatus("event", 1);
        tt->SetBranchStatus("length", 1);
        tt->SetBranchStatus("trackID", 1);
        tt->SetBranchStatus("type", 1);
        tt->SetBranchStatus("hitTime", 1);
        tt->SetBranchStatus("hitTPC", 1);
        tt->SetBranchStatus("hitPlane", 1);
        tt->SetBranchStatus("hitWire", 1);

        tt->SetBranchAddress("run", &runH);
        tt->SetBranchAddress("event", &evtH);
        tt->SetBranchAddress("length", &lengthH);
        tt->SetBranchAddress("trackID", &trackID);
        tt->SetBranchAddress("type", &tracktype);
        tt->SetBranchAddress("hitTime", &hitTime);
        tt->SetBranchAddress("hitTPC", &hitTPC);
        tt->SetBranchAddress("hitPlane", &hitPlane);
        tt->SetBranchAddress("hitWire", &hitWire);

        for (Long64_t entry : trackEntries)
        {
            tt->GetEntry(entry);
            if (runH != runSel || evtH != evtSel) continue;
            if (lengthH < lengthCut) continue;
            if (!hitTime || !hitTPC || !hitPlane || !hitWire) continue;

            TrackKey k{runH, evtH, trackID, tracktype};

            auto& th = hitsByTrack[k];
            th.length = lengthH;

            int n = std::min({
                (int)hitTime->size(),
                (int)hitTPC->size(),
                (int)hitPlane->size(),
                (int)hitWire->size()
            });

            for (int i = 0; i < n; ++i)
            {
                int T = (*hitTPC)[i];
                int P = (*hitPlane)[i];
                int W = (*hitWire)[i];
                float tick = (*hitTime)[i];

                if (T < 0 || T >= 8) continue;
                if (P < 0 || P >= 3) continue;
                if (W < 0) continue;
                if (!std::isfinite(tick)) continue;

                th.x[T][P].push_back((float)W);
                th.y[T][P].push_back(tick);

                if (tick < th.minHitTime)
                {
                    th.minHitTime = tick;
                }
            }
        }
    }

    tt->ResetBranchAddresses();
    tt->SetBranchStatus("*", 1);

    // Color map by track, only for tracks passing the paint selection.
    auto goodKeysOrdered = build_paint_selection_ordered_keys(hitsByTrack, flagsByTrack);
    auto goodColorByTrack = build_paint_selection_color_map(goodKeysOrdered);

    // If this flag is enabled, create images only for events with at least
    // one track/slice passing the paint selection.
    if (onlyPlotEventsWithPaintSelection && goodColorByTrack.empty())
    {
        std::cout << "Run " << runSel
                  << " Event " << evtSel
                  << " | skipped: no track/slice passed the selection."
                  << std::endl;

        for (int T = 0; T < 8; ++T)
        {
            for (int P = 0; P < 3; ++P)
            {
                if (h[T][P]) delete h[T][P];
            }
        }

        return;
    }

    // ============================================================
    // Helpers to check whether there are hits even without ADC
    // ============================================================
    auto has_hits_in_tpc = [&](int T) -> bool
    {
        for (auto const& kv : hitsByTrack)
        {
            TrackHits const& th = kv.second;

            for (int P = 0; P < 3; ++P)
            {
                if (!th.x[T][P].empty()) return true;
            }
        }

        return false;
    };

    auto get_hit_frame_range = [&](int T, int P,
                                   double& xMin,
                                   double& xMax,
                                   double& yMin,
                                   double& yMax) -> bool
    {
        bool found = false;

        double maxW = -1.0;
        double minY =  1e30;
        double maxY = -1e30;

        for (auto const& kv : hitsByTrack)
        {
            TrackHits const& th = kv.second;

            auto const& vx = th.x[T][P];
            auto const& vy = th.y[T][P];

            for (size_t i = 0; i < vx.size() && i < vy.size(); ++i)
            {
                found = true;

                if (vx[i] > maxW) maxW = vx[i];
                if (vy[i] < minY) minY = vy[i];
                if (vy[i] > maxY) maxY = vy[i];
            }
        }

        xMin = 0.0;
        xMax = 10.0;
        yMin = 0.0;
        yMax = 10.0;

        if (!found) return false;

        xMax = std::max(10.0, maxW + 10.0);

        if (useT0Position)
        {
            yMin = TIME_MIN_TICKS_T0;
            yMax = TIME_MAX_TICKS_T0;
        }
        else
        {
            yMin = std::max(0.0, minY - 100.0);
            yMax = maxY + 100.0;

            if (yMax <= yMin)
            {
                yMin = 0.0;
                yMax = 10.0;
            }
        }

        return true;
    };

    // ============================================================
    // Beam info was already cached in build_beam_info_map().
    // ============================================================

    std::cout << "Run " << runSel
              << " Event " << evtSel
              << " | tracks with hits: "
              << hitsByTrack.size()
              << " | selected colored tracks: "
              << goodColorByTrack.size()
              << " | beam found: "
              << beamInfo.found
              << " | matched: "
              << beamInfo.is_matched
              << " | TOF: "
              << beamInfo.tof
              << " | TOF chan: "
              << beamInfo.tof_chan
              << " | multiple TOFs: "
              << format_double_vector(beamInfo.multiple_tofs)
              << " | p_beam: "
              << format_double_vector(beamInfo.reco_beam_momenta)
              << std::endl;

    // ============================================================
    // Plot
    // ============================================================
    gStyle->SetOptStat(0);

    std::vector<std::string> name_plane = {"U", "V", "C"};

    std::string outDir = outDirPath.string();
    gSystem->mkdir(outDir.c_str(), true);

    auto draw_one_pad = [&](int T,
                            int P,
                            std::vector<TGraph*>& graphsToDelete,
                            std::vector<TH2F*>& emptyHistsToDelete)
    {
        gPad->SetLeftMargin(0.10);
        gPad->SetRightMargin(0.12);
        gPad->SetBottomMargin(0.11);
        gPad->SetTopMargin(0.10);

        if (!useT0Position)
        {
            if (h[T][P])
            {
                h[T][P]->SetTitle(
                    Form(
                        "Run %d Event %d - APA/TPC %d Plane %s;wire;tick;ADC",
                        runSel,
                        evtSel,
                        T,
                        name_plane[P].c_str()
                    )
                );

                h[T][P]->SetMinimum(0);
                h[T][P]->SetMaximum(1);
                h[T][P]->Draw("COLZ");
            }
            else
            {
                double xMin, xMax, yMin, yMax;
                bool hasHitsPlane =
                    get_hit_frame_range(T, P, xMin, xMax, yMin, yMax);

                if (!hasHitsPlane)
                {
                    xMin = 0.0;
                    xMax = 10.0;
                    yMin = 0.0;
                    yMax = 10.0;
                }

                auto* empty = new TH2F(
                    Form("empty_run%d_evt%d_tpc%d_p%d", runSel, evtSel, T, P),
                    Form(
                        "Run %d Event %d - APA/TPC %d Plane %s - no ADC;wire;tick",
                        runSel,
                        evtSel,
                        T,
                        name_plane[P].c_str()
                    ),
                    100, xMin, xMax,
                    100, yMin, yMax
                );

                empty->SetDirectory(nullptr);
                empty->Draw();
                emptyHistsToDelete.push_back(empty);
            }
        }
        else
        {
            int nX = 10;

            if (h[T][P])
            {
                nX = h[T][P]->GetNbinsX();
            }
            else
            {
                double xMin, xMax, yMin, yMax;
                bool hasHitsPlane =
                    get_hit_frame_range(T, P, xMin, xMax, yMin, yMax);

                if (hasHitsPlane)
                {
                    nX = std::max(10, (int)std::ceil(xMax));
                }
            }

            auto* frameT0 = new TH2F(
                Form("frameT0_run%d_evt%d_tpc%d_p%d", runSel, evtSel, T, P),
                Form(
                    "Run %d Event %d - APA/TPC %d Plane %s;wire;time shifted to T_{0} [ticks]",
                    runSel,
                    evtSel,
                    T,
                    name_plane[P].c_str()
                ),
                100, 0, nX,
                100, TIME_MIN_TICKS_T0, TIME_MAX_TICKS_T0
            );

            frameT0->SetDirectory(nullptr);
            frameT0->Draw();
            emptyHistsToDelete.push_back(frameT0);
        }

        // ====================================================
        // Overlay dos hits
        // ====================================================
        for (auto const& kv : hitsByTrack)
        {
            TrackKey const& k = kv.first;
            TrackHits const& th = kv.second;

            auto const& vx = th.x[T][P];
            auto const& vy = th.y[T][P];

            if (vx.empty()) continue;

            auto itColor = goodColorByTrack.find(k);

            // Always draw all tracks in an event that was selected by the flags cut.
            // Tracks/slices that pass the cut get the color cycle;
            // tracks/slices that do not pass the cut, or have no flag, stay pink.

            int thisColor = HIT_COLOR_BAD_DT;

            if (itColor != goodColorByTrack.end())
            {
                thisColor = itColor->second;
            }

            std::vector<float> yToDraw;
            float const* yPtr = vy.data();

            if (useT0Position)
            {
                auto itFlag = flagsByTrack.find(k);

                // Without a valid flashTime, the hits cannot be shifted to T0.
                if (itFlag == flagsByTrack.end()) continue;
                if (!std::isfinite(itFlag->second.deltat)) continue;
                if (th.minHitTime > 1e20) continue;

                double flashTick = itFlag->second.deltat / TPC_TICK_US;

                yToDraw.reserve(vy.size());

                for (size_t i = 0; i < vy.size(); ++i)
                {
                    double shiftedTick =
                        ((double)vy[i] - th.minHitTime) + flashTick;

                    yToDraw.push_back((float)shiftedTick);
                }

                yPtr = yToDraw.data();
            }

            auto* gr = new TGraph(
                (int)vx.size(),
                vx.data(),
                yPtr
            );

            gr->SetMarkerStyle(20);
            gr->SetMarkerSize(0.35);
            gr->SetMarkerColor(thisColor);
            gr->SetLineColor(thisColor);
            gr->SetLineWidth(2);
            gr->Draw("P SAME");

            graphsToDelete.push_back(gr);
        }
    };

    auto draw_group = [&](int T0, int T1, std::string const& groupName)
    {
        // Keeps the same size for each plane as in the old code:
        // old code: canvas 1600 x 1300, with a 10% header and 3 vertical pads.
        // here: two columns, each one 1600 px wide.
        TCanvas c(
            Form("c_run%d_evt%d_%s", runSel, evtSel, groupName.c_str()),
            Form("Run %d Event %d - APAs/TPCs %d and %d", runSel, evtSel, T0, T1),
            3200,
            1300
        );

        c.SetBatch(kTRUE);

        std::vector<TGraph*> graphsToDelete;
        std::vector<TLegend*> legendsToDelete;
        std::vector<TH2F*> emptyHistsToDelete;

        bool hasAnyADC = false;
        for (int P = 0; P < 3; ++P)
        {
            if (h[T0][P] || h[T1][P])
            {
                hasAnyADC = true;
                break;
            }
        }

        // ====================================================
        // Requested layout:
        //   column 1 = T0 with planes C, U, V stacked
        //   column 2 = T1 with planes C, U, V stacked
        //
        // Each pad keeps the same visual scale as before:
        //   width  ~= 1600 px
        //   height ~= 0.30 * 1300 px
        // ====================================================
        TPad* headerPad = new TPad(
            Form("header_run%d_evt%d_%s", runSel, evtSel, groupName.c_str()),
            "",
            0.0, 0.90,
            1.0, 1.0
        );

        headerPad->SetFillColor(kWhite);
        headerPad->SetBorderMode(0);
        headerPad->SetTopMargin(0.02);
        headerPad->SetBottomMargin(0.02);
        headerPad->SetLeftMargin(0.02);
        headerPad->SetRightMargin(0.02);
        headerPad->Draw();

        TPad* plotPads[2][3] = {{nullptr}};

        int tpcs[2] = {T0, T1};
        int planeOrder[3] = {2, 0, 1}; // top to bottom: C, U, V

        for (int col = 0; col < 2; ++col)
        {
            double x1 = 0.5 * col;
            double x2 = 0.5 * (col + 1);

            for (int row = 0; row < 3; ++row)
            {
                double y2 = 0.90 - 0.30 * row;
                double y1 = y2 - 0.30;

                plotPads[col][row] = new TPad(
                    Form(
                        "pad_run%d_evt%d_%s_col%d_row%d",
                        runSel,
                        evtSel,
                        groupName.c_str(),
                        col,
                        row
                    ),
                    "",
                    x1, y1,
                    x2, y2
                );

                plotPads[col][row]->Draw();
            }
        }

        // ====================================================
        // Global legend at the top, without taking space from the planes.
        // ====================================================
        headerPad->cd();

        auto* legTop = new TLegend(0.02, 0.08, 0.98, 0.92);
        legTop->SetBorderSize(1);
        legTop->SetFillColor(kWhite);
        legTop->SetFillStyle(1001);
        legTop->SetTextSize(0.105);
        legTop->SetNColumns(3);

        double xxTop[1] = {0.0};
        double yyTop[1] = {0.0};

        auto* gHitsGoodTop = new TGraph(1, xxTop, yyTop);
        gHitsGoodTop->SetMarkerStyle(20);
        gHitsGoodTop->SetMarkerColor(kRed + 1);
        gHitsGoodTop->SetMarkerSize(0.8);

        auto* gHitsBadTop = new TGraph(1, xxTop, yyTop);
        gHitsBadTop->SetMarkerStyle(20);
        gHitsBadTop->SetMarkerColor(HIT_COLOR_BAD_DT);
        gHitsBadTop->SetMarkerSize(0.8);

        legTop->AddEntry(
            gHitsGoodTop,
            "selected tracks: different colors",
            "P"
        );

        if (!onlyPlotEventsWithPaintSelection)
        {
            legTop->AddEntry(
                gHitsBadTop,
                "other tracks / no flag",
                "P"
            );
        }

        legTop->AddEntry(
            (TObject*)nullptr,
            useT0Position ? "position: shifted to T_{0}" : "position: raw hitTime",
            ""
        );

        legTop->AddEntry(
            (TObject*)nullptr,
            Form("left column: APA/TPC %d", T0),
            ""
        );

        legTop->AddEntry(
            (TObject*)nullptr,
            Form("right column: APA/TPC %d", T1),
            ""
        );

        int nTrackLegend = 0;
        for (auto const& k : goodKeysOrdered)
        {
            auto itColor = goodColorByTrack.find(k);
            if (itColor == goodColorByTrack.end()) continue;

            int thisColor = itColor->second;

            auto itFlag = flagsByTrack.find(k);
            if (itFlag == flagsByTrack.end()) continue;

            FlagInfo const& info = itFlag->second;
            double eCalc = calc_energy_from_flags(info);

            auto* gTrackLeg = new TGraph(1, xxTop, yyTop);
            gTrackLeg->SetMarkerStyle(20);
            gTrackLeg->SetMarkerColor(thisColor);
            gTrackLeg->SetMarkerSize(0.8);

            std::string label =
                "track " + std::to_string(k.track) +
                " type " + std::to_string(k.type) +
                ": E = " + format_mev(info.energy) +
                " MeV, Ecalc = " + format_mev(eCalc) +
                " MeV";

            legTop->AddEntry(gTrackLeg, label.c_str(), "P");
            graphsToDelete.push_back(gTrackLeg);

            nTrackLegend++;
        }

        if (nTrackLegend == 0)
        {
            legTop->AddEntry((TObject*)nullptr, "no track passed the selection", "");
        }

        if (!hasAnyADC)
        {
            legTop->AddEntry((TObject*)nullptr, "ADC: not found / empty", "");
        }
        else
        {
            legTop->AddEntry((TObject*)nullptr, "ADC: available", "");
        }

        if (!beamInfo.found)
        {
            legTop->AddEntry((TObject*)nullptr, "Beam: not found", "");
        }
        else if (!beamInfo.has_beam_product)
        {
            legTop->AddEntry((TObject*)nullptr, "Beam product: missing", "");
        }
        else
        {
            legTop->AddEntry(
                (TObject*)nullptr,
                Form("TOF = %.2f, channel = %d", beamInfo.tof, beamInfo.tof_chan),
                ""
            );

            legTop->AddEntry(
                (TObject*)nullptr,
                Form("matched = %d, N tracks = %d", (int)beamInfo.is_matched, beamInfo.n_beam_tracks),
                ""
            );

            legTop->AddEntry(
                (TObject*)nullptr,
                Form("trigger = %d", beamInfo.timing_trigger),
                ""
            );

            legTop->AddEntry(
                (TObject*)nullptr,
                Form("high-P CKov = %d, low-P CKov = %d", beamInfo.high_pressure_ckov, beamInfo.low_pressure_ckov),
                ""
            );

            std::string ptxt =
                "p_{beam} = " + format_double_vector(beamInfo.reco_beam_momenta);

            legTop->AddEntry((TObject*)nullptr, ptxt.c_str(), "");
        }

        legTop->Draw();

        graphsToDelete.push_back(gHitsGoodTop);
        graphsToDelete.push_back(gHitsBadTop);
        legendsToDelete.push_back(legTop);

        // ====================================================
        // Draw the 6 pads.
        // Visual order:
        //   C(T0)  | C(T1)
        //   U(T0)  | U(T1)
        //   V(T0)  | V(T1)
        // ====================================================
        for (int col = 0; col < 2; ++col)
        {
            int T = tpcs[col];

            for (int row = 0; row < 3; ++row)
            {
                int P = planeOrder[row];

                plotPads[col][row]->cd();
                draw_one_pad(T, P, graphsToDelete, emptyHistsToDelete);
            }
        }

        c.SaveAs(
            Form(
                "%s/run_%d_event_%d_%s.png",
                outDir.c_str(),
                runSel,
                evtSel,
                groupName.c_str()
            )
        );

        for (auto* gr : graphsToDelete) delete gr;
        for (auto* lg : legendsToDelete) delete lg;
        for (auto* he : emptyHistsToDelete) delete he;
    };

    draw_group(1, 5, "apa_1_5");
    draw_group(2, 6, "apa_2_6");

    for (int T = 0; T < 8; ++T)
    {
        for (int P = 0; P < 3; ++P)
        {
            if (h[T][P]) delete h[T][P];
        }
    }
}

// ======================================================================
// Plot ALL events
// First try wire_tree.
// If wire_tree is empty, use track_tree.
// ======================================================================
void my_plotevents_all(
    int maxEvents = -1,
    bool useT0Position = true,
    bool onlyPlotEventsWithPaintSelection = true
)
{
    gROOT->SetBatch(kTRUE);

    std::string fileName =
        "Data/pion/28774/Wire.root";

    std::string beamfileName =
        "Data/pion/28774/Beam.root";

    std::string flagsFileName =
        "/home/gabriel/Documents/protodune/light_matching_ML/flags/pions_apa1/flags_pion.root";

    std::string treeNameWire  = "waveAna/wire_tree";
    std::string treeTrackWire = "waveAna/track_tree";
    std::string treeNameFlags = "treeTML";

    fs::path inPath(fileName);

    std::string outFolderName =
        useT0Position
        ? "plots_event_display_hits_T0"
        : "plots_event_display_hits_standard";

    if (onlyPlotEventsWithPaintSelection)
    {
        outFolderName += "_only_selected";
    }

    fs::path outBase =
        inPath.has_parent_path()
        ? inPath.parent_path() / outFolderName
        : fs::path(outFolderName);

    TFile f(fileName.c_str(), "READ");

    if (f.IsZombie())
    {
        std::cerr << "ERROR: cannot open " << fileName << std::endl;
        return;
    }

    TFile fbeam(beamfileName.c_str(), "READ");

    if (fbeam.IsZombie())
    {
        std::cerr << "WARNING: cannot open beam file: "
                  << beamfileName
                  << std::endl;
    }

    TFile fflags(flagsFileName.c_str(), "READ");

    if (fflags.IsZombie())
    {
        std::cerr << "WARNING: cannot open flags file: "
                  << flagsFileName
                  << std::endl;
    }

    auto* tw = dynamic_cast<TTree*>(f.Get(treeNameWire.c_str()));
    auto* tt = dynamic_cast<TTree*>(f.Get(treeTrackWire.c_str()));

    if (!tw)
    {
        std::cerr << "WARNING: no wire_tree: "
                  << treeNameWire
                  << ". I will try to use only track_tree."
                  << std::endl;
    }
    else
    {
        std::cout << "wire_tree loaded successfully." << std::endl;
        std::cout << "wire_tree entries = "
                  << tw->GetEntries()
                  << std::endl;
    }

    if (!tt)
    {
        std::cerr << "ERROR: no track_tree: " << treeTrackWire << std::endl;
        return;
    }
    else
    {
        std::cout << "track_tree loaded successfully." << std::endl;
        std::cout << "track_tree entries = "
                  << tt->GetEntries()
                  << std::endl;
    }

    if (tw && !can_read_wire_tree(tw))
    {
        std::cerr << "WARNING: wire_tree exists, but does not have the expected branches. "
                  << "I will ignore ADC and use hits only."
                  << std::endl;
        tw = nullptr;
    }

    if (!can_read_track_tree(tt))
    {
        std::cerr << "ERROR: track_tree does not have the expected branches. "
                  << "Cannot draw hits."
                  << std::endl;
        return;
    }

    TTree* tb = nullptr;

    if (!fbeam.IsZombie())
    {
        tb = dynamic_cast<TTree*>(fbeam.Get("beamInfo/beam_tree"));

        if (!tb)
        {
            tb = dynamic_cast<TTree*>(fbeam.Get("beam_tree"));
        }

        if (!tb)
        {
            std::cerr << "WARNING: no beam_tree found in beam file." << std::endl;
            std::cerr << "Try:" << std::endl;
            std::cerr << "root -l " << beamfileName << std::endl;
            std::cerr << ".ls" << std::endl;
        }
        else
        {
            std::cout << "Beam tree loaded successfully." << std::endl;
        }
    }

    TTree* tf = nullptr;

    if (!fflags.IsZombie())
    {
        tf = dynamic_cast<TTree*>(fflags.Get(treeNameFlags.c_str()));

        if (!tf)
        {
            std::cerr << "WARNING: no flags tree found: "
                      << treeNameFlags
                      << std::endl;
        }
        else
        {
            std::cout << "Flags tree loaded successfully." << std::endl;
        }
    }

    auto flagsByTrack = read_flags(tf);

    int nSelected = 0;
    int nRejected = 0;

    for (auto const& kv : flagsByTrack)
    {
        if (passes_paint_selection(kv.second)) nSelected++;
        else nRejected++;
    }

    std::cout << "Flags read: "
              << flagsByTrack.size()
              << " | selected by paint condition = "
              << nSelected
              << " | rejected = "
              << nRejected
              << std::endl;

    std::cout << "Paint selection: "
              << paint_selection_text()
              << std::endl;

    // ============================================================
    // Fast event selection and indexing
    // ============================================================
    std::set<std::pair<int, int>> eventsFromFlags =
        collect_paint_selection_events_from_flags(flagsByTrack);

    std::set<std::pair<int, int>> const* allowedEventsForIndex = nullptr;

    if (onlyPlotEventsWithPaintSelection)
    {
        allowedEventsForIndex = &eventsFromFlags;
        std::cout << "Events passing paint selection in flags: "
                  << eventsFromFlags.size()
                  << std::endl;
    }

    EntryIndex wireIndex;
    if (tw)
    {
        wireIndex = build_event_index_int(tw, "wire_tree", allowedEventsForIndex);
    }

    EntryIndex trackIndex = build_event_index_int(tt, "track_tree", allowedEventsForIndex);
    BeamInfoMap beamMap = build_beam_info_map(tb, allowedEventsForIndex);

    std::set<std::pair<int, int>> events;

    if (onlyPlotEventsWithPaintSelection)
    {
        events = eventsFromFlags;
    }
    else if (!wireIndex.empty())
    {
        events = collect_events_from_index(wireIndex);
    }
    else
    {
        events = collect_events_from_index(trackIndex);
    }

    if (events.empty())
    {
        std::cerr << "ERROR: no event selected for plotting." << std::endl;
        return;
    }

    gSystem->mkdir(outBase.string().c_str(), true);

    int counter = 0;

    for (auto const& ev : events)
    {
        int run = ev.first;
        int evt = ev.second;

        if (maxEvents >= 0 && counter >= maxEvents) break;

        std::cout << "\nPlotting event "
                  << counter + 1
                  << " / "
                  << events.size()
                  << " : run="
                  << run
                  << " event="
                  << evt
                  << std::endl;

        EventKey ek{run, evt};

        static const std::vector<Long64_t> emptyEntries;

        auto itWire = wireIndex.find(ek);
        auto itTrack = trackIndex.find(ek);
        auto itBeam = beamMap.find(ek);

        std::vector<Long64_t> const& wireEntries =
            (itWire != wireIndex.end()) ? itWire->second : emptyEntries;

        std::vector<Long64_t> const& trackEntries =
            (itTrack != trackIndex.end()) ? itTrack->second : emptyEntries;

        BeamInfo beamInfo;
        if (itBeam != beamMap.end()) beamInfo = itBeam->second;

        plot_one_event(
            tw,
            tt,
            wireEntries,
            trackEntries,
            beamInfo,
            flagsByTrack,
            run,
            evt,
            outBase,
            useT0Position,
            0.0,
            onlyPlotEventsWithPaintSelection
        );

        counter++;
    }

    std::cout << "\nSaved plots in: "
              << outBase.string()
              << std::endl;
}

// ======================================================================
// Short wrapper
// ======================================================================
void my_plotevent_t0()
{
    // -1 = all events
    // true  = place hits at the T0-shifted position
    // false = standard event-display position, raw hitTime

    // third argument:
    // false = save all events
    // true  = save only events with at least one track/slice passing the paint selection
    my_plotevents_all(-1, false, true);

    // To test only the first 10 events in T0 mode, saving all events:
    // my_plotevents_all(10, true, false);

    // To test only the first 10 standard events, only with paint_selection:
    // my_plotevents_all(10, false, true);
}