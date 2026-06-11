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

// 1 TPC tick = 512 ns
// 1 PDS tick = 16 ns

int hit_color = kBlack;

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

struct TrackHits
{
    double length = 0.0;

    std::vector<float> x[8][3]; // wire
    std::vector<float> y[8][3]; // tick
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


// ======================================================================
// Plota UM evento
// ======================================================================
void plot_one_event(
    TTree* tw,
    TTree* tt,
    TTree* tb,
    int runSel,
    int evtSel,
    fs::path outDirPath,
    float lengthCut = 0.0
)
{
    float thrPlane[3] = {50.0, 50.0, 18.0};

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
    // Primeiro loop: achar tamanho dos histogramas
    // ============================================================
    {
        TTreeReader r1(tw);

        TTreeReaderValue<int> run(r1, "run");
        TTreeReaderValue<int> evt(r1, "event");

        TTreeReaderValue<std::vector<int>> tpc(r1, "tpc");
        TTreeReaderValue<std::vector<int>> plane(r1, "plane");
        TTreeReaderValue<std::vector<int>> wire(r1, "wire");
        TTreeReaderValue<std::vector<short>> adc(r1, "adc");

        while (r1.Next())
        {
            if (*run != runSel || *evt != evtSel) continue;

            int nTicks = (int)adc->size();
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

                maxWire[T][P] = std::max(maxWire[T][P], W);
                maxTick[T][P] = std::max(maxTick[T][P], nTicks);
            }
        }
    }

    // ============================================================
    // Criar histogramas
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
                " - TPC " + std::to_string(T) +
                " Plane " + std::to_string(P) +
                ";wire;tick;ADC";

            h[T][P] = new TH2F(
                name.c_str(),
                title.c_str(),
                nX, 0, nX,
                nY, 0, nY
            );
        }
    }

    // ============================================================
    // Segundo loop: preencher event display
    // ============================================================
    {
        TTreeReader r2(tw);

        TTreeReaderValue<int> run(r2, "run");
        TTreeReaderValue<int> evt(r2, "event");

        TTreeReaderValue<std::vector<int>> tpc(r2, "tpc");
        TTreeReaderValue<std::vector<int>> plane(r2, "plane");
        TTreeReaderValue<std::vector<int>> wire(r2, "wire");
        TTreeReaderValue<std::vector<short>> adc(r2, "adc");

        while (r2.Next())
        {
            if (*run != runSel || *evt != evtSel) continue;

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

    // ============================================================
    // Ler hits do track_tree
    // ============================================================
    std::unordered_map<TrackKey, TrackHits, TrackKeyHash> hitsByTrack;

    {
        TTreeReader rH(tt);

        TTreeReaderValue<int> runH(rH, "run");
        TTreeReaderValue<int> evtH(rH, "event");

        TTreeReaderValue<double> lengthH(rH, "length");
        TTreeReaderValue<int> trackID(rH, "trackID");
        TTreeReaderValue<int> tracktype(rH, "type");

        TTreeReaderValue<std::vector<float>> hitTime(rH, "hitTime");
        TTreeReaderValue<std::vector<int>> hitTPC(rH, "hitTPC");
        TTreeReaderValue<std::vector<int>> hitPlane(rH, "hitPlane");
        TTreeReaderValue<std::vector<int>> hitWire(rH, "hitWire");

        while (rH.Next())
        {
            if (*runH != runSel || *evtH != evtSel) continue;
            if (*lengthH < lengthCut) continue;

            TrackKey k{*runH, *evtH, *trackID, *tracktype};

            auto& th = hitsByTrack[k];
            th.length = *lengthH;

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

                th.x[T][P].push_back((float)W);
                th.y[T][P].push_back(tick);
            }
        }
    }

    // ============================================================
    // Ler beam info do beam_tree
    // ============================================================
    BeamInfo beamInfo = get_beam_info(tb, runSel, evtSel);

    std::cout << "Run " << runSel
              << " Event " << evtSel
              << " | tracks com hits: "
              << hitsByTrack.size()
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

    for (int T = 0; T < 8; ++T)
    {
        if (T == 0 || T == 3 || T == 4 || T == 7) continue;

        bool hasAny = false;

        for (int P = 0; P < 3; ++P)
        {
            if (h[T][P]) hasAny = true;
        }

        if (!hasAny) continue;

        TCanvas c(
            Form("c_run%d_evt%d_tpc%d", runSel, evtSel, T),
            Form("Run %d Event %d TPC %d", runSel, evtSel, T),
            1600,
            1300
        );

        c.SetBatch(kTRUE);

        std::vector<TGraph*> graphsToDelete;
        std::vector<TLegend*> legendsToDelete;
        std::vector<TH2F*> emptyHistsToDelete;

        // ====================================================
        // Pads: topo = legenda global, abaixo = C, V, U
        // ====================================================
        TPad* headerPad = new TPad(
            Form("header_run%d_evt%d_tpc%d", runSel, evtSel, T),
            "",
            0.0, 0.90,
            1.0, 1.0
        );

        TPad* plotPads[3];

        plotPads[2] = new TPad(
            Form("padC_run%d_evt%d_tpc%d", runSel, evtSel, T),
            "",
            0.0, 0.60,
            1.0, 0.90
        );

        plotPads[1] = new TPad(
            Form("padV_run%d_evt%d_tpc%d", runSel, evtSel, T),
            "",
            0.0, 0.30,
            1.0, 0.60
        );

        plotPads[0] = new TPad(
            Form("padU_run%d_evt%d_tpc%d", runSel, evtSel, T),
            "",
            0.0, 0.00,
            1.0, 0.30
        );

        headerPad->Draw();
        plotPads[2]->Draw();
        plotPads[1]->Draw();
        plotPads[0]->Draw();

        // ====================================================
        // Legenda global no topo
        // ====================================================
        headerPad->cd();

        headerPad->SetFillColor(kWhite);
        headerPad->SetBorderMode(0);
        headerPad->SetTopMargin(0.02);
        headerPad->SetBottomMargin(0.02);
        headerPad->SetLeftMargin(0.02);
        headerPad->SetRightMargin(0.02);

        auto* legTop = new TLegend(0.02, 0.08, 0.98, 0.92);
        legTop->SetBorderSize(1);
        legTop->SetFillColor(kWhite);
        legTop->SetFillStyle(1001);
        legTop->SetTextSize(0.17);
        legTop->SetNColumns(4);

        double xxTop[1] = {0.0};
        double yyTop[1] = {0.0};

        auto* gHitsTop = new TGraph(1, xxTop, yyTop);
        gHitsTop->SetMarkerStyle(20);
        gHitsTop->SetMarkerColor(hit_color);
        gHitsTop->SetMarkerSize(0.8);

        legTop->AddEntry(gHitsTop, "track hits", "P");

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
                Form("TOF = %.2f, chan = %d",
                     beamInfo.tof,
                     beamInfo.tof_chan),
                ""
            );

            legTop->AddEntry(
                (TObject*)nullptr,
                Form("matched = %d, N tracks = %d",
                     (int)beamInfo.is_matched,
                     beamInfo.n_beam_tracks),
                ""
            );

            legTop->AddEntry(
                (TObject*)nullptr,
                Form("Trigger = %d", beamInfo.timing_trigger),
                ""
            );

            legTop->AddEntry(
                (TObject*)nullptr,
                Form("HP CKov = %d, LP CKov = %d",
                     beamInfo.high_pressure_ckov,
                     beamInfo.low_pressure_ckov),
                ""
            );

            std::string ptxt =
                "p_{beam} = " + format_double_vector(beamInfo.reco_beam_momenta);

            legTop->AddEntry(
                (TObject*)nullptr,
                ptxt.c_str(),
                ""
            );

            std::string tofsTxt =
                "multi TOF = " + format_double_vector(beamInfo.multiple_tofs);

            legTop->AddEntry(
                (TObject*)nullptr,
                tofsTxt.c_str(),
                ""
            );

            std::string tofChTxt =
                "TOF chans = " + format_int_vector(beamInfo.multiple_tof_chans);

            legTop->AddEntry(
                (TObject*)nullptr,
                tofChTxt.c_str(),
                ""
            );
        }

        legTop->Draw();

        graphsToDelete.push_back(gHitsTop);
        legendsToDelete.push_back(legTop);

        // ====================================================
        // Desenhar os 3 planos
        // ====================================================
        for (int P = 0; P < 3; ++P)
        {
            plotPads[P]->cd();

            gPad->SetLeftMargin(0.08);
            gPad->SetRightMargin(0.12);
            gPad->SetBottomMargin(0.12);
            gPad->SetTopMargin(0.10);

            if (h[T][P])
            {
                h[T][P]->SetTitle(
                    Form(
                        "Run %d Event %d - TPC %d Plane %s;wire;tick;ADC",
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
                auto* empty = new TH2F(
                    Form("empty_run%d_evt%d_tpc%d_p%d", runSel, evtSel, T, P),
                    "No data;wire;tick;ADC",
                    10, 0, 10,
                    10, 0, 10
                );

                empty->Draw();
                emptyHistsToDelete.push_back(empty);
            }

            // overlay dos hits
            for (auto const& kv : hitsByTrack)
            {
                TrackHits const& th = kv.second;

                auto const& vx = th.x[T][P];
                auto const& vy = th.y[T][P];

                if (vx.empty()) continue;

                auto* gr = new TGraph(
                    (int)vx.size(),
                    vx.data(),
                    vy.data()
                );

                gr->SetMarkerStyle(20);
                gr->SetMarkerSize(0.35);
                gr->SetMarkerColor(hit_color);
                gr->Draw("P SAME");

                graphsToDelete.push_back(gr);
            }
        }

        c.SaveAs(
            Form(
                "%s/run_%d_event_%d_tpc_%d.png",
                outDir.c_str(),
                runSel,
                evtSel,
                T
            )
        );

        for (auto* gr : graphsToDelete) delete gr;
        for (auto* lg : legendsToDelete) delete lg;
        for (auto* he : emptyHistsToDelete) delete he;
    }

    for (int T = 0; T < 8; ++T)
    {
        for (int P = 0; P < 3; ++P)
        {
            if (h[T][P]) delete h[T][P];
        }
    }
}


// ======================================================================
// Plota TODOS os eventos existentes no wire_tree
// ======================================================================
void my_plotevents_all(int maxEvents = -1)
{
    gROOT->SetBatch(kTRUE);

    std::string fileName =
        "Data/pion/28774/np04hd_raw_run028774_0000_dataflow0_datawriter_0_20240819T135059_reco_myAnalyserWire.root";

    std::string beamfileName =
        "Data/pion/28774/np04hd_raw_run028774_0000_dataflow0_datawriter_0_20240819T135059_reco_BeamInfo.root";

    std::string treeNameWire  = "waveAna/wire_tree";
    std::string treeTrackWire = "waveAna/track_tree";

    fs::path inPath(fileName);

    fs::path outBase =
        inPath.has_parent_path()
        ? inPath.parent_path() / "plots_event_display_hits"
        : fs::path("plots_event_display_hits");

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

    auto* tw = dynamic_cast<TTree*>(f.Get(treeNameWire.c_str()));
    auto* tt = dynamic_cast<TTree*>(f.Get(treeTrackWire.c_str()));

    if (!tw)
    {
        std::cerr << "ERROR: no wire_tree: " << treeNameWire << std::endl;
        return;
    }

    if (!tt)
    {
        std::cerr << "ERROR: no track_tree: " << treeTrackWire << std::endl;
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

    // ============================================================
    // Coletar todos os eventos existentes no wire_tree
    // ============================================================
    std::set<std::pair<int, int>> events;

    {
        TTreeReader rE(tw);

        TTreeReaderValue<int> run(rE, "run");
        TTreeReaderValue<int> evt(rE, "event");

        while (rE.Next())
        {
            events.insert({*run, *evt});
        }
    }

    std::cout << "Eventos encontrados no wire_tree: "
              << events.size()
              << std::endl;

    gSystem->mkdir(outBase.string().c_str(), true);

    int counter = 0;

    for (auto const& ev : events)
    {
        int run = ev.first;
        int evt = ev.second;

        if (maxEvents >= 0 && counter >= maxEvents) break;

        std::cout << "\nPlotando evento "
                  << counter + 1
                  << " / "
                  << events.size()
                  << " : run="
                  << run
                  << " event="
                  << evt
                  << std::endl;

        plot_one_event(
            tw,
            tt,
            tb,
            run,
            evt,
            outBase,
            0.0
        );

        counter++;
    }

    std::cout << "\nSaved plots in: "
              << outBase.string()
              << std::endl;
}


// ======================================================================
// Wrapper curto
// ======================================================================
void my_plotevent_simple()
{
    // -1 = todos os eventos
    my_plotevents_all(-1);

    // Para testar só os primeiros 10 eventos:
    // my_plotevents_all(10);
}