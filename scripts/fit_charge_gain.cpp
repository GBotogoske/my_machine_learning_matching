// File: fit_charge_gain.cpp
//
// Run from build directory:
//
// root -l -q '../scripts/fit_charge_gain.cpp+'
//
// or:
//
// root -l -q '../scripts/fit_charge_gain.cpp+("/home/gabriel/Documents/protodune/light_matching_ML/Data/pion/28774/*ClustersInfo.root","waveAna/treeT",20.0,1e9,-999,-1,false,"/home/gabriel/Documents/protodune/light_matching_ML/flags/pions_apa1/flags_pion.root","treeTML",0.87)'

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#include <string>
#include <set>
#include <tuple>

#include "TChain.h"
#include "TSystem.h"
#include "TFile.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TH1D.h"
#include "TGraph.h"

#include "Math/Factory.h"
#include "Math/Functor.h"

// Se precisar, descomente/adapte:
//
// #include "/home/gabriel/Documents/protodune/light_matching_ML/myMatch/qtypes.hh"
//
// Rodando dentro de build, normalmente isto basta:
// gSystem->Load("libqtypes.so");

using TrackKey = std::tuple<int, int, int, int>; // run, event, trackID, type

std::set<TrackKey> gSelectedTracks;

struct TrackData {
    int run = 0;
    int event = 0;
    int trackID = 0;
    int type = 0;

    double length = 0.0;
    double inv_length = 0.0;

    // Energia rápida:
    // E(gain) = const_term + sum_i coeff_i * exp(a_i * gain)
    double const_term = 0.0;
    std::vector<double> a;
    std::vector<double> coeff;
};

std::vector<TrackData> gTracks;

// ------------------------------------------------------------
// Constantes Modified Box
// ------------------------------------------------------------
const double W_ion = 23.6e-6; // MeV/e-
const double C1    = 0.212;
const double A_box = 0.930;

const double drift_length    = 352.937;
const double drift_speed     = 0.156461;
const double elec_atenuation = 35000.0;
const double density         = 1.396;
const double Efield          = 0.4867;

const double B_box = C1 / (density * Efield);

// ------------------------------------------------------------
// Lê seleção do treeTML
// ------------------------------------------------------------
void read_selected_tracks(
    const char* flags_file,
    const char* flags_tree_name,
    double min_score
)
{
    gSelectedTracks.clear();

    TFile f(flags_file, "READ");

    if (f.IsZombie()) {
        std::cerr << "ERROR: cannot open flags file: "
                  << flags_file << std::endl;
        return;
    }

    TTree* t = (TTree*)f.Get(flags_tree_name);

    if (!t) {
        std::cerr << "ERROR: cannot find tree: "
                  << flags_tree_name
                  << " in file "
                  << flags_file
                  << std::endl;
        return;
    }

    int run = 0;
    int event = 0;
    int trackID = 0;
    int type = 0;

    double scoreData = 0.0;
    double vis_light = 0.0;

    double Energy = 0.0;
    double length = 0.0;

    t->SetBranchAddress("run", &run);
    t->SetBranchAddress("event", &event);
    t->SetBranchAddress("trackID", &trackID);
    t->SetBranchAddress("type", &type);
    t->SetBranchAddress("scoreData", &scoreData);

    bool has_vis_light = false;

    if (t->GetBranch("vis_light")) {
        t->SetBranchAddress("vis_light", &vis_light);
        has_vis_light = true;
    } else if (t->GetBranch("vis")) {
        t->SetBranchAddress("vis", &vis_light);
        has_vis_light = true;
    } else {
        std::cerr << "WARNING: no vis_light/vis branch. "
                  << "Selection will use only scoreData."
                  << std::endl;
        vis_light = 1.0;
    }

    bool has_energy_length = false;

    if (t->GetBranch("Energy") && t->GetBranch("length")) {
        t->SetBranchAddress("Energy", &Energy);
        t->SetBranchAddress("length", &length);
        has_energy_length = true;
    }

    Long64_t n = t->GetEntries();

    Long64_t n_pass = 0;
    std::vector<double> ratios;

    for (Long64_t i = 0; i < n; ++i) {
        t->GetEntry(i);

        bool pass = true;

        pass = pass && (scoreData > min_score);

        if (has_vis_light) {
            pass = pass && (vis_light > 0.0);
        }

        if (!pass) continue;

        gSelectedTracks.insert(
            TrackKey(run, event, trackID, type)
        );

        n_pass++;

        if (has_energy_length && length > 0.0) {
            double r = Energy / (length * 2.1);
            if (std::isfinite(r)) ratios.push_back(r);
        }
    }

    std::cout << "\n==== treeTML selection ====" << std::endl;
    std::cout << "flags file       = " << flags_file << std::endl;
    std::cout << "tree             = " << flags_tree_name << std::endl;
    std::cout << "entries          = " << n << std::endl;
    std::cout << "passed rows      = " << n_pass << std::endl;
    std::cout << "unique tracks    = " << gSelectedTracks.size() << std::endl;
    std::cout << "selection        = scoreData > "
              << min_score
              << " && vis_light > 0"
              << std::endl;

    if (!ratios.empty()) {
        std::sort(ratios.begin(), ratios.end());

        double median = ratios[ratios.size() / 2];

        double mean = 0.0;
        for (double v : ratios) mean += v;
        mean /= ratios.size();

        std::cout << "treeTML mean Energy/(length*2.1)   = "
                  << mean << std::endl;

        std::cout << "treeTML median Energy/(length*2.1) = "
                  << median << std::endl;
    }
}

// ------------------------------------------------------------
// Energia rápida
// ------------------------------------------------------------
double calc_energy_fast(const TrackData& tr, double gain)
{
    double E = tr.const_term;

    for (size_t i = 0; i < tr.a.size(); ++i) {
        E += tr.coeff[i] * std::exp(tr.a[i] * gain);
    }

    return E;
}

// ------------------------------------------------------------
// Diagnóstico de dE/dx para um ganho fixo
// ------------------------------------------------------------
void print_dedx_for_gain(double gain)
{
    std::vector<double> vals;
    std::vector<double> ratios;

    vals.reserve(gTracks.size());
    ratios.reserve(gTracks.size());

    for (const auto& tr : gTracks) {
        if (tr.length <= 0.0) continue;

        double E = calc_energy_fast(tr, gain);
        if (!std::isfinite(E)) continue;

        double dedx = E * tr.inv_length;
        double ratio = E / (tr.length * 2.1);

        if (std::isfinite(dedx)) vals.push_back(dedx);
        if (std::isfinite(ratio)) ratios.push_back(ratio);
    }

    if (vals.empty()) {
        std::cout << "No valid dE/dx for gain = "
                  << gain << std::endl;
        return;
    }

    std::sort(vals.begin(), vals.end());
    std::sort(ratios.begin(), ratios.end());

    double mean = 0.0;
    for (double v : vals) mean += v;
    mean /= vals.size();

    double median = vals[vals.size() / 2];

    double rmean = 0.0;
    for (double v : ratios) rmean += v;
    rmean /= ratios.size();

    double rmedian = ratios[ratios.size() / 2];

    std::cout << "gain = " << gain
              << " | mean dE/dx = " << mean
              << " MeV/cm"
              << " | median dE/dx = " << median
              << " MeV/cm"
              << " | mean ratio = " << rmean
              << " | median ratio = " << rmedian
              << " | n = " << vals.size()
              << std::endl;
}

// ------------------------------------------------------------
// Função objetivo
// Target: E/length = 2.1 MeV/cm
// ------------------------------------------------------------
// ------------------------------------------------------------
// Função objetivo robusta
//
// Em vez de minimizar diretamente:
//     (E/length - 2.1)^2
//
// minimiza:
//
//     log(E / (length*2.1))^2
//
// cortando 10% das menores e 10% das maiores razões.
// Isso evita que poucos outliers dominem o fit.
// ------------------------------------------------------------
double chi2_gain(const double* par)
{
    const double gain = par[0];

    if (gain <= 0.0 || !std::isfinite(gain)) {
        return 1.0e30;
    }

    std::vector<double> log_ratios;
    log_ratios.reserve(gTracks.size());

    for (const auto& tr : gTracks) {

        if (tr.length <= 0.0) continue;

        double E = calc_energy_fast(tr, gain);
        double target = tr.length * 2.1;

        if (!std::isfinite(E)) continue;
        if (!std::isfinite(target)) continue;

        if (E <= 0.0) continue;
        if (target <= 0.0) continue;

        double ratio = E / target;

        if (!std::isfinite(ratio)) continue;
        if (ratio <= 0.0) continue;

        log_ratios.push_back(std::log(ratio));
    }

    if (log_ratios.size() < 20) {
        return 1.0e30;
    }

    std::sort(log_ratios.begin(), log_ratios.end());

    // Corta as caudas: 10% embaixo e 10% em cima
    size_t i0 = static_cast<size_t>(0.10 * log_ratios.size());
    size_t i1 = static_cast<size_t>(0.90 * log_ratios.size());

    if (i1 <= i0) {
        return 1.0e30;
    }

    double obj = 0.0;
    int nused = 0;

    for (size_t i = i0; i < i1; ++i) {
        obj += log_ratios[i] * log_ratios[i];
        nused++;
    }

    if (nused == 0) {
        return 1.0e30;
    }

    return obj / nused;
}

// ------------------------------------------------------------
// Main
// ------------------------------------------------------------
void fit_charge_gain(
    const char* input_pattern =
        "/home/gabriel/Documents/protodune/light_matching_ML/Data/pion/28774/*ClustersInfo.root",
    const char* tree_name = "waveAna/treeT",
    double min_length = 20.0,
    double max_length = 1.0e9,
    int wanted_type = -999,
    int max_tracks = -1,
    bool use_lifetime_corr = false,
    const char* flags_file =
        "/home/gabriel/Documents/protodune/light_matching_ML/flags/pions_apa1/flags_pion.root",
    const char* flags_tree_name = "treeTML",
    double min_score = 0.87
)
{
    gSystem->Load("libqtypes.so");

    // Se rodar fora da pasta build, use o caminho absoluto:
    // gSystem->Load("/home/gabriel/Documents/protodune/light_matching_ML/build/libqtypes.so");

    read_selected_tracks(
        flags_file,
        flags_tree_name,
        min_score
    );

    if (gSelectedTracks.empty()) {
        std::cerr << "ERROR: no selected tracks from treeTML." << std::endl;
        return;
    }

    TChain ch(tree_name);
    int nfiles = ch.Add(input_pattern);

    std::cout << "\n==== Cluster input ====" << std::endl;
    std::cout << "Files added: " << nfiles << std::endl;
    std::cout << "Entries: " << ch.GetEntries() << std::endl;

    if (ch.GetEntries() == 0) {
        std::cerr << "ERROR: no entries found." << std::endl;
        return;
    }

    TTreeReader reader(&ch);

    TTreeReaderValue<int> run(reader, "run");
    TTreeReaderValue<int> event(reader, "event");
    TTreeReaderValue<QCluster> cluster(reader, "cluster");

    gTracks.clear();
    gTracks.reserve(gSelectedTracks.size());

    Long64_t n_total = 0;
    Long64_t n_not_in_selection = 0;
    Long64_t n_bad_length = 0;
    Long64_t n_short = 0;
    Long64_t n_long = 0;
    Long64_t n_wrong_type = 0;
    Long64_t n_empty_cluster = 0;
    Long64_t n_empty_after_points = 0;
    Long64_t n_good = 0;

    Long64_t n_points_total = 0;
    Long64_t n_points_good = 0;
    Long64_t n_points_bad = 0;

    while (reader.Next()) {

        n_total++;

        const auto& cl = *cluster;

        TrackKey key(*run, *event, cl.objID, cl.type);

        if (gSelectedTracks.find(key) == gSelectedTracks.end()) {
            n_not_in_selection++;
            continue;
        }

        double length = cl.Length;

        if (!std::isfinite(length)) {
            n_bad_length++;
            continue;
        }

        if (length < min_length) {
            n_short++;
            continue;
        }

        if (length > max_length) {
            n_long++;
            continue;
        }

        int type = cl.type;

        if (wanted_type != -999 && type != wanted_type) {
            n_wrong_type++;
            continue;
        }

        if (cl.size() == 0) {
            n_empty_cluster++;
            continue;
        }

        TrackData tr;
        tr.run        = *run;
        tr.event      = *event;
        tr.trackID    = cl.objID;
        tr.type       = cl.type;
        tr.length     = length;
        tr.inv_length = 1.0 / length;

        tr.a.reserve(cl.size());
        tr.coeff.reserve(cl.size());

        for (const auto& p : cl) {

            n_points_total++;

            double q     = (double)p.q;
            double pitch = (double)p.pitch;
            double x     = (double)p.x;

            if (!std::isfinite(q) ||
                !std::isfinite(pitch) ||
                !std::isfinite(x) ||
                pitch <= 0.0) {
                n_points_bad++;
                continue;
            }

            double atten_corr = 1.0;

            if (use_lifetime_corr) {
                double drift_time = (drift_length - std::abs(x)) / drift_speed;
                if (drift_time < 0.0) drift_time = 0.0;
                atten_corr = std::exp(drift_time / elec_atenuation);
            }

            // dQdxCorr = q * gain * atten_corr
            //
            // dE = pitch * (exp(B * W_ion * q * gain * atten_corr) - A) / B
            //
            // dE = (pitch/B) * exp(a_i * gain) - pitch*A/B

            double a_i     = B_box * W_ion * q * atten_corr;
            double coeff_i = pitch / B_box;

            tr.a.push_back(a_i);
            tr.coeff.push_back(coeff_i);

            tr.const_term += -pitch * A_box / B_box;

            n_points_good++;
        }

        if (tr.a.empty()) {
            n_empty_after_points++;
            continue;
        }

        gTracks.push_back(std::move(tr));
        n_good++;

        if (max_tracks > 0 && (int)gTracks.size() >= max_tracks) {
            break;
        }
    }

    std::cout << "\n==== Selection debug ====" << std::endl;
    std::cout << "Total treeT entries       = " << n_total << std::endl;
    std::cout << "Not in treeTML selection  = " << n_not_in_selection << std::endl;
    std::cout << "Bad length                = " << n_bad_length << std::endl;
    std::cout << "Length < min_length       = " << n_short << std::endl;
    std::cout << "Length > max_length       = " << n_long << std::endl;
    std::cout << "Wrong type                = " << n_wrong_type << std::endl;
    std::cout << "Empty cluster             = " << n_empty_cluster << std::endl;
    std::cout << "Empty after point cuts    = " << n_empty_after_points << std::endl;
    std::cout << "Good tracks               = " << n_good << std::endl;

    std::cout << "\n==== Point debug ====" << std::endl;
    std::cout << "Total points              = " << n_points_total << std::endl;
    std::cout << "Good points               = " << n_points_good << std::endl;
    std::cout << "Bad points                = " << n_points_bad << std::endl;

    std::cout << "\nTracks used in fit: "
              << gTracks.size()
              << std::endl;

    if (gTracks.empty()) {
        std::cerr << "ERROR: no selected tracks matched between treeTML and treeT." << std::endl;
        return;
    }

    double gain_start = 14.0 / 7.8;

    std::cout << "\n==== Pre-fit diagnostics ====" << std::endl;
    print_dedx_for_gain(0.01);
    print_dedx_for_gain(0.1);
    print_dedx_for_gain(1.0);
    print_dedx_for_gain(gain_start);

    // --------------------------------------------------------
    // Fit gain
    // --------------------------------------------------------
    ROOT::Math::Minimizer* min =
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");

    ROOT::Math::Functor f(&chi2_gain, 1);

    min->SetFunction(f);
    min->SetMaxFunctionCalls(10000);
    min->SetMaxIterations(10000);
    min->SetTolerance(1e-6);
    min->SetPrintLevel(1);

    min->SetLimitedVariable(
        0,
        "gain",
        gain_start,
        0.001,
        1e-6,
        20.0
    );

    min->Minimize();

    const double* xs = min->X();
    const double* es = min->Errors();

    double best_gain = xs[0];
    double gain_err  = es[0];

    std::cout << "\n======================================" << std::endl;
    std::cout << "Best gain        = " << best_gain
              << " +/- " << gain_err << std::endl;
    std::cout << "Initial gain     = " << gain_start << std::endl;
    std::cout << "Objective chi2/N = " << min->MinValue() << std::endl;
    std::cout << "Lifetime corr    = " << use_lifetime_corr << std::endl;
    std::cout << "======================================\n" << std::endl;

    std::cout << "\n==== Post-fit diagnostics ====" << std::endl;
    print_dedx_for_gain(best_gain);

    // --------------------------------------------------------
    // Diagnostic plots
    // --------------------------------------------------------
    TH1D* h_dedx_before = new TH1D(
        "h_dedx_before",
        "dE/dx before gain fit;E/length [MeV/cm];Tracks",
        120, 0.0, 8.0
    );

    TH1D* h_dedx_after = new TH1D(
        "h_dedx_after",
        "dE/dx after gain fit;E/length [MeV/cm];Tracks",
        120, 0.0, 8.0
    );

    TH1D* h_ratio_before = new TH1D(
        "h_ratio_before",
        "E_{reco}/(2.1 length) before gain fit;ratio;Tracks",
        120, 0.0, 3.0
    );

    TH1D* h_ratio_after = new TH1D(
        "h_ratio_after",
        "E_{reco}/(2.1 length) after gain fit;ratio;Tracks",
        120, 0.0, 3.0
    );

    TGraph* gr = new TGraph();
    gr->SetName("gr_target_vs_reco");
    gr->SetTitle("Reco energy vs target;Target = 2.1 #times length [MeV];Reco energy [MeV]");

    int ip = 0;

    for (const auto& tr : gTracks) {

        double E_before = calc_energy_fast(tr, gain_start);
        double E_after  = calc_energy_fast(tr, best_gain);

        double target = tr.length * 2.1;

        h_dedx_before->Fill(E_before * tr.inv_length);
        h_dedx_after->Fill(E_after * tr.inv_length);

        if (target > 0.0) {
            h_ratio_before->Fill(E_before / target);
            h_ratio_after->Fill(E_after / target);
            gr->SetPoint(ip, target, E_after);
            ip++;
        }
    }

    TFile fout("fit_gain_modified_box_output.root", "RECREATE");

    h_dedx_before->Write();
    h_dedx_after->Write();
    h_ratio_before->Write();
    h_ratio_after->Write();
    gr->Write();

    TTree tout("fit_result", "fit_result");

    double out_gain = best_gain;
    double out_gain_err = gain_err;
    double out_gain_initial = gain_start;
    double out_chi2 = min->MinValue();
    int out_ntracks = (int)gTracks.size();
    int out_use_lifetime_corr = use_lifetime_corr ? 1 : 0;
    double out_min_score = min_score;

    tout.Branch("gain", &out_gain, "gain/D");
    tout.Branch("gain_err", &out_gain_err, "gain_err/D");
    tout.Branch("gain_initial", &out_gain_initial, "gain_initial/D");
    tout.Branch("chi2", &out_chi2, "chi2/D");
    tout.Branch("ntracks", &out_ntracks, "ntracks/I");
    tout.Branch("use_lifetime_corr", &out_use_lifetime_corr, "use_lifetime_corr/I");
    tout.Branch("min_score", &out_min_score, "min_score/D");

    tout.Fill();
    tout.Write();

    fout.Close();

    std::cout << "Saved: fit_gain_modified_box_output.root" << std::endl;

    delete min;
}