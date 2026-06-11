// File: fit_beta_charge_light.cpp
//
// Run:
// root -l -q 'fit_beta_charge_light.cpp+("/home/gabriel/Documents/protodune/light_matching_ML/flags/pions_apa1/flags_pion.root")'

#include "TFile.h"
#include "TTree.h"
#include "TDirectory.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TObjArray.h"
#include "TObjString.h"

#include "Math/Factory.h"
#include "Math/Functor.h"

#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <string>

struct Row {
    double Energy = 0.0;
    double charge = 0.0;
    double light = 0.0;
    double vis = 0.0;
    double scoreData = 0.0;
    double d = 0.0;
    double length = 0.0;
};

std::vector<Row> gRows;

// --------------------------------------------------
// Procura treeTML no arquivo ou dentro de subdiretorios
// --------------------------------------------------
TTree* findTreeTML(TFile* f)
{
    TTree* t = nullptr;

    f->GetObject("treeTML", t);
    if (t) return t;

    TIter next(f->GetListOfKeys());
    TObject* obj = nullptr;

    while ((obj = next())) {
        TString name = obj->GetName();
        TObject* maybeDir = f->Get(name);

        if (maybeDir && maybeDir->InheritsFrom("TDirectory")) {
            TDirectory* dir = (TDirectory*)maybeDir;
            dir->GetObject("treeTML", t);
            if (t) return t;
        }
    }

    return nullptr;
}

// --------------------------------------------------
// Energia reconstruida com beta
// --------------------------------------------------
double calc_E_beta(const Row& r, double beta)
{
    if (beta <= 0.0) return NAN;
    if (r.vis <= 0.0) return NAN;

    const double gain_charge = 14.0 / 7.8;
    const double charge_scale = 0.85;
    const double W = 19.6e-6;

    return (
        r.charge * gain_charge * charge_scale
        + r.light / (r.vis * beta)
    ) * W;
}

// --------------------------------------------------
// Objetivo robusto
// Minimizamos log(Ecalc/Energy)^2 com corte de caudas
// --------------------------------------------------
double objective_beta(const double* par)
{
    double beta = par[0];

    if (beta <= 0.0 || !std::isfinite(beta)) {
        return 1e30;
    }

    std::vector<double> vals;
    vals.reserve(gRows.size());

    for (const auto& r : gRows) {
        if (r.Energy <= 0.0) continue;

        double Ecalc = calc_E_beta(r, beta);

        if (!std::isfinite(Ecalc)) continue;
        if (Ecalc <= 0.0) continue;

        double ratio = Ecalc / r.Energy;

        if (!std::isfinite(ratio)) continue;
        if (ratio <= 0.0) continue;

        vals.push_back(std::log(ratio));
    }

    if (vals.size() < 20) return 1e30;

    std::sort(vals.begin(), vals.end());

    // corta 10% embaixo e 10% em cima
    size_t i0 = static_cast<size_t>(0.10 * vals.size());
    size_t i1 = static_cast<size_t>(0.90 * vals.size());

    if (i1 <= i0) return 1e30;

    double obj = 0.0;
    int nused = 0;

    for (size_t i = i0; i < i1; ++i) {
        obj += vals[i] * vals[i];
        nused++;
    }

    if (nused == 0) return 1e30;

    return obj / nused;
}

// --------------------------------------------------
// Diagnostico para um beta fixo
// --------------------------------------------------
void print_ratio_for_beta(double beta)
{
    std::vector<double> ratios;
    ratios.reserve(gRows.size());

    for (const auto& r : gRows) {
        if (r.Energy <= 0.0) continue;

        double Ecalc = calc_E_beta(r, beta);

        if (!std::isfinite(Ecalc)) continue;
        if (Ecalc <= 0.0) continue;

        double ratio = Ecalc / r.Energy;

        if (std::isfinite(ratio)) ratios.push_back(ratio);
    }

    if (ratios.empty()) {
        std::cout << "No valid ratios for beta = " << beta << std::endl;
        return;
    }

    std::sort(ratios.begin(), ratios.end());

    double mean = 0.0;
    for (double x : ratios) mean += x;
    mean /= ratios.size();

    double median = ratios[ratios.size() / 2];

    double p10 = ratios[static_cast<size_t>(0.10 * ratios.size())];
    double p90 = ratios[static_cast<size_t>(0.90 * ratios.size())];

    std::cout
        << "beta = " << beta
        << " | mean Ecalc/Energy = " << mean
        << " | median = " << median
        << " | p10 = " << p10
        << " | p90 = " << p90
        << " | n = " << ratios.size()
        << std::endl;
}

// --------------------------------------------------
// Macro principal
// --------------------------------------------------
void fit_light_gain(
    const char* filename = "/home/gabriel/Documents/protodune/light_matching_ML/flags/pions_apa1/flags_pion_0.85.root",
    double beta_start = 1,
    double min_score = 0.8,
    const char* output_name = "fit_beta_charge_light_output.root"
)
{
    gStyle->SetOptStat(0);

    TFile* f = TFile::Open(filename, "READ");

    if (!f || f->IsZombie()) {
        std::cout << "Erro: nao consegui abrir o arquivo " << filename << std::endl;
        return;
    }

    TTree* treeTML = findTreeTML(f);

    if (!treeTML) {
        std::cout << "Erro: nao achei a treeTML no arquivo." << std::endl;
        f->Close();
        return;
    }

    // --------------------------------------------------
    // Checa branches
    // --------------------------------------------------
    if (!treeTML->GetBranch("Energy")) {
        std::cout << "Erro: branch Energy nao existe." << std::endl;
        return;
    }

    if (!treeTML->GetBranch("charge")) {
        std::cout << "Erro: branch charge nao existe." << std::endl;
        return;
    }

    if (!treeTML->GetBranch("light")) {
        std::cout << "Erro: branch light nao existe." << std::endl;
        return;
    }

    bool has_vis_light = treeTML->GetBranch("vis_light");
    bool has_vis = treeTML->GetBranch("vis");

    if (!has_vis_light && !has_vis) {
        std::cout << "Erro: nao achei vis_light nem vis." << std::endl;
        return;
    }

    if (!treeTML->GetBranch("scoreData")) {
        std::cout << "Erro: branch scoreData nao existe." << std::endl;
        return;
    }

    // --------------------------------------------------
    // Branch addresses
    // --------------------------------------------------
    double Energy = 0.0;
    double charge = 0.0;
    double light = 0.0;
    double vis_light = 0.0;
    double scoreData = 0.0;
    double d = 0.0;
    double length = 0.0;

    treeTML->SetBranchAddress("Energy", &Energy);
    treeTML->SetBranchAddress("charge", &charge);
    treeTML->SetBranchAddress("light", &light);
    treeTML->SetBranchAddress("scoreData", &scoreData);

    if (has_vis_light) {
        treeTML->SetBranchAddress("vis_light", &vis_light);
    } else {
        treeTML->SetBranchAddress("vis", &vis_light);
    }

    bool has_d = treeTML->GetBranch("d");
    if (has_d) treeTML->SetBranchAddress("d", &d);

    bool has_length = treeTML->GetBranch("length");
    if (has_length) treeTML->SetBranchAddress("length", &length);

    // --------------------------------------------------
    // Lê entradas selecionadas
    // --------------------------------------------------
    gRows.clear();

    Long64_t nentries = treeTML->GetEntries();

    Long64_t n_pass = 0;
    Long64_t n_bad = 0;

    for (Long64_t i = 0; i < nentries; ++i) {
        treeTML->GetEntry(i);

        if (!(scoreData > min_score)) continue;
        if (!(vis_light > 0.0)) continue;

        if (!std::isfinite(Energy)) continue;
        if (!std::isfinite(charge)) continue;
        if (!std::isfinite(light)) continue;
        if (!std::isfinite(vis_light)) continue;

        if (Energy <= 0.0) continue;

        Row r;
        r.Energy = Energy;
        r.charge = charge;
        r.light = light;
        r.vis = vis_light;
        r.scoreData = scoreData;
        r.d = has_d ? d : 0.0;
        r.length = has_length ? length : 0.0;

        double Etest = calc_E_beta(r, beta_start);

        if (!std::isfinite(Etest) || Etest <= 0.0) {
            n_bad++;
            continue;
        }

        gRows.push_back(r);
        n_pass++;
    }

    f->Close();

    std::cout << "\n==== Input selection ====" << std::endl;
    std::cout << "File: " << filename << std::endl;
    std::cout << "Total entries: " << nentries << std::endl;
    std::cout << "Selected rows: " << gRows.size() << std::endl;
    std::cout << "Bad selected rows: " << n_bad << std::endl;
    std::cout << "Cut: scoreData > " << min_score << " && vis_light > 0" << std::endl;

    if (gRows.empty()) {
        std::cout << "Erro: nenhuma entrada selecionada." << std::endl;
        return;
    }

    std::cout << "\n==== Pre-fit diagnostics ====" << std::endl;
    print_ratio_for_beta(beta_start);

    // --------------------------------------------------
    // Fit beta
    // --------------------------------------------------
    ROOT::Math::Minimizer* min =
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad");

    ROOT::Math::Functor fun(&objective_beta, 1);

    min->SetFunction(fun);
    min->SetMaxFunctionCalls(10000);
    min->SetMaxIterations(10000);
    min->SetTolerance(1e-8);
    min->SetPrintLevel(1);

    min->SetLimitedVariable(
        0,
        "beta",
        beta_start,
        0.001,
        0.01,
        10.0
    );

    min->Minimize();

    const double* xs = min->X();
    const double* es = min->Errors();

    double best_beta = xs[0];
    double beta_err = es[0];
    double obj = min->MinValue();

    std::cout << "\n======================================" << std::endl;
    std::cout << "Best beta       = " << best_beta << " +/- " << beta_err << std::endl;
    std::cout << "Initial beta    = " << beta_start << std::endl;
    std::cout << "Objective       = " << obj << std::endl;
    std::cout << "======================================\n" << std::endl;

    std::cout << "\n==== Post-fit diagnostics ====" << std::endl;
    print_ratio_for_beta(best_beta);

    // --------------------------------------------------
    // Histogramas
    // --------------------------------------------------
    TH1D* h_ratio_before = new TH1D(
        "h_ratio_before",
        "E_{calc}/Energy before fit;E_{calc}/Energy;Normalized entries",
        120, 0.0, 3.0
    );

    TH1D* h_ratio_after = new TH1D(
        "h_ratio_after",
        "E_{calc}/Energy after fit;E_{calc}/Energy;Normalized entries",
        120, 0.0, 3.0
    );

    TH1D* h_energy_true = new TH1D(
        "h_energy_true",
        "Energy comparison;Energy [MeV];Normalized entries",
        120, 0.0, 10000.0
    );

    TH1D* h_energy_calc_before = new TH1D(
        "h_energy_calc_before",
        "Energy calc before fit;Energy [MeV];Normalized entries",
        120, 0.0, 10000.0
    );

    TH1D* h_energy_calc_after = new TH1D(
        "h_energy_calc_after",
        "Energy calc after fit;Energy [MeV];Normalized entries",
        120, 0.0, 10000.0
    );

    TH1D* h_ratio_after_dneg = new TH1D(
        "h_ratio_after_dneg",
        "E_{calc}/Energy after fit, d<0;E_{calc}/Energy;Normalized entries",
        120, 0.0, 3.0
    );

    TH1D* h_ratio_after_dpos = new TH1D(
        "h_ratio_after_dpos",
        "E_{calc}/Energy after fit, d>0;E_{calc}/Energy;Normalized entries",
        120, 0.0, 3.0
    );

    h_ratio_before->Sumw2();
    h_ratio_after->Sumw2();
    h_energy_true->Sumw2();
    h_energy_calc_before->Sumw2();
    h_energy_calc_after->Sumw2();
    h_ratio_after_dneg->Sumw2();
    h_ratio_after_dpos->Sumw2();

    for (const auto& r : gRows) {
        double Ebefore = calc_E_beta(r, beta_start);
        double Eafter = calc_E_beta(r, best_beta);

        if (std::isfinite(Ebefore) && Ebefore > 0.0) {
            h_ratio_before->Fill(Ebefore / r.Energy);
            h_energy_calc_before->Fill(Ebefore);
        }

        if (std::isfinite(Eafter) && Eafter > 0.0) {
            h_ratio_after->Fill(Eafter / r.Energy);
            h_energy_calc_after->Fill(Eafter);

            if (has_d) {
                if (r.d < 0.0) h_ratio_after_dneg->Fill(Eafter / r.Energy);
                if (r.d > 0.0) h_ratio_after_dpos->Fill(Eafter / r.Energy);
            }
        }

        h_energy_true->Fill(r.Energy);
    }

    auto norm = [](TH1D* h) {
        double integral = h->Integral();
        if (integral > 0.0) h->Scale(1.0 / integral);
    };

    norm(h_ratio_before);
    norm(h_ratio_after);
    norm(h_energy_true);
    norm(h_energy_calc_before);
    norm(h_energy_calc_after);
    norm(h_ratio_after_dneg);
    norm(h_ratio_after_dpos);

    // --------------------------------------------------
    // Salva output ROOT
    // --------------------------------------------------
    TFile fout(output_name, "RECREATE");

    h_ratio_before->Write();
    h_ratio_after->Write();
    h_energy_true->Write();
    h_energy_calc_before->Write();
    h_energy_calc_after->Write();
    h_ratio_after_dneg->Write();
    h_ratio_after_dpos->Write();

    TTree fit_result("fit_result", "fit_result");

    double out_beta = best_beta;
    double out_beta_err = beta_err;
    double out_beta_initial = beta_start;
    double out_objective = obj;
    double out_min_score = min_score;
    int out_nrows = (int)gRows.size();

    fit_result.Branch("beta", &out_beta, "beta/D");
    fit_result.Branch("beta_err", &out_beta_err, "beta_err/D");
    fit_result.Branch("beta_initial", &out_beta_initial, "beta_initial/D");
    fit_result.Branch("objective", &out_objective, "objective/D");
    fit_result.Branch("min_score", &out_min_score, "min_score/D");
    fit_result.Branch("nrows", &out_nrows, "nrows/I");

    fit_result.Fill();
    fit_result.Write();

    fout.Close();

    std::cout << "\nSaved ROOT output: " << output_name << std::endl;

    // --------------------------------------------------
    // Salva alguns PDFs
    // --------------------------------------------------
    TCanvas* c1 = new TCanvas("c1", "c1", 900, 700);

    h_ratio_before->SetLineColor(kBlue + 1);
    h_ratio_after->SetLineColor(kRed + 1);
    h_ratio_before->SetLineWidth(3);
    h_ratio_after->SetLineWidth(3);

    h_ratio_before->SetMaximum(
        1.25 * std::max(h_ratio_before->GetMaximum(), h_ratio_after->GetMaximum())
    );

    h_ratio_before->Draw("hist");
    h_ratio_after->Draw("hist same");

    TLegend* leg1 = new TLegend(0.58, 0.72, 0.88, 0.88);
    leg1->SetBorderSize(0);
    leg1->SetFillStyle(0);
    leg1->AddEntry(h_ratio_before, Form("Before, #beta = %.3f", beta_start), "l");
    leg1->AddEntry(h_ratio_after, Form("After, #beta = %.3f", best_beta), "l");
    leg1->Draw();

    c1->SaveAs("fit_beta_ratio_before_after.pdf");

    TCanvas* c2 = new TCanvas("c2", "c2", 900, 700);

    h_energy_true->SetLineColor(kBlack);
    h_energy_calc_after->SetLineColor(kRed + 1);
    h_energy_true->SetLineWidth(3);
    h_energy_calc_after->SetLineWidth(3);

    h_energy_true->SetMaximum(
        1.25 * std::max(h_energy_true->GetMaximum(), h_energy_calc_after->GetMaximum())
    );

    h_energy_true->Draw("hist");
    h_energy_calc_after->Draw("hist same");

    TLegend* leg2 = new TLegend(0.58, 0.72, 0.88, 0.88);
    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);
    leg2->AddEntry(h_energy_true, "Energy branch", "l");
    leg2->AddEntry(h_energy_calc_after, Form("Ecalc, #beta = %.3f", best_beta), "l");
    leg2->Draw();

    //c2->SaveAs("fit_beta_energy_comparison.pdf");

    if (has_d) {
        TCanvas* c3 = new TCanvas("c3", "c3", 900, 700);

        h_ratio_after_dneg->SetLineColor(kBlue + 1);
        h_ratio_after_dpos->SetLineColor(kRed + 1);
        h_ratio_after_dneg->SetLineWidth(3);
        h_ratio_after_dpos->SetLineWidth(3);

        h_ratio_after_dneg->SetMaximum(
            1.25 * std::max(h_ratio_after_dneg->GetMaximum(), h_ratio_after_dpos->GetMaximum())
        );

        h_ratio_after_dneg->Draw("hist");
        h_ratio_after_dpos->Draw("hist same");

        TLegend* leg3 = new TLegend(0.58, 0.72, 0.88, 0.88);
        leg3->SetBorderSize(0);
        leg3->SetFillStyle(0);
        leg3->AddEntry(h_ratio_after_dneg, "d < 0", "l");
        leg3->AddEntry(h_ratio_after_dpos, "d > 0", "l");
        leg3->Draw();

        //c3->SaveAs("fit_beta_ratio_dneg_dpos.pdf");
    }

    delete min;
}