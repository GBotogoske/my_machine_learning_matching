#include "TFile.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TString.h"
#include "TLine.h"

#include <iostream>
#include <algorithm>

TTree* GetTreeFromFile(TFile* f)
{
    if (!f || f->IsZombie()) return nullptr;

    TTree* tree = nullptr;
    f->GetObject("treeTML", tree);
    if (tree) return tree;

    f->GetObject("waveAna/treeF", tree);
    if (tree) return tree;

    return nullptr;
}

void compare_flash_pe_normalized(
    const char* file1 = "/home/gabriel/Documents/protodune/light_matching_ML/ml_track_match_flags_MC2.root",
    const char* file2 = "/home/gabriel/Documents/protodune/light_matching_ML/ml_track_match_flags_Datanosce.root",
    const char* label1 = "MC",
    const char* label2 = "DATA"
)
{
    gStyle->SetOptStat(0);

    TFile* f1 = TFile::Open(file1, "READ");
    TFile* f2 = TFile::Open(file2, "READ");

    if (!f1 || f1->IsZombie()) {
        std::cout << "Erro ao abrir: " << file1 << std::endl;
        return;
    }
    if (!f2 || f2->IsZombie()) {
        std::cout << "Erro ao abrir: " << file2 << std::endl;
        f1->Close();
        return;
    }

    TTree* treeF1 = GetTreeFromFile(f1);
    TTree* treeF2 = GetTreeFromFile(f2);

    if (!treeF1) {
        std::cout << "Nao encontrei treeF em " << file1 << std::endl;
        f1->Close();
        f2->Close();
        return;
    }
    if (!treeF2) {
        std::cout << "Nao encontrei treeF em " << file2 << std::endl;
        f1->Close();
        f2->Close();
        return;
    }

    // deixa o range consistente com o corte
    const int nbins = 200;
    const double xmin = 10e3;
    const double xmax = 100e3;

    TH1D* h1 = new TH1D("h1", "flash.PE_CH normalizado;flash.PE_CH;Frac. de entries", nbins, xmin, xmax);
    TH1D* h2 = new TH1D("h2", "flash.PE_CH normalizado;flash.PE_CH;Frac. de entries", nbins, xmin, xmax);

    TString cut = "";//"Iteration$==10 && flash.PE_CH<100000 && flash.PE_CH>0";


    treeF1->Draw("light>>h1", cut, "goff");
    treeF2->Draw("light>>h2", cut, "goff");

    std::cout << "h1: Integral = " << h1->Integral() << "   Entries = " << h1->GetEntries() << std::endl;
    std::cout << "h2: Integral = " << h2->Integral() << "   Entries = " << h2->GetEntries() << std::endl;

    // normalizacao correta da distribuicao desenhada
    if (h1->Integral() > 0) h1->Scale(1.0 / h1->Integral());
    if (h2->Integral() > 0) h2->Scale(1.0 / h2->Integral());

    h1->SetLineColor(kRed + 1);
    h1->SetLineWidth(2);

    h2->SetLineColor(kBlue + 1);
    h2->SetLineWidth(2);

    double maxY = std::max(h1->GetMaximum(), h2->GetMaximum());
    h1->SetMaximum(1.15 * maxY);

    TCanvas* c1 = new TCanvas("c1", "Comparacao flash.PE_CH", 900, 700);
    //c1->SetLogy();
    //c1->SetLogx();
    h1->Draw("hist");
    h2->Draw("hist same");

    TLegend* leg = new TLegend(0.62, 0.75, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->AddEntry(h1, label1, "l");
    leg->AddEntry(h2, label2, "l");
    leg->Draw();

    // razao das distribuições normalizadas
    TH1D* hRatio = (TH1D*)h1->Clone("hRatio");
    hRatio->Reset();
    hRatio->SetTitle("Razao das distribuicoes normalizadas;flash.PE_CH;h1_{norm}/h2_{norm}");
    hRatio->SetLineColor(kBlack);
    hRatio->SetLineWidth(2);

    for (int ibin = 1; ibin <= h1->GetNbinsX(); ++ibin) {
        double a = h1->GetBinContent(ibin);
        double b = h2->GetBinContent(ibin);

        if (b > 0.0) hRatio->SetBinContent(ibin, a / b);
        else         hRatio->SetBinContent(ibin, 0.0);
    }

    TCanvas* c2 = new TCanvas("c2", "Razao", 900, 700);
    hRatio->SetMinimum(0.0);

    hRatio->SetMinimum(0.0);   // limite inferior do eixo Y
    hRatio->SetMaximum(3.0);   
    hRatio->Draw("hist");

    TLine* line1 = new TLine(xmin, 1.0, xmax, 1.0);
    line1->SetLineStyle(2);
    line1->SetLineColor(kRed + 1);
    line1->Draw("same");

    c1->Update();
    c2->Update();
}