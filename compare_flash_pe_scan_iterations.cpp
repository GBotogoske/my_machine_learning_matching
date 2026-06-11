#include "TFile.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TPad.h"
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
    f->GetObject("treeF", tree);
    if (tree) return tree;

    f->GetObject("waveAna/treeF", tree);
    if (tree) return tree;

    return nullptr;
}

void compare_flash_pe_scan_iterations(
    const char* file1 = "Data/data3/flags.root",
    const char* file2 = "Data/realdata3/flags.root",
    const char* label1 = "MC",
    const char* label2 = "DATA",
    const char* outdir = "figures2"
)
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);

    // cria pasta de saída
    gSystem->mkdir(outdir, true);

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

    const int nbins = 250;
    const double xmin = 100.0;
    const double xmax = 1000.0;

    for (int iter = 0; iter <= 160; ++iter) {

        TString h1name = TString::Format("h1_iter_%d", iter);
        TString h2name = TString::Format("h2_iter_%d", iter);
        TString hrname = TString::Format("hRatio_iter_%d", iter);

        TH1D* h1 = new TH1D(h1name, "", nbins, xmin, xmax);
        TH1D* h2 = new TH1D(h2name, "", nbins, xmin, xmax);

        TString cut = TString::Format("Iteration$==%d && flash.PE_CH<10000 && flash.PE_CH>0", iter);

        treeF1->Draw(TString::Format("flash.PE_CH>>%s", h1name.Data()), cut, "goff");
        treeF2->Draw(TString::Format("flash.PE_CH>>%s", h2name.Data()), cut, "goff");

        double int1 = h1->Integral();
        double int2 = h2->Integral();

        std::cout << "Iteration " << iter
                  << " | h1 Integral = " << int1
                  << " | h2 Integral = " << int2 << std::endl;

        // se um dos dois estiver vazio, pula
        if (int1 <= 0 || int2 <= 0) {
            delete h1;
            delete h2;
            continue;
        }

        h1->Scale(1.0 / int1);
        h2->Scale(1.0 / int2);

        h1->SetLineColor(kRed + 1);
        h1->SetLineWidth(2);

        h2->SetLineColor(kBlue + 1);
        h2->SetLineWidth(2);

        double maxY = std::max(h1->GetMaximum(), h2->GetMaximum());
        h1->SetMaximum(1.25 * maxY);
        h1->SetMinimum(1e-6);

        h1->SetTitle(TString::Format("Iteration %d;flash.PE_CH;Frac. de entries", iter));

        TH1D* hRatio = (TH1D*)h1->Clone(hrname);
        hRatio->Reset();
        hRatio->SetTitle(";flash.PE_CH;MC/DATA");
        hRatio->SetLineColor(kBlack);
        hRatio->SetLineWidth(2);

        for (int ibin = 1; ibin <= h1->GetNbinsX(); ++ibin) {
            double a = h1->GetBinContent(ibin);
            double b = h2->GetBinContent(ibin);

            if (b > 0.0) hRatio->SetBinContent(ibin, a / b);
            else         hRatio->SetBinContent(ibin, 0.0);
        }

        TCanvas* c = new TCanvas(TString::Format("c_iter_%d", iter),
                                 TString::Format("Iteration %d", iter), 900, 900);

        TPad* p1 = new TPad(TString::Format("p1_%d", iter), "", 0.0, 0.30, 1.0, 1.0);
        TPad* p2 = new TPad(TString::Format("p2_%d", iter), "", 0.0, 0.00, 1.0, 0.30);

        p1->SetBottomMargin(0.02);
        p1->SetLogy();

        p2->SetTopMargin(0.03);
        p2->SetBottomMargin(0.30);
        p2->SetGridy();

        p1->Draw();
        p2->Draw();

        p1->cd();
        h1->Draw("hist");
        h2->Draw("hist same");

        TLegend* leg = new TLegend(0.62, 0.75, 0.88, 0.88);
        leg->SetBorderSize(0);
        leg->AddEntry(h1, label1, "l");
        leg->AddEntry(h2, label2, "l");
        leg->Draw();

        p2->cd();
        hRatio->SetMinimum(0.0);
        hRatio->SetMaximum(3.0);

        hRatio->GetXaxis()->SetTitleSize(0.10);
        hRatio->GetXaxis()->SetLabelSize(0.09);
        hRatio->GetYaxis()->SetTitleSize(0.09);
        hRatio->GetYaxis()->SetLabelSize(0.08);
        hRatio->GetYaxis()->SetTitleOffset(0.45);
        hRatio->GetYaxis()->SetNdivisions(505);

        hRatio->Draw("hist");

        TLine* line1 = new TLine(xmin, 1.0, xmax, 1.0);
        line1->SetLineStyle(2);
        line1->SetLineColor(kRed + 1);
        line1->Draw("same");

        c->Update();

        TString outpng = TString::Format("%s/compare_flash_iter_%03d.png", outdir, iter);
        //TString outpdf = TString::Format("%s/compare_flash_iter_%03d.pdf", outdir, iter);

        c->SaveAs(outpng);
        //c->SaveAs(outpdf);

        delete line1;
        delete leg;
        delete p1;
        delete p2;
        delete c;
        delete hRatio;
        delete h1;
        delete h2;
    }

    f1->Close();
    f2->Close();
}