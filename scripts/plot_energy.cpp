#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TDirectory.h"
#include "TPaveText.h"
#include "TText.h"
#include "TROOT.h"

#include <iostream>
#include <algorithm>
#include <vector>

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
// Quebra o corte em varias linhas para caber no plot
// --------------------------------------------------
std::vector<TString> splitCutForPlot(TString cut, int maxLen = 85)
{
    cut.ReplaceAll("&&", " && ");

    std::vector<TString> parts;
    TString current = "";

    TObjArray* tokens = cut.Tokenize("&&");

    for (int i = 0; i < tokens->GetEntries(); i++) {
        TString piece = ((TObjString*)tokens->At(i))->GetString();
        piece = piece.Strip(TString::kBoth);

        if (piece.Length() == 0) continue;

        TString candidate = current;
        if (candidate.Length() > 0) candidate += " && ";
        candidate += piece;

        if (candidate.Length() > maxLen && current.Length() > 0) {
            parts.push_back(current);
            current = piece;
        } else {
            current = candidate;
        }
    }

    if (current.Length() > 0) {
        parts.push_back(current);
    }

    delete tokens;
    return parts;
}

// --------------------------------------------------
// Macro principal
// --------------------------------------------------
void plot_energy(const char* filename = "/home/gabriel/Documents/protodune/light_matching_ML/flags/pions_apa1/flags_pion.root")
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

    // Para evitar conflito se rodar a macro varias vezes na mesma sessao
    gROOT->cd();
    if (gROOT->FindObject("h_neg")) delete gROOT->FindObject("h_neg");
    if (gROOT->FindObject("h_pos")) delete gROOT->FindObject("h_pos");

    // --------------------------------------------------
    // Expressao de energia
    // --------------------------------------------------
    const char* expr = //"Energy";
       "((0.85*charge + light/(0.45*vis_light))*19.6e-6)";

    // --------------------------------------------------
    // Corte comum
    // Mude aqui e ele muda automaticamente no plot
    // --------------------------------------------------
    TString cut_common =
        "scoreData>0.5 && vis>0 && abs(flashTime)<10 && zmax>400 && zmin<50 && ymax<550 && ymin>50" ;

    TString cut_neg = cut_common + " && d<0";
    TString cut_pos = cut_common + " && d>0";

    // --------------------------------------------------
    // Histogramas
    // --------------------------------------------------
    TH1D* h_neg = new TH1D("h_neg", "", 300, 0, 15e3);
    TH1D* h_pos = new TH1D("h_pos", "", 300, 0, 15e3);

    h_neg->Sumw2();
    h_pos->Sumw2();

    treeTML->Draw(Form("%s>>h_neg", expr), cut_neg, "goff");
    treeTML->Draw(Form("%s>>h_pos", expr), cut_pos, "goff");

    double int_neg = h_neg->Integral();
    double int_pos = h_pos->Integral();

    if (int_neg > 0) h_neg->Scale(1.0 / int_neg);
    if (int_pos > 0) h_pos->Scale(1.0 / int_pos);

    // --------------------------------------------------
    // Estilo
    // --------------------------------------------------
    h_neg->SetLineColor(kBlue + 1);
    h_neg->SetLineWidth(3);

    h_pos->SetLineColor(kRed + 1);
    h_pos->SetLineWidth(3);

    h_neg->SetTitle("");
    h_neg->GetXaxis()->SetTitle("Reconstructed energy (Q+L/vis)[MeV]");
    h_neg->GetYaxis()->SetTitle("Normalized entries");

    h_neg->GetXaxis()->SetTitleSize(0.045);
    h_neg->GetYaxis()->SetTitleSize(0.045);
    h_neg->GetXaxis()->SetLabelSize(0.04);
    h_neg->GetYaxis()->SetLabelSize(0.04);

    double max_y = std::max(h_neg->GetMaximum(), h_pos->GetMaximum());
    h_neg->SetMaximum(1.25 * max_y);

    // --------------------------------------------------
    // Canvas
    // --------------------------------------------------
    TCanvas* c = new TCanvas("c", "c", 950, 780);
    c->SetGrid();
    c->SetTopMargin(0.24);

    h_neg->Draw("hist");
    h_pos->Draw("hist same");

    // --------------------------------------------------
    // Titulo + cortes dinamicos
    // --------------------------------------------------
    TPaveText* titleBox = new TPaveText(0.08, 0.78, 0.92, 0.98, "NDC");
    titleBox->SetBorderSize(0);
    titleBox->SetFillStyle(0);
    titleBox->SetTextAlign(22);

    TText* title = titleBox->AddText("File 5 GeV");
    title->SetTextFont(62);
    title->SetTextSize(0.040);

    TText* cutTitle = titleBox->AddText("Cuts:");
    cutTitle->SetTextFont(62);
    cutTitle->SetTextSize(0.026);

    std::vector<TString> cutLines = splitCutForPlot(cut_common, 85);

    for (auto& line : cutLines) {
        TText* txt = titleBox->AddText(line.Data());
        txt->SetTextSize(0.021);
    }

    TText* comp = titleBox->AddText("Comparison: d < 0 vs d > 0");
    comp->SetTextSize(0.023);

    titleBox->Draw();

    // --------------------------------------------------
    // Legenda
    // --------------------------------------------------
    TLegend* leg = new TLegend(0.62, 0.66, 0.88, 0.78);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.035);
    leg->AddEntry(h_neg, Form("d < 0 beam side, N = %.0f", int_neg), "l");
    leg->AddEntry(h_pos, Form("d > 0, N = %.0f", int_pos), "l");
    leg->Draw();

    std::cout << "Eventos d<0: " << int_neg << std::endl;
    std::cout << "Eventos d>0: " << int_pos << std::endl;

}