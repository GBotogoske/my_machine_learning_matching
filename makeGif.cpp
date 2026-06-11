// makeGif_twoPlots.C

#include "TFile.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TH2F.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TPad.h"

#include <iostream>
#include <vector>
#include <algorithm>

void makeGif(TString folder = "./dataflags/", TString outputGif = "two_plots.gif")
{
    gStyle->SetOptStat(0);

    std::vector<double> efield = {
        0.50, 0.44, 0.29, 0.33, 0.28,
        0.22, 0.17, 0.11, 0.06, 0.00
    };

    // 300 = 3 segundos no GIF
    const int delay = 300;

    std::vector<TString> rootFiles;

    TSystemDirectory dir("dir", folder);
    TList *files = dir.GetListOfFiles();

    if (!files) {
        std::cout << "Erro: nao consegui abrir a pasta: " << folder << std::endl;
        return;
    }

    TIter next(files);
    TSystemFile *file;

    while ((file = (TSystemFile*)next())) {
        TString fname = file->GetName();

        if (!file->IsDirectory() && fname.EndsWith(".root")) {
            rootFiles.push_back(folder + "/" + fname);
        }
    }

    std::sort(rootFiles.begin(), rootFiles.end());

    if (rootFiles.empty()) {
        std::cout << "Nenhum arquivo ROOT encontrado em: " << folder << std::endl;
        return;
    }

    std::cout << "Arquivos encontrados: " << rootFiles.size() << std::endl;

    if (rootFiles.size() != efield.size()) {
        std::cout << "Aviso: numero de arquivos ROOT = " << rootFiles.size()
                  << ", mas efield tem tamanho = " << efield.size() << std::endl;
    }

    // Remove GIF antigo
    gSystem->Unlink(outputGif);

    TCanvas *c = new TCanvas("c", "GIF", 900, 1100);

    TString cuts =
        "light>0 && length>0 && abs(d)<360 && scoreData>0.0 && length/length_corr>1";

    for (size_t i = 0; i < rootFiles.size(); i++) {

        std::cout << "Processando: " << rootFiles[i] << std::endl;

        TFile *f = TFile::Open(rootFiles[i], "READ");

        if (!f || f->IsZombie()) {
            std::cout << "  Erro abrindo arquivo. Pulando..." << std::endl;
            continue;
        }

        TTree *treeTML = nullptr;
        f->GetObject("treeTML", treeTML);

        if (!treeTML) {
            std::cout << "  Nao encontrei treeTML. Pulando..." << std::endl;
            f->Close();
            delete f;
            continue;
        }

        TString baseName = gSystem->BaseName(rootFiles[i]);

        // Exemplo:
        // 28210_flags.root -> 28210
        TString runStr = baseName;
        runStr.ReplaceAll("_flags.root", "");
        runStr.ReplaceAll(".root", "");

        // Correcao especial:
        // se o arquivo for 28209_flags.root, mostrar como RUN 29004
        if (runStr == "28209") {
            runStr = "29004";
        }

        double efieldValue = -999.0;

        if (i < efield.size()) {
            efieldValue = efield[i];
        }

        TString frameTitle;

        if (efieldValue > -900.0) {
            frameTitle = Form(
                "RUN %s   E_{field}=%.2f kV/cm",
                runStr.Data(),
                efieldValue
            );
        }
        else {
            frameTitle = Form(
                "RUN %s   E_{field}=unknown",
                runStr.Data()
            );
        }

        c->Clear();
        c->Divide(1, 2);

        // =====================================================
        // Plot de cima:
        // light / length_corr vs d
        // =====================================================
        c->cd(1);
        gPad->SetRightMargin(0.15);

        TH2F *hTop = new TH2F(
            "hTop",
            Form("%s;d;light / length", frameTitle.Data()),
            100, -360, 360,
            100, 0, 100
        );

        treeTML->Draw(
            "light/(length_corr):d>>hTop",
            cuts,
            "colz"
        );

        hTop->Draw("colz");

        // =====================================================
        // Plot de baixo:
        // light / (vis * length) vs (14/7.8) * charge / length_corr
        // =====================================================
        c->cd(2);
        gPad->SetRightMargin(0.15);

        TH2F *hBottom = new TH2F(
            "hBottom",
            Form("%s;(14/7.8) charge / length;light / (vis length)", frameTitle.Data()),
            100, 0, 100e3,
            100, 0, 100e3
        );

        treeTML->Draw(
            "light/(vis*length):(14.0/7.8)*charge/length_corr>>hBottom",
            cuts,
            "colz"
        );

        hBottom->Draw("colz");

        c->Modified();
        c->Update();

        // Adiciona frame ao GIF com 3 segundos
        c->Print(Form("%s+%d", outputGif.Data(), delay));

        delete hTop;
        delete hBottom;

        f->Close();
        delete f;
    }

    // Fecha o GIF
    c->Print(Form("%s++", outputGif.Data()));

    std::cout << "\nGIF criado: " << outputGif << std::endl;
}