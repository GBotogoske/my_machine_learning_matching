#include <iostream>
#include <map>
#include <tuple>
#include <vector>
#include <cmath>
#include <string>

#include "TFile.h"
#include "TTree.h"
#include "TDirectory.h"
#include "TKey.h"

constexpr double MISSING = -5.0e4;

bool valid(double x)
{
    return std::isfinite(x) && x > -4.9e4;
}

std::string make_output_name(const std::string& inputName)
{
    std::string outputName = inputName;

    size_t pos = outputName.rfind(".root");

    if (pos != std::string::npos)
        outputName.replace(pos, 5, "_byflash.root");
    else
        outputName += "_byflash.root";

    return outputName;
}

TTree* findTree(TDirectory* dir, const std::string& treeName)
{
    if (!dir) return nullptr;

    TTree* t = nullptr;
    dir->GetObject(treeName.c_str(), t);
    if (t) return t;

    TIter next(dir->GetListOfKeys());
    TKey* key = nullptr;

    while ((key = (TKey*)next())) {
        TObject* obj = key->ReadObj();

        if (obj && obj->InheritsFrom(TDirectory::Class())) {
            TTree* found = findTree((TDirectory*)obj, treeName);
            if (found) return found;
        }
    }

    return nullptr;
}

bool setBranch(TTree* t, const char* name, void* addr, bool required = true)
{
    if (!t->GetBranch(name)) {
        if (required)
            std::cerr << "ERRO: branch nao encontrada: " << name << std::endl;
        return false;
    }

    t->SetBranchAddress(name, addr);
    return true;
}

void copyVector(std::vector<double>& out, const std::vector<double>* in)
{
    out.clear();
    if (!in) return;

    out.reserve(in->size());

    for (double v : *in)
        out.push_back(v);
}

void sumVector(std::vector<double>& out, const std::vector<double>* in)
{
    if (!in) return;

    if (out.size() < in->size())
        out.resize(in->size(), 0.0);

    for (size_t i = 0; i < in->size(); i++) {
        if (valid((*in)[i]))
            out[i] += (*in)[i];
    }
}

void minVector(std::vector<double>& out, const std::vector<double>* in)
{
    if (!in) return;

    if (out.size() < in->size())
        out.resize(in->size(), MISSING);

    for (size_t i = 0; i < in->size(); i++) {
        if (!valid((*in)[i])) continue;

        if (!valid(out[i]) || (*in)[i] < out[i])
            out[i] = (*in)[i];
    }
}

void updateMin(double& current, bool& has, double x)
{
    if (!valid(x)) return;

    if (!has || x < current) {
        current = x;
        has = true;
    }
}

void updateMax(double& current, bool& has, double x)
{
    if (!valid(x)) return;

    if (!has || x > current) {
        current = x;
        has = true;
    }
}

void updateFarAbs(double& current, bool& has, double x)
{
    if (!valid(x)) return;

    if (!has || std::abs(x) > std::abs(current)) {
        current = x;
        has = true;
    }
}

void updateNearAbs(double& current, bool& has, double x)
{
    if (!valid(x)) return;

    if (!has || std::abs(x) < std::abs(current)) {
        current = x;
        has = true;
    }
}

struct FlashKey {
    int run;
    int event;
    int flashID;

    bool operator<(const FlashKey& other) const
    {
        return std::tie(run, event, flashID)
             < std::tie(other.run, other.event, other.flashID);
    }
};

struct FlashAgg {
    int run = 0;
    int event = 0;
    int flashID = -1;

    int nTracks = 0;
    int Nch = -1;

    std::vector<int> trackIDs;
    std::vector<int> types;

    double flashTime = MISSING;

    // Do flash observado
    double light = MISSING;
    std::vector<double> flashPE;

    // Somas das tracks
    double length = 0.0;
    double length_corr = 0.0;
    double charge = 0.0;
    double charge_corr = 0.0;
    double Energy = 0.0;

    // Soma da hipotese de luz
    double light_pred = 0.0;

    std::vector<double> chargePE;
    std::vector<double> LYCH;

    // dCH final = menor dCH por canal
    std::vector<double> dCH_min;

    // Scores: media simples
    double scoreData_sum = 0.0;
    int scoreData_n = 0;

    double scoreMC_sum = 0.0;
    int scoreMC_n = 0;

    int nCorrect = 0;
    int nWrong = 0;

    // vis_flash = sum(vis_i * length_i) / sum(length_i)
    double vis_length_sum = 0.0;
    double length_for_vis = 0.0;

    // Geometria agregada
    double xmin = MISSING;
    double xmax = MISSING;
    double ymin = MISSING;
    double ymax = MISSING;
    double zmin = MISSING;
    double zmax = MISSING;

    bool has_xmin = false;
    bool has_xmax = false;
    bool has_ymin = false;
    bool has_ymax = false;
    bool has_zmin = false;
    bool has_zmax = false;

    // d  = x assinado com maior |x|
    // d2 = x assinado com menor |x|
    double d = MISSING;
    double d2 = MISSING;

    bool has_d = false;
    bool has_d2 = false;
};

int by_flash()
{
    std::string inputName =
        "/home/gabriel/Documents/protodune/light_matching_ML/flags_pion.root";

    std::string outputName = make_output_name(inputName);

    std::string treeInName  = "treeTML";

    // Mantive treeOutName = treeTML, como no seu codigo.
    // Se quiser separar semanticamente, pode trocar para "treeFML".
    std::string treeOutName = "treeTML";

    std::cout << "Input  = " << inputName << std::endl;
    std::cout << "Output = " << outputName << std::endl;

    TFile* fin = TFile::Open(inputName.c_str(), "READ");

    if (!fin || fin->IsZombie()) {
        std::cerr << "ERRO: nao consegui abrir " << inputName << std::endl;
        return 1;
    }

    TTree* tin = findTree(fin, treeInName);

    if (!tin) {
        std::cerr << "ERRO: nao achei a tree " << treeInName << std::endl;
        fin->Close();
        return 1;
    }

    int run = 0;
    int event = 0;
    int trackID = 0;
    int type = 0;
    int flashID = 0;
    int isCorrect = 0;
    int Nch = 0;

    double scoreData = MISSING;
    double scoreMC = MISSING;
    double flashTime = MISSING;

    double length = MISSING;
    double length_corr = MISSING;
    double charge = MISSING;
    double charge_corr = MISSING;
    double light = MISSING;
    double light_pred = MISSING;
    double vis = MISSING;
    double Energy = MISSING;

    double d = MISSING;
    double d2 = MISSING;

    // Se essas branches nao existirem, esses valores ficam 0.
    double xmin = 0.0;
    double xmax = 0.0;
    double ymin = 0.0;
    double ymax = 0.0;
    double zmin = 0.0;
    double zmax = 0.0;

    std::vector<double>* flashPE = nullptr;
    std::vector<double>* chargePE = nullptr;
    std::vector<double>* LYCH = nullptr;
    std::vector<double>* dCH = nullptr;

    bool ok = true;

    ok &= setBranch(tin, "run", &run);
    ok &= setBranch(tin, "event", &event);
    ok &= setBranch(tin, "trackID", &trackID);
    ok &= setBranch(tin, "type", &type);
    ok &= setBranch(tin, "flashID", &flashID);

    ok &= setBranch(tin, "scoreData", &scoreData);
    setBranch(tin, "scoreMC", &scoreMC, false);
    setBranch(tin, "isCorrect", &isCorrect, false);

    ok &= setBranch(tin, "flashTime", &flashTime);

    ok &= setBranch(tin, "length", &length);
    ok &= setBranch(tin, "length_corr", &length_corr);
    ok &= setBranch(tin, "charge", &charge);
    ok &= setBranch(tin, "charge_corr", &charge_corr);
    ok &= setBranch(tin, "light", &light);
    ok &= setBranch(tin, "light_pred", &light_pred);
    ok &= setBranch(tin, "vis", &vis);
    ok &= setBranch(tin, "Nch", &Nch);

    ok &= setBranch(tin, "d", &d);
    ok &= setBranch(tin, "d2", &d2);

    // Geometria opcional.
    // Se a branch nao existir, nao entra no ok e o valor fica 0.
    setBranch(tin, "xmin", &xmin, false);
    setBranch(tin, "xmax", &xmax, false);
    setBranch(tin, "ymin", &ymin, false);
    setBranch(tin, "ymax", &ymax, false);
    setBranch(tin, "zmin", &zmin, false);
    setBranch(tin, "zmax", &zmax, false);

    setBranch(tin, "Energy", &Energy, false);

    ok &= setBranch(tin, "flashPE", &flashPE);
    ok &= setBranch(tin, "chargePE", &chargePE);
    ok &= setBranch(tin, "LYCH", &LYCH);
    ok &= setBranch(tin, "dCH", &dCH);

    if (!ok) {
        std::cerr << "ERRO: faltam branches obrigatorias." << std::endl;
        fin->Close();
        return 1;
    }

    std::map<FlashKey, FlashAgg> flashes;

    Long64_t nentries = tin->GetEntries();

    for (Long64_t i = 0; i < nentries; i++) {
        tin->GetEntry(i);

        if (flashID < 0)
            continue;

        FlashKey key{run, event, flashID};
        FlashAgg& g = flashes[key];

        if (g.nTracks == 0) {
            g.run = run;
            g.event = event;
            g.flashID = flashID;

            g.flashTime = flashTime;
            g.light = light;
            g.Nch = Nch;

            copyVector(g.flashPE, flashPE);
        }

        g.nTracks++;
        g.trackIDs.push_back(trackID);
        g.types.push_back(type);

        // Somas escalares
        if (valid(length))      g.length += length;
        if (valid(length_corr)) g.length_corr += length_corr;
        if (valid(charge))      g.charge += charge;
        if (valid(charge_corr)) g.charge_corr += charge_corr;
        if (valid(Energy))      g.Energy += Energy;

        // Light predito: soma das tracks
        if (valid(light_pred))
            g.light_pred += light_pred;

        // Vetores por canal
        sumVector(g.chargePE, chargePE);
        sumVector(g.LYCH, LYCH);

        // dCH: menor distancia por canal
        minVector(g.dCH_min, dCH);

        // Scores: media simples
        if (valid(scoreData)) {
            g.scoreData_sum += scoreData;
            g.scoreData_n++;
        }

        if (valid(scoreMC) && scoreMC >= 0.0) {
            g.scoreMC_sum += scoreMC;
            g.scoreMC_n++;
        }

        if (isCorrect == 1) g.nCorrect++;
        if (isCorrect == 0) g.nWrong++;

        // VIS USANDO LENGTH, NAO LENGTH_CORR
        if (valid(vis) && valid(length) && length > 0.0) {
            g.vis_length_sum += vis * length;
            g.length_for_vis += length;
        }

        // Se as branches nao existem, xmin/xmax/... ficam 0.
        updateMin(g.xmin, g.has_xmin, xmin);
        updateMax(g.xmax, g.has_xmax, xmax);

        updateMin(g.ymin, g.has_ymin, ymin);
        updateMax(g.ymax, g.has_ymax, ymax);

        updateMin(g.zmin, g.has_zmin, zmin);
        updateMax(g.zmax, g.has_zmax, zmax);

        updateFarAbs(g.d, g.has_d, d);
        updateNearAbs(g.d2, g.has_d2, d2);
    }

    fin->Close();

    TFile* fout = TFile::Open(outputName.c_str(), "RECREATE");

    if (!fout || fout->IsZombie()) {
        std::cerr << "ERRO: nao consegui criar " << outputName << std::endl;
        return 1;
    }

    TTree* tout = new TTree(treeOutName.c_str(), treeOutName.c_str());

    int o_run = 0;
    int o_event = 0;
    int o_flashID = 0;
    int o_nTracks = 0;
    int o_Nch = 0;

    int o_isCorrect = 0;
    int o_nCorrect = 0;
    int o_nWrong = 0;

    double o_scoreData = MISSING;
    double o_scoreMC = MISSING;
    double o_fracCorrect = MISSING;

    double o_flashTime = MISSING;

    double o_length = MISSING;
    double o_length_corr = MISSING;
    double o_charge = MISSING;
    double o_charge_corr = MISSING;
    double o_light = MISSING;
    double o_light_pred = MISSING;
    double o_vis = MISSING;
    double o_Energy = MISSING;

    double o_d = MISSING;
    double o_d2 = MISSING;

    double o_xmin = 0.0;
    double o_xmax = 0.0;
    double o_ymin = 0.0;
    double o_ymax = 0.0;
    double o_zmin = 0.0;
    double o_zmax = 0.0;

    std::vector<int> o_trackIDs;
    std::vector<int> o_types;

    std::vector<double> o_flashPE;
    std::vector<double> o_chargePE;
    std::vector<double> o_LYCH;
    std::vector<double> o_dCH;

    tout->Branch("run", &o_run, "run/I");
    tout->Branch("event", &o_event, "event/I");
    tout->Branch("flashID", &o_flashID, "flashID/I");

    tout->Branch("nTracks", &o_nTracks, "nTracks/I");
    tout->Branch("Nch", &o_Nch, "Nch/I");

    tout->Branch("trackIDs", &o_trackIDs);
    tout->Branch("types", &o_types);

    tout->Branch("scoreData", &o_scoreData, "scoreData/D");
    tout->Branch("scoreMC", &o_scoreMC, "scoreMC/D");

    tout->Branch("isCorrect", &o_isCorrect, "isCorrect/I");
    tout->Branch("nCorrect", &o_nCorrect, "nCorrect/I");
    tout->Branch("nWrong", &o_nWrong, "nWrong/I");
    tout->Branch("fracCorrect", &o_fracCorrect, "fracCorrect/D");

    tout->Branch("flashTime", &o_flashTime, "flashTime/D");

    tout->Branch("length", &o_length, "length/D");
    tout->Branch("length_corr", &o_length_corr, "length_corr/D");

    tout->Branch("charge", &o_charge, "charge/D");
    tout->Branch("charge_corr", &o_charge_corr, "charge_corr/D");

    tout->Branch("light", &o_light, "light/D");
    tout->Branch("light_pred", &o_light_pred, "light_pred/D");

    tout->Branch("vis", &o_vis, "vis/D");
    tout->Branch("Energy", &o_Energy, "Energy/D");

    tout->Branch("d", &o_d, "d/D");
    tout->Branch("d2", &o_d2, "d2/D");

    tout->Branch("xmin", &o_xmin, "xmin/D");
    tout->Branch("xmax", &o_xmax, "xmax/D");
    tout->Branch("ymin", &o_ymin, "ymin/D");
    tout->Branch("ymax", &o_ymax, "ymax/D");
    tout->Branch("zmin", &o_zmin, "zmin/D");
    tout->Branch("zmax", &o_zmax, "zmax/D");

    tout->Branch("flashPE", &o_flashPE);
    tout->Branch("chargePE", &o_chargePE);
    tout->Branch("LYCH", &o_LYCH);
    tout->Branch("dCH", &o_dCH);

    for (const auto& item : flashes) {
        const FlashAgg& g = item.second;

        o_run = g.run;
        o_event = g.event;
        o_flashID = g.flashID;

        o_nTracks = g.nTracks;
        o_Nch = g.Nch;

        o_trackIDs = g.trackIDs;
        o_types = g.types;

        o_scoreData = g.scoreData_n > 0
                    ? g.scoreData_sum / double(g.scoreData_n)
                    : MISSING;

        o_scoreMC = g.scoreMC_n > 0
                  ? g.scoreMC_sum / double(g.scoreMC_n)
                  : -1.0;

        o_nCorrect = g.nCorrect;
        o_nWrong = g.nWrong;

        o_fracCorrect = g.nTracks > 0
                      ? double(g.nCorrect) / double(g.nTracks)
                      : MISSING;

        o_isCorrect = g.nCorrect > 0 ? 1 : 0;

        o_flashTime = g.flashTime;

        o_length = g.length;
        o_length_corr = g.length_corr;

        o_charge = g.charge;
        o_charge_corr = g.charge_corr;

        // Light observado do flash: mantem igual
        o_light = g.light;

        // Light predito: soma das tracks
        o_light_pred = g.light_pred;

        // VIS FINAL USANDO LENGTH
        o_vis = g.length_for_vis > 0.0
              ? g.vis_length_sum / g.length_for_vis
              : MISSING;

        o_Energy = g.Energy;

        o_d = g.has_d ? g.d : MISSING;
        o_d2 = g.has_d2 ? g.d2 : MISSING;

        // Se nao existia no input, fica 0 na saida
        o_xmin = g.has_xmin ? g.xmin : 0.0;
        o_xmax = g.has_xmax ? g.xmax : 0.0;

        o_ymin = g.has_ymin ? g.ymin : 0.0;
        o_ymax = g.has_ymax ? g.ymax : 0.0;

        o_zmin = g.has_zmin ? g.zmin : 0.0;
        o_zmax = g.has_zmax ? g.zmax : 0.0;

        o_flashPE = g.flashPE;
        o_chargePE = g.chargePE;
        o_LYCH = g.LYCH;

        // dCH final: menor dCH por canal
        o_dCH = g.dCH_min;

        tout->Fill();
    }

    fout->cd();
    tout->Write();
    fout->Close();

    std::cout << "Arquivo salvo: " << outputName << std::endl;
    std::cout << "Entradas input : " << nentries << std::endl;
    std::cout << "Flashes output : " << flashes.size() << std::endl;

    return 0;
}