#include <TFile.h>
#include <TTree.h>

#include <fstream>
#include <sstream>
#include <string>
#include <iostream>

void readTxt(const char* inputFile = "input.txt",
              const char* outputFile = "output.root")
{
    std::ifstream infile(inputFile);
    if (!infile.is_open()) {
        std::cerr << "Errore: impossibile aprire " << inputFile << std::endl;
        return;
    }

    TFile *fout = new TFile(outputFile, "RECREATE");
    TTree *tree = new TTree("tree", "Tree from ASCII file");

    // -------------------------
    // Dichiarazione variabili
    // -------------------------
    Int_t   RunNumber;
    Int_t   EventNumber;
    Int_t   Helicity;

    Double_t ele_p, ele_theta, ele_phi;
    Double_t pro_p, pro_theta, pro_phi;
    Double_t Kp_p,  Kp_theta,  Kp_phi;
    Double_t Km_p,  Km_theta,  Km_phi;

    Double_t xB, Q2, W;
    Double_t phi_star;
    Double_t cos_theta, cos_varphi;
    Double_t cone_p;
    Double_t MM_ep;
    Double_t MM_eKpKm;
    Double_t t;
    Double_t tprimeMM_eKp;

    // -------------------------
    // Creazione dei branch
    // -------------------------
    tree->Branch("RunNumber",        &RunNumber,        "RunNumber/I");
    tree->Branch("EventNumber",      &EventNumber,      "EventNumber/I");
    tree->Branch("Helicity",         &Helicity,         "Helicity/I");

    tree->Branch("ele_p",     &ele_p,     "ele_p/D");
    tree->Branch("ele_theta",&ele_theta,"ele_theta/D");
    tree->Branch("ele_phi",  &ele_phi,  "ele_phi/D");

    tree->Branch("pro_p",     &pro_p,     "pro_p/D");
    tree->Branch("pro_theta",&pro_theta,"pro_theta/D");
    tree->Branch("pro_phi",  &pro_phi,  "pro_phi/D");

    tree->Branch("Kp_p",     &Kp_p,     "Kp_p/D");
    tree->Branch("Kp_theta",&Kp_theta,"Kp_theta/D");
    tree->Branch("Kp_phi",  &Kp_phi,  "Kp_phi/D");

    tree->Branch("Km_p",     &Km_p,     "Km_p/D");
    tree->Branch("Km_theta",&Km_theta,"Km_theta/D");
    tree->Branch("Km_phi",  &Km_phi,  "Km_phi/D");

    tree->Branch("xB",        &xB,        "xB/D");
    tree->Branch("Q2",        &Q2,        "Q2/D");
    tree->Branch("W",         &W,         "W/D");
    tree->Branch("phi_star", &phi_star, "phi_star/D");
    tree->Branch("cos_theta",&cos_theta,"cos_theta/D");
    tree->Branch("cos_varphi",&cos_varphi,"cos_varphi/D");
    tree->Branch("cone_p",   &cone_p,   "cone_p/D");
    tree->Branch("MM_ep",    &MM_ep,    "MM_ep/D");
    tree->Branch("MM_eKpKm", &MM_eKpKm, "MM_eKpKm/D");
    tree->Branch("t",        &t,        "t/D");
    tree->Branch("tprimeMM_eKp",&tprimeMM_eKp,"tprimeMM_eKp/D");

    // -------------------------
    // Lettura del file
    // -------------------------
    std::string line;
    Long64_t nlines = 0;

    while (std::getline(infile, line)) {

        // Salta commenti e righe vuote
        if (line.empty() || line[0] == '#')
            continue;

        std::istringstream ss(line);

        ss >> RunNumber
           >> EventNumber
           >> Helicity
           >> ele_p >> ele_theta >> ele_phi
           >> pro_p >> pro_theta >> pro_phi
           >> Kp_p  >> Kp_theta  >> Kp_phi
           >> Km_p  >> Km_theta  >> Km_phi
           >> xB >> Q2 >> W
           >> phi_star
           >> cos_theta >> cos_varphi
           >> cone_p
           >> MM_ep
           >> MM_eKpKm
           >> t
           >> tprimeMM_eKp;

        if (!ss.fail()) {
            tree->Fill();
            nlines++;
        }
    }

    std::cout << "Letti e salvati " << nlines << " eventi" << std::endl;

    fout->Write();
    fout->Close();
    infile.close();
}

