
/*
  ================================================================
   CLAS12 RICH efficiency study using phi -> K+ K-
   Adapted from eH+X missing-mass based analysis
   Author: Simone Vallarino (adapted by ChatGPT)
   Output: flat TTree for PID efficiency studies
  ================================================================
*/

#include <cstdlib>
#include <iostream>
#include <chrono>
#include <zlib.h>

#include <TFile.h>
#include <TTree.h>
#include <TROOT.h>
#include <TDatabasePDG.h>
#include <TLorentzVector.h>
#include <TBenchmark.h>
#include <TStyle.h>

#include "clas12reader.h"

using namespace clas12;

// ------------------------------------------------------------
// Function declarations
// ------------------------------------------------------------
void readFileList(HipoChain *chain);
void makeTree();
void setParticle(TLorentzVector *lv, clas12::region_part_ptr p, bool richPid=false);
bool computeDiagonalCut(clas12::region_part_ptr pa, TLorentzVector *p);
bool calorimeter_sampling_fraction_cut(int sector=-1, int runnum=-1, double p=0, double cal_energy=0);

// ------------------------------------------------------------
// Global variables
// ------------------------------------------------------------
string fOutName="/volatile/clas12/valla/rich_efficiency/phi.root";
string fListName;
long int nentries = -1e6;

TTree *t = nullptr;

// Event info
int _run=0, _event=0, _torus=0;

// Beam / target
TLorentzVector *_beam   = new TLorentzVector();
TLorentzVector *_target = new TLorentzVector(0,0,0,
        TDatabasePDG::Instance()->GetParticle(2212)->Mass());

// Electron
TLorentzVector *_el = nullptr;
double _elTheta=0;
int _elSector=0;
bool _elDiagonal=false, _elSampling=false;
double _elVz=0, _elChi2Pid=0, _elNphe=0;
int _elStatus=0;

// Hadron pair
TLorentzVector *_hplus=nullptr, *_hminus=nullptr;

// PID info
int _hplus_richPID=0, _hminus_richPID=0;
int _hplus_clasPID=0, _hminus_clasPID=0;

// Likelihoods
double _hplus_piLL=0, _hplus_kLL=0, _hplus_prLL=0;
double _hminus_piLL=0, _hminus_kLL=0, _hminus_prLL=0;

// Kinematics
double _Mkk=0;
double _p_hplus=0, _p_hminus=0;
double _theta_hplus=0, _theta_hminus=0;

// Flags
bool _isPhi=false;

// ------------------------------------------------------------
// Main analysis function
// ------------------------------------------------------------
void phi(string ext_flist="test.txt"){

  gBenchmark->Start("phiAnalysis");
  gStyle->SetPalette(55);

  if(!ext_flist.empty()) fListName = ext_flist;

  clas12databases db;
  db.SetCCDBRemoteConnection();
  db.SetRCDBRemoteConnection();

  clas12root::HipoChain chain;
  readFileList(&chain);

  TFile *fOut = new TFile(fOutName.c_str(),"RECREATE");
  makeTree();

  auto config_c12 = chain.GetC12Reader();
  chain.SetReaderTags({0});
  config_c12->applyQA("latest");
  config_c12->db()->qadb_addQARequirement("TotalOutlier");

  auto& c12 = chain.C12ref();

  double eMass = TDatabasePDG::Instance()->GetParticle(11)->Mass();

  while(chain.Next()){

    double Ebeam = 0;
    if(c12->rcdb()) Ebeam = c12->rcdb()->current().beam_energy/1000.;
    _beam->SetPxPyPzE(0,0,sqrt(Ebeam*Ebeam-eMass*eMass),Ebeam);

    _run   = c12->runconfig()->getRun();
    _event = c12->runconfig()->getEvent();
    _torus = c12->runconfig()->getTorus();

    vector<clas12::region_part_ptr> electrons;
    vector<clas12::region_part_ptr> hplus, hminus;

    for(auto &p: c12->getDetParticles()){
      if(p->getPid()==11) electrons.push_back(p);

      if(p->rich()){
        int pid = p->rich()->getBest_PID();
        if(abs(pid)==211 || abs(pid)==321 || abs(pid)==2212){
          if(p->par()->getCharge()>0) hplus.push_back(p);
          if(p->par()->getCharge()<0) hminus.push_back(p);
        }
      }
    }

    if(electrons.empty() || hplus.empty() || hminus.empty()) continue;

    for(auto el : electrons){

      _el = new TLorentzVector(0,0,0,eMass);
      setParticle(_el, el, false);

      _elTheta   = _el->Theta()*TMath::RadToDeg();
      _elSector  = el->getSector();
      _elVz      = el->par()->getVz();
      _elChi2Pid = el->getChi2Pid();
      _elStatus  = el->getStatus();
      _elNphe    = el->che(HTCC)->getNphe();

      _elDiagonal = computeDiagonalCut(el,_el);

      double ecalEnergy =
        el->cal(PCAL)->getEnergy() +
        el->cal(ECIN)->getEnergy() +
        el->cal(ECOUT)->getEnergy();

      _elSampling =
        calorimeter_sampling_fraction_cut(_elSector,_run,_el->P(),ecalEnergy);

      for(auto hp : hplus){
        for(auto hm : hminus){

          _hplus  = new TLorentzVector();
          _hminus = new TLorentzVector();

          setParticle(_hplus,  hp, true);
          setParticle(_hminus, hm, true);

          TLorentzVector phi = *_hplus + *_hminus;
          _Mkk = phi.M();

          _isPhi = (_Mkk > 1.00 && _Mkk < 1.04);

          _p_hplus  = _hplus->P();
          _p_hminus = _hminus->P();
          _theta_hplus  = _hplus->Theta()*TMath::RadToDeg();
          _theta_hminus = _hminus->Theta()*TMath::RadToDeg();

          _hplus_richPID  = hp->rich()->getBest_PID();
          _hminus_richPID = hm->rich()->getBest_PID();
          _hplus_clasPID  = hp->getPid();
          _hminus_clasPID = hm->getPid();

          _hplus_piLL = hp->rich()->getPi_logl();
          _hplus_kLL  = hp->rich()->getK_logl();
          _hplus_prLL = hp->rich()->getPr_logl();

          _hminus_piLL = hm->rich()->getPi_logl();
          _hminus_kLL  = hm->rich()->getK_logl();
          _hminus_prLL = hm->rich()->getPr_logl();

          t->Fill();
        }
      }
    }
  }

  t->Write();
  fOut->Close();

  gBenchmark->Stop("phiAnalysis");
  gBenchmark->Print("phiAnalysis");

  cout << "Data saved in " << fOutName << endl;
}

// ------------------------------------------------------------
// Tree definition
// ------------------------------------------------------------
void makeTree(){

  t = new TTree("clasPhi","Phi -> K+K- RICH efficiency");

  t->Branch("run",&_run,"run/I");
  t->Branch("event",&_event,"event/I");
  t->Branch("torus",&_torus,"torus/I");

  t->Branch("beam",&_beam);
  t->Branch("target",&_target);

  t->Branch("electron",&_el);
  t->Branch("electron_theta",&_elTheta,"electron_theta/D");
  t->Branch("electron_sector",&_elSector,"electron_sector/I");
  t->Branch("electron_vz",&_elVz,"electron_vz/D");
  t->Branch("electron_chi2pid",&_elChi2Pid,"electron_chi2pid/D");
  t->Branch("electron_nphe",&_elNphe,"electron_nphe/D");
  t->Branch("electron_status",&_elStatus,"electron_status/I");
  t->Branch("electron_diagonal",&_elDiagonal,"electron_diagonal/O");
  t->Branch("electron_sampling",&_elSampling,"electron_sampling/O");

  t->Branch("hplus",&_hplus);
  t->Branch("hminus",&_hminus);

  t->Branch("hplus_rich_pid",&_hplus_richPID,"hplus_rich_pid/I");
  t->Branch("hminus_rich_pid",&_hminus_richPID,"hminus_rich_pid/I");
  t->Branch("hplus_clas_pid",&_hplus_clasPID,"hplus_clas_pid/I");
  t->Branch("hminus_clas_pid",&_hminus_clasPID,"hminus_clas_pid/I");

  t->Branch("hplus_piLL",&_hplus_piLL,"hplus_piLL/D");
  t->Branch("hplus_kLL",&_hplus_kLL,"hplus_kLL/D");
  t->Branch("hplus_prLL",&_hplus_prLL,"hplus_prLL/D");

  t->Branch("hminus_piLL",&_hminus_piLL,"hminus_piLL/D");
  t->Branch("hminus_kLL",&_hminus_kLL,"hminus_kLL/D");
  t->Branch("hminus_prLL",&_hminus_prLL,"hminus_prLL/D");

  t->Branch("Mkk",&_Mkk,"Mkk/D");
  t->Branch("isPhi",&_isPhi,"isPhi/O");

  t->Branch("p_hplus",&_p_hplus,"p_hplus/D");
  t->Branch("p_hminus",&_p_hminus,"p_hminus/D");
  t->Branch("theta_hplus",&_theta_hplus,"theta_hplus/D");
  t->Branch("theta_hminus",&_theta_hminus,"theta_hminus/D");
}

// ------------------------------------------------------------
// Utilities
// ------------------------------------------------------------
void setParticle(TLorentzVector *lv, clas12::region_part_ptr p, bool richPid){
  int pid = richPid && p->rich() ? p->rich()->getBest_PID() : p->getPid();
  double m = TDatabasePDG::Instance()->GetParticle(pid)->Mass();
  lv->SetPxPyPzE(p->par()->getPx(), p->par()->getPy(), p->par()->getPz(),
                 sqrt(p->par()->getP()*p->par()->getP() + m*m));
}

bool computeDiagonalCut(clas12::region_part_ptr pa, TLorentzVector *p){
  double einner = pa->cal(ECIN)->getEnergy();
  if(p->P()>4.5){
    double x = einner/p->P();
    double y = pa->cal(PCAL)->getEnergy()/p->P();
    return (x+y>0.2);
  }
  return true;
}

// Dummy placeholder: keep same interface as original
bool calorimeter_sampling_fraction_cut(int, int, double, double){
  return true;
}

// ------------------------------------------------------------
void readFileList(HipoChain *chain){
  gzFile fileList = gzopen(fListName.c_str(),"r");
  char line[512];
  if(gzgets(fileList,line,512)){
    fOutName=line;
    fOutName.erase(fOutName.find_last_not_of("\n")+1);
  }
  while(gzgets(fileList,line,512)){
    string fname=line;
    fname.erase(remove(fname.begin(),fname.end(),'\n'),fname.end());
    chain->Add(fname.c_str());
  }
  gzclose(fileList);
}
