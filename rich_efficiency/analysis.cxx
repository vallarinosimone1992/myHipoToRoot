//TO DO 
//Check QADB words

#include <cstdlib>
#include <iostream>
#include <chrono> 
#include <zlib.h>

#include <TFile.h>
#include <TTree.h>
#include <TApplication.h>
#include <TROOT.h>
#include <TDatabasePDG.h>
#include <TLorentzVector.h>
#include <TH1.h> 
#include <TH2.h>
#include <TChain.h>
#include <TCanvas.h>
#include <TBenchmark.h>
#include <TStyle.h>
#include <TPaletteAxis.h>

#include "clas12reader.h"
//#include "HipoChain.h"


using namespace clas12;

void readFileList(HipoChain *chain);
void makeTree();
void setParticle(TLorentzVector *lv, clas12::region_part_ptr p, bool richPid=false);
void setFixedParticle(TLorentzVector *lv, clas12::region_part_ptr p, int fixedPid);
bool computeDiagonalCut(clas12::region_part_ptr pa, TLorentzVector *p);
bool calorimeter_sampling_fraction_cut(int sector=-1, int runnum=-1, double p=0, double cal_energy=0);



//Common variables
string fOutName="/volatile/clas12/valla/rich_efficiency/test.root";
string fListName;
long int nentries = -1e6;


TTree *t = nullptr;
int _run=0, _event=0, _torus=0;
int _haPid=0, _haSector=0, _elSector;

int _harPid=0, _hacPid=0;
TLorentzVector *_el=0, *_har=0, *_hac=0, *_hapi=0, *_hak=0, *_hapr=0;
TLorentzVector *_beam = new TLorentzVector(0,0,0,TDatabasePDG::Instance()->GetParticle(11)->Mass());
TLorentzVector *_target= new TLorentzVector(0,0,0,TDatabasePDG::Instance()->GetParticle(2212)->Mass());
double _elTheta, _haTheta; 
double _MMr=0, _MMc=0, _MMpi=0,_MMk=0,_MMpr=0;

double _elChi2pid=false;
double _RQ=0, _ReQ=0, _el_logl=0, _pi_logl=0, _k_logl=0, _pr_logl=0, _best_ch=0, _best_c2=0, _best_RL=0, _best_ntot=0, _haTrack_chi2=0;
vector<double> _ring_sector;
bool _elFiducialCutDC=false, _elDiagonal=false, _elSampling=false, _haFiducialCutDC=false, _richEvent=false, _kinematicFilter=false;
double _elNphe = 0;
double _elVz = 0, _haVz=0, _elChi2Pid=0, _elPCalEnergy=0, _elECInEnergy=0, _elECOutEnergy=0, _elPCallv=0, _elECInlv=0, _elECOutlv=0, _elPCallw=0, _elECInlw=0, _elECOutlw=0, _elDC1edge=0, _elDC2edge=0, _elDC3edge=0, _elTrack_chi2=0;
int _elStatus=0;
double _haChi2pid=0, _mchi2=0, _mass=0, _best_PID=0, _haDC1edge=0, _haDC2edge=0, _haDC3edge=0;
int _emilay=0, _emico=0, _enico=0, _emqua=0;


void analysis(string ext_flist="test.txt"){
  gBenchmark->Start("myAnalysis");

  gErrorIgnoreLevel=kWarning;
  gStyle->SetPalette(55);

  if(!ext_flist.empty()) fListName=ext_flist;

  clas12databases db;
  db.SetCCDBRemoteConnection();
  db.SetRCDBRemoteConnection();
  clas12root::HipoChain chain;
  readFileList(&chain);

  TFile *fOut = new TFile(fOutName.c_str(),"RECREATE");
  makeTree();
  
  
  auto config_c12=chain.GetC12Reader();
  chain.SetReaderTags({0});  //create clas12reader with just tag 0 events
  config_c12->applyQA("latest");
  config_c12->db()->qadb_addQARequirement("TotalOutlier");
  //config_c12->db()->qadb_addQARequirement("isOkForAsimmetries");


  //config_c12->addAtLeastPid(11,1);
  auto& c12=chain.C12ref();
//  if(nentries > 0) c12->setEntries(nentries);

  double eMass = TDatabasePDG::Instance()->GetParticle(11)->Mass();

  while(chain.Next()){
    double Ebeam = 10604.099609/1000;
    if(c12->rcdb()) Ebeam = c12->rcdb()->current().beam_energy/1000.;
    _beam->SetPxPyPzE(0,0,TMath::Power(Ebeam*Ebeam-eMass*eMass,.5),Ebeam);
    //_beam->SetPxPyPzE(0,0,TMath::Power(Ebeam*Ebeam-eMass*eMass,.5),Ebeam);
    _run=c12->runconfig()->getRun();
    _event=c12->runconfig()->getEvent();
    _torus =c12->runconfig()->getTorus();
    vector<clas12::region_part_ptr> electrons;
    electrons.clear();
    vector<clas12::region_part_ptr> hadrons;
    hadrons.clear();
    for(auto &p:c12->getDetParticles()){
      if(p->getPid()==11)electrons.push_back(p);
      if(p->rich() && p->rich()->getBest_PID()>200 && p->rich()->getBest_PID() < 2300) hadrons.push_back(p);
    }
    if(electrons.size() > 0 && hadrons.size()>0){
      //Loop over electrons start
      for(auto electron:electrons){
        _el->SetXYZM(0,0,0,TDatabasePDG::Instance()->GetParticle(11)->Mass());
        setParticle(_el,electron,false);
        _elTheta=atan2(sqrt(_el->Px()*_el->Px()+_el->Py()*_el->Py()),_el->Pz())*TMath::RadToDeg();
        _elSector = electron->getSector();
        _elDiagonal = computeDiagonalCut(electron,_el);
        double ecalEnergy = electron->cal(PCAL)->getEnergy()+electron->cal(ECIN)->getEnergy()+electron->cal(ECOUT)->getEnergy();
        _elSampling = calorimeter_sampling_fraction_cut(electron->getSector(), _run, _el->P(), ecalEnergy);
        _elNphe = electron->che(HTCC)->getNphe();
        _elVz = electron->par()->getVz();
        _elChi2Pid = electron->getChi2Pid();
        _elStatus = electron->getStatus();
        _elPCalEnergy = electron->cal(PCAL)->getEnergy();
        _elECInEnergy = electron->cal(ECIN)->getEnergy();
        _elECOutEnergy = electron->cal(ECOUT)->getEnergy();
        _elPCallv = electron->cal(PCAL)->getLv();
        _elECInlv = electron->cal(ECIN)->getLv();
        _elECOutlv = electron->cal(ECOUT)->getLv();
        _elPCallw = electron->cal(PCAL)->getLw();
        _elECInlw = electron->cal(ECIN)->getLw();
        _elECOutlw = electron->cal(ECOUT)->getLw();
        _elDC1edge = electron->traj(6,6)->getEdge();
        _elDC2edge = electron->traj(6,18)->getEdge();
        _elDC3edge = electron->traj(6,36)->getEdge();
        if(electron->trk(DC)) _elTrack_chi2=electron->trk(DC)->getChi2N();
        else _elTrack_chi2=100;
        for(auto hadron:hadrons)
        {//Hadrons loop start
          //Prendere tutti i valori del RICH e del EB
          _harPid=hadron->rich()->getBest_PID();
          _hacPid=hadron->getPid();
          if( abs(_harPid)!= 211 && abs(_harPid)!= 2212 && abs(_harPid)!= 321)continue;
          if( abs(_hacPid)!= 211 && abs(_hacPid)!= 2212 && abs(_hacPid)!= 321)continue;
          _har = new TLorentzVector(0,0,0,TDatabasePDG::Instance()->GetParticle(_harPid)->Mass());
          _hac = new TLorentzVector(0,0,0,TDatabasePDG::Instance()->GetParticle(_hacPid)->Mass());
          _hapi = new TLorentzVector(0,0,0,TDatabasePDG::Instance()->GetParticle(211)->Mass());
          _hak = new TLorentzVector(0,0,0,TDatabasePDG::Instance()->GetParticle(321)->Mass());
          _hapr = new TLorentzVector(0,0,0,TDatabasePDG::Instance()->GetParticle(2212)->Mass());
          setParticle(_har,hadron,true);
          setParticle(_hac,hadron,false);
          setFixedParticle(_hapi,hadron,211);
          setFixedParticle(_hak,hadron,321);
          setFixedParticle(_hapr,hadron,2212);
          _haTheta = atan2(sqrt(_har->Px()*_har->Px()+_har->Py()*_har->Py()),_har->Pz())*TMath::RadToDeg();

          _haDC1edge = hadron->traj(6,6)->getEdge();
          _haDC2edge = hadron->traj(6,18)->getEdge();
          _haDC3edge = hadron->traj(6,36)->getEdge();

          _RQ=hadron->rich()->getRQ();
          _ReQ=hadron->rich()->getReQ();
          _el_logl=hadron->rich()->getEl_logl();
          _pi_logl=hadron->rich()->getPi_logl();
          _k_logl=hadron->rich()->getK_logl();
          _pr_logl=hadron->rich()->getPr_logl();
          _best_ch=hadron->rich()->getBest_ch();
          _best_c2=hadron->rich()->getBest_c2();
          _best_RL=hadron->rich()->getBest_RL();
          _best_ntot=hadron->rich()->getBest_ntot();
          _mchi2 = hadron->rich()->getMchi2();
          _mass=hadron->rich()->getMass();
          _best_PID=hadron->rich()->getBest_PID();
          _emilay=hadron->rich()->getEmilay();
          _emico=hadron->rich()->getEmico();
          _enico=hadron->rich()->getEnico();
          _emqua=hadron->rich()->getEmqua();
          //Calcolare missing mass second RICH, secondo EB, in tutte le ipotesi.

          //COMPUTE MISSING MASS
          _MMr = (*_beam + *_target - *_el - *_har).M();
          _MMc = (*_beam + *_target - *_el - *_hac).M();
          _MMpi = (*_beam + *_target - *_el - *_hapi).M();
          _MMk = (*_beam + *_target - *_el - *_hak).M();
          _MMpr = (*_beam + *_target - *_el - *_hapr).M();
          t->Fill();
        }//Hadrons loop end
      }//Loop over electrons end;
    }
  }
  t->Write();
  fOut=t->GetCurrentFile();
  fOut->Close();
  gBenchmark->Stop("myAnalysis");
  gBenchmark->Print("myAnalysis");
  cout <<Form("Data are saved in %s\n",fOutName.c_str());
}


void makeTree(){
  //INSERT HERE THE BRANCHES
  t = new TTree("clasData","clasData");

  //General: 
  t->Branch("run",&_run,"run/I");
  t->Branch("event",&_event,"event/I");
  t->Branch("torus",&_torus,"torus/I");
  t->Branch("beam_momentum",&_beam);
  t->Branch("target_momentum",&_target);
  t->Branch("rich_event",&_richEvent,"Is the RICH involved?/O");

  //Electron
  t->Branch("electron_momentum",&_el);
  t->Branch("electron_theta",&_elTheta,"Electron polar angle/D");
  t->Branch("electron_sector",&_elSector,"Electron sector/I");
  t->Branch("electron_chi2pid",&_elChi2pid,"Electron PID chi2/D");
  t->Branch("electron_Nphe",&_elNphe,"Electron HTCC number of photon/D");
  t->Branch("electron_diagonal_cut",&_elDiagonal,"True if the electron passed the diagonal cut/O");
  t->Branch("electron_calorimeter_sampling_cut",&_elSampling,"True if the electron passed the calorimeter sampling cut/O");
  t->Branch("electron_vz",&_elVz,"Electron v_z/D");
  t->Branch("electron_chi2_pid",&_elChi2Pid,"Electron chi2 PID/D");
  t->Branch("electron_status",&_elStatus,"Electron status/I");
  t->Branch("electron_PCalEnergy",&_elPCalEnergy,"Electron PCAL energy/D");
  t->Branch("electron_ECInEnergy",&_elECInEnergy,"Electron ECIN energy/D");
  t->Branch("electron_ECOutEnergy",&_elECOutEnergy,"Electron EOUT energy/D");
  t->Branch("electron_PCallv",&_elPCallv,"Electron PCAL lv/D");
  t->Branch("electron_ECInlv",&_elECInlv,"Electron ECIN lv/D");
  t->Branch("electron_ECOutlv",&_elECOutlv,"Electron EOUT lv/D");
  t->Branch("electron_PCallw",&_elPCallw,"Electron PCAL lw/D");
  t->Branch("electron_ECInlw",&_elECInlw,"Electron ECIN lw/D");
  t->Branch("electron_ECOutlw",&_elECOutlw,"Electron EOUT lw/D");
  t->Branch("electron_DC1Edge",&_elDC1edge,"Electron DC 1 edge/D");
  t->Branch("electron_DC2Edge",&_elDC2edge,"Electron DC 2 edge/D");
  t->Branch("electron_DC3Edge",&_elDC3edge,"Electron DC 3 edge/D");
  t->Branch("electron_track_chi2",&_elTrack_chi2,"Electron track variable chi2 divide N/D");


  //Hadron
  t->Branch("hadron_theta",&_haTheta,"Hadron polar angle/D");
  t->Branch("hadron_rich_momentum",&_har);
  t->Branch("hadron_clas_momentum",&_hac);
  t->Branch("hadron_rich_pid",&_harPid,"Hadron pid from rich/I");
  t->Branch("hadron_clas_pid",&_hacPid,"Hadron pid from clas/I");
  t->Branch("hadron_sector",&_haSector,"Hadron sector/I");
  t->Branch("hadron_track_chi2",&_haTrack_chi2,"Hadron track variable chi2 divide N/D");
  t->Branch("hadron_vz",&_haVz,"Hadron v_z/D");
  t->Branch("hadron_chi2_pid",&_haChi2pid,"Hadron chi2 PID (if not RICH hadron)");
  t->Branch("hadron_DC1Edge",&_haDC1edge,"Hadron DC 1 edge/D");
  t->Branch("hadron_DC2Edge",&_haDC2edge,"Hadron DC 2 edge/D");
  t->Branch("hadron_DC3Edge",&_haDC3edge,"Hadron DC 3 edge/D");


  t->Branch("missing_mass_rich",&_MMr,"Missing mass for rich pid/D");
  t->Branch("missing_mass_clas",&_MMc,"Missing mass for clas pid/D");
  t->Branch("missing_mass_if_pi",&_MMpi,"Missing mass assuming particle is pion/D");
  t->Branch("missing_mass_if_k",&_MMk,"Missing mass assuming particle is kaon/D");
  t->Branch("missing_mass_if_pr",&_MMpr,"Missing mass assuming particle is proton/D");

  //RICH PARTICLE
  t->Branch("rich_particle_emilay",&_emilay,"RICH Particle variable aerogel layer of photon emission/I");
  t->Branch("rich_particle_emico",&_emico,"RICH Particle variable aerogel component of photon emission/I");
  t->Branch("rich_particle_enico",&_enico,"RICH Particle variable aerogel component of photon entrance point/I");
  t->Branch("rich_particle_emqua",&_emqua,"RICH Particle variable aerogel quadrant of photon emission/I");
  t->Branch("rich_particle_mchi2",&_mchi2,"RICH Particle variable track-cluster matching chi2/D");
  t->Branch("rich_particle_mass",&_mass,"RICH Particle variable reconstructed mass for best hypo/D");
  t->Branch("rich_particle_best_PID",&_best_PID,"RICH Particle variable best_PID/D");
  t->Branch("rich_particle_RQ",&_RQ,"RICH Particle variable RQ/D");
  t->Branch("rich_particle_ReQ",&_ReQ,"RICH Particle variable ReQ/D");
  t->Branch("rich_particle_el_logl",&_el_logl,"RICH Particle variable el_logl/D");
  t->Branch("rich_particle_pi_logl",&_pi_logl,"RICH Particle variable pi_logl/D");
  t->Branch("rich_particle_k_logl",&_k_logl,"RICH Particle variable k_logl/D");
  t->Branch("rich_particle_pr_logl",&_pr_logl,"RICH Particle variable pr_logl/D");
  t->Branch("rich_particle_best_ch",&_best_ch,"RICH Particle variable best_ch/D");
  t->Branch("rich_particle_best_c2",&_best_c2,"RICH Particle variable best_c2/D");
  t->Branch("rich_particle_best_RL",&_best_RL,"RICH Particle variable best_RL/D");
  t->Branch("rich_particle_best_ntot",&_best_ntot,"RICH Particle variable best_ntot/D");

}

void setFixedParticle(TLorentzVector *lv, clas12::region_part_ptr p, int fixedPid){
  lv->SetPxPyPzE(p->par()->getPx(), p->par()->getPy(), p->par()->getPz(), sqrt(TMath::Power(p->par()->getPx(),2)+TMath::Power(p->par()->getPy(),2)+TMath::Power(p->par()->getPz(),2)+TMath::Power(TDatabasePDG::Instance()->GetParticle(fixedPid)->Mass(),2)));
}

void setParticle(TLorentzVector *lv, clas12::region_part_ptr p, bool richPid){
  if(!richPid || !p->rich())
    lv->SetPxPyPzE(p->par()->getPx(), p->par()->getPy(), p->par()->getPz(), sqrt(TMath::Power(p->par()->getPx(),2)+TMath::Power(p->par()->getPy(),2)+TMath::Power(p->par()->getPz(),2)+TMath::Power(TDatabasePDG::Instance()->GetParticle(p->getPid())->Mass(),2)));
  else
    lv->SetPxPyPzE(p->par()->getPx(), p->par()->getPy(), p->par()->getPz(), sqrt(TMath::Power(p->par()->getPx(),2)+TMath::Power(p->par()->getPy(),2)+TMath::Power(p->par()->getPz(),2)+TMath::Power(TDatabasePDG::Instance()->GetParticle(p->rich()->getBest_PID())->Mass(),2)));
}

bool computeDiagonalCut(clas12::region_part_ptr pa, TLorentzVector *p){
  bool response = true;
  double einner = pa->cal(ECIN)->getEnergy();
  //double einner = pa->cal(ECIN)->getEnergy()+pa->cal(ECOUT)->getEnergy();
  if(p->P() > 4.5){
    double xxx = einner/p->P();
    double yyy = pa->cal(PCAL)->getEnergy()/p->P();
    if(xxx + yyy < (0.2) )response = false;
    //cout <<Form("Diagonal cut check: %lf + %lf = %lf > 0.2) ? %d",xxx,yyy,xxx+yyy,response);
    //cin.get();
  }
  return response;
}



void readFileList(HipoChain *chain){
  cout <<"Reading the file list\n";
  if(gSystem->AccessPathName(fListName.c_str())){
    cerr <<Form("[ERROR] List of filenames %s not found\n",fListName.c_str());
  }else cout <<Form("Reading the list of filenames %s\n",fListName.c_str());
  gzFile fileList;
  fileList=gzopen(fListName.c_str(),"r");
  string fileListElement;
  char line[500];
  if(gzgets(fileList,line,500)){
    fOutName= line;
    fOutName.erase(fOutName.find_last_not_of("\n")+1);
    cout <<"fOutName is: " <<fOutName.c_str() <<endl;
  }
  while(gzgets(fileList,line,500)){
    fileListElement = line;
    fileListElement.erase(std::remove(fileListElement.begin(), fileListElement.end(), '\n'), fileListElement.cend());
    chain->Add(fileListElement.c_str());
  }
  gzclose(fileList);
}



bool lepton_edge_based_DC_fiducial(clas12::region_part_ptr el){
  double edge1 = el->traj(6,6)->getEdge();
  double edge2 = el->traj(6,18)->getEdge();
  double edge3 = el->traj(6,36)->getEdge();
  if(edge1 > 5 && edge2 > 5 && edge3 > 10) return true;
  else return false;
}

bool hadron_edge_based_DC_fiducial(clas12::region_part_ptr ha){
  double edge1 = ha->traj(6,6)->getEdge();
  double edge2 = ha->traj(6,18)->getEdge();
  double edge3 = ha->traj(6,36)->getEdge();
  if(edge1 > 3 && edge2 > 3 && edge3 > 7) return true;
  else return false;
}

bool calorimeter_sampling_fraction_cut(int sector, int runnum, double p, double cal_energy){
  double scale = 3.5; // how many std away from mean to cut on
  // Common calculation for mean and std
  double mean = 0.0;
  double std = 0.0;
  std::vector<std::vector<double>> e_cal_sampl_mu;
  std::vector<std::vector<double>> e_cal_sampl_sigma;

  if ((runnum == 11) || ((runnum >= 5032 && runnum <= 5666) || (runnum >= 6616 && runnum <= 6783))) { // RGA
    e_cal_sampl_mu = {
      {0.2531, 0.2550, 0.2514, 0.2494, 0.2528, 0.2521},
      {-0.6502, -0.7472, -0.7674, -0.4913, -0.3988, -0.703},
      {4.939, 5.350, 5.102, 6.440, 6.149, 4.957}
    };

    e_cal_sampl_sigma = {
      {0.002726, 0.004157, 0.00522, 0.005398, 0.008453, 0.006553},
      {1.062, 0.859, 0.5564, 0.6576, 0.3242, 0.4423},
      {-4.089, -3.318, -2.078, -2.565, -0.8223, -1.274}
    };
  } else if (runnum >= 6120 && runnum <= 6604) { // RGB
    e_cal_sampl_mu = {
      {0.2520, 0.2520, 0.2479, 0.2444, 0.2463, 0.2478},
      {-0.8615, -0.8524, -0.6848, -0.5521, -0.5775, -0.7327},
      {5.596, 6.522, 5.752, 5.278, 6.430, 5.795}
    };

    e_cal_sampl_sigma = {
      {-0.02963, -0.1058, -0.05087, -0.04524, -0.02951, -0.01769},
      {20.4, 129.3, 0.6191, 0.6817, 20.84, 8.44},
      {-41.44, -101.6, -2.673, -2.606, -42.67, -21.73}
    };
  } else if ((runnum >= 11323 && runnum <= 11571) || (runnum >= 11093 && runnum <= 11300)) {
    // RGB winter 2020 // (also using this for RGB fall 2019, but it should be updated! TODO)
    e_cal_sampl_mu = {
      {0.2433, 0.2421, 0.2415, 0.2486, 0.2419, 0.2447},
      {-0.8052, -1.0495, -1.1747, -0.5170, -0.6840, -0.9022},
      {5.2750, 4.4886, 4.4935, 5.9044, 5.6716, 4.9288}
    };

    e_cal_sampl_sigma = {
      {0.0120, 0.0164, 0.0120, 0.0108, 0.0147, 0.0077},
      {0.1794, 0.1519, 0.1379, 0.1838, 0.0494, 0.3509},
      {-0.0695, 0.1553, 0.3300, 0.4330, 1.1032, -0.7996}
    };
  }

  // Calculation of mean and std
  mean = e_cal_sampl_mu[0][sector] + (e_cal_sampl_mu[1][sector] / 1000) * (p - e_cal_sampl_mu[2][sector]) * (p - e_cal_sampl_mu[2][sector]);
  std = e_cal_sampl_sigma[0][sector] + e_cal_sampl_sigma[1][sector] / (10 * (p - e_cal_sampl_sigma[2][sector]));

  // Return result
  return ((cal_energy / p) > (mean - scale * std)) && ((cal_energy / p) < (mean + scale * std));
}
