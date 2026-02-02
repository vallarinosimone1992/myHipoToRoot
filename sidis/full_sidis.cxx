//Structure of a standard analysis. It includes functions for
//-- Read a list of data file
//-- Cut on the fiducial volume of the drift chambers
//-- Apply selection on electron
//-- Apply selection on hadron
//-- Get the run polarization
//-- Read a configuration file (Including: output file name, output directory, input reading list is different, eventually cuts value).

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
#include "HipoChain.h"


using namespace clas12;

long int nentries = -1e6;
int sidis_selection_PID_LUND=321; //211 pion, 321 kaon
double electronMinimumMomentum = 1.5; //Minimum electron momentum [GeV]
double hadronMiminumMomentum = .2;

//CURRENTLY, the software is selecting only rich_event.
//Definition of input/output path and names
//string fListName="data_lists/test.txt";
string fListName="data_lists/rga_fall2018.txt";
string fOutName="/volatile/clas12/valla/sidis/test.root";
//string fOutName="/volatile/clas12/valla/sidis/rich_sidis_pion_RGA_fall2018_reducedRICH_short.root";
//string fOutName="test.root";

void readParameterFile(string fParName);
void readFileList(HipoChain *chain);
void makeTree();
float RunBeamPolarization(Int_t run, Bool_t v=true);
bool kinematicFilter();
bool computeDiagonalCut(clas12::region_part_ptr pa, TLorentzVector *p);
bool isGoodElectron(clas12::region_part_ptr pa, TLorentzVector *p, int torus, int runnum);
bool isGoodHadron(clas12::region_part_ptr pa, TLorentzVector *p, int torus, bool richEvent);
bool outbending_hadron_inbending_outbending_electron_DC_fiducial(clas12::region_part_ptr pa, int torus, bool richPid=false);
bool inbending_hadron_DC_fiducial(clas12::region_part_ptr ha, bool richPid=false);
bool calorimeter_sampling_fraction_cut(int sector=-1, int runnum=-1, double p=0, double cal_energy=0);
bool calorimeter_fiducial(clas12::region_part_ptr p);
void setParticle(TLorentzVector *lv, clas12::region_part_ptr p, bool richPid=false);
bool invertHelicity(int runNumber);

//Common definition of variables
TTree *t = 0;
int _run=0, _event=0, _torus=0;
int _haPid=0, _haSector=0, _elSector;
TLorentzVector _el, _ha;
TLorentzVector _beam(0,0,0,TDatabasePDG::Instance()->GetParticle(11)->Mass());
TLorentzVector _target(0,0,0,TDatabasePDG::Instance()->GetParticle(2212)->Mass());
double _elChi2pid=false;
double _elTheta, _haTheta;
double _RQ=0, _ReQ=0, _el_logl=0, _pi_logl=0, _k_logl=0, _pr_logl=0, _best_ch=0, _best_c2=0, _best_RL=0, _best_ntot=0, _haTrack_chi2=0;
vector<double> _ring_sector;
bool _elFiducialCutDC=false, _elDiagonal=false, _elSampling=false, _haFiducialCutDC=false, _richEvent=false, _kinematicFilter=false;
double _elNphe = 0;
double _elVz = 0, _haVz=0, _elChi2Pid=0, _elPCalEnergy=0, _elECInEnergy=0, _elECOutEnergy=0, _elPCallv=0, _elECInlv=0, _elECOutlv=0, _elPCallw=0, _elECInlw=0, _elECOutlw=0, _elDC1edge=0, _elDC2edge=0, _elDC3edge=0, _elTrack_chi2=0;
double _haChi2pid=0, _mchi2=0, _mass=0, _best_PID=0, _haDC1edge=0, _haDC2edge=0, _haDC3edge=0;
int _emilay=0, _emico=0, _enico=0, _emqua=0;
int _elStatus=0;
double _XF, _Q2, _XB, _Y, _W, _Z, _MM, _MM2, _Pt, _Pt2, _Eta, _Gamma, _Epsilon, _Nu, _polarization, _polarizationError, _phi;
bool _phiFlag;
double _PhiCM, _PhiCM_shift;
int _helicity; 

void full_sidis(string ext_flist=""){
  gBenchmark->Start("myAnalysis");

  gErrorIgnoreLevel=kWarning;
  gStyle->SetPalette(55);

  if(!ext_flist.empty()) fListName=ext_flist;


  clas12databases::SetRCDBRemoteConnection();
  clas12root::HipoChain chain;
  readFileList(&chain);
  chain.WriteRcdbData("rcdb.root");

  TFile *fOut = new TFile(fOutName.c_str(),"RECREATE");
  makeTree();

  auto config_c12=chain.GetC12Reader();
  chain.SetReaderTags({0});  //create clas12reader with just tag 0 events

  config_c12->addAtLeastPid(11,1);  
  auto& c12=chain.C12ref();
  if(nentries > 0) c12->setEntries(nentries);

  double eMass = TDatabasePDG::Instance()->GetParticle(11)->Mass();
  TDatabasePDG::Instance()->AddParticle("Delta+", "Delta Plus", 1.232, true, 0.12, +1, "Baryon", 45);


  while(chain.Next()){
    double Ebeam = 10604.099609/1000;
    if(c12->rcdb()) Ebeam = c12->rcdb()->current().beam_energy/1000.;
    _beam.SetPxPyPzE(0,0,TMath::Power(Ebeam*Ebeam-eMass*eMass,.5),Ebeam);
    //_beam->SetPxPyPzE(0,0,TMath::Power(Ebeam*Ebeam-eMass*eMass,.5),Ebeam);
    vector<clas12::region_part_ptr> electrons;
    electrons.clear();
    vector<clas12::region_part_ptr> hadrons;
    hadrons.clear();
    _run=c12->runconfig()->getRun();
    _event=c12->runconfig()->getEvent();
    _torus =c12->runconfig()->getTorus();
    if(invertHelicity(_run)) _helicity =-c12->event()->getHelicity();
    else _helicity =c12->event()->getHelicity();

    //if(_helicity==0) continue;

    for(auto &p:c12->getDetParticles()){
      if(p->getPid()==11)electrons.push_back(p);
      if(p->getPid() > 200 && p->getPid() < 2300 && p->par()->getCharge() != 0)hadrons.push_back(p);
      else if(p->rich() && p->rich()->getBest_PID()>200) hadrons.push_back(p);

      //if(p->rich() && p->getSector()==4) if(p->rich()->getBest_PID()==sidis_selection_PID_LUND)hadrons.push_back(p);
      //else if(p->getPid()==sidis_selection_PID_LUND) hadrons.push_back(p);

    }
    if(electrons.size() > 0 && hadrons.size()>0){
      for(auto electron:electrons){
        _el.SetXYZM(0,0,0,TDatabasePDG::Instance()->GetParticle(11)->Mass());
        setParticle(&_el,electron);
        _elTheta=atan2(sqrt(_el.Px()*_el.Px()+_el.Py()*_el.Py()),_el.Pz())*TMath::RadToDeg();
        _elSector = electron->getSector();
        _elDiagonal = computeDiagonalCut(electron,&_el); 
        double ecalEnergy = electron->cal(PCAL)->getEnergy()+electron->cal(ECIN)->getEnergy()+electron->cal(ECOUT)->getEnergy();
        _elSampling = calorimeter_sampling_fraction_cut(electron->getSector(), _run, _el.P(), ecalEnergy);
        _elFiducialCutDC=outbending_hadron_inbending_outbending_electron_DC_fiducial(electron, _torus);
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


        for(auto hadron:hadrons){
          _phiFlag=true;
          _haSector = hadron->getSector();
          _haVz = hadron->par()->getVz();
          if(hadron->rich() && _haSector==4){
            _richEvent=true;
            _haPid=hadron->rich()->getBest_PID();
            _haChi2pid = 1000;
            //if(_haPid!=0)
            //cout <<"Hadron PID: " <<_haPid  <<" ?= " <<hadron->rich()->getBest_PID() <<endl;
          }else{
            _richEvent=false;
            _haPid=hadron->getPid();
            _haChi2pid = hadron->par()->getChi2Pid();
          }
          _ha.SetXYZM(0,0,0,TDatabasePDG::Instance()->GetParticle(_haPid)->Mass());
          setParticle(&_ha,hadron,true);
          _haDC1edge = hadron->traj(6,6)->getEdge();
          _haDC2edge = hadron->traj(6,18)->getEdge();
          _haDC3edge = hadron->traj(6,36)->getEdge();
          bool flagFiducialDC=false;
          if(_torus < 0) flagFiducialDC=inbending_hadron_DC_fiducial(hadron, true);
          else flagFiducialDC=outbending_hadron_inbending_outbending_electron_DC_fiducial(hadron, _torus,_richEvent);
          _haFiducialCutDC=flagFiducialDC;
          _haTheta=atan2(sqrt(_ha.Px()*_ha.Px()+_ha.Py()*_ha.Py()),_ha.Pz())*TMath::RadToDeg();
          if(_richEvent){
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
          }else{
            _RQ=-1;
            _ReQ=-1;
            _el_logl=1e5;
            _pi_logl=1e5;
            _k_logl=1e5;
            _pr_logl=1e5;
            _best_ch=-1;
            _best_c2=1e5;
            _best_RL=1e5;
            _best_ntot=-100;
            _mchi2=-100;
            _mass=-100;
            _best_PID=-100;
            _emilay=-100;
            _emico=-100;
            _enico=-100;
            _emqua=-100;
          }
          if(hadron->trk(DC)) _haTrack_chi2=hadron->trk(DC)->getChi2N();
          else _haTrack_chi2=100;
          //Compute SIDIS quantities
          TLorentzVector _q = _beam - _el;
          TLorentzVector _fCM = _q + _target;
          TVector3 boostCM=-_fCM.BoostVector();
          TLorentzVector _elCM(_el);
          _elCM.Boost(boostCM);
          TLorentzVector _haCM(_ha);
          _haCM.Boost(boostCM);
          TLorentzVector _qCM(_q);
          _qCM.Boost(boostCM);
          TLorentzVector _targetCM(_target);
          _targetCM.Boost(boostCM);

          _XF = 2 * _haCM.Pz()/_fCM.M();
          _Q2 =-_q.M2();
          _XB = _Q2/(2*_target*_q);
          _Y=(_target*_q)/(_target*_beam);
          _Z=(_target*_ha)/(_target*_q);
          _W=(_q+_target).M();
          _Gamma = 2*_target.M()*_XB/TMath::Power(_Q2,0.5);
          _Nu = _beam.E()-_el.E();
          double _y = _Nu/_beam.E();
          _Y=_y;
          _Epsilon = (1-_y-TMath::Power(_Gamma*_y,2)/4)/(1-_y+TMath::Power(_y,2)/2+TMath::Power(_Gamma*_y,2)/4);
          _MM = (_q+_target-_ha).M();
          _MM2 = (_q+_target-_ha).M2();
          _polarization = RunBeamPolarization(_run,true);
          _polarizationError = RunBeamPolarization(_run,false);
          double ehs=0, pcm2=0, pts=0;
          double mpro2 = TMath::Power(TDatabasePDG::Instance()->GetParticle(2212)->Mass(),2);
          double mhad2 = _ha.M2();
          double ww2 = _fCM.M2();
          double gxb = -_q.M2()/(2*TDatabasePDG::Instance()->GetParticle(2212)->Mass()*_q.E());
          if(ww2 > 0.0){
            ehs = (ww2+mhad2-_MM2)/sqrt(ww2)/2.0;
            pcm2=(0.25*TMath::Power(ww2-mpro2+_Q2,2)+mpro2*_Q2)/ww2;
          }
          double pcm = sqrt(pcm2);
          double pls = (_ha.E()*TDatabasePDG::Instance()->GetParticle(2212)->Mass()-ehs*sqrt(pcm2+mpro2))/pcm;
          double pts2= ehs*ehs-mhad2-pls*pls;
          if(pts2>0) pts = sqrt(pts2);
          double xfhad = 2*pls/sqrt(ww2);
          double et2 = 0.5*log((ehs+pls)/(ehs-pls));



          double g2 = 4*gxb*gxb*0.88035/_Q2; //Trying to remember the sense of this... ... ...
          double xn = 2*gxb/(1.0+sqrt(1+g2));
          double g24 = xn*xn*0.88035/_Q2;
          double yhc1 = xn*xn*0.88035+xn*_Q2;
          double yhc2 = (1. - xn)*_Q2;
          double yhc = log(sqrt(yhc1/yhc2));
          double _Eta = - et2 - yhc;

          _Pt=pts;
          _Pt2=_haCM.Pt(); 

          double cosPhi = (_q.Vect().Unit().Cross(_el.Vect())).Unit().Dot((_q.Vect().Unit().Cross(_ha.Vect())).Unit());
          double sinPhi = (_beam.Vect().Cross(_ha.Vect())).Dot(_q.Vect().Unit())/((_q.Vect().Unit().Cross(_beam.Vect())).Mag() * ((_q.Vect().Unit().Cross(_ha.Vect())).Mag()));
          if(abs(sinPhi)>1 || abs(cosPhi)>1)_phiFlag=false;
          if(_phiFlag){
            double deltaPhi = acos(cosPhi)*TMath::RadToDeg();
            if(sinPhi<0) deltaPhi = -deltaPhi+360.;

            while(deltaPhi < 0) deltaPhi+=360;
            while(deltaPhi > 360) deltaPhi-=360;
            _phi = deltaPhi;
          }else _phi=-360;

          t->Fill();
        }
      }
    }
  }


  t->Write();
  fOut=t->GetCurrentFile();
  fOut->Close();
  gBenchmark->Stop("myAnalysis");
  gBenchmark->Print("myAnalysis");
  cout <<Form("Data are saved in %s\n",fOutName.c_str());
}


bool kinematicFilter(){
  bool response=true;
  if(_Y > 0.75) response=false;
  if(_Q2 < 1.0) response=false;
  if(_XF < 0.0) response=false;
  if(_W < 2.0) response=false;
  if(_Z < 0.2) response=false;
  if(_MM < 1.5) response=false;
  return response;
}
bool isGoodHadron(clas12::region_part_ptr pa, TLorentzVector *p, int torus, bool richEvent){
  bool response = true;
  if(p->P() < hadronMiminumMomentum) response = false;
  if(torus == -1){ //INBENDING, POSITIVE PARTICLE
    if (pa->par()->getVz() < -10 || pa->par()->getVz() > 2.5) response = false;
  }
  if(torus == 1){ //OUTBENDING, POSITIVE PARTICLE
    if (pa->par()->getVz() < -8 || pa->par()->getVz() > 3) response = false;
  }
  if(!richEvent &&  abs(pa->getChi2Pid()) > 3) response = false;
  return response;
  //return true;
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

bool isGoodElectron(clas12::region_part_ptr pa, TLorentzVector *p, int torus, int runnum){
  bool response = true;
  double ecal = pa->cal(PCAL)->getEnergy()+pa->cal(ECIN)->getEnergy()+pa->cal(ECOUT)->getEnergy();
  double einner = pa->cal(ECIN)->getEnergy()+pa->cal(ECOUT)->getEnergy();
  if(pa->getStatus()>-2000)response = false;
  if(pa->getStatus()<=-4000)response = false;
  //if(pa->getPid()!=11)response = false;
  if(pa->che(HTCC)->getNphe() <= 3) response = false;
  if(pa->cal(PCAL)->getEnergy() < 0.07 ) response = false;
  //if(p->P() > 4.5){
  //  double xxx = einner/p->P();
  //  double yyy = pa->cal(PCAL)->getEnergy()/p->P();
  //  if(xxx > (0.2 - yyy) )response = false;
  //}

  if(torus == -1){ //INBENDING, NEGATIVE PARTICLE
    if (pa->par()->getVz() < -8 || pa->par()->getVz() > 3) response = false;
  }
  if(torus == 1){//OUTBENDING, NEGATIVE PARTICLE
    if (pa->par()->getVz() < -10 || pa->par()->getVz() > 2.5) response = false;
  }
  bool sampl = calorimeter_sampling_fraction_cut(pa->getSector(), runnum, p->P(), ecal);
  if(!sampl)response=false;
  //return true; 
  return response;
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
  t->Branch("helicity",&_helicity,"Beam helicity/I");
  t->Branch("rich_event",&_richEvent,"Is the RICH involved?/O");
  t->Branch("polarization",&_polarization ,"Polarization/D");
  t->Branch("polarization_error",&_polarizationError ,"Polarization uncertainity/D");


  //Electron 
  t->Branch("electron_momentum",&_el);
  t->Branch("electron_theta",&_elTheta,"Electron polar angle/D");
  t->Branch("electron_sector",&_elSector,"Electron sector/I");
  t->Branch("electron_chi2pid",&_elChi2pid,"Electron PID chi2/D");
  t->Branch("electron_Nphe",&_elNphe,"Electron HTCC number of photon/D");
  t->Branch("electron_DC_fiducial_cut",&_elFiducialCutDC,"Drift chamber fiducial cut for electron/O");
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
  t->Branch("hadron_momentum",&_ha);
  t->Branch("hadron_pid",&_haPid,"Hadron pid (RICH if available and 3 < p_H < 8)/I");
  t->Branch("hadron_sector",&_haSector,"Hadron sector/I");
  t->Branch("hadron_theta",&_haTheta,"Hadron polar angle/D");
  t->Branch("hadron_track_chi2",&_haTrack_chi2,"Hadron track variable chi2 divide N/D");
  t->Branch("hadron_DC_fiducial_cut",&_haFiducialCutDC,"Drift chamber fiducial cut for rich hadron/O");
  t->Branch("hadron_vz",&_haVz,"Hadron v_z/D");
  t->Branch("hadron_chi2_pid",&_haChi2pid,"Hadron chi2 PID (if not RICH hadron)");
  t->Branch("hadron_DC1Edge",&_haDC1edge,"Hadron DC 1 edge/D");
  t->Branch("hadron_DC2Edge",&_haDC2edge,"Hadron DC 2 edge/D");
  t->Branch("hadron_DC3Edge",&_haDC3edge,"Hadron DC 3 edge/D");


  //Physics
  t->Branch("xF",&_XF,"Feynman x/D");
  t->Branch("Q2",&_Q2,"Squared transferred momentum/D"); 
  t->Branch("xB",&_XB,"Bjorken x/D");
  t->Branch("Y",&_Y,"Kinematic y/D"); 
  t->Branch("W",&_W,"Kinematic W/D");
  t->Branch("Z",&_Z,"Kinematic z/D"); 
  t->Branch("MM",&_MM,"Missing mass/D"); 
  t->Branch("MM2",&_MM2,"Squared missing mass/D"); 
  t->Branch("Pt",&_Pt ,"Transverse momentum/D");
  t->Branch("Pt2",&_Pt2 ,"Squared transverse momentum/D");
  t->Branch("eta",&_Eta ,"#eta/D");
  t->Branch("gamma",&_Gamma ,"#gamma/D");
  t->Branch("epsilon",&_Epsilon ,"#epsilon/D");
  t->Branch("nu",&_Nu ,"#nu/D");
  t->Branch("phi",&_phi ,"BSA angle phi_h (degree)/D");
  t->Branch("phi_flag",&_phiFlag ,"Flag for phi. If false cos phi or sin phi > 1/O");
  t->Branch("missing_mass",&_MM,"Missing mass/D");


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


  //RICH RING
  //t->Branch("rich_ring_sector",&_ring_sector,"RICH Ring variable sector/D");





} 

void setParticle(TLorentzVector *lv, clas12::region_part_ptr p, bool richPid){
  if(!richPid || !p->rich())
    lv->SetPxPyPzE(p->par()->getPx(), p->par()->getPy(), p->par()->getPz(), sqrt(TMath::Power(p->par()->getPx(),2)+TMath::Power(p->par()->getPy(),2)+TMath::Power(p->par()->getPz(),2)+TMath::Power(TDatabasePDG::Instance()->GetParticle(p->getPid())->Mass(),2)));
  else
    lv->SetPxPyPzE(p->par()->getPx(), p->par()->getPy(), p->par()->getPz(), sqrt(TMath::Power(p->par()->getPx(),2)+TMath::Power(p->par()->getPy(),2)+TMath::Power(p->par()->getPz(),2)+TMath::Power(TDatabasePDG::Instance()->GetParticle(p->rich()->getBest_PID())->Mass(),2)));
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


//Hadron inbending drift chambers fiducial cut parameters
static const double maxparams_ha_in[6][6][3][4] = {{{{-37.5489,27.4543,-1.11484,0.00522935},{-29.7228,26.7512,-1.52592,0.0122397},{-20.3559,23.1586,-1.47441,0.0133898}},{{-36.2719,25.1427,-0.817973,0.00233912},{-28.2118,25.0664,-1.29748,0.00947493},{-20.6015,22.9639,-1.39759,0.012069}},{{-34.1013,25.9343,-1.23555,0.00959955},{-24.0285,22.9346,-1.165,0.00846331},{-8.04969,12.5436,-0.268326,9.03561e-11}},{{-48.5546,36.1076,-2.07362,0.0161268},{-24.7284,22.9355,-1.12754,0.00796403},{-22.5292,24.1624,-1.52361,0.0137042}},{{-40.4295,30.8386,-1.77195,0.0156563},{-26.7149,23.5322,-1.1011,0.00715825},{-10.9822,13.8127,-0.312534,1.32292e-05}},{{-38.1396,28.0524,-1.19166,0.00613986},{-26.1238,24.3235,-1.28254,0.00950751},{-19.0376,22.042,-1.32482,0.0113948}}},{{{-1.67037e-08,12.8334,-0.820443,0.00818882},{-6.23823,14.8659,-0.776403,0.00624484},{-5.75713,11.4787,-0.227124,6.61281e-10}},{{-6.09637e-07,12.7972,-0.813133,0.00808401},{-5.51055,13.9682,-0.639287,0.00441366},{-7.90046,12.5383,-0.271117,1.86929e-10}},{{-2.84217e-14,13.0836,-0.864047,0.00869759},{-6.78639,15.3367,-0.827197,0.00677168},{-4.8928,11.1884,-0.221965,1.51263e-10}},{{-3.8595e-09,12.9673,-0.841224,0.0083938},{-4.01784,12.9989,-0.557548,0.00367493},{-1.95023,9.69687,-0.157901,5.33239e-09}},{{-6.43496e-10,12.9804,-0.850651,0.00863353},{-5.10299,13.9958,-0.671087,0.00489619},{-6.03313,11.7973,-0.249435,1.2754e-11}},{{-2.94932e-10,13.1054,-0.859032,0.00848181},{-6.05945,14.7331,-0.742818,0.00558374},{-5.63811,11.6686,-0.247509,2.33147e-13}}},{{{-2.68279e-07,12.99,-0.846226,0.00845788},{-14.6317,19.3874,-1.09244,0.00899541},{-38.1915,29.8688,-1.59229,0.0120089}},{{-0.996514,13.9379,-0.964686,0.00982941},{-15.9613,20.2461,-1.16106,0.00955431},{-35.9455,29.0996,-1.586,0.0122175}},{{-1.14284e-07,13.6015,-0.966952,0.0101523},{-15.5288,20.3045,-1.20523,0.0102808},{-34.2682,26.4216,-1.20609,0.0078434}},{{-1.70075e-08,13.0005,-0.832325,0.00817159},{-7.66776,15.4526,-0.779727,0.00585967},{-26.8035,23.9995,-1.2322,0.00942061}},{{-9.53804e-10,13.2563,-0.898206,0.00917629},{-6.85083,14.8485,-0.722803,0.0053221},{-39.3606,31.5412,-1.83015,0.0148302}},{{-7.66835e-07,13.937,-1.05153,0.0118223},{-9.7913,16.925,-0.913158,0.00712552},{-27.722,23.9412,-1.1314,0.00761088}}},{{{-22.1832,20.4134,-0.764848,0.00310923},{-31.0844,28.2369,-1.715,0.0145145},{-9.52175,18.7932,-1.38896,0.0150233}},{{-21.5849,20.2457,-0.762109,0.00305359},{-19.5601,21.5945,-1.18955,0.00939109},{-1.57084,13.3989,-0.823161,0.00795227}},{{-16.052,16.6264,-0.444308,2.82701e-06},{-13.8291,18.6541,-1.01549,0.00825776},{-1.92223e-05,13.0305,-0.881089,0.00925281}},{{-19.821,18.4301,-0.516168,2.17199e-10},{-30.6295,28.0989,-1.71897,0.0146585},{-9.23709,17.1589,-1.03955,0.00943673}},{{-16.1795,16.7121,-0.448883,1.53774e-11},{-23.6418,24.5748,-1.48652,0.01254},{-4.2626e-09,12.899,-0.845374,0.00872171}},{{-9.74791,15.0287,-0.531727,0.00192371},{-41.0848,33.1802,-1.97671,0.0158148},{-4.12428,14.3361,-0.820483,0.00725632}}},{{{-1.05499e-08,12.7347,-0.800158,0.00789171},{-3.78358,13.3272,-0.620589,0.0043452},{-31.0947,26.2276,-1.33783,0.00961276}},{{-3.20108e-05,13.2084,-0.89232,0.00907651},{-11.5913,18.4403,-1.08132,0.00895511},{-26.4998,23.4434,-1.09015,0.00695521}},{{-1.54979e-07,13.3849,-0.912541,0.00919697},{-4.77271,14.366,-0.750675,0.00582608},{-31.7881,27.2978,-1.49603,0.0115217}},{{-8.46957e-07,13.135,-0.863007,0.00850261},{-5.91254,14.7345,-0.748863,0.00564354},{-27.2818,24.4544,-1.24541,0.009006}},{{-8.97242e-09,12.8923,-0.825914,0.00815967},{-6.91507,16.0014,-0.917916,0.00756705},{-18.1359,18.5543,-0.695074,0.00311518}},{{-2.50141e-08,13.1356,-0.864227,0.00854005},{-6.62648,15.5703,-0.861224,0.00697927},{-19.9356,18.969,-0.647219,0.00209364}}},{{{-31.056,26.1595,-1.20596,0.00643836},{-44.4944,36.2986,-2.35276,0.020162},{-12.2855,21.0109,-1.61628,0.0172125}},{{-27.3898,25.1282,-1.2366,0.00728902},{-24.9794,23.2357,-1.09342,0.00656412},{-16.9519,23.8236,-1.78734,0.017541}},{{-28.7906,26.9219,-1.49542,0.0104976},{-22.0922,23.6046,-1.37835,0.0110503},{-5.24383,16.5267,-1.15701,0.0113067}},{{-3.92728,12.0692,-0.372323,0.0011559},{-23.5702,22.3459,-1.04378,0.00649998},{-17.3561,24.4119,-1.93535,0.0204532}},{{-30.442,26.0012,-1.2191,0.00674908},{-54.5014,42.354,-2.8256,0.0242569},{-0.751452,13.9234,-0.958253,0.00952713}},{{-31.216,26.1169,-1.20087,0.00650951},{-31.0314,28.4075,-1.70479,0.0137299},{-13.8981,22.326,-1.72999,0.0176742}}}};

static const double minparams_ha_in[6][6][3][4] = {{{{45.6964,-33.9555,1.83632,-0.0133721},{16.3132,-19.1709,0.95922,-0.00719164},{17.4745,-21.3091,1.29658,-0.0114378}},{{34.063,-25.5129,0.992129,-0.00445872},{22.4188,-23.1898,1.33328,-0.011079},{15.558,-20.779,1.32969,-0.0122892}},{{28.8399,-21.4732,0.662977,-0.00227941},{15.2776,-18.4944,0.917128,-0.00703012},{25.9277,-26.2555,1.70407,-0.0154587}},{{43.4091,-32.329,1.78095,-0.0143066},{34.8052,-27.7186,1.43403,-0.0108989},{26.384,-24.813,1.4364,-0.0123938}},{{42.094,-32.8674,2.12321,-0.0208007},{39.6248,-33.4591,2.1938,-0.0196953},{17.5854,-17.6921,0.617536,-0.00282672}},{{24.4957,-19.3118,0.481099,-6.0729e-07},{22.7714,-23.2117,1.31478,-0.0107808},{16.2955,-21.0448,1.33876,-0.0123879}}},{{{2.01913e-05,-13.2206,0.868885,-0.00845047},{6.86331,-15.0105,0.765473,-0.00602765},{5.15884,-11.18,0.21433,-1.79763e-09}},{{3.24593,-15.5188,1.12128,-0.011555},{8.61633,-16.3281,0.913374,-0.00783236},{4.51456,-11.0507,0.243113,-0.000607925}},{{0.905676,-13.3623,0.85485,-0.00835569},{6.87062,-14.5731,0.694399,-0.00526577},{3.8283,-10.4277,0.178245,-4.2334e-10}},{{5.54817e-07,-12.6609,0.744683,-0.00664861},{6.25817,-14.6969,0.728253,-0.00543273},{6.01169,-11.8105,0.251251,-3.71394e-10}},{{9.30801e-09,-13.3207,0.888792,-0.00873133},{8.41797,-16.4985,0.956897,-0.00841779},{4.36256,-10.8341,0.202655,-3.44186e-09}},{{0.27863,-13.1208,0.833431,-0.0079631},{7.38412,-15.4188,0.82054,-0.00681735},{4.48567,-10.7376,0.190611,-9.77392e-10}}},{{{1.59369e-06,-13.8294,0.990918,-0.0103128},{20.1273,-23.853,1.58449,-0.0145959},{40.8152,-32.8944,2.00731,-0.0171007}},{{1.4334,-14.5452,1.04379,-0.0106791},{19.9242,-23.3894,1.5036,-0.0134429},{45.1348,-34.9897,2.11238,-0.0175613}},{{4.48276e-06,-12.6688,0.757818,-0.006981},{10.2525,-16.9056,0.909637,-0.00739798},{33.2958,-27.7763,1.53467,-0.0123488}},{{3.817e-06,-13.2285,0.856439,-0.0081744},{12.5356,-19.0801,1.1686,-0.0102758},{37.3388,-29.7344,1.64296,-0.0130658}},{{3.64842e-07,-14.1631,1.0771,-0.0118569},{9.85442,-17.8198,1.12641,-0.010627},{34.7,-28.5335,1.57226,-0.0124004}},{{0.828721,-13.6429,0.895665,-0.00866683},{10.8176,-18.0919,1.11147,-0.010183},{29.9288,-24.3389,1.08973,-0.00703934}}},{{{15.8302,-16.9632,0.53561,-0.00136216},{32.8002,-29.2569,1.79783,-0.015324},{1.98393,-13.0099,0.70788,-0.00615153}},{{16.0367,-16.5901,0.470678,-0.000728065},{32.4005,-29.7403,1.92286,-0.0171968},{2.39707,-13.6612,0.816883,-0.00770837}},{{22.0623,-21.6319,1.02811,-0.00680893},{32.7467,-29.6099,1.87839,-0.0164223},{1.19902e-08,-12.972,0.863127,-0.00884759}},{{21.5883,-21.198,0.957819,-0.00575361},{25.7387,-25.4963,1.5428,-0.0131855},{6.06479,-16.6311,1.16092,-0.0117194}},{{19.6915,-19.1751,0.704086,-0.00288768},{28.6596,-27.3351,1.70309,-0.0148193},{5.30096e-08,-11.8562,0.621373,-0.00541869}},{{20.6594,-19.8704,0.786033,-0.00394155},{20.7612,-22.3774,1.27116,-0.0104109},{2.56196,-14.4159,0.98009,-0.0100214}}},{{{6.84429e-08,-11.7778,0.558372,-0.00403519},{5.88119,-14.1561,0.630592,-0.00400605},{22.9399,-21.6066,0.97379,-0.00604844}},{{5.49686,-16.3382,1.10037,-0.0105049},{9.25791,-16.8955,0.947447,-0.00774283},{19.4826,-18.4694,0.587601,-0.00147216}},{{0.148482,-12.4191,0.691879,-0.00595948},{6.95863,-15.5624,0.862069,-0.00725014},{16.6631,-16.746,0.461105,-0.000520762}},{{2.64705e-10,-11.8828,0.574528,-0.00419463},{5.45746,-13.9134,0.602948,-0.00360009},{31.3252,-27.342,1.51348,-0.0115756}},{{3.46769,-15.3338,1.02031,-0.00951104},{0.368693,-11.8657,0.574108,-0.0044343},{39.7957,-32.8529,2.02652,-0.016978}},{{0.00207118,-12.0447,0.602167,-0.00447581},{3.03476,-12.9176,0.603586,-0.00440659},{32.0315,-26.8451,1.37417,-0.00966969}}},{{{56.9355,-42.3826,2.61014,-0.0202986},{28.8989,-27.1772,1.63996,-0.0136625},{4.30155,-15.1455,0.995784,-0.0100192}},{{13.4916,-17.1287,0.681434,-0.0031646},{32.246,-29.0499,1.77696,-0.0148718},{2.22052,-9.65178,0.133616,-9.0964e-05}},{{41.8686,-33.5132,1.92542,-0.0142307},{0.0645903,-9.74163,0.217245,-2.22987e-05},{9.58895e-09,-13.2013,0.926579,-0.00993616}},{{34.8087,-28.1804,1.3547,-0.00784213},{31.3059,-28.7057,1.76134,-0.0146575},{8.66833,-17.8896,1.20937,-0.0116248}},{{42.0802,-33.525,1.91492,-0.0140721},{36.8805,-31.3893,1.91131,-0.0157056},{6.11008,-17.0626,1.24276,-0.0127673}},{{39.6762,-31.6354,1.73354,-0.0123964},{30.2451,-27.8243,1.67413,-0.0138583},{4.78902,-14.9558,0.912758,-0.00855026}}}};

// Electron inbending drift chambers fiducial cut parameters
static const double maxparams_el_in[6][6][3][2] = {{{{-14.563,0.60032},{-19.6768,0.58729},{-22.2531,0.544896}},{{-12.7486,0.587631},{-18.8093,0.571584},{-19.077,0.519895}},{{-11.3481,0.536385},{-18.8912,0.58099},{-18.8584,0.515956}},{{-10.7248,0.52678},{-18.2058,0.559429},{-22.0058,0.53808}},{{-16.9644,0.688637},{-17.1012,0.543961},{-21.3974,0.495489}},{{-13.4454,0.594051},{-19.4173,0.58875},{-22.8771,0.558029}}},{{{-6.2928,0.541828},{-16.7759,0.57962},{-32.5232,0.599023}},{{-6.3996,0.543619},{-16.7429,0.578472},{-32.5408,0.600826}},{{-5.49712,0.53463},{-16.1294,0.576928},{-32.5171,0.597735}},{{-6.4374,0.54839},{-16.9511,0.582143},{-33.0501,0.59995}},{{-5.30128,0.529377},{-16.1229,0.579019},{-30.7768,0.593861}},{{-5.89201,0.541124},{-16.1245,0.575001},{-32.2617,0.601506}}},{{{-6.3618,0.546384},{-17.0277,0.582344},{-34.9276,0.612875}},{{-6.36432,0.546268},{-15.8404,0.574102},{-33.0627,0.599142}},{{-6.34357,0.548411},{-16.0496,0.575913},{-34.8535,0.610211}},{{-5.8568,0.541784},{-16.1124,0.576473},{-32.8547,0.599033}},{{-5.91941,0.536801},{-15.726,0.575211},{-34.0964,0.606777}},{{-5.55498,0.536609},{-15.9853,0.579705},{-33.4886,0.606439}}},{{{-12.594,0.613062},{-18.4504,0.588136},{-16.3157,0.529461}},{{-12.3417,0.61231},{-18.1498,0.590748},{-13.8106,0.52335}},{{-12.1761,0.609307},{-15.919,0.572156},{-13.0598,0.5194}},{{-12.5467,0.612645},{-16.2129,0.572974},{-12.8611,0.51252}},{{-13.0976,0.615928},{-16.9233,0.580972},{-13.0906,0.519738}},{{-12.884,0.622133},{-17.2566,0.585572},{-12.1874,0.510124}}},{{{-6.51157,0.545763},{-16.4246,0.583603},{-32.2001,0.60425}},{{-6.21169,0.541872},{-16.8484,0.591172},{-31.7785,0.606234}},{{-5.89452,0.54464},{-16.612,0.591506},{-29.9143,0.589656}},{{-6.68908,0.553374},{-16.2993,0.585165},{-30.252,0.59519}},{{-6.17185,0.540496},{-16.7197,0.591664},{-31.619,0.608306}},{{-5.7526,0.541761},{-16.2054,0.587326},{-31.3653,0.604081}}},{{{-11.8798,0.62389},{-20.2212,0.610786},{-16.4137,0.51337}},{{-12.0817,0.631621},{-20.7511,0.610844},{-16.9407,0.522958}},{{-9.72746,0.605471},{-20.4903,0.622337},{-15.3363,0.520589}},{{-12.4566,0.627481},{-20.238,0.606098},{-20.7651,0.56974}},{{-11.6712,0.622265},{-18.2649,0.591062},{-19.2569,0.580894}},{{-12.0943,0.630674},{-22.4432,0.633366},{-17.2197,0.537965}}}};

static const double minparams_el_in[6][6][3][2] = {{{{12.2692,-0.583057},{17.6233,-0.605722},{19.7018,-0.518429}},{{12.1191,-0.582662},{16.8692,-0.56719},{20.9153,-0.534871}},{{11.4562,-0.53549},{19.3201,-0.590815},{20.1025,-0.511234}},{{13.202,-0.563346},{20.3542,-0.575843},{23.6495,-0.54525}},{{12.0907,-0.547413},{17.1319,-0.537551},{17.861,-0.493782}},{{13.2856,-0.594915},{18.5707,-0.597428},{21.6804,-0.552287}}},{{{5.35616,-0.531295},{16.9702,-0.583819},{36.3388,-0.612192}},{{6.41665,-0.543249},{17.3455,-0.584322},{37.1294,-0.61791}},{{6.86336,-0.550492},{17.2747,-0.575263},{39.6389,-0.625934}},{{6.82938,-0.558897},{17.8618,-0.599931},{39.3376,-0.631517}},{{6.05547,-0.54347},{15.7765,-0.569165},{35.6589,-0.611349}},{{6.3468,-0.544882},{16.7144,-0.578363},{38.2501,-0.617055}}},{{{6.70668,-0.558853},{17.0627,-0.587751},{36.1194,-0.617417}},{{6.3848,-0.542992},{16.6355,-0.581708},{34.6781,-0.609794}},{{6.36802,-0.539521},{15.9829,-0.569165},{32.5691,-0.59588}},{{5.94912,-0.546191},{18.0321,-0.601764},{36.5238,-0.619185}},{{5.65108,-0.541684},{15.5009,-0.567131},{34.0489,-0.602048}},{{6.71064,-0.547956},{16.4449,-0.577051},{34.4375,-0.602515}}},{{{12.4734,-0.608063},{16.1064,-0.575034},{16.0751,-0.536452}},{{12.1936,-0.6034},{15.9302,-0.571271},{14.2791,-0.520157}},{{12.216,-0.600017},{14.8741,-0.56304},{11.1766,-0.498955}},{{12.7941,-0.616044},{17.1516,-0.583616},{11.6077,-0.500028}},{{12.7448,-0.611315},{16.2814,-0.572461},{13.1033,-0.506663}},{{12.7949,-0.612051},{16.1565,-0.569143},{12.9295,-0.504203}}},{{{7.19022,-0.562083},{16.5946,-0.591266},{31.9033,-0.589167}},{{7.80002,-0.571429},{17.8587,-0.595543},{36.5772,-0.630136}},{{7.96121,-0.569485},{17.8085,-0.592936},{37.553,-0.632848}},{{7.52041,-0.566112},{17.3385,-0.603462},{33.7712,-0.606047}},{{7.35796,-0.562782},{15.2865,-0.57433},{29.8283,-0.574685}},{{7.80003,-0.571429},{16.1751,-0.583286},{39.1972,-0.642803}}},{{{13.4466,-0.633911},{22.0097,-0.62205},{18.8862,-0.519652}},{{13.0534,-0.626648},{20.2994,-0.60581},{19.3973,-0.573994}},{{12.547,-0.62145},{18.9322,-0.596491},{16.2331,-0.546036}},{{14.5339,-0.64585},{20.0211,-0.608462},{19.0405,-0.563914}},{{12.7388,-0.617954},{21.1677,-0.621012},{15.4502,-0.525165}},{{13.4019,-0.63075},{16.6584,-0.554797},{19.0302,-0.55004}}}};

/// Electron and hadron outbending drift chambers fiducial cut parameters
static const double maxparams_el_ha_out[6][6][3][2] = {{{{-9.86221,0.565985},{-16.4397,0.569087},{-29.7787,0.586842}},{{-10.2065,0.565541},{-16.5554,0.571394},{-28.933,0.582078}},{{-8.48034,0.550706},{-16.4397,0.569087},{-27.1037,0.563767}},{{-6.77188,0.53062},{-16.4397,0.569087},{-30.485,0.587534}},{{-8.00705,0.543502},{-16.4038,0.571178},{-27.7934,0.573472}},{{-10.3328,0.571942},{-16.69,0.575252},{-30.8177,0.592418}}},{{{-5.43811,0.550931},{-17.1906,0.57936},{-18.552,0.546789}},{{-5.46281,0.549659},{-18.0351,0.588876},{-17.6981,0.549803}},{{-3.26087,0.531677},{-16.3762,0.578005},{-17.6831,0.55049}},{{-4.5985,0.542017},{-17.2735,0.581566},{-16.7013,0.538853}},{{-6.83053,0.561019},{-16.5082,0.579816},{-18.0846,0.553592}},{{-5.67358,0.5558},{-18.8196,0.594965},{-19.4333,0.560965}}},{{{-12.6317,0.611023},{-16.5644,0.578978},{-11.5882,0.496324}},{{-12.8886,0.614807},{-17.0847,0.584072},{-14.9561,0.532125}},{{-11.4504,0.600574},{-16.3862,0.57885},{-12.3309,0.515431}},{{-12.2256,0.609801},{-16.2134,0.574306},{-12.7661,0.515787}},{{-12.6311,0.611069},{-16.2486,0.577577},{-12.6783,0.519597}},{{-12.6937,0.615423},{-16.1427,0.57847},{-11.5156,0.509458}}},{{{-5.95834,0.538479},{-15.8909,0.570164},{-30.2922,0.586335}},{{-6.15277,0.542134},{-16.1129,0.573794},{-31.6024,0.592681}},{{-6.12341,0.542023},{-16.1611,0.575971},{-29.8604,0.581528}},{{-6.37691,0.546536},{-16.8501,0.580239},{-30.0623,0.580497}},{{-5.96605,0.537402},{-15.7154,0.5704},{-31.2955,0.594146}},{{-5.86704,0.539556},{-16.2268,0.580945},{-31.2345,0.590849}}},{{{-11.7796,0.614043},{-19.0763,0.595015},{-18.804,0.559538}},{{-12.4399,0.623126},{-19.1733,0.600646},{-17.675,0.557016}},{{-10.4158,0.605483},{-18.0044,0.595497},{-17.5441,0.556504}},{{-12.1552,0.617782},{-19.7134,0.603519},{-17.3756,0.549676}},{{-11.3901,0.612121},{-18.2429,0.596796},{-10.0097,0.482578}},{{-12.5004,0.626384},{-19.9266,0.60993},{-16.4668,0.543148}}},{{{-5.60572,0.537153},{-16.3196,0.582537},{-32.4336,0.601487}},{{-5.52369,0.532985},{-15.2055,0.568935},{-31.9046,0.600079}},{{-5.78558,0.546316},{-16.3328,0.583765},{-36.0074,0.617008}},{{-5.82321,0.542839},{-15.9551,0.580441},{-31.4304,0.597132}},{{-5.36526,0.535923},{-15.9219,0.586886},{-30.4245,0.599613}},{{-5.14766,0.53037},{-14.1986,0.561504},{-31.7548,0.60233}}}};

static const double minparams_el_ha_out[6][6][3][2] = {{{{8.07831,-0.548881},{16.4382,-0.569075},{33.7768,-0.607402}},{{8.51057,-0.551773},{16.7782,-0.571381},{32.2613,-0.600686}},{{8.5232,-0.552628},{16.4274,-0.56775},{31.1516,-0.584708}},{{7.98845,-0.544571},{16.4381,-0.569077},{31.8093,-0.595237}},{{7.46705,-0.538557},{16.7414,-0.573345},{31.1888,-0.586751}},{{7.82627,-0.538957},{16.2409,-0.565872},{32.1089,-0.596846}}},{{{7.1519,-0.563678},{16.1038,-0.571795},{20.0449,-0.559802}},{{6.38228,-0.553174},{16.4526,-0.576382},{19.3523,-0.556484}},{{7.11359,-0.561586},{17.2815,-0.578095},{14.9667,-0.53314}},{{5.89053,-0.556406},{17.4946,-0.585038},{17.3607,-0.545739}},{{7.08253,-0.562099},{15.1516,-0.569192},{16.9665,-0.545949}},{{5.53089,-0.546315},{16.4962,-0.574014},{17.9593,-0.545788}}},{{{12.4879,-0.610527},{16.7782,-0.575065},{11.7704,-0.511182}},{{12.1931,-0.604779},{15.6443,-0.560967},{12.7304,-0.515606}},{{12.206,-0.602999},{16.5979,-0.573274},{12.3971,-0.513795}},{{11.5538,-0.604186},{16.6974,-0.576753},{12.7385,-0.517811}},{{12.9718,-0.611968},{17.7233,-0.583943},{10.6601,-0.49233}},{{12.2966,-0.607592},{15.923,-0.564133},{13.9314,-0.525363}}},{{{5.92493,-0.539308},{17.4444,-0.586183},{31.6974,-0.591988}},{{5.467,-0.525876},{16.0649,-0.570869},{30.5937,-0.590071}},{{5.67798,-0.531096},{16.5072,-0.57205},{30.7922,-0.586727}},{{6.85795,-0.558336},{14.9425,-0.545596},{31.3159,-0.592865}},{{6.0155,-0.545283},{16.0649,-0.570869},{30.6644,-0.587002}},{{6.18343,-0.539055},{17.4516,-0.583221},{32.6264,-0.594317}}},{{{12.9118,-0.618907},{19.7061,-0.60171},{18.9352,-0.559461}},{{13.0612,-0.618743},{19.0954,-0.595406},{19.7019,-0.568119}},{{12.4007,-0.613459},{17.544,-0.581147},{12.8175,-0.511017}},{{13.3144,-0.625596},{18.9225,-0.594001},{15.1524,-0.530046}},{{13.101,-0.620887},{18.5616,-0.595279},{14.8807,-0.533111}},{{12.2964,-0.613529},{19.0686,-0.595276},{19.2596,-0.562706}}},{{{5.34118,-0.530584},{16.3015,-0.585185},{38.7808,-0.641362}},{{6.68051,-0.548747},{16.4236,-0.583598},{38.4718,-0.630423}},{{6.87,-0.552602},{16.4285,-0.57977},{36.8889,-0.624053}},{{7.15338,-0.565067},{16.9387,-0.595922},{37.2398,-0.624177}},{{6.06995,-0.550001},{15.7376,-0.577755},{32.6004,-0.601595}},{{6.20459,-0.543148},{14.6326,-0.561623},{39.2154,-0.631762}}}};

bool outbending_hadron_inbending_outbending_electron_DC_fiducial(clas12::region_part_ptr pa, int torus, bool richPid){
  bool response = true;
  int sectorLabel = pa->getSector()-1;
  int pidLabel = -1;
  int pidLUND =pa->getPid(); //LUND to label: 11=0, 2212=1, 211=2, -211=3, 321=4, -321=5.
  if(richPid == true && pa->rich())pidLUND=pa->rich()->getBest_PID();
  switch(pidLUND){
    case 11:
      pidLabel = 0;
      break;
    case 2212:
      pidLabel = 1;
      break;
    case 211:
      pidLabel = 2;
      break;
    case -211:
      pidLabel = 3;
      break;
    case 321:
      pidLabel = 4;
      break;
    case -321:
      pidLabel = 5;
      break;
    default:
      //cout <<"[ERROR] PID not recognized for DC fiducial cut\n";
      response = false;
      return response;
  }
  if(pa->getPid()==11) pidLabel=0;
  double min1=0, min2=0, min3=0, max1=0, max2=0, max3=0;//For 3 DC signal
  double x1=0, y1=0, x2=0, y2=0, x3=0, y3=0;
  if(pa->traj(6,6) && pa->traj(6,18) && pa->traj(6,36)){
    x1 = pa->traj(6,6)->getX();
    y1 = pa->traj(6,6)->getY();
    x2 = pa->traj(6,18)->getX();
    y2 = pa->traj(6,18)->getY();
    x3 = pa->traj(6,36)->getX();
    y3 = pa->traj(6,36)->getY();
    double rotate=0;
    switch(pa->getSector()){
      case 1:
        rotate = 0;
        break;
      case 2:
        rotate = -60;
        break;
      case 3:
        rotate = -120;
        break;
      case 4:
        rotate = -180;
        break;
      case 5:
        rotate = +120;
        break;
      case 6:
        rotate = +60;
        break;
    }
    rotate = rotate*TMath::DegToRad();
    double nx1 = x1 * cos(rotate) - y1 * sin(rotate);
    y1 = x1 * sin(rotate) + y1 * cos(rotate);
    x1 = nx1;
    double nx2 = x2 * cos(rotate) - y2 * sin(rotate);
    y2 = x2 * sin(rotate) + y2 * cos(rotate);
    x2 = nx2;
    double nx3 = x3 * cos(rotate) - y3 * sin(rotate);
    y3 = x3 * sin(rotate) + y3 * cos(rotate);
    x3 = nx3;
    if(torus == -1){
      min1 = minparams_el_in[pidLabel][sectorLabel][0][0]+minparams_el_in[pidLabel][sectorLabel][0][1]*x1;
      max1 = maxparams_el_in[pidLabel][sectorLabel][0][0]+maxparams_el_in[pidLabel][sectorLabel][0][1]*x1;
      min2 = minparams_el_in[pidLabel][sectorLabel][1][0]+minparams_el_in[pidLabel][sectorLabel][1][1]*x2;
      max2 = maxparams_el_in[pidLabel][sectorLabel][1][0]+maxparams_el_in[pidLabel][sectorLabel][1][1]*x2;
      min3 = minparams_el_in[pidLabel][sectorLabel][2][0]+minparams_el_in[pidLabel][sectorLabel][2][1]*x3;
      max3 = maxparams_el_in[pidLabel][sectorLabel][2][0]+maxparams_el_in[pidLabel][sectorLabel][2][1]*x3;
    }else{
      min1 = minparams_el_ha_out[pidLabel][sectorLabel][0][0]+minparams_el_ha_out[pidLabel][sectorLabel][0][1]*x1;
      max1 = maxparams_el_ha_out[pidLabel][sectorLabel][0][0]+maxparams_el_ha_out[pidLabel][sectorLabel][0][1]*x1;
      min2 = minparams_el_ha_out[pidLabel][sectorLabel][1][0]+minparams_el_ha_out[pidLabel][sectorLabel][1][1]*x2;
      max2 = maxparams_el_ha_out[pidLabel][sectorLabel][1][0]+maxparams_el_ha_out[pidLabel][sectorLabel][1][1]*x2;
      min3 = minparams_el_ha_out[pidLabel][sectorLabel][2][0]+minparams_el_ha_out[pidLabel][sectorLabel][2][1]*x3;
      max3 = maxparams_el_ha_out[pidLabel][sectorLabel][2][0]+maxparams_el_ha_out[pidLabel][sectorLabel][2][1]*x3;
    }
    if(y1 <= min1) response=false;
    if(y1 >= max1) response=false;
    if(y2 <= min2) response=false;
    if(y2 >= max2) response=false;
    if(y3 <= min3) response=false;
    if(y3 >= max3) response=false;
  }else response=false; 
  return response;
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

bool inbending_hadron_DC_fiducial(clas12::region_part_ptr ha, bool richPid){
  //This fiducial cut can be applied only for INBENDING HADRONS.
  bool response = true;
  int sectorLabel = ha->getSector()-1;
  //CHECK HERE //Insert the possibility to select CLAS or RICH pid
  int pidLabel = -1;
  int pidLUND =ha->getPid(); //LUND to label: 11=0, 2212=1, 211=2, -211=3, 321=4, -321=5.
  if(richPid == true && ha->rich()->getBest_PID()!=0)pidLUND=ha->rich()->getBest_PID();
  switch(pidLUND){
    case 11:
      pidLabel = 0;
      break;
    case 2212:
      pidLabel = 1;
      break;
    case 211:
      pidLabel = 2;
      break;
    case -211:
      pidLabel = 3;
      break;
    case 321:
      pidLabel = 4;
      break;
    case -321:
      pidLabel = 5;
      break;
    default:
      //cout <<Form("[ERROR] PID not recognized for DC fiducial cut: %d\n",pidLUND);;
      response = false;
      return response;
  }
  double min1=0, min2=0, min3=0, max1=0, max2=0, max3=0;//For 3 DC signal
  double phi1=0, phi2=0, phi3=0, theta1=0, theta2=0, theta3=0;
  double tphi1=0, tphi2=0, tphi3=0;//Temporary phi
  if(ha->traj(6,6) && ha->traj(6,18) && ha->traj(6,36)){
    double x1 = ha->traj(6,6)->getX();
    double y1 = ha->traj(6,6)->getY();
    double z1 = ha->traj(6,6)->getZ();
    double r1 = sqrt(x1*x1+y1*y1+z1*z1);
    double x2 = ha->traj(6,18)->getX();
    double y2 = ha->traj(6,18)->getY();
    double z2 = ha->traj(6,18)->getZ();
    double r2 = sqrt(x2*x2+y2*y2+z2*z2);
    double x3 = ha->traj(6,36)->getX();
    double y3 = ha->traj(6,36)->getY();
    double z3 = ha->traj(6,36)->getZ();
    double r3 = sqrt(x3*x3+y3*y3+z3*z3);
    //
    double conv=TMath::RadToDeg();
    theta1 = conv*acos(z1/r1);
    theta2 = conv*acos(z2/r2);
    theta3 = conv*acos(z3/r3);
    phi1 = conv*atan2(y1/r1,x1/r1);
    phi2 = conv*atan2(y2/r2,x2/r2);
    phi3 = conv*atan2(y3/r3,x3/r3);
    double KK1=0, KK2=0, KK3=0;
    switch(ha->getSector()){
      case 1:
        phi1+=0.;
        phi2+=0.;
        phi3+=0.;
        break;
      case 2:
        phi1+=-60.;
        phi2+=-60.;
        phi3+=-60.;
        break;
      case 3:
        phi1+=-120.;
        phi2+=-120.;
        phi3+=-120.;
        break;
      case 4:
        if(tphi1 > 0)phi1+=-180.;
        else phi1+=+180.;
        if(tphi2 > 0)phi2+=-180.;
        else phi2+=+180.;
        if(tphi3 > 0)phi3+=-180.;
        else phi3+=+180.;
        break;
      case 5:
        phi1+=+120.;
        phi2+=+120.;
        phi3+=+120.;
        break;
      case 6:
        phi1+=+60.;
        phi2+=+60.;
        phi3+=+60.;
        break;
    }
    min1 = minparams_ha_in[pidLabel][sectorLabel][0][0]+ minparams_ha_in[pidLabel][sectorLabel][0][1]*log(theta1)+ minparams_ha_in[pidLabel][sectorLabel][0][2]*theta1+ minparams_ha_in[pidLabel][sectorLabel][0][3
    ]*theta1*theta1;
    max1 = maxparams_ha_in[pidLabel][sectorLabel][0][0]+ maxparams_ha_in[pidLabel][sectorLabel][0][1]*log(theta1)+ maxparams_ha_in[pidLabel][sectorLabel][0][2]*theta1+ maxparams_ha_in[pidLabel][sectorLabel][0][3
    ]*theta1*theta1;
    min2 = minparams_ha_in[pidLabel][sectorLabel][1][0]+ minparams_ha_in[pidLabel][sectorLabel][1][1]*log(theta2)+ minparams_ha_in[pidLabel][sectorLabel][1][2]*theta2+ minparams_ha_in[pidLabel][sectorLabel][1][3
    ]*theta2*theta2;
    max2 = maxparams_ha_in[pidLabel][sectorLabel][1][0]+ maxparams_ha_in[pidLabel][sectorLabel][1][1]*log(theta2)+ maxparams_ha_in[pidLabel][sectorLabel][1][2]*theta2+ maxparams_ha_in[pidLabel][sectorLabel][1][3
    ]*theta2*theta2;
    min3 = minparams_ha_in[pidLabel][sectorLabel][2][0]+ minparams_ha_in[pidLabel][sectorLabel][2][1]*log(theta3)+ minparams_ha_in[pidLabel][sectorLabel][2][2]*theta3+ minparams_ha_in[pidLabel][sectorLabel][2][3
    ]*theta3*theta3;
    max3 = maxparams_ha_in[pidLabel][sectorLabel][2][0]+ maxparams_ha_in[pidLabel][sectorLabel][2][1]*log(theta3)+ maxparams_ha_in[pidLabel][sectorLabel][2][2]*theta3+ maxparams_ha_in[pidLabel][sectorLabel][2][3
    ]*theta3*theta3;
    if(phi1 < min1) response=false;
    if(phi1 > max1) response=false;
    if(phi2 < min2) response=false;
    if(phi2 > max2) response=false;
    if(phi3 < min3) response=false;
    if(phi3 > max3) response=false;
  }else response = false;
  return response;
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


/*
   bool calorimeter_fiducial(clas12::region_part_ptr p){
   booil response=true;
   /if(p->
   }
   */

bool invertHelicity(int runNumber)
{
  if(runNumber == 11) return false; //SIMULATION
  if(runNumber >= 5032 && runNumber <= 5666) return true; //RGA FALL2018
  if(runNumber >= 6616 && runNumber <= 6783) return true; //RGA SPRING2019
  if(runNumber >= 6120 && runNumber <= 6604) return true; //RGB SPRING2019
  if(runNumber >= 11093 && runNumber <= 11283) return false; //RGB FALL2019
  if(runNumber >= 11284 && runNumber <= 11300) return true; //RGB FALL2019
  if(runNumber >= 11323 && runNumber <= 11571) return false; //RGB SPRING2020
  cout <<Form("Run %d not included in invertHelicity method\n",runNumber);
  return false;
}

float RunBeamPolarization(Int_t run, Bool_t v) {
  /* RGA */
  if     (run>= 5032 && run<= 5332) return v? 0.8592 : 0.01290; //rga_fa18, before Wien angle change
  else if(run>= 5333 && run<= 5666) return v? 0.8922 : 0.02509; //rga_fa18, after Wien angle change
  else if(run>= 6616 && run<= 6783) return v? 0.8453 : 0.01474; //rga_sp19 https://logbooks.jlab.org/entry/3677077
  /* RGB */
  else if(run>= 6142 && run<= 6149) return v? 0.81132 : 0.01505; //rgb_sp19
  else if(run>= 6150 && run<= 6188) return v? 0.82137 : 0.01491; //https://clasweb.jlab.org/wiki/images/c/ca/Moller_Runs_15Jan.pdf
  else if(run>= 6189 && run<= 6260) return v? 0.83598 : 0.01475;
  else if(run>= 6261 && run<= 6339) return v? 0.80770 : 0.01449;
  else if(run>= 6340 && run<= 6342) return v? 0.85536 : 0.01484;
  else if(run>= 6344 && run<= 6399) return v? 0.87038 : 0.01474;
  else if(run>= 6420 && run<= 6476) return v? 0.88214 : 0.01502;
  else if(run>= 6479 && run<= 6532) return v? 0.86580 : 0.01460;
  else if(run>= 6533 && run<= 6603) return v? 0.87887 : 0.01454;
  else if(run>=11013 && run<=11309) return v? 0.84983 : 0.02929; //rgb_fa19
  else if(run>=11323 && run<=11334) return v? 0.87135 : 0.01464; //rgb_wi20
  else if(run>=11335 && run<=11387) return v? 0.85048 : 0.01530;
  else if(run>=11389 && run<=11571) return v? 0.84262 : 0.01494; //NOTE: table last updated 1/15/2020, but run ended on 1/30
  /* MC */
  else if(run==11) return v? 0.86 : 0.0; //MC
  else {
    fprintf(stderr,"ERROR: RunBeamPolarization unknown for run %d\n",run);
    return 0.0;
  };
};
//
//
