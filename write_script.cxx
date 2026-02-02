void write_script(){
  string fInName="rga_run.dat";
  string runGroup="rg-a";
  string period="spring2019";
  string torus="-";
  bool debug=true;
  vector<int> vrun;
  ifstream fIn;
  fIn.open(Form("%s",fInName.c_str()));
  if(!fIn.is_open()){ 
    cout <<"[ERROR] Unable to open input file\n";
    gSystem->Exit(1);
  }else{
    string line;
    while(getline(fIn,line)){
      stringstream ss;
      ss << line;
      int trun=0;
      ss >> trun;
      if(trun!=0) vrun.push_back(trun);
    }
  }
  fIn.close();
  vector<string> vlist;
  string list="";
  for(int i = 0; i < vrun.size(); i++){
    if(i%8==0){
      if(i!=0)vlist.push_back(list);
      cout <<"Here: " <<i  <<" " <<vrun[i]<<endl;
      list=Form("%d",vrun[i]);
    }else {
      list.append(Form(" %d",vrun[i]));
      if(i==vrun.size()-1)vlist.push_back(list);
    }
  }
  for(auto l : vlist) cout <<l.c_str() <<endl;
  ofstream fOut;
  for(int i = 0; i < vlist.size(); i++){
    fOut.open(Form("get_rich_events_%02d.sh",i));
    fOut <<Form("#!/bin/bash\n\n#SBATCH -t 36:00:00\n\n");
    fOut <<Form("for I in %s\ndo\n",vlist[i].c_str());
    fOut <<Form("hipo-utils -filter -b '*::*' -e 'RICH::Particle' -o rich_events_00${I}.hipo /cache/clas12/%s/production/recon/%s/torus%s1/pass2/dst/recon/00${I}/*\n",runGroup.c_str(),period.c_str(),torus.c_str());
    fOut<<"done \n";
    fOut.close();
    if(debug){cout <<Form("#!/bin/bash\n\n#SBATCH -t 36:00:00\n\n");
      cout <<Form("for I in %s\ndo\n",vlist[i].c_str());
      cout <<Form("hipo-utils -filter -b '*::*' -e 'RICH::Particle' -o rich_events_00${I}.hipo /cache/clas12/%s/production/recon/%s/torus%s1/pass2/dst/recon/00${I}/*\n",runGroup.c_str(),period.c_str(),torus.c_str());
      cout<<"done \n";
    }
  }
}
