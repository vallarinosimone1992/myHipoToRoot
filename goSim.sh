#!/bin/bash

#SBATCH -t 96:00:00
#SBATCH --mem=48000

#module unload clas12/pro
#module load clas12/pro
clas12root  'sidis/full_sidis.cxx("data_lists/simulation_22GeV.txt")' -l -b -q
