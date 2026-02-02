#!/bin/bash

#SBATCH -t 96:00:00
#SBATCH --mem=48000

#module unload clas12/pro
#module load clas12/pro
clas12root  'sidis/full_sidis.cxx("data_lists/quick_test.txt")' -l -b -q
