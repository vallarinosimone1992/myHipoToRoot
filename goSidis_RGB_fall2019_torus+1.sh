#!/bin/tcsh


#SBATCH -t 96:00:00
#SBATCH --mem=48000


clas12root  'sidis/full_sidis.cxx("data_lists/rgb_fall2019_torus+1.txt")' -l -b -q
