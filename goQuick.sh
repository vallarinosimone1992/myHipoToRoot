#!/bin/tcsh


#SBATCH -t 96:00:00
#SBATCH --mem=48000


clas12root  'sidis/full_sidis.cxx("data_lists/test.txt")' -l -b -q
