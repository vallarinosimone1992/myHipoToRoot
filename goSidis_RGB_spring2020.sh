#!/bin/tcsh

#SBATCH -t 96:00:00
#SBATCH --mem=48000

clas12root  'sidis/full_sidis.cxx("data_lists/rgb_spring2020.txt")' -l -b -q
