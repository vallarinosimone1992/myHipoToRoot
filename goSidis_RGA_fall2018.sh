#!/bin/tcsh

#SBATCH -t 96:00:00
#SBATCH --mem=48000


clas12root  'sidis/make_tree_25_01.cxx("data_lists/rga_fall2018.txt")' -l -b -q
