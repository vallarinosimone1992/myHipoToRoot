#!/bin/tcsh
#SBATCH -t 06:00:00
#SBATCH --mem=8000
#SBATCH --output=logs/log_run_005159.txt

clas12root 'analysis.cxx("lists/run_005159.txt")' -l -b -q
