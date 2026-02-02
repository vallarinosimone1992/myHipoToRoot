#!/bin/tcsh
#SBATCH -t 06:00:00
#SBATCH --mem=8000
#SBATCH --output=logs/log_run_003807.txt

clas12root 'analysis.cxx("lists/run_003807.txt")' -l -b -q
