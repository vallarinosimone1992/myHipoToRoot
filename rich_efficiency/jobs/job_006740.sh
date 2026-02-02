#!/bin/tcsh
#SBATCH -t 06:00:00
#SBATCH --mem=8000
#SBATCH --output=logs/log_run_006740.txt

clas12root 'analysis.cxx("lists/run_006740.txt")' -l -b -q
