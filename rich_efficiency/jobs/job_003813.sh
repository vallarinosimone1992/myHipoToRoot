#!/bin/tcsh
#SBATCH -t 06:00:00
#SBATCH --mem=8000
#SBATCH --output=logs/log_run_003813.txt

clas12root 'analysis.cxx("lists/run_003813.txt")' -l -b -q
