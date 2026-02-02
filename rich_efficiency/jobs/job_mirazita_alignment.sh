#!/bin/tcsh
#SBATCH -t 12:00:00
#SBATCH --mem=36000
#SBATCH --output=logs/log_mirazita_alignment.txt

clas12root 'analysis.cxx("lists/mirazita_alignment.txt")' -l -b -q
