#!/bin/tcsh
#SBATCH -t 12:00:00
#SBATCH --mem=36000
#SBATCH --output=logs/log_mirazita_alignment_ft.txt

clas12root 'analysis.cxx("lists/mirazita_alignment_ft.txt")' -l -b -q
