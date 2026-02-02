#!/bin/bash

# File contenente i job falliti
FAILED_FILE="logs/failed.txt"

# Leggi il file riga per riga
while IFS=: read -r logfile error; do
  # Estrai il numero del job dalla parte iniziale del nome del file
  job_id=$(echo "$logfile" | sed 's/log_run_//; s/\.txt//')

  # Costruisci il nome del file dello script job
  job_script="job_${job_id}.sh"

  # Verifica se lo script del job esiste
  if [[ -f "$job_script" ]]; then
    # Sottometti il job su SLURM
    echo "Sottomettendo $job_script..."
    sbatch "$job_script"
  else
    echo "Errore: $job_script non trovato."
  fi
done < "$FAILED_FILE"

