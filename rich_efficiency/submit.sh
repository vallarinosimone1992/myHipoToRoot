#!/bin/bash

USER=valla            # tuo username su SLURM
JOB_DIR="jobs"        # dove sono gli script
LOG_DIR="logs"
mkdir -p "$LOG_DIR"

# Lista dei job già in coda
current_jobs=$(squeue -u $USER -h -o "%j")  # %j = nome del job

echo "Job attualmente in coda:"
echo "$current_jobs"
echo "---------------------------"

# Loop su tutti gli script dei job
for script in "$JOB_DIR"/job_*.sh; do
    # Nome base del job (es. job_005032)
    job_name=$(basename "$script" .sh)

    # Controlla se il job è già in coda
    if echo "$current_jobs" | grep -q "^$job_name\$"; then
        echo "Il job $job_name è già in coda. Salto."
    else
        # Sottometti il job
        sbatch "$script"
        echo "Sottomesso job: $job_name"
        sleep 0.1   # pausa per evitare problemi di submit troppo veloce
    fi
done

echo "---------------------------"
echo "Controllo completato."

