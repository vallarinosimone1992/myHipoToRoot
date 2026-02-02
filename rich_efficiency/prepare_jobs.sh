#!/bin/bash

# Directory dei file di configurazione
config_dir="lists"

# Directory dei log
log_dir="logs"
mkdir -p "$log_dir"

# Directory dei job script
job_dir="jobs"
mkdir -p "$job_dir"

# Parametri SLURM
time_limit="06:00:00"
memory="8000"

# Loop su tutti i file .txt nella cartella
for config_file in "$config_dir"/*.txt; do

    # Estrai il numero di run dal nome del file
    run_number=$(basename "$config_file" | grep -oP '\d+')

    # Nome dello script di job
    job_script="$job_dir/job_${run_number}.sh"

    # Nome del log file
    log_file="$log_dir/log_run_${run_number}.txt"

    # Creo lo script tcsh per SLURM
    cat << EOF > "$job_script"
#!/bin/tcsh
#SBATCH -t $time_limit
#SBATCH --mem=$memory
#SBATCH --output=$log_file

clas12root 'analysis.cxx("$config_file")' -l -b -q
EOF

    chmod +x "$job_script"

    # Sottometti il job SLURM
    #sbatch "$job_script"

    # Piccola pausa per evitare problemi di sottomissione veloce
    sleep 0.1
done

echo "Tutti i job sono pronti per essere sottomessi."

