#!/bin/bash

# Directory dei file di configurazione
#config_dir="RGA_fall2018_lists"
#config_dir="RGA_fall2018_torus+1_lists"
#config_dir="RGA_spring2019_lists"
config_dir="RGB_spring2019_lists"
#config_dir="RGB_fall2019_torus+1_lists"
#config_dir="RGB_spring2020_lists"

# Parametri SLURM
time_limit="03:00:00"
memory="2000"

echo "$config_dir"

# Per ogni file di configurazione nella cartella
for config_file in "$config_dir"/*.txt; do
    # Estrai il numero di run dal nome del file per usarlo come nome del job
    run_number=$(basename "$config_file" | grep -oP '\d+')

    # Crea uno script temporaneo di sottomissione SLURM
    job_script="job_${run_number}.sh"
    log_file="logs/log_run_${run_number}.txt"
    cat << EOF > "$job_script"
#!/bin/tcsh
#SBATCH -t $time_limit
#SBATCH --mem=$memory
#SBATCH --output=$log_file

clas12root 'sidis/make_tree_25_01.cxx("$config_file")' -l -b -q
EOF

    # Sottometti il job SLURM e poi elimina lo script temporaneo
    sbatch "$job_script"
    #echo "$job_script"
    sleep 0.1
    #rm "$job_script"
done

echo "Tutti i job sono stati sottomessi."

