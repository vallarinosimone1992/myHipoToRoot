#!/bin/bash

# Percorsi
input_file="data_lists/rgb_fall2019_torus+1.txt"
output_dir="RGB_fall2019_torus+1_lists"

# Crea la cartella di output se non esiste
mkdir -p "$output_dir"

# Leggi il file di input, con la prima riga come output base path
output_base_path=$(head -n 1 "$input_file")

# Leggi le righe successive per i singoli file di input
tail -n +2 "$input_file" | while read -r input_path; do
    # Estrai il numero di run dal nome del file .hipo (es. nSidis_005032.hipo)
    run_number=$(basename "$input_path" | grep -oP '\d+')

    # Definisci il path completo per l'output file, inserendo il run number
    output_path="${output_base_path%.root}_$run_number.root"

    # Definisci il nome del file di output che conterrà path output e input
    output_file="$output_dir/list_$run_number.txt"

    # Scrivi nel file di output il path completo di output e l'input path
    echo "$output_path" > "$output_file"
    echo "$input_path" >> "$output_file"
done

echo "Script completato. I file sono stati salvati nella cartella '$output_dir'."

