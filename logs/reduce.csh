#!/bin/csh

# Cicla su tutti i file .txt nella directory corrente
foreach file (*.txt)
    if (-f $file) then
        # Usa sed per eliminare la riga esatta, senza usare variabili
        sed '/^WARNING: the charge stored in the Pass 1 QADB for Run Groups A, B, K, and M is NOT quite correct, and may be off by ~1%, depending on the particular runs! This will be fixed for their Pass 2 data sets.$/d' $file > tmpfile
        mv tmpfile $file
    endif
end

