#!/bin/tcsh

# Stringa di default da rimuovere
set default_pattern="WARNING: QADB::Query could not find runnum"

# Se è stato passato un argomento, usa quello; altrimenti usa la stringa di default
if ( $#argv >= 1 ) then
    set pattern="$1"
else
    set pattern="$default_pattern"
endif

echo "Rimuovo le righe contenenti: '$pattern'"

# Ciclo su tutti i file .txt nella directory corrente
foreach file (*.txt)
    if ( -f "$file" ) then
        echo "Pulisco $file ..."
        # Usa grep con -F per considerare la stringa come testo letterale
        grep -v -F "$pattern" "$file" >! tmpfile
        mv tmpfile "$file"
    endif
end

echo "Operazione completata."

