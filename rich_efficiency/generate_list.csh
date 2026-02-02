#!/bin/csh

# Directory base
#set BASEDIR = "/cache/clas12/rg-a/production/recon/fall2018/torus-1/pass2/main/dst/recon"
#set BASEDIR = "/cache/clas12/rg-a/production/recon/spring2018/10.59gev/torus-1/pass1/dst/recon"
set BASEDIR = "/cache/clas12/rg-a/production/recon/spring2019/torus-1/pass2/dst/recon"

# Directory di output
set OUTDIR = "$PWD/lists"

# Crea la directory di output se non esiste
if ( ! -d $OUTDIR ) then
    mkdir -p $OUTDIR
endif

# Loop su tutte le sottocartelle
foreach dir ($BASEDIR/*)
    if ( -d $dir ) then
        set RUNID = `basename $dir`
        set OUTFILE = "$OUTDIR/run_${RUNID}.txt"

        # Prima riga con il percorso del file .root
        echo "/volatile/clas12/valla/rich_efficiency_output/run_${RUNID}.root" > $OUTFILE

        # Aggiungi tutti i file .hipo (ordinati alfabeticamente)
        foreach file ($dir/*.hipo)
            echo "$file" >> $OUTFILE
        end

        echo "Creato: $OUTFILE"
    endif
end

