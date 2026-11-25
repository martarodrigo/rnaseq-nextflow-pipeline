#!/bin/bash

CARPETA_OBJETIVO="ruta/a/tu_carpeta"

mkdir -p clean_fastq

find "$CARPETA_OBJETIVO" -type f -name "*_1.fq.gz" | while read -r r1; do

    r1_filename=$(basename "$r1")
    base="${r1_filename/_1.fq.gz/}"
    r2="${r1/_1.fq.gz/_2.fq.gz}"
    
    if [ ! -f "$r2" ]; then
        echo "ADVERTENCIA: No se encontró el archivo par $r2. Saltando muestra ${base}..."
        continue
    fi

    echo "=================================================="
    echo "Procesando muestra: ${base}"
    echo "=================================================="
    
    fastp \
      -i "$r1" \
      -I "$r2" \
      -o "clean_fastq/${base}_clean_1.fq.gz" \
      -O "clean_fastq/${base}_clean_2.fq.gz" \
      --detect_adapter_for_pe \
      -w 8 \
      -j "clean_fastq/${base}_fastp.json" \
      -h "clean_fastq/${base}_fastp.html"

done

