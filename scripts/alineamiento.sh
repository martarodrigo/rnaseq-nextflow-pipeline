#!/bin/bash


INDEX="/home/ssanchezm/Descargas/genomas/Raton/Raton_39/genome_index"
FASTQ_DIR="clean_fastq"
OUTPUT_DIR="02.AlignedData"


mkdir -p "$OUTPUT_DIR"


for r1 in "$FASTQ_DIR"/*_clean_1.fq.gz; do
    
   
    r2="${r1/_clean_1.fq.gz/_clean_2.fq.gz}"
    
   
    base=$(basename "$r1" _clean_1.fq.gz)
    
    echo "=================================================="
    echo "Procesando muestra: ${base}"
    echo "=================================================="
    
   
    BAM_OUT="${OUTPUT_DIR}/${base}_sorted.bam"
    

    echo "-> Alineando y ordenando..."
    hisat2 -p 6 -x "$INDEX" -1 "$r1" -2 "$r2" 2> "${OUTPUT_DIR}/${base}_summary.txt" | \
    samtools sort -@ 2 -o "$BAM_OUT" -
   
    echo "-> Indexando BAM..."
    samtools index "$BAM_OUT"

done


