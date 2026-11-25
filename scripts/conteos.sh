#!/bin/bash
GTF_REF="/home/ssanchezm/Descargas/genomas/Raton/Raton_39/genomic.gtf"
OUTPUT_TXT="counts_raw_matrix.txt"

echo " Iniciando featureCounts para muestras Paired-End..."

# --- EJECUCIÓN DEL COMANDO ---
featureCounts \
  -p \
  --countReadPairs\
  -B \
  -T 8 \
  -a "$GTF_REF" \
  -t exon \
  -g gene_id \
  -o "$OUTPUT_TXT" \
  *.bam

echo " Matriz guardada en: $OUTPUT_TXT"
