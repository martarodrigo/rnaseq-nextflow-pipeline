// Alineamiento
process HISAT2_Align {
    tag "$sample"

    conda "bioconda::hisat2=2.2.2 bioconda::samtools=1.19"

    input:
        // Identificador de muestra y archivos de lecturas pareadas.
        tuple val(sample), val(single_end), path(reads)
        val(index)

    output:
        tuple val(sample), path("${sample}_sorted.bam"), path("${sample}_sorted.bam.bai"), emit: bam
        path("${sample}_summary.txt"), emit: summaries

    script:
    // Selecciona -U para single-end o -1/-2 para paired-end
    def input_reads = single_end ? "-U ${reads[0]}" : "-1 ${reads[0]} -2 ${reads[1]}"
    """
    echo "=================================================="
    echo "Procesando muestra: ${sample}"
    echo "=================================================="

    echo "-> Alineando y ordenando..."
    hisat2 -p 6 -x ${index} ${input_reads} 2> ${sample}_summary.txt | \\
    samtools sort -@ 2 -o ${sample}_sorted.bam -

    echo "-> Indexando BAM..."
    samtools index ${sample}_sorted.bam
    """
}

// Cuentas
process FeatureCounts {

    conda "bioconda::subread=2.1.1"

    input:
        path(bams) // Archivos bam
        path(gtf) // Genoma de referencia en formaro gtf
        val(single_end)

    output:
        path("counts_raw_matrix.tsv"), emit: counts // Matriz de conteos generada
        path("counts_raw_matrix.tsv.summary"), emit: summary

    script:
    // Solo añade los flags de lecturas pareadas si single_end es false
    def pe_flags = single_end ? "" : "-p --countReadPairs -B"
    // -p (entrada paired-end), --countReadPairs (cuenta pares de lecturas),
    // -B (ambos pares alineados), -a (archivo gtf), -t exon (C3 = exon),
    // -g (agrupa (columna gen_id)), -o (output name)
    """
    echo " Iniciando featureCounts para muestras Paired-End..."

    featureCounts \\
        ${pe_flags} \\
        -T 8 \\
        -a ${gtf} \\
        -t exon \\
        -g gene_id \\
        -o "counts_raw_matrix.tsv" \\
        ${bams}
    """
}