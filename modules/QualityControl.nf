// Ejecuta FastQC en los dos archivos de cada muestra.

process FastQC {

    conda 'bioconda::fastqc=0.12.1'

    input:
        // Identificador de muestra y archivos de lecturas pareadas.
        tuple val(sample), val(single_end), path(reads)

    output:
        // Informes HTML y archivos ZIP generados por FastQC.
        path('*_fastqc.{zip,html}')

    script:
    // Analiza ambos archivos FASTQ.
    """
    fastqc ${reads}
    """
}

// Combina los resultados de FastQC en un único informe.
process MultiQC {

    conda 'conda-forge::python=3.11 conda-forge::numpy=1.26.4 bioconda::multiqc=1.27.1'

    input:
        // Archivos de resultados recopilados de FastQC.
        path(results_fastqc_files)

    output:
        // Informe resumen en formato HTML.
        path('multiqc_report.html')

    script:
    // Examina los archivos disponibles en el directorio de trabajo.
    """
    multiqc .
    """

}

process FastP {

    tag "$sample"

    conda 'bioconda::fastp=1.3.6'

    input:
        // Identificador de muestra, flag single_end y lista de reads
        tuple val(sample), val(single_end), path(reads)

    output:
        // Identificador de muestra, flag single_end y 1 o 2 archivos de lecturas trimmed.
        tuple val(sample), val(single_end), path("${sample}_clean*.fq.gz"), emit: reads
        // Archivos TXT y JSON generados por fastp.
        path("${sample}_fastp.{json,html}"), emit: reports

    script:
    if (single_end) {
        """
        fastp \\
            -i ${reads[0]} \\
            -o ${sample}_clean.fq.gz \\
            -w 8 \\
            -j ${sample}_fastp.json \\
            -h ${sample}_fastp.html
        """
    } else {
        """
        fastp \\
            -i ${reads[0]} \\
            -I ${reads[1]} \\
            -o ${sample}_clean_1.fq.gz \\
            -O ${sample}_clean_2.fq.gz \\
            --detect_adapter_for_pe \\
            -w 8 \\
            -j ${sample}_fastp.json \\
            -h ${sample}_fastp.html
        """
    }
}
