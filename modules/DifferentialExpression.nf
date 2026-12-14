// Análisis de expresión diferencial con DESeq2.
process DEGA {

    tag "${id}" // Nombre de la variable con la que se contrasta

    // Entorno para ejecutar el script .R
    conda "conda-forge::r-base=4.5 conda-forge::r-ggplot2 conda-forge::r-ggrepel bioconda::bioconductor-deseq2=1.50.2"

    input:
        path(script) // DiffExp.R
        path(counts) // Matriz de cuentas de featureCounts
        path(metadata) //samplesheet.tsv
        tuple val(id), val(variable), val(reference), val(target), val(design) // Fila de contrasts.tsv
        val(padj) // Umbral de p-valor ajustado
        val(lfc) // Umbral de |log2FC|
        val(min_count) // Mínimo de genes poco expresados
        path(gtf) // Anotaciones GTF para mapear gene_name
    output:
        path("${id}"), emit: results
    
    script:
    // Pasa el argumento --design si no está vacío
    def design_opt = "" // Variable vacía
    // Si tiene contendido se quitan espacios en blanco y se asigna: "--design 'formula'"
    if (design && design.trim()) {
        design_opt = "--design '${design}'"
    }

    """
    Rscript ${script} \\
        --counts ${counts} \\
        --metadata ${metadata} \\
        --contrast_var '${variable}' \\
        --ref '${reference}' \\
        --target '${target}' \\
        ${design_opt} \\
        --padj ${padj} \\
        --lfc ${lfc} \\
        --min_count ${min_count} \\
        --gtf ${gtf} \\
        --outdir '${id}'
    """
}
