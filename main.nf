// Importar procesos
include { FastQC; MultiQC; FastP } from './modules/QualityControl.nf'
include { HISAT2_Align; FeatureCounts } from './modules/AlignmentCounts.nf'
include { DiffExp } from './modules/DifferentialExpression.nf'

// Parámetros configurables del workflow.
params {
    reads: String = null // Lecturas (obligatorio)
    single_end: Boolean = false // true para single-end, false para paired-end
    metadata: String = 'data/tsv/samplesheet.tsv' // TSV con: sample, condition, batch, diffexp... (una fila por muestra)
    contrasts: String = 'data/tsv/contrasts.tsv' // TSV con: id, variable, reference, target[, design] (una fila por comparación)
    design: String = '~ condition' // Fórmula del modelo (por defecto para todos los contrastes)
    padj: Float = 0.05 // Umbral de p-valor ajustado
    lfc: Float = 1.0 // Umbral de |log2FoldChange|
    min_count: Integer = 10 // Mínimo de cuentas (suma de todas las muestras) para conservar un gen
    index: String     = null // Directorio con genoma indexado de la especie (obligatorio)
    gtf: String       = null // Anotaciones del genoma de referencia (obligatorio)
}

// Workflow
workflow {
    main:
        // Comprobación de parámetros obligatorios
        if (!params.reads || !params.index || !params.gtf) {
            error "ERROR: Debes indicar las rutas obligatorias mediante --reads, --index y --gtf (o en un archivo -params-file params.yml)."
        }

        // Detecta 1 o 2 archivos de lecturas según params.single_end
        // Guarda (sample, single_end, read_list)
        // Si es paired-end, encuentra pares de lecturas
        fastq_ch = channel
            .fromFilePairs(params.reads, size: params.single_end ? 1 : 2, checkIfExists: true)
            .map{ sample, reads -> tuple(sample, params.single_end, reads) }
        
        // Muestras del csv
        samples_ch = channel
            .fromPath(params.metadata)
            .splitCsv(header: true, sep: '\t') // Dividimos en columnas
            .map{row -> tuple(row.sample, row)} // Guardar tupla muestra y fila completa
        
        // Comprueba que solo se usan las muestras de metadata (failOnMismatch: true)
        reads_ch = fastq_ch
            .join(samples_ch, failOnMismatch: true) // Combina los canales fastq_ch y samples_ch en base al nombre de muestra (común)
            .map{sample, single_end, reads, meta -> tuple(sample, single_end, reads)} // Descarta los valores de samples_ch (no necesarios para FASTQC)

        // Ejecuta FastQC y entrega todos sus resultados a MultiQC.
        FastQC(reads_ch)
        MultiQC(FastQC.out.collect()) // Con collect() se agrupan todos los archivos en una lista
        FastP(reads_ch)
        HISAT2_Align(FastP.out.reads, params.index)

        // Lista con todos los bam
        bams_ch = HISAT2_Align.out.bam
            .map { sample, bam, bai -> bam } // Extrae solo el bam de las tuplas saple, bam, bai
            .collect() // Lista de bams

        // Parámetro single_end para ajustar las flags de conteo
        FeatureCounts(bams_ch, params.gtf, params.single_end)

        // Contrastes: una tupla por fila de "contrasts"
        contrasts_ch = channel
            .fromPath(params.contrasts, checkIfExists: true)
            .splitCsv(header: true, sep: '\t')
            .map{row -> tuple(row.id, row.variable, row.reference, row.target, row.design ?: params.design)}
        
        // Análisis de expresión diferencial (para cada contraste)
        // La matriz de conteos y la tabla de metadatos se reutilizan.
        DEGA(
            file("${projectDir}/scripts/DiffExp.R", checkIfExists: true),
            FeatureCounts.out.counts,
            file(params.metadata, checkIfExists: true),
            contrasts_ch,
            params.padj,
            params.lfc,
            params.min_count,
            file(params.gtf, checkIfExists: true)
        )

    publish:
        // Expone los resultados de ambos procesos para su publicación.
        fastqc = FastQC.out
        multiqc = MultiQC.out
        clean_fastq = FastP.out.reads
        fastq_reports = FastP.out.reports
        bam_files = HISAT2_Align.out.bam
        hisat2_summary = HISAT2_Align.out.summaries
        counts = FeatureCounts.out.counts
        counts_summary = FeatureCounts.out.summary
        de_results = DiffExp.out.results
}

// Define los directorios de publicación y copia los resultados a ellos.
output{
    fastqc {
        path 'fastqc'
        mode 'copy'
    }
    multiqc {
        path 'multiqc'
        mode 'copy'
    }
    clean_fastq {
        path 'FastP/clean_fastq'
        mode 'copy'
    }
    fastq_reports {
        path 'FastP/reports'
        mode 'copy'
    }
    bam_files {
        path 'alignment'
        mode 'copy'
    }
    hisat2_summary {
        path 'alignment'
        mode 'copy'
    }
    counts {
        path 'counts'
        mode 'copy'
    }
    counts_summary {
        path 'counts'
        mode 'copy'
    }
    de_results {
        path 'DGE_results'
        mode 'copy'
    }
}
