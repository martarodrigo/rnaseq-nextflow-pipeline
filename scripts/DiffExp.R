#!/usr/bin/env Rscript

# ============================================================================
# Análisis de expresión diferencial con DESeq2

# Uso:
# Rscript DiffExp2_v3.R --counts counts.tsv --metadata samplesheet.tsv \
#        --contrast_var condition --ref control --target treatment \
#        [--design "~ batch + condition"] [--outdir DGE_results] [--padj 0.05] \
#        [--lfc 1] [--min_count 10] [--annotation gene_annotation.tsv]
# ============================================================================

# Carga de librerías
suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
})

# 1. Lectura de argumentos de la terminal
raw_args <- if (interactive()) {
  c("--counts", "counts_simulado.tsv",
    "--metadata", "samplesheet.tsv",
    "--contrast_var", "condition",
    "--ref", "control",
    "--target", "treatment",
    "--outdir", "DGE_results",
    "--annotation", "gene_annotation.tsv")
} else {
  commandArgs(trailingOnly = TRUE)
}

#raw_args <- commandArgs(trailingOnly = TRUE) 

use_example <- paste(
  "Uso:\n  Rscript DiffExp.R --counts <counts.tsv> --metadata <samplesheet.tsv> ",
  "--contrast_var <variable> --ref <referencia> --target <grupo> ",
  "[--design FORMULA] [--outdir DIR] [--padj N] [--lfc N] [--min_count N] [--annotation FILE]"
)


# Comprobamos que haya argumentos en tuplas "--clave valor"
if (length(raw_args) == 0 || 
    length(raw_args) %% 2 != 0) {
  stop(use_example)
}

# Extraemos los nombres de los argumentos y quitamos los '--'
arg_keys   <- sub("^--", "", raw_args[c(TRUE, FALSE)]) # Claves
arg_values <- raw_args[c(FALSE, TRUE)] # Valores
# Relacionamos pares clave:valor en una lista
cli_args   <- setNames(as.list(arg_values), arg_keys)

# Comprobamos que los argumentos están bien escritos
known_args <- c("counts", "metadata", "contrast_var", "ref", "target", "design",
                "outdir", "padj", "lfc", "min_count", "annotation", "gtf")
unknown_args <- setdiff(arg_keys, known_args)
if (length(unknown_args) > 0) {
  cat("[AVISO] Argumentos no reconocidos se ignoran:",
      paste("--", unknown_args, collapse = " "), "\n")
}


# Función para elegir el valor por defecto si es NULL
get_arg <- function(name, default) {
# Da un valor por defecto a una variable si esta es nula.
#  
# Params:
#   name (str): Nombre de la variable a evaluar.
#   default (str/int): Valor de la variable por defecto.
#
# Returns:
#   value (str/int): Valor de la variable original o por defecto.
  value <- cli_args[[name]]
  if (is.null(value)) {
    return(default)
    }
  else {
    return(value)
    }
}

# Asignamos parámetros por defecto si no se han pasado por terminal 
counts_file <- get_arg("counts", NULL)
metadata_file <- get_arg("metadata", NULL)
annotation_file <- get_arg("annotation", NULL)
gtf_file <- get_arg("gtf", NULL)
contrast_var <- get_arg("contrast_var", "condition")
ref_level       <- get_arg("ref", NULL)
target_level       <- get_arg("target", NULL)
outdir <- get_arg("outdir", "DGE_results")
design_arg       <- get_arg("design", NULL)
padj_cutoff <- as.numeric(get_arg("padj", 0.05))
lfc_cutoff <- as.numeric(get_arg("lfc", 1))
min_count <- as.numeric(get_arg("min_count", 10))

if (is.null(counts_file) | is.null(metadata_file)) {
  stop("Faltan los archivos counts y/o metadata.\n", use_example)
}
if (is.null(ref_level)) stop("Falta --ref (la referencia siempre se indica: define el signo del log2FC).\n", use_example)
for (f in c(counts_file, metadata_file, annotation_file, gtf_file)) {
  if (!is.null(f) && f != "" && !file.exists(f)) stop("No existe el archivo: ", f)
}
if (anyNA(c(padj_cutoff, lfc_cutoff, min_count))) stop("--padj, --lfc y --min_count deben ser numéricos.")


# Organizamos los directorios de salida
dir_tables <- file.path(outdir, "tables")
dir_plots  <- file.path(outdir, "plots")
dir.create(dir_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_plots,  recursive = TRUE, showWarnings = FALSE)


# 2. Lectura de archivos tsv
# Función para leer archivos TSV con protección de formato
read_tsv_clean <- function(file_path) {
  read.delim(
    file_path, 
    sep = "\t", 
    header = TRUE, 
    row.names = 1, 
    check.names = FALSE, 
    stringsAsFactors = FALSE, 
    fileEncoding = "UTF-8-BOM", 
    comment.char = "#", 
    strip.white = TRUE
  )
}

cat("[1/6] Cargando y validando archivos de entrada (TSV)...\n")
counts_raw <- read_tsv_clean(counts_file)
metadata    <- read_tsv_clean(metadata_file)

# Limpiamos los datos si vienen de featureCounts (eliminamos columnas)
annotation_cols <- intersect(c("Chr", "Start", "End", "Strand", "Length"), 
                             colnames(counts_raw))
count_table <- counts_raw[, !(colnames(counts_raw) %in% annotation_cols), 
                          drop = FALSE]

# Limpiamos los nombres de las muestras "ctrl_1_sorted.bam" -> "ctrl_1"
colnames(count_table) <- sub("(_sorted)?\\.bam$",
                             "", 
                             basename(colnames(count_table)))

# Comprobación de que el número de columnas de counts coincide con las filas de metadata
if (ncol(count_table) != nrow(metadata)) {
  stop(sprintf(
    "Error: El número de muestras en counts (%d) no coincide con las filas de metadata (%d).",
    ncol(count_table), nrow(metadata)
  ))
}

# Filtrado por columna de control de calidad si existe en los metadatos
if ("diffexp" %in% colnames(metadata)) {
  keep_sample <- as.logical(metadata$diffexp) %in% TRUE    # un valor vacío (NA) no genera filas NA
  cat(sprintf("[INFO] Muestras excluidas por 'diffexp': %s\n",
              ifelse(any(!keep_sample), 
                     paste(rownames(metadata)[!keep_sample], 
                                              collapse = ", "), "ninguna")))
  metadata <- metadata[keep_sample, , drop = FALSE]
}

# Avisamos si la variable para constrastar especificada no está en la tabla de metadatos
if (!contrast_var %in% colnames(metadata)){
  stop(sprintf("Error: La columna de contraste '%s' no existe en el archivo de metadatos.",
               contrast_var))
}

# Alineación de las muestras entre ambas tablas
missing_samples <- setdiff(rownames(metadata), colnames(count_table))
if (length(missing_samples) > 0) {
  stop("Muestras de los metadatos que no están en la matriz de conteo: ", paste(missing_samples, collapse = ", "),
       "\nColumnas de la matriz: ", paste(colnames(count_table), collapse = ", "))
}

# Solo nos quedamos con las muestras que tienen correspondencia
common_samples <- intersect(rownames(metadata), colnames(count_table))
metadata    <- metadata[common_samples, , drop = FALSE]
count_table <- count_table[, common_samples, drop = FALSE]


# Establecemos la variable de contraste a tipo factor
design_formula <- if (!is.null(design_arg)) as.formula(design_arg) else 
  as.formula(paste("~", contrast_var))

design_vars    <- all.vars(design_formula)
for (v in design_vars) {
  if (!v %in% colnames(metadata)) stop(sprintf("La variable '%s' del diseño no existe en los metadatos.", v))
  metadata[[v]] <- factor(metadata[[v]])
}

# Establecemos el nivel de referencia para los contrastes
metadata[[contrast_var]] <- relevel(metadata[[contrast_var]], ref = ref_level)
contrast_name <- paste0(contrast_var, "_", target_level, "_vs_", ref_level)


# 3. Creación del objeto DESeq
cat("[2/6] Creando el objeto DESeq2 y filtrando bajo conteo...\n")

# Pasamos de df a matriz
count_matrix <- as.matrix(count_table)
storage.mode(count_matrix) <- "integer"

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = metadata,
  design    = design_formula
)

# Aplicar el filtro 'min_counts'
dds <- dds[rowSums(counts(dds) >= min_count) >= 3, ]

# 4. Generar el objeto DESeq
cat("[3/6] Normalizar con 'median of ratios' y estimar la dispersión...\n")

# Normalizamos cuentas y guardamos la matriz
dds_normalized <- DESeq(dds)
saveRDS(dds_normalized, file.path(outdir, "dds.rds"))

norm_counts <- counts(dds_normalized, normalized = TRUE)
write.table(cbind(gene = rownames(norm_counts), norm_counts),
            file.path(dir_tables, "normalized_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)


# 5. Resultados del contraste y ajuste de multiple testing
cat("[4/6] Evaluando si hay significancia estadística...\n")


# Extraemos la tabla de resultados del análisis de DESeq
res <- results(dds_normalized,
               contrast = c(contrast_var, # Nombre del factor (formula)
                            target_level, # Numerador en el lfc
                            ref_level), # Denominador en el lfc
               alpha = padj_cutoff, 
               pAdjustMethod = "BH")
res_df <- cbind(gene = rownames(res), as.data.frame(res))
rownames(res_df) <- NULL

# Anotaciones de genes
if (!is.null(annotation_file) && file.exists(annotation_file)) {
  annot <- read.delim(annotation_file, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  colnames(annot)[1] <- "gene"
  annot <- annot[!duplicated(annot$gene), , drop = FALSE]
  res_df <- merge(res_df, annot, by = "gene", all.x = TRUE)
}

# Añadir columna gene_name desde el GTF (si se pasa --gtf)
if (!is.null(gtf_file) && file.exists(gtf_file)) {
  gtf <- read.delim(gtf_file, header = FALSE, comment.char = "#")
  gtf_genes <- gtf[gtf$V3 == "gene", ]
  
  atributos <- strsplit(gtf_genes$V9, "; ")
  
  gene_id <- sapply(atributos, function(x) {
    campo <- x[grep("^gene_id ", x)]
    gsub('gene_id |"', '', campo[1])
  })
  
  gene_name <- sapply(atributos, function(x) {
    campo <- x[grep("^gene_name ", x)]
    if (length(campo) == 0) return("")
    gsub('gene_name |"', '', campo[1])
  })
  
  posicion <- match(res_df$gene, gene_id)
  nombres_encontrados <- gene_name[posicion]
  nombres_encontrados[is.na(nombres_encontrados)] <- ""
  
  res_df <- cbind(
    gene = res_df$gene,
    gene_name = nombres_encontrados,
    res_df[, -1]
  )
}

# Filtrar filas con NA en log2FoldChange o padj antes de guardar resultados completos
res_df <- res_df[!is.na(res_df$log2FoldChange) & !is.na(res_df$padj), ]

write.table(res_df, file.path(dir_tables, paste0(contrast_name, "_results.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Extraemos DEGs significativos 
significant_genes <- res_df[res_df$padj < padj_cutoff & abs(res_df$log2FoldChange) >= lfc_cutoff, ]
significant_genes <- significant_genes[order(significant_genes$padj), ]
write.table(significant_genes, file.path(dir_tables, paste0(contrast_name, "_significant_DEGs.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("[RESUMEN] DEGs significativos encontrados: %d (padj < %.2f, |log2FC| >= %.2f)\n",
            nrow(significant_genes), padj_cutoff, lfc_cutoff))

# 6. Volcano plot
cat("[5/6] Generando un Volcano Plot...\n")

volcano_df <- res_df
volcano_df$label_name <- if ("gene_name" %in% colnames(volcano_df) && any(volcano_df$gene_name != "")) {
  ifelse(volcano_df$gene_name != "", volcano_df$gene_name, volcano_df$gene)
} else {
  volcano_df$gene
}

# Evitar -log10(0) = Inf acotando padj mínimo a 1e-300
volcano_df$padj_capped <- pmax(volcano_df$padj, 1e-300)

volcano_df$Type <- "NONE"
volcano_df$Type[volcano_df$padj < padj_cutoff & volcano_df$log2FoldChange <= -lfc_cutoff] <- "DOWN"
volcano_df$Type[volcano_df$padj < padj_cutoff & volcano_df$log2FoldChange >=  lfc_cutoff] <- "UP"
volcano_df$Type <- factor(volcano_df$Type, levels = c("DOWN", "NONE", "UP"))

# Seleccionar los 15 genes significativos con menor padj
sig_df <- volcano_df[volcano_df$Type != "NONE", ]
top_genes <- head(sig_df[order(sig_df$padj), ], 15)

cols <- c("DOWN" = "#157ded", "NONE" = "#9e9e9e", "UP" = "#f2800f")

volcano_plot <- ggplot(volcano_df, aes(x = log2FoldChange, y = -log10(padj_capped), color = Type)) +
  geom_point(size = 1.2, alpha = 0.75) +
  geom_text_repel(data = top_genes, aes(label = label_name), size = 3.5, max.overlaps = 20, show.legend = FALSE) +
  scale_colour_manual(
    values = cols,
    labels = c("DOWN" = "Downregulated", "NONE" = "Not significant", "UP" = "Upregulated")
  ) +
  geom_hline(yintercept = -log10(padj_cutoff), colour = "red4", linetype = "dashed") +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), colour = "#474657", linetype = "dashed") +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(hjust = 0.5),
    legend.title     = element_blank()
  ) +
  xlab(expression(log[2]("Fold Change"))) +
  ylab(expression(-log[10]("padj"))) +
  ggtitle(paste("Volcano Plot:", target_level, "vs", ref_level))

ggsave(file.path(dir_plots, "volcano_plot.png"), plot = volcano_plot, width = 7, height = 6, dpi = 300)

# 7. Principal Component Analysis (PCA) global (todas las muestras)
cat("[6/6] Generando Análisis de Componentes Principales (PCA) global...\n")

# Transformación estabilizadora de varianza (estándar de DESeq2 para PCA)
vsd <- vst(dds_normalized, blind = FALSE)

# Extraer datos de PCA usando los top 500 genes más variables
pca_data <- plotPCA(vsd, intgroup = contrast_var, returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = .data[[contrast_var]], label = name)) +
  geom_point(size = 3.5, alpha = 0.9) +
  geom_text_repel(max.overlaps = 20, show.legend = FALSE) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle(paste("Global PCA -", contrast_var)) +
  theme_bw(base_size = 13) +
  theme(
    legend.title = element_blank(),
    plot.title   = element_text(hjust = 0.5)
  )

ggsave(file.path(dir_plots, "pca_plot_global.png"), plot = pca_plot, width = 7.5, height = 6, dpi = 300)
