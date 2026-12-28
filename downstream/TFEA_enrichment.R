## =========================================================================
## Transcription factor enrichment analysis with TFEA.ChIP
## =========================================================================
##
## Runs ORA and GSEA to identify enriched transcription factors from
## differential expression results.
##
## Before running, edit the "USER-CONFIGURABLE PARAMETERS":
##    1. Input file and output directory
##    2. Organism of the data
##    3. Analysis thresholds
## 
## =========================================================================

suppressPackageStartupMessages({
  library(TFEA.ChIP)
  library(ggplot2)
})

## 1. USER-CONFIGURABLE PARAMETERS -----------------------------
# Differential expression results.
# Required columns: gene (or Genes), log2FoldChange, pvalue, padj
# Mouse data also requires: gene_name (gene symbol)
input_file <- "path/to/contrast_results.tsv"

# Output directory
output_dir <- "path/to/output_directory"
 
# Organism: "human" or "mouse" (mouse genes are mapped to human orthologs)
species <- "your_species"
 
# Number of top transcription factors to plot
top_n_tf <- 10
 
# Thresholds for up- and down-regulated genes
lfc_cutoff  <- 1
padj_cutoff <- 0.05


## 2. DATA LOADING AND PREPROCESSING  -----------------------------------------
#  Read the data and create the output directory
species <- match.arg(tolower(species), c("human", "mouse"))
res <- read.delim(input_file, check.names = FALSE)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Rename columns as required by TFEA.ChIP
if ("gene" %in% colnames(res)) names(res)[names(res) == "gene"] <- "Genes"
if ("padj" %in% colnames(res)) names(res)[names(res) == "padj"] <- "pval.adj"

# Ortholog conversion for mouse data
if (species == "mouse") {
  stopifnot("Mouse data requires a gene_name column" = "gene_name" %in% colnames(res))
  message("Converting mouse symbols to human ortholog Entrez IDs (MGI)...")
  mgi <- read.delim("https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt",
                    check.names = FALSE)
  mouse_genes  <- mgi[mgi[["Common Organism Name"]] == "mouse, laboratory", c("DB Class Key", "Symbol")]
  human_genes <- mgi[mgi[["Common Organism Name"]] == "human", c("DB Class Key", "EntrezGene ID")]
  orthologs   <- merge(mouse_genes, human_genes, by = "DB Class Key")
  
  m <- merge(res, orthologs, by.x = "gene_name", by.y = "Symbol")
  m <- m[order(m$pvalue), ]
  m <- m[!is.na(m[["EntrezGene ID"]]) & !duplicated(m[["EntrezGene ID"]]), ]
  
  input_data <- data.frame(Genes          = as.character(m[["EntrezGene ID"]]),
                        log2FoldChange = m$log2FoldChange,
                        pvalue         = m$pvalue,
                        pval.adj       = m$pval.adj)
  df <- preprocessInputData(input_data)
} else {
  df <- preprocessInputData(res)
}

## 3. OVER-REPRESENTATION ANALYSIS (ORA) -------------------------------

# Define up, down and control gene sets
up      <- Select_genes(df, min_LFC = lfc_cutoff,  max_pval = padj_cutoff)
down    <- Select_genes(df, max_LFC = -lfc_cutoff, max_pval = padj_cutoff)
control <- Select_genes(df, min_LFC = -0.25, max_LFC = 0.25,
                        min_pval = 0.5, max_pval = 1)

message(sprintf("Selected genes -> UP: %d | DOWN: %d | Control: %d",
                length(up), length(down), length(control)))

res_up   <- getCMstats(contingency_matrix(up, control))
res_down <- getCMstats(contingency_matrix(down, control))

write.csv(res_up,   file.path(output_dir, "ORA_up.csv"),   row.names = FALSE)
write.csv(res_down, file.path(output_dir, "ORA_down.csv"), row.names = FALSE)

## 4. TF RANKING: LOLLIPOP PLOTS + TFEA.ChIP PLOTS -----
# TF ranking for up and down genes
rank_up   <- rankTFs(res_up,   rankMethod = "gsea", makePlot = TRUE)
rank_down <- rankTFs(res_down, rankMethod = "gsea", makePlot = TRUE)

# Extract the ranking tables of up and down genes
tf_df_up   <- if (is.list(rank_up) && !is.data.frame(rank_up)) rank_up[["TF_ranking"]] else rank_up
tf_df_down <- if (is.list(rank_down) && !is.data.frame(rank_down)) rank_down[["TF_ranking"]] else rank_down

write.csv(tf_df_up,   file.path(output_dir, "TF_ranking_up.csv"),   row.names = FALSE)
write.csv(tf_df_down, file.path(output_dir, "TF_ranking_down.csv"), row.names = FALSE)

# Get the top N TFs
top_tfs_up   <- head(tf_df_up$TF, top_n_tf)
top_tfs_down <- head(tf_df_down$TF, top_n_tf)

# 4A. Lollipop plot of the top N TFs
# UP genes
# Calculate mean log2.OR of each top TF
or_summary_up <- aggregate(log2.OR ~ TF, 
                           data = subset(res_up, TF %in% top_tfs_up), 
                           FUN = mean, 
                           na.rm = TRUE)
# Merge with the ranking table
tf_up_top <- merge(head(as.data.frame(tf_df_up), top_n_tf), or_summary_up, by = "TF")
# Direction of each TF
tf_up_top$Direction <- ifelse(tf_up_top$log2.OR >= 0, 
                              "Enriched (OR > 1)", 
                              "Depleted (OR < 1)")

# Lollipop plot
p_lollipop_up <- ggplot(tf_up_top, aes(x = log2.OR, y = reorder(TF, log2.OR), color = Direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_segment(aes(x = 0, xend = log2.OR, y = reorder(TF, log2.OR), yend = reorder(TF, log2.OR)),
               linewidth = 1) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Enriched (OR > 1)" = "#E66101",
                                "Depleted (OR < 1)" = "#0571B0"),
                     guide = "none") +
  labs(title = paste0("Top ", top_n_tf, " Enriched Transcription Factors (UP)"),
       x = expression("Mean " * log[2]("Odds Ratio")),
       y = "Transcription factor") +
  theme_minimal(base_size = 12)

ggsave(file.path(output_dir, "Top_TFs_UP_lollipop.png"), plot = p_lollipop_up, width = 7.5, height = 4.5, dpi = 300)


# DOWN
or_summary_down <- aggregate(log2.OR ~ TF, 
                             data = subset(res_down, TF %in% top_tfs_down), 
                             FUN = mean, 
                             na.rm = TRUE)
tf_down_top <- merge(head(as.data.frame(tf_df_down), top_n_tf), or_summary_down, by = "TF")
tf_down_top$Direction <- ifelse(tf_down_top$log2.OR >= 0, "Enriched (OR > 1)", "Depleted (OR < 1)")

# Lollipop plot
p_lollipop_down <- ggplot(tf_down_top, aes(x = log2.OR, y = reorder(TF, log2.OR), color = Direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_segment(aes(x = 0, xend = log2.OR, y = reorder(TF, log2.OR), yend = reorder(TF, log2.OR)),
               linewidth = 1) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Enriched (OR > 1)" = "#E66101",
                                "Depleted (OR < 1)" = "#0571B0"),
                     guide = "none") +
  labs(title = paste0("Top ", top_n_tf, " Enriched Transcription Factors (DOWN)"),
       x = expression("Mean " * log[2]("Odds Ratio")),
       y = "Transcription factor") +
  theme_minimal(base_size = 12)

ggsave(file.path(output_dir, "Top_TFs_DOWN_lollipop.png"), plot = p_lollipop_down, width = 7.5, height = 4.5, dpi = 300)

# 4B. Native TFEA.ChIP plots
ggsave(file.path(output_dir, "TF_ranking_UP.png"),   plot = rank_up[["TFranking_plot"]],   width = 7, height = 5, dpi = 300)
ggsave(file.path(output_dir, "TF_ranking_DOWN.png"), plot = rank_down[["TFranking_plot"]], width = 7, height = 5, dpi = 300)

# Show only the experiments of the top TFs in plot_CM
res_up_top   <- subset(res_up,   TF %in% top_tfs_up)
res_down_top <- subset(res_down, TF %in% top_tfs_down)

plot_cm_up   <- plot_CM(res_up_top,   specialTF = top_tfs_up)
plot_cm_down <- plot_CM(res_down_top, specialTF = top_tfs_down)

print(plot_cm_up)
print(plot_cm_down)

## 5. FULL GSEA ANALYSIS -----------------------------------------------
chip_index <- get_chip_index()
gsea       <- GSEA_run(df$Genes, df$log2FoldChange, chip_index, get.RES = TRUE)
gsea_table <- gsea[["Enrichment.table"]]

write.csv(gsea_table, file.path(output_dir, "GSEA_results.csv"), row.names = FALSE)

p_es    <- plot_ES(gsea, LFC = df$log2FoldChange, specialTF = top_tfs_up)
top_acc <- head(res_up$Accession[order(res_up$adj.p.value)], 3)
p_res   <- plot_RES(GSEA_result = gsea, LFC = df$log2FoldChange, Accession = top_acc)

print(p_es)
print(p_res)