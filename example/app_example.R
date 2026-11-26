library(shiny)
library(bslib)
library(ggplot2)

# ====================
# INPUT PATHS
# ====================
COUNTS_FILE   <- "results_GSE168171/DGE_results/DDX41_knockdown_vs_control_knockdown/tables/normalized_counts.tsv"
RESULTS_FILE  <- "results_GSE168171/DGE_results/DDX41_knockdown_vs_control_knockdown/tables/treatment_DDX41_knockdown_vs_control_knockdown_results.tsv"
METADATA_FILE <- "samplesheet.tsv"

# ====================
# DATA
# ====================
# Read input tables
norm_counts <- read.delim(COUNTS_FILE, sep = "\t", check.names = FALSE)
dge_results <- read.delim(RESULTS_FILE, sep = "\t", check.names = FALSE)
metadata    <- read.delim(METADATA_FILE, sep = "\t", check.names = FALSE)

# Filter samples used in differential expression (if "diffexp" column exists)
if ("diffexp" %in% colnames(metadata)) {
  metadata <- metadata[as.logical(metadata$diffexp) %in% TRUE, ]
}
# Format gene display labels: "GenName" (or "ID" if it does not have common name) 
if ("gene_name" %in% colnames(dge_results)){
  dge_results$display_label <- ifelse(
    !is.na(dge_results$gene_name) & dge_results$gene_name != "",
    dge_results$gene_name,
    dge_results$gene
  )
} else{
  dge_results$display_label <- dge_results$gene
}

# Assign significance stars based on padj
dge_results$significance <- ifelse(is.na(dge_results$padj) | dge_results$padj >= 0.05, "",
                                   ifelse(
                                     dge_results$padj < 0.001, "***",
                                     ifelse(dge_results$padj < 0.01,  "**", "*")
                                   )
)

# Sort genes by significance
dge_results <- dge_results[order(dge_results$padj), ]

# Vector for drop-down menu options
gene_choices <- setNames(dge_results$gene, dge_results$display_label)


# ========================
# USER INTERFACE
# =========================
ui <- page_sidebar(
  # App title ----
  title = "Differential Expression Analysis",
  # Sidebar panel ----
  sidebar = sidebar(
    # Dropdown to select a gene ----
    selectInput(
      inputId = "gen",
      label = "Select a gen:",
      choices = NULL
    ),
    # Checkbox to use log scale ----
    checkboxInput(
      inputId = "use_log",
      label = "Use log2 scale",
      value = FALSE
    ),
    # Checkbox to see padj instead of stars ----
    checkboxInput(
      inputId = "show_padj",
      label = "Show adjusted p-value",
      value = FALSE
    )
  ),
  
  # Main panel: boxplots ----
  plotOutput(outputId = "gene_plot")
)

# ================
# SERVER
# ================
server <- function(input, output, session) {
  
  # Load the gene list from the server to improve performance with large datasets
  updateSelectizeInput(
    session,
    inputId = "gen",
    choices = gene_choices,
    server = TRUE
  )
  
  output$gene_plot <- renderPlot({
    # Subset stats, label, and expression counts for the selected gene
    gene_stats <- dge_results[dge_results$gene == input$gen, ]
    gen_label <- dge_results$display_label[dge_results$gene == input$gen][1]
    gen_row <- norm_counts[norm_counts$gene == input$gen, ]
    samples <- metadata$sample
    
    # Plotting dataframe
    plot_data <- data.frame(
      sample = samples,
      counts = as.numeric(gen_row[, samples]),
      condition = factor(metadata$treatment, levels = c("control_knockdown", 
                                                        "DDX41_knockdown"))
    )
    
    # Base boxplot
    p <- ggplot(plot_data, aes(x=condition, 
                               y = if (isTRUE(input$use_log)) counts + 1 else counts, 
                               fill = condition, 
                               color = condition)) +
      geom_boxplot(alpha = 0.5) + 
      geom_point(size=2) + # Samples
      scale_fill_manual(values = c("#F58B0A", "#A662F8")) +
      scale_color_manual(values = c("#D97A09", "#72079D")) +
      theme_bw(base_size=14) +
      theme(
        plot.caption = element_text(
          size   = 13,             # Caption word size
          margin = margin(t = 15)  # Space below x-axis title
        )
      ) +
      labs(
        title = paste("Expression of gen:", gen_label),
        x = "Condition",
        y = if (isTRUE(input$use_log)) "log2(normalized counts + 1)" else "Normalized counts",
        # Hide star legend when exact padj is displayed
        caption = if (isTRUE(input$show_padj)) NULL 
        else "Significance: * padj < 0.05  |  ** padj < 0.01  |  *** padj < 0.001"
      )
    
    # If the gene is differentially expressed, add label
    if (gene_stats$significance !=  ""){
      max_y <- max(if (isTRUE(input$use_log)) plot_data$counts + 1 else plot_data$counts, 
                   na.rm = TRUE)
      # Set annotation heights by the scale ---------------
      # log10 scale
      if (isTRUE(input$use_log)) {
        y_pos   <- max_y * 1.25 # Horizontal line
        text_y  <- max_y * 1.42 # Label
        limit_y <- max_y * 1.65 # Upper y-axis limit
        # Lineal scale
      } else {
        y_pos   <- max_y * 1.07
        text_y  <- y_pos * 1.03
        limit_y <- y_pos * 1.09
      }
      
      # Label ------------------------------------
      # padj
      sig_label <- if (isTRUE(input$show_padj)) {
        paste0("padj = ", formatC(gene_stats$padj,
                                  format = "e",
                                  digits = 2))
        # Stars
      } else {
        gene_stats$significance
      }
      
      # Add significance bar, label, and expand y-axis limit
      p <- p + 
        # Horizontal line
        annotate("segment", 
                 x = 1, xend = 2, 
                 y = y_pos, yend = y_pos, 
                 linewidth = 0.8) +
        # Labels: stars or padj
        annotate("text", 
                 x = 1.5, y = text_y, 
                 label = sig_label, 
                 size = if (isTRUE(input$show_padj)) 5 else 8) +
        # Upper y-axis limits
        expand_limits(y = limit_y)
    }
    
    # Apply log2 transformation --------------------------
    if (isTRUE(input$use_log)) {
      p <- p + scale_y_continuous(
        trans  = "log2",
        breaks = 2^(0:20),
        labels = function(x) log2(x)
      )
    }
    # Final plot
    p
  })
}

# Run shiny app
shinyApp(ui = ui, server = server)

