# Automatized bulk RNAseq differential expression pipeline

This is a modular and reproducible **Nextflow** pipeline for RNAseq differential expression analysis.

## Pipeline overview

The pipeline do the following steps:

1. Quality control and trimming of the reads (`QualityControl.nf`)
   - Quality of raw reads are analyzed with **FastQC**.
   - Adapters and low-quality bases are trimmed using **FastP**.
   - All samples metrics are aggregated using **MultiQC**.
2. Aligment and quantification (`AlignmentCounts.nf`)
   - Trimmed reads are mapped to the correspondent specie referent genome using **HISAT2**.
   - Matrices with read counts for each gen are generated using **featureCounts**.
3. Differential expression analysis (`DifferentialExpression.nf`)
   - For user-defined contrasts,  normalization and differential expression testing are done with **DESeq2**.
   - Exports, normalized counts, statistical result tables and visualization of the results.
4. **Optional downstream analysis** (`downstream/`)
   - These scripts are not executed automatically by Nextflow; they are designed to be run manually after DESeq2 by updating the input/output paths and parameters.
   - **Transcription factor enrichment** (`downstream/TFEA_enrichment.R`): Performs ORA and GSEA using **TFEA.ChIP** (supports mouse-to-human ortholog conversion via MGI).
   - **Interactive gene exploration** (`downstream/shiny_app.R`): Customizable **R/Shiny** graphical interface to visualize specific genes, change the linear scale into logarithmic and display statistical significance on boxplots.
  
## Repository structure
```text
rnaseq-nextflow-pipeline
├── main.nf                     # Main Nextflow workflow
├── nextflow.config             # Execution profiles and Conda environment settings
├── modules/                    # Modular Nextflow processes
│   ├── QualityControl.nf
│   ├── AlignmentCounts.nf
│   └── DifferentialExpression.nf
├── scripts/                    # Standalone R scripts invoked by the pipeline
│   └── DiffExp.R
├── downstream/                 # Optional post-DESeq2 scripts (run manually)
│   ├── TFEA_enrichment.R       # Transcription factor enrichment (TFEA.ChIP)
│   └── shiny_app.R             # Interactive Shiny app for exploring DGE results
├── example/                    # Input templates to set up a new project
│   ├── params_example.yml
│   ├── samplesheet_example.tsv
│   └── contrasts_example.tsv
├── .gitignore
└── README.md
```
## Reference genomes

For the analysis it will be needed the specie reference genome, the HISAT2 aligment index, and the gene annotation file. Before running your first project, create a reference directory.

```bash
mkdir -p ~/rnaseq-nextflow-pipeline/genomes/Homo_sapiens/hisat2
cd ~/rnaseq-nextflow-pipeline/genomes/Homo_sapiens
```
Then download the reference genome primary assembly (FASTA) and annotation (GTF) from Ensembl, and built your HISAT2 index.

```bash
# Decompress FASTA and build the HISAT2 index (e.g.:Homo sapiens)
gunzip Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
hisat2-build Homo_sapiens.GRCh38.dna.primary_assembly.fa hisat2/GRCh38
```

## Running the pipeline

To manage differential expression analyses across multiple projects, for each one create a new directory (e.g. `projects/my_study`) and add the raw `.fastq(.gz)` files inside a `data/fastq` subdirectory.

```bash
mkdir -p ~/rnaseq-nextflow-pipeline/projects/my_study/data/fastq
cd ~/rnaseq-nextflow-pipeline/projects/my_study
```
Configure your metadata and parameters.
- **samplesheet.tsv**: Define your sample IDs ans experimental conditions.
- **constrast.tsv**: Define the statistical comparisions you want to analyze.
- **params.yml**: Update the paths of your `samplesheet.tsv`, `contrasts.tsv`, reference `.gtf.gz`, and HISAT2 index prefix, and configure the parameters used in the differential expression analysis.

Inside your project directory, run the pipeline. 

```bash
nextflow run ~/rnaseq-nextflow-pipeline/main.nf \
  -params-file params.yml \
  -output-dir results
``` 
(Tip: For long runs on remote servers, execute Nextflow inside a `tmux` session)

## Optional downstream analysis
### Shiny app

Once the pipeline finishes, copy the `downstream/shiny_app.R` file into your project folder to explore gene-level expression interactively.

```bash
cp ~/rnaseq-nextflow-pipeline/downstream/shiny_app.R ~/rnaseq-nextflow-pipeline/projects/my_study/app_my_study.R
```

Open `app_my_study.R`, update the paths, and adjust the condition factor levels in the metadata setup section to match your experiment.

```r
COUNTS_FILE   <- "results/DGE_results/<contrast_id>/tables/normalized_counts.tsv"
RESULTS_FILE  <- "results/DGE_results/<contrast_id>/tables/<contrast_id>_results.tsv"
METADATA_FILE <- "samplesheet.tsv"
```
Run the app from the terminal.

```bash
Rscript -e "shiny::runApp('app_my_study.R')"
```

### Transcription factor enrichment (TFEA.ChIP)

To run transcription factor enrichment analysis on a DESeq2 contrast, copy `downstream/TFEA_enrichment.R` into your project folder:

```bash
cp ~/rnaseq-nextflow-pipeline/downstream/TFEA_enrichment.R ~/rnaseq-nextflow-pipeline/projects/my_study/TFEA_my_study.R
```

Open `TFEA_my_study.R` and update the user-configurable parameters at the top of the script:

```bash
input_file <- "results/DGE_results/<contrast_id>/tables/<contrast_id>_results.tsv"
output_dir <- "results/DGE_results/<contrast_id>/TFEA"
species    <- "mouse"  # "mouse" (converts to human orthologs) or "human"
top_n_tf   <- 10       # Number of top TFs to display in lollipop plots
```
Run the script from R/RStudio or via the terminal:

```bash
Rscript TFEA_my_study.R
```
This will generate Over-Representation Analysis (ORA) tables (`ORA_up.csv`, `ORA_down.csv`), TF ranking tables (`TF_ranking_up.csv`, `TF_ranking_down.csv`), GSEA results (`GSEA_results.csv`), and summary plots inside `output_dir`.
