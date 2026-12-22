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
4. Gene interactive exploration (`examples/app_example.R`)
   - Cusutomizable **R/Shinny** graphical interface to visualize specific gene, change the linear scale into logarithmic and siaplay statistical significance on boxplots.
  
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

For the analysis it will be needed the specie reference genome, the aligment index and the annotations. 
Before running your first project, create a reference directory.

```bash
mkdir -p ~/rnaseq-nextflow-pipeline/genomes/Homo_sapiens/hisat2
cd ~/rnaseq-nextflow-pipeline/genomes/Homo_sapiens
```
Then download the reference genome primary assembly (FASTA) and annotation (GTF) from Ensembl, and built your HISAT2 index.

```bash
# 2. Decompress FASTA and build the HISAT2 index (e.g.:Homo sapiens)
gunzip Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
hisat2-build Homo_sapiens.GRCh38.dna.primary_assembly.fa hisat2/GRCh38
```

## Running the pipeline

To do differential expression analyses for many projects, for each one make a new directory (e.g. *projects*) and store each project with a identificator (*my_study*). Also, add the fastqc files in a *data* directory.

```bash
mkdir -p ~/rnaseq-nextflow-pipeline/projects/my_study/data/fastq
cd ~/rnaseq-nextflow-pipeline/projects/my_study
```
Configure your metadata and parameters.
- **samplesheet.tsv**: Define your sample IDs ans experimental conditions.
- **constrast.tsv**: Define the statistical comparisions you want to analyze.
- **params.yml**: Update the paths of your samplesheet.tsv, contrasts.tsv, reference .gtf.gz, and HISAT2 index prefix. And configure the parameters used in the differential expression analysis.

Inside your project directory, run the pipeline. 

```bash
nextflow run ~/rnaseq-nextflow-pipeline/main.nf \
  -params-file params.yml \
  -output-dir results
``` 
(Tip: For long runs on remote servers, execute Nextflow inside a `tmux` session)

## Shinny app

Once the pipeline finishes, copy the *app_example.R* file into your project folder and to explore gene-level expression in an interactive way.

```bash
cp ~/rnaseq-nextflow-pipeline/example/app_example.R ~/rnaseq-nextflow-pipeline/projects/my_study/app_my_study.R
```

Open app_my_study.R and update the paths and adjust the condition factor levels in the metadata setup section to match your experiment.

```r
COUNTS_FILE   <- "results/DGE_results/<contrast_id>/tables/normalized_counts.tsv"
RESULTS_FILE  <- "results/DGE_results/<contrast_id>/tables/<contrast_id>_results.tsv"
METADATA_FILE <- "samplesheet.tsv"
```
Run the app from the terminal.

```bash
Rscript -e "shiny::runApp('app_my_study.R')"
```
