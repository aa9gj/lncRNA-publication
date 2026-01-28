# lncRNA BMD GWAS Analysis

Code accompanying the publication: **"Identification of known and novel long non-coding RNAs potentially responsible for the effects of BMD GWAS loci"** published in *JBMR*

**Citation:** [Abood et al., JBMR 2022](https://asbmr.onlinelibrary.wiley.com/doi/full/10.1002/jbmr.4622)

## Overview

This repository contains R scripts for analyzing long non-coding RNAs (lncRNAs) in human bone tissue, specifically:

1. **Results Section 1 (Figure 2):** Differential expression analysis comparing bone fragments vs bone biopsy samples
2. **Results Sections 2-3 (Figure 3):** Allelic-specific expression (ASE) analysis identifying lncRNAs at BMD GWAS loci

## Repository Structure

```
lncRNA_publication/
├── README.md
├── config.R                    # Configuration file for data paths
├── scripts/
│   ├── lncRNA_paper_results_section1_fig2.R    # Bone comparisons analysis
│   └── lncRNA_paper_results_section2-3_fig3.R  # Allelic imbalance analysis
└── .gitignore
```

## Requirements

### R Version
- R >= 4.0.0

### R Packages

**CRAN packages:**
```r
install.packages(c("data.table", "tidyverse", "ggplot2", "plotrix", "pheatmap"))
```

**Bioconductor packages:**
```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("DESeq2", "GenomicRanges", "liftOver", "rtracklayer"))
```

## Data

### Raw Data
Raw sequencing data is available from GEO: [GSE186922](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186922)

### Required Input Files

Before running the scripts, you need to configure the data paths in `config.R`. The following data files are required:

**For Section 1 (Figure 2):**
- Gene count matrix (`gene_count_matrix.csv`)
- Sample phenotypes (`phenotypes.csv`)
- Abundance files (`all17.abund`, `all58.abund`)
- Osteocyte transcriptome data (`osteocyte_transcriptome.csv`)
- Gene expression files for marker genes

**For Sections 2-3 (Figure 3):**
- ASEReadCounter output files (one per sample)
- StringTie GTF output files
- CPAT coding probability output files
- Morris et al. BMD GWAS lead SNPs (`morris_gwas.txt`)
- LiftOver chain file (`hg19ToHg38.over.chain`)
- GENCODE v34 annotation GTF

## Configuration

Before running the scripts, edit `config.R` to set your local data paths:

```r
# Example config.R
config <- list(
  # Section 1 data paths
  count_matrix = "/path/to/gene_count_matrix.csv",
  phenotypes = "/path/to/phenotypes.csv",
  abundance_17 = "/path/to/all17.abund",
  abundance_58 = "/path/to/all58.abund",

  # Section 2-3 data paths
  ase_dir = "/path/to/ASE/output/",
  gtf_dir = "/path/to/stringtie/output/",
  gencode_gtf = "/path/to/gencode.v34.annotation.gtf",
  chain_file = "/path/to/hg19ToHg38.over.chain"
)
```

## Usage

1. Clone the repository:
   ```bash
   git clone https://github.com/aa9gj/lncRNA_publication.git
   cd lncRNA_publication
   ```

2. Download required data from GEO and set up your local paths in `config.R`

3. Install required R packages (see Requirements section)

4. Run the analysis scripts in R:
   ```r
   # For Section 1 analysis
   source("scripts/lncRNA_paper_results_section1_fig2.R")

   # For Sections 2-3 analysis
   source("scripts/lncRNA_paper_results_section2-3_fig3.R")
   ```

## Script Descriptions

### `lncRNA_paper_results_section1_fig2.R`
- Performs DESeq2 differential expression analysis between bone fragments (IH) and bone biopsy (lit) samples
- Generates correlation plots comparing this study to Farr et al.
- Creates enrichment figures for osteoblast/osteocyte markers
- Performs ratio analysis comparing tissue-specific gene expression

**Key outputs:**
- Figure 2A: Correlation analysis
- Figure 2B: Osteoblast/osteocyte marker enrichment
- Figure 2C: Bone marrow marker enrichment
- Figures 2D-E: Tissue expression ratio analysis

### `lncRNA_paper_results_section2-3_fig3.R`
- Performs allelic-specific expression (ASE) analysis on 17 bone fragment samples
- Lifts over BMD GWAS coordinates from GRCh37 to GRCh38
- Identifies known and novel lncRNAs at GWAS loci
- Integrates ASE data with GWAS to identify candidate lncRNAs

**Key outputs:**
- Lists of known/novel lncRNAs showing ASE
- Lists of lncRNAs at BMD GWAS loci
- Overlap of ASE and GWAS-implicated lncRNAs

## Related Resources

- **Results Section 4 code:** [BMD_TWAS_colocalization](https://github.com/basel-maher/BMD_TWAS_colocalization)
- **Raw data:** [GEO GSE186922](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186922)

## License

This code is provided for academic and research purposes. Please cite the original publication if you use this code.

## Contact

For questions about the code or analysis, please open an issue on this repository or contact the corresponding author of the publication.
