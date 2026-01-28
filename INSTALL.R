#' Install required packages for lncRNA analysis
#'
#' Run this script once to install all required dependencies.
#' Some packages require Bioconductor.

# =============================================================================
# CRAN packages
# =============================================================================

cran_packages <- c(
  "data.table",    # Fast data manipulation

  "tidyverse",     # Data wrangling and visualization
  "ggplot2",       # Data visualization
  "plotrix",       # Statistical plotting (std.error function)
  "pheatmap",      # Heatmap visualization
  "here"           # Project-relative paths
)

# Install CRAN packages if not already installed
install_if_missing <- function(packages) {
  new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]
  if (length(new_packages) > 0) {
    install.packages(new_packages, dependencies = TRUE)
  }
  invisible(NULL)
}

message("Installing CRAN packages...")
install_if_missing(cran_packages)

# =============================================================================
# Bioconductor packages
# =============================================================================

bioc_packages <- c(
  "DESeq2",         # Differential expression analysis
  "GenomicRanges",  # Genomic data structures
  "liftOver",       # Genome coordinate conversion
  "rtracklayer"     # Import/export genomic data (GTF, BED, etc.)
)

# Install BiocManager if not available
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Install Bioconductor packages
message("Installing Bioconductor packages...")
for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE)
  }
}

# =============================================================================
# Verify installation
# =============================================================================

message("\nVerifying package installation...")

all_packages <- c(cran_packages, bioc_packages)
installed <- sapply(all_packages, requireNamespace, quietly = TRUE)

if (all(installed)) {
  message("All packages installed successfully!")
} else {
  missing <- all_packages[!installed]
  warning("The following packages failed to install: ", paste(missing, collapse = ", "))
}

# =============================================================================
# Session info (for reproducibility)
# =============================================================================

message("\nSession info:")
sessionInfo()
