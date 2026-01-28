###########################################################################
###########################################################################
###                                                                     ###
###      Allelic Imbalance R analysis for 17 bone fragment samples      ###
###                                                                     ###
###  Publication: "Identification of known and novel long non-coding    ###
###  RNAs potentially responsible for the effects of BMD GWAS loci"     ###
###  Abood et al., JBMR 2022                                            ###
###                                                                     ###
###  Results sections 2-3, Figure 3                                     ###
###                                                                     ###
###########################################################################
###########################################################################

# =============================================================================
# SETUP: Load packages and configuration
# =============================================================================

library(data.table)
library(dplyr)
library(tidyverse)
library(GenomicRanges)
library(liftOver)
library(rtracklayer)

# Source configuration file - edit config.R with your local paths
source(here::here("config.R"))

# Set working directory for ASE analysis
setwd(config_section23$ase_dir)

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

#' Split list of data frames into global environment with suffix
#'
#' @param list List of objects to assign
#' @param file_names Data frame with base file names
#' @param suffix String to append to file names
split_to_global <- function(list, file_names, suffix) {
  for (i in 1:length(list)) {
    assign(paste0(file_names$file_names[i], suffix), list[[i]], envir = .GlobalEnv)
  }
}

#' Perform ASE analysis with binomial test
#'
#' @param x Data frame with ASE read counts
#' @return Filtered data frame with significant ASE sites (FDR < 0.05)
ASE_analysis <- function(x) {
  # Filter for sites with adequate coverage and balanced reads
  x <- filter(x, totalCount > 20)
  x <- filter(x, (refCount / totalCount) > .1, (refCount / totalCount) < .9)

  # Perform binomial test for each site
  for (i in 1:length(x$contig)) {
    temp <- binom.test(x$altCount[i], x$totalCount[i], p = 0.5)
    x$binom_p[i] <- temp$p.value
    x$binom_success[i] <- temp$estimate
    x$fdr[i] <- p.adjust(x$binom_p[i], method = "fdr", n = length(x$binom_p))
  }

  # Return only significant sites
  x_filtered <- filter(x, fdr < 0.05)
  return(x_filtered)
}

#' Find overlap between unknown lncRNAs and GWAS loci
#'
#' @param x GRanges object of lncRNAs
#' @param gwas_grange GRanges object of GWAS loci
#' @return GRanges of overlapping regions
morris_overlap_unknown <- function(x, gwas_grange) {
  hits_unknown_lnc <- findOverlaps(query = x, subject = gwas_grange)
  olap_unknown_lnc <- pintersect(
    x[queryHits(hits_unknown_lnc)],
    gwas_grange[subjectHits(hits_unknown_lnc)]
  )
  return(olap_unknown_lnc)
}

#' Find overlap between known lncRNAs and GWAS loci
#'
#' @param x GRanges object of known genes
#' @param gwas_grange GRanges object of GWAS loci
#' @param database_grange GRanges object of gene annotations
#' @return Data frame of overlapping lncRNAs
morris_overlap_known <- function(x, gwas_grange, database_grange) {
  hits_known_lnc <- findOverlaps(query = x, subject = gwas_grange)
  olap_known_lnc <- pintersect(
    x[queryHits(hits_known_lnc)],
    gwas_grange[subjectHits(hits_known_lnc)]
  )
  olap_known_lnc <- inner_join(
    as.data.frame(olap_known_lnc),
    as.data.frame(database_grange),
    by = c("ref_gene_name" = "gene_name")
  )
  olap_known_lnc <- filter(olap_known_lnc, gene_type == "lncRNA")
  olap_known_lnc <- filter(olap_known_lnc, type.y == "gene")
  return(olap_known_lnc)
}

#' Find overlap between features using indices from loop
#'
#' @param x List of GRanges objects (first set)
#' @param y List of GRanges objects (second set)
#' @param i Index to use from both lists
#' @return GRanges of overlapping regions
overlap_by_index <- function(x, y, i) {
  hits_ase <- findOverlaps(query = x[[i]], subject = y[[i]])
  olap_ase <- pintersect(x[[i]][queryHits(hits_ase)], y[[i]][subjectHits(hits_ase)])
  return(olap_ase)
}

# =============================================================================
# 1) READ ASE DATA FROM ALL 17 SAMPLES
# =============================================================================

counts_files <- read.delim(config_section23$ase_files_list, header = FALSE)

# Read all sample ASE readcounter output
counts_data <- list()
for (i in seq_along(counts_files$V1)) {
  counts_data[[i]] <- read.delim(file = counts_files$V1[i], header = TRUE)
}

# Create file names for output
file_names <- gsub("wasp_counter", "", counts_files$V1)
file_names <- as.data.frame(file_names)

# Split to environment with descriptive names
split_to_global(counts_data, file_names, "WASP_counts")

# =============================================================================
# 2) ASE ANALYSIS: Filter sites and perform binomial test
# =============================================================================

# Histogram of reference allele ratios (QC visualization)
hist(a102_WASP_counts$refCount / a102_WASP_counts$totalCount)
hist(a117_WASP_counts$refCount / a117_WASP_counts$totalCount)

# Perform ASE analysis on all 17 samples
my_ASE_results <- list()
for (i in seq_along(counts_files$V1)) {
  my_ASE_results[[i]] <- ASE_analysis(counts_data[[i]])
  my_ASE_results[[i]] <- makeGRangesFromDataFrame(
    my_ASE_results[[i]],
    keep.extra.columns = TRUE,
    start.field = "position",
    end.field = "position",
    seqnames.field = "contig"
  )
}

# Split ASE results to environment
split_to_global(my_ASE_results, file_names, "ASE_final_grange")

# =============================================================================
# 3) GWAS LOCI: Lift over Morris et al. BMD GWAS lead SNPs
# =============================================================================

morris_lead_snps <- fread(config_section23$morris_gwas)
ch <- import.chain(config_section23$chain_file)

# Prepare for liftOver
colnames(morris_lead_snps)[3] <- "seqnames"
morris_lead_snps$seqnames <- gsub("23", "X", morris_lead_snps$seqnames)
cur <- makeGRangesFromDataFrame(
  morris_lead_snps,
  keep.extra.columns = TRUE,
  start.field = "BP",
  end.field = "BP"
)

# Perform liftOver from GRCh37 to GRCh38
seqlevelsStyle(cur) <- "UCSC"
cur38 <- liftOver(cur, ch)
cur38 <- unlist(cur38)
genome(cur38) <- "hg38"
cur38 <- new("gwaswloc", cur38)
cur38 <- as.data.table(cur38)

# Expand to 400kb window (+/- 200kb)
cur38$start <- cur38$start - 200000
cur38$end <- cur38$end + 200000
morris_grange <- makeGRangesFromDataFrame(
  cur38,
  keep.extra.columns = TRUE,
  start.field = "start",
  end.field = "end"
)

# =============================================================================
# 4) GENCODE ANNOTATION DATABASE
# =============================================================================

database <- rtracklayer::import(config_section23$gencode_gtf)
database <- as.data.frame(database)
database_grange <- makeGRangesFromDataFrame(
  database,
  keep.extra.columns = TRUE,
  start.field = "start",
  end.field = "end"
)

# =============================================================================
# 5) KNOWN lncRNAs: Read StringTie output
# =============================================================================

gtf_list <- read.delim(config_section23$gtf_files_list, header = FALSE)

# Read GTF files and filter for expressed known genes
gtf_files <- list()
for (i in seq_along(gtf_list$V1)) {
  gtf_files[[i]] <- as.data.frame(rtracklayer::import(gtf_list$V1[i]))
  gtf_files[[i]] <- filter(gtf_files[[i]], TPM > 0.1)
  gtf_files[[i]] <- filter(gtf_files[[i]], ref_gene_name != is.na(gtf_files[[i]]$ref_gene_name))
  gtf_files[[i]] <- makeGRangesFromDataFrame(
    gtf_files[[i]],
    keep.extra.columns = TRUE,
    start.field = "start",
    end.field = "end"
  )
}

# Count total known lncRNAs across all samples
setwd(config_section23$gtf_dir)
gtf_files_total <- list()
for (i in seq_along(gtf_list$V1)) {
  gtf_files_total[[i]] <- as.data.frame(rtracklayer::import(gtf_list$V1[i]))
  gtf_files_total[[i]] <- filter(gtf_files_total[[i]], TPM > 0.1)
  gtf_files_total[[i]] <- filter(gtf_files_total[[i]], ref_gene_name != is.na(gtf_files_total[[i]]$ref_gene_name))
}

df_known <- do.call(rbind, gtf_files_total)
df_known_genes <- as.data.frame(unique(df_known$ref_gene_name))
df_known_genes <- inner_join(df_known_genes, database, by = c("unique(df_known$ref_gene_name)" = "gene_name"))
df_known_genes <- filter(df_known_genes, gene_type == "lncRNA")
df_known_genes <- filter(df_known_genes, type == "gene")

# Summary statistics for known lncRNAs
message("Number of unique known lncRNAs: ", length(unique(df_known_genes$`unique(df_known$ref_gene_name)`)))

df_known_genes <- df_known_genes %>% distinct(`unique(df_known$ref_gene_name)`, width, .keep_all = TRUE)
message("Mean length: ", mean(df_known_genes$width))
message("Median length: ", median(df_known_genes$width))

df_known_genes <- inner_join(df_known_genes, df_known, by = c("unique(df_known$ref_gene_name)" = "ref_gene_name"))
message("Mean TPM: ", mean(as.numeric(df_known_genes$TPM)))
message("Median TPM: ", median(as.numeric(df_known_genes$TPM)))

# Read all genes (not just known)
gtf_all_files <- list()
for (i in seq_along(gtf_list$V1)) {
  gtf_all_files[[i]] <- as.data.frame(rtracklayer::import(gtf_list$V1[i]))
  gtf_all_files[[i]] <- makeGRangesFromDataFrame(
    gtf_all_files[[i]],
    keep.extra.columns = TRUE,
    start.field = "start",
    end.field = "end"
  )
}

# Split known GRanges to environment
split_to_global(gtf_files, file_names, "known_grange")
split_to_global(gtf_all_files, file_names, "all_grange")

# =============================================================================
# 6) NOVEL lncRNAs: Read CPAT output to identify non-coding transcripts
# =============================================================================

cpat_list <- read.delim(config_section23$cpat_files_list, header = FALSE)
setwd(config_section23$ase_dir)

cpat_files <- list()
for (i in seq_along(cpat_list$V1)) {
  cpat_files[[i]] <- fread(cpat_list$V1[i])
  cpat_files[[i]] <- filter(cpat_files[[i]], coding_prob < 0.364)
  cpat_files[[i]] <- inner_join(
    cpat_files[[i]],
    as.data.frame(gtf_all_files[[i]]),
    by = c("V1" = "transcript_id")
  )
  cpat_files[[i]] <- filter(cpat_files[[i]], type == "transcript")
  cpat_files[[i]] <- makeGRangesFromDataFrame(
    cpat_files[[i]],
    keep.extra.columns = TRUE,
    start.field = "start",
    end.field = "end"
  )
}

# Count total novel lncRNAs across all samples
cpat_files_total <- list()
for (i in seq_along(cpat_list$V1)) {
  cpat_files_total[[i]] <- fread(cpat_list$V1[i])
  cpat_files_total[[i]] <- filter(cpat_files_total[[i]], coding_prob < 0.364)
  cpat_files_total[[i]] <- inner_join(
    cpat_files_total[[i]],
    as.data.frame(gtf_all_files[[i]]),
    by = c("V1" = "transcript_id")
  )
  cpat_files_total[[i]] <- filter(cpat_files_total[[i]], type == "transcript")
  cpat_files_total[[i]]$sample <- rep(cpat_list$V1[i], length(cpat_files_total[[i]]$V1))
}

df <- do.call(rbind, cpat_files_total)
message("Number of unique novel lncRNAs: ", length(unique(df$V1)))

df <- df %>% distinct(V1, width, .keep_all = TRUE)
message("Mean TPM (novel): ", mean(as.numeric(df$TPM)))
message("Median TPM (novel): ", median(as.numeric(df$TPM)))
message("Mean length (novel): ", mean(df$width))
message("Median length (novel): ", median(df$width))
message("Min length (novel): ", min(df$width))
message("Max length (novel): ", max(df$width))

# Split unknown lncRNA GRanges to environment
split_to_global(cpat_files, file_names, "unknown_lnc_grange")

# =============================================================================
# 7) GWAS OVERLAP: Find lncRNAs within 400kb of BMD GWAS loci
# =============================================================================

# Unknown lncRNAs at GWAS loci
morris_overlap_unknown_results <- list()
for (i in seq_along(counts_files$V1)) {
  morris_overlap_unknown_results[[i]] <- morris_overlap_unknown(cpat_files[[i]], morris_grange)
}
split_to_global(morris_overlap_unknown_results, file_names, "morris_unknown_overlap")

# Known lncRNAs at GWAS loci
morris_overlap_known_results <- list()
for (i in seq_along(counts_files$V1)) {
  morris_overlap_known_results[[i]] <- morris_overlap_known(gtf_files[[i]], morris_grange, database_grange)
  morris_overlap_known_results[[i]] <- makeGRangesFromDataFrame(
    morris_overlap_known_results[[i]],
    keep.extra.columns = TRUE,
    start.field = "start.x",
    end.field = "end.x",
    seqnames.field = "seqnames.x"
  )
}
split_to_global(morris_overlap_known_results, file_names, "morris_known_overlap")

# =============================================================================
# 8) ASE OVERLAP: Find lncRNAs showing allelic imbalance
# =============================================================================

# Unknown lncRNAs with ASE
ASE_only_unknown_results <- list()
for (i in seq_along(counts_files$V1)) {
  ASE_only_unknown_results[[i]] <- overlap_by_index(cpat_files, my_ASE_results, i)
}
split_to_global(ASE_only_unknown_results, file_names, "ASE_unknown")

# Known lncRNAs with ASE
ASE_only_known_results <- list()
for (i in seq_along(counts_files$V1)) {
  olap_ase <- overlap_by_index(gtf_files, my_ASE_results, i)
  olap_ase <- inner_join(
    as.data.frame(olap_ase),
    as.data.frame(database_grange),
    by = c("ref_gene_name" = "gene_name")
  )
  olap_ase <- filter(olap_ase, gene_type == "lncRNA")
  olap_ase <- filter(olap_ase, type.y == "gene")
  ASE_only_known_results[[i]] <- makeGRangesFromDataFrame(
    olap_ase,
    keep.extra.columns = TRUE,
    start.field = "start.x",
    end.field = "end.x",
    seqnames.field = "seqnames.x"
  )
}
split_to_global(ASE_only_known_results, file_names, "ASE_known")

# =============================================================================
# 9) GWAS + ASE OVERLAP: Find lncRNAs at GWAS loci showing ASE
# =============================================================================

# Unknown lncRNAs: GWAS + ASE overlap
GWAS_ASE_unknown_results <- list()
for (i in seq_along(counts_files$V1)) {
  GWAS_ASE_unknown_results[[i]] <- overlap_by_index(morris_overlap_unknown_results, my_ASE_results, i)
}
split_to_global(GWAS_ASE_unknown_results, file_names, "GWAS_ASE_unknown")

# Known lncRNAs: GWAS + ASE overlap
GWAS_ASE_known_results <- list()
for (i in seq_along(counts_files$V1)) {
  GWAS_ASE_known_results[[i]] <- overlap_by_index(morris_overlap_known_results, my_ASE_results, i)
}
split_to_global(GWAS_ASE_known_results, file_names, "GWAS_ASE_known")

# =============================================================================
# 10) SUMMARY: Combine results across all samples
# =============================================================================

ASE_only_all_known_lncRNAs <- do.call("c", ASE_only_known_results)
ASE_only_all_unknown_lncRNAs <- do.call("c", ASE_only_unknown_results)
GWAS_ASE_all_known_lncRNAs <- do.call("c", GWAS_ASE_known_results)
GWAS_ASE_all_unknown_lncRNAs <- do.call("c", GWAS_ASE_unknown_results)
GWAS_only_all_known_lncRNAs <- do.call("c", morris_overlap_known_results)
GWAS_only_all_unknown_lncRNAs <- do.call("c", morris_overlap_unknown_results)

# Print summary statistics
message("\n=== SUMMARY ===")
message("ASE only - known lncRNAs: ", length(unique(ASE_only_all_known_lncRNAs$ref_gene_name)))
message("ASE only - unknown lncRNAs: ", length(unique(ASE_only_all_unknown_lncRNAs$gene_id)))
message("GWAS + ASE - known lncRNAs: ", length(unique(GWAS_ASE_all_known_lncRNAs$ref_gene_name)))
message("GWAS + ASE known lncRNA names: ")
print(as.data.frame(unique(GWAS_ASE_all_known_lncRNAs$ref_gene_name)))
message("GWAS + ASE - unknown lncRNAs: ", length(unique(GWAS_ASE_all_unknown_lncRNAs$gene_id)))
message("GWAS + ASE unknown lncRNA IDs: ")
print(as.data.frame(unique(GWAS_ASE_all_unknown_lncRNAs$gene_id)))
message("GWAS only - known lncRNAs: ", length(unique(GWAS_only_all_known_lncRNAs$ref_gene_name)))
message("GWAS only - unknown lncRNAs: ", length(unique(GWAS_only_all_unknown_lncRNAs$gene_id)))
