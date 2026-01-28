###########################################################################
###########################################################################
###                                                                     ###
###      Code to accompany paper Results section 1: Bone comparisons    ###
###                                                                     ###
###  Publication: "Identification of known and novel long non-coding    ###
###  RNAs potentially responsible for the effects of BMD GWAS loci"     ###
###  Abood et al., JBMR 2022                                            ###
###                                                                     ###
###  Outputs: Figure 2A-E                                               ###
###                                                                     ###
###########################################################################
###########################################################################

# =============================================================================
# SETUP: Load packages and configuration
# =============================================================================

library(DESeq2)
library(pheatmap)
library(data.table)
library(tidyverse)
library(ggplot2)
library(plotrix)

# Source configuration file - edit config.R with your local paths
source(here::here("config.R"))

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

#' Prepare gene expression data for comparison plots
#'
#' @param x Data frame with in-house (IH) sample data
#' @param y Data frame with literature (lit) sample data
#' @return Combined data frame with summary statistics
prepare_genes <- function(x, y) {
  x$event <- rep('in_house', length(x$V1))
  x$mean <- mean(x$V9)
  x$sd <- sd(x$V9)
  x$se <- std.error(x$V9)
  y$event <- rep('lit', length(y$V1))
  y$mean <- mean(y$V9)
  y$sd <- sd(y$V9)
  y$se <- std.error(y$V9)
  gene <- rbind(x, y)
  return(gene)
}

#' Split list of data frames into global environment with file names
#'
#' @param list List of data frames
#' @param file_names Data frame with file names
split_df_counts <- function(list, file_names) {
  for (i in 1:length(list)) {
    assign(file_names$file_names[i], list[[i]], envir = .GlobalEnv)
  }
}

# =============================================================================
# 1) DIFFERENTIAL EXPRESSION ANALYSIS: Bone fragments vs bone biopsy
# =============================================================================

CountData_time_series <- read.csv(config_section1$count_matrix, row.names = 1)
ColData_time_series <- read.csv(config_section1$phenotypes, row.names = 1)

# Reorder count data columns to match phenotype rows
reorder_idx_time_series <- match(rownames(ColData_time_series), colnames(CountData_time_series))
reordered_CountData_time_series <- CountData_time_series[, reorder_idx_time_series]

# Verify sample order matches
stopifnot(all(rownames(ColData_time_series) %in% colnames(CountData_time_series)))

# Create DESeq2 dataset
dds_time_series <- DESeqDataSetFromMatrix(
  countData = reordered_CountData_time_series,
  colData = ColData_time_series,
  design = ~ condition
)

# Normalize and transform
dds_time_series <- estimateSizeFactors(dds_time_series)
normalized_counts_time_series <- counts(dds_time_series, normalize = TRUE)
vsd_time_series <- vst(dds_time_series, blind = TRUE)
vsd_mat_time_series <- assay(vsd_time_series)
vsd_cor_time_series <- cor(vsd_mat_time_series, vsd_mat_time_series)

# PCA plot
plotPCA(vsd_time_series, intgroup = "condition")

# Run DESeq2
dds <- DESeq(dds_time_series, minReplicatesForReplace = Inf)
plotDispEsts(dds)

# Get differential expression results (IH vs lit, padj < 0.05)
IH_lit <- results(dds, contrast = c("condition", "IH", "lit"), alpha = 0.05)
summary(IH_lit)
plotMA(IH_lit, ylim = c(-2, 2))

# Extract significant genes
IH_lit_sig <- subset(IH_lit, padj < 0.05)
IH_lit_sig_order <- IH_lit_sig[order(IH_lit_sig$log2FoldChange), ]
top_1000_lit <- head(IH_lit_sig_order, n = 1000)
top_1000_IH <- tail(IH_lit_sig_order, n = 1000)

# Extract gene IDs for GO term analysis (Panther db)
foo <- data.frame(do.call('rbind', strsplit(as.character(row.names(top_1000_IH)), '|', fixed = TRUE)))
top_1000_IH_id <- as.data.frame(foo$X2)

foo <- data.frame(do.call('rbind', strsplit(as.character(row.names(top_1000_lit)), '|', fixed = TRUE)))
top_1000_lit_id <- as.data.frame(foo$X2)

# =============================================================================
# 2) CORRELATION ANALYSIS (Figure 2A)
# =============================================================================

all_17 <- fread(config_section1$abundance_17_samples)
all_58 <- fread(config_section1$abundance_58_samples)

# Filter out genes without names
all_17 <- filter(all_17, all_17$`Gene Name` != "-")
all_58 <- filter(all_58, all_58$`Gene Name` != "-")

# Join datasets and compute log2 transformed TPM
both <- full_join(all_17, all_58, by = "Gene Name")
both$tpm_use.x <- log2(both$TPM.x + 1)
both$tpm_use.y <- log2(both$TPM.y + 1)
both$tpm_use.x <- replace_na(both$tpm_use.x, 0)
both$tpm_use.y <- replace_na(both$tpm_use.y, 0)

# Correlation statistics
cor(both$tpm_use.x, both$tpm_use.y)
cor.test(both$tpm_use.x, both$tpm_use.y)

# Figure 2A: Correlation plot
ggplot(both, aes(x = log2(TPM.x) + 1, y = log2(TPM.y) + 1)) +
  geom_point() +
  geom_abline(col = "blue") +
  xlab("This study (log2(TPM)+1)") +
  ylab("Farr et al. (log2(TPM)+1)") +
  theme_classic()

# =============================================================================
# 3) OSTEOBLAST/OSTEOCYTE MARKER ENRICHMENT (Figure 2B)
# =============================================================================

setwd(config_section1$osteocyte_dir)
counts_files <- read.delim(config_section1$osteocyte_files_list, header = FALSE)
setDT(counts_files)

# Separate IH and lit sample files
IH_list <- as.data.frame(counts_files[V1 %like% "IH"])
lit_list <- as.data.frame(counts_files[V1 %like% "lit"])

# Read count data for each sample type
counts_data_IH <- list()
for (i in seq_along(IH_list$V1)) {
  counts_data_IH[[i]] <- read.delim(file = IH_list$V1[i], header = FALSE)
}

counts_data_lit <- list()
for (i in seq_along(IH_list$V1)) {
  counts_data_lit[[i]] <- read.delim(file = lit_list$V1[i], header = FALSE)
}

# Prepare gene expression comparisons
prepare_gene_list <- list()
for (i in seq_along(IH_list$V1)) {
  prepare_gene_list[[i]] <- prepare_genes(counts_data_IH[[i]], counts_data_lit[[i]])
}

# Assign to named variables
file_names <- gsub("_IH", "", IH_list$V1)
file_names <- as.data.frame(file_names)
split_df_counts(prepare_gene_list, file_names)

# Figure 2B: Late osteoblast/osteocyte markers enrichment
BGLAP$V2 <- gsub("PMF1-BGLAP", "BGLAP", BGLAP$V2)
test <- rbind(SOST, PHEX, MEPE, DMP1, PDPN, RUNX2, SP7, ALPL, BGLAP, CSNK2A1, DSTN, MMP14, CAPG, HYOU1, FGF23)

# Set factor levels for ordered display
test$V2 <- factor(test$V2, levels = c(
  "FGF23", "PHEX", "SOST", "PDPN", "MEPE", "DMP1", "SP7", "RUNX2",
  "ALPL", "CSNK2A1", "DSTN", "MMP14", "HYOU1", "CAPG", "BGLAP"
))

plot <- ggplot(test, aes(x = as.factor(V2), y = log2(mean + 1), fill = event)) +
  geom_bar(position = position_dodge(), stat = "identity", colour = 'black') +
  geom_errorbar(aes(ymin = log2(mean - se + 1), ymax = log2(mean + se + 1)),
                width = .2, position = position_dodge(.9)) +
  xlab("Osteoblast/Osteocyte representative genes") +
  ylab("Average expression (log2(TPM+1)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
plot

# =============================================================================
# 4) BONE MARROW MARKER ENRICHMENT (Figure 2C)
# =============================================================================

setwd(config_section1$bonemarrow_dir)
counts_files <- read.delim(config_section1$bonemarrow_files_list, header = FALSE)
setDT(counts_files)

IH_list <- as.data.frame(counts_files[V1 %like% "IH"])
lit_list <- as.data.frame(counts_files[V1 %like% "lit"])

# Read count data
counts_data_IH <- list()
for (i in seq_along(IH_list$V1)) {
  counts_data_IH[[i]] <- read.delim(file = IH_list$V1[i], header = FALSE)
}

counts_data_lit <- list()
for (i in seq_along(IH_list$V1)) {
  counts_data_lit[[i]] <- read.delim(file = lit_list$V1[i], header = FALSE)
}

# Prepare gene expression comparisons
prepare_gene_list <- list()
for (i in seq_along(IH_list$V1)) {
  prepare_gene_list[[i]] <- prepare_genes(counts_data_IH[[i]], counts_data_lit[[i]])
}

file_names <- gsub("_IH", "", IH_list$V1)
file_names <- as.data.frame(file_names)
split_df_counts(prepare_gene_list, file_names)

# Figure 2C: Bone marrow representative genes
test <- rbind(AZU1, CTSG, DEFA1B, DEFA1, DEFA4, ELANE, GYPA, HBB, HBD, MPO, OR10Z1, RHAG)
test$V2 <- factor(test$V2, levels = c(
  "OR10Z1", "RHAG", "GYPA", "AZU1", "CTSG", "DEFA4", "MPO",
  "ELANE", "HBD", "DEFA1B", "DEFA1", "HBB"
))

plot <- ggplot(test, aes(x = as.factor(V2), y = log2(mean + 1), fill = event)) +
  geom_bar(position = position_dodge(), stat = "identity", colour = 'black') +
  geom_errorbar(aes(ymin = log2(mean - se + 1), ymax = log2(mean + se + 1)),
                width = .2, position = position_dodge(.9)) +
  xlab("Bone marrow representative genes") +
  ylab("Average expression (log2(TPM+1)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
plot

# =============================================================================
# 5) RATIO ANALYSIS + TISSUE EXPRESSION COMPARISONS (Figure 2D-E)
# =============================================================================

all_17 <- fread(config_section1$abundance_17_samples)
all_58 <- fread(config_section1$abundance_58_samples)

# Filter and join
all_17 <- filter(all_17, all_17$`Gene Name` != "-")
all_58 <- filter(all_58, all_58$`Gene Name` != "-")
all_17 <- filter(all_17, all_17$TPM != 0)
all_58 <- filter(all_58, all_58$TPM != 0)
both <- inner_join(all_17, all_58, by = "Gene Name")

# Calculate expression ratio
both$tpm_use.x <- both$TPM.x
both$tpm_use.y <- both$TPM.y
both$ratio <- both$tpm_use.x / both$tpm_use.y
both <- both[order(both$ratio, decreasing = TRUE), ]

# Load osteocyte transcriptome data
osteocyte_transcriptome <- fread(config_section1$osteocyte_transcriptome, header = TRUE)
osteocyte_transcriptome <- filter(osteocyte_transcriptome, Biotype == "protein_coding")
osteocyte_transcriptome <- filter(osteocyte_transcriptome, Human_GeneSymbol != "NA")
osteocyte_transcriptome <- filter(osteocyte_transcriptome, LFC != "NA")

# Join with expression data
full_table <- inner_join(osteocyte_transcriptome, both, by = c("Human_GeneSymbol" = "Gene Name"))
colnames(full_table)
full_table <- full_table[, c(1, 7, 42, 46:48, 51, 78:80)]

# Analyze osteocyte signature genes
osteocyte_sig <- filter(full_table, Osteocyte_transcriptome_signature == TRUE)
ggplot(osteocyte_sig, aes(ratio)) + geom_histogram()
cor.test(log2(osteocyte_sig$ratio), osteocyte_sig$LFC)
ggplot(osteocyte_sig, aes(LFC, log2(ratio))) + geom_point()
mean(osteocyte_sig$ratio)
median(osteocyte_sig$ratio)
subset(osteocyte_sig, ratio >= 1)
osteocyte_sig$tissue <- rep("osteocyte", length(osteocyte_sig$Ensembl_ID))

# Analyze non-signature genes
osteocyte_nosig <- filter(full_table, Osteocyte_transcriptome_signature == FALSE)
cor.test(log2(osteocyte_nosig$ratio), osteocyte_nosig$LFC)
mean(osteocyte_nosig$ratio)
median(osteocyte_nosig$ratio)

# Analyze blood-enriched genes
blood <- filter(full_table, Ayturk_blood == TRUE)
cor.test(log2(blood$ratio), blood$LFC)
mean(blood$ratio)
median(blood$ratio)

# Analyze marrow-enriched genes
marrow <- filter(full_table, Ayturk_marrow == TRUE)
cor.test(log2(marrow$ratio), marrow$LFC)
mean(marrow$ratio)
median(marrow$ratio)
subset(marrow, ratio < 1)
marrow$tissue <- rep('marrow', length(marrow$Ensembl_ID))

# Analyze muscle-enriched genes
muscle <- filter(full_table, Ayturk_muscle == TRUE)
cor.test(log2(full_table$ratio), full_table$LFC)
mean(muscle$ratio)
median(muscle$ratio)

# Figure 2D: Osteocyte signature density plot
ggplot(full_table, aes(log2(ratio), color = as.factor(Osteocyte_transcriptome_signature))) +
  geom_density() +
  theme_classic() +
  labs(color = "Osteocyte signature") +
  xlab("Log2(Ratio of Expression)") +
  geom_vline(xintercept = 0)

# Statistical tests
test_ks <- ks.test(
  full_table$ratio[full_table$Osteocyte_transcriptome_signature == TRUE],
  full_table$ratio[full_table$Osteocyte_transcriptome_signature == FALSE]
)
test_ks
wilcox.test(ratio ~ Osteocyte_transcriptome_signature, data = full_table)

# Figure 2E: Bone marrow enriched density plot
ggplot(full_table, aes(log2(ratio), color = as.factor(Ayturk_marrow))) +
  geom_density() +
  theme_classic() +
  labs(color = "Bone marrow enriched") +
  xlab("Log2(Ratio of Expression)") +
  geom_vline(xintercept = 0)

wilcox.test(ratio ~ Ayturk_marrow, data = full_table)

# Supplementary scatter plots
ggplot(full_table, aes(row.names(full_table), log2(ratio), color = as.factor(Ayturk_marrow))) +
  geom_point()
ggplot(full_table, aes(row.names(full_table), log2(ratio), color = as.factor(Osteocyte_transcriptome_signature))) +
  geom_point()
