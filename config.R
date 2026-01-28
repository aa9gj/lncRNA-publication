#' Configuration file for lncRNA analysis scripts
#'
#' Edit the paths below to match your local data directory structure.
#' All paths should be absolute paths.
#'
#' Data files can be downloaded from GEO: GSE186922
#' https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186922

# ============================================================================
# BASE DIRECTORY
# Set this to your main data directory
# ============================================================================
BASE_DIR <- "/path/to/your/data"

# ============================================================================
# SECTION 1: Bone Comparisons (Figure 2)
# ============================================================================
config_section1 <- list(
  # Differential expression analysis inputs
  count_matrix = file.path(BASE_DIR, "bone_RNA_comparison/diff_exp_analysis/gene_count_matrix.csv"),
  phenotypes = file.path(BASE_DIR, "bone_RNA_comparison/diff_exp_analysis/phenotypes.csv"),

  # Correlation analysis inputs
  abundance_17_samples = file.path(BASE_DIR, "bone_RNA_comparison/ftp_download/all17.abund"),
  abundance_58_samples = file.path(BASE_DIR, "bone_RNA_comparison/ftp_download/all58.abund"),

  # Osteocyte marker analysis
  osteocyte_dir = file.path(BASE_DIR, "bone_RNA_comparison/diff_exp_analysis/amazing_osteocyte"),
  osteocyte_files_list = file.path(BASE_DIR, "bone_RNA_comparison/diff_exp_analysis/files"),
  osteocyte_transcriptome = file.path(BASE_DIR, "osteocyte_transcriptome.csv"),

  # Bone marrow analysis
  bonemarrow_dir = file.path(BASE_DIR, "bone_RNA_comparison/diff_exp_analysis/bonemarrow_genes"),
  bonemarrow_files_list = file.path(BASE_DIR, "bone_RNA_comparison/diff_exp_analysis/bonemarrow_files.txt")
)

# ============================================================================
# SECTION 2-3: Allelic Imbalance Analysis (Figure 3)
# ============================================================================
config_section23 <- list(
  # ASE analysis directory
  ase_dir = file.path(BASE_DIR, "human_ASE/alignment_RF/merged_all_bam/WASP_corrected_ASE/test_wasp/WASP_analysis/test_rename"),
  ase_files_list = "files",

  # GWAS data
  morris_gwas = file.path(BASE_DIR, "human_ASE/alignment_RF/merged_all_bam/WASP_corrected_ASE/test_wasp/WASP_analysis/test_rename/morris_gwas.txt"),

  # Genome annotation files
  chain_file = file.path(BASE_DIR, "hg19ToHg38.over.chain"),
  gencode_gtf = file.path(BASE_DIR, "genomes/gencode_v34_grch38/gencode.v34.primary_assembly.annotation.gtf"),

  # StringTie output
  gtf_dir = file.path(BASE_DIR, "human_ASE/alignment_RF/merged_all_bam"),
  gtf_files_list = file.path(BASE_DIR, "human_ASE/alignment_RF/merged_all_bam/gtf_list"),

  # CPAT output
  cpat_files_list = file.path(BASE_DIR, "human_ASE/alignment_RF/merged_all_bam/WASP_corrected_ASE/test_wasp/WASP_analysis/test_rename/cpat_list")
)

# ============================================================================
# OUTPUT DIRECTORIES (optional - for saving results)
# ============================================================================
config_output <- list(
  figures_dir = file.path(BASE_DIR, "output/figures"),
  tables_dir = file.path(BASE_DIR, "output/tables")
)

# Create output directories if they don't exist
# dir.create(config_output$figures_dir, recursive = TRUE, showWarnings = FALSE)
# dir.create(config_output$tables_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# VALIDATION (optional)
# Uncomment to check if required files exist
# ============================================================================
# validate_config <- function(config_list) {
#   for (name in names(config_list)) {
#     path <- config_list[[name]]
#     if (!file.exists(path)) {
#       warning(paste("File not found:", name, "=", path))
#     }
#   }
# }
# validate_config(config_section1)
# validate_config(config_section23)
