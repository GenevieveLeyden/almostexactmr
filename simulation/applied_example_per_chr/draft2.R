# ---- 0.  Get chromosome argument ------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript alspac_example_per_chr.R <chromosome>")
}
chr <- args[1]                              # e.g. "1", "12", "X"

# Helper labels -------------------------------------------------------------------
chr_prefix       <- paste0("chr", chr)      # "chr1", "chrX", etc.
chr_prefix_zero  <- if (grepl("^\\d+$", chr)) {
  sprintf("chr%02d", as.integer(chr))        # zero‑pad numeric chromosomes → "chr01"
} else {
  chr_prefix                                # X, Y stay as‑is
}

# ---- 1.  House‑keeping -----------------------------------------------------------
list <- ls()                                # preserves original line
setwd("/user/work/rj18633/AEMR/data/applied_example/v3/snp_filters/v4/sample_selection_filtered/")

out_dir <- "/user/work/rj18633/AEMR/results/applied_analysis/height_fev1/"

library(devtools); library(ivmodel) ; library(data.table) ; library(dplyr) ;
  library(pryr) ; library(ggplot2)

# ---- 2.  Input data --------------------------------------------------------------
# Phased offspring haplotypes
OHap <- readRDS(paste0("reshaped/child_haps/PHap_child_filtered_", chr_prefix, ".rds"))

# Phased maternal haplotypes
MHap <- readRDS(paste0("reshaped/mother_haps/PHap_mother_filtered_", chr_prefix,
                       ".rds"))

# Phenotype data (unchanged)
pheno <- fread("../../../../phenos/child_height_lung_dat_sorted.txt")

# ---- 3.  Harmonise IDs -----------------------------------------------------------
pheno_ids <- pheno$IID
geno_ids  <- OHap$IID

missing <- setdiff(geno_ids, pheno_ids)
rows_to_omit <- which(OHap$IID %in% missing)

OHap$m  <- OHap$m[ -rows_to_omit , , drop = FALSE]
OHap$f  <- OHap$f[ -rows_to_omit , , drop = FALSE]
OHap$IID <- OHap$IID[ -rows_to_omit ]

MHap$m  <- MHap$m[ -rows_to_omit , , drop = FALSE]
MHap$f  <- MHap$f[ -rows_to_omit , , drop = FALSE]
MHap$IID <- MHap$IID[ -rows_to_omit ]

OHap_full <- OHap
MHap_full <- MHap

# ---- 4.  Restrict to instruments + 34% random SNPs ------------------------------
instruments <- fread(paste0("/user/work/rj18633/AEMR/data/applied_example/instruments/harmonised/by_chr/height_instruments_", chr_prefix, ".txt"))
rsids <- c(instruments$SNP)

idx_keep <- which(OHap_full$id %in% rsids)
idx_other <- setdiff(seq_along(OHap_full$id), idx_keep)
set.seed(123)
idx_other_sampled <- sample(idx_other, size = ceiling(length(idx_other) * 0.34))
final_idx <- sort(c(idx_keep, idx_other_sampled))

subset_hap <- function(hap, idx) {
  list(
    id  = hap$id[idx],
    m   = hap$m[, idx, drop = FALSE],
    f   = hap$f[, idx, drop = FALSE],
    IID = hap$IID
  )
}

OHap <- subset_hap(OHap_full, final_idx)
MHap <- subset_hap(MHap_full, final_idx)

# ---- 5.  Set column names --------------------------------------------------------
colnames(OHap$m) <- OHap$id
colnames(OHap$f) <- OHap$id
colnames(MHap$m) <- MHap$id
colnames(MHap$f) <- MHap$id

# ---- 6.  Genetic map -------------------------------------------------------------
map <- fread(paste0("../../../recom_map_filtered/", chr_prefix_zero,
                    "_filtered_genetic_map.txt"),
             col.names = c("rsid", "pos", "cM"))

snps <- OHap$id
map  <- map[map$rsid %in% snps]
map$dist <- c(0, diff(map$cM))
map <- map[match(colnames(OHap$m), map$rsid)]

map1 <- map[, c("rsid", "pos", "dist")]

# ---- 7.  Load AlmostExactMR ------------------------------------------------------
load_all(path='/path/to/repo/almostexactmr')

ols_model <- lm(fev1_F8 ~ height_F8, data = pheno)
print(summary(ols_model))

rsids <- intersect(rsids, map$rsid)
map2  <- map[, c("rsid", "pos")]

regions <- make_regions(
  map   = map2,
  snps  = rsids,
  mb    = 1
)

# ---- 8.  Region loop -------------------------------------------------------------
for (i in seq_len(NROW(regions))) {
  message(sprintf("Processing region %d of %d", i, NROW(regions)))
  region <- regions[[i]]

  # Memory clean‑up
  if (i == 1) {
    rm(MHap_full, OHap_full)
    gc()
  }

  # Prop score --------------------------------------------------------------------
  prob <- prop_score(
    PHap   = MHap,
    CHap   = OHap$m,
    map    = map1,
    region = region,
    epsilon = 1e-8
  )

  saveRDS(prob, file = paste0(out_dir, "prop_scores/prop_score_output_region_",
                              i, "_", chr_prefix, ".rds"))

  # run_test ----------------------------------------------------------------------
  results <- run_test(
    reps   = 1e5,
    beta   = 0,
    CHap   = OHap$m,
    PHap   = MHap,
    pheno  = list(out = pheno$fev1_F8,
                  exp = pheno$height_F8,
                  cov = prob),
    prob   = prob,
    snps   = rsids,
    sig    = 0.05,
    cores  = 4,
    out    = c("pvalues", "tobs", "tnull")
  )

  write.table(results$pvalues,
              paste0(out_dir, "pvals/pval_region_", i, "_", chr_prefix, ".txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")

  TStat_obs <- results$tobs
  write.table(TStat_obs,
              paste0(out_dir, "tstat_obs/tstat_region_", i, "_", chr_prefix, ".txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")

  # ---- 8a.  Null distribution plot ---------------------------------------------
  TStat_null <- data.frame(x = results$tnull[results$tnull < 7.5])
  cond <- (TStat_obs >= TStat_null$x)
  plot_null <- ggplot(TStat_null, aes(x = x)) +
    geom_histogram(color = "darkred", fill = "#FF9999", bins = 50) +
    geom_histogram(data = subset(TStat_null, cond),
                   color = "darkblue", fill = "lightblue", bins = 50) +
    xlab("Test statistic") + ylab("Count")

  ggsave(filename = paste0(out_dir, "plots/region_", i, "_", chr_prefix,
                           "_alspac_pvalue.pdf"),
         plot = plot_null, width = 5, height = 3)

  # ---- 8b.  P‑value curve -------------------------------------------------------
  beta <- seq(-5, 10, 0.01)
  conf <- run_test(
    reps  = 1e4,
    beta  = beta,
    CHap  = OHap$m,
    PHap  = MHap,
    pheno = list(out = pheno$fev1_F8,
                 exp = pheno$height_F8,
                 cov = prob),
    prob  = prob,
    snps  = rsids,
    cores = 4,
    out   = c("pvalues")
  )

  data_curve <- data.frame(x = beta, y = conf$pvalues)
  plot_curve <- ggplot(data_curve) +
    geom_line(aes(x = x, y = y), color = "darkblue") +
    geom_hline(yintercept = 0.05, color = "#FF9999") +
    xlab("Test statistic") + ylab("Count")

  ggsave(filename = paste0(out_dir, "plots/region_", i, "_", chr_prefix,
                           "_alspac_pvalue_curve.pdf"),
         plot = plot_curve, width = 5, height = 3)
}

message(sprintf("Completed all regions %s!", chr_prefix))