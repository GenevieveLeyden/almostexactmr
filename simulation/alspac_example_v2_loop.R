(list=ls())


setwd("/user/work/rj18633/AEMR/data/applied_example/v3/snp_filters/v4/sample_selection_filtered/")

out_dir <- "/user/work/rj18633/AEMR/results/applied_analysis/height_fev1/"

library(devtools); library(ivmodel) ; library(data.table)  ; library(dplyr) ; library(pryr) ; library(ggplot2)


# Phased offspring haplotypes
OHap <- readRDS("reshaped/child_haps/PHap_child_filtered_chr1.rds")

# Phased maternal haplotypes
MHap <- readRDS("reshaped/mother_haps/PHap_mother_filtered_chr1.rds")

# Phenotype data
#pheno <- readRDS("pheno/pheno_formatted.rds")
pheno <- fread('../../../../phenos/child_height_lung_dat_sorted.txt')


### present 
pheno_ids <- pheno$IID
geno_ids <- OHap$IID
NROW(setdiff(geno_ids, pheno_ids))
missing <- setdiff(geno_ids, pheno_ids)

rows_to_omit <- which(OHap$IID %in% missing)
OHap$m <- OHap$m[-rows_to_omit, , drop = FALSE]
OHap$f <- OHap$f[-rows_to_omit, , drop = FALSE]
OHap$IID <- OHap$IID[-rows_to_omit]


MHap$m <- MHap$m[-rows_to_omit, , drop = FALSE]
MHap$f <- MHap$f[-rows_to_omit, , drop = FALSE]
MHap$IID <- MHap$IID[-rows_to_omit]


str(OHap)
str(MHap)
dim(pheno)


OHap_full <- OHap
MHap_full <- MHap



##### keep instruments and drop other snps randomly - data right now is too big 
instruments <- fread("/user/work/rj18633/AEMR/data/applied_example/instruments/harmonised/by_chr/height_instruments_chr1.txt")
rsids <- c(instruments$SNP)
head(rsids) 

idx_keep <- which(OHap_full$id %in% rsids)

# Indices of all others
idx_other <- setdiff(seq_along(OHap_full$id), idx_keep)

# Sample 34% of the remaining variants
set.seed(123)
idx_other_sampled <- sample(idx_other, size = ceiling(length(idx_other) * 0.34))

# Combine indices and sort to preserve original order
final_idx <- sort(c(idx_keep, idx_other_sampled))

subset_hap <- function(hap, idx) {
  list(
    id = hap$id[idx],
    m = hap$m[, idx, drop = FALSE],
    f = hap$f[, idx, drop = FALSE],
    IID = hap$IID
  )
}

# Apply to both
OHap <- subset_hap(OHap_full, final_idx)
MHap <- subset_hap(MHap_full, final_idx)

str(OHap)
str(MHap)
dim(pheno)



##### 
## set column names 
colnames(OHap$m) <- OHap$id
colnames(OHap$f) <- OHap$id


colnames(MHap$m) <- MHap$id
colnames(MHap$f) <- MHap$id


# Genetic map
map <- fread('../../../recom_map_filtered/chr01_filtered_genetic_map.txt', col.names = c("rsid", "pos", "cM"))
snps <- OHap$id

map <- map[which(map$rsid %in% snps),]

map$dist <- c(0, diff(map$cM))   # keep a 0 for first SNP, then diff gets the difference between consecutive values in a vector

identical(map$rsid, colnames(OHap$m)) ## TRUE
head(colnames(OHap$m)) 
#identical(map$rsid, colnames(OHap$id))
map <- map[match(colnames(OHap$m), map$rsid)]
identical(map$rsid, OHap$id) ## TRUE 


#### 
### correct order in map! 

map1 <- map[,c("rsid", "pos", "dist")]

str(map1) 
str(OHap) 


# Load almostexactmr package
load_all(path='/user/work/rj18633/AEMR/scripts/repo/almostexactmr')



# MR in unrelated individuals
#ols_model <- lm(dw042 ~ f7ms026a, data=pheno)
#summary(ols_model)

ols_model <- lm(fev1_F8 ~ height_F8, data = pheno) ## much stronger relationship! 
summary(ols_model)

#iv <- OHap$m[,bool] + OHap$f[,bool]
#iv_model <- ivmodel(Y = pheno$dw042, D=pheno$f7ms026a, Z=iv)
#summary(iv_model)

##### Find out more about how this should run!
####iv <- OHap$m + OHap$f
#iv <- t(iv)

###iv_model <- ivmodel(Y = pheno$fev1_F8, D=pheno$height_F8, Z=iv)
###summary(iv_model)



# testing 
## make regions - i.e. define region around instruments to condition around   
#  rs147197357, rs182797772, rs146783217, rs139405583 not found in map file - omit 4 snps (from rsids)

rsids <- intersect(rsids, map$rsid)
map2 <- map[,c("rsid","pos")]


regions <- make_regions(
  map = map2,
  snps = rsids, # the instruments I want to condition around 
  mb = 1
)


#### checks 
all.equal(colnames(OHap$m), map1$rsid) # TRUE


#### start the region loop here 

for (i in 1:NROW(regions)) {

print(paste("Processing region  ", i, "of ", NROW(regions)))
print(regions[i])


#region <- regions[[1]]
region <- regions[[i]]
region

print(paste("all SNPs in region present in OHAP: ", all(region$snps %in% colnames(OHap$m)) )) # TRUE
region$lower %in% colnames(OHap$m)      # TRUE
region$upper %in% colnames(OHap$m)      # TRUE

dim(MHap$m)
dim(MHap$f)
dim(OHap$m)

# Check colnames match 
print(paste("all OHap colnames present in map: ", identical(colnames(OHap$m), map2$rsid) ))
print(paste("all OHap and MHap colnames match: ", identical(colnames(MHap$m), colnames(OHap$m)) ))

# Check region

print(paste("all region$snps in hap colnames, check:", all(region$snps %in% colnames(OHap$m)) ))# TRUE 
(region$lower %in% colnames(OHap$m))  #TRUE
(region$upper %in% colnames(OHap$m)) #TRUE



## what's using space: 
sort(sapply(ls(), function(x) object.size(get(x))), decreasing = TRUE)

rm(MHap_full, OHap_full)
print(paste0("current memory usage: ", mem_used()/(1024^3) ))
gc() ## trying to clean up first 

print("Running prop score....")

prob <- prop_score(
  PHap=MHap,
  CHap=OHap$m,
  map=map1,
  region=region,
  epsilon=1e-8)


#map3 <- map1
#map3$dist <- map3$dist[-1]

### save the prop score output to troubleshoot 
saveRDS(prob, file = paste0(out_dir, "prop_scores/prop_score_output_region_", i, "_chr1.rds"))


###prob <- readRDS("../test_out/prop.score/prop_score_output.rds")

str(prob)


gc()

print("Running run_test....")

results <- run_test(
  reps = 1e5,
  beta = 0,
  CHap = OHap$m,
  PHap = MHap,
  pheno = list(out = pheno$fev1_F8, exp = pheno$height_F8, cov = prob),
  prob = prob,
  snps = rsids,
  sig = 0.05,
  cores = 4,
  out = c("pvalues", "tobs", "tnull")
)

print(results$pvalues)

write.table(results$pvalues, paste0(out_dir, "pvals/pval_region_", i, "_chr1.txt"), row.names = F, col.names = F, quote = F, sep = "\t")

# Plot null distribution
TStat_obs <- results$tobs

write.table(TStat_obs, paste0(out_dir, "tstat_obs/tstat_region_", i, "_chr1.txt"), row.names = F, col.names = F, quote = F, sep = "\t")

TStat_null <- data.frame(x = results$tnull[results$tnull<7.5])
cond <- (TStat_obs >= TStat_null$x)
plot <- ggplot(TStat_null, aes(x=x)) +
  geom_histogram(data=TStat_null, color="darkred",
                 fill="#FF9999", bins=50) +
  geom_histogram(data=subset(TStat_null,cond==TRUE), color="darkblue",
                 fill="lightblue", bins=50) +
  xlab("Test statistic") + ylab("Count")
plot

ggsave(filename= paste0(out_dir, "plots/region_", i, "_chr1_alspac_pvalue.pdf"), plot=plot, width=5, height=3)



# Obtain p-value curve
beta <- seq(-5,10,0.01)

conf <- run_test(
  reps = 1e4,
  beta = beta,
  CHap = OHap$m,
  PHap = MHap,
  pheno = list(out = pheno$fev1_F8, exp = pheno$height_F8, cov = prob),
  prob = prob,
  snps = rsids,
  cores = 4,
  out = c("pvalues")
)


data <- data.frame(x=beta, y=conf$pvalues)

plot <- ggplot(data) +
  geom_line(aes(x=x, y=y), color="darkblue") +
  geom_hline(yintercept=0.05, color="#FF9999") +
  xlab("Test statistic") + ylab("Count")

plot

ggsave(filename= paste0(out_dir, "plots/region_", i, "_chr1_alspac_pvalue_curve.pdf"), plot=plot, width=5, height=3)

} 


print("Completed all regions chr 1!")

