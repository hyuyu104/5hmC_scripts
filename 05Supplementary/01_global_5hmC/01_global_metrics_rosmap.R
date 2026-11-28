library(data.table)
WKDIR <- "<PROJECT_DIR>"
BASE  <- file.path(WKDIR, "05Supplementary/01_global_5hmC")
RES   <- file.path(BASE, "results"); dir.create(RES, showWarnings = FALSE, recursive = TRUE)
source(file.path(BASE, "lib_global.R"))

OBS_BED  <- "<ROSMAP_DATA_DIR>/hmc_data_871.bed.gz"
PRED_DIR <- file.path(WKDIR, "01ENModel/04_verify_assoc/results/predict")

# --- 1. observed: peaks x samples BED -> samples x peaks matrix ---
cat("Reading observed BED...\n")
bed <- fread(OBS_BED)
meta_cols <- c("#Chr", "Start", "End", "peakID", "gid", "strand")
samp_cols <- setdiff(names(bed), meta_cols)
obs <- t(as.matrix(bed[, ..samp_cols]))      # samples x peaks
colnames(obs) <- bed$peakID
rownames(obs) <- samp_cols
rm(bed); gc()
cat(sprintf("observed: %d samples x %d peaks\n", nrow(obs), ncol(obs)))

# --- 2. predicted ROSMAP: cbind chr*.rds (samples x peaks) ---
pred_files <- sort(list.files(PRED_DIR, pattern = "^chr[0-9]+\\.rds$", full.names = TRUE))
stopifnot(length(pred_files) > 0L)
pred <- do.call(cbind, lapply(pred_files, readRDS))
cat(sprintf("predicted: %d samples x %d peaks\n", nrow(pred), ncol(pred)))

# --- 3. phenotype + covariates (keyed by SpecimenID) ---
clin <- fread("<ROSMAP_DATA_DIR>/ROSMAP_871_clinical_pathological_vars.txt")
clin[, age_death := as.numeric(sub("90\\+", "90", as.character(age_death)))]
idmap <- fread("<ROSMAP_DATA_DIR>/end_sample_871_ID_info.txt")
adnia <- fread(file.path(WKDIR, "data/ROSMAP/ROSMAP_ad_nia_aa_tangsqrt_837.txt"))
pheno <- merge(idmap[, .(Projid, Study, SpecimenID)],
               clin[, .(projid, msex, educ, age_death, pmi)],
               by.x = "Projid", by.y = "projid", all.x = TRUE)
pheno <- merge(pheno, adnia[, .(projid, ad_nia_aa)],
               by.x = "Projid", by.y = "projid", all.x = TRUE)
setkey(pheno, SpecimenID)

# --- 4. modeled peak set = observed ∩ predicted ---
modeled <- intersect(colnames(obs), colnames(pred))
cat(sprintf("modeled peaks (obs ∩ pred): %d\n", length(modeled)))
stopifnot(length(modeled) > 0L)

# --- 5. study vectors aligned to each matrix's row (sample) order ---
study_for <- function(samples) pheno[.(samples), Study]
obs_study  <- study_for(rownames(obs))
pred_study <- study_for(rownames(pred))
stopifnot(!anyNA(obs_study), !anyNA(pred_study))

# --- 6. metrics ---
m_obs_full <- global_metrics(obs, obs_study)
m_obs_mod  <- global_metrics(obs[, modeled, drop = FALSE], obs_study)
m_pred     <- global_metrics(pred[, modeled, drop = FALSE], pred_study)

# --- 7. assemble keyed output ---
mk <- function(M, pfx) {
  d <- as.data.frame(M); names(d) <- paste0(pfx, "_", names(d))
  d$SpecimenID <- rownames(M); d
}
metrics <- Reduce(function(a, b) merge(a, b, by = "SpecimenID", all = TRUE),
                  list(mk(m_obs_full, "obs_full"),
                       mk(m_obs_mod,  "obs_modeled"),
                       mk(m_pred,     "pred")))
ph <- as.data.frame(pheno[, .(SpecimenID, projid = Projid, study = Study,
                              ad_nia_aa, msex, educ, age_death, pmi)])
out <- merge(ph, metrics, by = "SpecimenID", all.y = TRUE)
fwrite(out, file.path(RES, "rosmap_global.tsv"), sep = "\t")
cat(sprintf("Wrote rosmap_global.tsv: %d rows x %d cols\n", nrow(out), ncol(out)))
