library(data.table)

WKDIR         <- "<PROJECT_DIR>"
PHENO_DIR     <- "<ADSP_PHENO_DIR>"
BIOMARKER_F   <- file.path(PHENO_DIR, "ADSP-PHC-FluidBiomarker_DS_2024.12.16.v2_ALL.csv")
COGNITION_F   <- file.path(PHENO_DIR, "ADSP-PHC-Cognition_DS_2024.12.16_ALL.csv")
CASECONTROL_F <- file.path(PHENO_DIR, "ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv")
OUT_DIR       <- file.path(WKDIR, "02ADSP/03_assoc_one_step/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

out_file <- file.path(OUT_DIR, "white_samples.tsv")
if (file.exists(out_file)) {
  cat("Output already exists — skipping.\n")
  quit(status = 0)
}

cat("=== 01_white_samples: filter ADSP to white subjects (Race == 5) across all phenotype files ===\n")

biom <- fread(BIOMARKER_F)[PHC_Race == 5L, .(SUBJID)]
cogn <- fread(COGNITION_F)[PHC_Race == 5L, .(SUBJID)]
cc   <- fread(CASECONTROL_F)[Race == 5L,   .(SUBJID)]
cat(sprintf("White subjects — Biomarker: %d | Cognition: %d | CaseControl: %d\n",
            nrow(biom), nrow(cogn), nrow(cc)))

white <- unique(rbindlist(list(biom, cogn, cc)))
setorder(white, SUBJID)

fwrite(white, out_file, sep = "\t")
cat(sprintf("White subjects written (union): %d\n", nrow(white)))
cat("Done.\n")
