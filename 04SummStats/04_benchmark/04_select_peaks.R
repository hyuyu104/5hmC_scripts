# Carried-forward peak set for the TWAS: peaks with in-sample imputation R2 >= 0.10 in at
# least one model, per panel. Writes selected_peaks_<panel>.tsv (peak_id, best model, R2).
#   Rscript 04_select_peaks.R
suppressMessages(library(data.table))
bench <- "<PROJECT_DIR>/04SummStats/04_benchmark/results"
imp <- rbindlist(lapply(list.files(bench, "^impute_r2_.*\\.tsv$", full.names = TRUE), fread))
for (p in unique(imp$panel)) {
  sel <- imp[panel == p & is.finite(impute_r2) & impute_r2 >= 0.10,
             .SD[which.max(impute_r2)], by = peak_id][, .(peak_id, model, impute_r2)]
  setorder(sel, -impute_r2)
  fwrite(sel, file.path(bench, sprintf("selected_peaks_%s.tsv", p)), sep = "\t")
  cat(sprintf("panel=%s carried-forward peaks (R2>=0.10): %d\n", p, nrow(sel)))
}
