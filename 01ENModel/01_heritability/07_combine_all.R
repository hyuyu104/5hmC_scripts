library(data.table)
library(parallel)

base_dir    <- "<PROJECT_DIR>/01ENModel/03_heritability"
results_dir <- file.path(base_dir, "results")
summary_dir <- file.path(results_dir, "summary")
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== 07_combine_all: parse GCTA GREML results for all 189,308 peaks ===\n")

peak_list <- fread(file.path(results_dir, "peak_list_all.tsv"))
cat(sprintf("Peaks in list: %d\n", nrow(peak_list)))

parse_hsq <- function(path) {
  if (!file.exists(path)) return(list(h2 = NA_real_, se = NA_real_, n = NA_integer_, converged = FALSE))
  lines  <- readLines(path, warn = FALSE)
  h2_line <- grep("^V\\(G\\)/Vp", lines, value = TRUE)
  n_line  <- grep("^n\\b",        lines, value = TRUE)
  if (length(h2_line) == 0) return(list(h2 = NA_real_, se = NA_real_, n = NA_integer_, converged = FALSE))
  parts <- strsplit(trimws(h2_line[1]), "\\s+")[[1]]
  h2 <- suppressWarnings(as.numeric(parts[2]))
  se <- suppressWarnings(as.numeric(parts[3]))
  n  <- if (length(n_line) > 0) as.integer(strsplit(trimws(n_line[1]), "\\s+")[[1]][2]) else NA_integer_
  list(h2 = h2, se = se, n = n, converged = TRUE)
}

n_cores <- min(4L, detectCores())
scopes  <- c("genome_all", "chr_all", "local_all")

for (scope in scopes) {
  cat(sprintf("Parsing %s results...\n", scope))
  herit_dir <- file.path(results_dir, "herit", scope)
  pids      <- peak_list$peak_id

  results <- mclapply(pids, function(pid) {
    hsq <- file.path(herit_dir, paste0(pid, ".hsq"))
    r   <- parse_hsq(hsq)
    data.table(peak_id = pid, h2 = r$h2, se = r$se, n = r$n, converged = r$converged)
  }, mc.cores = n_cores)

  dt <- rbindlist(results)
  n_converged <- sum(dt$converged)
  cat(sprintf("  Converged: %d / %d\n", n_converged, nrow(dt)))

  suffix <- scope
  setnames(dt, c("h2", "se", "n", "converged"),
               paste0(c("h2_", "se_", "n_", "converged_"), suffix))
  peak_list <- merge(peak_list, dt, by = "peak_id", sort = FALSE)
}

setcolorder(peak_list, c("peak_id", "chr_str", "chr_num", "peak_start", "peak_end",
                          "h2_local_all",   "se_local_all",   "n_local_all",   "converged_local_all",
                          "h2_chr_all",     "se_chr_all",     "n_chr_all",     "converged_chr_all",
                          "h2_genome_all",  "se_genome_all",  "n_genome_all",  "converged_genome_all"))
setorder(peak_list, chr_num, peak_start)

out_file <- file.path(summary_dir, "heritability_all_results.tsv")
fwrite(peak_list, out_file, sep = "\t")
cat(sprintf("Saved: %s  (%d peaks)\n", out_file, nrow(peak_list)))

for (scope in scopes) {
  h2_col   <- paste0("h2_", scope)
  conv_col <- paste0("converged_", scope)
  vals <- peak_list[get(conv_col) == TRUE, get(h2_col)]
  cat(sprintf("\n%s h2: n=%d converged, median=%.3f, mean=%.3f, range=[%.3f, %.3f]\n",
              scope, length(vals),
              median(vals, na.rm = TRUE), mean(vals, na.rm = TRUE),
              min(vals, na.rm = TRUE),    max(vals, na.rm = TRUE)))
}
