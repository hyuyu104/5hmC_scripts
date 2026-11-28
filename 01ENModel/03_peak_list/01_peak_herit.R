require(data.table); require(tidyverse)
require(patchwork); require(ggpointdensity)

WKDIR <- "<PROJECT_DIR>"
herit <- fread(file.path(WKDIR, "01ENModel/03_heritability/results/summary/heritability_all_results.tsv"))
peaks <- fread(file.path(WKDIR, "01ENModel/02_replicate/results/summary/all_peaks_cv_r2.tsv"))
stopifnot(nrow(herit) == nrow(peaks))

herit_peaks <- merge(herit, peaks %>% select(-chr_num), by = "peak_id")
# One sided test for h2 > 0
herit_peaks <- herit_peaks %>% mutate(
  local.pval = 1 - pnorm(h2_local_all / se_local_all),
  chr.pval = 1 - pnorm(h2_chr_all / se_chr_all),
  genome.pval = 1 - pnorm(h2_genome_all / se_genome_all)
)
herit_peaks %>%
  summarise(across(
    c(local.pval, chr.pval, genome.pval),
    ~ list(c(
      "Sig" = sum(.x <= 0.05, na.rm = TRUE),
      "Non.Sig" = sum(.x > 0.05, na.rm = TRUE),
      "NA" = sum(is.na(.x))
    ))
  )) %>%
  tidyr::pivot_longer(
    cols = everything(),
    names_to = "column",
    values_to = "counts"
  ) %>%
  tidyr::unnest_wider(counts) %>% print()



local.sig <- herit_peaks %>% filter(local.pval <= 0.05)

wilcox.res <- wilcox.test(local.sig$h2_local_all - local.sig$test_R2, alternative = "greater")
p.scatter <- ggplot(local.sig, aes(x = h2_local_all, y = test_R2)) +
  geom_point(alpha = 0.08, color = "gray20", size = 1) +
  geom_abline(intercept = 0, slope = 1, color = "red") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  xlab(paste0("Local Heritability")) +
  ylab("Elastic Net Test R^2") + 
  labs(title = paste0("Heritability vs R^2 for heritability significant peaks (", nrow(local.sig), " peaks)")) + 
  annotate(
    "text", x = 0.05, y = 0.95, hjust = 0, vjust = 1, size = 4,
    label = paste0("Wilcoxon one-sided p = ", signif(wilcox.res$p.value, 3))
  ) +
  theme_minimal()
p.box <- local.sig %>% select(h2_local_all, test_R2) %>% 
  pivot_longer(cols = everything()) %>%
  ggplot(aes(x = name, y = value)) +
  geom_violin() +
  scale_y_continuous(limits = c(0, 1)) +
  scale_x_discrete(labels = c(
      h2_local_all = "Local\nHeritability",
      test_R2 = "Test\nR²"
  )) +
  xlab(NULL) + ylab(NULL) +
  theme_minimal() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

p.scatter + p.box + plot_layout(widths = c(4, 1.2))
