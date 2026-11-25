## =============================================================================
## 24_text_statistics.R -- numbers quoted in the text and figure captions
##
## Every statistic the earlier stages only printed to the console is written
## here to output/tables (.csv and .tex), so a run leaves a complete record:
##   Table_text_statistics        one row per number quoted in the text
##   Table_sample_by_clade        specimens and species per clade (Fig. 1)
##   Table_RS_summary             Random Skewers, all pairs and within clades
##   Table_divergence_tests       partial Mantel and MRM (Fig. 3)
##   Table_modularity_AVG         AVG-ratio summaries and the null band (Figs. 4C, S6)
##   Table_phylo_signal           Blomberg's K summaries (Fig. S8B)
##   Table_Omega_eigenvalues      eigenvalues of Omega against the isotropic null (Fig. S9)
## =============================================================================

message("== 24_text_statistics ==")

r3 <- function(x, d = 4) signif(x, d)

## ---- sample sizes -------------------------------------------------------------
pi_table(as.data.frame(n_by_clade) %>%
           dplyr::rename(Clade = CLADE, specimens = n),
         "Table_sample_by_clade",
         caption = "Specimens and species sampled per major clade.", digits = 0)

## ---- Random Skewers -----------------------------------------------------------
rs_table <- dplyr::bind_rows(
  data.frame(group = "all pairs", rs_summary[, c("n", "mean", "sd", "median", "min", "max")],
             prop_below_0.7 = mean(rs_long$RS < 0.7)),
  rs_long %>%
    dplyr::filter(comparison == "within clade") %>%
    dplyr::group_by(group = CLADE_1) %>%
    dplyr::summarise(n = dplyr::n(), mean = mean(RS), sd = sd(RS), median = median(RS),
                     min = min(RS), max = max(RS), prop_below_0.7 = mean(RS < 0.7),
                     .groups = "drop"))
pi_table(rs_table, "Table_RS_summary",
         caption = paste("Repeatability-corrected Random Skewers similarity across all",
                         "pairs of genera and within each major clade."))

## ---- matrix divergence vs shape divergence (Fig. 3) ---------------------------
mrm_row <- function(m) {
  cf <- m$coef
  c(MRM_r2 = unname(m$r.squared[1]), MRM_r2_p = unname(m$r.squared[2]),
    MRM_b_shape = cf[2, 1], MRM_b_shape_p = cf[2, 2],
    MRM_b_phylo = cf[3, 1], MRM_b_phylo_p = cf[3, 2])
}
divergence_tests <- data.frame(
  matrices = c("covariance", "correlation"),
  partial_Mantel_r = c(mantelPar$statistic, mantelPar.cor$statistic),
  partial_Mantel_p = c(mantelPar$signif,    mantelPar.cor$signif),
  rbind(mrm_row(mrm_result), mrm_row(mrm_result.cor)),
  max_pair = c(extremes$cov_max, extremes$cor_max),
  min_pair = c(extremes$cov_min, extremes$cor_min),
  row.names = NULL)
pi_table(divergence_tests, "Table_divergence_tests",
         caption = paste("Riemannian distance between genus matrices against shape",
                         "distance, controlling for phylogenetic distance: partial",
                         "Mantel test and multiple regression on distance matrices."))

## ---- modularity (Figs. 4C, S6B) -----------------------------------------------
modularity_table <- dplyr::bind_rows(
  as.data.frame(module_summary),
  data.frame(CLADE = "null (scrambled)", hypothesis = "both",
             median = median(module.test.r$`AVG-ratio`),
             lower = unname(null_band[1]), upper = unname(null_band[2])))
rownames(modularity_table) <- NULL
pi_table(modularity_table, "Table_modularity_AVG",
         caption = paste("AVG-ratio (inside / outside module) per clade and for Omega:",
                         "median and 95% interval; last row is the scrambled null."))

## ---- phylogenetic signal (Fig. S8B) --------------------------------------------
pi_table(phylosig_summary, "Table_phylo_signal",
         caption = paste("Blomberg's K of the matrix statistics against tip-permuted",
                         "nulls: mean proportion of permuted values below the observed",
                         "one, density overlap, and medians."))

## ---- Omega (Fig. S9) --------------------------------------------------------------
pi_table(data.frame(axis = seq_along(eigenO$values),
                    eigenvalue = eigenO$values,
                    proportion = eigenO$values / sum(eigenO$values),
                    null_median = apply(reigenO, 2, median),
                    null_lower  = apply(reigenO, 2, quantile, 0.025),
                    null_upper  = apply(reigenO, 2, quantile, 0.975)),
         "Table_Omega_eigenvalues",
         caption = paste("Eigenvalues of the median Omega and of the isotropic-selection",
                         "null (median and 95% interval)."), digits = 4)

## ---- single numbers quoted in the text ------------------------------------------
text_stats <- data.frame(rbind(
  c("Data",          "specimens after cleaning",                   nrow(info)),
  c("Data",          "species",                                    dplyr::n_distinct(info$GSP)),
  c("Data",          "genera",                                     dplyr::n_distinct(info$GEN)),
  c("Data",          "genera with a P-matrix",                     length(gen)),
  c("Data",          "full-sample PC1 (% variance)",               r3(100 * pca$sdev[1]^2 / sum(pca$sdev^2))),
  c("Krzanowski",    "randomisation replicates",                   PI$krzreps),
  c("Matrix space",  "ET1 covariance (% variance)",                r3(percET[1])),
  c("Matrix space",  "ET2 covariance (% variance)",                r3(percET[2])),
  c("Matrix space",  "ET1 correlation (% variance)",               r3(percET.cor[1])),
  c("Matrix space",  "ET2 correlation (% variance)",               r3(percET.cor[2])),
  c("Random Skewers","median similarity, all pairs",               r3(rs_summary$median)),
  c("Random Skewers","% of pairs below 0.7",                       r3(100 * mean(rs_long$RS < 0.7))),
  c("Random Skewers","Mantel r (1 - RS vs divergence, Spearman)",  r3(rs_mantel$statistic)),
  c("Random Skewers","Mantel p",                                   r3(rs_mantel$signif)),
  c("Random Skewers","Pearson r (RS vs divergence)",               r3(rs_pearson$estimate)),
  c("Random Skewers","Pearson p",                                  r3(rs_pearson$p.value)),
  c("Matrix stats",  "integration vs PC1 percent, r",              r3(int_pc1_cor$estimate)),
  c("Matrix stats",  "integration vs PC1 percent, r2",             r3(int_pc1_cor$estimate^2)),
  c("Matrix stats",  "integration vs PC1 percent, p",              r3(int_pc1_cor$p.value)),
  c("Divergence",    "partial Mantel r, correlation matrices",     r3(mantelPar.cor$statistic)),
  c("Divergence",    "MRM r2, correlation matrices",               r3(mrm_result.cor$r.squared[1])),
  c("Divergence",    "largest shape distance",                     extremes$morph_max),
  c("Divergence",    "smallest shape distance",                    extremes$morph_min),
  c("Selection",     "Omega axis 1 (% of trace)",                  r3(100 * eigenO$values[1] / sum(eigenO$values))),
  c("Selection",     "Omega axis 2 (% of trace)",                  r3(100 * eigenO$values[2] / sum(eigenO$values))),
  c("Selection",     "P(zero outside 95% region of beta)",         r3(prob_non_centered)),
  c("Selection",     "chi2 cutoff (95%, df = sel_dims)",           r3(chi2_cutoff))
), stringsAsFactors = FALSE)
names(text_stats) <- c("section", "statistic", "value")

pi_table(text_stats, "Table_text_statistics",
         caption = "Statistics quoted in the main text and figure captions.")

message("== 24_text_statistics: done ==")
