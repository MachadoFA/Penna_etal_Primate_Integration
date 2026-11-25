## =============================================================================
## 23_dataset_s2.R -- Dataset S2: one diagnostic page per genus
##
## For every genus: the median P-matrix, its PCA loadings, a PCA of the raw
## specimens coloured by sex, and the distribution of every trait by sex.
## Used to check for outliers, mis-identifications and dimorphism artefacts.
##
## Source of MatrixComp/summary_plots_Primate_Matrices.R.
## =============================================================================

message("== 23_dataset_s2: per-genus matrix summaries ==")

sex_cols <- c(X = "orange", F = "#CF597E", M = "#089392")
outfile  <- file.path(PI$figures_SI, "Matrix_summary_by_genus.pdf")

pdf(outfile, height = 13, width = 16)
for (genus in gen_phylo) {
  idx  <- info$GEN == genus
  tsub <- traits[idx, , drop = FALSE]
  ok   <- complete.cases(tsub)
  tsub <- tsub[ok, , drop = FALSE]
  colnames(tsub) <- distn
  isub <- info[idx, ][ok, ]

  ## PCA of the raw specimens
  pca_g  <- prcomp(log(tsub), scale. = FALSE)
  pv     <- round(100 * pca_g$sdev^2 / sum(pca_g$sdev^2), 2)
  p_pca <- ggplot(data.frame(isub, pca_g$x), aes(-PC1, PC2, fill = SEX)) +
    geom_point(size = 2, shape = 21, colour = "gray") +
    scale_fill_manual(values = sex_cols) +
    labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) +
    theme_bw() + ggtitle("PCA of log-transformed cranial traits")

  ## Median P-matrix
  M <- matMedian[[genus]]
  dimnames(M) <- list(distn, distn)
  p_mat <- reshape2::melt(M) %>%
    ggplot(aes(Var1, Var2, fill = value)) + geom_tile() +
    scale_fill_gradient2(low = "#49525E", mid = "white", high = "#AE123A",
                         midpoint = 0, na.value = "transparent") +
    labs(x = NULL, y = NULL) + theme_minimal() +
    theme(axis.text.x = element_text(angle = 75, hjust = 1, size = 6),
          axis.text.y = element_text(size = 6)) +
    ggtitle(paste0("Median P matrix (trace = ", round(sum(diag(M)), 3), ")"))

  ## Loadings of that matrix
  ecc <- 100 * prcomp(M)$sdev[1]^2 / sum(prcomp(M)$sdev^2)
  p_pcs <- as.data.frame(prcomp(M)$rotation) %>%
    dplyr::mutate(trait = factor(distn, levels = distn)) %>%
    reshape2::melt(id.vars = "trait") %>%
    ggplot(aes(trait, variable, fill = value)) + geom_tile() +
    scale_fill_gradient2(low = "#005AB5", mid = "white", high = "#DC3220",
                         midpoint = 0, na.value = "transparent") +
    labs(x = NULL, y = NULL) + theme_minimal() +
    theme(axis.text.x = element_text(angle = 75, hjust = 1, size = 6),
          axis.text.y = element_text(size = 6)) +
    ggtitle(paste0("PCA loadings (eccentricity = ", round(ecc, 2), "%)"))

  ## Trait distributions by sex
  p_violin <- data.frame(isub, tsub, check.names = FALSE) %>%
    reshape2::melt(measure.vars = distn) %>%
    ggplot(aes(SEX, value, fill = SEX)) +
    geom_violin(colour = "#e9ecef", alpha = 0.5, trim = TRUE, scale = "area") +
    geom_beeswarm(shape = 21, colour = "gray", size = 1.5, cex = 2.5) +
    scale_fill_manual(values = sex_cols) +
    facet_wrap(~variable, ncol = 8, scales = "free") +
    scale_y_continuous(expand = expansion(mult = 0.5)) +
    labs(y = "trait value (mm)", fill = NULL) +
    theme_bw() + ggtitle("Distribution of cranial trait values by sex")

  print(((p_mat | p_pcs | p_pca) / p_violin) +
          plot_layout(heights = c(1, 2)) +
          plot_annotation(
            title = genus,
            subtitle = paste0("N = ", nrow(tsub), " specimens; ",
                              dplyr::n_distinct(isub$GSP), " species"),
            theme = theme(plot.title = element_text(size = 20, face = "bold.italic"),
                          plot.subtitle = element_text(size = 15))))
}
invisible(dev.off())
message("  [figure] ", outfile)
message("== 23_dataset_s2: done ==")
