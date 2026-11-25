## =============================================================================
## 08_matrix_stats.R -- evolutionary potential of each P-matrix
##
## Three statistics, computed on every posterior draw of every genus matrix
## (57 genera x 100 draws):
##   evolvability  mean projection of P onto random unit selection gradients,
##                 i.e. the additive variance available to selection on average
##   autonomy      mean ratio of conditional to unconditional evolvability,
##                 i.e. how independently a trait can respond
##   integration   scaled variance of the eigenvalues of P; higher values mean
##                 variance is concentrated in fewer directions
##   pc1.percent   share of variance on the first eigenvector
##
## Produces: matStats            -> Table 1, Fig. S8A
##           eigen_props         -> Fig. S5
##           int_pc1_cor         correlation reported in the Fig. S5 caption
##
## Source of MatrixComp/5_matrixStats.R and 8_Plots.R (matrix statistics).
## =============================================================================

message("== 08_matrix_stats: evolvability, autonomy, integration ==")

matStats <- pi_cache("matStats", {
  set.seed(PI$seed + 40)
  out <- foreach(i = seq_along(matrices), .combine = "rbind") %:%
    foreach(j = seq_len(PI$samples), .combine = "rbind") %dopar% {
      n <- lmods[[i]]$df.residual + 1                # sample size behind the matrix
      M <- matrices[[i]]$Ps[j, , ]
      data.frame(sample      = j,
                 n           = n,
                 evol        = mean(Evolvability(M)),
                 auto        = mean(Autonomy(M)),
                 integration = CalcEigenVar(M, sd = TRUE, sample = n),
                 pc1.percent = mean(Pc1Percent(M)))
    }
  data.frame(GEN, CLADE, out)
})

## ---- eigenvalue spectra (Fig. S5) -------------------------------------------
## Proportion of variance on each of the first 15 eigenvectors, per draw.
eigen_props <- pi_cache("eigen_props", {
  out <- foreach(i = seq_along(matrices), .combine = "rbind") %:%
    foreach(j = seq_len(PI$samples), .combine = "rbind") %dopar% {
      ev <- eigen(matrices[[i]]$Ps[j, , ], symmetric = TRUE)$values
      ev[1:15] / sum(ev)
    }
  out <- as.data.frame(out)
  names(out) <- as.character(1:15)
  data.frame(GEN, CLADE, sample = rep(seq_len(PI$samples), length(gen)), out,
             check.names = FALSE)
})

## Integration is expected to track the share of variance on PC1; the paper
## reports r = 0.961 across genus means.
int_pc1_cor <- {
  a <- matStats %>% dplyr::group_by(GEN) %>%
    dplyr::summarise(integration = mean(integration), pc1 = mean(pc1.percent),
                     .groups = "drop")
  cor.test(a$pc1, a$integration)
}
message("  integration vs PC1 percent: r = ", round(int_pc1_cor$estimate, 3),
        " (r2 = ", round(int_pc1_cor$estimate^2, 3), ")")

## ---- summaries for Table 1 ---------------------------------------------------
matstats_clade <- matStats %>%
  dplyr::mutate(CLADE = as.character(CLADE)) %>%
  dplyr::group_by(CLADE) %>%
  dplyr::summarise(evolvability = mean(log10(evol)), evolvability_sd = sd(log10(evol)),
                   autonomy     = mean(auto),        autonomy_sd     = sd(auto),
                   integration_mean = mean(integration), integration_sd = sd(integration),
                   n_matrices = dplyr::n_distinct(GEN), .groups = "drop")

matstats_all <- matStats %>%
  dplyr::summarise(CLADE = "Primates",
                   evolvability = mean(log10(evol)), evolvability_sd = sd(log10(evol)),
                   autonomy     = mean(auto),        autonomy_sd     = sd(auto),
                   integration_mean = mean(integration), integration_sd = sd(integration),
                   n_matrices = dplyr::n_distinct(GEN))

matstats_summary <- dplyr::bind_rows(matstats_all, matstats_clade)

message("== 08_matrix_stats: done ==")
