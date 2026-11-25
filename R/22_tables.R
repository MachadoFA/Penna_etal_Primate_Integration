## =============================================================================
## 22_tables.R -- Table 1 and Supplementary Tables S1, S3, S4, S5
##
## (Table S2, the landmark definitions, is descriptive and has no code.)
## Every table is written to output/tables as both .csv and .tex.
##
## Source of MatrixComp/8_Summaries.R and 8_Plots.R (table sections).
## =============================================================================

message("== 22_tables ==")

fmt <- function(m, s, d = 3) paste0(format(round(m, d), nsmall = d), " +/- ",
                                    format(round(s, d), nsmall = d))

## =============================================================================
## Table 1 -- conserved evolutionary properties, by clade
## =============================================================================
rs_row <- dplyr::bind_rows(
  data.frame(CLADE = "Primates", rs_mean = rs_summary$mean, rs_sd = rs_summary$sd),
  data.frame(CLADE = rs_clade_summary$CLADE,
             rs_mean = rs_clade_summary$mean, rs_sd = rs_clade_summary$sd))

table1 <- matstats_summary %>%
  dplyr::left_join(rs_row, by = "CLADE") %>%
  dplyr::transmute(
    Clade                  = CLADE,
    `matrix similarity (RS)` = fmt(rs_mean, rs_sd),
    `evolvability (log10)`   = fmt(evolvability, evolvability_sd),
    autonomy                 = fmt(autonomy, autonomy_sd),
    integration              = fmt(integration_mean, integration_sd),
    `number of matrices`     = n_matrices)

print(table1)
pi_table(table1, "Table_1_evolutionary_properties",
         caption = paste("Primates show conserved evolutionary properties.",
                         "Median and standard deviation of matrix similarity",
                         "(Random Skewers) and three evolutionary potential",
                         "metrics, for the whole Order and by major clade."))

## =============================================================================
## Table S1 -- sample sizes
## =============================================================================
tableS1 <- info %>%
  dplyr::group_by(GEN, CLADE) %>%
  dplyr::summarise(n_species  = dplyr::n_distinct(SPE),
                   n_specimens = dplyr::n_distinct(ID),
                   .groups = "drop") %>%
  dplyr::mutate(avg_specimens_per_species = round(n_specimens / n_species, 2)) %>%
  dplyr::arrange(CLADE, factor(GEN, levels = rev(tree_Gen$tip.label))) %>%
  dplyr::rename(Genus = GEN, Clade = CLADE)

pi_table(tableS1, "Table_S1_sample_size",
         caption = paste("Sample size for each primate genus. Only genera with",
                         "sample sizes larger than", PI$min_n, "were used to",
                         "estimate phenotypic matrices; all species data were",
                         "used to estimate selection gradients."), digits = 2)

## =============================================================================
## Table S3 -- traits and their module assignments
## =============================================================================
tableS3 <- modules %>%
  dplyr::group_by(trait, developmental) %>%
  dplyr::summarise(functional = paste(sort(unique(functional)), collapse = ", "),
                   .groups = "drop") %>%
  dplyr::arrange(factor(trait, levels = distn)) %>%
  dplyr::transmute(Trait = trait, `Functional region` = functional,
                   `Developmental group` = developmental)

pi_table(tableS3, "Table_S3_traits_modules",
         caption = paste("List of distances used between pairs of landmarks",
                         "(traits), and their assignment to the functional and",
                         "developmental modular hypotheses."))

## =============================================================================
## Table S4 -- first five principal components of Pw
## =============================================================================
tableS4 <- rbind(
  setRowNames(eigenP$vectors[, 1:5], distn),
  `Proportion of Variance`  = eigenP$values[1:5] / sum(eigenP$values),
  `Cumulative Proportion`   = cumsum(eigenP$values[1:5]) / sum(eigenP$values))
colnames(tableS4) <- 1:5

pi_table(tableS4, "Table_S4_Pw_loadings",
         caption = paste("First 5 principal component loadings for the pooled",
                         "within-group covariance matrix (Pw)."))

## The equivalent for the full-sample PCA (reported in the text).
pi_table(rbind(setRowNames(pca$rotation[, 1:5], distn),
               summary(pca)$importance[-1, 1:5]),
         "Table_S4b_full_sample_PCA",
         caption = "First 5 principal component loadings for the full sample.")

## =============================================================================
## Table S5 -- how much is lost by projecting onto the common basis
## =============================================================================
## Self-similarity  : PCA similarity between each genus point estimate and its
##                    own posterior draws (an internal noise floor).
## Similarity       : similarity between the original matrix and its projection
##                    onto the first PI$dims eigenvectors of Pw.
## Similarity (adj.): the latter divided by the former.
tableS5 <- pi_cache("tableS5", {
  V <- eigenP$vectors[, seq_len(PI$dims)]
  out <- foreach(i = seq_along(matrices), .combine = "rbind") %do% {
    self <- PCAsimilarity(matrices[[i]]$Ps, matrices[[i]]$P) %>%
      dplyr::pull(PCAsimilarity) %>% quantile(c(0.025, 0.5, 0.975))
    proj <- foreach(j = seq_len(PI$samples), .combine = "c") %do% {
      x     <- matrices[[i]]$Ps[j, , ]
      x_rot <- V %*% (t(V) %*% x %*% V) %*% t(V)
      PCAsimilarity(matrices[[i]]$P, x_rot)
    } %>% quantile(c(0.025, 0.5, 0.975))
    data.frame(Genus = gen[i], selfSim = self[2],
               reduced = proj[2], reduced.min = proj[1], reduced.max = proj[3])
  }
  rownames(out) <- NULL
  out
})

tableS5_fmt <- tableS5 %>%
  dplyr::mutate(reduced.adj     = pmin(reduced / selfSim, 1),
                reduced.min.adj = pmin(reduced.min / selfSim, 1),
                reduced.max.adj = pmin(reduced.max / selfSim, 1)) %>%
  dplyr::transmute(
    Genus = Genus,
    `Self-similarity` = format(round(selfSim, 3), nsmall = 3),
    Similarity = sprintf("%.3f(%.3f-%.3f)", reduced, reduced.min, reduced.max),
    `Similarity (adjusted)` = sprintf("%.3f(%.3f-%.3f)",
                                      reduced.adj, reduced.min.adj, reduced.max.adj))

pi_table(tableS5_fmt, "Table_S5_projection_similarity",
         caption = paste("Comparison between matrices and their projections onto",
                         "the first", PI$dims, "axes of the global pooled",
                         "within-group P matrix."))

## =============================================================================
## Supporting numbers quoted in the text
## =============================================================================
pi_table(rbind(`Proportion of Variance` = ETD$values[1:6] / sum(ETD$values),
               `Cumulative Proportion`  = cumsum(ETD$values[1:6]) / sum(ETD$values)) %>%
           setColNames(paste0("ET", 1:6)),
         "Table_ETD_variance",
         caption = "Proportion of variance explained by the first six eigentensors.")

pi_table(krz_rho_table, "Table_Krzanowski_rho",
         caption = "Proportion of observed shared-subspace eigenvalues falling below the null envelope.")

pi_table(as.data.frame(rs_by_comparison), "Table_RS_within_between",
         caption = "Random Skewers similarity within and between major clades.")

message("== 22_tables: done ==")
