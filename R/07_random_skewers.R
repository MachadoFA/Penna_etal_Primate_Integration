## =============================================================================
## 07_random_skewers.R -- pairwise matrix similarity
##
## Random Skewers: two matrices are compared by the correlation between the
## evolutionary responses they produce when subjected to the same random
## selection gradients. 57 * 56 / 2 = 1596 pairwise comparisons.
##
## Similarities are corrected by matrix repeatability, estimated as the median
## Random Skewers correlation between each genus point estimate and its own
## posterior draws.
##
## Produces: rs_rep    repeatability of every genus matrix
##           RSmat     evolqg RandomSkewers object
##           RS_adj    symmetric matrix of repeatability-corrected similarities
##           rs_long   tidy pairwise table with clade labels
##           rs_summary / rs_clade_summary -> Table 1, Fig. S4
##
## Source of MatrixComp/5_matrixStats.R and 15_Gmatrix.R (RS sections).
## =============================================================================

message("== 07_random_skewers: pairwise matrix similarity ==")

## ---- repeatability -----------------------------------------------------------
rs_rep <- pi_cache("rs_rep", {
  set.seed(PI$seed + 30)
  vapply(matrices, function(M) {
    median(vapply(seq_len(dim(M$Ps)[1]),
                  function(j) RandomSkewers(M$P, M$Ps[j, , ])[1], numeric(1)))
  }, numeric(1))
})

## ---- pairwise comparison ------------------------------------------------------
## Genera are ordered phylogenetically so the heat map (Fig. S4A) reads along
## the tree. evolqg returns raw correlations below the diagonal, repeatability-
## corrected ones above, and the repeatabilities on the diagonal.
RSmat <- pi_cache("RSmat", {
  set.seed(PI$seed + 31)
  RandomSkewers(matMedian[gen_phylo],
                repeat.vector = as.vector(rs_rep[gen_phylo]),
                num.vectors   = PI$n_skew)
})

## Symmetric matrix of corrected similarities (upper triangle mirrored down).
RS_adj <- RSmat$correlations
RS_adj[lower.tri(RS_adj)] <- t(RS_adj)[lower.tri(RS_adj)]
diag(RS_adj) <- NA
RS_adj[RS_adj > 1] <- 1                       # numerical overshoot of the correction

## ---- tidy pairwise table ------------------------------------------------------
clade_of <- setNames(as.character(clade), gen)

rs_long <- reshape2::melt(RS_adj, varnames = c("GEN_1", "GEN_2"),
                          value.name = "RS", na.rm = TRUE) %>%
  dplyr::mutate(GEN_1 = as.character(GEN_1), GEN_2 = as.character(GEN_2)) %>%
  dplyr::filter(match(GEN_1, gen_phylo) < match(GEN_2, gen_phylo)) %>%   # one row per pair
  dplyr::mutate(CLADE_1 = clade_of[GEN_1],
                CLADE_2 = clade_of[GEN_2],
                comparison = ifelse(CLADE_1 == CLADE_2, "within clade", "between clades"),
                clade_label = ifelse(CLADE_1 == CLADE_2, CLADE_1, "between clades"))

## ---- summaries reported in the text and in Table 1 ---------------------------
rs_summary <- rs_long %>%
  dplyr::summarise(n = dplyr::n(), mean = mean(RS), sd = sd(RS),
                   median = median(RS), min = min(RS), max = max(RS))

rs_clade_summary <- rs_long %>%
  dplyr::filter(comparison == "within clade") %>%
  dplyr::group_by(CLADE_1) %>%
  dplyr::summarise(n = dplyr::n(), mean = mean(RS), sd = sd(RS),
                   median = median(RS), .groups = "drop") %>%
  dplyr::rename(CLADE = CLADE_1)

rs_by_comparison <- rs_long %>%
  dplyr::group_by(comparison) %>%
  dplyr::summarise(n = dplyr::n(), min = min(RS), median = median(RS),
                   max = max(RS), sd = sd(RS), .groups = "drop")

message("  median RS across all pairs: ", round(rs_summary$median, 3),
        "; ", round(100 * mean(rs_long$RS < 0.7), 2), "% of pairs below 0.7")

## ---- similarity against phylogenetic divergence (Fig. S4C) -------------------
## Divided by two because the tree is ultrametric: cophenetic distance is twice
## the time back to the common ancestor.
phy_dist <- cophenetic(keep.tip(tree_Gen, gen)) / 2

rs_phylo <- rs_long %>%
  dplyr::mutate(divergence = phy_dist[cbind(GEN_1, GEN_2)])

set.seed(PI$seed + 32)                       # permutation p-value
rs_mantel <- vegan::mantel(as.dist(1 - RS_adj[gen, gen]),
                           as.dist(phy_dist[gen, gen]),
                           method = "spearman", permutations = 9999)
rs_pearson <- cor.test(rs_phylo$RS, rs_phylo$divergence)

message("  Mantel r (1-RS vs divergence) = ", round(rs_mantel$statistic, 3),
        "; Pearson r = ", round(rs_pearson$estimate, 3))

message("== 07_random_skewers: done ==")
