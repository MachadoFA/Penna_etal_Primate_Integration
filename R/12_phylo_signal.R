## =============================================================================
## 12_phylo_signal.R -- phylogenetic signal in the matrix statistics
##
## Blomberg's K for evolvability, autonomy, integration and PC1 percent,
## computed once per posterior draw (100 values per statistic), against a null
## obtained by permuting the tip labels. Reported as the mean proportion of
## permuted values below the observed one and as the overlap between the two
## densities.
##
## Produces: phyloSigMatStats, phyloSigMatStats.null, phylosig_summary -> Fig. S8B
##
## Source of MatrixComp/PhyloSig_matstats.R (rewritten without ggpubr/caper).
## =============================================================================

message("== 12_phylo_signal: Blomberg's K on the matrix statistics ==")

tree_stats <- drop.tip(tree_Gen, setdiff(tree_Gen$tip.label, gen))
stat_vars  <- c("evol", "auto", "integration", "pc1.percent")

blomberg_K <- function(tree, dat) {
  ldply(stat_vars, function(v) {
    trait <- setNames(dat[[v]], as.character(dat$GEN))
    tr    <- drop.tip(tree, setdiff(tree$tip.label, names(trait)))
    trait <- trait[tr$tip.label]
    K <- tryCatch(phytools::phylosig(tr, trait, method = "K", test = FALSE),
                  error = function(e) NA_real_)
    data.frame(statistic = v, K = as.numeric(K))
  })
}

## The i-th posterior draw of every genus, kept together.
draws <- llply(seq_len(PI$samples), function(i)
  matStats %>% dplyr::filter(sample == i) %>%
    dplyr::select(GEN, dplyr::all_of(stat_vars)) %>%
    dplyr::mutate(GEN = factor(GEN, levels = tree_stats$tip.label)) %>%
    dplyr::arrange(GEN))

phylosig_all <- pi_cache("phylo_signal", {
  set.seed(PI$seed + 70)
  obs  <- ldply(draws, function(d) blomberg_K(tree_stats, d))
  null <- ldply(draws, function(d)
    blomberg_K(tree_stats, dplyr::mutate(d, GEN = sample(GEN))))
  obs$dataset  <- "Observed"
  null$dataset <- "Permutation"
  dplyr::bind_rows(obs, null)
})

phyloSigMatStats      <- dplyr::filter(phylosig_all, dataset == "Observed")
phyloSigMatStats.null <- dplyr::filter(phylosig_all, dataset == "Permutation")

## Summary annotations printed on Fig. S8B.
phylosig_summary <- ldply(stat_vars, function(v) {
  o <- phyloSigMatStats$K[phyloSigMatStats$statistic == v]
  p <- phyloSigMatStats.null$K[phyloSigMatStats.null$statistic == v]
  ov <- overlapping::overlap(list(Obs = o, Per = p), type = "2")$OV
  data.frame(statistic = v,
             mean_P_lt_O = mean(vapply(o, function(x) mean(p < x), numeric(1))),
             overlap     = as.numeric(ov),
             K_observed  = median(o), K_permuted = median(p))
})
print(phylosig_summary)

message("== 12_phylo_signal: done ==")
