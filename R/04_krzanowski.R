## =============================================================================
## 04_krzanowski.R -- Krzanowski shared subspace comparison
##
## Tests the null hypothesis that all 57 P-matrices share a common structure, by
## comparing the eigenvalues of the shared subspace matrix H against an envelope
## built from randomised data (Aguirre et al. 2014; evolqg::KrzSubspace).
##
## Produces: krzList  -> Fig. 2A (mean-scaled covariances, all primates)
##                       Fig. S2 (correlations, all primates)
##                       within-clade versions for the supplement
##
## Source of MatrixComp/1_MatrixComp.R (Krz section).
## WARNING: the slowest stage in the pipeline. PI$krzreps = 1000 randomisations
## per comparison; run it on a machine with many cores.
## =============================================================================

message("== 04_krzanowski: shared subspace comparison ==")

krz_one <- function(models, scale) {
  KrzSubspaceBootstrap(models, rep = PI$krzreps, MCMCsamples = PI$samples,
                       parallel = TRUE, scale = scale)
}

## Full analysis: PI$krzreps = 1000 randomised data sets x PI$samples = 100
## posterior draws per genus, for each of the 10 comparisons below (all primates
## and the four clades, covariance and correlation). Reduced runs are cached
## under their own name so they cannot replace the full result.
krz_full  <- PI$krzreps >= 1000
krz_cache <- if (krz_full) "krzList" else paste0("krzList_reps", PI$krzreps)
if (!krz_full) message("  NOTE: reduced Krzanowski run (", PI$krzreps,
                       " replicates) -- for checking only, not the published analysis")

krzList <- pi_cache(krz_cache, {
  set.seed(PI$seed + 10)
  out <- list()

  ## All primates ------------------------------------------------------------
  out$all$mean_s <- krz_one(lmods, "mean")   # Fig. 2A
  out$all$cor    <- krz_one(lmods, "cor")    # Fig. S2

  ## Within each major clade -------------------------------------------------
  for (cl in PI$clade_levels) {
    sub <- gen[clade == cl]
    if (length(sub) < 3) next
    out[[cl]]$mean_s <- krz_one(lmods[gen %in% sub], "mean")
    out[[cl]]$cor    <- krz_one(lmods[gen %in% sub], "cor")
  }
  out
})

## Every comparison must carry PI$krzreps x PI$samples null draws.
stopifnot(all(vapply(unlist(krzList, recursive = FALSE),
                     function(z) nrow(z$random) == PI$krzreps * PI$samples,
                     logical(1))))

## rho_{o<r}: proportion of observed H eigenvalues falling below the lower bound
## of the null envelope. Low values => the matrices share both orientation and
## the amount of variance in each direction.
krz_rho <- function(x, n_traits = k) {
  dims <- ncol(x$observed)
  lo   <- apply(x$random, 2, quantile, probs = 0.025 / (dims * 2))
  mean(vapply(seq_len(n_traits), function(i) mean(x$observed[, i] < lo[i]), numeric(1)))
}

krz_rho_table <- data.frame(
  group  = rep(names(krzList), each = 2),
  matrix = rep(c("covariance (mean-scaled)", "correlation"), length(krzList)),
  rho    = unlist(lapply(krzList, function(z) c(krz_rho(z$mean_s), krz_rho(z$cor)))),
  row.names = NULL
)
print(krz_rho_table)

message("== 04_krzanowski: done ==")
