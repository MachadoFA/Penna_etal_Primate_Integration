## =============================================================================
## 06_dtt.R -- disparity through time in covariance structure
##
## Applies Harmon et al.'s DTT to the eigentensor scores of the posterior
## P-matrices: how is disparity in *trait covariance* partitioned between and
## within clades through the primate radiation?
##
## Each of the 100 posterior matrix samples is paired with one of the 100
## posterior trees, so phylogenetic and estimation uncertainty are propagated
## together. The null envelope is the 95% interval of the Brownian-motion
## simulations, interpolated onto a common time grid.
##
## Produces: dtt.post (observed curves), dtt.null (BM envelope) -> Fig. 2C
##
## Source of MatrixComp/2_pcmMatrix.R (DTT section).
## =============================================================================

message("== 06_dtt: disparity through time ==")

dtt.s <- pi_cache("dtt", {
  set.seed(PI$seed + 20)
  foreach(i = seq_along(trees_Gen)) %do% {
    I <- (0:(length(gen) - 1) * PI$samples) + i        # i-th draw of every genus
    means.s <- data.frame(gen, ETDproj[I, -1])
    td <- make.treedata(trees_Gen[[i]], means.s)
    td$dat <- as.data.frame(td$dat)
    rownames(td$dat) <- td$phy$tip.label
    geiger::dtt(td$phy, td$dat, nsim = 1, plot = FALSE)
  }
})

## Observed curves, one per posterior sample.
dtt.post <- ldply(seq_along(dtt.s), function(i)
  data.frame(sample = i, times = dtt.s[[i]]$times, dtt = dtt.s[[i]]$dtt))

## Brownian-motion expectation: interpolate every simulation onto a regular grid
## of relative tree heights and take the 2.5 / 97.5 quantiles across samples.
dtt.null <- ldply(seq_along(dtt.s), function(i) {
  t   <- seq_len(99) / 100
  int <- approx(dtt.s[[i]]$times, dtt.s[[i]]$sim, xout = t)
  na.omit(data.frame(sample = i, times = int$x, dtt = int$y))
}) %>%
  dplyr::group_by(times) %>%
  dplyr::summarise(max = quantile(dtt, 0.975), min = quantile(dtt, 0.025),
                   .groups = "drop")

## Interpretation used in Fig. 2C: curves inside the envelope are consistent
## with Brownian motion, above it with stasis, below it with a radiation.
message("== 06_dtt: done ==")
