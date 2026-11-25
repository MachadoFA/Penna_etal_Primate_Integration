## =============================================================================
## 10_selection.R -- reconstructed selection gradients (Omega)
##
## Under Lande's equation dz = G beta, the selection gradient behind an observed
## evolutionary change is beta = G^-1 dz. dz is not observable along extinct
## branches, so it is approximated by phylogenetic independent contrasts
## reconstructed with stochastic character mapping (Brownian bridges), which
## carries phylogenetic, rate and sampling uncertainty (SI eqs S1-S3).
##
## Omega = beta' beta / (n - 1) summarises the distribution of selection
## gradients; its eigenanalysis gives the main directions of past selection.
##
## Produces: means.r, SE, VE, fitBM        model fits on 100 species trees
##           pic.d                          reconstructed contrasts
##           betas, betasm, O, Om, eigenO   selection gradients and Omega
##           reigenO, null_O, Or37, O37     isotropic null   -> Fig. 4A, Fig. S9
##           D2, chi2_cutoff                centrality test  -> Fig. S9
##
## Source of MatrixComp/3_PCMfit.R and 4_evolQG.R (selection sections).
## WARNING: PCMFit over 100 trees is the second slowest stage; it is cached.
## =============================================================================

message("== 10_selection: reconstructing selection gradients ==")

source(file.path(PI$aux, "DefineParameterLimits_GLOBAL.R"), local = FALSE)
options(PCMBase.Threshold.EV = 1e-8)

## ---- species means in the eigenbasis of Pw -----------------------------------
## NOTE: the original call was `as.matrix(scale(means[,-1]), scale = FALSE)`.
## The `scale` argument lands on as.matrix(), not on scale(), so the columns are
## centred *and* standardised before projection. Reproduced as written, because
## every downstream quantity (rates, contrasts, betas) was estimated this way.
means <- data.frame(GSP = info$GSP, log_traits) %>%
  dplyr::group_by(GSP) %>%
  dplyr::summarise(dplyr::across(dplyr::everything(), mean), .groups = "drop")

means.r <- as.matrix(scale(means[, -1])) %*% eigenP$vectors[, seq_len(k)]
rownames(means.r) <- means$GSP

## Sampling error of each species mean, in the same basis.
SE <- data.frame(GSP = info$GSP, log_traits %*% eigenP$vectors[, seq_len(k)]) %>%
  dplyr::group_by(GSP) %>%
  dplyr::summarise(dplyr::across(dplyr::everything(), sd), .groups = "drop")
SE[, -1] <- SE[, -1] / sqrt(as.vector(table(info$GSP)))
SE <- as.matrix(SE[, -1])
na_rows <- is.na(SE[, 1])                       # single-specimen species
SE[na_rows, ] <- matrix(colMeans(SE, na.rm = TRUE), sum(na_rows), ncol(SE), byrow = TRUE)
rownames(SE) <- means$GSP

## ---- species trees pruned to the sampled species ------------------------------
trees_sp <- llply(trees_Sp, function(tr)
  drop.tip(tr, setdiff(tr$tip.label, means$GSP)))
tips    <- trees_sp[[1]]$tip.label
SE      <- SE[tips, ]
means.r <- means.r[tips, ]

## ---- evolutionary model -------------------------------------------------------
## Starting values are the average per-trait rates from ordinary PICs. Only
## diagonal (trait-rate) models are fitted: the SI reports that the full BM, the
## trait-rate BM and an OU model gave nearly identical rates, so the simplest is
## used. Set PI$fit_OU <- TRUE to refit the OU comparison.
D_x <- llply(trees_sp, function(tre) {
  ps <- apply(means.r, 2, pic, phy = tre)
  diag(sqrt(diag(crossprod(ps) / Nnode(tre))))
}) %>% abind(along = 3) %>% apply(1:2, mean)

modelNames <- setNames(PCMDefaultModelTypes()[c(1, 3)], c("BM_d", "OU_d"))
models <- llply(modelNames, PCM, k = k, modelTypes = modelNames,
                params = list(X0 = colMeans(means.r),
                              Sigma_x = abind(D_x, along = 3)))

fitBM <- pi_cache("fitBM", {
  llply(trees_sp, function(tre)
    PCMFit(model = models$BM_d, tree = tre, X = t(means.r),
           metaI = PCMBaseCpp::PCMInfoCpp, SE = t(SE)), .parallel = TRUE)
})

if (isTRUE(PI$fit_OU)) {
  fitOU <- pi_cache("fitOU", {
    llply(trees_sp, function(tre)
      PCMFit(model = models$OU_d, tree = tre, X = t(means.r),
             metaI = PCMBaseCpp::PCMInfoCpp, SE = t(SE)), .parallel = TRUE)
  })
}

## ---- intraspecific (measurement) error -----------------------------------------
## NOTE: the original lookup tested species names against `matrices_f`, which is
## indexed by genus, so no species ever matched and all of them received the
## unscaled pooled within-group matrix -- the conservative maximum-error
## assumption described in the SI. Kept as the default; set
## PI$species_VE_from_genus <- TRUE for the genus-specific version.
VE <- llply(unique(info$GSP), function(sp) {
  gname <- sub("_.*$", "", sp)
  m <- if (isTRUE(PI$species_VE_from_genus) && gname %in% names(matrices_f)) {
    as.matrix(matrices_f[[gname]]$P)
  } else as.matrix(meanP)
  dimnames(m) <- list(paste0("trait", seq_len(ncol(m))), paste0("trait", seq_len(ncol(m))))
  projectOnto(as.matrix(forceSymmetric(m)), meanP)
})
names(VE) <- unique(info$GSP)

## ---- reconstructed contrasts ---------------------------------------------------
## One continuous stochastic map per tree, using that tree's estimated rate
## matrix and the species-level measurement error, then Felsenstein contrasts on
## the reconstructed node values.
pic.d <- pi_cache("pic_d", {
  set.seed(PI$seed + 50)
  foreach(i = seq_along(trees_sp)) %dopar% {
    D <- RetrieveBestModel(fitBM[[i]])$Sigma_x[, , 1]^2
    colnames(means.r) <- colnames(D)
    cSimMaps <- make.contsimmap(trees_sp[[i]], means.r, nsims = 1, res = 1,
                                Xsig2 = D, Ysig2 = VE)
    get.contr(get.nodes(cSimMaps, internal.only = FALSE), trees_sp[[i]])[, , 1]
  }
})

## ---- selection gradients and Omega ----------------------------------------------
## G is built from each posterior Pw by rescaling trait variances with
## heritabilities drawn uniformly on PI$h2_range while keeping the correlation
## structure (Cheverud's conjecture), then projected onto the leading
## PI$sel_dims eigenvectors of Pw.
Vs <- eigenP$vectors[, seq_len(PI$sel_dims)]

build_G <- function(i) {
  P  <- mPbay$Ps[i, , ]
  C  <- cov2cor(P)
  sd <- sqrt(diag(P) * runif(ncol(P), PI$h2_range[1], PI$h2_range[2]))
  t(Vs) %*% (diag(sd) %*% C %*% diag(sd)) %*% Vs
}

sel <- pi_cache("selection_gradients", {
  set.seed(PI$seed + 51)
  betas <- foreach(i = seq_along(pic.d)) %do% {
    pic.d[[i]][, seq_len(PI$sel_dims)] %*% solve(build_G(i))
  }
  ## The seed is reset so that Omega and the betas are built from the *same*
  ## draw of G for each posterior sample. In MatrixComp the two loops ran in
  ## sequence without resetting, so they used different heritability draws;
  ## since both quantities are summarised as medians over 100 draws the
  ## difference is immaterial, and sharing G is the intended behaviour.
  set.seed(PI$seed + 51)
  O <- foreach(i = seq_along(pic.d)) %do% {
    G     <- build_G(i)
    ## NOTE: the divisor here is ncol(pic.d[[i]]) = 37 (all traits), whereas the
    ## isotropic null below divides by the number of branches. This constant
    ## offset was present in the published run and is left untouched.
    Sigma <- crossprod(pic.d[[i]][, seq_len(PI$sel_dims)]) / ncol(pic.d[[i]])
    solve(G) %*% Sigma %*% solve(G)
  }
  list(betas = betas, O = O)
})
betas <- sel$betas
O     <- sel$O

betasm <- betas %>% abind(along = 3) %>% apply(1:2, median)
Om     <- O     %>% abind(along = 3) %>% apply(1:2, median)
eigenO <- eigen(Om)

## ---- isotropic-selection null (Fig. S9) -------------------------------------------
## Selection gradients drawn from a spherical multivariate normal, converted to
## responses with Pw, then re-estimated through exactly the same pipeline so the
## null carries the same estimation uncertainty.
null_O <- pi_cache("null_O", {
  set.seed(PI$seed + 52)
  mP <- t(Vs) %*% meanP %*% Vs
  foreach(i = seq_len(PI$n_null)) %dopar% {
    betasr <- rmvnorm(nrow(betasm), sigma = mean(diag(Om)) * diag(ncol(betasm)))
    dzs    <- betasr %*% mP
    Pr     <- BayesianCalculateMatrix(lm(rmvnorm(9000, sigma = mP) ~ 1), samples = 2)
    betasr <- dzs %*% solve(Pr$Ps[1, , ])
    t(betasr) %*% betasr / nrow(betasr)
  }
})
reigenO <- laply(null_O, function(Or) eigen(Or)$values)

## Omega and its null pushed back into the 37-trait space (used for the
## modularity test on Omega, Fig. 4C).
O37  <- lapply(O,      function(x) Vs %*% x %*% t(Vs))
Or37 <- lapply(null_O, function(x) Vs %*% x %*% t(Vs))
Om37 <- Vs %*% Om %*% t(Vs)

## ---- is the cloud of selection gradients centred on zero? (Fig. S9) ---------------
post_means <- t(sapply(betas, colMeans))
post_covs  <- lapply(betas, cov)
D2 <- vapply(seq_along(betas), function(i)
  mahalanobis(post_means[i, ], rep(0, PI$sel_dims), post_covs[[i]]), numeric(1))
chi2_cutoff <- qchisq(0.95, df = PI$sel_dims)
prob_non_centered <- mean(D2 > chi2_cutoff)
message("  P(zero outside the 95% credible region of beta) = ", round(prob_non_centered, 3))

message("== 10_selection: done ==")
