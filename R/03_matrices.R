## =============================================================================
## 03_matrices.R -- Bayesian phenotypic covariance matrices
##
## Estimates one posterior distribution of P-matrices per genus, the pooled
## within-group matrix Pw, and the projections of every matrix onto a common
## basis (the leading eigenvectors of Pw).
##
## Produces: lmods_f, lmods, matrices_f, matrices, matMedian, matPosterior,
##           mPbay, meanP, eigenP, meanP.cor, eigenP.cor,
##           matMedian.rot, matPosterior.rot, matMedian.cor.rot,
##           matPosterior.cor.rot
##
## Source of MatrixComp/1_MatrixComp.R (matrix section).
## =============================================================================

message("== 03_matrices: Bayesian P-matrices ==")

## ---- within-genus linear models ---------------------------------------------
## The residual structure of these models is the within-genus phenotypic
## covariance. Prosimians are modelled on species alone (limited dimorphism,
## incomplete sex records); every other genus on species * sex.
## R/02_base.R has already put the fitted models in memory, straight out of
## data/PrimateIntegration_base.RData, so the block below is skipped. It is kept
## so that the stage still stands on its own if lmods_f is ever absent -- it
## refits the models from `traits` and `info`, which the base file also carries.
if (!exists("lmods_f", inherits = TRUE)) {
lmods_f <- pi_cache("lmods_f", {
  out <- foreach(i = gen_f) %do% {
    I <- info$GEN == i
    if (all(info$MAJOR[I] == "Prosimian")) {
      if (length(unique(info$GSP[I])) > 1) lm(traits[I, ] ~ info$GSP[I])
      else                                 lm(traits[I, ] ~ 1)
    } else {
      if (length(unique(info$GSP[I])) > 1) lm(traits[I, ] ~ info$GSP[I] * info$SEX[I])
      else                                 lm(traits[I, ] ~ 1)
    }
  }
  names(out) <- gen_f
  out
})
}
lmods <- lmods_f[gen]

## ---- posterior distribution of mean-scaled P-matrices ------------------------
## evolqg::BayesianCalculateMatrix applies a weakly informative regularised
## Wishart prior (diagonal prior covariance from the model, k + 1 df), giving a
## shrinkage estimator of P. Each matrix is then mean-scaled by the outer
## product of the trait means, so that comparisons are independent of absolute
## trait size.
matrices_f <- pi_cache("matrices_f", {
  set.seed(PI$seed)
  out <- foreach(i = gen_f) %do% {
    lma <- lmods_f[[i]]
    bay <- BayesianCalculateMatrix(lma, samples = PI$samples)
    I   <- !is.na(lma$coefficients[, 1])
    gm  <- colMeans(model.matrix(lma))[I] %*% coef(lma)[I, ]   # predicted trait means
    ms  <- t(gm) %*% gm                                        # outer product of means
    bay$MAP <- bay$MAP / ms
    bay$MLE <- bay$MLE / ms
    bay$P   <- bay$P   / ms
    for (j in seq_len(PI$samples)) bay$Ps[j, , ] <- bay$Ps[j, , ] / ms
    bay
  }
  names(out) <- gen_f
  out
})
matrices <- matrices_f[gen]

## Posterior draws stacked genus-by-genus (rows align with GEN / CLADE), and
## the posterior-mean matrix of each genus.
matPosterior <- matrices %>% llply(function(x) x$Ps) %>% abind(along = 1)
matMedian    <- matrices %>% llply(function(x) x$P)

## ---- pooled within-group matrix Pw -------------------------------------------
## One model over the whole data set, species and sex as fixed effects. This is
## fitted on log traits, so Pw lives on the log scale and the mean-scaled genus
## matrices above are directly comparable to it.
mPbay <- pi_cache("mPbay", {
  set.seed(PI$seed + 1)
  BayesianCalculateMatrix(lm(log(traits) ~ info$GSP * info$SEX), samples = PI$samples)
})

meanP      <- mPbay$P
eigenP     <- eigen(meanP)
meanP.cor  <- cov2cor(meanP)
eigenP.cor <- eigen(meanP.cor)

## ---- projection onto a common basis -----------------------------------------
## Every matrix is rotated into the space spanned by the first PI$dims
## eigenvectors of Pw: P_R = V' P V. This reduces dimensionality, stabilises the
## EigenTensor Decomposition, and puts all genera in one coordinate system.
V     <- eigenP$vectors[, seq_len(PI$dims)]
V.cor <- eigenP.cor$vectors[, seq_len(PI$dims)]

matPosterior.rot <- alply(matPosterior, 1, function(x) t(V) %*% x %*% V)
matMedian.rot    <- llply(matMedian,    function(x) t(V) %*% x %*% V)

## Correlation matrices get the same treatment. NOTE: as in the original code,
## the posterior correlation matrices are rotated with the eigenvectors of the
## *correlation* matrix and the median ones with the eigenvectors of the
## covariance matrix; kept verbatim so results reproduce.
matPosterior.cor.rot <- alply(matPosterior, 1, function(x) t(V.cor) %*% cov2cor(x) %*% V.cor)
matMedian.cor.rot    <- llply(matMedian,    function(x) t(V)     %*% cov2cor(x) %*% V)

message("== 03_matrices: done (", length(matMedian), " genus P-matrices, ",
        nrow(matPosterior), " posterior draws) ==")
