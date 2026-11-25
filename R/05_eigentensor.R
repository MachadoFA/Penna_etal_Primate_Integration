## =============================================================================
## 05_eigentensor.R -- EigenTensor Decomposition (matrix space)
##
## Decomposes the (co)variance structure of the set of P-matrices into
## orthogonal eigentensors: independent patterns of covariance among traits.
## Each matrix is then a point in the space spanned by the leading eigentensors.
##
## Produces: ETD, percET, ETDproj          -> Fig. S3 (covariance matrices)
##           ETD.cor, percET.cor, ETDproj.cor -> Fig. 2B (correlation matrices)
##
## Source of MatrixComp/1_MatrixComp.R (ETD section).
## =============================================================================

message("== 05_eigentensor: EigenTensor Decomposition ==")

## ---- covariance matrices (Fig. S3) ------------------------------------------
## The decomposition is computed on the posterior-median matrices; running it on
## the full posterior gives an identical basis. The posterior draws are then
## projected onto that basis to carry estimation uncertainty into the figures.
ETD <- pi_cache("ETD", EigenTensorDecomposition(matMedian.rot, TRUE))
percET <- 100 * (ETD$values / sum(ETD$values))

ETDproj <- pi_cache("ETDproj",
                    ldply(matPosterior.rot, ProjectMatrix, etd = ETD, .parallel = TRUE))

## ---- correlation matrices (Fig. 2B) -----------------------------------------
## The ETD is scale sensitive, so the correlation version isolates differences
## in the *pattern* of trait association from differences in trait variances.
ETD.cor <- pi_cache("ETD_cor", EigenTensorDecomposition(matMedian.cor.rot, TRUE))
percET.cor <- 100 * (ETD.cor$values / sum(ETD.cor$values))

ETDproj.cor <- pi_cache("ETDproj_cor",
                        ldply(matPosterior.cor.rot, ProjectMatrix, etd = ETD.cor,
                              .parallel = TRUE))

message("  ET1 = ", round(percET[1], 2), "% (cov), ",
        round(percET.cor[1], 2), "% (cor)")

## ---- Riemannian distances between genera in matrix space --------------------
## Mean position of each genus in eigentensor space; the Euclidean distance
## between those positions is the Riemannian distance between the matrices
## (used in Fig. 3 and Fig. S7).
## NOTE: proj comes from ldply() on an alply() list (matPosterior.rot /
## matPosterior.cor.rot), so its row-id column is *not* named ".id" -- plyr
## names it after the split_labels data frame instead (here "X1"). Select the
## ET columns explicitly rather than trying to strip an ".id" column that
## isn't there, or the stray id column rides along into dist() as an all-NA
## factor column (harmless in practice, since dist()'s NA handling only
## rescales every distance by the same constant, but it also throws 57
## spurious "argument is not numeric" warnings per call).
et_genus_dist <- function(proj) {
  d <- data.frame(GEN, proj[, grep("^ET", names(proj)), drop = FALSE]) %>%
    dplyr::group_by(GEN) %>% dplyr::summarise(dplyr::across(dplyr::everything(), mean)) %>%
    dplyr::filter(GEN %in% gen) %>%
    dplyr::select(-GEN) %>% dist() %>% as.matrix()
  dimnames(d) <- list(sort(unique(GEN)), sort(unique(GEN)))
  d
}
meanRiem.ETD     <- et_genus_dist(ETDproj)       # covariance matrices
meanRiem.ETD.cor <- et_genus_dist(ETDproj.cor)   # correlation matrices

message("== 05_eigentensor: done ==")
