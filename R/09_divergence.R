## =============================================================================
## 09_divergence.R -- matrix divergence against morphological divergence
##
## Do genera whose mean shapes have diverged also have divergent covariance
## structure? Riemannian distances between matrices (distance in eigentensor
## space) are regressed on shape distances, with phylogenetic distance as a
## covariate (partial Mantel test and multiple regression on distance matrices).
##
## Produces: morph.dist, shape.dist, phyloDist
##           mantelPar, mantelPar.cor, mrm_result, mrm_result.cor
##           riem_shape_data -> Fig. 3
##           dist_pairs      -> Fig. S7
##
## Source of MatrixComp/14_RS.R (distance section).
##
## NOTE: the caption of Fig. 3 calls the x-axis a Mahalanobis distance. The code
## that produced it (and the Methods) use a Euclidean distance on size-free mean
## shapes; that is what is computed here.
## =============================================================================

message("== 09_divergence: matrix vs morphological divergence ==")

## ---- morphological distances between genera ---------------------------------
## Mean log-shape-ratio per genus, back-transformed, then Euclidean distance.
mean_traits <- data.frame(GEN = info$GEN, log_traits) %>%
  dplyr::group_by(GEN) %>%
  dplyr::summarise(dplyr::across(dplyr::everything(), mean), .groups = "drop") %>%
  dplyr::filter(GEN %in% gen)

morph.dist <- as.matrix(dist(exp(mean_traits[, -1] - rowMeans(mean_traits[, -1]))))
dimnames(morph.dist) <- list(mean_traits$GEN, mean_traits$GEN)

## Same thing in the space of the size-free PCA (used for the extreme-pair
## labels and reported in the text).
shape.dist <- data.frame(GEN = info$GEN, pca_shape$x) %>%
  dplyr::group_by(GEN) %>%
  dplyr::summarise(dplyr::across(dplyr::everything(), mean), .groups = "drop") %>%
  dplyr::filter(GEN %in% gen) %>%
  { m <- as.matrix(dist(dplyr::select(., -GEN))); dimnames(m) <- list(.$GEN, .$GEN); m }

## ---- phylogenetic distances ---------------------------------------------------
phyloDist <- cophenetic(keep.tip(tree_Gen, gen))
ord <- dimnames(phyloDist)[[1]]

## ---- partial Mantel and MRM ---------------------------------------------------
set.seed(PI$seed + 45)                       # permutation p-values below
mantelPar     <- vegan::mantel.partial(meanRiem.ETD[ord, ord],     morph.dist[ord, ord], phyloDist)
mantelPar.cor <- vegan::mantel.partial(meanRiem.ETD.cor[ord, ord], morph.dist[ord, ord], phyloDist)

mrm_result <- ecodist::MRM(as.dist(meanRiem.ETD[ord, ord]) ~
                             as.dist(morph.dist[ord, ord]) + as.dist(phyloDist),
                           nperm = 10000)
mrm_result.cor <- ecodist::MRM(as.dist(meanRiem.ETD.cor[ord, ord]) ~
                                 as.dist(morph.dist[ord, ord]) + as.dist(phyloDist),
                               nperm = 10000)

message("  partial Mantel r (correlation matrices) = ",
        round(mantelPar.cor$statistic, 3),
        "; MRM r2 = ", round(mrm_result.cor$r.squared[1], 3))

## ---- extreme pairs labelled in Fig. 3 -----------------------------------------
extreme_pair <- function(d, which = c("max", "min")) {
  which <- match.arg(which)
  dd <- d; diag(dd) <- NA
  target <- if (which == "max") max(dd, na.rm = TRUE) else min(dd, na.rm = TRUE)
  idx <- which(dd == target, arr.ind = TRUE)[1, ]
  paste(rownames(d)[idx[1]], colnames(d)[idx[2]], sep = " x ")
}

extremes <- list(
  cov_max   = extreme_pair(meanRiem.ETD,     "max"),
  cov_min   = extreme_pair(meanRiem.ETD,     "min"),
  cor_max   = extreme_pair(meanRiem.ETD.cor, "max"),
  cor_min   = extreme_pair(meanRiem.ETD.cor, "min"),
  morph_max = extreme_pair(morph.dist,       "max"),
  morph_min = extreme_pair(morph.dist,       "min")
)
print(unlist(extremes))

## ---- tidy pairwise table for the figures ---------------------------------------
upper    <- function(m) m[upper.tri(m)]
clade_of <- setNames(as.character(clade), gen)
n_ord    <- length(ord)
ut       <- upper.tri(diag(n_ord))
i_up     <- row(diag(n_ord))[ut]
j_up     <- col(diag(n_ord))[ut]

riem_shape_data <- data.frame(
  genus_1     = ord[i_up],
  genus_2     = ord[j_up],
  covariance  = upper(meanRiem.ETD[ord, ord]),
  correlation = upper(meanRiem.ETD.cor[ord, ord]),
  morphology  = upper(morph.dist[ord, ord]),
  shape       = upper(shape.dist[ord, ord]),
  phylogeny   = upper(phyloDist),
  clade_1     = clade_of[ord][i_up],
  clade_2     = clade_of[ord][j_up]
) %>%
  dplyr::mutate(comparison = ifelse(clade_1 == clade_2, "Within", "Between"),
                label = "")

## Label only the extreme pairs, exactly as in the published figure.
lab_pairs <- c(extremes$cor_max, extremes$cor_min, extremes$morph_max, extremes$morph_min)
for (lp in lab_pairs) {
  g <- strsplit(lp, " x ")[[1]]
  hit <- (riem_shape_data$genus_1 == g[1] & riem_shape_data$genus_2 == g[2]) |
         (riem_shape_data$genus_1 == g[2] & riem_shape_data$genus_2 == g[1])
  riem_shape_data$label[hit] <- lp
}

## ---- pairwise distance matrix for Fig. S7 ---------------------------------------
## Upper triangle = matrix (ETD) distance, lower triangle = shape distance,
## both ordered along the phylogeny.
dist_pairs <- expand.grid(Genus1 = gen_phylo, Genus2 = gen_phylo,
                          stringsAsFactors = FALSE) %>%
  dplyr::filter(Genus1 != Genus2) %>%
  dplyr::mutate(
    i = match(Genus1, gen_phylo), j = match(Genus2, gen_phylo),
    Source     = ifelse(i < j, "ETD", "Shape"),
    Difference = ifelse(i < j, meanRiem.ETD[cbind(Genus1, Genus2)],
                               morph.dist[cbind(Genus1, Genus2)]))

message("== 09_divergence: done ==")
