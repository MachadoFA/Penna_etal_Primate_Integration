## =============================================================================
## 01_functions.R -- analysis helpers used by more than one stage
##
## Everything here is verbatim (or lightly documented) from the original
## MatrixComp/0_header.R, plus the two plotting helpers that were previously
## buried inside 8_Plots.R.
## =============================================================================

## ---- phylogenetic independent contrasts from a contsimmap ---------------------
## Final step of Felsenstein's PIC algorithm applied to the ancestral states
## simulated by contsimmap::make.contsimmap(). x is the node array returned by
## contsimmap::get.nodes(); the result is one standardised contrast per node.
## des.edges() / root.edges() are helpers of contsimmap and may or may not be
## exported depending on the version; fetch them from the namespace either way.
.cs_fun <- function(f) get(f, envir = asNamespace("contsimmap"))

get.contr <- function(x, tree) {
  des.edges  <- .cs_fun("des.edges")
  root.edges <- .cs_fun("root.edges")
  e2n  <- tree$edge[, 2]
  dd   <- des.edges(tree)
  inds <- which(lengths(dd) > 0)
  tmp  <- c(Ntip(tree) + 1, tree$edge[sapply(dd[inds], "[[", 1), 1])
  out  <- array(dim = c(tree$Nnode, dim(x)[-1]),
                dimnames = c(list(tmp), dimnames(x)[-1]))
  d <- root.edges(tree)
  out[1, , ] <- (x[e2n[d[2]], , ] - x[e2n[d[1]], , ]) / sqrt(sum(tree$edge.length[d]))
  for (i in seq_len(tree$Nnode - 1)) {
    d <- dd[[inds[i]]]
    out[i + 1, , ] <- (x[e2n[d[2]], , ] - x[e2n[d[1]], , ]) / sqrt(sum(tree$edge.length[d]))
  }
  out
}

## ---- Krzanowski shared subspace with a randomisation null ---------------------
## x     : list of lm objects, one per genus (residual structure = the P-matrix)
## rep   : number of randomised data sets used to build the null envelope
## scale : "none", "cor" (correlation matrices) or "mean" (mean-scaled covariances)
##
## Returns the eigenvalues of the shared subspace matrix H for the observed data
## and for the null, following Aguirre et al. (2014) as implemented in evolqg.
KrzSubspaceBootstrap <- function(x, rep = 1, MCMCsamples = 1000,
                                 parallel = FALSE, scale = "none") {
  P_list <- laply(x, function(x) BayesianCalculateMatrix(x, samples = MCMCsamples)$Ps)
  if (scale == "cor") P_list <- aaply(P_list, 1:2, cov2cor)
  if (scale == "mean") {
    for (i in seq_along(P_list[, 1, 1, 1])) {
      lma <- x[[i]]
      ms  <- lma$coefficients[1, ] %*% t(lma$coefficients[1, ])
      for (j in seq_along(P_list[1, , 1, 1])) P_list[i, j, , ] <- P_list[i, j, , ] / ms
    }
  }
  P_list   <- aperm(P_list, c(3, 4, 1, 2))
  res_list <- lapply(x, residuals)
  n_list   <- sapply(res_list, nrow)

  residuals <- do.call(rbind, res_list)
  GrMean    <- laply(x, function(y) y$coefficients[1, ]) %>% colMeans()
  residuals <- sweep(residuals, 2, GrMean, "+")

  Hs        <- llply(alply(P_list, 4, function(x) alply(x, 3)),
                     function(x) KrzSubspace(x, 3)$H)
  avgH      <- Reduce("+", Hs) / length(Hs)
  avgH.vec  <- eigen(avgH)$vectors
  MCMC.H.val <- laply(Hs, function(mat) diag(t(avgH.vec) %*% mat %*% avgH.vec))

  randomKrz <- function(samples) {
    random_lm <- lapply(n_list, function(n)
      lm(residuals[sample(1:nrow(residuals), n), ] ~ 1))
    random_P_list <- laply(random_lm, function(x) {
      P_listr <- BayesianCalculateMatrix(x, samples = samples)$Ps
      if (scale == "cor") P_listr <- aaply(P_listr, 1, cov2cor)
      if (scale == "mean") {
        ms <- x$coefficients[1, ] %*% t(x$coefficients[1, ])
        for (i in seq_along(P_listr[, 1, 1])) P_listr[i, , ] <- P_listr[i, , ] / ms
      }
      P_listr
    })
    random_P_list <- aperm(random_P_list, c(3, 4, 1, 2))
    Hs   <- llply(alply(random_P_list, 4, function(x) alply(x, 3)),
                  function(x) KrzSubspace(x, 3)$H)
    avgH <- Reduce("+", Hs) / length(Hs)
    avgH.vec <- eigen(avgH)$vectors
    laply(Hs, function(mat) diag(t(avgH.vec) %*% mat %*% avgH.vec))
  }

  rand <- laply(1:rep, function(i) randomKrz(MCMCsamples), .parallel = parallel)
  list(observed = MCMC.H.val,
       random   = do.call(rbind, alply(rand, 1, identity)))
}

## ---- Krzanowski subspace figure ----------------------------------------------
## Observed H eigenvalues (posterior median + HPD) against the null envelope.
## rho_{o<r} is the proportion of observed eigenvalues below the lower bound of
## the null: low values mean the matrices share orientation and variance.
krzplot <- function(x, dim = 15, Title = "", n_traits = 37) {
  obsKrz  <- x$observed
  dims    <- ncol(obsKrz)
  randKrz <- apply(x$random, 2, quantile,
                   probs = c(0.025 / (dims * 2), 1 - 0.025 / (dims * 2)))
  obs_l_rand <- mean(vapply(seq_len(n_traits),
                            function(i) mean(obsKrz[, i] < randKrz[1, i]),
                            numeric(1)))
  ggplot(reshape2::melt(obsKrz), aes(as.numeric(Var2), value)) +
    xlim(c(0, dim)) +
    geom_polygon(aes(i, x),
                 data.frame(i = c(1:dim, dim:1),
                            x = c(randKrz[1, 1:dim], randKrz[2, dim:1])),
                 fill = "gray", alpha = 0.8) +
    stat_summary(fun     = median,
                 fun.min = function(x) quantile(x, 0.025 / (n_traits * 2)),
                 fun.max = function(x) quantile(x, 1 - 0.025 / (n_traits * 2)),
                 size    = 0.3) +
    ylab(expression(paste("Eigenvalues (", rho, ")"))) +
    xlab("rank") +
    labs(subtitle = Title) +
    theme_bw() +
    theme(legend.position = "none", panel.grid = element_blank(),
          plot.subtitle = element_text(hjust = 0.5)) +
    annotate(geom = "label", Inf, Inf, hjust = 1, vjust = 1, size = 4,
             label = paste("rho[o<r]~'='~", round(obs_l_rand, 3)), parse = TRUE)
}

## ---- wireframe construction ---------------------------------------------------
## Turns the list of inter-landmark distance names into pairs of row indices in
## the landmark configuration X, duplicating bilateral landmarks as needed.
mk.wire <- function(X, dists, names = rownames(X)) {
  dist.index <- t(matrix(unlist(strsplit(dists, "-")), 2, length(dists)))
  l.index <- matrix(NA, length(names), 2)
  l.names <- strsplit(names, "_")
  for (i in seq_along(names)) {
    if (length(l.names[[i]]) == 1) l.index[i, 1] <- l.names[[i]] else l.index[i, ] <- l.names[[i]]
  }
  l.inv <- apply(dist.index, 1, function(x) sum(l.index[, 1] == x[1] | l.index[, 1] == x[2]))
  wire <- NULL
  for (i in seq_along(dists)) {
    if (l.inv[i] == 2) {
      wire <- rbind(wire, c(which(l.index[, 1] == dist.index[i, 1]),
                            which(l.index[, 1] == dist.index[i, 2])))
    }
    if (l.inv[i] == 3) {
      l.1 <- which(l.index[, 1] == dist.index[i, 1])
      l.2 <- which(l.index[, 1] == dist.index[i, 2])
      if (length(l.1) == 2) { l1 <- l.1; l2 <- c(l.2, l.2) }
      if (length(l.1) == 1) { l1 <- c(l.1, l.1); l2 <- l.2 }
      wire <- rbind(wire, cbind(l1, l2))
    }
    if (l.inv[i] == 4) {
      wire <- rbind(wire, cbind(which(l.index[, 1] == dist.index[i, 1]),
                                which(l.index[, 1] == dist.index[i, 2])))
    }
  }
  wire
}

## ---- modularity: AVG ratio ----------------------------------------------------
## Average within-module correlation over average between-module correlation for
## a binary modularity hypothesis matrix (Porto et al. 2009; evolqg::CalcAVG).
avg_ratio <- function(x, cor.hypothesis) {
  x %>% as.matrix() %>% cov2cor() %>% abs() %>% CalcAVG(cor.hypothesis, .)
}

## ---- quantile shorthands ------------------------------------------------------
lowq <- function(x) unname(quantile(x, 0.025))
higq <- function(x) unname(quantile(x, 0.975))
