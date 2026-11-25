## =============================================================================
## 00_setup.R -- packages, global parameters, paths and small helpers
##
## Penna, Melo, Martin, Simon, Rossoni, Costa, de Oliveira, Garcia, Marroig &
## Machado. "Conserved covariance structure underlies 60 million years of
## morphological diversification in primates."
##
## This file is sourced first by every stage of the pipeline. It defines the
## `PI` list (paths + parameters) and the `pi_cache()` helper that makes the
## expensive stages re-runnable without recomputation.
## =============================================================================

## ---- packages ---------------------------------------------------------------
## Four packages are not on CRAN and must be installed once:
##   remotes::install_github("FabioLugar/emorph2")        # projectOnto()
##   remotes::install_github("bstaggmartin/contsimmap")   # make.contsimmap()
##   remotes::install_github("venelin/PCMFit")            # PCMFit()
##   remotes::install_github("uyedaj/treeplyr")           # make.treedata(), tdapply()

.pi_pkgs <- c(
  "abind", "ape", "cowplot", "doParallel", "dplyr", "ecodist", "evolqg", "foreach",
  "geiger", "ggbeeswarm", "ggExtra", "ggnewscale", "ggplot2",
  "ggrepel", "ggridges", "magrittr", "Matrix", "mvtnorm",
  "overlapping", "patchwork", "phytools", "plyr", "reshape2", "scales",
  "treeplyr", "vegan", "viridisLite", "xtable",
  "PCMBase", "PCMBaseCpp", "PCMFit", "contsimmap", "emorph2"
)
.pi_missing <- .pi_pkgs[!vapply(.pi_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(.pi_missing)) {
  stop("Missing package(s): ", paste(.pi_missing, collapse = ", "),
       "\nSee the install notes at the top of R/00_setup.R.", call. = FALSE)
}

## plyr must come before dplyr; the a*ply / l*ply family is not masked.
suppressPackageStartupMessages({
  library(plyr); library(dplyr); library(magrittr)
  library(foreach); library(doParallel); library(abind); library(Matrix)
  library(reshape2)
  library(ape); library(phytools); library(geiger); library(treeplyr)
  library(vegan); library(mvtnorm)
  library(evolqg); library(emorph2)
  library(ggplot2); library(ggrepel); library(ggridges); library(ggbeeswarm)
  library(patchwork); library(scales)
  ## R/10_selection.R calls PCM(), PCMDefaultModelTypes(), PCMFit(),
  ## RetrieveBestModel(), make.contsimmap() and get.nodes() unqualified, so
  ## these four need to be attached (not just requireNamespace()'d) too.
  library(PCMBase); library(PCMBaseCpp); library(PCMFit); library(contsimmap)
})

## ---- paths ------------------------------------------------------------------
## The working directory must be the PrimateIntegration project root.
if (!file.exists("R/00_setup.R")) {
  stop("Set the working directory to the PrimateIntegration project root ",
       "(open PrimateIntegration.Rproj, or setwd() there).", call. = FALSE)
}

PI <- list(
  root       = normalizePath("."),
  data       = "data",
  aux        = "_ux",      # PCMBase parameter limits ("aux" is a reserved name on Windows/OneDrive)
  cache      = "output/cache",
  figures    = "output/figures",
  figures_SI = "output/figures_SI",
  tables     = "output/tables"
)
for (d in c(PI$cache, PI$figures, PI$figures_SI, PI$tables)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

## ---- global parameters ------------------------------------------------------
PI$samples  <- 100    # posterior samples drawn per genus P-matrix
## Randomisation replicates for the Krzanowski null. The full analysis uses
## 1000. For a quick check, options(PI.krzreps = 20) before sourcing; a reduced
## run is cached separately (krzList_reps20.rds) and never overwrites the full one.
PI$krzreps  <- getOption("PI.krzreps", 1000)
PI$n_skew   <- 1000   # random skewers per pairwise matrix comparison
PI$n_null   <- 1000   # replicates for the isotropic-selection null on Omega
PI$min_n    <- 39     # minimum specimens for a genus to get its own P-matrix
PI$h2_range <- c(0.3, 0.6)  # uniform prior on trait heritabilities (SI, eq. S2)
PI$sel_dims <- 15     # dimensions of Pw retained for the selection-gradient work

## Dimensions of the pooled within-group matrix (Pw) onto which the genus
## matrices are projected before the EigenTensor Decomposition.
## NOTE: this was 10 in the published run, which is why the ETD returns 55
## eigentensors (10*11/2). The caption of Table S5 says "first 15 axes";
## that wording is stale. Change here if you want the 15-axis version.
PI$dims <- 10

## Optional switches. Both default to FALSE, which is what the published run did;
## see the "Three discrepancies" section of README.md.
PI$fit_OU <- FALSE                 # also fit the OU model in stage 10
PI$species_VE_from_genus <- FALSE  # per-species measurement error from the genus P

## Reproducibility: every stochastic stage sets its own seed offset from this.
PI$seed <- 42

## ---- clade colours and ordering ---------------------------------------------
## Okabe-Ito, matched to the published figures (see::scale_*_okabeito order
## c(3, 7, 6, 5, 1) = green, purple, vermillion, blue, orange).
PI$clade_levels_5 <- c("Strepsirrhini", "Tarsiformes", "Platyrrhini",
                       "Cercopithecoidea", "Hominoidea")
PI$clade_levels   <- c("Strepsirrhini", "Platyrrhini",
                       "Cercopithecoidea", "Hominoidea")   # clades with matrices
PI$clade_cols <- c(Strepsirrhini    = "#009E73",
                   Tarsiformes      = "#CC79A7",
                   Platyrrhini      = "#D55E00",
                   Cercopithecoidea = "#0072B2",
                   Hominoidea       = "#E69F00")

scale_colour_clade <- function(...) ggplot2::scale_colour_manual(values = PI$clade_cols, ...)
scale_color_clade  <- scale_colour_clade
scale_fill_clade   <- function(...) ggplot2::scale_fill_manual(values = PI$clade_cols, ...)

## ---- caching ----------------------------------------------------------------
## pi_cache("name", { <expensive expression> }) evaluates the expression once,
## stores the result in output/cache/name.rds and returns the cached object on
## every later call. options(PI.refresh = TRUE) forces recomputation of all;
## pi_uncache("name") drops one entry.
pi_cache <- function(name, expr, refresh = getOption("PI.refresh", FALSE)) {
  path <- file.path(PI$cache, paste0(name, ".rds"))
  if (!refresh && file.exists(path)) {
    message("  [cache] load    '", name, "'")
    return(readRDS(path))
  }
  message("  [cache] compute '", name, "' ...")
  t0 <- Sys.time()
  value <- expr                      # forced here, in the caller's environment
  saveRDS(value, path)
  message("  [cache] done    '", name, "' (",
          format(round(difftime(Sys.time(), t0), 2)), ")")
  value
}

pi_uncache <- function(...) {
  nm <- c(...)
  unlink(file.path(PI$cache, paste0(nm, ".rds")))
  invisible(nm)
}

## ---- parallel backend -------------------------------------------------------
## Called by run_all.R. Halves the detected cores by default; the heavy stages
## (Krzanowski bootstrap, PCMFit, contsimmap) are the ones that benefit.
pi_parallel <- function(cores = max(1L, floor(parallel::detectCores() / 2))) {
  doParallel::registerDoParallel(cores = cores)
  message("Parallel backend registered on ", foreach::getDoParWorkers(), " worker(s).")
  invisible(cores)
}

## ---- misc -------------------------------------------------------------------
setRowNames <- function(ob, nm) { rownames(ob) <- nm; ob }
setColNames <- function(ob, nm) { colnames(ob) <- nm; ob }

pi_ggsave <- function(filename, plot, dir = PI$figures, ...) {
  ggplot2::ggsave(file.path(dir, filename), plot, ...)
  message("  [figure] ", file.path(dir, filename))
  invisible(filename)
}

pi_table <- function(x, name, caption = NULL, digits = 3) {
  keep_rn <- !identical(rownames(x), as.character(seq_len(nrow(x))))
  utils::write.csv(x, file.path(PI$tables, paste0(name, ".csv")), row.names = keep_rn)
  tex <- xtable::xtable(x, caption = caption, digits = digits)
  utils::capture.output(print(tex), file = file.path(PI$tables, paste0(name, ".tex")))
  message("  [table]  ", file.path(PI$tables, paste0(name, ".csv")))
  invisible(x)
}
