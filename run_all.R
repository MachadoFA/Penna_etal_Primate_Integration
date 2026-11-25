## =============================================================================
## run_all.R -- reproduce every result in the manuscript and the SI
##
## Open Penna_etal_PrimateIntegration.Rproj (or setwd() to this folder) and
## source this file.
##
##     setwd(<project root>); source("run_all.R")
##
## Every expensive stage caches its result in output/cache/, so a second run only
## redraws the figures. To recompute everything, options(PI.refresh = TRUE)
## before sourcing, or delete the relevant .rds from output/cache/.
##
## Stage 04 runs the full Krzanowski analysis (1000 randomisations). For a quick
## check of the pipeline, set options(PI.krzreps = 20) before sourcing; that run
## is cached as krzList_reps20.rds and does not replace the full krzList.rds.
##
## Rough timings on 20 cores: stage 04 (Krzanowski) and stage 10 (PCMFit +
## contsimmap over 100 trees) dominate and take hours; the rest is minutes.
## =============================================================================

source("R/00_setup.R")
source("R/01_functions.R")

pi_parallel()          # pi_parallel(40) to use a specific number of cores

## --- inputs ------------------------------------------------------------------
source("R/02_base.R")          # linear models, trees, module tables, PCAs
source("R/03_matrices.R")      # Bayesian P-matrices, Pw, common-basis projections

## --- analyses ----------------------------------------------------------------
source("R/04_krzanowski.R")    # shared subspace          -> Fig. 2A, Fig. S2
source("R/05_eigentensor.R")   # matrix space             -> Fig. 2B, Fig. S3
source("R/06_dtt.R")           # disparity through time   -> Fig. 2C
source("R/07_random_skewers.R")# pairwise similarity      -> Table 1, Fig. S4
source("R/08_matrix_stats.R")  # evolvability etc.        -> Table 1, Figs. S5, S8A
source("R/09_divergence.R")    # matrix vs shape          -> Fig. 3, Fig. S7
source("R/10_selection.R")     # selection gradients      -> Fig. 4A, Fig. S9
source("R/11_modularity.R")    # AVG-ratio tests          -> Fig. 4C, Fig. S6
source("R/12_phylo_signal.R")  # Blomberg's K             -> Fig. S8B

## --- output ------------------------------------------------------------------
source("R/20_figures_main.R")  # Figures 1-4
source("R/21_figures_si.R")    # Figures S1-S9
source("R/22_tables.R")        # Table 1, Tables S1, S3, S4, S5
source("R/23_dataset_s2.R")    # Dataset S2 (per-genus matrix summaries)
source("R/24_text_statistics.R") # statistics quoted in the text and captions

## --- provenance ---------------------------------------------------------------
## Overwrites sessionInfo.txt with the environment of this run. Commit the
## version produced by the run that readers should be able to reproduce.
writeLines(c(paste("# R session that produced this run --", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             "# Regenerated automatically at the end of every run_all.R run.", "",
             capture.output(sessionInfo())), "sessionInfo.txt")
message("  [provenance] sessionInfo.txt")

message("\nAll done. Figures in output/figures and output/figures_SI, ",
        "tables in output/tables.")
