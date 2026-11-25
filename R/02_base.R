## =============================================================================
## 02_base.R -- the data stage: load the prepared inputs
##
## Everything the pipeline needs before the Bayesian matrix estimation is
## packaged in data/PrimateIntegration_base.RData: the per-genus linear models,
## the cleaned specimen table and trait matrix, the four phylogenies, the module
## tables and the two auxiliary data sets. This file loads them and derives the
## handful of cheap objects the later stages expect.
##
## The specimen-level measurements, the Newick trees and the module CSVs are not
## shipped separately because they are already inside that file; see the Data
## section of README.md for the full object list and for where the raw archive
## lives.
## =============================================================================

message("== 02_base: loading the prepared inputs ==")

base_file <- file.path(PI$data, "PrimateIntegration_base.RData")
if (!file.exists(base_file))
  stop("Missing ", base_file, ". It ships with this repository (12.7 MB); if ",
       "your clone lacks it, check that large files were fetched.", call. = FALSE)

load(base_file)        # object list in README.md, and in base_meta$contents

message("  built ", base_meta$created, " with ", base_meta$r_version)
message("  ", base_meta$n_specimens, " specimens / ", base_meta$n_species,
        " species / ", base_meta$n_genera, " genera")

PI$from_base <- TRUE
k <- length(distn)
stopifnot(k == 37L)

## ---- check the stored selection still matches the current parameters --------
## gen and gen_f were fixed when the base file was written. If PI$min_n has
## changed since, recompute them and say so rather than silently disagreeing.
n_by_gen_now <- table(info$GEN)
gen_f_now    <- sort(names(n_by_gen_now)[n_by_gen_now > 1])
gen_now      <- sort(names(n_by_gen_now)[n_by_gen_now > PI$min_n])

if (!identical(gen_now, gen)) {
  warning("PI$min_n (", PI$min_n, ") selects ", length(gen_now), " genera, but the ",
          "base file was built with min_n = ", base_meta$min_n, " and stored ",
          length(gen), ". Using the current setting.", call. = FALSE)
  gen <- gen_now
}
stopifnot(identical(gen_f_now, gen_f), identical(names(lmods_f), gen_f))
n_by_gen <- n_by_gen_now
message("  ", length(gen), " genera with n > ", PI$min_n, " get a P-matrix")

## ---- index vectors for the stacked posterior --------------------------------
## Rebuilt here rather than stored, because they depend on PI$samples.
clade <- factor(vapply(gen, function(g) as.character(info$CLADE[info$GEN == g][1]),
                       character(1)), levels = PI$clade_levels)
GEN   <- rep(gen, each = PI$samples)
CLADE <- factor(rep(as.character(clade), each = PI$samples), levels = PI$clade_levels)

## ---- the linear models ------------------------------------------------------
## lmods_f came out of the base file; R/03_matrices.R sees it and skips refitting.
lmods <- lmods_f[gen]

## ---- principal component analyses -------------------------------------------
## Not stored in the base file: prcomp() is deterministic, so recomputing is
## both exact and cheaper than carrying ~12 MB of scores around. These five
## lines are the ones R/02_data.R runs.
pca          <- prcomp(log(traits))
log_traits   <- log(traits); colnames(log_traits) <- distn
log_geo_mean <- rowMeans(log_traits)
log_shape    <- log_traits - log_geo_mean
pca_shape    <- prcomp(log_shape, center = TRUE, scale. = TRUE)

## ---- phylogenies ------------------------------------------------------------
## The base file stores the genus tree unrotated; the rotation is cosmetic and
## needs phytools, so it is applied here.
tree_Gen  <- rotateNodes(tree_Gen_raw, 80)
gen_phylo <- tree_Gen$tip.label[tree_Gen$tip.label %in% gen]

## ---- modularity hypotheses (Table S3, Fig. S6A) -----------------------------
## Built from the stored tables, so the behaviour of dcast() and
## CreateHypotMatrix() is never frozen into the base file.
modules <- modules_raw
modules$trait <- factor(modules$trait, levels = distn)
stopifnot(setequal(levels(droplevels(modules$trait)), distn))

mod.d    <- reshape2::dcast(modules, trait ~ developmental, length)
stopifnot(identical(as.character(mod.d$trait), distn))
mods.h.d <- CreateHypotMatrix(as.matrix(mod.d[, -1]))
dimnames(mods.h.d[[length(mods.h.d)]]) <- list(distn, distn)

mod.f    <- reshape2::dcast(modules, trait ~ functional, length)
stopifnot(identical(as.character(mod.f$trait), distn))
mods.h.f <- CreateHypotMatrix(as.matrix(mod.f[, -1]))
dimnames(mods.h.f[[length(mods.h.f)]]) <- list(distn, distn)

hyp_dev <- mods.h.d[[length(mods.h.d)]]
hyp_fun <- mods.h.f[[length(mods.h.f)]]

dev.order <- dev_order_raw

## ---- auxiliary data sets ----------------------------------------------------
## Loaded straight from the base file and used as-is further down:
##   bm_data          species body mass / generation length / Ne  -> Fig. 1B
##   cerco_mean_shape 22 x 3 symmetric Procrustes mean shape      -> Fig. 4B
stopifnot(is.data.frame(bm_data), is.matrix(cerco_mean_shape),
          identical(dim(cerco_mean_shape), c(22L, 3L)))

message("== 02_base: done ==")
