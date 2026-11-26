# PrimateIntegration

Analysis code for

> **Penna, A., Melo, D., Martin, B. S., Simon, M. N., Rossoni, D. M.,
> Costa, B. A., Garcia, G., de Oliveira, F. B., Marroig, G. & Machado, F. A.
> (2026). Conserved covariance structure underlies 60 million years of
> morphological diversification in primates.** *PNAS.*

Everything needed to analyze the data and reproduce Figures 1–4, Table 1, Figures S1–S9,
Tables S1/S3/S4/S5 are in this repository. There is one entry
point and one data file.

---

## Quick start

```r
# open Penna_etal_PrimateIntegration.Rproj, then
source("run_all.R")
```

Every expensive stage caches its result in `output/cache/`, so a second run only
redraws the figures. To recompute everything, `options(PI.refresh = TRUE)`
before sourcing, or delete the relevant `.rds` from `output/cache/`.

To check the pipeline end to end without waiting hours, run it with a reduced
Krzanowski null — this is cached separately and never overwrites the full result:

```r
options(PI.krzreps = 20)
source("run_all.R")
```

**Timings.** On 20 cores, stage 04 (Krzanowski, 1000 randomisations) and
stage 10 (PCMFit + contsimmap over 100 trees) dominate and take hours. Every
other stage is minutes.

### Packages

Most come from CRAN and `R/00_setup.R` stops with a list of anything missing.
Four are installed from GitHub:

```r
remotes::install_github("FabioLugar/emorph2")       # projectOnto()
remotes::install_github("bstaggmartin/contsimmap")  # make.contsimmap()
remotes::install_github("venelin/PCMFit")           # PCMFit()
remotes::install_github("uyedaj/treeplyr")          # make.treedata(), tdapply()
```

`sessionInfo.txt` records the R and package versions of the run that produced
the published results; `run_all.R` rewrites it at the end of every run.

---

## Layout

```
.
├── run_all.R                  driver: sources every stage in order
├── R/                         the pipeline
├── data/
│   └── PrimateIntegration_base.RData    all inputs, in one file
├── _ux/                       PCMBase parameter limits ("aux" is reserved on Windows)
├── output/                    everything the pipeline writes (git-ignored)
│   ├── cache/                 intermediate results
│   ├── figures/               Figures 1–4
│   ├── figures_SI/            Figures S1–S9, Dataset S2
│   └── tables/                Table 1, Tables S1/S3/S4/S5, text statistics
├── CITATION.cff
├── LICENSE                    MIT (code) + CC BY 4.0 (data)
└── sessionInfo.txt
```

---

## What each script does

| Script | Purpose | Produces |
|---|---|---|
| `R/00_setup.R` | packages, paths, global parameters, `pi_cache()`, clade palette | — |
| `R/01_functions.R` | `KrzSubspaceBootstrap()`, `krzplot()`, `get.contr()`, `mk.wire()`, `avg_ratio()` | — |
| `R/02_base.R` | loads `data/PrimateIntegration_base.RData`; derives the PCAs, clade indices, node-rotated tree and module hypothesis matrices | — |
| `R/03_matrices.R` | Bayesian P-matrix posteriors per genus, pooled within-group Pw, projection onto a common basis | — |
| `R/04_krzanowski.R` | Krzanowski shared subspace vs a randomisation null | Fig. 2A, Fig. S2 |
| `R/05_eigentensor.R` | EigenTensor Decomposition; Riemannian distances between genera | Fig. 2B, Fig. S3 |
| `R/06_dtt.R` | disparity through time in covariance structure | Fig. 2C |
| `R/07_random_skewers.R` | 1596 pairwise comparisons, repeatability-corrected | Table 1, Fig. S4 |
| `R/08_matrix_stats.R` | evolvability, autonomy, integration, eigenvalue spectra | Table 1, Figs. S5, S8A |
| `R/09_divergence.R` | matrix divergence vs shape divergence; partial Mantel and MRM | Fig. 3, Fig. S7 |
| `R/10_selection.R` | PCMFit BM rates, reconstructed contrasts, selection gradients, Omega, isotropic null | Fig. 4A, Fig. S9 |
| `R/11_modularity.R` | AVG-ratio tests on P and on Omega | Fig. 4C, Fig. S6 |
| `R/12_phylo_signal.R` | Blomberg's K on the matrix statistics | Fig. S8B |
| `R/20_figures_main.R` | Figures 1–4 | `output/figures/` |
| `R/21_figures_si.R` | Figures S1–S9 | `output/figures_SI/` |
| `R/22_tables.R` | Table 1, Tables S1, S3, S4, S5 | `output/tables/` |
| `R/23_dataset_s2.R` | one diagnostic page per genus | Dataset S2 |
| `R/24_text_statistics.R` | every statistic quoted in the text and captions | `output/tables/` |

Panels assembled by hand in the article — the silhouettes on Fig. 1A, the crania
on Figs. 1C, 2B and 3, the final Fig. 4 montage — are written out as separate
PDFs ready to be combined. No image files are needed to run the pipeline.

Fig. S10 (annotated landmarks) and Table S2 (landmark definitions) are
descriptive and have no code.

---

## Data

`data/PrimateIntegration_base.RData` (12.7 MB) is the pipeline's single input.
`base_meta` inside it records when it was built, with which R version, from
which source files (with checksums) and with what parameters.

| Object | Contents |
|---|---|
| `lmods_f` | 75 fitted genus-level linear models. Their residual structure *is* the within-genus phenotypic covariance. Prosimians are modelled on species alone (limited dimorphism, patchy sex records); every other genus on species × sex. |
| `info` | cleaned specimen table, 9,860 rows: `ID`, `CLADE`, `MAJOR`, `GEN`, `SPE`, `SUB`, `GSP`, `SEX` |
| `traits` | 9,860 × 37 matrix of inter-landmark distances in mm, bilateral traits averaged over sides |
| `distn` | the 37 trait names, in the order used everywhere |
| `n_by_gen`, `gen_f`, `gen`, `clade` | genus sample sizes; the 75 genera with more than one specimen; the 57 with ≥ 40 that receive a P-matrix; their clade assignment |
| `tree_Gen_raw`, `trees_Gen` | genus-level consensus tree (unrotated) and 100-tree posterior sample |
| `tree_Sp`, `trees_Sp` | species-level equivalents, used for the selection gradients |
| `modules_raw`, `dev_order_raw` | trait assignments to the developmental and functional modular hypotheses, and the trait order used when they are drawn |
| `bm_data` | species body mass, generation length and effective population size (Kuderna et al. 2023, expanded) — Fig. 1B |
| `cerco_mean_shape` | 22 × 3 symmetric Procrustes mean shape of *Cercopithecus*, the backdrop for the Fig. 4B wireframes |
| `base_meta` | provenance |

The cleaning that produced `info` and `traits` from the 10,073 raw specimen
records is described in the Methods and the SI: sex collapsed for
strepsirrhines and tarsiers, 213 specimens without sex or species dropped,
*Nycticebus* subspecies elevated, male *Semnopithecus entellus* omitted and
*S. dussumieri* folded into it. The result is 9,860 specimens, 305 species and
76 genera, of which 57 have ≥ 40 specimens.

The log-transformed trait matrices and the two PCAs are *not* stored: `prcomp()`
is deterministic, so `R/02_base.R` recomputes them in five lines and the file
stays half the size.

The specimen-level measurements and the Newick trees are published separately as
SI Dataset S1 (`Primaset.RData`), together with the full landmark coordinates.

---

## Global parameters

All in `R/00_setup.R`:

| Parameter | Value | Meaning |
|---|---|---|
| `PI$samples` | 100 | posterior draws per genus P-matrix |
| `PI$krzreps` | 1000 | randomisation replicates for the Krzanowski null (`options(PI.krzreps = 20)` for a quick check; cached separately) |
| `PI$n_skew` | 1000 | random skewers per pairwise comparison |
| `PI$n_null` | 1000 | isotropic-selection null replicates for Omega |
| `PI$min_n` | 39 | minimum specimens for a genus to get its own matrix |
| `PI$dims` | 10 | eigenvectors of Pw retained for the matrix-space work |
| `PI$sel_dims` | 15 | eigenvectors of Pw retained for the selection gradients |
| `PI$h2_range` | 0.3–0.6 | uniform prior on trait heritabilities |
| `PI$seed` | 42 | base seed; each stochastic stage offsets from it |

Two optional switches, both `FALSE` by default because that is what the
published run used: `PI$fit_OU` (also fit the OU model for the SI model
comparison) and `PI$species_VE_from_genus` (see note 3 below).

---

## Notes on the published analysis

These are places where the code that produced the published results does
something a reader might not expect from the text. They are reproduced as they
were run, not silently corrected, and each is marked with a `## NOTE:` at the
point in the code where it matters.

1. **Species means before the model fit.** The original call was
   `as.matrix(scale(means[, -1]), scale = FALSE)`. The `scale` argument lands on
   `as.matrix()`, not on `scale()`, so the columns are centred *and*
   standardised before projection. `R/10_selection.R` reproduces this, because
   the rates, contrasts and selection gradients were all estimated that way.

2. **Scaling of Omega.** In `R/10_selection.R` the observed Omega is divided by
   the number of traits (37) while the isotropic null divides by the number of
   branches. This constant offset was present in the published run; read the
   `## NOTE:` there before comparing absolute eigenvalues in Fig. S9.

3. **Measurement error per species.** The original code looked species names up
   in a genus-indexed list, so no species ever matched and every one received
   the unscaled pooled within-group matrix — which is also the conservative
   maximum-error assumption the SI describes. That is the default;
   `PI$species_VE_from_genus <- TRUE` gives the genus-specific version.

Two wording mismatches in the published captions: Fig. 3 calls its x-axis a
Mahalanobis distance, while the code and the Methods use a Euclidean distance on
size-free mean shapes (`R/09_divergence.R`); and Table S5 says "first 15 axes"
while the run used `PI$dims = 10`, which is why the EigenTensor Decomposition
returns 55 eigentensors.

---

## Citing

See `CITATION.cff`. Code is MIT-licensed, data CC BY 4.0; see `LICENSE`.
