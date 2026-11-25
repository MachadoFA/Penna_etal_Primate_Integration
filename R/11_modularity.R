## =============================================================================
## 11_modularity.R -- modular organisation of P and of Omega
##
## AVG-ratio: the average absolute correlation between traits inside the same
## hypothesised module, divided by the average between modules. Values above 1
## indicate modular organisation; the null interval comes from scrambling the
## rows and columns of the same matrices.
##
## Two hypotheses (Table S3, Fig. S6A):
##   developmental  rostrofacial (neural crest) vs neurocranium (mesoderm)
##   functional     oral, nasal, orbit, zygomatic, cranial vault, cranial base
##
## Produces: module.test    57 genera x 100 draws x 2 hypotheses
##           module.test.r  scrambled null
##           module.test.O  the same test applied to Omega   -> Fig. 4C
##           data_module.test -> Fig. 4C and Fig. S6B
##
## Source of MatrixComp/11_modules_FAM.R (the G-matrix comparison, which was cut
## from the manuscript, is not reproduced here).
## =============================================================================

message("== 11_modularity: AVG-ratio tests ==")

## ---- observed ----------------------------------------------------------------
module.test <- pi_cache("module_test", {
  out <- foreach(i = seq_along(matrices), .combine = "rbind") %:%
    foreach(j = seq_len(PI$samples), .combine = "rbind") %dopar% {
      M <- matrices[[i]]$Ps[j, , ]
      d <- avg_ratio(M, hyp_dev)
      f <- avg_ratio(M, hyp_fun)
      rbind(data.frame(sample = j, hypothesis = "development",
                       inside = d[1], outside = d[2]),
            data.frame(sample = j, hypothesis = "function",
                       inside = f[1], outside = f[2]))
    }
  data.frame(GEN = rep(GEN, each = 2), CLADE = rep(CLADE, each = 2), out)
})

## ---- null: rows and columns of each matrix scrambled -------------------------
module.test.r <- pi_cache("module_test_null", {
  set.seed(PI$seed + 60)
  out <- foreach(i = seq_along(matrices), .combine = "rbind") %:%
    foreach(j = seq_len(PI$samples), .combine = "rbind") %dopar% {
      r <- sample(seq_len(k))
      M <- matrices[[i]]$Ps[j, , ][r, r]
      d <- avg_ratio(M, hyp_dev)
      f <- avg_ratio(M, hyp_fun)
      rbind(data.frame(sample = j, hypothesis = "development",
                       inside = d[1], outside = d[2]),
            data.frame(sample = j, hypothesis = "function",
                       inside = f[1], outside = f[2]))
    }
  data.frame(GEN = rep(GEN, each = 2), CLADE = rep(CLADE, each = 2), out)
}) %>% dplyr::mutate(`AVG-ratio` = inside / outside)

## The dashed band in Figs. 4C and S6B.
null_band <- quantile(module.test.r$`AVG-ratio`, c(0.025, 0.975))

## ---- the same test on the selection surface Omega -----------------------------
module.test.O <- pi_cache("module_test_omega", {
  out <- foreach(j = seq_along(O37), .combine = "rbind") %dopar% {
    M <- O37[[j]]
    d <- avg_ratio(M, hyp_dev)
    f <- avg_ratio(M, hyp_fun)
    rbind(data.frame(sample = j, hypothesis = "development",
                     inside = d[1], outside = d[2]),
          data.frame(sample = j, hypothesis = "function",
                     inside = f[1], outside = f[2]))
  }
  data.frame(GEN = NA, CLADE = "Omega", out)
})

## ---- combined table used by the figures ---------------------------------------
data_module.test <- dplyr::bind_rows(
  dplyr::select(module.test,   -sample),
  dplyr::select(module.test.O, -sample)
) %>% dplyr::mutate(`AVG-ratio` = inside / outside)

module_summary <- data_module.test %>%
  dplyr::group_by(CLADE, hypothesis) %>%
  dplyr::summarise(median = median(`AVG-ratio`),
                   lower  = quantile(`AVG-ratio`, 0.025),
                   upper  = quantile(`AVG-ratio`, 0.975), .groups = "drop")
print(as.data.frame(module_summary))

message("== 11_modularity: done ==")
