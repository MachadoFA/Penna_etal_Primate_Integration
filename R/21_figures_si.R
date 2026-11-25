## =============================================================================
## 21_figures_si.R -- Supplementary Figures S1 to S9
##
## (Fig. S10, the annotated landmark rendering, is a MorphoSource image and has
## no code.)
##
## Source of MatrixComp/8_Plots.R, 14_RS.R, 5_matrixStats.R, 11_modules_FAM.R,
## 15_Gmatrix.R and PhyloSig_matstats.R (SI plot sections).
## =============================================================================

message("== 21_figures_si ==")
si <- PI$figures_SI

## =============================================================================
## Fig. S1 -- size, allometry and the size-free morphospace
## =============================================================================
allometry <- data.frame(info,
                        log_geo_mean = log_geo_mean,
                        PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                        PC1.no.size = pca_shape$x[, 1], PC2.no.size = pca_shape$x[, 2])

s1A <- ggplot(allometry, aes(log_geo_mean, PC1, colour = CLADE)) +
  geom_point(alpha = 0.5, shape = 21) +
  geom_smooth(aes(group = CLADE), method = "lm", se = FALSE) +
  scale_colour_clade() +
  labs(x = "Log Geometric Mean", y = "PC1") +
  theme_bw() + theme(legend.position = "none")

s1B <- ggplot(allometry, aes(PC1.no.size, -PC2, colour = CLADE)) +
  geom_point(alpha = 0.5, shape = 21) +
  geom_smooth(aes(group = CLADE), method = "lm", se = FALSE) +
  scale_colour_clade() +
  labs(x = "PC1 no size", y = "PC2") +
  theme_bw() + theme(legend.position = "none")

means_shape <- data.frame(GEN = info$GEN, CLADE = info$CLADE, pca_shape$x) %>%
  dplyr::group_by(GEN, CLADE) %>%
  dplyr::summarise(dplyr::across(dplyr::everything(), mean), .groups = "drop")
pv <- round(100 * pca_shape$sdev^2 / sum(pca_shape$sdev^2), 2)

s1C <- ggplot(data.frame(info, pca_shape$x), aes(PC1, PC2)) +
  geom_point(aes(colour = CLADE, fill = CLADE), shape = 21, alpha = 0.2, size = 1) +
  stat_ellipse(aes(group = GEN, colour = CLADE), level = 0.95) +
  geom_point(data = means_shape, aes(fill = CLADE), colour = "white",
             shape = 23, size = 2.1) +
  geom_label_repel(data = means_shape, aes(label = GEN, colour = CLADE),
                   fontface = "italic", size = 3, seed = 777,
                   segment.colour = "gray80", segment.alpha = 0.7,
                   show.legend = FALSE, max.overlaps = Inf) +
  scale_colour_clade() + scale_fill_clade() +
  labs(x = paste0("PC1 no size (", pv[1], "%)"),
       y = paste0("PC2 no size (", pv[2], "%)"), colour = NULL, fill = NULL) +
  coord_fixed() + theme_bw() +
  theme(legend.position = "bottom", panel.grid = element_blank(),
        axis.line = element_line(colour = "black"), panel.border = element_blank()) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3)))

pi_ggsave("SI_1_pc1_gm_pc_no_size.pdf",
          ((s1A | s1B) / s1C) + plot_annotation(tag_levels = "A") +
            plot_layout(heights = c(2, 3), ncol = 1),
          dir = si, width = 6, height = 8)

## =============================================================================
## Fig. S2 -- Krzanowski shared subspace, correlation matrices
## =============================================================================
pi_ggsave("SI_2_KrzSubS_cor.pdf",
          krzplot(krzList$all$cor, dim = 15, n_traits = k),
          dir = si, width = 4, height = 3.2)

## Per-clade version (covariance | correlation), used during review.
clade_krz <- intersect(PI$clade_levels, names(krzList))
pi_ggsave("SI_2b_KrzSubS_by_clade.pdf",
          wrap_plots(unlist(lapply(clade_krz, function(cl)
            list(krzplot(krzList[[cl]]$mean_s, 15, paste(cl, "- covariance"), k),
                 krzplot(krzList[[cl]]$cor,    15, paste(cl, "- correlation"), k))),
            recursive = FALSE), ncol = 2),
          dir = si, width = 6.5, height = 12)

## =============================================================================
## Fig. S3 -- matrix space based on covariance matrices
## =============================================================================
et_cov <- data.frame(GEN, CLADE, ETDproj)
et_cov_means <- et_cov %>% dplyr::group_by(GEN, CLADE) %>%
  dplyr::summarise(ET1.min = min(ET1), ET1.max = max(ET1),
                   ET2.min = min(ET2), ET2.max = max(ET2),
                   ET1 = median(ET1), ET2 = median(ET2), .groups = "drop")

pi_ggsave("SI_3_ETD_cov.pdf",
  ggplot(et_cov, aes(ET1, ET2, colour = CLADE)) +
    geom_point(size = 1, alpha = 0.4, show.legend = FALSE) +
    geom_errorbar(data = et_cov_means, aes(ymin = ET2.min, ymax = ET2.max),
                  alpha = 0.4, linewidth = 0.7) +
    geom_errorbarh(data = et_cov_means, aes(xmin = ET1.min, xmax = ET1.max),
                   alpha = 0.4, linewidth = 0.7) +
    geom_point(data = et_cov_means, aes(fill = CLADE), shape = 23,
               colour = "white", size = 2) +
    geom_label_repel(data = dplyr::filter(et_cov_means,
                                          GEN %in% c("Pongo", "Nomascus",
                                                     "Cebus", "Symphalangus")),
                     aes(label = GEN), fontface = "italic", seed = 1010,
                     box.padding = 2, show.legend = FALSE) +
    scale_colour_clade(name = NULL) + scale_fill_clade(name = NULL) +
    labs(x = paste0("ET1 (", round(percET[1], 2), "%)"),
         y = paste0("ET2 (", round(percET[2], 2), "%)")) +
    coord_fixed() + theme_classic() + theme(legend.position = "bottom"),
  dir = si, width = 8, height = 8)

## =============================================================================
## Fig. S4 -- pairwise Random Skewers
## =============================================================================
rs_tiles <- reshape2::melt(RS_adj, varnames = c("Var1", "Var2"), value.name = "RS") %>%
  dplyr::mutate(Var1 = factor(Var1, levels = gen_phylo),
                Var2 = factor(Var2, levels = rev(gen_phylo)))

s4A <- ggplot(rs_tiles, aes(Var1, Var2, fill = RS)) +
  geom_tile() +
  scale_fill_viridis_c(option = "magma", direction = -1, na.value = "white",
                       name = "Matrix similarity") +
  coord_fixed() + labs(x = NULL, y = NULL) + theme_bw() +
  theme(axis.text = element_text(face = "italic", size = 5),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right")

s4B <- ggplot(rs_long) +
  geom_density(data = dplyr::filter(rs_long, comparison == "between clades"),
               aes(RS, after_stat(count), group = clade_label), alpha = 0.1,
               colour = "gray50", fill = "gray70") +
  geom_density(data = dplyr::filter(rs_long, comparison == "within clade"),
               aes(RS, after_stat(count), group = clade_label,
                   colour = clade_label, fill = clade_label),
               alpha = 0.2, linewidth = 1) +
  geom_vline(xintercept = median(rs_long$RS), linetype = 2, linewidth = 1) +
  scale_colour_clade(name = "comparison") + scale_fill_clade(name = "comparison") +
  labs(x = "Matrix Similarity", y = "count") +
  theme_bw() + theme(panel.grid = element_blank())

s4C <- ggplot(rs_phylo, aes(divergence, RS)) +
  geom_jitter(shape = 21, colour = "white", fill = "black", size = 2,
              alpha = 0.7, width = 0.15) +
  geom_smooth(method = "lm", se = TRUE) +
  geom_hline(yintercept = 0.7, colour = "red", linetype = 2) +
  scale_x_continuous(breaks = seq(0, 70, 15)) +
  labs(x = "Phylogenetic divergence (MY)", y = "Pairwise matrix similarity (RS)") +
  theme_bw()

pi_ggsave("SI_4_RS_pairwise.pdf",
          (s4A / (s4B | s4C)) + plot_layout(heights = c(2, 1)) +
            plot_annotation(tag_levels = "A"),
          dir = si, width = 10, height = 14)

## =============================================================================
## Fig. S5 -- distribution of variance across eigenvectors
## =============================================================================
eig_long <- reshape2::melt(eigen_props, id.vars = c("GEN", "CLADE", "sample"),
                           variable.name = "rank", value.name = "prop") %>%
  dplyr::group_by(GEN, CLADE, rank) %>%
  dplyr::summarise(prop = mean(prop), .groups = "drop") %>%
  dplyr::mutate(rank = as.numeric(as.character(rank)))

s5A <- ggplot(eig_long, aes(rank, prop)) +
  geom_line(aes(group = GEN, colour = CLADE), linewidth = 0.2, alpha = 0.9) +
  geom_point(aes(fill = CLADE), size = 1.3, shape = 21, colour = "white",
             position = position_jitter(width = 0.2)) +
  scale_colour_clade() + scale_fill_clade() +
  facet_wrap(~CLADE, ncol = 1) +
  scale_x_continuous(breaks = c(1, 5, 10, 15)) +
  scale_y_continuous(labels = function(x) x * 100) +
  labs(x = "Rank", y = "% of variance explained") +
  theme_bw() +
  theme(legend.position = "none", panel.grid = element_blank(),
        strip.background = element_rect(fill = "transparent", colour = "transparent"),
        text = element_text(size = 13))

pi_ggsave("SI_5_var_percent_rank.pdf", s5A, dir = si, width = 7, height = 9)

## =============================================================================
## Fig. S6 -- modular hypotheses and the AVG-ratio tests
## =============================================================================
hyp_tiles <- function(H, fill_hi, border, name) {
  reshape2::melt(H == 1) %>%
    dplyr::mutate(Var1 = factor(Var1, levels = dev.order$trait),
                  Var2 = factor(Var2, levels = rev(dev.order$trait))) %>%
    ggplot(aes(Var1, Var2, fill = value)) +
    geom_tile(colour = border) +
    scale_fill_manual(values = c("gray90", fill_hi),
                      labels = c("outside", "inside"), name = name) +
    labs(x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5),
          axis.text.y = element_text(size = 5), legend.position = "top")
}
s6A <- hyp_tiles(hyp_dev, "#b7e5b7", "#7ab47a", "Developmental\nmodular hypothesis") +
       hyp_tiles(hyp_fun, "#af60af", "#855585", "Functional\nmodular hypothesis")

s6B <- data_module.test %>%
  ggplot(aes(CLADE, `AVG-ratio`, fill = hypothesis, colour = CLADE,
             group = interaction(hypothesis, CLADE))) +
  geom_boxplot(width = 0.3, linewidth = 0.7, outlier.shape = 8, outlier.size = 0.5,
               position = position_dodge(0.5), notch = TRUE) +
  geom_hline(yintercept = null_band, linetype = 2) +
  scale_fill_manual(values = c(development = "white", `function` = "gray50"),
                    name = "AVG-ratio") +
  scale_colour_manual(values = c(PI$clade_cols, Omega = "gray20"), guide = "none") +
  labs(x = NULL, y = "AVG-ratio (inside/outside module)") +
  theme_minimal() +
  theme(legend.position = "top", panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank())

pi_ggsave("SI_6_modularity.pdf",
          (s6A / s6B) + plot_layout(heights = c(3, 1)) +
            plot_annotation(tag_levels = "A"),
          dir = si, width = 12, height = 10)

## =============================================================================
## Fig. S7 -- pairwise matrix and shape distances
## =============================================================================
s7 <- ggplot() +
  geom_tile(data = dplyr::filter(dist_pairs, Source == "ETD"),
            aes(factor(Genus1, gen_phylo), factor(Genus2, rev(gen_phylo)),
                fill = Difference)) +
  scale_fill_viridis_c(option = "rocket", direction = -1, name = "ETD") +
  ggnewscale::new_scale_fill() +
  geom_tile(data = dplyr::filter(dist_pairs, Source == "Shape"),
            aes(factor(Genus1, gen_phylo), factor(Genus2, rev(gen_phylo)),
                fill = Difference)) +
  scale_fill_viridis_c(option = "mako", direction = -1, name = "Shape") +
  labs(x = NULL, y = NULL) + theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        axis.text.y = element_text(size = 7))
pi_ggsave("SI_7_riem_shape_dists.pdf", s7, dir = si, width = 9, height = 8)

## =============================================================================
## Fig. S8 -- matrix statistics by genus and their phylogenetic signal
## =============================================================================
stats_long <- matStats %>%
  dplyr::mutate(GEN = factor(GEN, levels = rev(gen_phylo)),
                `evolvability (log)` = log10(evol),
                autonomy = auto) %>%
  dplyr::select(GEN, CLADE, `evolvability (log)`, autonomy, integration) %>%
  reshape2::melt(id.vars = c("GEN", "CLADE"))

s8A <- ggplot(stats_long, aes(GEN, value)) +
  geom_boxplot(aes(colour = CLADE), notch = TRUE, outlier.size = 0.3) +
  facet_grid(variable ~ ., scales = "free_y") +
  scale_colour_clade(guide = "none") +
  labs(x = "Genera", y = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6, face = "italic"),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))

s8B <- phylosig_all %>%
  dplyr::mutate(statistic = factor(statistic,
                                   c("evol", "auto", "integration", "pc1.percent"),
                                   c("evolvability", "autonomy", "integration",
                                     "pc1.percent")),
                dataset = factor(dataset, c("Permutation", "Observed"))) %>%
  ggplot(aes(K, fill = dataset, colour = dataset)) +
  geom_density(alpha = 0.6) +
  geom_rug(alpha = 0.3) +
  facet_wrap(~statistic, nrow = 1) +
  geom_label(data = dplyr::mutate(phylosig_summary,
                                  statistic = factor(statistic,
                                    c("evol", "auto", "integration", "pc1.percent"),
                                    c("evolvability", "autonomy", "integration",
                                      "pc1.percent"))),
             aes(x = 0.22, y = 17,
                 label = paste0("mean(P<O) = ", round(mean_P_lt_O, 3),
                                "\noverlap = ", round(overlap, 3))),
             inherit.aes = FALSE, size = 2.6) +
  scale_colour_manual(values = c(Permutation = "gray20", Observed = "#AA3377"), name = NULL) +
  scale_fill_manual(values   = c(Permutation = "gray80", Observed = "#AA4499"), name = NULL) +
  labs(x = "Blomberg's K", y = "Density") +
  theme_bw() +
  theme(strip.background = element_blank(), panel.grid = element_blank(),
        legend.position = "top")

pi_ggsave("SI_8_matrix_stats.pdf",
          (s8A / s8B) + plot_layout(heights = c(3, 1)) +
            plot_annotation(tag_levels = "A"),
          dir = si, width = 11, height = 12)

## =============================================================================
## Fig. S9 -- eccentricity of the reconstructed selection surface
## =============================================================================
obs_eig <- ldply(O, function(x)
  data.frame(i = seq_along(eigenO$values),
             o = diag(t(eigenO$vectors) %*% x %*% eigenO$vectors)))

s9A <- ggplot(obs_eig, aes(i, o)) +
  geom_path(data = reshape2::melt(reigenO), aes(Var2, value, group = Var1),
            colour = "gray") +
  stat_summary(fun = median,
               fun.min = function(x) quantile(x, 0.025 / (k * 2)),
               fun.max = function(x) quantile(x, 1 - 0.025 / (k * 2)), size = 0.3) +
  scale_x_continuous(breaks = 1:PI$sel_dims) + scale_y_log10() +
  labs(x = "i", y = expression(lambda[omega])) + theme_classic()

s9B <- reshape2::melt(post_means) %>%
  ggplot(aes(factor(Var2), value)) +
  geom_violin(fill = "gray80", colour = "gray60") +
  geom_hline(yintercept = 0, linetype = 2) +
  labs(x = "i", y = expression(omega[i])) +
  theme_bw() + theme(panel.grid = element_blank())

s9C <- ggplot(data.frame(D2 = D2), aes(D2)) +
  geom_density(fill = "gray", colour = "gray30", alpha = 0.5) +
  geom_vline(xintercept = chi2_cutoff, colour = "red", linetype = 2) +
  scale_x_log10(limits = c(0.01, 50)) +
  labs(x = expression(paste(Exp, "[", D^2, "]")), y = "Frequency") +
  theme_bw() +
  theme(panel.grid = element_blank(), panel.border = element_blank(),
        axis.line = element_line(colour = "black"))

pi_ggsave("SI_9_Eccentricity.pdf",
          ((s9A | s9B) / s9C) + plot_layout(heights = c(2, 1)) +
            plot_annotation(tag_levels = "A"),
          dir = si, width = 10, height = 7)

message("== 21_figures_si: done ==")
