## =============================================================================
## 20_figures_main.R -- Figures 1 to 4
##
## Panels that were assembled by hand in the published article (silhouettes on
## Fig. 1A, crania on Figs. 2B and 3, the final Fig. 4 montage) are written out
## as separate PDFs, ready to be combined.
##
## Source of MatrixComp/8_Plots.R, 14_RS.R and 11_modules_FAM.R (plot sections).
## =============================================================================

message("== 20_figures_main ==")

## =============================================================================
## Figure 1 -- sampling, body size and cranial morphospace
## =============================================================================

## ---- 1A phylogeny, coloured by clade -----------------------------------------
n_by_clade <- info %>% dplyr::group_by(CLADE) %>%
  dplyr::summarise(n = dplyr::n(), species = dplyr::n_distinct(GSP), .groups = "drop")
print(n_by_clade)

pdf(file.path(PI$figures, "Figure_1A_tree.pdf"), width = 4, height = 6)
tip_cols <- PI$clade_cols[as.character(clade_of_tip <- vapply(
  tree_Gen$tip.label,
  function(g) as.character(info$CLADE[info$GEN == g][1]), character(1)))]
plot(tree_Gen, cex = 0.4, tip.color = tip_cols, edge.width = 0.6,
     label.offset = 0.5, no.margin = FALSE)
axisPhylo()
dev.off()
message("  [figure] ", file.path(PI$figures, "Figure_1A_tree.pdf"))

## ---- 1B body mass distribution by clade --------------------------------------
bm <- bm_data                      # from the base file; see R/02_base.R
bm$CLADE <- NA_character_
bm$CLADE[bm$FAMILY %in% c("Daubentoniidae", "Cheirogaleidae", "Lemuridae", "Indriidae",
                          "Lepilemuridae", "Galagidae", "Lorisidae")] <- "Strepsirrhini"
bm$CLADE[bm$FAMILY == "Tarsiidae"] <- "Tarsiformes"
bm$CLADE[bm$FAMILY %in% c("Atelidae", "Aotidae", "Pitheciidae",
                          "Callitrichidae", "Cebidae")] <- "Platyrrhini"
bm$CLADE[bm$FAMILY == "Cercopithecidae"] <- "Cercopithecoidea"
bm$CLADE[bm$FAMILY %in% c("Hominidae", "Hylobatidae")] <- "Hominoidea"
bm$CLADE <- factor(bm$CLADE, levels = rev(PI$clade_levels_5))

fig1B <- ggplot(dplyr::filter(bm, !is.na(CLADE)),
                aes(bm_g, CLADE, fill = CLADE, colour = CLADE)) +
  geom_density_ridges(scale = 6, rel_min_height = 0.001, alpha = 0.7,
                      jittered_points = TRUE,
                      position = position_points_jitter(width = 0.04, height = 0),
                      point_shape = "|", point_size = 3, point_alpha = 1) +
  scale_y_discrete(expand = expansion(mult = c(0.1, 0.6))) +
  scale_fill_clade() + scale_colour_clade() +
  scale_x_log10(breaks = trans_breaks("log10", function(x) 10^x),
                labels = trans_format("log10", math_format(10^.x))) +
  labs(x = "mean of species body mass (g)", y = NULL) +
  theme_minimal() +
  theme(legend.position = "none", axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), panel.border = element_blank(),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
pi_ggsave("Figure_1B_bodymass.pdf", fig1B, width = 2.5, height = 2.5)

## ---- 1C cranial morphospace ---------------------------------------------------
means.pca <- data.frame(GEN = info$GEN, CLADE = info$CLADE, pca$x) %>%
  dplyr::group_by(GEN, CLADE) %>%
  dplyr::summarise(dplyr::across(dplyr::everything(), mean), .groups = "drop")

## Label placement, tuned once for the published panel. Genera not listed keep
## the default repel behaviour.
label_groups <- list(
  up.left    = list(nudge = c(-1.0,  0.5), hjust = 1, dir = "y",
                    gen = c("Otolemur", "Loris", "Microcebus", "Varecia", "Eulemur")),
  down.left  = list(nudge = c(-0.5, -0.5), hjust = 1, dir = "y",
                    gen = c("Cebus", "Cebuella", "Saimiri", "Miopithecus", "Tarsius",
                            "Callithrix", "Homo")),
  up.right   = list(nudge = c( 1.0,  0.6), hjust = 0, dir = "y",
                    gen = c("Daubentonia", "Pongo", "Papio", "Macaca", "Indri",
                            "Alouatta", "Cercopithecus")),
  down.right = list(nudge = c( 2.0, -0.5), hjust = 1, dir = "y",
                    gen = c("Trachypithecus", "Symphalangus")),
  down       = list(nudge = c( 0.2, -0.9), hjust = 1, dir = "x",
                    gen = c("Gorilla", "Pan", "Galago", "Presbytis")),
  left       = list(nudge = c(-0.7,  0.3), hjust = 1, dir = "y",
                    gen = c("Aotus", "Pithecia"))
)

fig1C <- ggplot(data.frame(info, pca$x), aes(PC1, PC2)) +
  stat_ellipse(aes(group = GEN, colour = CLADE)) +
  geom_point(aes(colour = CLADE, fill = CLADE), shape = 21, alpha = 0.2, size = 1)

for (lg in label_groups) {
  fig1C <- fig1C + geom_text_repel(
    data = dplyr::filter(means.pca, GEN %in% lg$gen),
    aes(PC1, PC2, label = GEN, colour = CLADE),
    fontface = "italic", size = 2.1, seed = 777, max.overlaps = Inf,
    min.segment.length = 0, box.padding = 0.6,
    segment.colour = "gray80", segment.alpha = 0.7,
    nudge_x = lg$nudge[1], nudge_y = lg$nudge[2],
    direction = lg$dir, hjust = lg$hjust, show.legend = FALSE)
}

fig1C <- fig1C +
  geom_point(data = means.pca, aes(fill = CLADE), colour = "white",
             shape = 23, size = 1.4) +
  scale_colour_clade() + scale_fill_clade() +
  labs(x = paste0("PC1 (", round(100 * pca$sdev^2 / sum(pca$sdev^2), 2)[1], "%)"),
       y = paste0("PC2 (", round(100 * pca$sdev^2 / sum(pca$sdev^2), 2)[2], "%)"),
       colour = NULL, fill = NULL) +
  coord_fixed() + theme_bw() +
  theme(legend.position = "bottom", panel.grid = element_blank(),
        axis.line = element_line(colour = "black"), panel.border = element_blank()) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3)))

## The reference crania around the cloud in the published panel are added by
## hand when the figure is assembled.
pi_ggsave("Figure_1C_morphospace.pdf", fig1C, width = 7, height = 5)

## =============================================================================
## Figure 2 -- conserved matrix structure
## =============================================================================

## ---- 2A Krzanowski shared subspace, mean-scaled covariances -------------------
fig2A <- krzplot(krzList$all$mean_s, dim = 15, n_traits = k) +
  scale_y_continuous(limits = c(0, 55), breaks = seq(0, 50, 10), expand = c(0, 0)) +
  labs(y = expression(paste("Eigenvalues (", lambda, ")")), x = "Rank")
pi_ggsave("Figure_2A_krzanowski.pdf", fig2A, width = 3.5, height = 3.2)

## ---- 2B matrix space (correlation matrices) -----------------------------------
et_cor <- data.frame(GEN, CLADE, ETDproj.cor)
et_cor_means <- et_cor %>% dplyr::group_by(GEN, CLADE) %>%
  dplyr::summarise(ET1.min = min(ET1), ET1.max = max(ET1),
                   ET2.min = min(ET2), ET2.max = max(ET2),
                   ET1 = median(ET1), ET2 = median(ET2), .groups = "drop")

fig2B <- ggplot(et_cor, aes(ET1, ET2, colour = CLADE)) +
  geom_point(alpha = 0.4, size = 0.7, show.legend = FALSE) +
  geom_errorbar(data = et_cor_means, aes(ymin = ET2.min, ymax = ET2.max),
                alpha = 0.4, linewidth = 0.7, show.legend = FALSE) +
  geom_errorbarh(data = et_cor_means, aes(xmin = ET1.min, xmax = ET1.max),
                 alpha = 0.4, linewidth = 0.7, show.legend = FALSE) +
  geom_point(data = et_cor_means, aes(fill = CLADE), shape = 23,
             colour = "white", size = 2) +
  geom_text_repel(data = dplyr::filter(et_cor_means, GEN == "Pongo"),
                  aes(label = GEN), fontface = "italic", show.legend = FALSE) +
  scale_colour_clade(name = NULL) + scale_fill_clade(name = NULL) +
  labs(x = paste0("ET1 (", round(percET.cor[1], 2), "%)"),
       y = paste0("ET2 (", round(percET.cor[2], 2), "%)")) +
  coord_fixed() + theme_classic() +
  theme(legend.position = "right", axis.line = element_line(linewidth = 0.2))
pi_ggsave("Figure_2B_matrix_space.pdf", fig2B, width = 6, height = 6)

## ---- 2C disparity through time -------------------------------------------------
## Curves inside the grey envelope are consistent with Brownian motion; above it
## with stasis (disparity retained within subclades), below it with a radiation.
dtt_bands <- rbind(
  data.frame(dtt.null, ymin = dtt.null$max, ymax = 1.05, mode = "Stasis"),
  data.frame(dtt.null, ymin = dtt.null$min, ymax = dtt.null$max, mode = "Brownian Motion"),
  data.frame(dtt.null, ymin = 0,            ymax = dtt.null$min, mode = "Radiation"))
dtt_bands$mode <- factor(dtt_bands$mode, c("Stasis", "Brownian Motion", "Radiation"))

fig2C <- ggplot() +
  geom_ribbon(data = dtt_bands, aes(times, ymin = ymin, ymax = ymax, fill = mode)) +
  geom_line(data = dtt.post, aes(times, dtt, group = sample),
            colour = "black", alpha = 0.25, linewidth = 0.3) +
  scale_fill_manual(name = NULL, values = c("Stasis" = "#D8CEE8",
                                            "Brownian Motion" = "#D9D9D9",
                                            "Radiation" = "#5C3D99")) +
  scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
  labs(x = "Relative tree height", y = "Disparity") +
  theme_classic() + theme(legend.position = "top")
pi_ggsave("Figure_2C_dtt.pdf", fig2C, width = 3.5, height = 3.2)

pi_ggsave("Figure_2.pdf",
          (fig2A | fig2B | fig2C) + plot_annotation(tag_levels = "A"),
          width = 13, height = 4.5)

## =============================================================================
## Figure 3 -- matrix divergence against shape divergence
## =============================================================================
fig3_core <- ggplot(riem_shape_data, aes(morphology, correlation)) +
  geom_smooth(method = "lm", linetype = 2, se = FALSE, colour = "black") +
  geom_point(aes(colour = comparison, fill = comparison),
             shape = 21, alpha = 0.7, size = 2) +
  geom_label_repel(aes(label = label), fontface = "italic", seed = 70, size = 3,
                   force = 5, nudge_y = -0.2, nudge_x = 0.2, point.padding = 0.4,
                   arrow = arrow(length = unit(0.01, "npc")),
                   segment.colour = "black", segment.size = 0.3,
                   na.rm = TRUE, max.overlaps = Inf) +
  annotate("label", x = 3.5, y = 0.85,
           label = paste0("Mantel r = ", round(mantelPar.cor$statistic, 3))) +
  annotate("label", x = 3.5, y = 0.75, parse = TRUE,
           label = paste0("MRM~r^2 == ", round(mrm_result.cor$r.squared[1], 3))) +
  scale_fill_manual(values  = c(Between = "gray90", Within = "lawngreen"), name = NULL) +
  scale_colour_manual(values = c(Between = "gray30", Within = "limegreen"), name = NULL) +
  labs(x = "Shape Distances",
       y = "Riemannian Distance of Correlation Matrices") +
  cowplot::theme_minimal_grid() + theme(legend.position = "bottom")

fig3 <- ggExtra::ggMarginal(fig3_core, groupColour = TRUE, groupFill = TRUE,
                            type = "histogram", size = 3)
pdf(file.path(PI$figures, "Figure_3.pdf"), width = 9, height = 9); print(fig3); dev.off()
message("  [figure] ", file.path(PI$figures, "Figure_3.pdf"))

## =============================================================================
## Figure 4 -- the realised selection surface
## =============================================================================

## ---- 4A distribution of reconstructed selection gradients ----------------------
beta_scores <- ldply(betas, function(x) as.data.frame(x %*% eigenO$vectors))
beta_ellipse <- ldply(seq_along(betas), function(i)
  data.frame(i = i, as.data.frame(betas[[i]] %*% eigenO$vectors)))

fig4A <- ggplot(beta_scores, aes(V1, V2)) +
  geom_density2d_filled(show.legend = FALSE, contour_var = "density") +
  stat_ellipse(data = beta_ellipse, aes(V1, V2, group = i),
               colour = "white", alpha = 0.05, linewidth = 2) +
  geom_hline(yintercept = 0, linetype = 3, colour = "white", linewidth = 0.8) +
  geom_vline(xintercept = 0, linetype = 3, colour = "white", linewidth = 0.8) +
  coord_fixed(xlim = c(-150, 150), ylim = c(-150, 150)) +
  labs(x = expression(omega[1]), y = expression(omega[2])) +
  theme_classic()
pi_ggsave("Figure_4A_omega_density.pdf", fig4A, width = 5, height = 5)

## ---- 4B selection loadings on the cranium --------------------------------------
## Trait loadings of the first two eigenvectors of Omega, drawn on the symmetric
## mean shape of Cercopithecus.
eigen_Om37 <- eigen(Om37)
scale.1 <- eigen_Om37$vectors[, 1]
scale.2 <- eigen_Om37$vectors[, 2] * -1
lim     <- max(abs(eigen_Om37$vectors[, 1:2]))

## cerco_mean_shape: symmetric Procrustes mean (Morpho::procSym, bilateral
## landmarks paired) of the Cercopithecus specimens kept after cleaning; midline
## landmarks + the left side (22 landmarks). Only used as the backdrop for the
## wireframes. Comes from the base file as a 22 x 3 matrix with the landmark
## names as rownames -- one of which is "NA", for nasion.
Cshape <- cerco_mean_shape
Cshape[, 1:2] <- Cshape[, 1:2] * -1          # orient anterior to the right

lateral.d <- c("BA-OPI", "PT-AS", "OPI-LD", "BR-LD", "ZI-TSP", "ZYGO-TSP", "ZS-ZI",
               "FM-MT", "FM-ZS", "PT-FM", "BR-APET", "BR-PT", "NA-PNS", "NA-FM",
               "NA-BR", "NSL-ZI", "NSL-ZS", "NSL-NA", "PM-ZS", "IS-NSL", "PM-MT",
               "APET-BA", "JP-AS", "PT-BA")
ventral.d <- c("BA-OPI", "JP-AS", "LD-AS", "BA-EAM", "APET-TS", "APET-BA",
               "PNS-APET", "MT-PNS", "ZI-ZYGO", "ZI-MT", "PT-EAM", "PT-ZYGO",
               "PT-APET", "PM-MT", "PM-ZI", "IS-PNS", "IS-PM", "OPI-LD", "ZI-TSP")

wire_plot <- function(dists, loading, axes = c("X", "Z"), title = NULL,
                      labels = FALSE) {
  w  <- mk.wire(Cshape, dists = dists)
  df <- data.frame(scale = loading[match(dists, distn)],
                   Cshape[w[, 1], ], Cshape[w[, 2], ])
  a1 <- axes[1]; a2 <- axes[2]
  p <- ggplot(data.frame(Cshape), aes(.data[[a1]], .data[[a2]])) +
    coord_fixed() +
    geom_segment(data = df,
                 aes(x = .data[[a1]], y = .data[[a2]],
                     xend = .data[[paste0(a1, ".1")]],
                     yend = .data[[paste0(a2, ".1")]], colour = scale),
                 linewidth = 2, inherit.aes = FALSE) +
    scale_colour_gradient2(low = "#005AB5", mid = "white", high = "#DC3220",
                           midpoint = 0, limits = c(-lim, lim),
                           na.value = "transparent", name = "selection") +
    scale_x_continuous(expand = expansion(mult = 0.2)) +
    theme_void() + theme(plot.title = element_text(hjust = 0.5))
  if (labels) p <- p + geom_label(label = rownames(Cshape), size = 2)
  if (!is.null(title)) p <- p + ggtitle(title)
  p
}

p.lateral.1 <- wire_plot(lateral.d, scale.1, c("X", "Z"), expression(omega[1]))
p.ventral.2 <- wire_plot(ventral.d, scale.2, c("X", "Y"), expression(omega[2]))
fig4B <- (p.lateral.1 + p.ventral.2) + plot_layout(guides = "collect")
pi_ggsave("Figure_4B_wireframes.pdf", fig4B, width = 8, height = 4)

## Annotated versions with landmark names, for reference.
pi_ggsave("Figure_4B_wireframes_labelled.pdf",
          wire_plot(lateral.d, scale.1, c("X", "Z"), "lateral view", labels = TRUE) /
          wire_plot(ventral.d, scale.2, c("X", "Y"), "ventral view", labels = TRUE),
          dir = PI$figures_SI, width = 8, height = 10)

## ---- 4C modularity of the selection surface --------------------------------------
fig4C <- data_module.test %>%
  dplyr::filter(CLADE == "Omega") %>%
  ggplot(aes(hypothesis, `AVG-ratio`, fill = hypothesis)) +
  geom_beeswarm(shape = 21) +
  geom_hline(yintercept = null_band, linetype = 2) +
  scale_fill_manual(values = c(development = "white", `function` = "gray30"),
                    guide = "none") +
  labs(x = NULL, y = "AVG-ratio (inside/outside module)") +
  theme_classic() +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank())
pi_ggsave("Figure_4C_omega_modularity.pdf", fig4C, width = 2.2, height = 3.2)

pi_ggsave("Figure_4.pdf",
          fig4A + fig4C + fig4B + plot_layout(widths = c(2, 1, 3)),
          width = 14, height = 3.5)

message("== 20_figures_main: done ==")
