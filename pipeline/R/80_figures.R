# =============================================================================
# STEP figures : manuscript panels built from plots stashed by earlier steps
#   Fig 1 = alpha (Family_Diet) / beta PCoA / mean genus relative abundance
#   Fig 3 = RF confusion matrix / CLR importance / ternary plots
# Source : working script 4318-4355 and 5979-6009 (160)
# =============================================================================

step_figures <- function(cfg, ctx = NULL) {
  fig_dir <- dir_create(cfg$out_dir, "_FIGURES")

  fig1 <- ggarrange(load_stashed_plot(cfg, "alpha_plots_family_diet_sig"),
                    load_stashed_plot(cfg, "beta_plots_family_diet"),
                    load_stashed_plot(cfg, "abundance_genus_avg"),
                    ncol = 1, nrow = 3, labels = c("A", "B", "C"), heights = c(1, 0.8, 1))
  fig1 <- cowplot::ggdraw() + cowplot::draw_plot(fig1, x = 0.04, y = 0.005, width = 0.96, height = 0.98)
  save_plot(fig1, "fig1_familydiet_panel", fig_dir, 14, 18, cfg)

  fig3 <- ggarrange(load_stashed_plot(cfg, "conf_mat_plot_familydiet_multi"),
                    load_stashed_plot(cfg, "CLR_combined_genus_multi"),
                    load_stashed_plot(cfg, "ternary_combined"),
                    labels = c("A", "B", "C"), ncol = 1, nrow = 3, heights = c(0.9, 1, 1.1))
  save_plot(fig3, "fig3_abun_clr_ternary_genus", fig_dir, 14, 18, cfg)
  invisible(NULL)
}
