# =============================================================================
# STEP alpha
# Alpha diversity (Shannon, Simpson, Observed) on the rarefied genus-level table;
# plots by diet group, bat family, Family_Diet; Kruskal-Wallis + pairwise Wilcoxon
# (rarefied genus-level) and Dunn tests (phyloseq estimate_richness on unrarefied
# ASV table, as in the working script); captive vs wild comparison.
# Source : working script 663-692, 1512-1965, 6015-6268
# =============================================================================

alpha_table <- function(community_matrix, metadata_sub) {
  set.seed(1000)
  alpha_div <- data.frame(
    Shannon  = diversity(community_matrix, index = "shannon"),
    Simpson  = diversity(community_matrix, index = "simpson"),
    Observed = specnumber(community_matrix)
  )
  cbind(alpha_div, metadata_sub)
}

alpha_theme <- function(size_x = 10) {
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = size_x, color = "black"),
    axis.text.y = element_text(size = 10)
  )
}

plot_alpha_box <- function(data, y_metric, title, group, xlab, colors, size_x = 10) {
  stat.test <- data %>%
    dunn_test(as.formula(paste(y_metric, "~", group)), p.adjust.method = "fdr") %>%
    add_significance()
  sig_stats <- stat.test %>% filter(p.adj <= 0.05)
  if (nrow(sig_stats) > 0) { message("--- Significant comparisons for ", title, " (", group, ")") }
  ggplot(data, aes(x = .data[[group]], y = .data[[y_metric]], fill = .data[[group]])) +
    geom_boxplot(alpha = 0.8, outlier.shape = NA) +
    geom_jitter(width = 0.2, size = 1.0, alpha = 0.6, color = "black") +
    theme_bw() +
    labs(title = title, x = xlab, y = y_metric) +
    scale_fill_manual(values = colors) +
    alpha_theme(size_x)
}

kw_wilcox_export <- function(data, group, kw_file, wilcox_file) {
  kw <- bind_rows(
    data %>% kruskal_test(as.formula(paste("Shannon ~", group))),
    data %>% kruskal_test(as.formula(paste("Simpson ~", group))),
    data %>% kruskal_test(as.formula(paste("Observed ~", group)))
  )
  write.csv(kw, kw_file, row.names = FALSE)
  pw <- bind_rows(lapply(c("Shannon", "Simpson", "Observed"), function(m) {
    data %>% wilcox_test(as.formula(paste(m, "~", group)), p.adjust.method = "BH") %>%
      add_significance("p.adj") %>% mutate(metric = m)
  }))
  write.csv(pw, wilcox_file, row.names = FALSE)
  invisible(list(kw = kw, pw = pw))
}

dunn_export <- function(physeq_obj, group, out_file, add_family_diet = FALSE) {
  rich <- estimate_richness(physeq_obj, measures = c("Observed", "Shannon", "Simpson"))
  meta <- data.frame(sample_data(physeq_obj))
  all_alpha <- meta %>% rownames_to_column("SampleID") %>%
    left_join(rownames_to_column(rich, "SampleID"), by = "SampleID")
  if (add_family_diet) all_alpha <- all_alpha %>% mutate(Family_Diet = paste(bat_family, Diet_type, sep = "_"))
  res <- list()
  for (m in c("Observed", "Shannon", "Simpson")) {
    cur <- all_alpha %>% select(all_of(group), all_of(m)) %>% filter(!is.na(.data[[m]]))
    if (nrow(cur %>% count(.data[[group]]) %>% filter(n > 1)) >= 2) {
      res[[m]] <- dunn_test(data = cur, formula = as.formula(paste(m, "~", group)),
                            p.adjust.method = "fdr") %>% mutate(metric = m)
    }
  }
  out <- bind_rows(res)
  write.csv(out, out_file, row.names = FALSE)
  invisible(out)
}

step_alpha <- function(cfg, ctx) {
  out <- cfg$out_dir
  stat_dir <- dir_create(out, "statistics")
  alpha_plot_data <- alpha_table(ctx$community_matrix, ctx$metadata_sub)
  write.csv(alpha_plot_data %>% select(index, Shannon, Simpson, Observed, Family_Diet, cw_familydiet),
            file.path(out, "intermediate", "alpha_diversity_rarefied_genus.csv"), row.names = FALSE)

  # ---- panels: diet group, bat family, Family_Diet ------------------------------
  mk3 <- function(group, xlab, colors, size_x = 10) {
    list(
      plot_alpha_box(alpha_plot_data, "Shannon", "Shannon Diversity", group, xlab, colors, size_x),
      plot_alpha_box(alpha_plot_data, "Simpson", "Simpson's Diversity Index", group, xlab, colors, size_x),
      plot_alpha_box(alpha_plot_data, "Observed", "Observed Richness", group, xlab, colors, size_x)
    )
  }
  p_diet <- mk3("Diet_type", "Diet Group", diet_colors)
  alpha_plots_dietgroup_sig <- ggarrange(plotlist = p_diet, ncol = 3, nrow = 1)
  save_plot(alpha_plots_dietgroup_sig, "alpha_plots_dietgroup_sig", out, 12, 8, cfg, bg = "white")

  p_fam <- mk3("bat_family", "Bat Family", bat_family_colors)
  alpha_plots_batfamily_sig <- ggarrange(plotlist = p_fam, ncol = 3, nrow = 1)
  save_plot(alpha_plots_batfamily_sig, "alpha_plots_batfamily_sig", out, 14, 8, cfg, bg = "white")

  alpha_plot_data <- alpha_plot_data %>%
    mutate(Family_Diet = paste(bat_family, Diet_type, sep = "_"))
  alpha_fd <- alpha_plot_data %>% mutate(Family_Diet = factor(Family_Diet, levels = family_diet_levels))
  p_fd <- list(
    plot_alpha_box(alpha_fd, "Shannon", "Shannon Diversity", "Family_Diet", "Bat Family - Diet Group", family_diet_colors, 9),
    plot_alpha_box(alpha_fd, "Simpson", "Simpson's Diversity Index", "Family_Diet", "Bat Family - Diet Group", family_diet_colors, 9),
    plot_alpha_box(alpha_fd, "Observed", "Observed Richness", "Family_Diet", "Bat Family - Diet Group", family_diet_colors, 9)
  )
  alpha_plots_family_diet_sig <- ggarrange(plotlist = p_fd, ncol = 3, nrow = 1)
  save_plot(alpha_plots_family_diet_sig, "alpha_plots_family_diet_sig", out, 16, 8, cfg, bg = "white")
  stash_plot(cfg, alpha_plots_family_diet_sig, "alpha_plots_family_diet_sig")

  # ---- statistics by Family_Diet (file names kept from the working script) ------
  kw_wilcox_export(alpha_plot_data, "Family_Diet",
                   file.path(stat_dir, "alpha_dietgroup_kruskal_results.csv"),
                   file.path(stat_dir, "alpha_dietgroup_pairwise_wilcox_results.csv"))
  dunn_export(ctx$physeq, "Family_Diet", file.path(stat_dir, "alpha_dietgroup_dunn_test.csv"),
              add_family_diet = TRUE)

  # ---- captive vs wild ---------------------------------------------------------------
  sel <- cfg$cw_selected_groups
  cw_data <- alpha_table(ctx$community_matrix, ctx$metadata_sub) %>%
    filter(cw_familydiet %in% sel) %>%
    mutate(cw_familydiet = factor(cw_familydiet, levels = sel))

  plot_alpha_cw <- function(data, y_metric, title) {
    stat.test <- data %>%
      dunn_test(as.formula(paste(y_metric, "~ cw_familydiet")), p.adjust.method = "fdr") %>%
      add_significance()
    sig_stats <- stat.test %>% filter(p.adj <= 0.05)
    if (nrow(sig_stats) > 0) {
      max_y <- max(data[[y_metric]], na.rm = TRUE)
      step_size <- (max_y - min(data[[y_metric]], na.rm = TRUE)) * 0.05
      sig_stats$y.position <- max_y + (1:nrow(sig_stats)) * step_size
    }
    p <- ggplot(data, aes(x = cw_familydiet, y = .data[[y_metric]], fill = cw_familydiet)) +
      geom_boxplot(alpha = 0.8, outlier.shape = NA) +
      geom_jitter(width = 0.2, size = 1.0, alpha = 0.6, color = "black") +
      theme_bw() +
      labs(title = title, x = "Captive/Wild Status + Diet Group", y = y_metric) +
      scale_fill_manual(values = cw_familydiet_colors) +
      alpha_theme()
    if (nrow(sig_stats) > 0) {
      p <- p + stat_pvalue_manual(sig_stats, label = "p.adj.signif", tip.length = 0.01,
                                  hide.ns = TRUE, vjust = 0.7)
    }
    p
  }
  cw_plots <- ggarrange(plot_alpha_cw(cw_data, "Shannon", "Shannon Diversity"),
                        plot_alpha_cw(cw_data, "Simpson", "Simpson's Diversity Index"),
                        plot_alpha_cw(cw_data, "Observed", "Observed Richness"),
                        ncol = 3, nrow = 1) %>%
    ggpubr::annotate_figure(left = ggpubr::text_grob(""))
  cw_plots <- cw_plots + theme(plot.margin = ggplot2::margin(t = 10, r = 10, b = 10, l = 60, unit = "pt"))
  save_plot(cw_plots, "alpha_cw_familydiet_sig", out, 12, 8, cfg, bg = "white")

  print(table(cw_data$cw_familydiet))
  kw_wilcox_export(cw_data, "cw_familydiet",
                   file.path(stat_dir, "alpha_cw_familydiet_kruskal_results.csv"),
                   file.path(stat_dir, "alpha_cw_familydiet_pairwise_wilcox_results.csv"))
  physeq_cw <- prune_samples(rownames(cw_data), ctx$physeq)
  dunn_export(physeq_cw, "cw_familydiet", file.path(stat_dir, "alpha_cw_familydiet_dunn_test.csv"))

  invisible(alpha_plot_data)
}
