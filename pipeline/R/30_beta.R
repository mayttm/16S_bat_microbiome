# =============================================================================
# STEP beta
# Beta diversity on the phyloseq object (unrarefied ConQuR-corrected ASVs + tree):
# PCoA (Bray, weighted & unweighted UniFrac) coloured by Family_Diet, PERMANOVA
# with covariates (strata = bioproject), PERMDISP, global and pairwise PERMANOVA;
# same for the captive-vs-wild subset.
# Source : working script 2049-2360, 6270-6620
# =============================================================================

beta_distances <- function(physeq_obj) {
  list(
    bray     = phyloseq::distance(physeq_obj, method = "bray"),
    wunifrac = phyloseq::distance(physeq_obj, method = "wunifrac"),
    unifrac  = phyloseq::distance(physeq_obj, method = "unifrac")
  )
}

extract_pairwise <- function(pairwise_res, metric_name) {
  bind_rows(lapply(names(pairwise_res)[-1], function(comp) {
    res <- pairwise_res[[comp]]
    data.frame(Metric = metric_name, Test_Type = "Pairwise PERMANOVA", Comparison = comp,
               F_Model = res$F[1], R2 = res$R2[1], P_Value = res$`Pr(>F)`[1])
  }))
}

#' PERMDISP / global PERMANOVA / pairwise PERMANOVA tables for one grouping
beta_group_stats <- function(dists, metadata, group, cfg, permadisp_file, permanova_file,
                             pairwise_file) {
  metric_names <- c(bray = "Bray-Curtis", wunifrac = "Weighted UniFrac", unifrac = "Unweighted UniFrac")
  grp <- metadata[[group]]
  # formula must be created in the frame that holds `dist_k` (adonis2 and
  # pairwise.adonis2 evaluate the left-hand side in environment(formula))
  fml_txt <- paste("dist_k ~", group)

  permadisp <- bind_rows(lapply(names(dists), function(k) {
    tidy(anova(betadisper(dists[[k]], grp))) %>% mutate(metric = metric_names[[k]])
  }))
  write.csv(permadisp, permadisp_file, row.names = FALSE)

  permanova <- bind_rows(lapply(names(dists), function(k) {
    dist_k <- dists[[k]]
    set.seed(cfg$seed)
    tidy(adonis2(as.formula(fml_txt), data = metadata, permutations = cfg$permanova_global_perms)) %>%
      mutate(metric = metric_names[[k]])
  }))
  write.csv(permanova, permanova_file, row.names = FALSE)

  # summary table (PERMDISP + overall PERMANOVA + pairwise), metric labels as in old files
  lab <- c(bray = "Bray-Curtis", wunifrac = "Weighted Unifrac", unifrac = "Unweighted Unifrac")
  rows <- list()
  for (k in names(dists)) {
    dist_k <- dists[[k]]
    disp <- anova(betadisper(dist_k, grp))
    rows[[length(rows) + 1]] <- data.frame(Metric = lab[[k]], Test_Type = "PERMDISP", Comparison = "Global",
                                           F_Model = disp$`F value`[1], R2 = NA, P_Value = disp$`Pr(>F)`[1])
    set.seed(cfg$seed)
    perm <- adonis2(as.formula(fml_txt), data = metadata, permutations = cfg$permanova_global_perms)
    rows[[length(rows) + 1]] <- data.frame(Metric = lab[[k]], Test_Type = "Overall PERMANOVA", Comparison = "Global",
                                           F_Model = perm$F[1], R2 = perm$R2[1], P_Value = perm$`Pr(>F)`[1])
    set.seed(cfg$seed)
    pw <- pairwise.adonis2(as.formula(fml_txt), data = metadata, p.adjust.m = "fdr", nperm = cfg$permanova_global_perms)
    rows[[length(rows) + 1]] <- extract_pairwise(pw, lab[[k]])
  }
  final_table <- bind_rows(rows)
  write.csv(final_table, pairwise_file, row.names = FALSE)
  invisible(list(permadisp = permadisp, permanova = permanova, pairwise = final_table))
}

step_beta <- function(cfg, ctx) {
  out <- cfg$out_dir
  stat_dir <- dir_create(out, "statistics")
  physeq <- ctx$physeq
  if (!"Family_Diet" %in% colnames(sample_data(physeq))) {
    sample_data(physeq)$Family_Diet <- paste(sample_data(physeq)$bat_family, sample_data(physeq)$Diet_type, sep = "_")
  }
  message("Computing distances (Bray, weighted/unweighted UniFrac) on ", nsamples(physeq), " samples ...")
  dists <- beta_distances(physeq)
  saveRDS(dists, file.path(out, "intermediate", "beta_distances.rds"))
  meta_test <- as(sample_data(physeq), "data.frame")

  # ---- PCoA + PERMANOVA with covariates ----------------------------------------
  titles <- c(bray = "Bray-Curtis (Abundance)",
              wunifrac = "Weighted UniFrac (Phylogeny + Abundance)",
              unifrac = "Unweighted UniFrac (Phylogeny + Presence/Absence)")
  plots <- list(); cov_tabs <- list()
  for (k in names(dists)) {
    dist_mat <- dists[[k]]
    ord <- ordinate(physeq, method = "PCoA", distance = dist_mat)
    set.seed(cfg$seed)
    perm <- adonis2(dist_mat ~ Family_Diet + sample_type + captive_wild, data = meta_test,
                    strata = meta_test$bioproject, permutations = cfg$permanova_covariate_perms,
                    by = "margin")
    cat("\nPERMANOVA (", titles[[k]], "): dist ~ Family_Diet + sample_type + captive_wild | strata = bioproject\n")
    print(perm)
    cov_tabs[[k]] <- as.data.frame(perm) %>% rownames_to_column("Term") %>% mutate(Distance = titles[[k]], .before = 1)

    pcoa_vectors <- ord$vectors[, 1:2]; colnames(pcoa_vectors) <- c("PC1", "PC2")
    pcoa_plot_data <- cbind(pcoa_vectors, meta_test) %>% as.data.frame() %>%
      mutate(Family_Diet = as.character(Family_Diet), Diet_type = as.character(Diet_type))
    icons <- pcoa_plot_data %>% distinct(Family_Diet, Diet_type) %>%
      mutate(icon = diet_images[Diet_type]) %>% arrange(match(Family_Diet, names(family_diet_colors)))
    eig <- ord$values$Eigenvalues
    eig_percent <- round(100 * eig / sum(eig), 1)
    plots[[k]] <- ggplot(pcoa_plot_data, aes(x = PC1, y = PC2, color = Family_Diet)) +
      stat_ellipse(aes(fill = Family_Diet), geom = "polygon", alpha = 0.1, level = 0.95, show.legend = FALSE) +
      geom_text(aes(label = diet_images[Diet_type]), size = 4, family = "Arial", show.legend = TRUE) +
      theme_bw() +
      labs(title = gsub(" \\(", "\n(", titles[[k]]),
           x = paste0("PCoA 1 (", eig_percent[1], "%)"), y = paste0("PCoA 2 (", eig_percent[2], "%)"),
           color = "Bat Family + Diet Group") +
      scale_color_manual(values = family_diet_colors, breaks = icons$Family_Diet, drop = FALSE) +
      scale_fill_manual(values = family_diet_colors, guide = "none") +
      guides(color = guide_legend(override.aes = list(label = icons$icon, size = 4))) +
      theme(plot.margin = ggplot2::margin(t = 20, r = 10, b = 10, l = 10, unit = "pt"),
            plot.title = element_text(hjust = 0.5, vjust = 0.5, face = "bold", size = 12, lineheight = 0.9),
            axis.title = element_text(size = 10, face = "bold"), axis.text = element_text(size = 8),
            legend.title = element_text(size = 10, face = "bold"), legend.text = element_text(size = 10))
  }
  # NEW: the covariate PERMANOVA was only printed to the console before
  write.csv(bind_rows(cov_tabs), file.path(stat_dir, "beta_familydiet_permanova_covariates.csv"), row.names = FALSE)

  legend_bray <- cowplot::get_legend(plots$bray + theme(legend.position = "right",
                                                       legend.title = element_text(size = 10, face = "bold"),
                                                       legend.text = element_text(size = 10)))
  beta_plots_family_diet <- ggarrange(
    plots$bray + theme(legend.position = "none"),
    plots$wunifrac + theme(legend.position = "none"),
    plots$unifrac + theme(legend.position = "none"),
    ncol = 3, nrow = 1, common.legend = TRUE, legend = "right", legend.grob = legend_bray)
  save_plot(beta_plots_family_diet, "beta_plots_family_diet", out, 16, 6, cfg, bg = "white")
  stash_plot(cfg, beta_plots_family_diet, "beta_plots_family_diet")

  # ---- PERMDISP / PERMANOVA / pairwise by Family_Diet -------------------------
  metadata <- data.frame(sample_data(physeq)) %>% mutate(Family_Diet = paste(bat_family, Diet_type, sep = "_"))
  beta_group_stats(dists, metadata, "Family_Diet", cfg,
                   file.path(stat_dir, "beta_dietgroup_permadisp.csv"),
                   file.path(stat_dir, "beta_dietgroup_permanova_global.csv"),
                   file.path(stat_dir, "beta_familydiet_pairwise_summary.csv"))

  # ---- captive vs wild subset -----------------------------------------------------
  sel <- cfg$cw_selected_groups
  metadata_sub <- ctx$metadata_sub
  metadata_cw <- metadata_sub %>% filter(cw_familydiet %in% sel) %>%
    mutate(cw_familydiet = factor(cw_familydiet, levels = sel))
  metadata_cw <- as.data.frame(metadata_cw)
  rownames(metadata_cw) <- metadata_cw$index
  common_samples <- intersect(colnames(ctx$otu_table_original), rownames(metadata_cw))
  otu_mat_cw <- as.matrix(t(ctx$otu_table_original[, common_samples]))
  otu_mat_cw <- otu_mat_cw[, colSums(otu_mat_cw) > 0]
  common_taxa <- intersect(colnames(otu_mat_cw), rownames(ctx$taxonomy_df))
  otu_mat_cw <- otu_mat_cw[, common_taxa]
  meta_df_cw <- as.data.frame(metadata_cw[rownames(otu_mat_cw), ])
  rownames(meta_df_cw) <- rownames(otu_mat_cw)
  physeq_cw <- phyloseq(otu_table(otu_mat_cw, taxa_are_rows = FALSE),
                        tax_table(as.matrix(ctx$taxonomy_df[common_taxa, , drop = FALSE])),
                        sample_data(meta_df_cw),
                        phy_tree(keep.tip(ctx$tree_file, common_taxa)))
  print(table(sample_data(physeq_cw)$cw_familydiet))
  dists_cw <- beta_distances(physeq_cw)

  plot_beta_cw <- function(dist_mat, title) {
    ord <- ordinate(physeq_cw, method = "PCoA", distance = dist_mat)
    plot_ordination(physeq_cw, ord, color = "cw_familydiet", shape = "cw_familydiet") +
      geom_point(size = 1.5, alpha = 0.8) +
      stat_ellipse(aes(fill = cw_familydiet), geom = "polygon", alpha = 0.1, level = 0.95) +
      theme_bw() + labs(title = title) +
      scale_color_manual(values = cw_familydiet_colors) +
      scale_fill_manual(values = cw_familydiet_colors) +
      scale_shape_manual(values = cw_familydiet_shapes) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
            axis.title = element_text(size = 10, face = "bold"), axis.text = element_text(size = 8),
            legend.position = "none")
  }
  p_bray <- plot_beta_cw(dists_cw$bray, titles[["bray"]])
  p_wu <- plot_beta_cw(dists_cw$wunifrac, titles[["wunifrac"]])
  p_u <- plot_beta_cw(dists_cw$unifrac, titles[["unifrac"]])
  nm <- "Captive/Wild + Bat Family + Diet"
  p_bray <- p_bray +
    scale_color_manual(name = nm, values = cw_familydiet_colors) +
    scale_fill_manual(name = nm, values = cw_familydiet_colors) +
    scale_shape_manual(name = nm, values = cw_familydiet_shapes) +
    theme(legend.position = "right", legend.title = element_text(size = 10, face = "bold"),
          legend.text = element_text(size = 10))
  legend_cw <- cowplot::get_legend(p_bray + theme(legend.position = "right"))
  beta_cw <- ggarrange(p_bray, p_wu, p_u, ncol = 3, nrow = 1, common.legend = TRUE,
                       legend = "right", legend.grob = legend_cw)
  save_plot(beta_cw, "beta_cw_familydiet", out, 16, 6, cfg, bg = "white")

  metadata_cw2 <- data.frame(sample_data(physeq_cw))
  beta_group_stats(dists_cw, metadata_cw2, "cw_familydiet", cfg,
                   file.path(stat_dir, "beta_cw_familydiet_permadisp.csv"),
                   file.path(stat_dir, "beta_cw_familydiet_permanova_global.csv"),
                   file.path(stat_dir, "beta_cw_familydiet_pairwise_summary.csv"))
  invisible(dists)
}
