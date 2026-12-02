# =============================================================================
# STEP rf
# Random forest (caret, 5-fold CV, CLR genus abundance):
#  - confusion matrix (counts, all samples, supplemental)
#  - confusion matrix (ratios) for Family_Diet and cw_familydiet in multi-diet
#    bioprojects + model performance + misclassified samples
#  - per-class binary RF variable importance + CLR boxplots (CLR_genus_*)
#  - ternary plots
# Source : working script 4357-6009 (160) / 3141-4787 (250)
# =============================================================================

confusion_ratio_plot <- function(cm_data, levels_order, xlab, ylab, title = "") {
  valid <- intersect(levels_order, unique(cm_data$Reference))
  cm_data$Reference <- factor(cm_data$Reference, levels = valid)
  cm_data$Prediction <- factor(cm_data$Prediction, levels = valid)
  ggplot(cm_data, aes(x = Reference, y = Prediction, fill = Ratio)) +
    geom_tile(color = "white", linewidth = 0.6) +
    geom_text(aes(label = Label), color = ifelse(cm_data$Ratio > 0.5, "black", "white"), size = 5, fontface = "bold") +
    scale_fill_viridis_c(name = "Ratio", labels = function(x) sprintf("%.2f", x)) +
    labs(x = xlab, y = ylab, title = title) + theme_minimal(base_size = 14) +
    theme(plot.margin = ggplot2::margin(t = 20, r = 10, b = 10, l = 10, unit = "pt"), panel.grid = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1, face = "bold"), axis.text.y = element_text(face = "bold"),
          axis.title.x = element_text(size = 14, face = "bold"), axis.title.y = element_text(size = 14, face = "bold"),
          legend.title = element_text(face = "bold"))
}

#' RF on multi-diet bioprojects for a grouping column (Family_Diet or cw_familydiet)
rf_multi_confusion <- function(data, group, cfg, levels_order, xlab, ylab, perf_file) {
  tab_bp <- table(data[[group]], data$bioproject)
  in_multi <- names(which(rowSums(tab_bp > 0) >= cfg$rf_min_bioprojects))
  min_count <- names(which(table(data[[group]]) >= cfg$rf_min_diet_samples))
  data_f <- data[data[[group]] %in% intersect(in_multi, min_count), ]
  data_multi <- data_f[data_f$bioproject %in% cfg$multi_diet_bp, ]
  cnt <- table(data_multi[[group]])
  data_multi <- data_multi[data_multi[[group]] %in% names(cnt[cnt >= cfg$rf_min_diet_samples]), ]
  cat("RF (", group, "): samples", nrow(data), "->", nrow(data_multi), "| groups:",
      paste(sort(unique(data_multi[[group]])), collapse = ", "), "\n")

  clr <- genus_clr(data_multi, rarefy_depth = cfg$rarefaction_depth, seed = cfg$seed)
  rf_data <- cbind(setNames(data.frame(factor(data_multi[[group]])), group), as.data.frame(clr))
  colnames(rf_data) <- make.unique(colnames(rf_data))
  rf_data[[group]] <- as.factor(rf_data[[group]])

  set.seed(cfg$seed)
  rf_model <- train(as.formula(paste(group, "~ .")), data = rf_data, method = "rf",
                    trControl = trainControl(method = "cv", number = 5, classProbs = TRUE, savePredictions = "final"),
                    ntree = 500, importance = TRUE, metric = "Accuracy")
  pr <- rf_model$pred
  cm_data <- as.data.frame(table(Prediction = factor(pr$pred, levels = levels(pr$obs)), Reference = pr$obs)) %>%
    group_by(Reference) %>% mutate(Total = sum(Freq), Ratio = Freq / Total, Label = sprintf("%.2f", Ratio)) %>% ungroup()
  p <- confusion_ratio_plot(cm_data, levels_order, xlab, ylab)

  res <- rf_model$results
  res$Best_Model <- ifelse(res$mtry == rf_model$bestTune$mtry, "TRUE", "FALSE")
  write.csv(res, perf_file, row.names = FALSE)
  list(plot = p, model = rf_model, data_multi = data_multi, cm = cm_data)
}

export_misclassified <- function(model, original_data, group, out_file, cw = FALSE) {
  pr <- model$pred
  if ("mtry" %in% colnames(pr)) pr <- pr[pr$mtry == model$bestTune$mtry, ]
  mis <- pr[pr$pred != pr$obs, ]
  if (nrow(mis) == 0) { message("No misclassified samples."); return(NULL) }
  os <- original_data[mis$rowIndex, ]
  out <- if (!cw) {
    data.frame(SampleID = rownames(os), Observed_Family_Diet = mis$obs, Predicted_Family_Diet = mis$pred,
               bat_family = os$bat_family, Diet_type = os$Diet_type, Bioproject = os$bioproject,
               captive_wild = os$captive_wild, Sample_Type = os$sample_type, stringsAsFactors = FALSE)
  } else {
    data.frame(SampleID = rownames(os), Observed_cw_familydiet = mis$obs, Predicted_cw_familydiet = mis$pred,
               bat_family = os$bat_family, Diet_type = os$Diet_type, Bioproject = os$bioproject,
               SampleID = os$index, captive_wild = os$captive_wild, Sample_Type = os$sample_type,
               stringsAsFactors = FALSE)
  }
  # NOTE: the first SampleID column is the row number (tibble rownames), as in
  # the old files; the sample accession is `index` (SampleID.1 in the cw file).
  write.csv(out, out_file, row.names = FALSE)
  out
}

step_rf <- function(cfg, ctx) {
  out <- cfg$out_dir
  stat_dir <- dir_create(out, "statistics")
  data <- ctx$data

  # ---- confusion matrix counts, all samples (supplemental) --------------------------
  {
    md <- data.frame(SampleID = data$index, Family_Diet = factor(make.names(data$Family_Diet)))
    ab <- data[, grep("d__Bacteria", colnames(data))]; rownames(ab) <- md$SampleID
    ext <- function(s) if (grepl("g__", s)) gsub(".*;g__([^;]+).*", "\\1", s) else if (grepl("f__", s)) gsub(".*;f__([^;]+).*", "\\1", s) else NA
    nm <- sapply(colnames(ab), ext)
    abf <- t(rowsum(t(ab), group = nm, na.rm = TRUE)); abf <- abf[, !is.na(colnames(abf))]
    rf_data <- cbind(Family_Diet = md$Family_Diet, as.data.frame(t(apply(abf, 1, clr_transform))))
    rf_data$Family_Diet <- as.factor(rf_data$Family_Diet)
    set.seed(123)
    m <- train(Family_Diet ~ ., data = rf_data, method = "rf",
               trControl = trainControl(method = "cv", number = 5, classProbs = TRUE, savePredictions = "final"),
               ntree = 500, importance = TRUE, metric = "Accuracy")
    cvp <- m$pred
    cm <- confusionMatrix(factor(cvp$pred, levels = levels(rf_data$Family_Diet)),
                          factor(cvp$obs, levels = levels(rf_data$Family_Diet)))
    cm_df <- as.data.frame(cm$table)
    write.csv(m$results, file.path(stat_dir, "rf_model_performance_familydiet_counts_all.csv"), row.names = FALSE)
    p_counts <- ggplot(cm_df, aes(Reference, Prediction, fill = Freq)) + geom_tile(color = "white", linewidth = 0.6) +
      geom_text(aes(label = Freq), color = ifelse(cm_df$Freq > max(cm_df$Freq) * 0.5, "black", "white"), size = 5, fontface = "bold") +
      scale_fill_viridis_c(name = "Count") + labs(x = "Expected Diet", y = "Predicted Diet", title = "") +
      theme_minimal(base_size = 14) +
      theme(plot.margin = ggplot2::margin(t = 20, r = 10, b = 10, l = 10, unit = "pt"), panel.grid = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"), axis.text.y = element_text(face = "bold"),
            axis.title = element_text(face = "bold"), legend.title = element_text(face = "bold"))
    save_plot(p_counts, "confusion_matrix_familydiet_counts", out, 10, 8, cfg)
  }

  # ---- bioprojects with >1 Family_Diet ----------------------------------------------
  bp_summary <- data %>% group_by(bioproject, Family_Diet) %>% summarise(n_samples = n(), .groups = "drop") %>%
    group_by(bioproject) %>%
    summarise(n_family_diet = n_distinct(Family_Diet),
              family_diet_groups = paste(sort(unique(Family_Diet)), collapse = ", "),
              total_samples = sum(n_samples)) %>% arrange(desc(n_family_diet))
  multi_bp <- bp_summary %>% filter(n_family_diet > 1)
  write_csv(multi_bp, file.path(stat_dir, "confmat_bioprojects_multi_family_diet.csv"))
  derived <- sort(multi_bp$bioproject); configured <- sort(cfg$multi_diet_bp)
  if (!identical(derived, configured)) {
    warning("Configured multi_diet_bp (", paste(configured, collapse = ", "),
            ") differs from bioprojects with >1 Family_Diet in the data (", paste(derived, collapse = ", "), ")")
  }

  # ---- Family_Diet RF in multi-diet bioprojects ------------------------------------------
  fd <- rf_multi_confusion(data, "Family_Diet", cfg, family_diet_levels, "Expected Family-Diet", "Predicted Family-Diet",
                           file.path(stat_dir, "rf_model_performance_familydiet_multi.csv"))
  save_plot(fd$plot, "confusion_matrix_familydiet_multi", out, 10, 8, cfg)
  stash_plot(cfg, fd$plot, "conf_mat_plot_familydiet_multi")
  write.csv(fd$cm, file.path(stat_dir, "confusion_matrix_familydiet_multi_table.csv"), row.names = FALSE)
  export_misclassified(fd$model, fd$data_multi, "Family_Diet",
                       file.path(stat_dir, "misclassified_samples_familydiet_multidiet.csv"))

  cw <- rf_multi_confusion(data, "cw_familydiet", cfg, cw_familydiet_levels, "Expected cw-Family-Diet",
                           "Predicted cw-Family-Diet", file.path(stat_dir, "rf_model_performance_cwfamilydiet_multi.csv"))
  save_plot(cw$plot, "confusion_matrix_cwfamilydiet_multi", out, 10, 8, cfg)
  write.csv(cw$cm, file.path(stat_dir, "confusion_matrix_cwfamilydiet_multi_table.csv"), row.names = FALSE)
  export_misclassified(cw$model, cw$data_multi, "cw_familydiet",
                       file.path(stat_dir, "misclassified_samples_cwfamilydiet_multidiet.csv"), cw = TRUE)

  # ---- variable importance (binary RF per Family_Diet) + CLR boxplots ---------------------
  df_multi <- data %>% filter(bioproject %in% cfg$multi_diet_bp)
  clr_sub <- genus_clr(df_multi, rarefy_depth = cfg$rarefaction_depth, seed = cfg$seed)
  rf_data_sub <- cbind(Family_Diet = factor(df_multi$Family_Diet), as.data.frame(clr_sub))
  colnames(rf_data_sub) <- make.unique(colnames(rf_data_sub))
  rf_data_sub$Family_Diet <- as.factor(rf_data_sub$Family_Diet)
  set.seed(cfg$seed)
  rf_final <- train(Family_Diet ~ ., data = rf_data_sub, method = "rf",
                    trControl = trainControl(method = "cv", number = 5, classProbs = TRUE, savePredictions = "final"),
                    ntree = 500, importance = TRUE, metric = "Accuracy")
  print(rf_final)
  write.csv(rf_final$results, file.path(stat_dir, "rf_model_performance_familydiet_allgroups_multibp.csv"), row.names = FALSE)

  importance_long <- bind_rows(lapply(levels(rf_data_sub$Family_Diet), function(fdc) {
    y <- factor(ifelse(rf_data_sub$Family_Diet == fdc, fdc, paste0("Not_", fdc)))
    x <- rf_data_sub %>% select(-Family_Diet)
    set.seed(cfg$seed)
    rb <- randomForest(x = x, y = y, ntree = 500, importance = TRUE)
    imp <- randomForest::importance(rb, type = 1, scale = TRUE)   # MuMIn also exports importance()
    data.frame(Taxa = rownames(imp), Importance = imp[, 1], Family_Diet = fdc)
  }))
  clr_long <- rf_data_sub %>% pivot_longer(cols = -Family_Diet, names_to = "Taxa", values_to = "CLR")
  winner <- clr_long %>% group_by(Taxa, Family_Diet) %>% summarise(MeanCLR = mean(CLR), .groups = "drop") %>%
    group_by(Taxa) %>% slice_max(order_by = MeanCLR, n = 1) %>% ungroup() %>% select(Taxa, Winner_Family_Diet = Family_Diet)
  importance_long <- importance_long %>% left_join(winner, by = "Taxa") %>%
    mutate(Family_Diet = factor(Family_Diet, levels = family_diet_levels),
           Winner_Family_Diet = factor(Winner_Family_Diet, levels = family_diet_levels))
  write.csv(importance_long, file.path(stat_dir, "rf_binary_importance_familydiet_genus.csv"), row.names = FALSE)

  taxa_order <- importance_long %>% group_by(Taxa) %>% summarise(MaxImportance = max(Importance), .groups = "drop") %>%
    slice_max(order_by = MaxImportance, n = 20, with_ties = FALSE) %>% arrange(desc(MaxImportance)) %>% pull(Taxa)
  rev_order <- rev(taxa_order)
  imp_top <- importance_long %>% filter(Taxa %in% taxa_order) %>% mutate(Taxa = factor(Taxa, levels = rev_order))
  clr_top <- clr_long %>% filter(Taxa %in% taxa_order) %>%
    mutate(Taxa = factor(Taxa, levels = rev_order), Family_Diet = factor(Family_Diet, levels = family_diet_levels),
           CLR = as.numeric(CLR))

  clr_panel <- function(imp, clr, cols, legend_rows) {
    p1 <- ggplot(imp, aes(x = Importance, y = Taxa, fill = Family_Diet)) +
      geom_col(position = position_dodge(width = 0.8), width = 0.7) + scale_fill_manual(values = cols) +
      labs(x = "Mean Decrease Accuracy", y = "Genus") + theme_classic(base_size = 14) +
      theme(axis.text.y = element_text(face = "italic", size = 12, color = "black"),
            axis.title = element_text(face = "bold"), legend.position = "none")
    p2 <- ggplot(clr, aes(x = CLR, y = Taxa, fill = Family_Diet, color = Family_Diet)) +
      geom_boxplot(outlier.size = 0.5, outlier.alpha = 0.5, width = 0.7, alpha = 0.7) +
      scale_fill_manual(values = cols) + scale_color_manual(values = cols) +
      labs(x = "CLR Abundance", y = NULL) + theme_classic(base_size = 14) +
      theme(axis.text.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
            axis.title = element_text(face = "bold"), legend.position = "none")
    leg <- cowplot::get_legend(
      ggplot(imp, aes(x = Importance, y = Taxa, fill = Family_Diet)) + geom_col() +
        scale_fill_manual(values = cols, name = "Bat Family + Diet") +
        guides(fill = guide_legend(nrow = legend_rows, byrow = TRUE)) +
        theme(legend.position = "bottom", legend.text = element_text(size = 12),
              legend.title = element_text(size = 12, face = "bold"), legend.key.size = unit(1, "cm")))
    (p1 + p2) / leg + plot_layout(heights = c(10, 2))
  }
  CLR_all <- clr_panel(imp_top, clr_top, family_diet_colors, 4)
  save_plot(CLR_all, "CLR_genus_all_diets", out, 16, 10, cfg)
  mfd <- cfg$multi_family_diet
  CLR_multi <- clr_panel(imp_top %>% filter(Family_Diet %in% mfd), clr_top %>% filter(Family_Diet %in% mfd),
                         family_diet_colors[names(family_diet_colors) %in% mfd], 2)
  save_plot(CLR_multi, "CLR_genus_multi_diets", out, 16, 10, cfg)
  stash_plot(cfg, CLR_multi, "CLR_combined_genus_multi")

  # ---- ternary plots --------------------------------------------------------------------------
  pure_arth <- c("Miniopteridae_Arthropod", "Rhinolophidae_Arthropod", "Vespertilionidae_Arthropod")
  df_long <- rf_data_sub %>% rownames_to_column("sample_id") %>% filter(Family_Diet %in% mfd) %>%
    pivot_longer(cols = -c(sample_id, Family_Diet), names_to = "genus", values_to = "clr_value") %>%
    filter(!grepl("uncultured", genus, ignore.case = TRUE)) %>%
    mutate(abundance = exp(clr_value), taxonomic_group = factor(Family_Diet, levels = mfd)) %>%
    select(sample_id, genus, abundance, taxonomic_group)
  plot_data_diet <- df_long %>% group_by(genus, taxonomic_group) %>%
    summarise(mean_abundance = mean(abundance), .groups = "drop") %>%
    pivot_wider(names_from = taxonomic_group, values_from = mean_abundance, values_fill = 0, names_expand = TRUE) %>%
    mutate(Arthropod = Miniopteridae_Arthropod + Rhinolophidae_Arthropod + Vespertilionidae_Arthropod,
           Fruit_Arthropod = Phyllostomidae_Fruit_Arthropod, Fish_Arthropod = Noctilionidae_Fish_Arthropod,
           total = Arthropod + Fruit_Arthropod + Fish_Arthropod,
           Arthropod_prop = Arthropod / total, Fruit_Arthropod_prop = Fruit_Arthropod / total,
           Fish_Arthropod_prop = Fish_Arthropod / total) %>%
    filter(total > 0) %>% slice_max(order_by = total, n = 20, with_ties = FALSE)
  plot_data_family <- df_long %>% filter(taxonomic_group %in% pure_arth) %>%
    mutate(taxonomic_group = factor(taxonomic_group, levels = pure_arth)) %>%
    group_by(genus, taxonomic_group) %>% summarise(mean_abundance = mean(abundance), .groups = "drop") %>%
    pivot_wider(names_from = taxonomic_group, values_from = mean_abundance, values_fill = 0, names_expand = TRUE) %>%
    mutate(total_pure_arthropod = Miniopteridae_Arthropod + Rhinolophidae_Arthropod + Vespertilionidae_Arthropod,
           Miniopteridae_prop = Miniopteridae_Arthropod / total_pure_arthropod,
           Rhinolophidae_prop = Rhinolophidae_Arthropod / total_pure_arthropod,
           Vespertilionidae_prop = Vespertilionidae_Arthropod / total_pure_arthropod) %>%
    filter(total_pure_arthropod > 0) %>% slice_max(order_by = total_pure_arthropod, n = 20, with_ties = FALSE)
  write.csv(plot_data_diet, file.path(stat_dir, "ternary_diet_proportions.csv"), row.names = FALSE)
  write.csv(plot_data_family, file.path(stat_dir, "ternary_family_proportions.csv"), row.names = FALSE)

  all_genera <- union(plot_data_diet$genus, plot_data_family$genus)
  gcol <- setNames(colorRampPalette(brewer.pal(9, "Set1"))(length(all_genera)), all_genera)
  hit <- intersect(names(custom_genus_colors), names(gcol)); gcol[hit] <- custom_genus_colors[hit]
  tt <- theme_rgbw() + theme(tern.axis.arrow.show = FALSE, tern.axis.text = element_blank(),
                             tern.axis.ticks = element_blank(), legend.position = "none", plot.title = element_blank(),
                             plot.margin = unit(c(0.3, 2.4, 0.8, 1.6), "cm"),   # wider so "Fish + Arthropod" is not clipped
                             tern.panel.grid.major = element_line(color = "gray80", linewidth = 0.5),
                             tern.panel.grid.minor = element_line(color = "gray90", linewidth = 0.25))
  ax <- theme(tern.axis.title.L = element_text(color = "black", face = "bold", size = 12, hjust = 0, vjust = 1.6),   # horizontal corner labels so long family names are not clipped
              tern.axis.title.T = element_text(color = "black", face = "bold", size = 12),
              tern.axis.title.R = element_text(color = "black", face = "bold", size = 12, hjust = 1, vjust = 1.6))
  ternary_diet <- ggtern(plot_data_diet, aes(x = Arthropod_prop, y = Fruit_Arthropod_prop, z = Fish_Arthropod_prop, fill = genus)) +
    geom_point(size = 6, alpha = 0.8, shape = 21, color = "black") + scale_fill_manual(values = gcol, name = "Genus") +
    scale_L_continuous(name = "Arthropod") + scale_T_continuous(name = "Fruit + Arthropod") +
    scale_R_continuous(name = "Fish + Arthropod") + tt + ax
  ternary_family <- ggtern(plot_data_family, aes(x = Miniopteridae_prop, y = Rhinolophidae_prop, z = Vespertilionidae_prop, fill = genus)) +
    geom_point(size = 6, alpha = 0.8, shape = 21, color = "black") + scale_fill_manual(values = gcol, name = "Genus") +
    scale_L_continuous(name = "Miniopteridae") + scale_T_continuous(name = "Rhinolophidae") +
    scale_R_continuous(name = "Vespertilionidae") + tt + ax
  shared_legend <- cowplot::get_legend(ternary_diet +
    theme(legend.position = "bottom", legend.text = element_text(size = 12, face = "italic"),
          legend.title = element_text(size = 14, face = "bold"), legend.key.size = unit(0.4, "cm")) +
    guides(fill = guide_legend(ncol = 5, byrow = TRUE, override.aes = list(size = 4))))
  ternary_combined <- gridExtra::arrangeGrob(
    gridExtra::arrangeGrob(ggplotGrob(ternary_diet), ggplotGrob(ternary_family), grid::nullGrob(), ncol = 3, widths = c(1, 1, 0.12)),   # spacer keeps the right axis title inside the figure
    shared_legend, ncol = 1, heights = c(1, 0.25))
  save_plot(ternary_combined, "ternary_plot_combined_panel", out, 14, 9, cfg)
  stash_plot(cfg, ternary_combined, "ternary_combined")
  invisible(NULL)
}
