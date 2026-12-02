# =============================================================================
# STEP lobocv : batch-effect check (predict bioproject), bioproject x group
#               heatmaps, leave-one-bioproject-out CV for Family_Diet and
#               cw_familydiet
# STEP shap   : RF on multi-diet bioprojects + fastshap per class + plots
# Source : batmicrobiome_shap_script_<ds>_20260820.R
# FIXES  : seeds added before rrarefy() and fastshap::explain() (none before);
#          160 script lacked cw_familydiet in metadata_df, so the cw LOBOCV
#          could not run for 160 (250 script had the fix) - fixed for both.
# =============================================================================

shap_base_data <- function(cfg, ctx) {
  data <- ctx$df_input
  metadata_df <- data.frame(SampleID = rownames(data), Family_Diet = factor(data$Family_Diet),
                            cw_familydiet = factor(data$cw_familydiet), stringsAsFactors = FALSE)
  # all samples rarefied, genus CLR (NOTE: no seed in the old script)
  clr <- genus_clr(data, rarefy_depth = cfg$rarefaction_depth, seed = cfg$seed)
  rownames(clr) <- metadata_df$SampleID
  list(data = data, metadata_df = metadata_df, clr = clr)
}

bioproject_heatmap <- function(data, group, title, xlab) {
  data %>% count(bioproject, .data[[group]]) %>%
    ggplot(aes(x = .data[[group]], y = bioproject, fill = n)) +
    geom_tile(color = "white") + geom_text(aes(label = n), fontface = "bold") +
    scale_fill_viridis_c(name = "N Samples") + labs(title = title, x = xlab, y = "Bioproject") +
    theme_bw() + theme(axis.text = element_text(size = 11), axis.text.x = element_text(angle = 45, hjust = 1),
                       plot.title = element_text(face = "bold"))
}

run_lobocv <- function(data, clr, groups_vec, group_name, seed) {
  multi_groups <- data %>% group_by(.data[[group_name]], bioproject) %>% summarise(n = n(), .groups = "drop") %>%
    group_by(.data[[group_name]]) %>% summarise(n_bioprojects = n_distinct(bioproject)) %>%
    filter(n_bioprojects > 1) %>% pull(1)
  data_multi <- data %>% filter(.data[[group_name]] %in% multi_groups)
  keep_idx <- which(groups_vec %in% multi_groups)
  y_all <- droplevels(as.factor(groups_vec[keep_idx]))
  X_all <- as.data.frame(clr[keep_idx, ])
  res <- list()
  for (bp in unique(data_multi$bioproject)) {
    tr <- which(data_multi$bioproject != bp); te <- which(data_multi$bioproject == bp)
    if (!all(unique(y_all[te]) %in% unique(y_all[tr]))) {
      message("Skipping ", bp, ": classes not represented in training set"); next
    }
    set.seed(seed)
    rf_tmp <- randomForest(x = X_all[tr, ], y = droplevels(y_all[tr]), ntree = 500, importance = TRUE)
    preds <- predict(rf_tmp, newdata = X_all[te, ])
    acc <- mean(preds == y_all[te])
    tb <- table(y_all[te])
    res[[bp]] <- data.frame(Bioproject = bp, N_test = length(te), Accuracy = round(acc, 3),
                            Diet_composition = paste(names(tb), tb, sep = "=", collapse = " | "))
    message(sprintf("%-20s | N=%d | Acc=%.3f", bp, length(te), acc))
  }
  list(results = bind_rows(res), data_multi = data_multi)
}

step_lobocv <- function(cfg, ctx) {
  out <- cfg$out_dir
  stat_dir <- dir_create(out, "statistics")
  b <- shap_base_data(cfg, ctx)
  data <- b$data; clr <- b$clr; md <- b$metadata_df

  # ---- batch-effect check: can bioproject be predicted? ----------------------------
  rf_bp <- cbind(Bioproject = factor(data$bioproject), as.data.frame(clr))
  colnames(rf_bp) <- make.unique(colnames(rf_bp))
  set.seed(cfg$seed)
  m_bp <- train(Bioproject ~ ., data = rf_bp, method = "rf",
                trControl = trainControl(method = "cv", number = 5, classProbs = TRUE, savePredictions = "final"),
                ntree = 500, importance = TRUE, metric = "Accuracy")
  write.csv(m_bp$results, file.path(stat_dir, "rf_model_bioproj_results.csv"), row.names = FALSE)

  hm <- bioproject_heatmap(data, "Family_Diet", "Distribution of the samples: Bioproject × Bat Family + Diet", "Bat Family + Diet")
  save_plot(hm, "distribution_bioprojectxfamilydiet", out, 12, 8, cfg, bg = "white")
  hm_cw <- bioproject_heatmap(data, "cw_familydiet", "Distribution of the samples: Bioproject × Captive/Wild Family Diet", "Family Diet")
  save_plot(hm_cw, "distribution_bioprojectxcw_familydiet", out, 10, 8, cfg, bg = "white")

  # ---- LOBOCV Family_Diet -------------------------------------------------------------
  lb <- run_lobocv(data, clr, md$Family_Diet, "Family_Diet", cfg$seed)
  lob <- lb$results
  multi_diet_bioproj <- lb$data_multi %>% group_by(bioproject) %>% summarise(n_classes = n_distinct(Family_Diet)) %>%
    filter(n_classes > 1) %>% pull(bioproject)
  w_all <- sum(lob$Accuracy * lob$N_test) / sum(lob$N_test)
  lm_ <- lob %>% filter(Bioproject %in% multi_diet_bioproj)
  w_multi <- sum(lm_$Accuracy * lm_$N_test) / sum(lm_$N_test)
  message("Weighted LOBOCV accuracy: all = ", round(w_all, 3), " | multi-diet = ", round(w_multi, 3))
  write.csv(lob, file.path(stat_dir, "rf_lobocv_results_multi.csv"), row.names = FALSE)
  write.csv(data.frame(analysis = "Family_Diet", weighted_acc_all = w_all, weighted_acc_multi_diet = w_multi),
            file.path(stat_dir, "rf_lobocv_weighted_accuracy_familydiet.csv"), row.names = FALSE)
  p_lob <- lob %>% mutate(multi_diet = Bioproject %in% multi_diet_bioproj,
                          label = paste0(Bioproject, "\n(N=", N_test, ", Acc=", round(Accuracy, 2), ")")) %>%
    ggplot(aes(x = reorder(label, Accuracy), y = Accuracy, fill = multi_diet)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = w_all, linetype = "dashed", color = "black", linewidth = 0.8) +
    geom_hline(yintercept = w_multi, linetype = "dashed", color = "red", linewidth = 0.8) +
    annotate("text", x = 1.5, y = w_all + cfg$lobocv_label_offset_all,
             label = paste0(round(w_all * 100, 2), "% (all bioprojects)"), color = "black", size = 3.5) +
    annotate("text", x = 1.5, y = w_multi + cfg$lobocv_label_offset_multi,
             label = paste0(round(w_multi * 100, 2), "% (multi-diet only)"), color = "red", size = 3.5) +
    scale_fill_manual(values = c("TRUE" = "#2E8B57", "FALSE" = "#D62728"),
                      labels = c("TRUE" = "Multi-diet", "FALSE" = "Mono-diet"), name = "") +
    coord_flip(ylim = c(0, 1)) +
    labs(title = "LOBOCV Accuracy — Family_Diet Groups (Multi-Bioproject)", x = NULL, y = "Accuracy") +
    theme_bw(base_size = 12) + theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
  save_plot(p_lob, "contribution_per_bioproj_multi", out, 12, 8, cfg)

  # ---- LOBOCV cw_familydiet ---------------------------------------------------------------
  lbc <- run_lobocv(data, clr, md$cw_familydiet, "cw_familydiet", cfg$seed)
  lobc <- lbc$results
  wc_all <- sum(lobc$Accuracy * lobc$N_test) / sum(lobc$N_test)
  lcm <- lobc %>% filter(!Bioproject %in% cfg$mono_diet_bioproj)
  wc_multi <- sum(lcm$Accuracy * lcm$N_test) / sum(lcm$N_test)
  message("Weighted cw LOBOCV accuracy: all = ", round(wc_all, 3), " | excl. mono-diet = ", round(wc_multi, 3))
  write.csv(lobc, file.path(stat_dir, "rf_lobocv_results_cwfamilydiet_multi.csv"), row.names = FALSE)
  write.csv(data.frame(analysis = "cw_familydiet", weighted_acc_all = wc_all, weighted_acc_excl_mono_diet = wc_multi),
            file.path(stat_dir, "rf_lobocv_weighted_accuracy_cwfamilydiet.csv"), row.names = FALSE)
  invisible(NULL)
}

step_shap <- function(cfg, ctx) {
  shap_dir <- dir_create(cfg$out_dir, "_SHAP")
  data_multi <- ctx$df_input %>% filter(bioproject %in% cfg$shap_multi_diet_bp)
  # NOTE: unrarefied counts here, as in the old SHAP script
  clr_sub <- genus_clr(data_multi, rarefy_depth = NULL)
  rf_data_sub <- cbind(Family_Diet = factor(data_multi$Family_Diet), as.data.frame(clr_sub))
  colnames(rf_data_sub) <- make.unique(colnames(rf_data_sub))
  rf_data_sub$Family_Diet <- droplevels(as.factor(rf_data_sub$Family_Diet))
  write.csv(rf_data_sub, file.path(shap_dir, "rf_data_sub.csv"), row.names = FALSE)

  set.seed(cfg$seed)
  rf_final <- train(Family_Diet ~ ., data = rf_data_sub, method = "rf",
                    trControl = trainControl(method = "cv", number = 5, classProbs = TRUE, savePredictions = "final"),
                    ntree = 500, importance = TRUE, metric = "Accuracy")
  print(rf_final)
  write.csv(rf_final$pred, file.path(shap_dir, "rf_cv_predictions.csv"), row.names = FALSE)
  write.csv(rf_final$results, file.path(shap_dir, "rf_model_performance_shap.csv"), row.names = FALSE)

  rf_model <- rf_final$finalModel
  X <- as.data.frame(rf_data_sub[, colnames(rf_data_sub) != "Family_Diet", drop = FALSE])
  colnames(X) <- rownames(rf_model$importance)
  stopifnot(ncol(X) == nrow(rf_model$importance))
  write.csv(X, file.path(shap_dir, "features.csv"), row.names = FALSE)

  classes <- levels(rf_data_sub$Family_Diet)
  for (cl in classes) {
    f <- file.path(shap_dir, paste0("shap_values_class_", cl, ".csv"))
    t0 <- Sys.time()
    pfun <- local({ cls <- cl; function(object, newdata) {
      newdata <- newdata[, rownames(object$importance), drop = FALSE]
      predict(object, newdata = newdata, type = "prob")[, cls] } })
    set.seed(cfg$seed)
    sv <- fastshap::explain(rf_model, X = X, pred_wrapper = pfun, nsim = cfg$shap_nsim)
    write.csv(as.data.frame(sv), f, row.names = FALSE)
    message("SHAP ", cl, " done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
  }

  shap_vis(cfg, shap_dir, classes)
}

shap_vis <- function(cfg, shap_dir, classes) {
  X <- as.matrix(read_csv(file.path(shap_dir, "features.csv"), show_col_types = FALSE))
  imp_classes <- cfg$shap_classes_for_importance
  shap_importance <- data.frame(Feature = colnames(X))
  shap_mats <- list()
  for (cl in classes) {
    m <- as.matrix(read_csv(file.path(shap_dir, paste0("shap_values_class_", cl, ".csv")), show_col_types = FALSE))
    shap_mats[[cl]] <- m
    shap_importance[[cl]] <- colMeans(abs(m))
  }
  shap_importance$Mean_SHAP <- rowMeans(shap_importance[, imp_classes])
  shap_importance <- shap_importance %>% arrange(desc(Mean_SHAP))
  write.csv(shap_importance, file.path(shap_dir, "shap_feature_importance.csv"), row.names = FALSE)

  p_top <- shap_importance %>% slice_head(n = 20) %>%
    pivot_longer(cols = all_of(imp_classes), names_to = "Class", values_to = "SHAP") %>%
    ggplot(aes(x = reorder(Feature, Mean_SHAP), y = SHAP, fill = Class)) +
    geom_col(position = "dodge", width = 0.7) + coord_flip() + scale_fill_manual(values = family_diet_colors) +
    labs(title = "Top 20 Features by Mean |SHAP| Value", x = "Genus", y = "Mean |SHAP| Value", fill = "Family_Diet") +
    theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(face = "italic"))
  save_plot(p_top, "shap_top20_features", shap_dir, 10, 8, cfg)

  class_colors <- family_diet_colors[imp_classes]
  titles <- c(Miniopteridae_Arthropod = "Miniopteridae — Arthropod",
              Noctilionidae_Fish_Arthropod = "Noctilionidae — Fish + Arthropod",
              Phyllostomidae_Fruit_Arthropod = "Phyllostomidae — Fruit + Arthropod",
              Rhinolophidae_Arthropod = "Rhinolophidae — Arthropod",
              Vespertilionidae_Arthropod = "Vespertilionidae — Arthropod")
  bees <- lapply(imp_classes, function(cl) {
    sv_importance(shapviz(shap_mats[[cl]], X = X), kind = "beeswarm") + ggtitle(titles[[cl]]) +
      theme(plot.title = element_text(color = class_colors[[cl]], face = "bold"))
  })
  shap_bar <- bind_rows(lapply(imp_classes, function(cl)
    as.data.frame(shap_mats[[cl]]) %>% summarise(across(everything(), ~ mean(abs(.)))) %>% mutate(Class = cl))) %>%
    pivot_longer(cols = -Class, names_to = "Feature", values_to = "Mean_SHAP")
  top_features <- shap_bar %>% group_by(Feature) %>% summarise(Total = sum(Mean_SHAP), .groups = "drop") %>%
    arrange(desc(Total)) %>% slice(1:20) %>% pull(Feature)
  shap_feature <- ggplot(shap_bar %>% filter(Feature %in% top_features),
                         aes(x = reorder(Feature, Mean_SHAP), y = Mean_SHAP, fill = Class)) +
    geom_col(position = "dodge") + coord_flip() + theme_minimal(base_size = 12) +
    labs(title = "Top 20 Features by Mean |SHAP| Across All Diet Groups", x = "Feature", y = "Mean |SHAP|", fill = "Family_Diet") +
    scale_fill_manual(values = class_colors) +
    theme(legend.position = "right", legend.title = element_text(face = "bold"),
          plot.title = element_text(hjust = 0.5, face = "bold"), axis.text.y = element_text(face = "italic"))
  ggsave(file.path(shap_dir, "shap_features_bar_all_diets.pdf"), shap_feature, width = 14, height = 8, dpi = 300)
  composite_all <- (bees[[1]] | bees[[2]]) / (bees[[3]] | bees[[4]]) / (bees[[5]] | shap_feature) +
    plot_layout(heights = c(1, 1, 1.2))
  save_plot(composite_all, "shap_composite_all_diets", shap_dir, 14, 10, cfg)
  invisible(shap_importance)
}
