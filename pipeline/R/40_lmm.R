# =============================================================================
# STEP lmm  (160 only; cfg$run_lmm)
# A) Alpha diversity backward elimination (LMM / GLMM / beta regression)
# B) Beta diversity backward elimination with adonis2 (by = "margin",
#    strata = bioproject): Analysis A Diet x Phylogeny, Analysis B Captivity x Diet
# C) Variance partitioning (supplementary)
# Source : working script 160, lines 694-1510 and 2469-3492  (Tables S11-S15)
#
# FIX vs working script: "Total R2" / "Final R2" / "Total explained" took
# R2[nrow - 1], which with by = "margin" is the *Residual* row. Here
# Model_R2 = 1 - Residual_R2 and Residual_R2 is reported alongside.
# =============================================================================

# ----------------------------------------------------------------------------- A
backward_elimination_pvalue <- function(response, data, alpha = 0.05) {
  data_clean <- data %>%
    select(all_of(response), Diet_type, bat_family, sample_type,
           habitat_level_1, captive_wild, bioproject) %>%
    drop_na() %>%
    mutate(across(where(is.factor), droplevels))
  cat("  Samples after cleaning:", nrow(data_clean), "\n")

  model_type <- case_when(response == "Simpson" ~ "beta",
                          response == "Observed" ~ "poisson",
                          TRUE ~ "gaussian")
  cat("  Model type:", model_type, "\n")

  if (model_type == "beta") {
    y_vals <- data_clean[[response]]
    n <- length(y_vals)
    data_clean[[paste0(response, "_original")]] <- y_vals
    data_clean[[response]] <- (y_vals * (n - 1) + 0.5) / n          # Smithson-Verkuilen
    if (min(data_clean[[response]]) <= 0 | max(data_clean[[response]]) >= 1) {
      data_clean[[response]] <- pmax(0.001, pmin(1 - 0.001, data_clean[[response]]))
    }
  }

  full_model <- NULL; full_formula <- NULL
  if (model_type == "beta") {
    attempts <- list(
      list(f = "~ Diet_type * bat_family + sample_type + habitat_level_1 + captive_wild", d = "Full interaction (Diet x Family)"),
      list(f = "~ Diet_type + bat_family + sample_type + habitat_level_1 + captive_wild", d = "Additive (Diet + Family)"),
      list(f = "~ Diet_type + sample_type + habitat_level_1 + captive_wild", d = "Diet + covariates"),
      list(f = "~ bat_family + sample_type + habitat_level_1 + captive_wild", d = "Family + covariates"),
      list(f = "~ sample_type + habitat_level_1 + captive_wild", d = "Covariates only")
    )
    for (i in seq_along(attempts)) {
      fml <- as.formula(paste(response, attempts[[i]]$f))
      cat("    Testing:", attempts[[i]]$d, "... ")
      full_model <- tryCatch({
        m <- betareg(fml, data = data_clean, link = "logit"); cat("OK, AIC =", round(AIC(m), 2), "\n"); m
      }, error = function(e) { cat("FAILED -", e$message, "\n"); NULL })
      if (!is.null(full_model)) {
        full_formula <- fml
        if (i == 4) {
          m_add <- tryCatch(betareg(as.formula(paste(response,
                     "~ bat_family + Diet_type + sample_type + habitat_level_1 + captive_wild")),
                     data = data_clean, link = "logit"), error = function(e) NULL)
          if (!is.null(m_add)) {
            p_val <- lrtest(full_model, m_add)[["Pr(>Chisq)"]][2]
            if (p_val < 0.05) {
              full_model <- m_add; full_formula <- formula(m_add)
              m_int <- tryCatch(betareg(as.formula(paste(response,
                         "~ bat_family * Diet_type + sample_type + habitat_level_1 + captive_wild")),
                         data = data_clean, link = "logit"), error = function(e) NULL)
              if (!is.null(m_int) && lrtest(m_add, m_int)[["Pr(>Chisq)"]][2] < 0.05) {
                full_model <- m_int; full_formula <- formula(m_int)
              }
            }
          }
        }
        break
      }
    }
  } else if (model_type == "poisson") {
    full_formula <- as.formula(paste(response,
      "~ Diet_type * bat_family + sample_type + habitat_level_1 + captive_wild + (1|bioproject)"))
    full_model <- tryCatch(
      glmer(full_formula, data = data_clean, family = poisson(link = "log"),
            control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))),
      error = function(e) { cat("    ERROR: Full Poisson model failed -", e$message, "\n"); NULL },
      warning = function(w) { cat("    WARNING:", w$message, "\n") })
  } else {
    full_formula <- as.formula(paste(response,
      "~ Diet_type * bat_family + sample_type + habitat_level_1 + captive_wild + (1|bioproject)"))
    full_model <- tryCatch(lmer(full_formula, data = data_clean, REML = FALSE),
                           error = function(e) { cat("    ERROR:", e$message, "\n"); NULL })
  }
  # NOTE (kept from working script): the poisson tryCatch returns the *warning
  # message* instead of a model when glmer warns; downstream then fails for
  # Observed. Reported in README.
  if (is.null(full_model) || !inherits(full_model, c("betareg", "merMod"))) {
    cat("  ALL MODEL ATTEMPTS FAILED for", response, "\n")
    return(NULL)
  }

  strip_re <- function(x) if (model_type != "beta") x[!grepl("\\|", x)] else x
  det_row <- function(step, action, tested = NA_character_, removed = NA_character_, fml_txt,
                      aic, delta = NA_real_, p = NA_real_, n_terms, ok = TRUE, err = NA_character_) {
    data.frame(step = step, action = action, term_tested = tested, term_removed = removed,
               current_formula = fml_txt, aic = aic, delta_aic = delta, p_value = p,
               n_terms = n_terms, fit_success = ok, error_msg = err, stringsAsFactors = FALSE)
  }
  initial_terms <- strip_re(attr(terms(full_formula), "term.labels"))
  details <- det_row("full", "Initial model", fml_txt = paste(deparse(full_formula), collapse = " "),
                     aic = AIC(full_model), delta = 0, n_terms = length(initial_terms))

  current_model <- full_model; current_formula <- full_formula; step_num <- 2
  fit_reduced <- function(fml) {
    if (model_type == "beta") betareg(fml, data = data_clean, link = "logit")
    else if (model_type == "poisson") suppressWarnings(glmer(fml, data = data_clean, family = poisson(link = "log"),
                 control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))))
    else lmer(fml, data = data_clean, REML = FALSE)
  }
  repeat {
    current_terms <- strip_re(attr(terms(current_formula), "term.labels"))
    cur_txt <- paste(deparse(current_formula), collapse = " ")
    if (length(current_terms) == 0) {
      details <- rbind(details, det_row(paste0("step", step_num), "Termination - no terms left",
                                        fml_txt = cur_txt, aic = AIC(current_model), delta = 0, n_terms = 0))
      break
    }
    removal <- list()
    for (term in current_terms) {
      remaining <- current_terms[current_terms != term]
      rhs <- if (length(remaining) == 0) "1" else paste(remaining, collapse = " + ")
      fml <- as.formula(paste(response, "~", rhs, if (model_type != "beta") "+ (1|bioproject)" else ""))
      red <- tryCatch(fit_reduced(fml), error = function(e) NULL)
      if (is.null(red)) {
        details <- rbind(details, det_row(paste0("step", step_num), "Test removal", tested = term,
                                          fml_txt = cur_txt, aic = NA_real_, n_terms = length(current_terms),
                                          ok = FALSE, err = "Model fitting failed"))
        next
      }
      anova_error <- NULL
      p_val <- if (model_type == "beta") {
        tryCatch(lmtest::lrtest(red, current_model)[["Pr(>Chisq)"]][2],
                 error = function(e) { anova_error <<- e$message; NA })
      } else {
        tryCatch(suppressWarnings(anova(red, current_model, refit = FALSE))[["Pr(>Chisq)"]][2],
                 error = function(e) { anova_error <<- e$message; NA })
      }
      cat(sprintf("    without %-28s p = %s | AIC = %.2f | delta = %.2f\n", term,
                  ifelse(is.na(p_val), "NA", sprintf("%.4f", p_val)), AIC(red), AIC(red) - AIC(current_model)))
      removal[[term]] <- list(model = red, formula = fml, aic = AIC(red), p_value = p_val)
      details <- rbind(details, det_row(paste0("step", step_num), "Test removal", tested = term,
                                        fml_txt = cur_txt, aic = AIC(red), delta = AIC(red) - AIC(current_model),
                                        p = ifelse(is.na(p_val), NA_real_, p_val), n_terms = length(remaining),
                                        err = ifelse(is.null(anova_error), NA_character_, anova_error)))
    }
    if (length(removal) == 0) {
      details <- rbind(details, det_row(paste0("step", step_num), "Termination - no valid models",
                                        fml_txt = cur_txt, aic = AIC(current_model), delta = 0, n_terms = length(current_terms)))
      break
    }
    p_values <- sapply(removal, function(x) x$p_value); p_values[is.na(p_values)] <- -Inf
    valid <- p_values[p_values > -Inf]
    if (length(valid) == 0) {
      details <- rbind(details, det_row(paste0("step", step_num), "Termination - all comparisons failed",
                                        fml_txt = cur_txt, aic = AIC(current_model), delta = 0, n_terms = length(current_terms)))
      break
    }
    if (all(valid < alpha)) {
      details <- rbind(details, det_row(paste0("step", step_num), "Termination - all terms significant",
                                        fml_txt = cur_txt, aic = AIC(current_model), delta = 0, n_terms = length(current_terms)))
      break
    }
    term_to_remove <- names(which.max(p_values))
    best <- removal[[term_to_remove]]
    cat("  -> REMOVING:", term_to_remove, "| p =", round(best$p_value, 4), "\n")
    details <- rbind(details, det_row(paste0("step", step_num), "Term removed", removed = term_to_remove,
                                      fml_txt = paste(deparse(best$formula), collapse = " "), aic = best$aic,
                                      delta = best$aic - AIC(current_model), p = best$p_value,
                                      n_terms = length(strip_re(attr(terms(best$formula), "term.labels")))))
    current_model <- best$model; current_formula <- best$formula; step_num <- step_num + 1
    if (step_num > 20) break
  }

  if (model_type %in% c("gaussian", "poisson")) {
    r2 <- tryCatch(r.squaredGLMM(current_model),
                   error = function(e) matrix(c(NA, NA), nrow = 1, dimnames = list(NULL, c("R2m", "R2c"))))
    r2_m <- r2[1, "R2m"]; r2_c <- r2[1, "R2c"]
  } else {
    r2_m <- summary(current_model)$pseudo.r.squared; r2_c <- NA
  }
  final_terms <- strip_re(attr(terms(formula(current_model)), "term.labels"))
  cat("  FINAL:", paste(deparse(formula(current_model)), collapse = " "), "| AIC:",
      round(AIC(current_model), 2), "| R2m:", round(r2_m, 3), "| R2c:", round(r2_c, 3), "\n")
  list(response = response, model_type = model_type, final_model = current_model,
       final_formula = formula(current_model), final_terms = final_terms,
       r2_marginal = r2_m, r2_conditional = r2_c, aic = AIC(current_model),
       elimination_details = details, data_clean = data_clean)
}

visualize_final_model <- function(res) {
  resp <- res$response; model <- res$final_model; mt <- res$model_type
  if (mt == "beta") {
    pd <- res$data_clean %>% mutate(fitted = fitted(model), residuals = residuals(model, type = "pearson"),
                                    observed = .data[[resp]])
  } else {
    mf <- model.frame(model)
    pd <- data.frame(observed = mf[[resp]], fitted = fitted(model),
                     residuals = if (mt == "poisson") residuals(model, type = "pearson") else residuals(model),
                     Diet_type = mf$Diet_type)
  }
  r2_text <- if (mt == "beta") sprintf("Pseudo-R2=%.3f", res$r2_marginal) else
    sprintf("R2(m)=%.3f | R2(c)=%.3f", res$r2_marginal, res$r2_conditional)
  title_text <- sprintf("%s (%s)\n%s\n%s | AIC=%.1f", resp, mt,
                        ifelse(length(res$final_terms) > 0, paste(res$final_terms, collapse = " + "), "Null"),
                        r2_text, AIC(model))
  p1 <- ggplot(pd, aes(fitted, observed, color = Diet_type)) + geom_point(size = 2, alpha = 0.6) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    scale_color_manual(values = diet_colors) + labs(title = "Observed vs Fitted", x = "Fitted Values", y = "Observed Values") +
    theme_minimal() + theme(legend.position = "none", plot.title = element_text(face = "bold"))
  p2 <- ggplot(pd, aes(Diet_type, observed, fill = Diet_type)) + geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.4, size = 1) + scale_fill_manual(values = diet_colors, guide = "none") +
    labs(title = "Distribution by Diet Type", x = NULL, y = resp) + theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(face = "bold"))
  p3 <- ggplot(pd, aes(fitted, residuals, color = Diet_type)) + geom_point(size = 2, alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_smooth(aes(group = 1), method = "loess", se = FALSE, color = "red", linewidth = 0.8) +
    scale_color_manual(values = diet_colors) + labs(title = "Residuals vs Fitted", x = "Fitted Values", y = "Residuals") +
    theme_minimal() + theme(legend.position = "none", plot.title = element_text(face = "bold"))
  p4 <- ggplot(pd, aes(sample = residuals)) + stat_qq(size = 2, alpha = 0.6, color = "steelblue") +
    stat_qq_line(linetype = "dashed", color = "gray50", linewidth = 0.8) +
    labs(title = "Q-Q Plot (Normality Check)", x = "Theoretical Quantiles", y = "Sample Quantiles") +
    theme_minimal() + theme(plot.title = element_text(face = "bold"))
  (p1 + p2) / (p3 + p4) + plot_annotation(title = title_text,
    theme = theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5)))
}

# ----------------------------------------------------------------------------- B
adonis_r2 <- function(m) {
  res <- m$R2[rownames(m) == "Residual"]
  c(model = 1 - res, residual = res)
}
adonis_terms <- function(m) setdiff(rownames(m), c("Residual", "Total"))

backward_elimination_beta <- function(dist_mat, metadata, dist_name, formula_string, alpha = 0.05,
                                      perms = 999, seed = 1000) {
  cat("\n", strrep("=", 78), "\nBACKWARD ELIMINATION -", dist_name, "\nFull formula: dist ~", formula_string,
      "| strata = bioproject | by = margin\n", strrep("=", 78), "\n", sep = "")
  fit <- function(f) { set.seed(seed)
    adonis2(as.formula(paste("dist_mat ~", f)), data = metadata, strata = metadata$bioproject,
            permutations = perms, by = "margin") }
  det <- function(step, action, removed = NA_character_, f, r2, delta = NA_real_, p = NA_real_, n) {
    data.frame(step = step, action = action, term_tested = NA_character_, term_removed = removed,
               current_formula = f, model_r2 = r2[["model"]], residual_r2 = r2[["residual"]],
               delta_model_r2 = delta, p_value = p, n_terms = n, stringsAsFactors = FALSE)
  }
  full_model <- fit(formula_string); print(full_model)
  cur_r2 <- adonis_r2(full_model)
  details <- det("full", "Initial model", f = formula_string, r2 = cur_r2, delta = 0,
                 n = length(adonis_terms(full_model)))
  cur_f <- formula_string; step_num <- 2
  repeat {
    m <- fit(cur_f)
    terms_now <- adonis_terms(m)
    p_values <- setNames(m$`Pr(>F)`[match(terms_now, rownames(m))], terms_now)
    r2_values <- setNames(m$R2[match(terms_now, rownames(m))], terms_now)
    if (length(terms_now) == 0) {
      details <- rbind(details, det(paste0("step", step_num), "Termination - no terms left", f = cur_f, r2 = cur_r2, delta = 0, n = 0)); break
    }
    for (i in seq_along(terms_now)) cat(sprintf("  %-40s R2 = %.4f | p = %s\n", terms_now[i], r2_values[i],
                                                ifelse(is.na(p_values[i]), "NA", sprintf("%.4f", p_values[i]))))
    pc <- p_values; pc[is.na(pc)] <- 1
    if (all(pc < alpha)) {
      details <- rbind(details, det(paste0("step", step_num), "Termination - all terms significant",
                                    f = cur_f, r2 = cur_r2, delta = 0, n = length(terms_now))); break
    }
    rm_term <- names(which.max(pc))
    keep <- setdiff(terms_now, rm_term)
    if (!grepl(":", rm_term)) {
      esc <- gsub("([.|()\\^{}+$*?]|\\[|\\])", "\\\\\\1", rm_term)
      keep <- setdiff(keep, grep(paste0("(^|:)", esc, "($|:)"), keep, value = TRUE))
    }
    cat("  -> REMOVING:", rm_term, "| p =", p_values[[rm_term]], "\n")
    if (length(keep) == 0) { new_f <- "1"; new_r2 <- c(model = 0, residual = 1) } else {
      new_f <- paste(keep, collapse = " + ")
      red <- tryCatch(fit(new_f), error = function(e) NULL)
      if (is.null(red)) { new_f <- "1"; new_r2 <- c(model = 0, residual = 1) } else new_r2 <- adonis_r2(red)
    }
    details <- rbind(details, det(paste0("step", step_num), "Term removed", removed = rm_term, f = new_f,
                                  r2 = new_r2, delta = new_r2[["model"]] - cur_r2[["model"]],
                                  p = p_values[[rm_term]], n = if (new_f == "1") 0 else length(keep)))
    cur_f <- new_f; cur_r2 <- new_r2; step_num <- step_num + 1
    if (step_num > 20 || new_f == "1") break
  }
  final_model <- NULL; final_terms <- character(0); primary <- "None"; fname <- "Null"
  if (cur_f != "1") {
    final_model <- fit(cur_f); print(final_model)
    final_terms <- adonis_terms(final_model)
    if (any(grepl(":", final_terms))) {
      primary <- "Interaction"; fname <- paste("With interactions:", paste(grep(":", final_terms, value = TRUE), collapse = ", "))
    } else {
      comp <- c(Diet = "Diet_type", Phylogeny = "bat_family", Captivity = "captive_wild",
                Habitat = "habitat_level_1", Sample_type = "sample_type")
      hit <- names(comp)[sapply(comp, function(x) any(grepl(x, final_terms)))]
      if (length(hit)) { primary <- paste(hit, collapse = " + "); fname <- primary }
    }
  }
  cat("FINAL:", cur_f, "| model R2 =", sprintf("%.4f", cur_r2[["model"]]),
      "| residual R2 =", sprintf("%.4f", cur_r2[["residual"]]), "\n")
  list(distance_metric = dist_name, final_model = final_model, final_formula = cur_f,
       final_terms = final_terms, final_r2 = cur_r2[["model"]], residual_r2 = cur_r2[["residual"]],
       primary_effect = primary, final_model_name = fname, elimination_details = details)
}

# ----------------------------------------------------------------------------- C
variance_partition_beta <- function(dist_mat, metadata, dist_name, perms = 999, seed = 1000) {
  uni <- function(v) { set.seed(seed)
    m <- adonis2(as.formula(paste("dist_mat ~", v)), data = metadata, strata = metadata$bioproject, permutations = perms)
    list(r2 = m$R2[1], p = m$`Pr(>F)`[1]) }
  ind <- list(diet = uni("Diet_type"), phylo = uni("bat_family"), captive = uni("captive_wild"), sample = uni("sample_type"))
  set.seed(seed)
  m2_full <- adonis2(dist_mat ~ Diet_type + bat_family + captive_wild + sample_type, data = metadata,
                     strata = metadata$bioproject, permutations = perms, by = "margin")
  print(m2_full)
  r2_full <- adonis_r2(m2_full)[["model"]]
  u <- function(t) m2_full$R2[rownames(m2_full) == t]
  set.seed(seed)
  m2_dp <- adonis2(dist_mat ~ Diet_type + bat_family, data = metadata, strata = metadata$bioproject,
                   permutations = perms, by = "margin")
  r2_dp_total <- adonis_r2(m2_dp)[["model"]]
  shared <- max(0, ind$diet$r2 + ind$phylo$r2 - r2_dp_total)
  vp <- data.frame(
    Component = c("Diet (unique)", "Phylogeny (unique)", "Captivity (unique)", "Sample type (unique)",
                  "Diet:Phylogeny (shared)", "Total explained", "Residual"),
    R2 = c(u("Diet_type"), u("bat_family"), u("captive_wild"), u("sample_type"), shared, r2_full, 1 - r2_full))
  vp$Percent <- vp$R2 * 100
  print(vp, row.names = FALSE, digits = 4)
  list(individual = ind, variance_partition = vp, full_model = m2_full)
}

step_lmm <- function(cfg, ctx) {
  if (!isTRUE(cfg$run_lmm)) { message("LMM step disabled for dataset ", cfg$dataset); return(invisible(NULL)) }
  lmm_dir <- dir_create(cfg$out_dir, "_LMM")
  lmm_stat <- dir_create(lmm_dir, "statistics")
  plot_dir <- dir_create(lmm_dir, "plots")

  # ---- A. alpha ------------------------------------------------------------------
  cm <- ctx$community_matrix
  shannon <- diversity(cm, index = "shannon"); simpson <- diversity(cm, index = "simpson"); observed <- specnumber(cm)
  model_data <- ctx$meta_df %>% mutate(
    bat_family = factor(bat_family), bat_genus = factor(taxonomic_genus), bioproject = factor(bioproject),
    captive_wild = factor(cw_assumed), habitat_level_1 = factor(habitat_level_1),
    sample_type = factor(sample_type), Diet_type = factor(Diet_type),
    Shannon = shannon[match(index, names(shannon))], Simpson = simpson[match(index, names(simpson))],
    Observed = observed[match(index, names(observed))])

  sink(file.path(lmm_stat, "alpha_elimination_results_diet_phylo.txt"), split = TRUE)
  alpha_results <- lapply(c("Shannon", "Simpson", "Observed"), function(r) {
    cat("\n=== ", r, " ===\n", sep = "")
    tryCatch(backward_elimination_pvalue(r, model_data), error = function(e) { cat("ERROR:", e$message, "\n"); NULL })
  })
  sink()
  names(alpha_results) <- c("Shannon", "Simpson", "Observed")
  alpha_results <- alpha_results[!sapply(alpha_results, is.null)]
  write.csv(bind_rows(lapply(alpha_results, function(r) r$elimination_details %>% mutate(response = r$response, model_type = r$model_type, .before = 1))),
            file.path(lmm_stat, "alpha_elimination_steps.csv"), row.names = FALSE)
  write.csv(bind_rows(lapply(alpha_results, function(r) data.frame(
              response = r$response, model_type = r$model_type,
              final_formula = paste(deparse(r$final_formula), collapse = " "),
              final_terms = paste(r$final_terms, collapse = " | "), AIC = r$aic,
              R2_marginal_or_pseudo = r$r2_marginal, R2_conditional = r$r2_conditional))),
            file.path(lmm_stat, "alpha_elimination_final_models.csv"), row.names = FALSE)
  for (r in names(alpha_results)) {
    tryCatch({
      p <- visualize_final_model(alpha_results[[r]])
      ggsave(file.path(plot_dir, paste0(r, "_diagnostics.pdf")), p, width = 12, height = 10)
      ggsave(file.path(plot_dir, paste0(r, "_diagnostics.jpg")), p, width = 12, height = 10, dpi = 300)
    }, error = function(e) message("Diagnostics plot failed for ", r, ": ", e$message))
  }

  # ---- B. beta elimination -------------------------------------------------------------
  dfile <- file.path(cfg$out_dir, "intermediate", "beta_distances.rds")
  dists <- if (file.exists(dfile)) readRDS(dfile) else beta_distances(ctx$physeq)
  metadata <- data.frame(sample_data(ctx$physeq))
  fA <- "Diet_type * bat_family + habitat_level_1 + captive_wild + sample_type"
  fB <- "captive_wild * Diet_type + bat_family + habitat_level_1 + sample_type"
  labs3 <- c(Bray = "Bray-Curtis", WUniFrac = "Weighted UniFrac", UniFrac = "Unweighted UniFrac")
  dl <- list(Bray = dists$bray, WUniFrac = dists$wunifrac, UniFrac = dists$unifrac)

  run_analysis <- function(fml, tag, txt) {
    sink(file.path(lmm_stat, txt), split = TRUE)
    on.exit(sink())
    lapply(setNames(names(dl), names(dl)), function(k)
      backward_elimination_beta(dl[[k]], metadata, paste0(labs3[[k]], " (", tag, ")"), fml, perms = cfg$permanova_elimination_perms, seed = cfg$seed))
  }
  elimA <- run_analysis(fA, "Analysis A", "beta_elimination_result_diet_phylo.txt")
  elimB <- run_analysis(fB, "Analysis B", "beta_elimination_result_diet_captivity.txt")

  summarise_elim <- function(el) bind_rows(lapply(names(el), function(k) data.frame(
    Distance_Metric = labs3[[k]], Final_Formula = el[[k]]$final_formula, Primary_Effect = el[[k]]$primary_effect,
    Final_Model_Name = el[[k]]$final_model_name, Final_R2 = el[[k]]$final_r2, Final_R2_Percent = el[[k]]$final_r2 * 100,
    Residual_R2 = el[[k]]$residual_r2, N_Terms_Retained = length(el[[k]]$final_terms),
    Terms_List = paste(el[[k]]$final_terms, collapse = " | "))))
  steps_elim <- function(el) bind_rows(lapply(names(el), function(k)
    el[[k]]$elimination_details %>% mutate(Distance_Metric = labs3[[k]], .before = 1)))
  final_stats <- function(el) bind_rows(lapply(names(el), function(k) {
    m <- el[[k]]$final_model; if (is.null(m)) return(NULL)
    md <- as.data.frame(m); n <- nrow(md) - 1
    data.frame(Distance_Metric = el[[k]]$distance_metric, Term = rownames(md)[1:n], Df = md$Df[1:n],
               SumOfSqs = md$SumOfSqs[1:n], R2 = md$R2[1:n], R2_Percent = md$R2[1:n] * 100,
               F_statistic = md$F[1:n], p_value = md$`Pr(>F)`[1:n], Significance = sig_stars(md$`Pr(>F)`[1:n]))
  }))
  fmA <- summarise_elim(elimA); fmB <- summarise_elim(elimB)
  write.csv(fmA, file.path(lmm_stat, "beta_ANALYSIS_A_diet_phylogeny_final_models.csv"), row.names = FALSE)
  write.csv(steps_elim(elimA), file.path(lmm_stat, "beta_ANALYSIS_A_elimination_steps.csv"), row.names = FALSE)
  write.csv(final_stats(elimA), file.path(lmm_stat, "beta_ANALYSIS_A_final_model_statistics.csv"), row.names = FALSE)
  write.csv(fmB, file.path(lmm_stat, "beta_ANALYSIS_B_captivity_diet_final_models.csv"), row.names = FALSE)
  write.csv(steps_elim(elimB), file.path(lmm_stat, "beta_ANALYSIS_B_elimination_steps.csv"), row.names = FALSE)
  write.csv(final_stats(elimB), file.path(lmm_stat, "beta_ANALYSIS_B_final_model_statistics.csv"), row.names = FALSE)

  # ---- C. variance partitioning ------------------------------------------------------
  sink(file.path(lmm_stat, "beta_variance_partitioning.txt"), split = TRUE)
  vp <- lapply(dl, function(d) variance_partition_beta(d, metadata, "", perms = cfg$permanova_elimination_perms, seed = cfg$seed))
  sink()
  vp_all <- bind_rows(lapply(names(vp), function(k) vp[[k]]$variance_partition %>% mutate(Distance_Metric = labs3[[k]], .before = 1)))
  write.csv(vp_all, file.path(lmm_stat, "beta_SUPPLEMENTARY_variance_partitioning.csv"), row.names = FALSE)
  ind <- bind_rows(lapply(names(vp), function(k) {
    i <- vp[[k]]$individual
    data.frame(Distance_Metric = labs3[[k]], Predictor = c("Diet", "Phylogeny", "Captivity", "Sample_type"),
               R2_Alone = c(i$diet$r2, i$phylo$r2, i$captive$r2, i$sample$r2),
               p_value = c(i$diet$p, i$phylo$p, i$captive$p, i$sample$p))
  })) %>% mutate(R2_Percent = R2_Alone * 100,
                 Significance = case_when(p_value < 0.001 ~ "***", p_value < 0.01 ~ "**", p_value < 0.05 ~ "*",
                                          p_value < 0.1 ~ ".", TRUE ~ "ns"))
  write.csv(ind, file.path(lmm_stat, "beta_SUPPLEMENTARY_individual_effects.csv"), row.names = FALSE)

  # ---- visualisations --------------------------------------------------------------------
  bar_theme <- theme_minimal() + theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
                                       plot.subtitle = element_text(size = 10, hjust = 0.5))
  pA <- ggplot(fmA, aes(Distance_Metric, Final_R2_Percent, fill = Primary_Effect)) +
    geom_col(color = "black", linewidth = 0.5, width = 0.7) +
    geom_text(aes(label = sprintf("%.1f%%\n%s", Final_R2_Percent, Primary_Effect)), vjust = -0.3, size = 3.5, fontface = "bold", lineheight = 0.9) +
    scale_fill_brewer(palette = "Set2", name = "Final Model") + ylim(0, max(fmA$Final_R2_Percent) * 1.2) +
    labs(title = "Analysis A: Diet x Phylogeny Interaction", subtitle = "Final models after backward elimination (alpha = 0.05)",
         x = "Distance Metric", y = "Variance Explained (%)") + bar_theme
  save_plot(pA, "beta_Fig1A_ANALYSIS_A_final_models", lmm_dir, 10, 7, cfg, bg = "white")
  pB <- ggplot(fmB, aes(Distance_Metric, Final_R2_Percent, fill = Primary_Effect)) +
    geom_col(color = "black", linewidth = 0.5, width = 0.7) +
    geom_text(aes(label = sprintf("%.1f%%\n%s", Final_R2_Percent, Primary_Effect)), vjust = -0.3, size = 3.5, fontface = "bold", lineheight = 0.9) +
    scale_fill_brewer(palette = "Set1", name = "Final Model") + ylim(0, max(fmB$Final_R2_Percent) * 1.2) +
    labs(title = "Analysis B: Captivity x Diet Interaction", subtitle = "Final models after backward elimination (alpha = 0.05)",
         x = "Distance Metric", y = "Variance Explained (%)") + bar_theme
  save_plot(pB, "beta_Fig1B_ANALYSIS_B_final_models", lmm_dir, 10, 7, cfg, bg = "white")
  vpd <- vp_all %>% filter(!Component %in% c("Total explained", "Residual")) %>%
    mutate(Component = factor(Component, levels = c("Diet (unique)", "Phylogeny (unique)", "Captivity (unique)",
                                                    "Sample type (unique)", "Diet:Phylogeny (shared)")))
  pV <- ggplot(vpd, aes(Distance_Metric, Percent, fill = Component)) +
    geom_col(position = "stack", color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.1f%%", Percent)), position = position_stack(vjust = 0.5), size = 3, color = "white", fontface = "bold") +
    scale_fill_manual(values = c("Diet (unique)" = "#1b9e77", "Phylogeny (unique)" = "#d95f02", "Captivity (unique)" = "#7570b3",
                                 "Sample type (unique)" = "#66a61e", "Diet:Phylogeny (shared)" = "#e7298a"), name = "Variance Component") +
    labs(title = "Beta Diversity: Variance Partitioning (Supplementary)", x = "Distance Metric", y = "Variance Explained (%)") + bar_theme
  save_plot(pV, "beta_Fig3_SUPPLEMENTARY_variance_partitioning", lmm_dir, 12, 7, cfg, bg = "white")

  invisible(list(alpha = alpha_results, A = elimA, B = elimB, vp = vp))
}

# =============================================================================
# STEP nesting (160 only; part of the LMM / backward-elimination section)
# Direct test of whether diet and bat family can be separated (is diet nested
# in / confounded with family?), replacing the uninformative elimination path.
#  A) alpha: LMM / GLMM / beta-regression model comparison with the same
#     covariates and (1|bioproject): Diet, Family, Family + Diet, Family_Diet
#     + likelihood-ratio tests (family beyond diet, diet beyond family)
#  B) beta: sequential PERMANOVA (by = "terms", strata = bioproject) in both
#     orders, and R2 of Diet / Family / Family + Diet / Family_Diet models
#  C) diet x family cross-table
# Added 2026-11-30 at M's request.
# =============================================================================
step_nesting <- function(cfg, ctx) {
  if (!isTRUE(cfg$run_lmm)) { message("Nesting tests disabled for dataset ", cfg$dataset); return(invisible(NULL)) }
  lmm_stat <- dir_create(cfg$out_dir, "_LMM", "statistics")
  cov <- "sample_type + habitat_level_1 + captive_wild"
  specs <- c(Covariates_only = "1", Diet = "Diet_type", Family = "bat_family",
             Family_plus_Diet = "bat_family + Diet_type", Family_Diet = "Family_Diet")

  cm <- ctx$community_matrix
  shannon <- diversity(cm, index = "shannon"); simpson <- diversity(cm, index = "simpson"); observed <- specnumber(cm)
  md <- ctx$meta_df %>% mutate(
    bat_family = factor(bat_family), bioproject = factor(bioproject), captive_wild = factor(cw_assumed),
    habitat_level_1 = factor(habitat_level_1), sample_type = factor(sample_type), Diet_type = factor(Diet_type),
    Family_Diet = factor(paste(bat_family, Diet_type, sep = "_")),
    Shannon = shannon[match(index, names(shannon))], Simpson = simpson[match(index, names(simpson))],
    Observed = observed[match(index, names(observed))]) %>%
    select(Shannon, Simpson, Observed, Diet_type, bat_family, Family_Diet, sample_type,
           habitat_level_1, captive_wild, bioproject) %>% drop_na() %>% droplevels()
  n <- nrow(md)
  md$Simpson_sv <- (md$Simpson * (n - 1) + 0.5) / n          # Smithson-Verkuilen, as in the elimination

  # ---- C. cross-table ----------------------------------------------------------
  ct <- as.data.frame.matrix(table(md$Diet_type, md$bat_family))
  ct <- cbind(Diet_type = rownames(ct), ct, n_families = rowSums(ct > 0), n_samples = rowSums(ct))
  write.csv(ct, file.path(lmm_stat, "nesting_diet_by_family_crosstab.csv"), row.names = FALSE)
  print(ct)

  # ---- A. alpha model comparison ---------------------------------------------------
  fit_alpha <- function(resp, rhs) {
    f_fixed <- paste(rhs, "+", cov)
    if (resp == "Simpson") {
      betareg(as.formula(paste("Simpson_sv ~", f_fixed)), data = md, link = "logit")
    } else if (resp == "Observed") {
      suppressWarnings(glmer(as.formula(paste("Observed ~", f_fixed, "+ (1|bioproject)")), data = md,
                             family = poisson(link = "log"),
                             control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))))
    } else {
      suppressWarnings(lmer(as.formula(paste("Shannon ~", f_fixed, "+ (1|bioproject)")), data = md, REML = FALSE))
    }
  }
  n_dropped <- function(m) {
    if (inherits(m, "betareg")) return(sum(is.na(coef(m))))
    X <- model.matrix(m); ncol(X) - length(lme4::fixef(m))
  }
  alpha_rows <- list(); lrt_rows <- list()
  for (resp in c("Shannon", "Simpson", "Observed")) {
    mods <- lapply(specs, function(s) tryCatch(fit_alpha(resp, s), error = function(e) { message(resp, " ", s, ": ", e$message); NULL }))
    for (k in names(mods)) {
      m <- mods[[k]]; if (is.null(m)) next
      r2 <- if (inherits(m, "betareg")) c(summary(m)$pseudo.r.squared, NA) else
        tryCatch(as.numeric(r.squaredGLMM(m)[1, c("R2m", "R2c")]), error = function(e) c(NA, NA))
      alpha_rows[[length(alpha_rows) + 1]] <- data.frame(
        response = resp, model_type = class(m)[1], model = k,
        formula = paste(resp, "~", specs[[k]], "+", cov, if (resp != "Simpson") "+ (1|bioproject)" else ""),
        n_par = attr(logLik(m), "df"), logLik = as.numeric(logLik(m)), AIC = AIC(m), BIC = BIC(m),
        R2_marginal_or_pseudo = r2[1], R2_conditional = r2[2], coefs_dropped_rank_deficient = n_dropped(m))
    }
    lrt <- function(small, big, label) {
      if (is.null(mods[[small]]) || is.null(mods[[big]])) return(NULL)
      t <- if (resp == "Simpson") lmtest::lrtest(mods[[small]], mods[[big]]) else anova(mods[[small]], mods[[big]], refit = FALSE)
      p <- t[["Pr(>Chisq)"]][2]; chi <- t[["Chisq"]][2]; df <- t[["Df"]][2]
      data.frame(response = resp, test = label, reduced = small, full = big, Chisq = chi, Df = df, p_value = p)
    }
    lrt_rows <- c(lrt_rows, list(
      lrt("Diet", "Family_plus_Diet", "Does family add beyond diet?"),
      lrt("Family", "Family_plus_Diet", "Does diet add beyond family?"),
      lrt("Covariates_only", "Diet", "Diet vs covariates only"),
      lrt("Covariates_only", "Family", "Family vs covariates only"),
      lrt("Family_plus_Diet", "Family_Diet", "Family_Diet combination beyond additive family + diet")))
  }
  alpha_tab <- bind_rows(alpha_rows) %>% group_by(response) %>% mutate(delta_AIC = AIC - min(AIC)) %>% ungroup()
  write.csv(alpha_tab, file.path(lmm_stat, "nesting_alpha_model_comparison.csv"), row.names = FALSE)
  write.csv(bind_rows(lrt_rows), file.path(lmm_stat, "nesting_alpha_lrt.csv"), row.names = FALSE)
  print(alpha_tab); print(bind_rows(lrt_rows))

  # ---- B. beta: sequential PERMANOVA + model R2 ------------------------------------------
  dfile <- file.path(cfg$out_dir, "intermediate", "beta_distances.rds")
  dists <- if (file.exists(dfile)) readRDS(dfile) else beta_distances(ctx$physeq)
  meta <- data.frame(sample_data(ctx$physeq))
  meta$Family_Diet <- paste(meta$bat_family, meta$Diet_type, sep = "_")
  labs3 <- c(bray = "Bray-Curtis", wunifrac = "Weighted UniFrac", unifrac = "Unweighted UniFrac")
  seq_rows <- list(); mod_rows <- list()
  for (k in names(dists)) {
    dist_mat <- dists[[k]]
    for (ord in list(c("bat_family", "Diet_type"), c("Diet_type", "bat_family"))) {
      set.seed(cfg$seed)
      a <- adonis2(as.formula(paste("dist_mat ~", cov, "+", paste(ord, collapse = " + "))), data = meta,
                   strata = meta$bioproject, permutations = cfg$permanova_covariate_perms, by = "terms")
      ad <- as.data.frame(a) %>% rownames_to_column("Term")
      seq_rows[[length(seq_rows) + 1]] <- ad %>% filter(Term %in% ord) %>%
        mutate(Distance = labs3[[k]], Order = paste(c("covariates", ord), collapse = " -> "),
               Entered = ifelse(Term == ord[2], "second (adjusted for the other)", "first"), .before = 1)
    }
    for (s in names(specs)) {
      set.seed(cfg$seed)
      a <- adonis2(as.formula(paste("dist_mat ~", specs[[s]], "+", cov)), data = meta,
                   strata = meta$bioproject, permutations = cfg$permanova_covariate_perms, by = NULL)
      mod_rows[[length(mod_rows) + 1]] <- data.frame(Distance = labs3[[k]], model = s,
        formula = paste("dist ~", specs[[s]], "+", cov), Df = a$Df[1], R2_model = a$R2[1], F = a$F[1], p_value = a$`Pr(>F)`[1])
    }
  }
  seq_tab <- bind_rows(seq_rows)
  mod_tab <- bind_rows(mod_rows) %>% group_by(Distance) %>%
    mutate(R2_beyond_covariates = R2_model - R2_model[model == "Covariates_only"]) %>% ungroup()
  write.csv(seq_tab, file.path(lmm_stat, "nesting_beta_sequential_permanova.csv"), row.names = FALSE)
  write.csv(mod_tab, file.path(lmm_stat, "nesting_beta_model_comparison.csv"), row.names = FALSE)
  print(seq_tab); print(mod_tab)
  invisible(list(alpha = alpha_tab, seq = seq_tab, models = mod_tab))
}
