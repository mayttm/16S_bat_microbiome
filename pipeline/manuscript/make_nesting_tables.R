#!/usr/bin/env Rscript
# =============================================================================
# Build manuscript-ready supplementary tables (Word) from the `nesting` step
# (160 bp): diet x family cross-table, alpha model comparison + LRTs,
# beta sequential PERMANOVA / model comparison.
#   Rscript manuscript/make_nesting_tables.R
# Output: output/160/_LMM/supplementary_tables_diet_family_nesting_DRAFT.docx
# Table numbers are placeholders (SA, SB, SC) until M decides the numbering.
# =============================================================================
suppressPackageStartupMessages({ library(officer); library(flextable); library(dplyr) })
a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
root <- if (length(f)) normalizePath(file.path(dirname(f), ".."), winslash = "/") else getwd()
st <- file.path(root, "output", "160", "_LMM", "statistics")
rd <- function(x) read.csv(file.path(st, x), check.names = FALSE, stringsAsFactors = FALSE)
fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3)))
perm_p <- function(p) formatC(p, format = "f", digits = 4)   # permutation p (9,999 perms: minimum 0.0001)
style <- function(ft) {
  ft %>% theme_booktabs() %>% fontsize(size = 9, part = "all") %>% font(fontname = "Arial", part = "all") %>%
    bold(part = "header") %>% autofit() %>% set_table_properties(layout = "autofit")
}

# ---- Table SA: cross-table -----------------------------------------------------
ct <- rd("nesting_diet_by_family_crosstab.csv")
fam <- setdiff(names(ct), c("Diet_type", "n_families", "n_samples"))
ct_out <- ct %>% rename(`Diet type` = Diet_type, `No. of families` = n_families, `Total samples` = n_samples)
ct_out[fam] <- lapply(ct_out[fam], function(x) ifelse(x == 0, "–", as.character(x)))
tA <- style(flextable(ct_out))

# ---- Table SB: alpha model comparison + LRT --------------------------------------
am <- rd("nesting_alpha_model_comparison.csv")
lab <- c(Covariates_only = "Covariates only", Diet = "Diet type", Family = "Bat family",
         Family_plus_Diet = "Bat family + diet type", Family_Diet = "Phylogeny-diet (bat family × diet type)")
mt <- c(lmerModLmerTest = "LMM", lmerMod = "LMM", glmerMod = "GLMM (Poisson)", betareg = "Beta regression")
amo <- am %>% transmute(Metric = response, Model = mt[model_type], Predictors = lab[model], k = n_par,
                        AIC = sprintf("%.2f", AIC), `ΔAIC` = sprintf("%.2f", delta_AIC),
                        `Marginal / pseudo R²` = sprintf("%.3f", R2_marginal_or_pseudo),
                        `Conditional R²` = ifelse(is.na(R2_conditional), "–", sprintf("%.3f", R2_conditional)))
tB1 <- style(flextable(amo)) %>% merge_v(j = c("Metric", "Model"))
lrt <- rd("nesting_alpha_lrt.csv") %>% filter(Df > 0)
lrto <- lrt %>% transmute(Metric = response, Comparison = test,
                          `Reduced model` = lab[reduced], `Full model` = lab[full],
                          `χ²` = sprintf("%.2f", Chisq), df = Df, `P-value` = fmt_p(p_value))
tB2 <- style(flextable(lrto)) %>% merge_v(j = "Metric")

# ---- Table SC: beta ---------------------------------------------------------------------
sq <- rd("nesting_beta_sequential_permanova.csv")
mc <- rd("nesting_beta_model_comparison.csv")
term_lab <- c(Diet_type = "Diet type", bat_family = "Bat family")
sqo <- sq %>% transmute(`Distance metric` = Distance,
  Test = ifelse(Entered == "first", paste(term_lab[Term], "(after covariates)"),
                paste(term_lab[Term], "(after covariates and", ifelse(Term == "Diet_type", "bat family)", "diet type)"))),
  df = Df, `R²` = sprintf("%.3f", R2), F = sprintf("%.2f", F), `P-value` = perm_p(`Pr(>F)`))
sqo <- sqo[order(sqo$`Distance metric`, grepl("after covariates and", sqo$Test)), ]
tC1 <- style(flextable(sqo)) %>% merge_v(j = "Distance metric")
mco <- mc %>% transmute(`Distance metric` = Distance, Predictors = lab[model], df = Df,
                        `Model R²` = sprintf("%.3f", R2_model),
                        `R² beyond covariates` = sprintf("%.3f", R2_beyond_covariates),
                        F = sprintf("%.2f", F), `P-value` = perm_p(p_value))
tC2 <- style(flextable(mco)) %>% merge_v(j = "Distance metric")

cov_txt <- "All models included sample type, habitat and captivity status as covariates."
doc <- read_docx() %>%
  body_add_par("DRAFT supplementary tables: separating bat family (phylogeny) and diet (160 bp dataset)", style = "heading 1") %>%
  body_add_par(paste("Generated", format(Sys.Date()), "from pipeline step 'nesting'. PERMANOVA p-values from 9,999 permutations."), style = "Normal") %>%
  body_add_par("Table SA. Number of samples in each diet type (rows) and bat family (columns) in the 160 bp dataset. Most diet types occur in a single bat family, but arthropodophagous diets occur in six families and fish-arthropod and fruit-flower diets in two, so diet type is only partly nested within bat family.", style = "Normal") %>%
  body_add_flextable(tA) %>% body_add_break() %>%
  body_add_par(paste("Table SB. Comparison of alpha diversity models with diet type, bat family, both, or the combined phylogeny-diet variable (160 bp dataset).",
                     cov_txt, "Shannon diversity: linear mixed-effects model (LMM); observed richness: Poisson generalized linear mixed-effects model (GLMM); both with BioProject as a random intercept and fitted by maximum likelihood. Simpson index: beta regression (Smithson-Verkuilen transformed), for which models containing diet type did not converge. k, number of estimated parameters; ΔAIC, difference from the lowest AIC per metric; marginal and conditional R² after Nakagawa & Schielzeth (pseudo-R² for beta regression). The bat family + diet type and phylogeny-diet models are equivalent parameterisations with identical fit. Lower part: likelihood ratio tests of whether each factor explains variation beyond the other."), style = "Normal") %>%
  body_add_flextable(tB1) %>% body_add_par("", style = "Normal") %>% body_add_flextable(tB2) %>% body_add_break() %>%
  body_add_par(paste("Table SC. Permutational multivariate analysis of variance (PERMANOVA) separating bat family and diet type (160 bp dataset). Upper part: sequential (type I) PERMANOVA with terms entered in both orders, so the second-entered term shows the variation explained after accounting for the other. Lower part: R² of models with diet type, bat family, both, or the combined phylogeny-diet variable.",
                     cov_txt, "BioProject was used as a blocking factor (permutations restricted within BioProject)."), style = "Normal") %>%
  body_add_flextable(tC1) %>% body_add_par("", style = "Normal") %>% body_add_flextable(tC2)
out <- file.path(root, "output", "160", "_LMM", "supplementary_tables_diet_family_nesting_DRAFT.docx")
print(doc, target = out)
cat("Written:", out, "\n")
