# Downstream R pipeline (160 bp and 250 bp)

One command regenerates every manuscript table and figure from the
ConQuR-corrected OTU tables, `taxonomy.tsv`, `tree.nwk` and the sample metadata.
This replaces the earlier hand-run working scripts in [`../R_scripts/`](../R_scripts),
which are kept for provenance.

```bash
Rscript run_pipeline.R                              # both datasets, all steps
Rscript run_pipeline.R --dataset 160 --steps rf     # one dataset, one step
```

Steps: `prepare`, `alpha`, `beta`, `lmm`, `relabund`, `rf`, `lobocv`, `shap`,
`pathogen`, `figures`. The run logs to `logs/` and writes `sessionInfo.txt`
alongside the outputs.

SHAP is deliberately not part of a routine rerun — `fastshap` with `nsim = 50`
takes roughly 40 minutes per class, about 10 hours per dataset. Everything else
runs in about 20 minutes for the 250-bp dataset and about 80 minutes for 160 bp,
where the backward-elimination step accounts for most of the time:

```bash
Rscript run_pipeline.R --steps prepare,alpha,beta,lmm,relabund,rf,lobocv,figures
```

## Layout

```
pipeline/
  run_pipeline.R             entry point and step dispatch
  config/config_common.R     shared parameters (seeds, thresholds, permutations, groups)
  config/config_160.R        160-bp overrides
  config/config_250.R        250-bp overrides
  R/00_setup.R               packages, helpers, palettes, factor orders
  R/10_prepare.R             prepare   taxonomy aggregation, filtering, trait labels, rarefaction curves
  R/20_alpha.R               alpha     Shannon / Simpson / observed richness and their statistics
  R/30_beta.R                beta      Bray-Curtis and UniFrac distances, PERMANOVA, PERMDISP
  R/40_lmm.R                 lmm       backward elimination, variance partitioning, diet-family nesting tests
  R/50_relative_abundance.R  relabund  family- and genus-level relative abundance
  R/60_random_forest.R       rf        random forest on CLR genus abundance, importance, ternary plots
  R/70_lobocv_shap.R         lobocv, shap   leave-one-BioProject-out validation and SHAP values
  R/90_pathogen.R            pathogen  BLAST-based screening of the 44-genus panel
  R/91_pathogen_figure.R     pathogen  prevalence and abundance dot matrix
  R/80_figures.R             figures   composite manuscript figure panels
  manuscript/                scripts that write the supplementary tables from the outputs
```

## What each step does

1. **prepare** — aggregate ASVs to full taxonomy strings, drop Archaea, merge
   metadata for paired-read samples, drop duplicate count profiles and samples
   under 5,000 reads, derive `Diet_type`, `bat_family`, `Family_Diet` and
   `cw_familydiet`, and produce rarefaction curves and summary tables.
2. **alpha** — Shannon, Simpson and observed richness on the genus-level table
   rarefied to 5,000 reads (seed 1000); Kruskal-Wallis with pairwise Wilcoxon
   (Benjamini-Hochberg) and Dunn tests; captive versus wild subset.
3. **beta** — Bray-Curtis, weighted and unweighted UniFrac;
   PERMANOVA (`dist ~ Family_Diet + sample_type + captive_wild`, stratified by
   BioProject, marginal terms); PERMDISP; global and pairwise PERMANOVA.
4. **lmm** (160 bp) — backward elimination for α diversity (LMM, GLMM and beta
   regression) and β diversity (`adonis2`), for diet × family and for
   captivity × diet, with variance partitioning. Also tests whether diet and
   host family can be separated at all, by comparing nested α-diversity models
   with likelihood-ratio tests and by running sequential PERMANOVA in both
   term orders.
5. **relabund** — family- and genus-level relative abundance on the rarefied table.
6. **rf** — `caret` random forest with five-fold cross-validation on CLR-transformed
   genus abundance within the multi-diet BioProjects; per-class importance; ternary plots.
7. **lobocv / shap** — a BioProject-prediction check to quantify residual study
   signal, leave-one-BioProject-out cross-validation, and SHAP values per class.
8. **pathogen** — screens precomputed BLAST `nt` results (top 50 hits per read,
   retained at ≥97% identity, ≥90% coverage, e ≤ 1e-10 and ≥100 bp) against a
   curated panel of 44 genera with documented pathogenic potential, at genus and
   species level, producing heatmaps and prevalence tables. BLAST itself is not
   rerun by the pipeline. Relative abundance is expressed as pathogen reads over
   reads with a passing BLAST hit.
9. **figures** — assembles the composite manuscript figure panels.

Figures are written as JPEG, PDF and LZW-compressed TIFF.

## Inputs

`config/config_common.R` resolves input paths relative to the analysis root, and
nothing under the input directories is written to. The pipeline expects, per
read length:

| Input | Purpose |
| --- | --- |
| `otu_table_corrected_bioproj_primer.txt` | ConQuR-corrected counts (BioProject then primer group) |
| `otu_table_filtered_before_global_filter.txt`, `..._after_...` | filtering-stage tables for the read-count summaries |
| `taxonomy.tsv` | SILVA 138 assignments |
| `tree.nwk` | phylogeny for UniFrac |
| `metadata_<160\|250>_*.txt` | sample metadata and host traits |
| per-sample BLAST CSVs and slim metadata | pathogen screening |

Equivalent tables for the published datasets are in [`../data/`](../data), though
the directory names differ from the paths in `config_common.R`; adjust
`make_config()` to point at wherever you keep them. Upstream of this pipeline,
read download and processing through QIIME 2, Deblur, SILVA and ConQuR are in
[`../shell_scripts/`](../shell_scripts).

## Reproducibility notes

- Seeds are set for every step whose result depends on the random state,
  including the PERMANOVA permutation tests, `rrarefy()` and `fastshap::explain()`.
- PERMANOVA permutation counts are set in `config/config_common.R`
  (`permanova_global_perms`, `permanova_covariate_perms`,
  `permanova_elimination_perms`). Published results use 9,999; lowering them to
  999 makes a full rerun much faster and leaves R² values unchanged, since only
  the p-values are permutation-dependent.
- Captive/wild status is constant within a BioProject, so under
  `strata = bioproject` its PERMANOVA p-value is 1 by construction. The captivity
  results reported in the manuscript come from the backward-elimination models in
  step 4, not from the stratified covariate PERMANOVA.
- `adonis2(by = "margin")` does not test main effects that also appear in an
  interaction, which is why the elimination tables report interaction terms and
  model totals rather than main-effect p-values for `Diet_type` and `captive_wild`.
- Some statistics files are named `alpha_dietgroup_*` and `beta_dietgroup_*` but
  test `Family_Diet`; the names were kept so outputs line up 1:1 with the earlier
  working scripts.

## On the pathogen screening

Genus-level 16S data cannot separate pathogenic from commensal or opportunistic
strains. The screening outputs are detections of genera that contain pathogens.
They are not evidence of infection or of spillover risk, and they require
strain-level confirmation.
