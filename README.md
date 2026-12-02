# 16S_bat_microbiome

Code and data for **"Phylogeny, diet, and captivity jointly structure the bat gut microbiome: a multi-dataset 16S rRNA analysis across 35 bat species."**

Project page: https://mayttm.github.io/16S_bat_microbiome/

> Manuscript in preparation. Results here have not yet been peer reviewed.

## What this is

Nine 16S rRNA BioProjects spanning dietary guilds and continents, analysed as a single
batch-corrected dataset: 35 bat species, seven dietary guilds, seven countries, and 557
(160 bp) / 556 (250 bp) samples. One BioProject was generated for this study from
*Eumops floridanus* and *Tadarida brasiliensis* and is deposited in NCBI SRA under
[PRJNA1436627](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1436627). The eight
previously published BioProjects are listed with accessions in Table S1 of the
supplementary material.

## Repository layout

| Path | Contents |
| --- | --- |
| `pipeline/` | **The current downstream analysis.** One entry point (`run_pipeline.R`) regenerates every manuscript table and figure. See [`pipeline/README.md`](pipeline/README.md). |
| `shell_scripts/1_biosample_download/` | ENA download, file moves, renaming |
| `shell_scripts/2_biosample_pre-processing/` | Pair merging, Cutadapt, FASTQ checks and cleaning, metadata prep |
| `shell_scripts/3_biosample_processing/` | QIIME 2 pipeline (Cutadapt, Deblur, filtering, rarefaction, core metrics), SILVA 138 classifier, ConQuR |
| `shell_scripts/biosample_lists/` | BioSample accession lists used for download |
| `R_scripts/` | The earlier hand-run working scripts, kept for provenance. Superseded by `pipeline/`. |
| `data/metadata_excel/`, `data/metadata_txt/` | Sample metadata for the 160 bp, 250 bp and V3-V4 datasets |
| `data/otu_tables/160bp/`, `250bp/` | Corrected and uncorrected OTU tables and taxonomy |
| `output/` | Merged taxa-metadata tables and processed pathogen matrices |
| `docs/` | Source of the project page |

Read lengths are kept in parallel throughout: 160 bp captures community-level patterns,
250 bp improves genus-level resolution, and comparing the two is how read-length
sensitivity is assessed.

## Analysis order

Upstream, once, in the shell:

1. `shell_scripts/1_biosample_download/` — retrieve raw reads from ENA
2. `shell_scripts/2_biosample_pre-processing/` — merge, trim primers, quality filter
3. `shell_scripts/3_biosample_processing/` — Deblur denoising, SILVA 138 taxonomy, ConQuR batch correction

Downstream, in R:

```bash
cd pipeline
Rscript run_pipeline.R                              # both datasets, all steps
Rscript run_pipeline.R --dataset 160 --steps rf     # one dataset, one step
```

Steps run in the order `prepare`, `alpha`, `beta`, `lmm`, `relabund`, `rf`,
`lobocv`, `shap`, `pathogen`, `figures`. `shap` is excluded from a routine rerun
because it takes about ten hours per dataset. Input paths are set in
`pipeline/config/config_common.R`.

## A note on the pathogen screening

The screening uses BLASTn against a curated panel of 44 genera with documented
pathogenic potential. Genus-level 16S data cannot separate pathogenic from commensal or
opportunistic strains. The results are detections of genera that contain pathogens, not
evidence of infection or of spillover risk, and need strain-level confirmation.

## Contact

Thanaporn Thongthum, University of Florida. Co-corresponding authors: Daniele Pietrucci
(daniele.pietrucci@unitus.it) and Carla N Mavian (cmavian@ufl.edu).
