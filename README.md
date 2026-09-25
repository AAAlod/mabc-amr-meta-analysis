# MABC antimicrobial resistance meta-analysis code

This repository contains the R analysis and figure-generation code for the systematic review submitted to the *Journal of Global Antimicrobial Resistance*. It contains no study-level or endpoint-level data. The required input is Supplementary file 2 submitted with the revised article.

## Software

The validated workflow used R 4.6.1 on Windows. Principal package versions were `lme4` 2.0-1, `metafor` 5.0-1, `clubSandwich` 0.7.0, `meta` 8.5-0, `dplyr` 1.2.1, `readxl` 1.4.5, and `openxlsx` 4.2.8.1. `R/00_setup.R` lists all R packages. The optional figure scripts use Python with `openpyxl` and `Pillow`.

## Input supplied to reviewers

Download Supplementary file 2 from the revised submission and save it as `input/Supplementary_file_2_Revised.xlsx` in this repository. This is the only data file required. The `input/` directory is excluded from Git. The script checks the file's SHA-256 before analysis. The workbook contains the analysis-ready `Analysis_Endpoints` and `Study_Covariates` sheets alongside the reviewer-facing data and result sheets. It contains 2,603 endpoint records, 189 publications and 188 study records.

## Run order

From the repository root, install the packages listed in `R/00_setup.R`, then run:

```r
source("run_analysis.R")
source("run_targeted_extension_repair_20260920.R")
```

The scripts create `output/`, `tables/`, `logs/`, and `figures/` locally. They do not download input data. The targeted entry point invokes the base extension and applies the documented result-row fallback. The model, inclusion rules, sensitivity definitions and parameters are unchanged from the validated analysis.

To check Supplementary file 2 before the full run, use `Rscript tests/test_supplement_input_schema.R` and `python tests/test_locked_payload.py`. The static code test `python tests/test_static_requirements.py` requires no data.

## Methods represented in the code

Primary proportions use binomial-normal multilevel GLMMs with related-report cluster and cohort random intercepts where supported. Complete S/I/R categories are analyzed separately. The code includes clarithromycin reading-time and subspecies analyses, sensitivity restrictions, sampling-midpoint and *massiliense*-composition moderators, and country-level summaries of published evidence. The AMK unclear-breakpoint group is descriptive only. The restricted subspecies analysis excludes identification by rpoB, hsp65 or erm(41) alone.

## Citation and license

The code is licensed under MIT (`LICENSE`). Cite the associated manuscript; the final journal citation will be added after publication. Supplementary file 2 is provided to editors and reviewers with the revised submission and is not included in this repository before publication.
