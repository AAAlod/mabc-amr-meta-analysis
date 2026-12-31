# Antimicrobial resistance in clinical Mycobacterium abscessus complex isolates

This repository contains the scripts for the second revision of the systematic review and multilevel meta-analysis. The study data are supplied separately in Supplementary file 2.

## Software

Install R with dplyr, lme4, metafor and digest. Make Rscript available on PATH or set RSCRIPT to its full path. Use Python 3.12 without optimization flags. The input workbook must match the SHA-256 digest in `input.sha256`. Saving the file in Excel may change its digest.

## Execution

Place the original workbook in the parent directory and run this command from the code directory.

    python run.py ../Supplementary_file_2_Revised.xlsx results

The output directory must be new. The optional --figures flag additionally uses Pillow and Arial fonts (or set DEJAVU=1 for DejaVu Sans with its Bold and Oblique variants). It regenerates statistical graphics, including the study selection diagram.

Reference environment for the statistical analysis: R 4.6.1, lme4 2.0-6, Matrix 1.7-5, metafor 5.0-1, dplyr 1.2.1 and digest 0.6.39 on Windows. Package versions and optimizer implementations may affect the handling of near-zero variance components. Check sessionInfo.txt if the run differs.

## Input and analysis workflow

run.py checks the workbook against input.sha256. workbook.py extracts stored values from the fixed worksheet layout with the Python standard library. Analysis_Endpoints contains eligible data. Candidate_results also includes observations used only in alternative scenarios or retained solely for audit. The analysis uses the recorded eligibility flags, matched-reading restrictions, overlap pairs and alternative counts. Historical input and R1 crosswalks are for reference.

reproduce.R recalculates sampling midpoints and runs models.R, 03_primary_glmm.R, 06_subspecies.R and extended.R. Model fitting uses the input observations. Reference sheets are used for checks. The run verifies model membership, selected structure, estimates, uncertainty intervals, heterogeneity and moderator outputs. summaries.py computes category coverage and the descriptive study-level reading comparison. Missing values remain missing. Failed models have no reported estimate. optimizer_checks.csv records optimizer diagnostics for successful model paths. Two exploratory site fits (site_CIP and site_SXT) are expected to be unavailable. Other changes in the failure set stop verification.

The Scenario_ID field fixes analysis codes independently of bibliographic display numbers. Source_publications and Canonical_Study_ID determine each observation’s links. Ref_display is used for figure labels only.

## Outputs

- estimates.csv reports eligible and fitted counts. R_or_events changes with the outcome. k denotes fitted results. n_independent_studies counts study identifiers without asserting independence of individual isolates. model_ids.csv records the actual analysis sets. Alternative_counts.csv contains scenario-specific substitutions.
- Main, category, timed and identification-restricted analyses correspond to the workbook synthesis sheets. For the separate category models use the drug code followed by _S, _I, _R or _NS. full_ indicates the initial eligible set and matched_ the subset used for comparison with multinomial.csv. The separate models estimate typical-cohort proportions for individual categories. Their estimates need not sum to one.
- Early selects the latest eligible reading on days 3–5. Strict selects day 3. D14 denotes final classification by day 14. See decisions.R for full-sample institution clustering and alternative definitions.
- regression.csv contains six exploratory moderator tests with Holm adjustment. composition_equal_N.csv is a separate sensitivity check. Paired summaries use aggregate data. They do not identify transitions of individual isolates.

## Reproducibility and scope

The workbook and the code must come from the same release. The string in the check column of paired_candidates.csv describes the aggregate match. The comparison uses aggregate results matched by study, cohort, population and denominator. Matching cannot verify the identity of individual isolates. The check column is descriptive and has no role in fitting or selection.

The MIT license applies to code. The manuscript and accompanying data are separate from this repository.


The four-center restrictions exclude Zhongshan Hospital. hospital_ additionally includes that hospital, retaining the original grouping elsewhere. since2013_ is a publication-year filter. CLSI2018_ uses reported guideline editions. Annual and combined187_ scenarios sum disjoint strata as specified in decisions.R. A site grouping may reduce to a cohort-only model. Check Model before interpreting a site effect.
