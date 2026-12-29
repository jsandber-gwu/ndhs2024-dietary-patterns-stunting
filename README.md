# Dietary patterns and child stunting, Nigeria 2024 NDHS — analysis code

Code for: Dunyoh E, Abdou S, Sandberg J. *Complementary-feeding dietary patterns and
stunting among Nigerian children 6–23 months: a latent class analysis with
mediation of wealth and maternal education.* (submitted)

Survey-weighted latent class analysis of ten IYCF food-group indicators
(three classes: Minimal, Plant-based, Diverse), BCH three-step models of
stunting, g-computation decomposition of wealth and maternal-education
gradients through dietary pattern, PSU bootstrap (B = 2,000), and two
sensitivity analyses (don't-know coding; 2018 NDHS replication).

## Data

The analysis uses the 2024 and 2018 Nigeria DHS children's recode (KR) files:
`kids2024.SAS7BDAT` (NDHS 2024, DHS-8) and `NGKR7BFL.SAS7BDAT` (NDHS 2018,
DHS-7). DHS microdata **cannot be redistributed**; register and download from
<https://dhsprogram.com/data/>. Nothing in this repository contains
record-level data. The `.gitignore` excludes the recode files and every
derived record-level file (Mplus `.dat`, bootstrap checkpoints, run folders).

**Region coding.** In the 2023–24 KR file `V024` numbers the zones 1 = North West,
2 = North East, 3 = North Central, 4–6 South East / South South / South West — the
2018 file and DHS convention have North Central = 1 and North West = 3. The main
script recodes to the conventional order (line 216) and stops if North West does not
outnumber North Central (line 394). Anyone pooling rounds should harmonise by label.

## Software

* R ≥ 4.3 with `haven`, `dplyr`, `tidyr`, `ggplot2`, `survey`, `splines`,
  `MplusAutomation`
* Mplus 8.x on the PATH (`TYPE = MIXTURE COMPLEX`, MLR). The scripts write
  `.inp` files and call Mplus through `MplusAutomation::runModels()`.
* Exact versions: `sessionInfo.txt` (generate with `R/00_sessioninfo.R`).

## Setup

Put both KR files in one folder and point the scripts at it:

```r
Sys.setenv(NDHS_ROOT = "D:/ndhs")       # or add NDHS_ROOT=... to ~/.Renviron
```

Every script reads `NDHS_ROOT`; if unset, each falls back to the authors'
original path (edit that string if you prefer). All outputs are written
beneath `NDHS_ROOT`.

## Run order

| Step | Script | Produces | Time |
|---|---|---|---|
| 1 | `R/ndhs_mplus_nested_stunting_patched.R` with `dk_policy <- "zero"` (line 116) | `run_zero/`: enumeration, step-1 LCA, Models 1–3, g-computation marginals, figures | ~20 min |
| 2 | `R/ndhs_m3_decomp_bootstrap.R` — `source()` in the **same session**, immediately after step 1 | `run_zero/m3_decomp_boot/`, `m3_decomp_bootstrap.csv` (all reported CIs) | ~4 h; checkpoints every 50 replicates and resumes |
| 3 | `R/make_table1_suppT2.R` — same session | `table1_sample_characteristics.csv`, `suppT2_m2_covariate_ORs.csv` | seconds |
| 4 | Step 1 again with `dk_policy <- "missing"` (fresh session) | `run_missing/` (Supplemental Table 4); step 1 then also writes `sensitivity_dk_policy.png` when both folders exist | ~20 min |
| 5 | `R/ndhs_crossround_2018.R` — standalone, any session, after step 1 | `crossround_2018/` (Supplemental Table 6, Supplemental Figure 1) | ~15 min |
| 6 | `R/00_sessioninfo.R` | `sessionInfo.txt` | — |

Step 2 depends on objects left in memory by step 1 (`an`, `Va`, `Vb`, `w`,
the class-label map); do not clear the environment between them. The
bootstrap's per-replicate seed is `set.seed(2024 + b)`; the step-1 LCA uses
Mplus `STARTS = 500 100` with the seed Mplus prints in each `.out`.

Steps 4 and 5 are the sensitivity analyses; the main results need only 1–3.

## Which output supports which table

| Manuscript element | File |
|---|---|
| Table 1 | `run_zero/table1_sample_characteristics.csv` (copy in `results_reference/`) |
| Table 2 (enumeration) | `run_zero/enumeration_fit_table_10item.csv` |
| Table 3 (stunting by pattern, M1/M2/M3) | `run_zero/amp_stunting_by_class_M1M2M3.csv` + bootstrap rows `stunt_*`, `gradient` |
| Table 4 (membership and stunting by covariate) | `run_zero/amp_classmembership_by_covariate.csv` + bootstrap rows `stunt_<COV>_<level>` |
| Table 5 (decomposition) | `run_zero/m3_decomp_bootstrap.csv` rows `TE_/NDE_/NIE_/PROP_` |
| Supp Table 1 | `run_zero/anthropometry_nonresponse_zero.csv` |
| Supp Table 2 | `run_zero/suppT2_m2_covariate_ORs.csv` (copy in `results_reference/`) |
| Supp Table 3 | `run_zero/G_interaction_tests_summary.csv` |
| Supp Table 4 | same files from `run_missing/` |
| Supp Table 5 (confounder sensitivity) | `results_reference/m3_decomp_bootstrap_preRegion.csv` (before: n = 2,958, no region/residence/maternal height; July 2026 run) vs `results_reference/m3_decomp_bootstrap.csv` (after: current specification) |
| Supp Table 6, Supp Fig 1 | `crossround_2018/*.csv`; `figures/SuppFigure1_profiles_2024_vs_2018.png` drawn from `results_reference/profiles_2024_vs_2018.csv` |
| Figure 1 | `figures/Figure1_class_profiles_10item.png` |
| Figure 2 | `figures/Figure2_class_membership_by_covariate.png` (section 7 of the main script) |
| Figure 4 | `figures/Figure4_decomposition_stacked.png` (section 8 of the main script) |
| Figure 3 | `figures/M3_path_diagram.{svg,pdf,png}`; numbers in `results_reference/m3_marginals_gcomputation.csv` (written by `make_table1_suppT2.R` §4 from the run's `amp_*.csv`) |

`docs/VERIFICATION_GUIDE.docx` maps every number in the manuscript to its
producing line of code and result file; `docs/methods_bullet_points.docx`
records every analytic decision and its rationale.

## Reference values (for checking a re-run)

Analytic n = 2,950. Class shares: Minimal 44%, Plant-based 32%, Diverse 24%.
Adjusted stunting probability: Minimal 0.41, Plant-based 0.35, Diverse 0.26;
gradient 0.142 (95% bootstrap CI 0.061, 0.236). Wealth (Q5 vs Q1): TE −0.227,
NIE −0.016; maternal education (secondary+ vs none): TE −0.091, NIE −0.025.
Bootstrap: 1,912 of 2,000 replicates converged. Mplus start-value seeds make
step-1 loglikelihoods reproducible to the printed precision; bootstrap CIs
reproduce to ±0.001.

## Repository contents

```
R/        four analysis scripts + sessionInfo helper
figures/  Figure 3 (path diagram) source and renders
docs/     methods record, sensitivity-analysis write-up, verification guide, archive manifest
results_reference/  the two bootstrap summary files (pre-region and final) behind
          Supplemental Table 5; Table 1 and Supplemental Table 2 CSVs
```

## License

Code: MIT (see `LICENSE`). Data: DHS Program terms of use.
