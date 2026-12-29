# =============================================================================
# make_table1_suppT2.R
# Builds Table 1 (sample characteristics, n = 2,950) and Supplemental Table 2
# (Model 2 covariate odds ratios on stunting) for the JN manuscript.
#
# HOW TO RUN: source this AFTER ndhs_mplus_nested_stunting_patched.R has run in
# the same R session (it uses the objects `an`, `des`, `m2par`,
# `read_mplus_model_results` and the working directory run_zero/).
# If you are in a fresh session, run the main script through Section 3 first
# (M2 must have been fitted so bch10_m2_covadj.out exists).
#
# Outputs (written to the current working directory = run_zero/):
#   table1_sample_characteristics.csv
#   suppT2_m2_covariate_ORs.csv
#   m3_marginals_gcomputation.csv   (Figure 3 source; rebuilt from the amp_*.csv of this run)
# =============================================================================
suppressPackageStartupMessages({ library(survey); library(dplyr) })

# ---- 0. Guards --------------------------------------------------------------
stopifnot(exists("an"), exists("des"))
if (!exists("m2par")) {
  stopifnot(exists("read_mplus_model_results"), file.exists("bch10_m2_covadj.out"))
  m2par <- read_mplus_model_results("bch10_m2_covadj.out")
}
cat("Analytic N in `an`:", nrow(an), " (manuscript expects 2,950)\n")

# The main script recodes NA to -9999 before writing the Mplus .dat; guard here
# in case any slipped through (there should be none after the has_covs filter).
stopifnot(!any(an$MHEIGHT == -9999), !any(an$ZONE == -9999))

# ---- 1. Display versions of the covariates ----------------------------------
# Everything here is a relabelling of columns that already exist in `an`
# (recodes defined at lines 195-224 of the main script).
t1 <- an %>%
  mutate(
    AGEGRP  = cut(AGEM, c(5, 11, 17, 23), labels = c("6-11 mo", "12-17 mo", "18-23 mo")),
    SEX     = factor(SEXF, 0:1, c("Male", "Female")),
    WEALTHF = factor(WEALTH, 1:5, c("Q1 (poorest)", "Q2", "Q3", "Q4", "Q5 (richest)")),
    MEDUCF  = factor(MEDUC, 0:2, c("None", "Primary", "Secondary or higher")),
    RESID   = factor(URBAN, 0:1, c("Rural", "Urban")),
    REGION  = factor(ZONE, 1:6, c("North Central", "North East", "North West",
                                  "South East", "South South", "South West")),
    MHT_CM  = MHEIGHT * 10 + 155,                       # back-transform (line 224)
    MHTGRP  = cut(MHT_CM, c(-Inf, 145, 155, Inf), right = FALSE,
                  labels = c("< 145 cm", "145-154.9 cm", ">= 155 cm")),
    STUNTF  = factor(STUNT, 0:1, c("Not stunted", "Stunted"))
  )
des1 <- svydesign(ids = ~PSU, strata = ~STRAT, weights = ~WT, data = t1, nest = TRUE)

# ---- 2. One block per categorical variable -----------------------------------
# For each level: unweighted n, weighted column %, weighted stunting prevalence
# with a design-based (logit) 95% CI.
block <- function(var, label) {
  f   <- as.formula(paste0("~", var))
  n   <- table(t1[[var]])
  pct <- svymean(f, des1)                               # weighted distribution
  pv  <- svyby(~STUNT, f, des1, svyciprop, vartype = "ci", method = "logit")
  data.frame(
    variable  = label,
    level     = names(n),
    n_unwtd   = as.integer(n),
    wtd_pct   = round(100 * as.numeric(coef(pct)), 1),
    stunt_pct = round(100 * pv$STUNT, 1),
    stunt_lo  = round(100 * pv$ci_l, 1),
    stunt_hi  = round(100 * pv$ci_u, 1),
    row.names = NULL)
}

overall <- {
  p <- svyciprop(~STUNT, des1, method = "logit")
  data.frame(variable = "Overall", level = "All children 6-23 mo",
             n_unwtd = nrow(t1), wtd_pct = 100,
             stunt_pct = round(100 * as.numeric(p), 1),
             stunt_lo  = round(100 * attr(p, "ci")[1], 1),
             stunt_hi  = round(100 * attr(p, "ci")[2], 1))
}

table1 <- bind_rows(
  overall,
  block("AGEGRP",  "Child age"),
  block("SEX",     "Child sex"),
  block("WEALTHF", "Household wealth quintile"),
  block("MEDUCF",  "Maternal education"),
  block("RESID",   "Residence"),
  block("REGION",  "Region (geopolitical zone)"),
  block("MHTGRP",  "Maternal height")
)

# Maternal height as a continuous row (weighted mean, SD) for the footnote/text.
mh_mean <- svymean(~MHT_CM, des1)
mh_var  <- svyvar(~MHT_CM, des1)
mh_row  <- data.frame(variable = "Maternal height, cm (mean, SD)", level = "",
                      n_unwtd = nrow(t1), wtd_pct = NA,
                      stunt_pct = NA, stunt_lo = NA, stunt_hi = NA)
cat(sprintf("\nMaternal height: weighted mean %.1f cm, SD %.1f cm\n",
            coef(mh_mean), sqrt(as.numeric(mh_var))))

# Sanity checks the manuscript relies on
stopifnot(all(tapply(table1$n_unwtd[-1], table1$variable[-1], sum) == nrow(t1)))
cat("Each variable's levels sum to", nrow(t1), "- OK\n")

print(table1, row.names = FALSE)
write.csv(table1, "table1_sample_characteristics.csv", row.names = FALSE)

# ---- 3. Supplemental Table 2: M2 covariate ORs on stunting --------------------
# M2 = STUNT ON covariates with the three BCH-weighted classes (fitted at line
# 973 of the main script; the console printout at line 1030 is the same table).
# Mplus labels parameters by the (<=8-char) variable names in design_cols.
m2cov <- m2par %>%
  filter(section == "STUNT.ON", latent_class == "1") %>%
  transmute(param, est, se, pval,
            OR    = exp(est),
            OR_lo = exp(est - 1.96 * se),
            OR_hi = exp(est + 1.96 * se))

# Pretty names and reference rows, in manuscript order
lab <- c(
  AGE1 = "Child age, spline term 1", AGE2 = "Child age, spline term 2",
  AGE3 = "Child age, spline term 3",
  SEXF = "Female (vs male)",
  WQ2 = "Q2", WQ3 = "Q3", WQ4 = "Q4", WQ5 = "Q5 (richest)",
  MEDPRIM = "Primary", MEDSEC = "Secondary or higher",
  URBAN = "Urban (vs rural)",
  RNE = "North East", RNW = "North West", RSE = "South East",
  RSS = "South South", RSW = "South West",
  MHEIGHT = "Maternal height, per 10 cm")
grp <- c(AGE1 = "Child age (natural spline, 3 df)", AGE2 = "Child age (natural spline, 3 df)",
         AGE3 = "Child age (natural spline, 3 df)", SEXF = "Child sex",
         WQ2 = "Wealth quintile (ref Q1 poorest)", WQ3 = "Wealth quintile (ref Q1 poorest)",
         WQ4 = "Wealth quintile (ref Q1 poorest)", WQ5 = "Wealth quintile (ref Q1 poorest)",
         MEDPRIM = "Maternal education (ref none)", MEDSEC = "Maternal education (ref none)",
         URBAN = "Residence", RNE = "Region (ref North Central)", RNW = "Region (ref North Central)",
         RSE = "Region (ref North Central)", RSS = "Region (ref North Central)",
         RSW = "Region (ref North Central)", MHEIGHT = "Maternal height")
missing_lab <- setdiff(m2cov$param, names(lab))
if (length(missing_lab)) warning("Unlabelled M2 parameters: ", paste(missing_lab, collapse = ", "))

suppT2 <- m2cov %>%
  mutate(group = grp[param], covariate = lab[param],
         OR_fmt = sprintf("%.2f (%.2f, %.2f)", OR, OR_lo, OR_hi),
         p_fmt  = ifelse(pval < 0.001, "<0.001", sprintf("%.3f", pval))) %>%
  select(group, covariate, param, est, se, OR, OR_lo, OR_hi, OR_fmt, pval, p_fmt)

# Insert explicit reference rows so the table reads like a journal table
ref_rows <- data.frame(
  group = c("Wealth quintile (ref Q1 poorest)", "Maternal education (ref none)",
            "Region (ref North Central)", "Child sex", "Residence"),
  covariate = c("Q1 (poorest)", "None", "North Central", "Male", "Rural"),
  param = NA, est = NA, se = NA, OR = 1, OR_lo = NA, OR_hi = NA,
  OR_fmt = "1.00 (ref)", pval = NA, p_fmt = "")
order_grp <- c("Child age (natural spline, 3 df)", "Child sex",
               "Wealth quintile (ref Q1 poorest)", "Maternal education (ref none)",
               "Residence", "Region (ref North Central)", "Maternal height")
suppT2 <- bind_rows(suppT2, ref_rows) %>%
  mutate(group = factor(group, order_grp),
         .ref  = is.na(param)) %>%
  arrange(group, desc(.ref), param) %>%
  select(-.ref)

cat("\n--- Supplemental Table 2: Model 2 covariate ORs on stunting ---\n")
print(suppT2[, c("group", "covariate", "OR_fmt", "p_fmt")], row.names = FALSE)
write.csv(suppT2, "suppT2_m2_covariate_ORs.csv", row.names = FALSE)

# Footnote reminders for the manuscript:
#  * Age enters as a 3-df natural cubic spline (line 383); the three spline ORs
#    are not individually interpretable -- report them, and footnote that the
#    joint age effect is shown in Table 4 / Fig 2 as marginal probabilities.
#  * Maternal height is standardised as (cm - 155)/10 (line 224), so OR is per
#    10 cm of maternal height.
#  * These are conditional ORs from the class-adjusted outcome model (M2), not
#    the marginal risk differences of Table 4; the two should agree in direction.

# ---- 4. m3_marginals_gcomputation.csv: every number on the Figure 3 path diagram ----
# Assembled from the amp_*.csv files written by Section 5 of the main script, so
# it always reflects the run in the current folder (an earlier hand-built copy
# was found to carry pre-region values). Layout: kind, covariate, level, target,
# estimate, note. CIs are not repeated here; they live in m3_decomp_bootstrap.csv.
need <- c("amp_stunting_by_class.csv", "amp_classmembership_by_covariate.csv",
          "amp_stunting_by_covariate.csv", "amp_decomposition.csv")
if (all(file.exists(need))) {
  a_cls <- read.csv("amp_stunting_by_class.csv", check.names = FALSE)
  a_mem <- read.csv("amp_classmembership_by_covariate.csv", check.names = FALSE)
  a_cov <- read.csv("amp_stunting_by_covariate.csv", check.names = FALSE)
  a_dec <- read.csv("amp_decomposition.csv", check.names = FALSE)
  covlab <- c(WEALTH = "Household wealth", MEDUC = "Maternal education", AGEM = "Child age",
              SEXF = "Sex", URBAN = "Residence", REGION = "Region")
  collapsed_note <- function(cv) ifelse(cv == "WEALTH",
      "class membership uses collapsed wealth (poorest-two vs rest): Q1=Q2 and Q3=Q4=Q5",
      ifelse(cv == "REGION", "class membership uses collapsed region (North vs South): identical within North and within South", ""))
  m1 <- data.frame(kind = "P(stunt|class)", covariate = "(dietary pattern)", level = a_cls$pattern,
                   target = "stunting", estimate = a_cls$est, note = "adjusted stunting risk in this pattern")
  m2 <- data.frame(kind = "P(stunt|level)", covariate = covlab[a_cov$covariate], level = a_cov$level,
                   target = "stunting", estimate = a_cov$est, note = "marginal stunting at this level")
  m3 <- data.frame(kind = "P(class|level)", covariate = covlab[a_mem$covariate], level = a_mem$level,
                   target = paste0("pattern: ", a_mem$pattern), estimate = a_mem$est,
                   note = collapsed_note(a_mem$covariate))
  qlab <- c(TE = "total effect", NDE = "direct (around diet)", NIE = "indirect (through diet)",
            PROP = "proportion mediated")
  m4 <- data.frame(kind = ifelse(a_dec$quantity == "PROP", "proportion", "effect (prob. difference)"),
                   covariate = covlab[a_dec$exposure], level = a_dec$contrast,
                   target = qlab[a_dec$quantity], estimate = a_dec$est,
                   note = "g-computed; CIs in m3_decomp_bootstrap.csv")
  marg <- rbind(m1, m2, m3, m4); rownames(marg) <- NULL
  write.csv(marg, "m3_marginals_gcomputation.csv", row.names = FALSE)
  cat("Wrote m3_marginals_gcomputation.csv:", nrow(marg), "rows; TE_WEALTH =",
      a_dec$est[a_dec$exposure == "WEALTH" & a_dec$quantity == "TE"], "\n")
} else {
  cat("amp_*.csv not all present in", getwd(), "- m3_marginals_gcomputation.csv not rebuilt.\n")
}

cat("\nDone. Files: table1_sample_characteristics.csv, suppT2_m2_covariate_ORs.csv, m3_marginals_gcomputation.csv\n")
