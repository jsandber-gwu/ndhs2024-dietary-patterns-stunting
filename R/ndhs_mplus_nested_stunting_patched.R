# =============================================================================
# NESTED MODELS: dietary classes -> stunting, via Mplus (manual BCH 3-step)
# 10-item indicator set (Esi's expanded version: + UHF, + PALM, V414A in OTHFV)
#
#   M1: STUNT on latent classes only        (class-specific thresholds)
#   M2: M1 + STUNT ON covariates            (direct covariate -> stunting paths)
#   M3: M2 + C ON covariates                (mediating paths: covariates ->
#                                            class membership -> stunting)
#
# All three share ONE step-1 measurement model (BCH weights), so the classes are
# identical across models and the comparison is clean. Data choices follow Esi's
# script: "don't know" (8) -> NA and incomplete cases DROPPED (not recoded to 0);
# stratum = V022 (note: earlier scripts used V023 -- keep whichever matches the
# NDHS 2024 design documentation, but be consistent everywhere).
# =============================================================================

library(MplusAutomation)
library(haven)
library(dplyr)
library(ggplot2)
library(tidyr)
library(splines)   # ns() for the AGEM spline basis (Section 0c)
library(survey)    # design-based observed-prevalence diagnostics (Section 0d)
stopifnot(requireNamespace("MASS", quietly = TRUE))  # MASS::mvrnorm for VCOV draws (item D)

# -----------------------------------------------------------------------------
# Helper: parse the MODEL RESULTS block straight from an Mplus .out file.
# Needed because MplusAutomation's parser chokes on the mediation model's
# "C ON covariates" rows and returns $parameters = NULL. Returns a tidy frame
# with latent_class, section (e.g. "STUNT.ON", "Thresholds", "C#1.ON", "Means"),
# param, est, se, est_se, pval.
# -----------------------------------------------------------------------------
read_mplus_model_results <- function(outfile) {
  ol <- readLines(outfile, warn = FALSE)
  i1 <- grep("^MODEL RESULTS", ol)[1]
  if (is.na(i1)) stop("No 'MODEL RESULTS' section found in ", outfile)
  ends <- grep("^(QUALITY OF|RESULTS IN PROBABILITY|CONFIDENCE INTERVALS|TECHNICAL|STANDARDIZED)",
               ol)
  i2  <- min(c(ends[ends > i1], length(ol) + 1L))
  blk <- ol[i1:(i2 - 1L)]

  lc <- NA_character_; hdr <- NA_character_; rows <- list()
  for (ln in blk) {
    if (grepl("^Latent Class\\s+\\d+", ln)) {
      lc <- sub(".*Latent Class\\s+(\\d+).*", "\\1", ln); hdr <- NA; next }
    if (grepl("^Categorical Latent Variables", ln)) { lc <- "C"; hdr <- NA; next }
    if (grepl("^New/Additional Parameters", ln)) { lc <- "NEW"; hdr <- "NEW"; next }
    on <- regmatches(ln, regexec("^\\s*(\\S+)\\s+ON\\s*$", ln))[[1]]
    if (length(on) == 2) { hdr <- paste0(on[2], ".ON"); next }
    if (grepl("^\\s*Thresholds\\s*$", ln)) { hdr <- "Thresholds"; next }
    if (grepl("^\\s*Means\\s*$", ln))      { hdr <- "Means";      next }
    if (grepl("^\\s*Intercepts\\s*$", ln)) { hdr <- "Intercepts"; next }
    m <- regmatches(ln, regexec(
      "^\\s*(\\S+)\\s+(-?\\d+\\.\\d+)\\s+(-?\\d+\\.\\d+)\\s+(-?\\d+\\.\\d+)\\s+(-?\\d+\\.\\d+)\\s*$",
      ln))[[1]]
    if (length(m) == 6)
      rows[[length(rows) + 1L]] <- data.frame(
        latent_class = lc, section = hdr, param = m[2],
        est = as.numeric(m[3]), se = as.numeric(m[4]),
        est_se = as.numeric(m[5]), pval = as.numeric(m[6]),
        stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, rows)
  if (is.null(out) || nrow(out) == 0)
    warning("Parsed 0 rows from ", outfile, " -- check the MODEL RESULTS format.")
  out
}

setwd(Sys.getenv("NDHS_ROOT", unset = "C:/Users/John/My Drive (jsandber@email.gwu.edu)/Students/Esi CE/Jack"))  # <-- set NDHS_ROOT (Sys.setenv or .Renviron) or edit the fallback; folder holding kids2024.SAS7BDAT

# =============================================================================
# 0. Data prep: 10 food-group indicators + stunting + covariates + design.
# -----------------------------------------------------------------------------
# REWRITTEN. Four changes from the previous version, in order of importance:
#
#   (1) NA-PRESERVING RECODE. The old `%in% 1L` construction returned FALSE for
#       NA, so every food group was silently zero-filled and NO indicator was
#       ever missing. `MISSING = ALL(-9999)` was therefore inert on the items,
#       and the ONLY thing removing "don't know" children was the listwise
#       complete.cases() filter. The two were doing contradictory things at
#       once. The new any1() helper propagates NA correctly (see below).
#
#   (2) V414C REMOVED from `diet`. It fed no food group, yet it entered the
#       complete-cases filter -- children were being dropped over a variable
#       that never touched the model.
#
#   (3) ONE SWITCH, TWO ANALYSES. `dk_policy` decides what "don't know" (8)
#       means. Everything downstream is identical. This IS the sensitivity
#       analysis; nothing else changes.
#
#         "zero"    -> 8 becomes 0 (not consumed). The DHS/WHO IYCF convention.
#                      MAIN ANALYSIS: keeps the results comparable to the
#                      published Nigeria DHS dietary-diversity literature this
#                      paper is positioned against. It is an imputation with an
#                      assumed direction -- say so in the Methods.
#
#         "missing" -> 8 becomes NA, passed to Mplus as -9999 and handled by
#                      FIML under MLR. SENSITIVITY ANALYSIS. Strictly weaker
#                      assumption than listwise deletion (MAR, not MCAR).
#
#       NOTE: listwise deletion on the diet items is now gone under BOTH
#       policies. Under "zero" there is nothing left to delete; under
#       "missing" Mplus's FIML uses the observed items case by case.
#
#   (4) EXCLUSION FLOW. Every N is counted and printed (see `flow`), so the
#       Methods section can carry a CONSORT-style figure instead of a single
#       unexplained analytic N.
#
# NOTE (asymmetry worth understanding): a food GROUP is determined as soon as
# ANY component is 1, even if other components are missing -- a child with
# V414E = "don't know" and V414F = 1 still has GRAINS = 1. The old listwise
# filter discarded such children. This alone recovers cases before any
# assumption about "don't know" is invoked.
# =============================================================================

dk_policy <- "zero"     # "zero" (MAIN, DHS convention) | "missing" (FIML sensitivity)
stopifnot(dk_policy %in% c("zero", "missing"))

# Read the SAS file directly (this read was working correctly; V412A was simply
# absent in NDHS 2024, not a read failure). read_sas returns UPPERCASE names.
kr <- as.data.frame(read_sas("kids2024.SAS7BDAT"))

# Every artefact (Mplus .inp/.out/.dat, CSVs, PNGs) goes in a policy-specific
# subfolder, so the main analysis and the FIML sensitivity analysis cannot
# overwrite one another. Run the script twice, changing only `dk_policy`, then
# compare run_zero/ against run_missing/.
outdir <- file.path(getwd(), paste0("run_", dk_policy))
dir.create(outdir, showWarnings = FALSE)
setwd(outdir)
cat("Writing all output to:", outdir, "\n")

# Raw diet variables. Two exclusions:
#   V412A -- fortified/commercial baby food, NOT in the 2024 KR file; it only fed
#            GRAINS, still covered by V414E/V414F.
#   V414C -- ISSUE (fixed): present in the old vector but mapped to NO food
#            group, so it only ever shrank N via complete.cases(). Removed.
diet <- c("V411","V411A","V414P","V414V","V414G","V414B","V414H",
          "V414M","V414N","V414E","V414F","V414O","V414A","V414L",
          "V414I","V414J","V414K","V414R","V414T","V414W","V414U")

iycf <- kr %>%
  filter(B9 == 0, B19 >= 6, B19 <= 23) %>%
  as.data.frame()
n_eligible <- nrow(iycf)

# ---- "don't know" handling, per policy ---------------------------------------
# 8 -> 0 or 8 -> NA. System-missing stays NA under both (it is not a "don't
# know"; it is an unasked or unrecorded item, and FIML/complete-cases must see it).
diet_clean <- paste0(diet, "_clean")
iycf[, diet_clean] <- lapply(iycf[, diet], function(x) {
  x <- ifelse(x == 8, if (dk_policy == "zero") 0L else NA_integer_, x)
  ifelse(x %in% c(0L, 1L), as.integer(x), NA_integer_)   # 9, 99, etc. -> NA
})

# ---- NA-preserving "any component consumed" ----------------------------------
# 1  if ANY component == 1                 (determined: consumed)
# 0  if ALL components observed and == 0   (determined: not consumed)
# NA if no component == 1 AND >= 1 is NA   (undetermined -- CANNOT be called 0)
any1 <- function(...) {
  m <- cbind(...)
  ifelse(rowSums(m == 1L, na.rm = TRUE) > 0, 1L,
         ifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L))
}

# BREASTMK deserves the same treatment as the food groups, and previously did not
# get it: the old `M4 %in% 95L` mapped BOTH system-missing AND "don't know" (98)
# to 0 = not breastfeeding, while every other item was routed through the
# complete-cases filter. Same policy, same variable, one place.
#   M4: 95 = still breastfeeding; 93/94 = not currently; 98 = don't know.
iycf$M4_clean <- with(iycf, ifelse(
  is.na(M4), NA_integer_,
  ifelse(M4 == 98L, if (dk_policy == "zero") 0L else NA_integer_,
         as.integer(M4 == 95L))))

iycf <- iycf %>%
  mutate(
    BREASTMK = M4_clean,
    GRAINS   = any1(V414E_clean, V414F_clean),
    LEGUMES  = any1(V414O_clean),
    DAIRY    = any1(V411_clean, V411A_clean, V414P_clean, V414V_clean),
    FLESH    = any1(V414H_clean, V414M_clean, V414N_clean, V414B_clean),
    EGGS     = any1(V414G_clean),
    VITAPROD = any1(V414I_clean, V414J_clean, V414K_clean),
    OTHFV    = any1(V414L_clean, V414A_clean),
    UHF      = any1(V414W_clean, V414T_clean, V414R_clean),
    PALM     = any1(V414U_clean)
  )

food_items <- c("BREASTMK","GRAINS","LEGUMES","DAIRY","FLESH",
                "EGGS","VITAPROD","OTHFV","UHF","PALM")

iycf <- iycf %>%
  mutate(
    HAZ   = ifelse(HW70 >= 9996, NA, HW70 / 100),
    STUNT = as.integer(HAZ < -2),
    AGEM  = B19,
    SEXF  = ifelse(is.na(B4), NA_integer_, as.integer(B4 == 2)),
    WEALTH = V190,                        # 1..5 (poorest..richest); reference = Q3
    # MEDUC COLLAPSED to 3 levels, DK/missing (8,9) -> NA so has_covs drops them.
    #   0 = none | 1 = primary (REFERENCE) | 2 = secondary+ (secondary AND higher)
    # V106: 0 none, 1 primary, 2 secondary, 3 higher, 8 DK, 9 missing.
    MEDUC  = dplyr::case_when(V106 == 0        ~ 0L,
                              V106 == 1        ~ 1L,
                              V106 %in% c(2,3) ~ 2L,
                              TRUE             ~ NA_integer_),
    # ---- NEW CONFOUNDERS (added as adjustment, NOT decomposed) ----------------
    # URBAN: V025 (1 urban, 2 rural) -> URBAN dummy (1 = urban, ref = rural).
    #   Confounder of BOTH legs (affects wealth AND food access/diet), so it goes
    #   on the a-path and b-path, like age/sex.
    URBAN  = dplyr::case_when(V025 == 1 ~ 1L, V025 == 2 ~ 0L, TRUE ~ NA_integer_),
    # REGION: V024 geopolitical zone. !! The 2023-24 NDHS recode numbers the zones
    #   1 NW, 2 NE, 3 NC, 4 SE, 5 SS, 6 SW -- North West and North Central are SWAPPED
    #   relative to the 2018 recode and DHS convention. ZONE is recoded to the
    #   conventional order 1 NC, 2 NE, 3 NW, 4 SE, 5 SS, 6 SW. Outcome: RNE..RSW
    #   dummies (ref = North Central); mediator: NORTH (zones 1-3). CONFOUNDER, never decomposed.
    ZONE   = dplyr::case_when(V024 == 1 ~ 3L, V024 == 3 ~ 1L, V024 %in% c(2L,4L,5L,6L) ~ as.integer(V024), TRUE ~ NA_integer_),  # 2023-24 NW/NC swap corrected 2026-12
    NORTH  = dplyr::case_when(V024 %in% 1:3 ~ 1L, V024 %in% 4:6 ~ 0L,
                              TRUE ~ NA_integer_),          # a-path: N (1-3) vs S (4-6)
    # MHEIGHT: V438 = maternal height in mm (special codes 9994-9999 = missing).
    #   Outcome-side ONLY: it confounds diet->stunting (intergenerational) but does
    #   NOT plausibly confound wealth->this-child's-diet, so it stays off the a-path.
    #   Entered continuous, centred at 155 cm and scaled to per-10cm for a readable
    #   coefficient. Centring keeps the STUNT intercept/thresholds interpretable.
    MHEIGHT = ifelse(V438 >= 9990 | V438 < 1000, NA_real_, (V438 / 10 - 155) / 10),
    ID    = dplyr::row_number(),
    WT    = V005 / 1e6,
    PSU   = V021,
    STRAT = V022,                      # Item E: V022 and V023 are IDENTICAL in
                                       # NDHS 2024 (both the sample stratum), so
                                       # the choice is immaterial; asserted below.
    n_diet_obs = rowSums(!is.na(across(all_of(food_items))))
  )

# ---- exclusion criteria, applied one at a time so each can be counted ---------
# NOTE on WHY these three groups are treated differently (they are NOT the same
# missing-data problem, and the old single filter conflated them):
#
#   diet items  -- ENDOGENOUS (they are the LCA indicators). FIML applies. Under
#                  dk_policy = "missing" they are simply passed to Mplus as
#                  -9999. The only diet-based exclusion is a child with ZERO
#                  observed items, who contributes no information to any model.
#
#   covariates  -- EXOGENOUS. Mplus conditions on x-variables and deletes cases
#                  missing on them REGARDLESS of MISSING = ALL(-9999), unless
#                  they are brought into the likelihood (which would impose
#                  normality on SEXF -- inappropriate). Listwise here is
#                  unavoidable. In DHS these are near-complete; the flow table
#                  below shows exactly what it costs.
#
#   STUNT       -- the step-2 DV. Retained as a filter so that ONE analytic
#                  sample serves enumeration, step 1 and step 2 (BCH weights
#                  must come from the same n as the model that consumes them).
#                  Anthropometry missingness is NOT ignorable by assumption --
#                  unmeasured children are absent, refused, or ill. Section 0b
#                  compares measured vs unmeasured children so the paper can
#                  report it rather than assume it away.
# Item E confirmed: the two candidate stratum variables are the same variable.
# Assert it so a future NDHS wave where they diverge fails loudly here.
stopifnot(identical(as.integer(iycf$V022), as.integer(iycf$V023)))

has_diet  <- iycf$n_diet_obs > 0
has_stunt <- !is.na(iycf$STUNT)
# has_covs now includes the three added confounders. MHEIGHT (maternal height)
# is the one at real risk of shrinking n -- V438 is measured in the IR recode and
# may be sparsely populated in a KR extract -- so its cost is reported SEPARATELY
# in the flow below, and a switch lets you drop it if it proves too costly.
ADD_MHEIGHT <- TRUE     # set FALSE to exclude maternal height (e.g. if V438 missingness is severe)
has_covs_base <- with(iycf, !is.na(AGEM) & !is.na(SEXF) & !is.na(WEALTH) &
                             !is.na(MEDUC) & !is.na(URBAN) & !is.na(ZONE))
has_covs  <- if (ADD_MHEIGHT) has_covs_base & !is.na(iycf$MHEIGHT) else has_covs_base

flow <- data.frame(
  step = c("Children in KR file",
           "Alive (B9 == 0) and aged 6-23 months",
           "  + >= 1 observed food-group indicator",
           "  + valid anthropometry (STUNT)",
           "  + complete covariates (AGEM SEXF WEALTH MEDUC URBAN ZONE +/-MHEIGHT)  = ANALYTIC N"),
  n = c(nrow(kr),
        n_eligible,
        sum(has_diet),
        sum(has_diet & has_stunt),
        sum(has_diet & has_stunt & has_covs)))
flow$excluded <- c(NA, -diff(flow$n))

# Per-covariate missingness among children who pass diet+anthropometry, so you can
# see which added variable costs sample BEFORE the listwise filter conflates them.
elig <- has_diet & has_stunt
covmiss <- data.frame(
  covariate = c("AGEM","SEXF","WEALTH","MEDUC","URBAN","ZONE","MHEIGHT"),
  pct_missing = round(100 * sapply(
    c("AGEM","SEXF","WEALTH","MEDUC","URBAN","ZONE","MHEIGHT"),
    function(v) mean(is.na(iycf[[v]][elig]))), 2))
cat("\n--- COVARIATE MISSINGNESS among diet+anthropometry-eligible children ---\n")
print(covmiss, row.names = FALSE)
if (covmiss$pct_missing[covmiss$covariate == "MHEIGHT"] > 25)
  warning("MHEIGHT (V438) is >25% missing among eligible children; consider ADD_MHEIGHT <- FALSE.")
write.csv(covmiss, paste0("covariate_missingness_", dk_policy, ".csv"), row.names = FALSE)

cat("\n--- EXCLUSION FLOW (dk_policy = '", dk_policy, "') ---\n", sep = "")
print(flow, row.names = FALSE)
write.csv(flow, paste0("exclusion_flow_", dk_policy, ".csv"), row.names = FALSE)

an <- iycf %>%
  filter(has_diet, has_stunt, has_covs) %>%
  transmute(ID, across(all_of(food_items)),
            STUNT, AGEM, SEXF, WEALTH, MEDUC,
            URBAN, ZONE, NORTH, MHEIGHT,          # NEW confounders carried through
            WT, PSU, STRAT, WTC = WT, PSUC = PSU, STRATC = STRAT) %>%
  mutate(across(-ID, ~ ifelse(is.na(.), -9999, .)))
cat("\nAnalytic N:", nrow(an), "\n")

# Confirm the collapsed education and wealth codings before they become dummies.
cat("\n--- MEDUC (0=none, 1=primary[ref], 2=secondary+) ---\n"); print(table(an$MEDUC))
cat("--- WEALTH (1=poorest .. 5=richest; 3=ref) ---\n");        print(table(an$WEALTH))
if (min(table(an$MEDUC)) < 30)
  warning("A MEDUC category has < 30 children -- its dummy will be unstable in the a-paths.")

# Item-level missingness ENTERING Mplus. Under "zero" this must be all-zero;
# under "missing" it is what FIML will be absorbing. Print it either way.
miss_tab <- data.frame(
  item = food_items,
  pct_missing = round(100 * colMeans(an[food_items] == -9999), 2),
  pct_consumed_of_observed = round(sapply(food_items, function(v) {
    x <- an[[v]][an[[v]] != -9999]; 100 * mean(x == 1) }), 1))
cat("\n--- Indicator missingness and prevalence (analytic sample) ---\n")
print(miss_tab, row.names = FALSE)
if (dk_policy == "zero" && any(miss_tab$pct_missing > 0))
  warning("dk_policy = 'zero' but indicators still missing -- system-missing items present.")

# Every item must still VARY, or Mplus throws the "< 2 categories" error.
stopifnot(all(miss_tab$pct_consumed_of_observed > 0 &
              miss_tab$pct_consumed_of_observed < 100))

# -----------------------------------------------------------------------------
# 0b. Is anthropometry missingness ignorable? Report, do not assume.
# -----------------------------------------------------------------------------
# FIML cannot rescue a categorical DV that is missing: such children contribute
# essentially nothing to step 2. The defensible move is to SHOW the imbalance.
# If these columns diverge materially, the DHS-standard response is a
# nonresponse-adjusted weight, not a likelihood argument.
cmp <- iycf %>%
  filter(has_diet) %>%
  mutate(measured = ifelse(has_stunt[has_diet], "HAZ measured", "HAZ missing")) %>%
  group_by(measured) %>%
  summarise(n = n(),
            mean_AGEM = mean(AGEM, na.rm = TRUE),
            pct_female = 100 * mean(SEXF, na.rm = TRUE),
            mean_WEALTH = mean(WEALTH, na.rm = TRUE),
            mean_MEDUC = mean(MEDUC, na.rm = TRUE),
            mean_diet_items = mean(n_diet_obs), .groups = "drop")
cat("\n--- Measured vs unmeasured children (anthropometry nonresponse) ---\n")
print(as.data.frame(cmp), row.names = FALSE)
write.csv(cmp, paste0("anthropometry_nonresponse_", dk_policy, ".csv"), row.names = FALSE)
# =============================================================================

# =============================================================================
# 0c. COVARIATE DESIGN: AGEM spline, WEALTH/MEDUC dummies, and the person-level
#     design matrix + level-setting helpers used by Step C2, Section 5, Section 6.
# -----------------------------------------------------------------------------
# This is the single source of truth for how covariates enter every step-2 model.
# Defined ONCE here so the Mplus MODEL syntax, the saved BCH data, and the R
# g-computation all agree on the same columns and codings.
#
#   AGEM  -> natural cubic spline, ns(df = 3). AGEM is now a PURE CONFOUNDER
#            (dropped from the exposure list), so it sits on BOTH the a-paths and
#            the b-paths but is never contrasted. A spline (not bands) is used
#            deliberately: coarsening the one covariate that drives both the
#            mediator and the outcome is exactly what would fabricate an indirect
#            effect, so age gets the most flexible reasonable form. The basis is
#            built ONCE on the analytic sample and REUSED via predict() for the
#            grid values -- calling ns() again on new data silently rebuilds the
#            knots and returns a DIFFERENT basis (the class of bug that produced
#            the earlier B4 problem: runs clean, returns garbage).
#   WEALTH -> dummies WQ2 WQ3 WQ4 WQ5, reference = Q1 (poorest). CHANGED from Q3:
#            per instruction, contrasts now read relative to the poorest quintile.
#            NOTE: the reference choice does NOT change any g-computation result --
#            set_level() builds the full dummy pattern for each level, so fitted
#            probabilities and the Q1->Q5 decomposition are identical; only the
#            printed raw a-/b-path coefficients reparameterize. To revert to Q3,
#            swap which quintile is omitted below and in `blocks`.
#   MEDUC  -> dummies MEDPRIM MEDSEC, reference = none. CHANGED from primary.
# -----------------------------------------------------------------------------
age_basis <- ns(an$AGEM, df = 3)                       # STORE this object; reuse it
agepred   <- function(x) setNames(as.numeric(predict(age_basis, x)),
                                  c("AGE1","AGE2","AGE3"))
an$AGE1 <- age_basis[, 1]; an$AGE2 <- age_basis[, 2]; an$AGE3 <- age_basis[, 3]
an$WQ2 <- as.integer(an$WEALTH == 2); an$WQ3 <- as.integer(an$WEALTH == 3)   # Q1 = ref
an$WQ4 <- as.integer(an$WEALTH == 4); an$WQ5 <- as.integer(an$WEALTH == 5)
an$WPOOR   <- as.integer(an$WEALTH %in% c(1, 2))        # poorest-two (Q1-Q2), for a-paths
an$MEDPRIM <- as.integer(an$MEDUC == 1); an$MEDSEC <- as.integer(an$MEDUC == 2) # none = ref

# ---- NEW confounder design columns ------------------------------------------
# REGION: outcome side = 5 zone dummies (ref = North Central, zone 1); mediator side = NORTH (zones 1-3).
stopifnot(sum(an$ZONE == 3, na.rm = TRUE) > sum(an$ZONE == 1, na.rm = TRUE))  # North West must outnumber North Central: guards the 2023-24 V024 swap
an$RNE <- as.integer(an$ZONE == 2); an$RNW <- as.integer(an$ZONE == 3)
an$RSE <- as.integer(an$ZONE == 4); an$RSS <- as.integer(an$ZONE == 5)
an$RSW <- as.integer(an$ZONE == 6)                     # NC (zone 1) = reference
# NORTH and URBAN and MHEIGHT already columns on `an` (recoded in Section 0).
# URBAN and MHEIGHT need no further construction (binary / continuous).

# TWO covariate designs, because M3 is ASYMMETRIC (see the WEALTH/REGION notes):
#   design_cols (= b-path / OUTCOME design): full wealth dummies, 5 zone dummies,
#                URBAN, and MHEIGHT (outcome-only).
#   design_a    (= a-path / MEDIATOR design): WPOOR, NORTH, URBAN. NO MHEIGHT
#                (does not confound wealth->diet); NO full zones (collapsed to NORTH).
design_cols <- c("AGE1","AGE2","AGE3","SEXF","WQ2","WQ3","WQ4","WQ5","MEDPRIM","MEDSEC",
                 "URBAN","RNE","RNW","RSE","RSS","RSW", if (ADD_MHEIGHT) "MHEIGHT")
design_a    <- c("AGE1","AGE2","AGE3","SEXF","WPOOR","MEDPRIM","MEDSEC","URBAN","NORTH")

# WEALTH in the a-paths is COLLAPSED to poorest-two vs rest (WPOOR). Reason: in the
# BCH-weighted data the Q1 x class-2 cell has NEGATIVE net weight (sum BCHW2 over
# Q1 = -8.9), so the four-category C ON wealth multinomial is not identified and
# Mplus FIXED a wealth parameter to avoid a singular information matrix (WARNING in
# bch10_m3_mediation.out: "empty cells in the joint distribution ... C#2 ON WQ5
# fixed"). Pooling Q1 with Q2 makes the cell net-positive (~+31.8) and identifies
# the multinomial. This is BCH's antecedent-direction instability (item B) surfacing
# in one cell; the OUTCOME model (STUNT ON wealth) is unaffected and keeps the full
# four dummies. So the WEALTH indirect path is at poorest-two-vs-rest resolution
# while the direct path stays full -- report that asymmetry in the methods.

# Mplus parameter labels (<= 8 chars, must be unique). GENERATED from the design
# vectors so that adding a covariate above cannot leave a column unlabelled (the
# old hand-maintained maps were a silent-failure trap: an unlabelled column is
# dropped from the MODEL syntax without warning). Short unique tags are built from
# each column name; a stopifnot guards the 8-char Mplus limit and uniqueness.
mk_labels <- function(cols, prefix) {
  tag <- toupper(gsub("[^A-Za-z0-9]", "", cols))       # strip to alnum
  tag <- substr(tag, 1, 8 - nchar(prefix))             # fit prefix + tag <= 8
  lab <- paste0(prefix, tag)
  if (anyDuplicated(lab))                               # disambiguate rare clashes
    lab <- make.unique(lab, sep = "")
  stopifnot(all(nchar(lab) <= 8), !anyDuplicated(lab))
  setNames(lab, cols)
}
blab  <- mk_labels(design_cols, "b")                   # outcome slopes
a1lab <- mk_labels(design_a,    "p")                   # C#1 ON (mediator), "p" = path-1
a2lab <- mk_labels(design_a,    "q")                   # C#2 ON (mediator), "q" = path-2

# ---- person-level design matrices (survey-weighted), used by the g-computation --
# Vb = outcome design (full wealth), Va = mediator design (WPOOR). Both derived from
# the same rows; set_level() updates BOTH consistently for a counterfactual level.
ok <- complete.cases(an[, union(design_cols, design_a)])
Vb <- as.matrix(an[ok, design_cols])                   # outcome (b-path) design
Va <- as.matrix(an[ok, design_a])                      # mediator (a-path) design
w  <- an$WT[ok]
wm <- function(x) sum(w * x) / sum(w)

# ---- outcome / mediator probabilities from a named parameter vector ----------
# Reference class = last (K); multinomial numerators exp(e1), exp(e2), 1.
bcols_v  <- paste0("b_",  design_cols)                 # outcome slopes (full wealth)
a1cols_v <- paste0("a1_", design_a)                    # mediator slopes (WPOOR)
a2cols_v <- paste0("a2_", design_a)
pY_mat <- function(th, Vx) {                           # N x 3  P(stunt | class, X_b)
  S <- as.vector(Vx %*% th[bcols_v])
  sapply(1:3, function(k) 1 / (1 + exp(th[[paste0("t", k)]] - S)))
}
pM_mat <- function(th, Vx) {                           # N x 3  P(class | X_a), ref = 3
  e1 <- as.vector(th[["g1"]] + Vx %*% th[a1cols_v])
  e2 <- as.vector(th[["g2"]] + Vx %*% th[a2cols_v])
  M  <- pmax(e1, e2, 0)                                # stable softmax over (e1,e2,0)
  n1 <- exp(e1 - M); n2 <- exp(e2 - M); n3 <- exp(-M); d <- n1 + n2 + n3
  cbind(n1 / d, n2 / d, n3 / d)
}

# ---- covariate "blocks": how each level maps onto design columns -------------
# set_level() takes a LIST of designs (a = mediator, b = outcome), zeroes a block's
# columns in whichever design contains them, then applies the level's overrides.
# WEALTH is dual-encoded: its overrides set the outcome dummies (Vb) AND WPOOR (Va)
# so both designs represent the same quintile consistently. For AGEM every level
# overrides all three spline columns (present in both designs).
blocks <- list(
  SEXF   = list(cols = "SEXF",
                levels = list(Male = numeric(0), Female = c(SEXF = 1))),
  WEALTH = list(cols = c("WQ2","WQ3","WQ4","WQ5","WPOOR"),   # both encodings zeroed
                levels = list(Q1 = c(WPOOR = 1),             # poorest: WPOOR=1, dummies 0
                              Q2 = c(WQ2 = 1, WPOOR = 1),    # poorest-two: WPOOR=1
                              Q3 = c(WQ3 = 1),               # rest: WPOOR=0 (zeroed)
                              Q4 = c(WQ4 = 1), Q5 = c(WQ5 = 1))),
  MEDUC  = list(cols = c("MEDPRIM","MEDSEC"),
                levels = list(None = numeric(0), Primary = c(MEDPRIM = 1),
                              `Secondary+` = c(MEDSEC = 1))),        # None = ref
  # NEW confounder blocks. URBAN is dual-encoded like WEALTH: the same override
  # sets the outcome column and (identically named) mediator column. REGION is
  # dual-encoded ASYMMETRICALLY -- the outcome design carries the 5 zone dummies,
  # the mediator design carries only NORTH -- so each level sets whichever of
  # those columns exists in a given design (set_level intersects on colnames).
  URBAN  = list(cols = "URBAN",
                levels = list(Rural = numeric(0), Urban = c(URBAN = 1))),  # Rural = ref
  REGION = list(cols = c("RNE","RNW","RSE","RSS","RSW","NORTH"),
                levels = list(
                  `North Central` = c(NORTH = 1),                  # zone 1: NC, north
                  `North East`    = c(RNE = 1, NORTH = 1),
                  `North West`    = c(RNW = 1, NORTH = 1),
                  `South East`    = c(RSE = 1),                    # south: NORTH = 0
                  `South South`   = c(RSS = 1),
                  `South West`    = c(RSW = 1))),
  AGEM   = list(cols = c("AGE1","AGE2","AGE3"),
                levels = list(`9mo` = agepred(9), `15mo` = agepred(15),
                              `21mo` = agepred(21))))
set_level <- function(Vlist, block, level) {
  b <- blocks[[block]]; ov <- b$levels[[level]]
  for (nm in names(Vlist)) {
    M  <- Vlist[[nm]]
    zc <- intersect(b$cols, colnames(M)); if (length(zc)) M[, zc] <- 0
    oc <- intersect(names(ov), colnames(M))
    if (length(oc)) M[, oc] <- matrix(ov[oc], nrow(M), length(oc), byrow = TRUE)
    Vlist[[nm]] <- M
  }
  Vlist
}
# grid = every (covariate, level) shown in the by-level figures (Section 5/7).
grid <- do.call(rbind, lapply(names(blocks), function(bk)
  data.frame(cov = bk, level = names(blocks[[bk]]$levels), stringsAsFactors = FALSE)))

# Decomposed EXPOSURES (a-path made counterfactual). AGEM and SEXF are covariates
# only -- "the effect of age/sex operating through diet" is not a coherent
# estimand here -- so only WEALTH and MEDUC are decomposed.
EXPO_AMP <- list(WEALTH = list(x0 = "Q1", x1 = "Q5"),
                 MEDUC   = list(x0 = "None", x1 = "Secondary+"))

# Build the "STUNT/C ON <cols> (label);" Mplus lines from a label map.
on_block <- function(dv, lab)
  paste0(sprintf("%s ON %s (%s);\n", dv, names(lab), lab), collapse = "")

# Mplus reads only the first 90 COLUMNS of each input line; anything longer is
# silently truncated mid-token (symptom: nonsense parse errors like a bare "=").
# MplusAutomation wraps the lists IT generates (e.g. NAMES) but hand-written
# VARIABLE blocks go out verbatim -- so every hand-built variable list must be
# wrapped. Greedy wrap at `width`, continuation lines indented.
wrap_stmt <- function(prefix, vars, width = 78) {
  cur <- prefix; lines <- character(0)
  for (v in vars) {
    if (nchar(cur) + 1 + nchar(v) > width) { lines <- c(lines, cur); cur <- paste0("    ", v) }
    else cur <- paste(cur, v)
  }
  paste0(paste(c(lines, cur), collapse = "\n"), ";\n")
}

# ---- item D: align the TECH3 parameter covariance to a named parameter vector -
# Mplus orders TECH3 parameters by an internal convention (USEVARIABLES position,
# thresholds interleaved) that is NOT the model-statement order and cannot be
# reconstructed reliably without TECH1. We therefore align by VARIANCE: TECH3's
# diagonal is each free parameter's SE^2, so we match each named parameter to the
# TECH3 row whose diagonal equals its (reported SE)^2. This is SAFE ONLY when the
# parameters' SEs are distinct; if any two are within `tol`, the match is ambiguous
# (a silent swap would corrupt the off-diagonals) and we DECLINE -> caller falls
# back to independent draws + PSU bootstrap. Better a wider honest CI than a
# confidently wrong one.
vcov_aligned <- function(M, nms, se, tol = 0.03) {
  Sig <- tryCatch(M$tech3$paramCov, error = function(e) NULL)
  if (is.null(Sig) || is.null(dim(Sig))) return(NULL)
  target <- se[nms]^2                                  # required variance per name
  # ambiguity guard: any two needed variances within tol (relative) -> decline
  sv <- sort(target)
  if (length(sv) > 1 && min(diff(sv) / sv[-length(sv)]) < tol) return(NULL)
  tv <- diag(Sig)                                      # TECH3 variances
  ix <- integer(length(nms)); used <- logical(length(tv))
  for (j in seq_along(nms)) {
    cand <- which(!used)
    rel  <- abs(tv[cand] - target[j]) / target[j]
    m    <- which.min(rel)
    if (length(m) == 0L || rel[m] > tol) return(NULL)  # no acceptable row -> decline
    ix[j] <- cand[m]; used[cand[m]] <- TRUE
  }
  Sigma <- Sig[ix, ix, drop = FALSE]
  # final verification: reconstructed diagonal must reproduce the reported SEs
  if (max(abs(sqrt(diag(Sigma)) - se[nms]) / se[nms]) > tol) return(NULL)
  dimnames(Sigma) <- list(nms, nms); Sigma
}

# Draw B parameter vectors: correlated (TECH3) when available, else independent
# normal with a loud warning. `hat`/`se` are the named point/SE vectors.
draw_params <- function(M, hat, se, B, seed = 2024) {
  set.seed(seed)
  Sigma <- vcov_aligned(M, names(hat), se)
  if (!is.null(Sigma)) {
    attr(Sigma, "src") <- "TECH3 (correlation-aware)"
    d <- MASS::mvrnorm(B, hat, Sigma)
  } else {
    warning("TECH3 covariance unavailable/unmatched -- using INDEPENDENT draws. ",
            "These CIs ignore parameter correlation (anti-conservative here because ",
            "the uncentered spline makes threshold-slope correlations large). For ",
            "reported CIs use the PSU bootstrap in ndhs_bch_bootstrap.R.")
    d <- vapply(names(hat), function(p) rnorm(B, hat[p], se[p]), numeric(B))
    attr(d, "src") <- "independent (TECH3 unavailable)"
  }
  d
}
# =============================================================================

# =============================================================================
# 0d. OBSERVED (design-based) stunting prevalence by wealth and education.
# -----------------------------------------------------------------------------
# Diagnostic + Figure 1. Design-based (svyciprop) so the CIs are honest under the
# complex design. The linear-in-rank overlay for wealth shows what the OLD
# linear-in-quintile specification was assuming; visible departure from the line
# is the justification for entering wealth as dummies. Same logic by age band
# motivates the spline over a single linear age term.
# -----------------------------------------------------------------------------
des <- svydesign(ids = ~PSU, strata = ~STRAT, weights = ~WT, data = an, nest = TRUE)

prev_by <- function(fac) {
  by <- svyby(~STUNT, as.formula(paste0("~", fac)), des, svyciprop,
              vartype = "ci", method = "logit")
  data.frame(level = by[[fac]], est = by$STUNT,
             lo = by$ci_l, hi = by$ci_u, row.names = NULL)
}
prev_wealth <- prev_by("WEALTH"); prev_wealth$level <- factor(prev_wealth$level,
  levels = 1:5, labels = paste0("Q", 1:5))
prev_educ <- prev_by("MEDUC"); prev_educ$level <- factor(prev_educ$level,
  levels = 0:2, labels = c("None","Primary","Secondary+"))
write.csv(prev_wealth, "observed_stunting_by_wealth.csv", row.names = FALSE)
write.csv(prev_educ,   "observed_stunting_by_education.csv", row.names = FALSE)

# linear-in-quintile-rank fit, weighted, for the overlay
lin_fit <- lm(est ~ as.integer(level), data = transform(prev_wealth, level = 1:5))
prev_wealth$linfit <- predict(lin_fit)

p_prev_w <- ggplot(prev_wealth, aes(level, est, group = 1)) +
  geom_line(aes(y = linfit), linetype = "22", colour = "grey55") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.14) +
  geom_point(size = 2.6) +
  scale_y_continuous("Observed stunting prevalence (95% CI)", labels = scales::percent,
                     limits = c(0, max(prev_wealth$hi) * 1.1)) +
  scale_x_discrete("Wealth quintile") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA)) +
  labs(title = "Observed stunting prevalence by wealth quintile",
       subtitle = "Dashed line = linear-in-rank fit. Departure from it motivates dummy coding.")
ggsave("observed_stunting_by_wealth.png", p_prev_w, width = 7, height = 4.6,
       dpi = 300, bg = "white")

p_prev_e <- ggplot(prev_educ, aes(level, est, group = 1)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.14) +
  geom_point(size = 2.6) +
  scale_y_continuous("Observed stunting prevalence (95% CI)", labels = scales::percent,
                     limits = c(0, max(prev_educ$hi) * 1.1)) +
  scale_x_discrete("Maternal education") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA)) +
  labs(title = "Observed stunting prevalence by maternal education")
ggsave("observed_stunting_by_education.png", p_prev_e, width = 6, height = 4.6,
       dpi = 300, bg = "white")

cat("\n--- Observed (design-based) stunting prevalence ---\n")
print(prev_wealth[, c("level","est","lo","hi")], row.names = FALSE)
print(prev_educ[,   c("level","est","lo","hi")], row.names = FALSE)
# =============================================================================

# -----------------------------------------------------------------------------
# 1. RE-ENUMERATE. The item set changed (8 -> 10 indicators), so K=3 from the
#    old set does NOT carry over. Rerun the fit ladder, then set final_k below.
# -----------------------------------------------------------------------------
run_lca_k <- function(k) {
  obj <- mplusObject(
    TITLE = paste0("NDHS IYCF 10-item LCA - ", k, " classes;"),
    VARIABLE = paste0(
      wrap_stmt("USEVARIABLES =", food_items),
      wrap_stmt("CATEGORICAL  =", food_items),
      "IDVARIABLE = ID;\nCLASSES = c(", k, ");\n",
      "WEIGHT = WT;\nSTRATIFICATION = STRAT;\nCLUSTER = PSU;\n",
      "MISSING = ALL(-9999);"),
    ANALYSIS = "TYPE = MIXTURE COMPLEX;\nESTIMATOR = MLR;\nSTARTS = 500 100;\nPROCESSORS = 4;",
    OUTPUT = "TECH11;",
    rdata = an,
    usevariables = c("ID", food_items, "WT", "PSU", "STRAT"),
    autov = FALSE)
  mplusModeler(obj, dataout = "ndhs10_enum.dat",
               modelout = paste0("lca10_k", k, ".inp"),
               run = 1L, writeData = "always", hashfilename = FALSE)
}
for (k in 1:8) run_lca_k(k)

enum <- readModels(getwd(), filefilter = "lca10_k", quiet = TRUE)
fit_tab10 <- bind_rows(lapply(enum, function(m) m$summaries))
fit_tab10 <- fit_tab10[, intersect(
  c("Title","Parameters","LL","AIC","BIC","aBIC","Entropy",
    "T11_VLMR_PValue","T11_LMR_PValue"), names(fit_tab10))]
print(fit_tab10)
write.csv(fit_tab10, "enumeration_fit_table_10item.csv", row.names = FALSE)
# Apply the same judgment as before: BIC/aBIC elbow, LMR, class sizes >= 5%,
# no boundary estimates, interpretable profiles. Then set:
final_k <- 3   # <-- REVISIT after inspecting the 10-item enumeration!

# NOTE (sensitivity design): the enumeration is rerun under EACH dk_policy, into
# its own run_*/ folder. The first thing to check when comparing the two runs is
# whether they nominate the SAME K. If they do, and the profiles and the
# class->stunting gradient also agree, the Methods paragraph writes itself. If
# they do not, that disagreement IS the finding and must be reported, not
# resolved by picking the policy that gives the tidier answer.
#
# ISSUE (pre-existing, NOT fixed here): final_k is honoured by M1/M2 but M3 is
# hardwired to 3 classes (CLASSES = c(3); m3_model defines only C#1/C#2 and
# t1..t3; pM_mat and `specs` assume 3). If either run nominates K != 3, M3 and
# Sections 5-8 are silently wrong. Resolve K before trusting anything below.

# -----------------------------------------------------------------------------
# 2. BCH step (a): the shared measurement model; save BCH weights.
# -----------------------------------------------------------------------------
s1 <- mplusObject(
  TITLE = "10-item BCH step 1: measurement model, save BCH weights;",
  VARIABLE = paste0(
    wrap_stmt("USEVARIABLES =", food_items),
    wrap_stmt("CATEGORICAL  =", food_items),
    "CLASSES = c(", final_k, ");\n",
    # Design columns (spline + dummies) are carried as AUXILIARY so they land in
    # bch10_s1save.dat and are available to every step-2 model.
    wrap_stmt("AUXILIARY =", c("STUNT", design_cols, "WTC", "PSUC", "STRATC")),
    "WEIGHT = WT;\nSTRATIFICATION = STRAT;\nCLUSTER = PSU;\n",
    "MISSING = ALL(-9999);"),
  ANALYSIS = "TYPE = MIXTURE COMPLEX;\nESTIMATOR = MLR;\nSTARTS = 500 100;\nPROCESSORS = 4;",
  SAVEDATA = "FILE = bch10_s1save.dat;\nSAVE = BCH;",
  rdata = an,
  usevariables = c(food_items, "STUNT", design_cols,
                   "WT","PSU","STRAT","WTC","PSUC","STRATC"),
  autov = FALSE)
mplusModeler(s1, dataout = "bch10_s1.dat", modelout = "bch10_s1.inp",
             run = 1L, writeData = "always", hashfilename = FALSE)
r1 <- readModels("bch10_s1.out")
saved <- r1$savedata
bcols <- grep("^BCHW", names(saved), value = TRUE)

# FALLBACK: Mplus sometimes runs clean and writes the save file, but readModels
# fails to attach $savedata (version-dependent parsing). In that case read the
# .dat directly and recover the column names from the .out's SAVEDATA section
# ("Order and format of variables").
if ((is.null(saved) || length(bcols) == 0) && file.exists("bch10_s1save.dat")) {
  out_lines <- readLines("bch10_s1.out")
  i1 <- grep("Order and format of variables", out_lines)[1]
  i2 <- grep("Save file format", out_lines)[1]
  if (!is.na(i1) && !is.na(i2) && i2 > i1) {
    blk   <- out_lines[(i1 + 1):(i2 - 1)]
    blk   <- trimws(blk[trimws(blk) != ""])
    vnames <- toupper(sub("^(\\S+).*$", "\\1", blk))   # first token per line
    saved <- read.table("bch10_s1save.dat", header = FALSE,
                        na.strings = "*", col.names = vnames,
                        check.names = FALSE)
    bcols <- grep("^BCHW", names(saved), value = TRUE)
    cat("Fallback read of bch10_s1save.dat:", nrow(saved), "rows;",
        "columns:", paste(names(saved), collapse = " "), "\n")
  }
}

# Fail loudly here if step 1 didn't produce usable BCH data (otherwise the error
# surfaces confusingly downstream in fit_step2 as a NULL data frame).
if (is.null(saved) || length(bcols) == 0) {
  cat("\n--- STEP 1 DID NOT YIELD BCH DATA ---\n")
  print(r1$errors); print(r1$warnings)
  cat("savedata is null:", is.null(saved),
      "| file written:", file.exists("bch10_s1save.dat"), "\n")
  if (!is.null(saved)) cat("saved columns:", paste(names(saved), collapse = " "), "\n")
  stop("No BCH weights available. Open bch10_s1.out: check it converged, wrote ",
       "bch10_s1save.dat, and that the saved columns include BCHW1..BCHWk. ",
       "If the weight columns are named differently, set `bcols` by hand.")
}
print(r1$class_counts$modelEstimated)           # class proportions (the pi's)

# WPOOR (poorest-two Q1-Q2 vs rest) for M3's collapsed a-paths. Built from the
# saved wealth dummies (Q1 = all zero, Q2 = WQ2). Defined here so it is present
# regardless of whether the Item-G block runs.
saved$WPOOR <- as.integer(saved$WQ3 == 0 & saved$WQ4 == 0 & saved$WQ5 == 0)

# NORTH (zones 1-3) for M3's collapsed REGION a-path, reconstructed the same way:
# the 5 zone dummies ARE saved (they're in design_cols); a southern child has one
# of RSE/RSS/RSW = 1, a northern child (NC/NE/NW) has all three = 0. URBAN is saved
# directly (it's in design_cols), so no reconstruction needed for it.
saved$NORTH <- as.integer(saved$RSE == 0 & saved$RSS == 0 & saved$RSW == 0)

# -----------------------------------------------------------------------------
# Item F: DERIVE the substantive labels from the fitted profiles, do not assert.
# -----------------------------------------------------------------------------
# Mplus class numbering is arbitrary and start-value dependent; it need not agree
# across the two dk_policy runs. So the labels are COMPUTED from the item-response
# probabilities every run, and self-correct:
#   - rank classes by mean P(consume) across the nutrient-dense groups;
#   - lowest = "Minimal", highest = "Diverse";
#   - the middle class is "Plant-based" iff staple/plant items dominate animal-
#     source items, else "Mixed" (a signal to inspect the profile by hand).
# This makes class_names a function of the data, not of the run order, and turns
# Section 9's profile matching into a check rather than a load-bearing step.
ir <- r1$parameters$probability.scale %>%
  filter(category == 2) %>%
  transmute(class = as.integer(LatentClass), item = param, prob = est)
K_lab <- max(ir$class)
stopifnot(K_lab == 3)                          # labeller below is written for K = 3
mean_prob <- function(items)
  vapply(1:K_lab, function(k) mean(ir$prob[ir$class == k & ir$item %in% items]), numeric(1))

nutrient_dense <- c("GRAINS","LEGUMES","DAIRY","FLESH","EGGS","VITAPROD","OTHFV")
nd     <- mean_prob(nutrient_dense)
plant  <- mean_prob(c("GRAINS","LEGUMES"))
animal <- mean_prob(c("DAIRY","FLESH","EGGS"))
ord <- order(nd)                               # ord[1] lowest ... ord[3] highest
c_min <- ord[1]; c_mid <- ord[2]; c_div <- ord[3]

class_names <- setNames(rep(NA_character_, 3), as.character(1:3))
class_names[as.character(c_min)] <- "Minimal"
class_names[as.character(c_div)] <- "Diverse"
class_names[as.character(c_mid)] <- if (plant[c_mid] > animal[c_mid]) "Plant-based" else "Mixed"

cat("\n--- Derived class labels (verify against class_profiles_10item.png) ---\n")
print(data.frame(class = 1:3,
                 mean_nutrient_dense = round(nd, 3),
                 plant = round(plant, 3), animal = round(animal, 3),
                 label = class_names[as.character(1:3)]), row.names = FALSE)
# Guardrails: flag fragile labellings rather than trusting them silently.
if (diff(sort(nd))[1] < 0.05 || diff(sort(nd))[2] < 0.05)
  warning("Two classes are close on nutrient-dense consumption -- the ",
          "Minimal/Plant/Diverse ordering may not be robust. Inspect the profile.")
if (any(class_names == "Mixed"))
  warning("Middle class is animal-leaning; labelled 'Mixed'. Rename by hand if needed.")
# NOTE: the multinomial reference in M3 is the LAST class (C#3). Whether that is
# 'Minimal' depends on the fitted order above; the a-path tables now print the
# contrast class explicitly rather than implying an absolute effect.

# Item C: between-class stunting ORs are anchored to the MINIMAL class (its number
# is c_min, derived above), not to the arbitrary last class. odds(stunt | k) =
# exp(-t_k), so log OR(k vs Minimal) = t_{c_min} - t_k. These log-ORs are emitted
# as NEW parameters (log scale), so est +/- 1.96 se is the correct interval and
# exp() of the endpoints gives a properly asymmetric OR CI (no symmetric-on-OR
# approximation). Helper builds the "NEW(...)" + definitions for M1 and M3.
or_ref_class <- c_min
non_ref      <- setdiff(1:3, or_ref_class)
lor_block <- function(prefix) {                 # prefix "u" (M1) or "" (M3)
  nm  <- paste0(prefix, "LOR_", non_ref)        # e.g. uLOR_2, LOR_1 ...
  def <- paste0(sprintf("%s = t%d - t%d;\n", nm, or_ref_class, non_ref), collapse = "")
  list(names = nm, block = paste0("NEW(", paste(nm, collapse = " "), ");\n", def),
       classes = non_ref)
}
# Turn the log-OR NEW rows of a parsed result into a labelled OR table (exp of the
# log-scale delta CI). `contrast class vs Minimal`.
or_from_lor <- function(par, prefix) {
  nm <- paste0(prefix, "LOR_", non_ref)
  r  <- par[par$latent_class == "NEW" & par$param %in% toupper(nm), ]
  r  <- r[match(toupper(nm), r$param), ]
  data.frame(
    contrast = paste0(class_names[as.character(non_ref)], " vs Minimal"),
    OR    = exp(r$est),
    OR_lo = exp(r$est - 1.96 * r$se),
    OR_hi = exp(r$est + 1.96 * r$se), row.names = NULL)
}
# Class stunting probability from a threshold row, with a LOGIT-scale CI
# (plogis is monotone; the threshold's upper bound maps to the probability's
# lower bound, hence the swap). Replaces the old symmetric-on-probability CI.
prob_from_thresh <- function(est, se) {
  data.frame(p = plogis(-est), lo = plogis(-(est + 1.96 * se)),
             hi = plogis(-(est - 1.96 * se)))
}

# -----------------------------------------------------------------------------
# 2b. CLASSIFICATION / PROFILE PLOT of the step-1 measurement model.
#     Item-response probabilities P(consume | class) for the 10 food groups, one
#     line per class -- the same style as lca_profile_plot.R, drawn straight from
#     the model that the BCH step then uses (so the figure matches the classes).
# -----------------------------------------------------------------------------
prof <- r1$parameters$probability.scale %>%
  filter(category == 2) %>%                       # category 2 = consumed
  transmute(class = factor(LatentClass), item = param, prob = est)

item_order  <- food_items                         # 10 items, model order
item_pretty <- c("Breast milk","Grains","Legumes/nuts","Dairy","Flesh","Eggs",
                 "Vit-A produce","Other fruit/veg","Unhealthy foods","Palm/red oil")
prof$item <- factor(prof$item, levels = item_order, labels = item_pretty)

# Label classes by size (rename to your substantive pattern names once fixed).
props <- r1$class_counts$modelEstimated
lab   <- sprintf("%s (%.0f%%)", class_names[as.character(props$class)],
                 100 * props$proportion)
prof$class <- factor(prof$class, levels = as.character(props$class), labels = lab)

p_profiles <- ggplot(prof, aes(item, prob, colour = class, group = class)) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.3) +
  scale_y_continuous("Probability of consuming (past 24h)",
                     limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_x_discrete(NULL) +
  scale_colour_brewer("Dietary pattern", palette = "Dark2") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        panel.grid.minor = element_blank(), legend.position = "top",
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA)) +
  labs(title = sprintf("Dietary pattern profiles (%d-class LCA), NDHS 2024", final_k))
print(p_profiles)
ggsave("class_profiles_10item.png", p_profiles, width = 9, height = 5,
       dpi = 300, bg = "white")

# -----------------------------------------------------------------------------
# 3. BCH step (b): the three NESTED outcome models on the saved BCH data.
#    Classes are fixed by TRAINING = (BCH) in all three, so differences between
#    models are purely the structural paths.
# -----------------------------------------------------------------------------
K <- final_k
cls <- function(body) paste0(sapply(seq_len(K), function(k)
  paste0("%C#", k, "%\n", body(k))), collapse = "")

# NOTE: the old "at the means" constants (MA/MS/MW/MM, vbar, w0/w1) are gone.
# Under dummy coding, "the mean covariate profile" is a child who is fractionally
# in several quintiles at once -- an impossible person. Adjusted class-specific
# stunting probabilities are produced instead by g-computation over the observed
# covariate distribution (Section 5), which only ever evaluates real profiles.

fit_step2 <- function(name, model_syntax, use_covs, constraint = NULL,
                      extra_covs = character(0),
                      analysis = "TYPE = MIXTURE COMPLEX;\nESTIMATOR = MLR;\nSTARTS = 0;") {
  usev <- c("STUNT", if (use_covs) design_cols, extra_covs, bcols)
  obj <- mplusObject(
    TITLE = paste0("BCH step 2 - ", name, ";"),
    VARIABLE = paste0(
      wrap_stmt("USEVARIABLES =", usev),
      "CATEGORICAL = STUNT;\nCLASSES = c(", K, ");\n",
      wrap_stmt("TRAINING =", c(bcols, "(BCH)")),
      "WEIGHT = WTC;\nSTRATIFICATION = STRATC;\nCLUSTER = PSUC;\n",
      "MISSING = ALL(-9999);"),
    ANALYSIS = analysis,
    MODEL = model_syntax,
    MODELCONSTRAINT = constraint,          # NULL -> omitted
    OUTPUT = "CINTERVAL;\nTECH3;",         # item D: parameter covariance for MC draws
    rdata = saved,
    usevariables = c(usev, "WTC","PSUC","STRATC"),
    autov = FALSE)
  mplusModeler(obj, dataout = paste0(name, ".dat"), modelout = paste0(name, ".inp"),
               run = 1L, writeData = "always", hashfilename = FALSE)
  readModels(paste0(name, ".out"))
}

# ---- M1: stunting on classes ONLY --------------------------------------------
# Thresholds are already labeled t1..t3, so a MODEL CONSTRAINT can emit the
# UNADJUSTED class stunting probabilities and the between-pattern odds ratios
# with delta-method CIs -- directly comparable to M2/M3's adjusted versions.
# (Mplus also prints the probabilities in RESULTS IN PROBABILITY SCALE; the
# constraint adds the CONTRASTS, which is what tests whether classes differ.)
m1_syntax <- paste0("%OVERALL%\n",
                    cls(function(k) paste0("[STUNT$1] (t", k, ");\n")))
m1_lor <- lor_block("u")                                   # anchored to Minimal
M1 <- fit_step2("bch10_m1_classonly", m1_syntax, use_covs = FALSE,
                constraint = m1_lor$block)

m1par <- read_mplus_model_results("bch10_m1_classonly.out")

# Unadjusted class stunting probabilities: point + LOGIT-scale CI from thresholds.
m1th_all <- subset(m1par, section == "Thresholds" & param == "STUNT$1")
m1prob <- cbind(
  pattern = class_names[m1th_all$latent_class],
  with(m1th_all, prob_from_thresh(est, se)))
names(m1prob)[names(m1prob) %in% c("p","lo","hi")] <- c("est","lo95","hi95")
m1prob$param <- paste0("U_C", m1th_all$latent_class)       # kept for Section 6 reuse
cat("\n--- M1 UNADJUSTED stunting probability by pattern (logit-scale 95% CI) ---\n")
print(m1prob[, c("pattern","est","lo95","hi95")], row.names = FALSE)

# Unadjusted between-pattern ORs, anchored to Minimal, exp of the log-scale CI.
m1or <- or_from_lor(m1par, "u")
cat("\n--- M1 UNADJUSTED odds of stunting vs Minimal (95% CI) ---\n")
print(transform(m1or, OR = round(OR, 2), OR_lo = round(OR_lo, 2), OR_hi = round(OR_hi, 2)),
      row.names = FALSE)
write.csv(m1prob, "m1_unadjusted_probs.csv", row.names = FALSE)
write.csv(m1or,   "m1_unadjusted_ORs.csv",   row.names = FALSE)
# An OR whose CI excludes 1 is a real unadjusted class difference; compare with
# M3's adjusted ORs (also vs Minimal) to see what covariate adjustment changes.

# ---- M2: M1 + direct covariate -> stunting paths ------------------------------
# Covariates enter as the design columns (spline + dummies). No MODEL CONSTRAINT:
# the "at the means" probabilities it used to emit are undefined under dummy
# coding, so adjusted class probabilities come from g-computation (below /
# Section 5), which only evaluates real covariate profiles.
m2_syntax <- paste0(
  "%OVERALL%\n",
  on_block("STUNT", blab),
  cls(function(k) paste0("[STUNT$1] (t", k, ");\n")))
M2 <- fit_step2("bch10_m2_covadj", m2_syntax, use_covs = TRUE, constraint = NULL)
m2par <- read_mplus_model_results("bch10_m2_covadj.out")

# ---- M2 adjusted class stunting probabilities by g-computation ----------------
# For each real child compute P(stunt | class k, own covariates), then survey-
# average. This is the estimand the deleted P_C1..P_C3 was approximating, done
# correctly (no synthetic mean-covariate child). Reused by Step C2 and Section 6.
sp2 <- c(list(t1 = c("Thresholds","STUNT$1","1"),
              t2 = c("Thresholds","STUNT$1","2"),
              t3 = c("Thresholds","STUNT$1","3")),
         setNames(lapply(design_cols, function(cc) c("STUNT.ON", cc, "1")), bcols_v))
th2_hat <- vapply(sp2, function(s) {
  r <- m2par[m2par$section == s[1] & m2par$param == s[2] & m2par$latent_class == s[3], ]
  r$est[1] }, numeric(1))
th2_se  <- vapply(sp2, function(s) {
  r <- m2par[m2par$section == s[1] & m2par$param == s[2] & m2par$latent_class == s[3], ]
  r$se[1]  }, numeric(1))
stopifnot(!anyNA(th2_hat), !anyNA(th2_se))
f2 <- function(th) {                        # average marginal P(stunt | class k)
  pY <- pY_mat(th, Vb); vapply(1:3, function(k) wm(pY[, k]), numeric(1))
}
p2_hat <- f2(th2_hat)
d2  <- draw_params(M2, th2_hat, th2_se, B = 2000)      # item D: correlated draws
mc2 <- t(apply(d2, 1, function(r) f2(setNames(r, names(th2_hat)))))
m2_amp <- data.frame(
  model = "M2 (covariate-adjusted)", pattern = class_names[as.character(1:3)],
  est = p2_hat,
  lo95 = apply(mc2, 2, quantile, .025, na.rm = TRUE),
  hi95 = apply(mc2, 2, quantile, .975, na.rm = TRUE))
cat("\n--- M2 adjusted stunting probability by pattern (g-computation, 95% CI) ---\n")
print(transform(m2_amp[, c("pattern","est","lo95","hi95")],
                est = round(est, 3), lo95 = round(lo95, 3), hi95 = round(hi95, 3)),
      row.names = FALSE)

# ---- Step C2: does covariate adjustment explain the class -> stunting gradient?
#      M1 (unadjusted) vs M2 (adjusted), same fixed classes. Flattening = covariates
#      explain part of the crude diet-stunting association; unchanged = real.
m1th  <- subset(m1par, section == "Thresholds" & param == "STUNT$1")
m1th$P_unadj <- 1 / (1 + exp(m1th$est))
m1th$pattern <- class_names[m1th$latent_class]

c2 <- merge(m1th[, c("pattern","P_unadj")],
            setNames(m2_amp[, c("pattern","est")], c("pattern","P_adj")),
            by = "pattern")
c2$shift <- c2$P_adj - c2$P_unadj
c2 <- c2[order(c2$P_adj), ]
cat("\n--- Step C2: unadjusted (M1) vs adjusted (M2) stunting probability ---\n")
print(transform(c2, P_unadj = round(P_unadj, 3), P_adj = round(P_adj, 3),
                shift = round(shift, 3)), row.names = FALSE)
cat(sprintf("Gradient (max-min P): M1 unadjusted = %.3f, M2 adjusted = %.3f\n",
            diff(range(c2$P_unadj)), diff(range(c2$P_adj))))

# Which covariates are doing the adjusting (M2 STUNT ON effects, as ORs):
m2cov <- subset(m2par, section == "STUNT.ON" & latent_class == "1")
m2cov$OR    <- round(exp(m2cov$est), 2)
m2cov$OR_lo <- round(exp(m2cov$est - 1.96 * m2cov$se), 2)
m2cov$OR_hi <- round(exp(m2cov$est + 1.96 * m2cov$se), 2)
cat("\n--- M2 covariate effects on stunting (adjustment set), as ORs ---\n")
print(m2cov[, c("param","OR","OR_lo","OR_hi","pval")], row.names = FALSE)
write.csv(c2, "m1_vs_m2_class_probs.csv", row.names = FALSE)

# -----------------------------------------------------------------------------
# Item G: TEST the equal-slopes assumption for covariate x dietary class.
# -----------------------------------------------------------------------------
# The NDE/NIE decomposition identifies natural effects only if the outcome model
# has NO exposure-by-mediator interaction. For each covariate we compare an
# equal-slopes model (nested; = M2, all slopes common) with one that frees that
# covariate's slope(s) across class, via the Satorra-Bentler SCALED loglikelihood
# difference (MLR LLs are not chi-square-differenced directly; Asparouhov-Muthen).
#
# Each covariate is tested at the SAME RESOLUTION as its main effect, with a
# coarser binary fallback ONLY if the full model won't converge (thin cells in the
# ~24% smallest class). A spline main effect deserves a spline interaction, not a
# median split, unless the data can't support it.
#   WEALTH -- full: 4 dummies x class (df 8);    fallback: poorest-two vs rest (df 2)
#   AGE    -- full: 3 spline cols x class (df 6); fallback: median split (df 2)
#   EDUC   -- full: 2 dummies x class (df 4);     fallback: secondary+ vs rest (df 2)
# Non-convergence of a FULL model is itself reportable (that interaction is not
# identified at this n) -- we fall back, we don't tune. Whole block is wrapped so
# it can NEVER block M3 / Sections 5-8.
# -----------------------------------------------------------------------------

# Extra binary covariates for the coarse fallbacks, attached to the saved BCH data.
# saved is row-aligned with `an` (BCH save preserves input order) -- verified here
# on shared columns before we borrow AGEM from `an` (AGEM itself was not saved).
stopifnot(nrow(saved) == nrow(an),
          all(saved$WQ5 == an$WQ5), all(saved$SEXF == an$SEXF),
          all(saved$STUNT == an$STUNT))
saved$WPOOR  <- as.integer(saved$WQ3 == 0 & saved$WQ4 == 0 & saved$WQ5 == 0)  # Q1-Q2 = 1
age_med      <- median(an$AGEM)
saved$AGEMED <- as.integer(an$AGEM > age_med)                                 # older = 1
cat(sprintf("\nAge median split at %.1f months (younger n=%d, older n=%d)\n",
            age_med, sum(saved$AGEMED == 0), sum(saved$AGEMED == 1)))

sb_scaled_diff <- function(m0, m1) {           # m0 nested (fewer params) in m1
  g <- function(m, k) m$summaries[[k]]
  L0 <- g(m0,"LL");  L1 <- g(m1,"LL")
  p0 <- g(m0,"Parameters"); p1 <- g(m1,"Parameters")
  c0 <- g(m0,"LLCorrectionFactor"); c1 <- g(m1,"LLCorrectionFactor")
  if (is.null(c0) || is.null(c1)) return(NULL)
  cd <- (p0 * c0 - p1 * c1) / (p0 - p1)
  if (!is.finite(cd) || cd <= 0) return(NULL)
  TRd <- -2 * (L0 - L1) / cd; df <- p1 - p0
  data.frame(chisq = TRd, df = df, p = pchisq(TRd, df, lower.tail = FALSE))
}
converged <- function(m) !is.null(m) && length(m$errors) == 0 &&
                         !is.null(m$summaries$LL)

# Free a set of terms across class (declare in %OVERALL% first, then re-mention per
# class -- Mplus ignores class-specific ON not declared in OVERALL).
free_syntax <- function(common_labelled, freed_terms) paste0(
  "%OVERALL%\n", on_block("STUNT", common_labelled),
  "STUNT ON ", paste(freed_terms, collapse = " "), ";\n",
  cls(function(k) paste0("[STUNT$1] (t", k, ");\n",
                         "STUNT ON ", paste(freed_terms, collapse = " "), ";\n")))
common_syntax <- function(common_labelled, common_extra) paste0(
  "%OVERALL%\n", on_block("STUNT", common_labelled),
  "STUNT ON ", paste(common_extra, collapse = " "), ";\n",
  cls(function(k) paste0("[STUNT$1] (t", k, ");\n")))

# One reusable test. `full_terms` are design columns freed at full resolution;
# `coarse_col` is the single binary term used if the full model won't converge
# (it REPLACES `full_terms` in the covariate set, avoiding collinearity).
run_interaction <- function(tag, full_terms, coarse_col, full_lab, coarse_lab,
                            full_or_ok) {
  cat(sprintf("\n--- Item G: %s x class interaction (Satorra-Bentler scaled) ---\n", tag))
  res <- tryCatch({
    # FULL: free full_terms across class; everything else common (= M2 as m0).
    m1f <- free_syntax(blab[setdiff(design_cols, full_terms)], full_terms)
    M1f <- fit_step2(paste0("bch10_gx_", tolower(tag), "_full"), m1f, use_covs = TRUE,
                     analysis = paste0("TYPE = MIXTURE COMPLEX;\nESTIMATOR = MLR;\n",
                                       "STARTS = 0;\nMITERATIONS = 5000;"))
    sb <- if (converged(M1f)) sb_scaled_diff(M2, M1f) else NULL
    if (!is.null(sb))
      list(sb = sb, used = sprintf("FULL (%s, df=%d)", full_lab, sb$df),
           out = paste0("bch10_gx_", tolower(tag), "_full.out"),
           terms = full_terms, or_lab = full_lab, or_ok = full_or_ok)
    else {
      cat("  full interaction did not converge; falling back to the binary contrast.\n")
      # COARSE: represent this covariate by coarse_col ALONE (replaces full_terms),
      # everything else unchanged; test coarse_col common vs freed.
      others <- setdiff(design_cols, full_terms)              # other covariates, kept
      m0c <- common_syntax(blab[others], coarse_col)
      m1c <- free_syntax(blab[others], coarse_col)
      M0c <- fit_step2(paste0("bch10_gx_", tolower(tag), "_c0"), m0c, use_covs = FALSE,
                       extra_covs = c(others, coarse_col))
      M1c <- fit_step2(paste0("bch10_gx_", tolower(tag), "_c1"), m1c, use_covs = FALSE,
                       extra_covs = c(others, coarse_col))
      sb <- if (converged(M0c) && converged(M1c)) sb_scaled_diff(M0c, M1c) else NULL
      list(sb = sb, used = sprintf("COARSE (%s, df=2)", coarse_lab),
           out = paste0("bch10_gx_", tolower(tag), "_c1.out"),
           terms = coarse_col, or_lab = coarse_lab, or_ok = TRUE)
    }
  }, error = function(e) { cat("  [", tag, "] skipped -- ", conditionMessage(e), "\n",
                               sep = ""); NULL })
  if (is.null(res) || is.null(res$sb)) {
    cat("  could not test ", tag, " (no converged model pair).\n", sep = ""); return(invisible())
  }
  sb <- res$sb
  cat("Contrast used:", res$used, "\n")
  print(transform(sb, chisq = round(chisq, 2), p = signif(p, 3)), row.names = FALSE)
  cat(if (sb$p < 0.05)
        sprintf(paste0("  -> REJECT equal %s slopes: its effect on stunting differs by dietary\n",
                       "     pattern. The single-slope NDE/NIE is NOT admissible for %s; carry the\n",
                       "     interaction (4-way decomposition) or report within class.\n"), tag, tag)
      else
        sprintf("  -> No evidence against equal %s slopes across patterns.\n", tag))
  sb$exposure <- tag; sb$contrast <- res$used
  write.csv(sb, paste0("G_", tolower(tag), "_interaction_test.csv"), row.names = FALSE)

  # Per-class freed term(s): ORs where interpretable (dummies/binary), else raw
  # coefficients (spline columns are not single ORs).
  gp <- read_mplus_model_results(res$out)
  gw <- subset(gp, section == "STUNT.ON" & param %in% toupper(res$terms))
  if (nrow(gw)) {
    gw$pattern <- class_names[gw$latent_class]
    gw$value   <- if (res$or_ok) round(exp(gw$est), 2) else round(gw$est, 3)
    cat(sprintf("  Per-class %s term(s) [%s]:\n", tag,
                if (res$or_ok) paste0("OR, ", res$or_lab) else "spline coef"))
    print(gw[, c("pattern","param","value","pval")], row.names = FALSE)
  }
  invisible(sb)
}

g_tests <- list(
  run_interaction("WEALTH", c("WQ2","WQ3","WQ4","WQ5"), "WPOOR",
                  "4 wealth dummies x class", "poorest-two Q1-Q2 vs Q3-Q5", TRUE),
  run_interaction("AGE",    c("AGE1","AGE2","AGE3"),     "AGEMED",
                  "3 age-spline cols x class", "older vs younger (median split)", FALSE),
  run_interaction("EDUC",   c("MEDPRIM","MEDSEC"),       "MEDSEC",
                  "2 education dummies x class", "secondary+ vs none/primary", TRUE))

# Compact summary across the three interaction tests.
g_summary <- do.call(rbind, Filter(Negate(is.null), g_tests))
if (!is.null(g_summary) && nrow(g_summary)) {
  cat("\n--- Item G summary: covariate x class interactions ---\n")
  print(transform(g_summary[, c("exposure","contrast","df","chisq","p")],
                  chisq = round(chisq, 2), p = signif(p, 3)), row.names = FALSE)
  if (any(g_summary$p < 0.05))
    cat("  NOTE: at least one interaction is significant -- the additive NDE/NIE\n",
        "  decomposition in Section 5 understates effect modification for that\n",
        "  covariate. Consider a 4-way decomposition or within-class reporting.\n")
  write.csv(g_summary, "G_interaction_tests_summary.csv", row.names = FALSE)
}

# ---- M3: M2 + covariates -> CLASS paths (the mediation structure) -------------
# a-paths (C#k ON design cols), c'-paths (STUNT ON design cols), b-paths (class
# thresholds). Written for K = 3, multinomial reference = C#3. The constraint
# emits only the between-class ORs; probabilities and decomposition are g-computed.
m3_model <- paste0(
  "%OVERALL%\n",
  "[C#1] (g1);\n[C#2] (g2);\n",
  on_block("C#1", a1lab),
  on_block("C#2", a2lab),
  on_block("STUNT", blab),
  "%C#1%\n[STUNT$1] (t1);\n%C#2%\n[STUNT$1] (t2);\n%C#3%\n[STUNT$1] (t3);")

# MODEL CONSTRAINT now carries ONLY the between-class stunting ORs. The entire
# counterfactual decomposition (TE/NDE/NIE, mediator distribution, adjusted class
# probabilities) has moved to the R g-computation in Section 5, for two reasons:
#   (i)  under dummy + spline coding, the old "hold covariates at their means"
#        constraint would evaluate an impossible fractional-membership child;
#   (ii) the R g-computation standardizes over the OBSERVED covariate distribution
#        (every child at a real profile) and already produced the identical
#        estimands -- the Mplus decomp_tab merely duplicated it.
# Between-class stunting ORs anchored to Minimal (log scale; item C). The full
# decomposition and adjusted probabilities are g-computed in Section 5.
m3_lor <- lor_block("")                                    # LOR_k = log OR(k vs Minimal)
m3_constraint <- m3_lor$block

M3obj <- mplusObject(
  TITLE = "BCH step 2 - bch10_m3_mediation;",
  VARIABLE = paste0(
    # outcome design (full wealth dummies) + WPOOR (collapsed wealth for a-paths)
    wrap_stmt("USEVARIABLES =", c("STUNT", union(design_cols, design_a), bcols)),
    "CATEGORICAL = STUNT;\nCLASSES = c(3);\n",
    wrap_stmt("TRAINING =", c(bcols, "(BCH)")),
    "WEIGHT = WTC;\nSTRATIFICATION = STRATC;\nCLUSTER = PSUC;\n",
    "MISSING = ALL(-9999);"),
  ANALYSIS = "TYPE = MIXTURE COMPLEX;\nESTIMATOR = MLR;\nSTARTS = 0;",
  MODEL = m3_model,
  MODELCONSTRAINT = m3_constraint,
  OUTPUT = "CINTERVAL;\nTECH3;",             # item D: TECH3 = parameter covariance
  rdata = saved,
  usevariables = c("STUNT", union(design_cols, design_a), bcols, "WTC","PSUC","STRATC"),
  autov = FALSE)
mplusModeler(M3obj, dataout = "bch10_m3_mediation.dat",
             modelout = "bch10_m3_mediation.inp",
             run = 1L, writeData = "always", hashfilename = FALSE)
M3 <- readModels("bch10_m3_mediation.out")

# -----------------------------------------------------------------------------
# CONVERGENCE DIAGNOSTIC (added confounders: URBAN, REGION/NORTH, MHEIGHT).
# The point of this run is to see whether the new a-path covariates (URBAN, NORTH)
# reintroduce the identification failure that wealth had. Surface it explicitly:
#   - any Mplus errors/warnings in the .out (esp. "empty cells", "FIXED", singular)
#   - any a-path parameter with se == 0 or |est| absurd (the fixed-param signature)
# so you get a clear verdict rather than a silently-degenerate fit.
m3warn <- c(M3$errors, M3$warnings)
if (length(m3warn)) {
  cat("\n*** M3 Mplus messages (READ THESE) ***\n")
  for (w in m3warn) cat("  - ", paste(w, collapse = " "), "\n", sep = "")
  flagged <- any(grepl("empty cell|FIXED|singular|not identified|saddle",
                        unlist(m3warn), ignore.case = TRUE))
  if (flagged)
    cat("  >>> An identification-type warning fired. The added a-path covariate is\n",
        "  >>> likely the cause (as WEALTH was). Options: collapse REGION differently,\n",
        "  >>> drop URBAN/NORTH from design_a (outcome-side only), or set ADD_MHEIGHT.\n")
} else cat("\nM3: no Mplus errors/warnings.\n")
# Zero-SE / fixed-parameter scan on the a-paths (the concrete degeneracy signature)
.m3chk <- tryCatch(read_mplus_model_results("bch10_m3_mediation.out"),
                   error = function(e) NULL)
if (!is.null(.m3chk)) {
  ap <- .m3chk[grepl("^C#[0-9]+\\.ON$", .m3chk$section), ]
  bad <- ap[is.na(ap$se) | ap$se == 0 | abs(ap$est) > 15, ]
  if (nrow(bad)) {
    cat("\n*** Degenerate a-path parameters (se=0 or |est|>15) -- NOT converged cleanly:\n")
    print(bad[, c("section","param","est","se")], row.names = FALSE)
  } else cat("M3 a-paths: all finite SEs, no fixed/degenerate parameters. Looks estimable.\n")
}

# -----------------------------------------------------------------------------
# 4. Compare the nested models + read each piece.
# -----------------------------------------------------------------------------
grab <- function(m, nm) if (!is.null(m$summaries[[nm]])) m$summaries[[nm]] else NA
nested_tab <- data.frame(
  Model      = c("M1 class-only", "M2 +covariates", "M3 mediation"),
  Parameters = sapply(list(M1, M2, M3), grab, "Parameters"),
  LL         = sapply(list(M1, M2, M3), grab, "LL"),
  AIC        = sapply(list(M1, M2, M3), grab, "AIC"),
  BIC        = sapply(list(M1, M2, M3), grab, "BIC"),
  aBIC       = sapply(list(M1, M2, M3), grab, "aBIC"))
print(nested_tab)
write.csv(nested_tab, "nested_models_fit.csv", row.names = FALSE)
# MLR loglikelihood difference tests between nested models need the
# Satorra-Bendler scaled difference (use the LL + scaling correction factors from
# each .out; see statmodel.com "chi-square difference testing using MLR").

# Key parameters:
#   M1: thresholds t1..tK      -> unadjusted class -> stunting gradient
#   M2: STUNT.ON rows          -> direct covariate effects (log-odds)
#       thresholds t1..tK      -> ADJUSTED class -> stunting gradient
#   M3: C#k ON rows            -> covariate -> class membership (multinomial,
#                                  reference = last class)  [the "a" paths]
#       STUNT.ON rows          -> direct covariate -> stunting   [the "c'" paths]
#       thresholds t1..tK      -> class -> stunting              [the "b" paths]
m3par <- read_mplus_model_results("bch10_m3_mediation.out")

# Attach substantive pattern names to the class-indexed rows.
m3par$pattern <- NA_character_
in_lc <- m3par$latent_class %in% names(class_names)
m3par$pattern[in_lc] <- class_names[m3par$latent_class[in_lc]]
onC <- grepl("^C#[0-9]+\\.ON$", m3par$section)               # a-path rows: C#k ON
m3par$pattern[onC] <- class_names[sub("^C#([0-9]+)\\.ON$", "\\1", m3par$section[onC])]

print(subset(m3par, section == "STUNT.ON" & latent_class == "1",           # c'-paths
             c(param, est, se, pval)))
print(subset(m3par, onC, c(pattern, section, param, est, se, pval)))        # a-paths
print(subset(m3par, section == "Thresholds", c(pattern, param, est, se, pval)))  # b-paths

# ---- Between-class stunting ORs, anchored to Minimal, exp of the log-scale CI --
m3or <- or_from_lor(m3par, "")
cat("\n--- Adjusted odds of stunting vs Minimal (95% CI) ---\n")
print(transform(m3or, OR = round(OR, 2), OR_lo = round(OR_lo, 2), OR_hi = round(OR_hi, 2)),
      row.names = FALSE)
write.csv(m3or, "m3_adjusted_ORs.csv", row.names = FALSE)
# NOTE: adjusted class-specific stunting PROBABILITIES and the full TE/NDE/NIE
# decomposition are produced by g-computation in Section 5 (amp_stunt_class,
# amp_decomp), which standardizes over the observed covariate distribution rather
# than an impossible mean-covariate child. The old "at the means" figure
# (stunting_by_class_M3.png) is replaced by stunting_by_class_AMP.png there.

# -----------------------------------------------------------------------------
# Item B(1): DIAGNOSE the a-paths. BCH is validated for latent class -> distal
# OUTCOME; M3 also fits C ON covariates (the ANTECEDENT direction), which is
# R3STEP's remit, not BCH's. Fit the covariate->class model the CORRECT way
# (R3STEP, off the same measurement model) and lay it beside M3's a-paths.
#   close agreement -> the concern is theoretical; note it and keep M3's NIE.
#   divergence       -> the a-paths (hence the mediator distribution and NIE) are
#                       biased; report a-paths from R3STEP, b-paths from BCH, and
#                       drop the single-number indirect effect.
# R3STEP is a step-1 AUXILIARY option, so this refits the measurement model with
# the design columns as R3STEP auxiliaries and reads the multinomial regression.
# Wrapped so a failure is non-fatal -- this is a diagnostic, not a deliverable.
# -----------------------------------------------------------------------------
tryCatch({
r3step_obj <- mplusObject(
  TITLE = "R3STEP: covariates predicting class (correct antecedent 3-step);",
  VARIABLE = paste0(
    wrap_stmt("USEVARIABLES =", food_items),
    wrap_stmt("CATEGORICAL  =", food_items),
    "CLASSES = c(", final_k, ");\n",
    wrap_stmt("AUXILIARY =", c(design_cols, "(R3STEP)")),
    "WEIGHT = WT;\nSTRATIFICATION = STRAT;\nCLUSTER = PSU;\n",
    "MISSING = ALL(-9999);"),
  ANALYSIS = "TYPE = MIXTURE COMPLEX;\nESTIMATOR = MLR;\nSTARTS = 500 100;\nPROCESSORS = 4;",
  rdata = an,
  usevariables = c(food_items, design_cols, "WT","PSU","STRAT"),
  autov = FALSE)
mplusModeler(r3step_obj, dataout = "bch10_r3step.dat", modelout = "bch10_r3step.inp",
             run = 1L, writeData = "always", hashfilename = FALSE)
R3 <- readModels("bch10_r3step.out")

# R3STEP multinomial results land in different slots across MplusAutomation
# versions; try the parsed table, else parse the .out section directly.
read_r3step <- function(M, outfile) {
  p <- M$parameters
  cand <- p[["r3step"]]
  if (is.null(cand))
    cand <- p[["unstandardized"]][grepl("\\.ON$", p[["unstandardized"]]$paramHeader), ]
  if (!is.null(cand) && nrow(cand)) {
    return(data.frame(section = toupper(cand$paramHeader), param = toupper(cand$param),
                      est = cand$est, se = cand$se,
                      latent_class = as.character(cand$LatentClass)))
  }
  # last resort: my generic parser (handles the MODEL RESULTS-style block)
  tryCatch(read_mplus_model_results(outfile), error = function(e) NULL)
}
r3tab <- if (length(R3$errors)) NULL else read_r3step(R3, "bch10_r3step.out")

if (length(R3$errors)) {
  cat("\n[Item B] R3STEP did not estimate. Mplus errors:\n")
  cat(unlist(R3$errors), sep = "\n")
} else if (is.null(r3tab) || !any(grepl("^C#[0-9]+\\.ON$", r3tab$section))) {
  cat("\n[Item B] Could not locate R3STEP multinomial coefficients automatically.\n",
      "Open bch10_r3step.out -> 'TESTS OF CATEGORICAL LATENT VARIABLE MULTINOMIAL\n",
      "LOGISTIC REGRESSIONS' and compare C#k ON rows with M3's a-paths by hand.\n")
} else {
  r3a <- subset(r3tab, grepl("^C#[0-9]+\\.ON$", section))
  r3a$cls <- sub("^C#([0-9]+)\\.ON$", "\\1", r3a$section)
  m3a <- subset(m3par, onC)
  m3a$cls <- sub("^C#([0-9]+)\\.ON$", "\\1", m3a$section)
  cmpB <- merge(
    setNames(r3a[, c("cls","param","est","se")], c("cls","param","r3_est","r3_se")),
    setNames(m3a[, c("cls","param","est","se")], c("cls","param","m3_est","m3_se")),
    by = c("cls","param"))
  cmpB$pattern <- class_names[cmpB$cls]
  cmpB$diff    <- cmpB$m3_est - cmpB$r3_est
  # flag coefficients that disagree beyond joint sampling noise
  cmpB$z_gap   <- cmpB$diff / sqrt(cmpB$r3_se^2 + cmpB$m3_se^2)
  cmpB <- cmpB[order(-abs(cmpB$z_gap)), ]
  cat("\n--- Item B: BCH a-paths (M3) vs R3STEP a-paths (log-odds vs C#3 ref) ---\n")
  print(transform(cmpB[, c("pattern","param","r3_est","m3_est","diff","z_gap")],
                  r3_est = round(r3_est,3), m3_est = round(m3_est,3),
                  diff = round(diff,3), z_gap = round(z_gap,2)), row.names = FALSE)
  write.csv(cmpB, "B_bch_vs_r3step_apaths.csv", row.names = FALSE)
  maxz <- max(abs(cmpB$z_gap), na.rm = TRUE)
  cat(if (maxz > 1.96)
        paste0("  -> Some a-paths DIVERGE (|z_gap| = ", round(maxz,2), " > 1.96). Treat M3's\n",
               "     NIE/PROP with caution; prefer R3STEP a-paths + BCH b-paths reported\n",
               "     separately, and drop the single indirect-effect number.\n")
      else
        paste0("  -> a-paths AGREE (max |z_gap| = ", round(maxz,2), "). The BCH-direction\n",
               "     concern is theoretical here; M3's mediator model is usable.\n"))
  # NOTE: R3STEP and M3 must share the SAME class numbering for this to line up.
  # Both are built on the identical measurement model / start seed, so they do;
  # if a future run reseeds one only, re-derive labels before trusting the merge.
}
}, error = function(e)
  cat("\n[Item B] skipped -- R3STEP failed (", conditionMessage(e),
      "). Main pipeline continues.\n", sep = ""))

# -----------------------------------------------------------------------------
# Mediation caveats (important for the write-up):
#   - With a NOMINAL latent mediator there is no single product-of-coefficients
#     indirect effect: "a*b" does not apply. M3 estimates the mediation
#     STRUCTURE (all paths jointly); quantifying "the indirect effect" requires
#     counterfactual definitions for categorical mediators. A practical summary
#     is the change in the covariate ORs between M2 and M3-style specifications,
#     plus class-membership + class-risk paths reported side by side.
#   - In M3 the covariates now inform class formation via the C ON regression --
#     the entropy/BCH machinery still protects the measurement model, but check
#     that the class proportions and profiles remain essentially those of step 1
#     (large shifts signal instability).
#   - Same cross-sectional caution as ever: this is an associational path
#     structure, not causal mediation.
# =============================================================================

# =============================================================================
# 5. AVERAGE MARGINAL (adjusted) PROBABILITIES, with CIs  [g-computation]
# -----------------------------------------------------------------------------
# For each REAL child, evaluate the fitted M3 outcome and mediator models at a
# chosen covariate level (via set_level(), Section 0c), keep everything else as
# observed, then survey-average. Only real covariate profiles are ever evaluated
# -- no "mean-covariate" child. Produces:
#   (1) class -> stunting        : standardized stunting probability per pattern;
#   (2) covariate -> stunting     : standardized stunting prevalence by level (the
#                                   class mix also responds -> "total");
#   (3) covariate -> class        : standardized membership probability by level;
#   (4) TE / NDE / NIE / PROP for the decomposed exposures (WEALTH, MEDUC).
#
# CIs are Monte Carlo. Item D: draws come from the TECH3 parameter covariance
# (correlation-aware) via draw_params(); if TECH3 can't be aligned it falls back
# to independent draws with a warning and a pointer to the PSU bootstrap, which
# remains the honest publication interval (it alone propagates uncertainty in the
# step-1 BCH weights). Point estimates are exact regardless.
# pY_mat/pM_mat/Vb/Va/wm/blocks/set_level/grid/EXPO_AMP all live in Section 0c.
# NOTE: the WEALTH indirect path (NIE_WEALTH) is at poorest-two-vs-rest resolution
# because M3's a-paths collapse wealth to WPOOR (see the Section 0c note on the
# empty BCH-weighted Q1 x class-2 cell); the direct path uses full wealth dummies.
# -----------------------------------------------------------------------------

# ---- pull M3 parameters (estimate + SE), keyed to the design columns ----------
pick <- function(sec, prm, lc) {
  r <- m3par[m3par$section == sec & m3par$param == prm & m3par$latent_class == lc, ]
  c(r$est[1], r$se[1])
}
specs <- c(
  list(t1 = c("Thresholds","STUNT$1","1"), t2 = c("Thresholds","STUNT$1","2"),
       t3 = c("Thresholds","STUNT$1","3"),
       g1 = c("Intercepts","C#1","C"),      g2 = c("Intercepts","C#2","C")),
  setNames(lapply(design_cols, function(cc) c("STUNT.ON", cc, "1")), bcols_v),  # b: full wealth
  setNames(lapply(design_a,    function(cc) c("C#1.ON",   cc, "C")), a1cols_v), # a: WPOOR
  setNames(lapply(design_a,    function(cc) c("C#2.ON",   cc, "C")), a2cols_v))
theta_hat <- sapply(specs, function(s) pick(s[1], s[2], s[3])[1])
theta_se  <- sapply(specs, function(s) pick(s[1], s[2], s[3])[2])
stopifnot(!anyNA(theta_hat), !anyNA(theta_se))     # all M3 params were found

# ---- all quantities as one named vector, given a parameter vector ------------
# Uses BOTH designs: pY_mat on the outcome design (Vb, full wealth), pM_mat on the
# mediator design (Va, WPOOR). set_level() updates both consistently per level.
f <- function(th) {
  out <- numeric(0)
  pY <- pY_mat(th, Vb)                                       # (1) class -> stunting
  for (k in 1:3) out[paste0("stunt_class", k)] <- wm(pY[, k])
  base <- list(a = Va, b = Vb)
  for (i in seq_len(nrow(grid))) {                           # (2) & (3) by level
    Vx  <- set_level(base, grid$cov[i], grid$level[i])
    pYx <- pY_mat(th, Vx$b); pMx <- pM_mat(th, Vx$a)
    tag <- paste0(grid$cov[i], "_", grid$level[i])
    out[paste0("stunt_", tag)] <- wm(rowSums(pMx * pYx))      # total prevalence
    for (m in 1:3) out[paste0("class", m, "_", tag)] <- wm(pMx[, m])
  }
  # (4) counterfactual decomposition. Per person, outcome probs (Vb) + mediator
  #     distribution (Va) at x0 and x1, THEN survey-average before differencing.
  for (v in names(EXPO_AMP)) {
    V0 <- set_level(base, v, EXPO_AMP[[v]]$x0)
    V1 <- set_level(base, v, EXPO_AMP[[v]]$x1)
    pY0 <- pY_mat(th, V0$b); pM0 <- pM_mat(th, V0$a)
    pY1 <- pY_mat(th, V1$b); pM1 <- pM_mat(th, V1$a)
    Q00 <- wm(rowSums(pM0 * pY0))     # exposure x0 in both outcome and mediator
    Q10 <- wm(rowSums(pM0 * pY1))     # outcome at x1, mediator held at x0
    Q11 <- wm(rowSums(pM1 * pY1))     # exposure x1 in both
    out[paste0("TE_",   v)] <- Q11 - Q00
    out[paste0("NDE_",  v)] <- Q10 - Q00
    out[paste0("NIE_",  v)] <- Q11 - Q10
    out[paste0("PROP_", v)] <- (Q11 - Q10) / (Q11 - Q00)
  }
  # (5) PER-LEVEL direct effects. stunt_{cov}_{L} above is the TOTAL (the mediator
  #     distribution moves with the level). The direct counterpart freezes the
  #     mediator at the covariate's reference and lets only the outcome model move
  #     -- i.e. the Q10 construction, generalised from the single x0->x1 contrast
  #     to every level. It therefore rebuilds the NDE by subtraction:
  #        direct_{v}_{x1} - direct_{v}_{x0} == NDE_{v}    (asserted in Section 5b)
  for (v in names(blocks)) {
    lv  <- names(blocks[[v]]$levels)
    ref <- if (!is.null(EXPO_AMP[[v]])) EXPO_AMP[[v]]$x0 else lv[1]
    pM_ref <- pM_mat(th, set_level(base, v, ref)$a)          # mediator FROZEN at ref
    for (L in lv)
      out[paste0("direct_", v, "_", L)] <-
        wm(rowSums(pM_ref * pY_mat(th, set_level(base, v, L)$b)))
  }
  # (6) PER-LEVEL through-diet, following the NIE convention (Q11 - Q10): the
  #     OUTCOME is frozen at x1 while the mediator moves. Only defined for the
  #     decomposed exposures. Read these as DIFFERENCES from the x0 row, not as
  #     absolute risks. Rebuilds the NIE: viadiet_{v}_{x1} - viadiet_{v}_{x0}.
  for (v in names(EXPO_AMP)) {
    pY_x1 <- pY_mat(th, set_level(base, v, EXPO_AMP[[v]]$x1)$b)   # outcome FROZEN at x1
    for (L in names(blocks[[v]]$levels))
      out[paste0("viadiet_", v, "_", L)] <-
        wm(rowSums(pM_mat(th, set_level(base, v, L)$a) * pY_x1))
  }
  # NOTE: (5) and (6) sum over classes (rowSums), so both are LABEL-INVARIANT --
  # safe to bootstrap without relabelling, unlike the class{m}_* quantities.
  out
}

point <- f(theta_hat)

# ---- Section 5b: the per-level quantities MUST rebuild the decomposition ------
# If these identities fail, the direct/via-diet construction is wrong -- fail loud
# rather than emit a plausible-looking table.
for (v in names(EXPO_AMP)) {
  x0 <- EXPO_AMP[[v]]$x0; x1 <- EXPO_AMP[[v]]$x1
  d <- point[[paste0("direct_",  v, "_", x1)]] - point[[paste0("direct_",  v, "_", x0)]]
  i <- point[[paste0("viadiet_", v, "_", x1)]] - point[[paste0("viadiet_", v, "_", x0)]]
  stopifnot(abs(d - point[[paste0("NDE_", v)]]) < 1e-10,
            abs(i - point[[paste0("NIE_", v)]]) < 1e-10,
            # at the reference level the mediator is already at ref, so total==direct
            abs(point[[paste0("stunt_", v, "_", x0)]] -
                point[[paste0("direct_", v, "_", x0)]]) < 1e-12)
}
cat("\n[Section 5] per-level direct/via-diet rebuild NDE/NIE exactly. OK\n")

# ---- Monte Carlo CIs (item D: draw from the TECH3 parameter covariance) -------
B <- 2000
draws <- draw_params(M3, theta_hat, theta_se, B = B)
cat("\n[Section 5] MC draw source:",
    if (!is.null(attr(draws, "src"))) attr(draws, "src") else "TECH3", "\n")
mc <- t(apply(draws, 1, function(row) f(setNames(row, names(theta_hat)))))
lo <- apply(mc, 2, quantile, 0.025, na.rm = TRUE)
hi <- apply(mc, 2, quantile, 0.975, na.rm = TRUE)

# ---- assemble the three tables -----------------------------------------------
r3 <- function(x) round(x, 3)
amp_stunt_class <- data.frame(
  pattern = class_names[as.character(1:3)],
  est = r3(point[paste0("stunt_class", 1:3)]),
  lo95 = r3(lo[paste0("stunt_class", 1:3)]), hi95 = r3(hi[paste0("stunt_class", 1:3)]))

nm2 <- paste0("stunt_", grid$cov, "_", grid$level)
amp_stunt_cov <- data.frame(
  covariate = grid$cov, level = grid$level,
  est = r3(point[nm2]), lo95 = r3(lo[nm2]), hi95 = r3(hi[nm2]))

amp_class_cov <- do.call(rbind, lapply(1:3, function(m) {
  nm <- paste0("class", m, "_", grid$cov, "_", grid$level)
  data.frame(covariate = grid$cov, level = grid$level,
             pattern = class_names[as.character(m)],
             est = r3(point[nm]), lo95 = r3(lo[nm]), hi95 = r3(hi[nm])) }))

# (4) average marginal decomposition: TE / NDE / NIE / proportion mediated
amp_decomp <- do.call(rbind, lapply(names(EXPO_AMP), function(v) {
  q  <- c("TE","NDE","NIE","PROP"); nm <- paste0(q, "_", v)
  data.frame(exposure = v,
             contrast = sprintf("%s->%s", EXPO_AMP[[v]]$x0, EXPO_AMP[[v]]$x1),
             quantity = q, est = r3(point[nm]),
             lo95 = r3(lo[nm]), hi95 = r3(hi[nm])) }))

cat("\n=== Average marginal stunting probability by dietary pattern ===\n")
print(amp_stunt_class, row.names = FALSE)
cat("\n=== Average marginal stunting prevalence by covariate level (total) ===\n")
print(amp_stunt_cov, row.names = FALSE)
cat("\n=== Average marginal class-membership probability by covariate level ===\n")
print(amp_class_cov, row.names = FALSE)
cat("\n=== Average marginal decomposition through dietary class ===\n")
print(amp_decomp, row.names = FALSE)

# ---- per-level TOTAL vs DIRECT vs THROUGH-DIET, each with CIs ----------------
# `total`  = mediator moves with the level (both routes)
# `direct` = mediator frozen at the covariate's reference (only the outcome moves)
# `viadiet`= outcome frozen at x1, mediator moves (NIE convention; read as
#            differences from the x0 row, NOT as absolute risks) -- exposures only
amp_direct <- do.call(rbind, lapply(names(blocks), function(v) {
  lv  <- names(blocks[[v]]$levels)
  ref <- if (!is.null(EXPO_AMP[[v]])) EXPO_AMP[[v]]$x0 else lv[1]
  g   <- function(pre) { nm <- paste0(pre, "_", v, "_", lv)
                         if (all(nm %in% names(point)))
                           cbind(r3(point[nm]), r3(lo[nm]), r3(hi[nm]))
                         else matrix(NA_real_, length(lv), 3) }
  tot <- g("stunt"); dir <- g("direct"); via <- g("viadiet")
  data.frame(covariate = v, level = lv, reference = ref,
             total = tot[,1],  total_lo = tot[,2],  total_hi = tot[,3],
             direct = dir[,1], direct_lo = dir[,2], direct_hi = dir[,3],
             viadiet = via[,1], viadiet_lo = via[,2], viadiet_hi = via[,3],
             row.names = NULL) }))
cat("\n=== P(stunting) at each covariate level: total vs direct vs through-diet ===\n")
print(amp_direct[, c("covariate","level","total","direct","viadiet")], row.names = FALSE)
cat("(CIs in amp_direct_by_level.csv; at the reference level total == direct by construction.)\n")
write.csv(amp_direct, "amp_direct_by_level.csv", row.names = FALSE)

write.csv(amp_stunt_class, "amp_stunting_by_class.csv", row.names = FALSE)
write.csv(amp_stunt_cov,   "amp_stunting_by_covariate.csv", row.names = FALSE)
write.csv(amp_class_cov,   "amp_classmembership_by_covariate.csv", row.names = FALSE)
write.csv(amp_decomp,      "amp_decomposition.csv", row.names = FALSE)

# ---- Figure: AVERAGE MARGINAL stunting probability by dietary pattern --------
amp_fig <- amp_stunt_class
amp_fig$label <- sprintf("%s (%.0f%%)", amp_fig$pattern,
                         100 * props$proportion[match(names(class_names), props$class)])
p_amp <- ggplot(amp_fig, aes(reorder(label, est), est, fill = label)) +
  geom_col(width = 0.62, show.legend = FALSE) +
  geom_errorbar(aes(ymin = pmax(0, lo95), ymax = hi95), width = 0.15) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * est)), vjust = -0.5, size = 4) +
  scale_y_continuous("Average marginal stunting probability (95% CI)",
                     limits = c(0, max(amp_fig$hi95) * 1.12), labels = scales::percent) +
  scale_x_discrete(NULL) + scale_fill_brewer(palette = "Dark2") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.x = element_blank(),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA)) +
  labs(title = "Stunting risk by dietary pattern (average marginal, model M3)",
       subtitle = "Standardized over the observed covariate distribution")
print(p_amp)
ggsave("stunting_by_class_AMP.png", p_amp, width = 7, height = 5, dpi = 300, bg = "white")
# =============================================================================

# =============================================================================
# 6. AVERAGE MARGINAL stunting probability by pattern, for M1, M2 and M3
# -----------------------------------------------------------------------------
# The three models differ in what "average marginal" means:
#   M1 -- no covariates, so the class probabilities are already unconditional.
#         Nothing to average over; m1prob (from M1's thresholds, logit-scale CI).
#   M2 -- covariates in the outcome only. Average marginal = each child's
#         P(stunt | class k, own covariates), survey-averaged (g-computation).
#   M3 -- as M2, plus covariate -> class paths. Same outcome-side computation, so
#         M2 and M3 give very similar class probabilities BY CONSTRUCTION (the
#         a-paths do not enter P(stunt | class, covs)). Any difference reflects
#         only the small change in the fitted outcome coefficients.
# Each model gets Monte Carlo CIs from its own parameters (independent draws;
# see the caveat in Section 5).
# -----------------------------------------------------------------------------
set.seed(2024); Bmc <- 2000

# ---- M1: straight from its constraint (already unconditional) ----------------
m1_amp <- data.frame(
  model = "M1 (unadjusted)",
  pattern = class_names[sub("U_C", "", m1prob$param)],
  est = m1prob$est, lo95 = m1prob$lo95, hi95 = m1prob$hi95)

# ---- M2: reuse the g-computation already done right after the M2 fit ----------
# (m2_amp was built in Section 3; identical estimand, no need to recompute.)

# ---- M3: already computed in Section 5 --------------------------------------
m3_amp <- transform(amp_stunt_class, model = "M3 (mediation)")[
  , c("model","pattern","est","lo95","hi95")]

amp_all <- rbind(m1_amp, m2_amp, m3_amp)
amp_all$model <- factor(amp_all$model, levels = c("M1 (unadjusted)",
                        "M2 (covariate-adjusted)", "M3 (mediation)"))
amp_all$pattern <- factor(amp_all$pattern,
                          levels = m3_amp$pattern[order(m3_amp$est)])
cat("\n=== Average marginal stunting probability by pattern, M1 / M2 / M3 ===\n")
print(transform(amp_all, est = round(est, 3), lo95 = round(lo95, 3),
                hi95 = round(hi95, 3)), row.names = FALSE)
write.csv(amp_all, "amp_stunting_by_class_M1M2M3.csv", row.names = FALSE)

# ---- Per-model figures -------------------------------------------------------
one_model_plot <- function(df, ttl) {
  ggplot(df, aes(pattern, est, fill = pattern)) +
    geom_col(width = 0.62, show.legend = FALSE) +
    geom_errorbar(aes(ymin = pmax(0, lo95), ymax = hi95), width = 0.15) +
    geom_text(aes(label = sprintf("%.0f%%", 100 * est)), vjust = -0.6, size = 3.8) +
    scale_y_continuous("Stunting probability (95% CI)",
                       limits = c(0, max(amp_all$hi95) * 1.12), labels = scales::percent) +
    scale_x_discrete(NULL) + scale_fill_brewer(palette = "Dark2") +
    theme_minimal(base_size = 12) +
    theme(panel.grid.major.x = element_blank(),
          plot.background  = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA)) +
    labs(title = ttl)
}
for (m in levels(amp_all$model)) {
  fn <- paste0("stunting_by_class_AMP_", sub(" .*", "", m), ".png")
  ggsave(fn, one_model_plot(subset(amp_all, model == m), m),
         width = 6.5, height = 4.6, dpi = 300, bg = "white")
}

# ---- Combined figure: all three models side by side --------------------------
p_all <- ggplot(amp_all, aes(pattern, est, fill = model)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7) +
  geom_errorbar(aes(ymin = pmax(0, lo95), ymax = hi95),
                position = position_dodge(width = 0.78), width = 0.18) +
  scale_y_continuous("Average marginal stunting probability (95% CI)",
                     limits = c(0, max(amp_all$hi95) * 1.10), labels = scales::percent) +
  scale_x_discrete(NULL) +
  scale_fill_brewer("Model", palette = "Set2") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.x = element_blank(), legend.position = "top",
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA)) +
  labs(title = "Stunting risk by dietary pattern across nested models",
       subtitle = paste("M1 unadjusted; M2 covariate-adjusted; M3 adds covariate",
                        "-> class paths.\nNarrowing across models = covariates",
                        "explain part of the class effect."))
print(p_all)
ggsave("stunting_by_class_AMP_allmodels.png", p_all, width = 8.5, height = 5.2,
       dpi = 300, bg = "white")

# Gradient (max-min) under each model -- the confounding check at a glance:
grad <- tapply(amp_all$est, amp_all$model, function(x) diff(range(x)))
cat("\nGradient (max-min stunting probability) by model:\n"); print(round(grad, 3))
# =============================================================================

# =============================================================================
# 7. FIGURE for Step F: who ends up in which dietary pattern?
# -----------------------------------------------------------------------------
# Plots amp_classmembership_by_covariate: the average marginal probability of
# each dietary pattern at each covariate level. This is the a-path made visible --
# the mechanism behind the mediation. Two versions:
#   (a) lines, faceted by covariate (no CI ribbons; see note in code) -> trajectories (primary)
#   (b) stacked bars                              -> composition (alternative;
#       no CIs, because stacked segments cannot honestly carry them)
# -----------------------------------------------------------------------------
cm_df <- amp_class_cov
cm_df$pattern <- factor(cm_df$pattern, levels = class_names[as.character(1:3)])

# Order levels within each covariate as they appear in `grid` (not alphabetically)
lev_order <- unique(paste(grid$cov, grid$level))
cm_df$lev  <- factor(paste(cm_df$covariate, cm_df$level), levels = lev_order,
                     labels = grid$level[match(lev_order, paste(grid$cov, grid$level))])
cm_df$covariate <- factor(cm_df$covariate, levels = c("WEALTH","MEDUC","AGEM","SEXF","URBAN","REGION"),
  labels = c("Household wealth","Maternal education","Child age","Child sex","Residence","Region"))

# ---- (a) lines with CI ribbons, one panel per covariate ----------------------
p_memb <- ggplot(cm_df, aes(lev, est, colour = pattern, group = pattern,
                            fill = pattern)) +
  # (Monte-Carlo CI ribbons removed 2026-12: independent draws are not valid for
  #  class-specific quantities -- see the Table 4 note and methods bullet 9.)
  geom_line(linewidth = 0.9) + geom_point(size = 2.1) +
  facet_wrap(~ covariate, scales = "free_x", nrow = 1) +
  scale_y_continuous("Probability of dietary pattern",
                     limits = c(0, 1), labels = scales::percent) +
  scale_x_discrete(NULL) +
  scale_colour_brewer("Dietary pattern", palette = "Dark2") +
  scale_fill_brewer("Dietary pattern", palette = "Dark2") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA)) +
  labs(title = "Who ends up in which dietary pattern?",
       subtitle = "Average marginal membership probability, by covariate level")
print(p_memb)
ggsave("class_membership_by_covariate.png", p_memb, width = 13, height = 4.6,
       dpi = 300, bg = "white")

# ---- (b) stacked bars: population composition at each level ------------------
p_stack <- ggplot(cm_df, aes(lev, est, fill = pattern)) +
  geom_col(width = 0.75) +
  facet_wrap(~ covariate, scales = "free_x", nrow = 1) +
  scale_y_continuous("Share of children", labels = scales::percent) +
  scale_x_discrete(NULL) + scale_fill_brewer("Dietary pattern", palette = "Dark2") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA)) +
  labs(title = "Dietary-pattern composition by covariate level",
       subtitle = "Segments sum to 100% within each level; CIs omitted (see line figure)")
ggsave("class_membership_by_covariate_stacked.png", p_stack, width = 11, height = 4.6,
       dpi = 300, bg = "white")

# Sanity check: probabilities should sum to ~1 within each covariate level.
chk <- tapply(cm_df$est, list(cm_df$covariate, cm_df$lev), sum)
if (any(abs(chk[!is.na(chk)] - 1) > 0.01))
  warning("Class-membership probabilities do not sum to 1 within some level.")
# =============================================================================

# =============================================================================
# 8. FIGURE: decomposition as stacked NDE + NIE (summing to TE), per covariate
# -----------------------------------------------------------------------------
# NOTE ON WHAT CAN AND CANNOT BE STACKED.
#   The class bar chart plots P(stunted | dietary pattern) -- a probability that
#   belongs to a CLASS. NDE/NIE belong to a COVARIATE CONTRAST (e.g. wealth
#   Q1->Q5) and are risk DIFFERENCES. They cannot be stacked inside a class bar;
#   there is no NDE "of the Diverse pattern". They stack here instead, where each
#   bar is one covariate and NDE + NIE = TE.
#
#   Because ggplot stacks positive and negative segments in opposite directions,
#   a bar only crosses zero when NDE and NIE have OPPOSITE SIGNS. That is not a
#   rendering nuisance -- it is a diagnostic. Opposite signs mean the dietary
#   pathway offsets rather than transmits the direct effect (inconsistent
#   mediation), which is precisely the case where PROP = NIE/TE is uninterpretable.
#   So: bar stays on one side of zero -> PROP is meaningful; bar straddles zero ->
#   report NDE and NIE on the risk scale and omit PROP. Only WEALTH and MEDUC are
#   decomposed (age and sex are covariates, not exposures).
# -----------------------------------------------------------------------------
dec <- amp_decomp
dec$exposure <- factor(dec$exposure, levels = c("WEALTH","MEDUC"),
  labels = c("Wealth\nQ1\u2192Q5", "Maternal educ.\nnone\u2192secondary+"))

parts <- subset(dec, quantity %in% c("NDE","NIE"))
parts$quantity <- factor(parts$quantity, levels = c("NIE","NDE"),
  labels = c("Indirect (through diet)", "Direct (not through diet)"))
te <- subset(dec, quantity == "TE")

p_dec <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_col(data = parts, aes(exposure, est, fill = quantity),
           width = 0.62, alpha = 0.92) +
  # Total effect: point + CI, plotted on top of the stack.
  geom_errorbar(data = te, aes(exposure, ymin = lo95, ymax = hi95),
                width = 0.14, linewidth = 0.5) +
  geom_point(data = te, aes(exposure, est), size = 2.6, shape = 21,
             fill = "white", stroke = 0.9) +
  scale_y_continuous("Change in stunting probability (risk difference)",
                     labels = scales::percent) +
  scale_x_discrete(NULL) +
  scale_fill_manual("Effect component",
                    values = c("Indirect (through diet)" = "#66A61E",
                               "Direct (not through diet)" = "#7570B3")) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.major.x = element_blank(),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA)) +
  labs(title = "Decomposition of each covariate's effect on stunting",
       subtitle = paste0("NDE + NIE = TE (white point, 95% CI). Segments below zero ",
                         "reduce stunting.\nA bar that CROSSES ZERO means the dietary ",
                         "pathway offsets the direct effect (inconsistent mediation):\n",
                         "for those covariates the proportion mediated is not ",
                         "interpretable."))
print(p_dec)
ggsave("decomposition_stacked.png", p_dec, width = 8.5, height = 5.4,
       dpi = 300, bg = "white")

# Arithmetic check: the segments must sum to the plotted total.
chk_te <- merge(aggregate(est ~ exposure, parts, sum),
                te[, c("exposure","est")], by = "exposure",
                suffixes = c("_sum","_TE"))
if (any(abs(chk_te$est_sum - chk_te$est_TE) > 1e-6))
  warning("NDE + NIE does not equal TE for some covariate -- check the decomposition.")
print(transform(chk_te, est_sum = round(est_sum, 4), est_TE = round(est_TE, 4)),
      row.names = FALSE)
# =============================================================================

# =============================================================================
# 9. SENSITIVITY COMPARISON: dk_policy = "zero" vs dk_policy = "missing"
# -----------------------------------------------------------------------------
# Run the script ONCE with dk_policy <- "zero" and ONCE with "missing". This
# block then reads both run_*/ folders and lines the two up on the three things
# a reviewer will ask about:
#
#   (a) enumeration    -- does the fit ladder nominate the same K?
#   (b) class profiles -- are the item-response probabilities the same shape?
#   (c) the gradient   -- does class -> stunting change?
#
# It is written to be safe to source at the end of EITHER run: if the other
# folder does not exist yet, it says so and stops without error.
# -----------------------------------------------------------------------------
root <- dirname(getwd())            # we setwd()'d into run_<policy> in Section 0
runs <- file.path(root, c("run_zero", "run_missing"))
names(runs) <- c("zero", "missing")

if (!all(dir.exists(runs))) {
  cat("\n[Section 9] Only", paste(names(runs)[dir.exists(runs)], collapse = " "),
      "has been run. Re-run with the other dk_policy, then source this block.\n")
} else {

  # ---- (a) enumeration: BIC / aBIC / entropy ladders side by side ------------
  enum_cmp <- do.call(rbind, lapply(names(runs), function(p) {
    f <- file.path(runs[p], "enumeration_fit_table_10item.csv")
    if (!file.exists(f)) return(NULL)
    d <- read.csv(f); d$dk_policy <- p; d }))
  cat("\n=== (a) Enumeration fit under each don't-know policy ===\n")
  print(enum_cmp, row.names = FALSE)
  write.csv(enum_cmp, file.path(root, "sens_enumeration.csv"), row.names = FALSE)

  # ---- (b) profiles: correlate the item-response probabilities ---------------
  # Classes are label-invariant, so match them by maximising profile agreement
  # rather than by number. A near-1 correlation on the best matching means the
  # measurement model is unchanged; that is the claim being tested.
  prof_of <- function(p) {
    r <- readModels(file.path(runs[p], "bch10_s1.out"), quiet = TRUE)
    r$parameters$probability.scale %>%
      filter(category == 2) %>%
      transmute(class = as.integer(LatentClass), item = param, prob = est)
  }
  pz <- prof_of("zero"); pm <- prof_of("missing")
  if (max(pz$class) == max(pm$class)) {
    K9 <- max(pz$class)
    Mz <- xtabs(prob ~ item + class, pz); Mm <- xtabs(prob ~ item + class, pm)
    Mm <- Mm[rownames(Mz), , drop = FALSE]            # align item order
    cormat <- round(cor(Mz, Mm), 3)
    cat("\n=== (b) Profile correlation, zero (rows) vs missing (cols) ===\n")
    print(cormat)
    best <- apply(cormat, 1, which.max)
    cat("\nBest-matching class map (zero -> missing):",
        paste(seq_len(K9), "->", best, collapse = "; "), "\n")
    cat("Max correlation per class:",
        paste(round(apply(cormat, 1, max), 3), collapse = " "), "\n")
    if (any(apply(cormat, 1, max) < 0.95))
      warning("A class profile shifts materially between policies -- report it.")
    if (length(unique(best)) < K9)
      warning("Class matching is not one-to-one: the solutions are not comparable.")
  } else {
    cat("\n=== (b) SKIPPED: the two policies nominated different K.",
        "That disagreement is itself the result. ===\n")
  }

  # ---- (c) the gradient: average marginal stunting probability by pattern ----
  grad_cmp <- do.call(rbind, lapply(names(runs), function(p) {
    f <- file.path(runs[p], "amp_stunting_by_class.csv")
    if (!file.exists(f)) return(NULL)
    d <- read.csv(f); d$dk_policy <- p; d }))
  if (!is.null(grad_cmp)) {
    cat("\n=== (c) Average marginal stunting probability by pattern, both policies ===\n")
    print(grad_cmp, row.names = FALSE)
    g <- tapply(grad_cmp$est, grad_cmp$dk_policy, function(x) diff(range(x)))
    cat("\nGradient (max-min) by policy:\n"); print(round(g, 3))
    write.csv(grad_cmp, file.path(root, "sens_gradient.csv"), row.names = FALSE)

    p_sens <- ggplot(grad_cmp, aes(pattern, est, fill = dk_policy)) +
      geom_col(position = position_dodge(width = 0.75), width = 0.68) +
      geom_errorbar(aes(ymin = pmax(0, lo95), ymax = hi95),
                    position = position_dodge(width = 0.75), width = 0.16) +
      scale_y_continuous("Average marginal stunting probability (95% CI)",
                         labels = scales::percent) +
      scale_x_discrete(NULL) +
      scale_fill_brewer("Don't-know policy", palette = "Set1",
                        labels = c(missing = "8 -> missing (FIML)",
                                   zero = "8 -> 0 (DHS convention)")) +
      theme_minimal(base_size = 12) +
      theme(legend.position = "top", panel.grid.major.x = element_blank(),
            plot.background  = element_rect(fill = "white", colour = NA),
            panel.background = element_rect(fill = "white", colour = NA)) +
      labs(title = "Sensitivity of the diet-stunting gradient to don't-know handling",
           subtitle = "Overlapping intervals across policies = the conclusion is not an artefact of the recode")
    print(p_sens)
    ggsave(file.path(root, "sensitivity_dk_policy.png"), p_sens,
           width = 8, height = 5, dpi = 300, bg = "white")
  }
}
# =============================================================================

# =============================================================================
# FIX SUMMARY -- what changed in this version, and what did NOT
# -----------------------------------------------------------------------------
# FIXED (items 1-5 of the review):
#
#  1. NA-PRESERVING RECODE (Section 0, any1()). The old `%in% 1L` returned FALSE
#     for NA, so every food group was zero-filled and no indicator was ever
#     missing -- MISSING = ALL(-9999) was inert and the listwise filter was doing
#     something the recode had already contradicted. Also fixes BREASTMK (M4) and
#     SEXF (B4), which had the same %in%/== NA-to-0 collapse.
#     Side benefit: a child with one "don't know" and one observed "yes" in the
#     same group is now correctly determined, not deleted.
#
#  2. V414C REMOVED from `diet`. It mapped to no food group but entered
#     complete.cases(), silently shrinking N for nothing.
#
#  3. MAIN ANALYSIS = dk_policy "zero" (8 -> 0), the DHS/WHO IYCF convention.
#     Chosen for comparability with the Nigeria DHS dietary-diversity literature
#     the paper is positioned against. It is an imputation with an assumed
#     direction; the Methods section must say so.
#
#  4. SENSITIVITY = dk_policy "missing" (8 -> NA -> -9999 -> FIML under MLR).
#     Assumes MAR given the other indicators and the latent class; strictly
#     weaker than the MCAR that listwise deletion required. Section 9 compares
#     the two runs on K, on the profiles, and on the class -> stunting gradient.
#     LISTWISE DELETION ON THE DIET ITEMS IS NOW GONE UNDER BOTH POLICIES.
#
#  5. EXCLUSION FLOW (`flow`, exclusion_flow_<policy>.csv) plus indicator
#     missingness (`miss_tab`) and an anthropometry-nonresponse comparison
#     (Section 0b). The three missingness sources are handled separately because
#     they are not the same problem: diet items are endogenous (FIML applies);
#     covariates are exogenous (Mplus deletes them regardless, listwise is
#     unavoidable and cheap); STUNT is the DV (FIML cannot rescue it, so the
#     imbalance is reported rather than assumed away).
#
#  6. FUNCTIONAL FORM (this round). AGEM enters as a natural cubic spline
#     ns(df = 3) on BOTH the a- and b-paths and is DROPPED from the exposure list
#     (pure confounder). WEALTH and MEDUC enter as dummies (references Q3 and
#     primary); MEDUC collapsed to none/primary/secondary+. SEXF and AGEM are no
#     longer decomposed. See Section 0c; observed-prevalence diagnostics that
#     motivate these codings are in Section 0d.
#
#  7. "AT THE MEANS" REMOVED (this round). SM and P_C1..P_C3 are deleted from the
#     M2 and M3 constraints -- under dummy coding the mean-covariate profile is an
#     impossible fractional-membership child. Adjusted class probabilities now
#     come ONLY from g-computation over the observed covariate distribution
#     (Section 5). The Mplus TE/NDE/NIE decomposition (decomp_tab) is likewise
#     removed; the R g-computation is the single source. The old
#     stunting_by_class_M3.png is superseded by stunting_by_class_AMP.png.
#
#  F. CLASS LABELS DERIVED, not asserted (this round). class_names is computed
#     from the fitted item-response probabilities every run (Section 2), with
#     guardrails that warn on fragile orderings. The a-path tables print the
#     contrast class explicitly (vs the C#3 reference) rather than implying an
#     absolute effect.
#
# NOT FIXED -- still open, and each can change the substantive answer:
#
#  A. final_k is honoured by M1/M2 but M3 is hardwired to K = 3 (CLASSES = c(3);
#     m3_model defines only C#1/C#2 and t1..t3; pM_mat and `specs` assume 3).
#     (K guard intentionally left ON per instruction -- K is not expected to move.)
#
#  B. BCH is validated for latent class -> DISTAL OUTCOME. M3 also fits
#     C ON covariates -- the antecedent direction, which is R3STEP's job. The
#     bias-correction guarantees do not automatically extend to the a-paths.
#
#  C. FIXED (this round). Between-class stunting ORs are emitted as log-ORs
#     anchored to the MINIMAL class (M1 uLOR_*, M3 LOR_*), and R exponentiates the
#     log-scale CI endpoints -- no symmetric-on-OR interval. Class probabilities
#     use a logit-scale CI from the thresholds (prob_from_thresh). Covariate dummy
#     references are Q1 (wealth) and none (education) per instruction; this
#     reparameterizes the printed coefficients but leaves all g-computation
#     results unchanged.
#
#  D. FIXED (this round), with fallback. MC CIs now draw from the TECH3 parameter
#     covariance via draw_params()/vcov_aligned() (correlation-aware). If TECH3
#     cannot be aligned it falls back to independent draws WITH A WARNING and
#     directs to the PSU bootstrap in ndhs_bch_bootstrap.R -- still the only
#     interval that also propagates step-1 BCH-weight uncertainty, so it remains
#     the recommended publication CI. AGEM was NOT centered: with a spline the
#     threshold-slope collinearity is a basis-conditioning issue the VCOV draw
#     already handles, so centering added little.
#
#  E. RESOLVED (this round). V022 and V023 are the SAME variable in NDHS 2024
#     (asserted in Section 0); the choice is immaterial.
#
#  G. TESTS WIRED (this round), decision pending their results. THREE covariate x
#     class interaction tests -- WEALTH, AGE, EDUC -- each at full resolution
#     (df 8 / 6 / 4) with an automatic coarse binary fallback (df 2) if the full
#     model won't converge in the ~24% smallest class. Each is a Satorra-Bentler
#     scaled difference vs the equal-slopes M2. run_interaction() is the reusable
#     engine; g_summary collects all three. If ANY rejects, the additive NDE/NIE
#     in Section 5 understates effect modification for that covariate -> move to a
#     4-way (VanderWeele) decomposition or report within class. Interactions are
#     tested at the SAME resolution as the main effect (spline<->spline), coarsened
#     only when forced. AGEMED / WPOOR are built on the row-aligned saved data.
#
#  B. RESOLVED (this round) by diagnosis + fix. The BCH a-paths blew up for
#     WEALTH only (C#2 ON wealth ~= 195, one parameter FIXED by Mplus). Cause,
#     confirmed from TECH output + the BCH-weighted cross-tab: the Q1 x class-2
#     cell has NEGATIVE net BCH weight (sum BCHW2 = -8.9), so the four-category
#     C ON wealth multinomial is unidentified ("empty cells in the joint
#     distribution"). This is BCH's antecedent-direction instability (the item-B
#     concern) surfacing in one cell. FIX: M3 a-paths collapse wealth to WPOOR
#     (poorest-two vs rest), which makes the cell net-positive and identifies the
#     multinomial; the OUTCOME model keeps full wealth dummies. M3 is therefore
#     ASYMMETRIC (mediator = WPOOR, outcome = full), handled by the dual design
#     (Vb/Va) in the g-computation. Report the wealth indirect path at poorest-
#     two-vs-rest resolution; age and education a-paths are unaffected (full).
#     (R3STEP cross-check was inconclusive -- Mplus ran it univariately and the
#     reader only recovered MEDSEC, which agreed with M3; not pursued further.)
#
# STILL OPEN:
#  A. final_k is honoured by M1/M2 but M3 is hardwired to K = 3 (CLASSES = c(3);
#     m3_model defines only C#1/C#2 and t1..t3; pM_mat and `specs` assume 3).
#     (K guard intentionally left ON per instruction -- K is not expected to move.)
#  - The two Mplus-dependent readers added this round (TECH3 alignment in
#    vcov_aligned; R3STEP result location in read_r3step) are best-effort across
#    MplusAutomation versions and self-report when they fall back / fail to match.
#    Confirm both against the first live run before trusting their CIs / z_gaps.
# =============================================================================
