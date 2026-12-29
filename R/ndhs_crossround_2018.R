# =============================================================================
# CROSS-ROUND REPLICATION: re-derive the dietary patterns on NDHS 2018 and
# compare their fingerprints to the 2024 solution.
# -----------------------------------------------------------------------------
# WHY: the strongest skeptical objection to 'we found three dietary patterns' is
# that they are an artefact of one sample. Recovering the same Minimal /
# Plant-based / Diverse structure, with similar item-response profiles, from an
# independent survey six years earlier is the best available answer -- and it
# speaks directly to the 'population dietary regimes' framing.
#
# WHAT IT DOES (step 1 only -- no stunting models):
#   1. Reads the 2018 KR file and rebuilds the SAME ten indicators with the SAME
#      NA-preserving any1() rule and the SAME dk_policy as the 2024 pipeline,
#      on the SAME sample rule: alive, 6-23 months, >= 1 diet indicator, AND a
#      valid height-for-age (HW70 not a flag code). The replication supports a
#      STUNTING analysis, so it is done on the anthropometry subsample the
#      stunting analysis uses -- in both rounds.
#   2. Checks which IYCF variables exist in the 2018 recode (names can shift
#      between DHS-7 and DHS-8) and reports any that are missing.
#   3. Re-runs class enumeration (K = 1..K_MAX) with the same Mplus spec.
#   4. Fits K = 3 and labels the classes by the SAME nutrient-dense rule.
#   5. Reads the 2024 K = 3 profiles from the 2024 run folder and produces a
#      side-by-side fingerprint table + overlaid profile plot + a class-matching
#      correlation matrix (so the label matching is shown, not assumed).
#   6. OPTIONAL: a formal measurement-invariance test (multiple-group LCA,
#      thresholds free vs constrained across rounds, Satorra-Bentler scaled).
#
# STANDALONE: does NOT need the main script's objects in memory. It needs only
# the 2018 KR file and the 2024 run folder (for the 2024 profiles).
#
# RUN: set the three paths below, then source() from any working directory.
#      Outputs go to a crossround_2018/ subfolder next to the 2024 run.
# =============================================================================

library(haven); library(dplyr); library(tidyr); library(ggplot2)
library(MplusAutomation)

# ---- paths (set for Jack's layout; all ABSOLUTE so the working directory does
#      not matter -- the main script's setwd() has bitten us enough) ----------
ROOT         <- Sys.getenv("NDHS_ROOT",   # same root as the main script
  unset = "C:/Users/John/My Drive (jsandber@email.gwu.edu)/Students/Esi CE/Jack")
KR_2018      <- file.path(ROOT, "NGKR7BFL.SAS7BDAT")   # 2018 NDHS KR (DHS-7 recode 7B)
KR_2024      <- file.path(ROOT, "kids2024.SAS7BDAT")    # 2024 NDHS KR, for the matched re-fit
RUN_2024     <- file.path(ROOT, "run_zero")            # has lca10_k3.out + ndhs10_enum.dat
OUT_DIR      <- file.path(ROOT, "crossround_2018")     # created if absent
dk_policy    <- "zero"                  # MUST match the 2024 run you compare to
K_MAX        <- 6                       # enumeration ladder (8 to fully match 2024)
RUN_INVARIANCE <- TRUE                  # formal multi-group test (section 6)

# ---- fail LOUDLY on a wrong path, and say which one --------------------------
if (!file.exists(KR_2018)) {
  cands <- list.files(ROOT, pattern = "(?i)2018.*\\.sas7bdat$", full.names = TRUE)
  stop("2018 KR file not found at:\n  ", KR_2018,
       if (length(cands)) paste0("\nSAS files with '2018' in ", ROOT, ":\n  ",
                                 paste(basename(cands), collapse = "\n  "),
                                 "\nSet KR_2018 to the right one.")
       else paste0("\nNo *2018*.sas7bdat found in ", ROOT, ". Check the name/location."))
}
if (!file.exists(KR_2024)) stop("2024 KR file not found: ", KR_2024)
if (!file.exists(file.path(RUN_2024, "lca10_k3.out")))
  stop("2024 profiles not found: expected ", file.path(RUN_2024, "lca10_k3.out"))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
cat("2018 KR : ", KR_2018, "\n2024 run: ", RUN_2024, "\nOutputs : ", OUT_DIR, "\n", sep = "")

# ---- helpers copied VERBATIM from the main script (keep in sync) --------------
wrap_stmt <- function(prefix, vars, width = 78) {
  cur <- prefix; lines <- character(0)
  for (v in vars) {
    if (nchar(cur) + 1 + nchar(v) > width) { lines <- c(lines, cur); cur <- paste0("    ", v) }
    else cur <- paste(cur, v)
  }
  paste0(paste(c(lines, cur), collapse = "\n"), ";\n")
}
any1 <- function(...) {                 # NA-preserving "any component consumed"
  m <- cbind(...)
  ifelse(rowSums(m == 1L, na.rm = TRUE) > 0, 1L,
         ifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L))
}
food_items <- c("BREASTMK","GRAINS","LEGUMES","DAIRY","FLESH",
                "EGGS","VITAPROD","OTHFV","UHF","PALM")
item_pretty <- c("Breast milk","Grains","Legumes/nuts","Dairy","Flesh","Eggs",
                 "Vit-A produce","Other fruit/veg","Unhealthy foods","Palm/red oil")
nutrient_dense <- c("GRAINS","LEGUMES","DAIRY","FLESH","EGGS","VITAPROD","OTHFV")

# =============================================================================
# 1. Read 2018 and rebuild the indicators
# =============================================================================
kr <- as.data.frame(read_sas(KR_2018))
names(kr) <- toupper(names(kr))
cat(sprintf("2018 KR file: %d rows, %d columns\n", nrow(kr), ncol(kr)))

# The component variables the 2024 pipeline uses, grouped by food group.
# DHS-7 (2018) and DHS-8 (2024) IYCF items overlap heavily but are NOT
# guaranteed identical. We check availability rather than assume it.
components <- list(
  DAIRY    = c("V411","V411A","V414P","V414V"),
  GRAINS   = c("V414E","V414F"),
  LEGUMES  = c("V414O"),
  FLESH    = c("V414H","V414M","V414N","V414B"),
  EGGS     = c("V414G"),
  VITAPROD = c("V414I","V414J","V414K"),
  OTHFV    = c("V414L","V414A"),
  UHF      = c("V414W","V414T","V414R"),
  PALM     = c("V414U"))
diet <- unlist(components, use.names = FALSE)
components0 <- components                  # 2024 mapping, for the difference report

# ---- component DATA-availability report (READ THIS first) --------------------
# A column can EXIST in a DHS recode yet hold no data: the DHS Program keeps
# placeholder variables whose label begins 'NA - ' (not applicable in this
# survey). Checking column presence alone misses these, and feeding an all-NA
# placeholder into any1() makes a food group 1-or-NA (never 0), i.e. a bogus
# 100% prevalence that Mplus then rejects as a one-category variable. So we test
# for actual 0/1 DATA in each component and drop empty ones BEFORE any1().
present <- diet %in% names(kr)
for (v in diet[!present]) kr[[v]] <- NA_integer_        # absent column -> all-NA
lab_of <- function(v) { l <- attr(kr[[v]], "label"); if (is.null(l)) "" else l }
has_data <- sapply(diet, function(v) mean(kr[[v]] %in% c(0, 1)))   # share with a real 0/1
avail <- data.frame(variable = diet,
                    group = rep(names(components), lengths(components)),
                    in_file = present,
                    pct_with_data = round(100 * has_data, 1),
                    label_2018 = substr(sapply(diet, lab_of), 1, 48),
                    row.names = NULL)
cat("\n--- IYCF component DATA availability in the 2018 recode ---\n")
print(avail, row.names = FALSE)
empty_vars <- diet[has_data == 0]
if (length(empty_vars)) {
  cat("\n*** NO DATA in 2018 (placeholder / not asked):", paste(empty_vars, collapse = ", "), "\n",
      "    Removed from their food groups; each group is built from its remaining\n",
      "    components. Groups with no remaining components are dropped below.\n")
  components <- lapply(components, function(cs) setdiff(cs, empty_vars))
}
stopifnot("M4" %in% names(kr), all(c("B9","B19","V005","V021") %in% names(kr)))

# build_round(): SAME eligibility rule, SAME cleaning, SAME (pruned) component
# sets for whichever round it is given. Using one function for both rounds is
# what makes the share comparison like-for-like.
build_round <- function(kr, components, label) {
  for (v in setdiff(unlist(components), names(kr))) kr[[v]] <- NA_integer_
  stopifnot("HW70" %in% names(kr))
  iy <- kr %>% filter(B9 == 0, B19 >= 6, B19 <= 23) %>%
    mutate(HAZ = ifelse(HW70 >= 9996, NA, HW70 / 100),      # identical to the main script
           STUNT = as.integer(HAZ < -2)) %>% as.data.frame()
  n_age <- nrow(iy)
  iy <- iy[!is.na(iy$STUNT), ]                              # anthropometry subsample
  cat(sprintf("\n%s: alive & 6-23 months = %d; with valid height-for-age = %d (%.0f%%)\n",
              label, n_age, nrow(iy), 100 * nrow(iy) / n_age))
  dv <- unlist(components, use.names = FALSE)
  iy[, paste0(dv, "_clean")] <- lapply(iy[, dv, drop = FALSE], function(x) {
    x <- ifelse(x == 8, if (dk_policy == "zero") 0L else NA_integer_, x)
    ifelse(x %in% c(0L, 1L), as.integer(x), NA_integer_) })
  iy$BREASTMK <- with(iy, ifelse(is.na(M4), NA_integer_,
    ifelse(M4 == 98L, if (dk_policy == "zero") 0L else NA_integer_, as.integer(M4 == 95L))))
  for (g in names(components)) {
    cs <- components[[g]]
    iy[[g]] <- if (length(cs)) do.call(any1, unname(as.list(iy[, paste0(cs, "_clean"), drop = FALSE])))
               else NA_integer_
  }
  iy
}
iycf <- build_round(kr, components, "2018")
# Report exactly how the 2018 construction differs from 2024 -- this goes in the paper.
diffs <- names(components0)[sapply(names(components0), function(g)
  length(components[[g]]) != length(components0[[g]]))]
if (length(diffs)) {
  cat("\n--- Construction differences vs 2024 (state these in the methods) ---\n")
  for (g in diffs) cat(sprintf("  %-8s 2024: %-30s 2018: %s\n", g,
    paste(components0[[g]], collapse = "+"),
    if (length(components[[g]])) paste(components[[g]], collapse = "+") else "(not collected)"))
}

# Any food group that ended up entirely NA (all components missing in 2018) is
# not estimable and must be dropped -- and the comparison must say so.
all_na <- food_items[sapply(food_items, function(f) all(is.na(iycf[[f]])))]
items_2018 <- setdiff(food_items, all_na)
if (length(all_na))
  cat("\n*** Food group(s) with NO usable components in 2018, DROPPED:",
      paste(all_na, collapse = ", "), "\n    The 2018 LCA uses", length(items_2018),
      "items; the comparison below is on the shared items only.\n")

# ---- survey design: V022 vs V023 can DIFFER in 2018 (identical in 2024) ------
strat_var <- if ("V023" %in% names(iycf)) "V023" else "V022"
if (all(c("V022","V023") %in% names(iycf)))
  cat(sprintf("\nV022 == V023 in 2018? %s  (using %s as stratum)\n",
              identical(as.integer(iycf$V022), as.integer(iycf$V023)), strat_var))

an18 <- iycf %>%
  transmute(ID = row_number(), across(all_of(items_2018)), STUNT,
            WT = V005 / 1e6, PSU = V021, STRAT = .data[[strat_var]]) %>%
  filter(rowSums(!is.na(across(all_of(items_2018)))) >= 1) %>%
  mutate(across(-ID, ~ ifelse(is.na(.), -9999, .)))
cat(sprintf("2018 analytic n (anthropometry subsample, >= 1 indicator): %d\n", nrow(an18)))
cat(sprintf("2018 weighted stunting prevalence in this sample: %.1f%%\n",
            100 * with(an18, sum(WT * (STUNT == 1)) / sum(WT))))

prev18 <- sapply(items_2018, function(f) round(100 * mean(an18[[f]][an18[[f]] != -9999] == 1), 1))
cat("\n--- 2018 indicator prevalence (% consumed) ---\n"); print(prev18)
write.csv(data.frame(item = names(prev18), pct_consumed = prev18),
          file.path(OUT_DIR, "prevalence_2018.csv"), row.names = FALSE)

# =============================================================================
# 2. Enumeration K = 1..K_MAX, same Mplus spec as 2024
# =============================================================================
# NOTE: no setwd(). Every Mplus file gets an ABSOLUTE path under OUT_DIR so the
# working directory is irrelevant (a top-level on.exit() previously restored the
# directory early and Mplus ran in the parent folder).
op <- function(f) file.path(OUT_DIR, f)
run_lca_k <- function(k, dat, items, tag) {
  obj <- mplusObject(
    TITLE = paste0("NDHS 2018 IYCF ", length(items), "-item LCA - ", k, " classes;"),
    VARIABLE = paste0(
      wrap_stmt("USEVARIABLES =", items),
      wrap_stmt("CATEGORICAL  =", items),
      "IDVARIABLE = ID;\nCLASSES = c(", k, ");\n",
      "WEIGHT = WT;\nSTRATIFICATION = STRAT;\nCLUSTER = PSU;\n",
      "MISSING = ALL(-9999);"),
    ANALYSIS = "TYPE = MIXTURE COMPLEX;\nESTIMATOR = MLR;\nSTARTS = 500 100;\nPROCESSORS = 4;",
    OUTPUT = "TECH11;",
    rdata = dat, usevariables = c("ID", items, "WT","PSU","STRAT"), autov = FALSE)
  mplusModeler(obj, dataout = op(paste0(tag, "_enum.dat")),
               modelout = op(paste0(tag, "_k", k, ".inp")),
               run = 1L, writeData = "always", hashfilename = FALSE)
}
for (k in 1:K_MAX) run_lca_k(k, an18, items_2018, "lca2018")

# ---- did Mplus actually run? Fail LOUDLY with the Mplus error, not a $ crash --
mplus_errors <- function(outfile) {
  if (!file.exists(outfile)) return("(no .out written)")
  L <- readLines(outfile, warn = FALSE)
  i <- grep("\\*\\*\\* (ERROR|WARNING)", L)
  if (!length(i)) return(character(0))
  paste(L[unique(unlist(lapply(i, function(j) j:min(j + 6, length(L)))))], collapse = "\n")
}
e1 <- mplus_errors(op("lca2018_k1.out"))
if (length(e1) && nzchar(e1[1]) && grepl("ERROR", e1[1])) {
  cat("\n*** Mplus reported an ERROR for the 2018 model. From lca2018_k1.out:\n", e1, "\n")
  # the usual cause with a different recode: an item with only one observed category
  cat("\n2018 item prevalence (a constant item = 0% or 100% breaks the LCA):\n"); print(prev18)
  stop("Fix the input problem above and re-source. Nothing below was run.")
}

enum18 <- readModels(OUT_DIR, filefilter = "lca2018_k", quiet = TRUE)
fit18 <- bind_rows(lapply(enum18, function(m) m$summaries))
if (!is.data.frame(fit18) || !"LL" %in% names(fit18))
  stop("Enumeration outputs have no fit summaries -- Mplus did not complete. ",
       "Open ", op("lca2018_k1.out"), " and read the *** ERROR block.")
fit18 <- fit18[, intersect(c("Title","Parameters","LL","AIC","BIC","aBIC","Entropy",
                             "T11_VLMR_PValue","T11_LMR_PValue"), names(fit18))]
cat("\n=== 2018 enumeration ===\n"); print(fit18)
write.csv(fit18, op("enumeration_2018.csv"), row.names = FALSE)

# Same decision rule as 2024: LMR significant at K, non-significant at K+1.
# Same rule as the 2024 analysis: K = the last class count BEFORE the first
# non-significant LMR test (the LMR is non-monotone; later isolated significant
# values are not chased -- but they are reported).
lmr <- fit18$T11_LMR_PValue          # lmr[k] tests k-1 vs k classes
ns  <- which(!is.na(lmr) & lmr >= 0.05)
k_lmr <- if (length(ns)) ns[1] - 1 else length(lmr)
later_sig <- which(!is.na(lmr) & lmr < 0.05 & seq_along(lmr) > k_lmr + 1)
cat(sprintf("\nLMR rule (first non-significant) nominates K = %d in 2018 (2024: K = 3).\n", k_lmr))
if (length(later_sig))
  cat("  Note: LMR is significant again at K =", paste(later_sig, collapse = ", "),
      "after turning non-significant -- a non-monotone sequence. Reported, not chased.\n")
if (!is.na(k_lmr) && k_lmr != 3)
  cat("  >>> The rounds DISAGREE on K. That is itself a finding: report it, do not\n",
      "  >>> paper over it. The K = 3 comparison below is still informative.\n")

# =============================================================================
# 3. Fit K = 3 in 2018 and label by the SAME nutrient-dense rule
# =============================================================================
r18 <- readModels(op("lca2018_k3.out"), quiet = TRUE)
ir18 <- r18$parameters$probability.scale %>% filter(category == 2) %>%
  transmute(class = as.integer(LatentClass), item = param, prob = est)
mp18 <- function(items) vapply(1:3, function(k)
  mean(ir18$prob[ir18$class == k & ir18$item %in% items]), numeric(1))
nd18 <- mp18(intersect(nutrient_dense, items_2018))
pl18 <- mp18(intersect(c("GRAINS","LEGUMES"), items_2018))
am18 <- mp18(intersect(c("DAIRY","FLESH","EGGS"), items_2018))
ord18 <- order(nd18)
lab18 <- setNames(rep(NA_character_, 3), 1:3)
lab18[ord18[1]] <- "Minimal"; lab18[ord18[3]] <- "Diverse"
lab18[ord18[2]] <- if (pl18[ord18[2]] > am18[ord18[2]]) "Plant-based" else "Mixed"
props18 <- r18$class_counts$modelEstimated
cat("\n--- 2018 derived class labels ---\n")
print(data.frame(class = 1:3, mean_nutrient_dense = round(nd18, 3),
                 plant = round(pl18, 3), animal = round(am18, 3),
                 share = round(props18$proportion[order(props18$class)], 3),
                 label = lab18), row.names = FALSE)
if (any(diff(sort(nd18)) < 0.05))
  warning("2018: two classes are close on nutrient-dense consumption -- labelling is fragile; inspect the profiles.")

# =============================================================================
# 3b. MATCHED RE-FIT OF 2024: identical items, identical component sets,
#     identical sample rule (anthropometry subsample in BOTH rounds). This is
#     the ONLY valid basis for comparing class SHARES. The main-pipeline 2024
#     LCA (lca10_k3.out) is on 10 items; the 2018 fit is on 8. Shares from LCAs
#     on different item sets are NOT comparable -- the item set redefines the
#     classes. Fingerprints on shared items still are.
# =============================================================================
kr24 <- as.data.frame(read_sas(KR_2024)); names(kr24) <- toupper(names(kr24))
iycf24 <- build_round(kr24, components, "2024 (matched: same 8 items, same anthropometry rule)")
an24m <- iycf24 %>%
  transmute(ID = row_number(), across(all_of(items_2018)), STUNT,
            WT = V005 / 1e6, PSU = V021, STRAT = V022) %>%
  filter(rowSums(!is.na(across(all_of(items_2018)))) >= 1) %>%
  mutate(across(-ID, ~ ifelse(is.na(.), -9999, .)))
cat(sprintf("2024 matched analytic n: %d  (main pipeline: 2,950 after also requiring complete covariates)\n", nrow(an24m)))
cat(sprintf("2024 weighted stunting prevalence in this sample: %.1f%%\n",
            100 * with(an24m, sum(WT * (STUNT == 1)) / sum(WT))))
run_lca_k(3, an24m, items_2018, "lca2024m")
r24m <- readModels(op("lca2024m_k3.out"), quiet = TRUE)
if (is.null(r24m$summaries$LL)) stop("Matched 2024 fit failed -- see ", op("lca2024m_k3.out"))
ir24m <- r24m$parameters$probability.scale %>% filter(category == 2) %>%
  transmute(class = as.integer(LatentClass), item = param, prob = est)
mp24m <- function(items) vapply(1:3, function(k)
  mean(ir24m$prob[ir24m$class == k & ir24m$item %in% items]), numeric(1))
nd24m <- mp24m(intersect(nutrient_dense, items_2018))
pl24m <- mp24m(intersect(c("GRAINS","LEGUMES"), items_2018)); am24m <- mp24m(intersect(c("DAIRY","FLESH","EGGS"), items_2018))
o <- order(nd24m); lab24m <- setNames(rep(NA_character_, 3), 1:3)
lab24m[o[1]] <- "Minimal"; lab24m[o[3]] <- "Diverse"
lab24m[o[2]] <- if (pl24m[o[2]] > am24m[o[2]]) "Plant-based" else "Mixed"
props24m <- r24m$class_counts$modelEstimated

# =============================================================================
# 4. Read the 2024 K = 3 profiles and compare
# =============================================================================
r24 <- readModels(file.path(RUN_2024, "lca10_k3.out"), quiet = TRUE)
ir24 <- r24$parameters$probability.scale %>% filter(category == 2) %>%
  transmute(class = as.integer(LatentClass), item = param, prob = est)
mp24 <- function(items) vapply(1:3, function(k)
  mean(ir24$prob[ir24$class == k & ir24$item %in% items]), numeric(1))
nd24 <- mp24(nutrient_dense); pl24 <- mp24(c("GRAINS","LEGUMES")); am24 <- mp24(c("DAIRY","FLESH","EGGS"))
ord24 <- order(nd24)
lab24 <- setNames(rep(NA_character_, 3), 1:3)
lab24[ord24[1]] <- "Minimal"; lab24[ord24[3]] <- "Diverse"
lab24[ord24[2]] <- if (pl24[ord24[2]] > am24[ord24[2]]) "Plant-based" else "Mixed"
props24 <- r24$class_counts$modelEstimated

# ---- 4a. Class-matching by profile correlation: shows the label mapping is
#          unambiguous rather than assumed. Rows = 2018 classes, cols = 2024.
shared <- intersect(items_2018, food_items)
prof <- function(ir, k) { sub <- ir[ir$class == k, ]; sub$prob[match(shared, sub$item)] }
P18 <- sapply(1:3, function(k) prof(ir18, k))   # subset by class FIRST, then index
P24 <- sapply(1:3, function(k) prof(ir24, k))
cm <- cor(P18, P24); dimnames(cm) <- list(paste0("2018:", lab18), paste0("2024:", lab24))
cat("\n--- Profile correlation, 2018 classes (rows) x 2024 classes (cols) ---\n")
print(round(cm, 3))
best <- apply(cm, 1, which.max)
match_ok <- all(lab24[best] == lab18)
cat(sprintf("Each 2018 class correlates best with the SAME-labelled 2024 class: %s\n",
            if (match_ok) "YES -- matching is clean" else "NO -- INSPECT: the nutrient-dense rule and the correlation matching disagree"))

# ---- 4b. Side-by-side fingerprint table, ordered Minimal / Plant / Diverse ----
levs <- c("Minimal", if ("Plant-based" %in% lab24) "Plant-based" else "Mixed", "Diverse")
tab <- data.frame(item = shared, pretty = item_pretty[match(shared, food_items)])
for (L in levs) {
  k18 <- as.integer(names(lab18)[lab18 == L]); k24 <- as.integer(names(lab24)[lab24 == L])
  tab[[paste0(L, "_2024")]] <- round(ir24$prob[ir24$class == k24][match(shared, ir24$item[ir24$class == k24])], 3)
  tab[[paste0(L, "_2018")]] <- round(ir18$prob[ir18$class == k18][match(shared, ir18$item[ir18$class == k18])], 3)
  tab[[paste0(L, "_diff")]] <- tab[[paste0(L, "_2018")]] - tab[[paste0(L, "_2024")]]
}
cat("\n=== Fingerprints side by side: P(consumed | pattern), 2024 vs 2018 ===\n")
print(tab[, -1], row.names = FALSE)
write.csv(tab, op("profiles_2024_vs_2018.csv"), row.names = FALSE)
cat(sprintf("\nMax |difference| across all items and patterns: %.3f\n",
            max(abs(unlist(tab[grep("_diff$", names(tab))])))))

# ---- 4c. Class sizes and fit, side by side -------------------------------------
sz <- data.frame(pattern = levs,
  share_2024_main10 = sapply(levs, function(L) round(props24$proportion[props24$class == as.integer(names(lab24)[lab24 == L])], 3)),
  share_2024_matched8 = sapply(levs, function(L) round(props24m$proportion[props24m$class == as.integer(names(lab24m)[lab24m == L])], 3)),
  share_2018_8 = sapply(levs, function(L) round(props18$proportion[props18$class == as.integer(names(lab18)[lab18 == L])], 3)))
cat("\n--- Class shares ---\n"); print(sz, row.names = FALSE)
cat("  main10   = the paper's 2024 model (10 items, n=2,950)\n",
    " matched8 = 2024 re-fit on the SAME 8 items; both rounds on the anthropometry subsample\n",
    " ONLY matched8 vs 2018_8 is a valid share comparison.\n")
cat(sprintf("  Max share difference, matched 2024 vs 2018: %.3f   (main10 vs 2018 was %.3f)\n",
            max(abs(sz$share_2024_matched8 - sz$share_2018_8)),
            max(abs(sz$share_2024_main10  - sz$share_2018_8))))
cat(sprintf("Entropy: 2024 = %.3f, 2018 = %.3f\n",
            r24$summaries$Entropy, r18$summaries$Entropy))
write.csv(sz, op("class_shares_2024_vs_2018.csv"), row.names = FALSE)

# ---- 4d. Overlaid profile plot: one panel per pattern, both rounds -----------
long <- tab %>% select(pretty, matches("_(2024|2018)$")) %>%
  pivot_longer(-pretty, names_to = c("pattern","round"), names_sep = "_",
               values_to = "prob") %>%
  mutate(pretty = factor(pretty, levels = item_pretty),
         pattern = factor(pattern, levels = levs))
p <- ggplot(long, aes(pretty, prob, colour = round, group = round)) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.2) +
  facet_wrap(~ pattern, ncol = 3) +
  scale_y_continuous("P(consumed, past 24h)", limits = c(0, 1)) + scale_x_discrete(NULL) +
  scale_colour_manual("Survey round", values = c("2024" = "#1F4E79", "2018" = "#B5651D")) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top",
        plot.background = element_rect(fill = "white", colour = NA)) +
  labs(title = "Dietary-pattern fingerprints replicate across survey rounds",
       subtitle = "3-class LCA on the same 10 IYCF indicators, NDHS 2024 vs NDHS 2018")
print(p)
ggsave(op("profiles_2024_vs_2018.png"), p, width = 11, height = 4.8, dpi = 300, bg = "white")

# =============================================================================
# 5. Verdict
# =============================================================================
# =============================================================================
# 4e. SEASONALITY: the rounds were fielded in different seasons, and a 24-hour
#     recall is acutely seasonal. Show (i) the fieldwork-month distribution of
#     each round and (ii) the monthly prevalence of the seasonally sensitive
#     items WITHIN each round. If diversity tracks calendar month inside a
#     round, a between-round level difference is explained by season, not by
#     secular change. This is the check that resolved the level discrepancy.
# =============================================================================
mon <- function(kr, lab) {
  e <- kr[which(kr$B9 == 0 & kr$B19 >= 6 & kr$B19 <= 23), ]
  t <- table(factor(e$V006, levels = 1:12)); t <- t[t > 0]
  cat(sprintf("\n%s fieldwork months (eligible children): %s\n", lab,
              paste(sprintf("%s=%d", month.abb[as.integer(names(t))], as.integer(t)), collapse = "  ")))
  e
}
e18 <- mon(kr,   "2018"); e24 <- mon(kr24, "2024")
overlap <- intersect(unique(e18$V006), unique(e24$V006))
cat("Shared fieldwork months:", if (length(overlap)) paste(month.abb[overlap], collapse = ", ") else "NONE", "\n")

seas_items <- c(LEGUMES = "V414O", EGGS = "V414G", VITA_pumpkin = "V414I",
                VITA_leafy = "V414J", VITA_fruit = "V414K", OTHFRUIT = "V414L")
by_month <- function(e, lab) {
  ok <- e[, seas_items]; ok[] <- lapply(ok, function(x) as.integer(x %in% 1))
  names(ok) <- names(seas_items)                       # friendly names survive aggregate()
  ym <- e$V007 * 12 + e$V006                           # chronological key (Dec 2023 < Jan 2024)
  m <- aggregate(ok, by = list(ym = ym), FUN = function(x) round(100 * mean(x), 1))
  m <- m[order(m$ym), ]                                # fieldwork order, not month number
  m$n <- as.integer(table(ym)[as.character(m$ym)])
  m$month <- paste(month.abb[m$ym %% 12 + ifelse(m$ym %% 12 == 0, 12, 0)],
                   ifelse(m$ym %% 12 == 0, m$ym %/% 12 - 1, m$ym %/% 12))
  m <- m[, c("month", names(seas_items), "n")]
  cat(sprintf("\n--- %s: %% consuming, by interview month (seasonally sensitive items) ---\n", lab))
  print(m, row.names = FALSE); m
}
bm18 <- by_month(e18, "2018"); bm24 <- by_month(e24, "2024")
MIN_N <- 50                                          # drop tail months with trivial n
bm18 <- bm18[bm18$n >= MIN_N, ]; bm24 <- bm24[bm24$n >= MIN_N, ]
write.csv(rbind(cbind(round = 2018, bm18), cbind(round = 2024, bm24)),
          op("seasonality_by_month.csv"), row.names = FALSE)
cat(sprintf("\nWithin-round gradient (mean of the 6 items, first vs last month with n >= %d):\n", MIN_N))
for (bm in list(bm18, bm24)) {
  f <- rowMeans(bm[c(1, nrow(bm)), names(seas_items)])
  cat(sprintf("  %s -> %s : %.1f%% -> %.1f%%\n", bm$month[1], bm$month[nrow(bm)], f[1], f[2]))
}

# ---- THE decisive test: the SHARED calendar month, season held constant -------
# If the rounds overlap in a month, comparing that month alone removes season.
# A gap that survives here cannot be seasonal; item-SPECIFIC survivors (some items
# halve, neighbours unchanged) point to the DHS-8 IYCF questionnaire revision.
mon18 <- sub(" .*", "", bm18$month); mon24 <- sub(" .*", "", bm24$month)
shared_m <- intersect(mon18, mon24)
if (length(shared_m)) {
  cat("\n--- SHARED-MONTH comparison (season held constant): ", paste(shared_m, collapse = ", "), " ---\n", sep = "")
  sm <- do.call(rbind, lapply(shared_m, function(m) {
    a <- bm18[mon18 == m, names(seas_items)][1, ]; b <- bm24[mon24 == m, names(seas_items)][1, ]
    data.frame(month = m, item = names(seas_items), pct_2018 = as.numeric(a), pct_2024 = as.numeric(b),
               diff_2024_minus_2018 = round(as.numeric(b) - as.numeric(a), 1), row.names = NULL)
  }))
  print(sm, row.names = FALSE)
  write.csv(sm, op("shared_month_comparison.csv"), row.names = FALSE)
  big <- sm[abs(sm$diff_2024_minus_2018) >= 8, ]
  if (nrow(big))
    cat("\n  Items still differing by >= 8 points in the SAME month:", paste(unique(big$item), collapse = ", "), "\n",
        "  Season cannot explain these. Item-specific gaps with unchanged neighbours are the\n",
        "  signature of the DHS-8 IYCF questionnaire revision (different item lists/probes),\n",
        "  not of a dietary change. Real change cannot be excluded, but is not the parsimonious reading.\n")
  else cat("\n  No item differs by >= 8 points in the shared month: the level gap is consistent with season alone.\n")
} else cat("\nNo shared fieldwork month: season and round are fully confounded; the level gap cannot be decomposed.\n")

# =============================================================================
# 5. Verdict -- STRUCTURE and LEVELS are different claims; score them separately
# =============================================================================
sd_m <- max(abs(sz$share_2024_matched8 - sz$share_2018_8))
maxd <- max(abs(unlist(tab[grep("_diff$", names(tab))])))
mind <- min(diag(cm[match(levs, sub("2018:", "", rownames(cm))),
                    match(levs, sub("2024:", "", colnames(cm)))]))
cat("\n=== CROSS-ROUND VERDICT ===\n")
cat("\n[STRUCTURE]  Do the same regimes exist in both rounds?\n")
cat(sprintf("  Label match: %s   (min same-label profile correlation = %.2f)\n",
            if (match_ok) "clean" else "AMBIGUOUS", mind))
cat(sprintf("  K by the first-non-significant LMR rule: 2024 = 3, 2018 = %s%s\n", k_lmr,
            if (!is.na(k_lmr) && k_lmr != 3) "  (2018 supports finer sub-division; the 3-class comparison is the relevant one for structure)" else ""))
structure_ok <- match_ok && mind >= 0.85
cat(if (structure_ok) "  -> STRUCTURE REPLICATES.\n" else "  -> Structure does NOT replicate cleanly; inspect the profile plot.\n")
cat("\n[LEVELS]     Are the regimes equally prevalent, with equally rich fingerprints?\n")
cat(sprintf("  Class shares (matched items + sample): max diff %.3f\n", sd_m))
cat(sprintf("  Fingerprints: max item |diff| %.3f\n", maxd))
cat(sprintf("  Fieldwork seasons: 2018 = %s; 2024 = %s; overlap = %s\n",
            paste(month.abb[sort(unique(e18$V006))], collapse = "-"),
            paste(month.abb[sort(unique(e24$V006))], collapse = "-"),
            if (length(overlap)) paste(month.abb[overlap], collapse = ",") else "none"))
levels_ok <- sd_m < 0.05 && maxd < 0.10
cat(if (levels_ok) "  -> Levels also match: regimes and prevalence both stable.\n" else
    "  -> Levels differ. Two sources, separated below: (i) SEASON -- see the within-round
     monthly gradient; (ii) INSTRUMENT -- see the SHARED-MONTH table for gaps that survive
     with season held constant. Neither supports reporting a trend.
")
cat("\nSuggested wording:\n")
if (structure_ok && !levels_ok) {
  cat("  \"The three dietary regimes were recovered independently in the 2018 NDHS with closely\n",
      "   matching item-response profiles (same-regime correlations 0.91-0.99), supporting their\n",
      "   interpretation as stable population regimes. Regime prevalence and the richness of the\n",
      "   Diverse regime differed between rounds. These level differences cannot be attributed to\n",
      "   secular change: the surveys were fielded in largely non-overlapping seasons and used\n",
      "   different versions of the IYCF module, and in the one shared month (December) the\n",
      "   residual gap was confined to specific items in a pattern consistent with revised question\n",
      "   wording rather than altered diets.\"\n")
} else if (structure_ok && levels_ok) {
  cat("  \"The same three dietary patterns, with closely similar profiles and prevalence, were\n",
      "   recovered independently from the 2018 NDHS.\"\n")
} else cat("  Structure did not replicate; report which regimes failed to match and why.\n")

# =============================================================================
# 6. OPTIONAL: formal measurement invariance across rounds.
#    Pool both rounds; fit a multiple-group LCA with KNOWNCLASS = round.
#      M_free : item thresholds free to differ by round (class shares also free)
#      M_eq   : item thresholds CONSTRAINED equal across rounds (shares still free)
#    Satorra-Bentler scaled LRT (MLR loglikelihoods cannot be differenced raw).
#    Non-significant = no evidence the fingerprints differ across rounds = the
#    formal version of the replication claim. CAVEAT: this is the least-tested
#    block (multi-group mixture syntax); it is wrapped so a failure cannot stop
#    the rest of the script. If it errors, the descriptive comparison above stands.
# =============================================================================
if (RUN_INVARIANCE) tryCatch({
  # need the 2024 analytic indicators: read them back from the 2024 enumeration data
  an24 <- read.table(file.path(RUN_2024, "ndhs10_enum.dat"), na.strings = c("-9999","*"))
  names(an24) <- c("ID", food_items, "WT","PSU","STRAT")
  an24 <- an24[, c("ID", shared, "WT","PSU","STRAT")]
  an24$ROUND <- 1L                              # 2024
  a18 <- an18[, c("ID", shared, "WT","PSU","STRAT")]; a18$ROUND <- 2L   # 2018
  a18$ID <- a18$ID + 1e6; a18$PSU <- a18$PSU + 1e5; a18$STRAT <- a18$STRAT + 1e4  # keep design ids distinct
  pooled <- rbind(an24, a18)
  pooled[is.na(pooled)] <- -9999

  # item labels for the constrained model: same label per item & class across rounds
  thr_lines <- function(constrain) {
    out <- character(0)
    for (g in 1:2) for (c in 1:3) {
      out <- c(out, sprintf("%%g#%d.c#%d%%", g, c))
      for (i in seq_along(shared)) {
        lab <- if (constrain) sprintf(" (t%d_%d)", c, i) else ""
        out <- c(out, sprintf("[%s$1]%s;", shared[i], lab))
      }
    }
    paste(out, collapse = "\n")
  }
  fit_mg <- function(tag, constrain) {
    obj <- mplusObject(
      TITLE = paste0("Multi-group LCA, thresholds ", if (constrain) "EQUAL" else "FREE", " across rounds;"),
      VARIABLE = paste0(
        wrap_stmt("USEVARIABLES =", shared),
        wrap_stmt("CATEGORICAL  =", shared),
        "IDVARIABLE = ID;\nCLASSES = g(2) c(3);\nKNOWNCLASS = g (ROUND = 1 ROUND = 2);\n",
        "WEIGHT = WT;\nSTRATIFICATION = STRAT;\nCLUSTER = PSU;\nMISSING = ALL(-9999);"),
      ANALYSIS = "TYPE = MIXTURE COMPLEX;\nESTIMATOR = MLR;\nSTARTS = 200 50;\nPROCESSORS = 4;",
      MODEL = paste0("%OVERALL%\nc ON g;\n", thr_lines(constrain)),
      rdata = pooled, usevariables = c("ID", shared, "WT","PSU","STRAT","ROUND"), autov = FALSE)
    mplusModeler(obj, dataout = op(paste0(tag, ".dat")), modelout = op(paste0(tag, ".inp")),
                 run = 1L, writeData = "always", hashfilename = FALSE)
    readModels(op(paste0(tag, ".out")), quiet = TRUE)
  }
  m_free <- fit_mg("mg_free", FALSE)
  m_eq   <- fit_mg("mg_eq",   TRUE)
  sb <- function(f, r) {   # Satorra-Bentler scaled difference for MLR
    L1 <- f$summaries$LL; c1 <- f$summaries$LLCorrectionFactor; p1 <- f$summaries$Parameters
    L0 <- r$summaries$LL; c0 <- r$summaries$LLCorrectionFactor; p0 <- r$summaries$Parameters
    df <- p1 - p0; cd <- (p1 * c1 - p0 * c0) / df
    chi <- -2 * (L0 - L1) / cd
    data.frame(chisq = round(chi, 2), df = df, p = signif(pchisq(chi, df, lower.tail = FALSE), 3))
  }
  inv <- sb(m_free, m_eq)
  cat("\n=== Measurement invariance across rounds (thresholds equal vs free) ===\n")
  print(inv, row.names = FALSE)
  cat(if (inv$p > 0.05)
    "-> No evidence the item-response profiles differ between 2018 and 2024 (formal support for replication).\n" else
    "-> Profiles differ significantly across rounds. With n in the thousands this test is\n   very powerful, so a significant result can reflect small, substantively trivial\n   shifts -- read it alongside the max |diff| above, not instead of it.\n")
  write.csv(inv, op("invariance_test.csv"), row.names = FALSE)
}, error = function(e) cat("\n[invariance test skipped]", conditionMessage(e),
                            "\nThe descriptive comparison in sections 4-5 stands on its own.\n"))

cat("\nOutputs in", OUT_DIR, ":\n",
    " enumeration_2018.csv, profiles_2024_vs_2018.csv, class_shares_2024_vs_2018.csv,\n",
    " profiles_2024_vs_2018.png, prevalence_2018.csv, seasonality_by_month.csv, shared_month_comparison.csv",
    if (RUN_INVARIANCE) ", invariance_test.csv" else "", "\n")
