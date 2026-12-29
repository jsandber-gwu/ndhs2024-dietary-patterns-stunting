# =============================================================================
# PSU BOOTSTRAP for the M3 g-computation decomposition (Section 5 quantities).
# -----------------------------------------------------------------------------
# WHY: the TECH3 draws in Section 5 fall back to INDEPENDENT normal draws for
# this model (near-tied parameter SEs make the covariance un-alignable safely), so
# the reported CIs need a design-based bootstrap. This resamples PSUs within
# strata and, PER REPLICATE, refits step 1 (BCH weights) and M3, then pushes the
# refit parameters through the SAME g-computation as Section 5. Refitting step 1
# is what makes this stronger than any TECH3 interval: it also propagates the
# uncertainty in the step-1 classification (the BCH weights), which every
# 3-step SE conditions on as if known.
#
# TARGETS (all g-computed, matching Section 5):
#   - TE / NDE / NIE / PROP for WEALTH and MEDUC   (decomposition; label-invariant)
#   - class -> stunting gradient (max-min risk)     (label-invariant)
#   - per-pattern adjusted stunting probability      (relabelled by profile)
#   - PER-LEVEL total / direct / through-diet P(stunting) for every covariate
#     level (direct_*, viadiet_*, stunt_<cov>_<level>). These sum over classes, so
#     they are label-invariant and need no relabelling. This is what puts CIs on
#     the per-category direct paths in the path diagram.
#
# PREREQUISITE: source ndhs_mplus_nested_stunting_patched.R FIRST (with dk_policy
# already chosen), so the session holds: an, food_items, final_k, design_cols,
# design_a, age_basis, blab/a1lab/a2lab, bcols_v/a1cols_v/a2cols_v, pY_mat, pM_mat,
# set_level, blocks, grid, EXPO_AMP, wrap_stmt, read_mplus_model_results,
# m3_model (the asymmetric MODEL syntax), and the nutrient_dense vector.
#
# RUNTIME: 2 Mplus models / replicate (step 1 + M3). TRIAL_RUN prints a time
# estimate from a B = 10 smoke test before you commit to B = 2000 overnight.
# =============================================================================

library(MplusAutomation); library(dplyr); library(splines)

need <- c("an","food_items","final_k","design_cols","design_a","age_basis","blab",
          "a1lab","a2lab","bcols_v","a1cols_v","a2cols_v","pY_mat","pM_mat","set_level",
          "blocks","grid","EXPO_AMP","wrap_stmt","read_mplus_model_results","m3_model",
          "nutrient_dense")
miss <- need[!vapply(need, exists, logical(1))]
if (length(miss))
  stop("Source ndhs_mplus_nested_stunting_patched.R first. Missing: ",
       paste(miss, collapse = ", "))
K <- final_k
stopifnot(K == 3L)                          # gcomp/relabel below assume 3 classes
bootdir <- "m3_decomp_boot"; dir.create(bootdir, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. g-computation, parameterized by a resample's designs + weights.
#    Byte-for-byte the same computation as Section 5's f(), but Va/Vb/w are
#    passed in (Section 5's f() closes over the ORIGINAL-sample globals). Reuses
#    the session's pY_mat / pM_mat / set_level / blocks / grid / EXPO_AMP so the
#    estimand cannot drift from the main analysis.
# -----------------------------------------------------------------------------
gcomp <- function(th, Va, Vb, w) {
  wmb <- function(x) sum(w * x) / sum(w)
  out <- numeric(0)
  pY <- pY_mat(th, Vb)
  for (k in 1:3) out[paste0("stunt_class", k)] <- wmb(pY[, k])
  base <- list(a = Va, b = Vb)
  for (i in seq_len(nrow(grid))) {
    Vx  <- set_level(base, grid$cov[i], grid$level[i])
    pYx <- pY_mat(th, Vx$b); pMx <- pM_mat(th, Vx$a)
    tag <- paste0(grid$cov[i], "_", grid$level[i])
    out[paste0("stunt_", tag)] <- wmb(rowSums(pMx * pYx))
    for (m in 1:3) out[paste0("class", m, "_", tag)] <- wmb(pMx[, m])
  }
  for (v in names(EXPO_AMP)) {
    V0 <- set_level(base, v, EXPO_AMP[[v]]$x0)
    V1 <- set_level(base, v, EXPO_AMP[[v]]$x1)
    pY0 <- pY_mat(th, V0$b); pM0 <- pM_mat(th, V0$a)
    pY1 <- pY_mat(th, V1$b); pM1 <- pM_mat(th, V1$a)
    Q00 <- wmb(rowSums(pM0 * pY0)); Q10 <- wmb(rowSums(pM0 * pY1))
    Q11 <- wmb(rowSums(pM1 * pY1))
    out[paste0("TE_",   v)] <- Q11 - Q00
    out[paste0("NDE_",  v)] <- Q10 - Q00
    out[paste0("NIE_",  v)] <- Q11 - Q10
    out[paste0("PROP_", v)] <- (Q11 - Q10) / (Q11 - Q00)
  }
  # per-level DIRECT (mediator frozen at the covariate's reference) and
  # THROUGH-DIET (outcome frozen at x1) -- mirrors Section 5 (5) and (6) of the
  # main script. Both sum over classes, so both are LABEL-INVARIANT and need no
  # relabelling below.
  for (v in names(blocks)) {
    lv  <- names(blocks[[v]]$levels)
    ref <- if (!is.null(EXPO_AMP[[v]])) EXPO_AMP[[v]]$x0 else lv[1]
    pM_ref <- pM_mat(th, set_level(base, v, ref)$a)
    for (L in lv)
      out[paste0("direct_", v, "_", L)] <-
        wmb(rowSums(pM_ref * pY_mat(th, set_level(base, v, L)$b)))
  }
  for (v in names(EXPO_AMP)) {
    pY_x1 <- pY_mat(th, set_level(base, v, EXPO_AMP[[v]]$x1)$b)
    for (L in names(blocks[[v]]$levels))
      out[paste0("viadiet_", v, "_", L)] <-
        wmb(rowSums(pM_mat(th, set_level(base, v, L)$a) * pY_x1))
  }
  out
}

# M3 parameter map (identical to Section 5's `specs`): outcome slopes use the full
# wealth design, a-paths use the collapsed (WPOOR) design.
specs_boot <- c(
  list(t1 = c("Thresholds","STUNT$1","1"), t2 = c("Thresholds","STUNT$1","2"),
       t3 = c("Thresholds","STUNT$1","3"),
       g1 = c("Intercepts","C#1","C"), g2 = c("Intercepts","C#2","C")),
  setNames(lapply(design_cols, function(cc) c("STUNT.ON", cc, "1")), bcols_v),
  setNames(lapply(design_a,    function(cc) c("C#1.ON",   cc, "C")), a1cols_v),
  setNames(lapply(design_a,    function(cc) c("C#2.ON",   cc, "C")), a2cols_v))
extract_theta <- function(par) {
  vapply(specs_boot, function(s) {
    r <- par[par$section == s[1] & par$param == s[2] & par$latent_class == s[3], ]
    if (!nrow(r)) NA_real_ else r$est[1] }, numeric(1))
}

# -----------------------------------------------------------------------------
# 2. One full pass on a dataset d: step 1 -> M3 -> theta -> gcomp, with profile
#    relabelling of the class-specific outputs.
#    d is rows of `an`, so it already carries STUNT, the spline columns, the
#    wealth/education dummies, WPOOR, WT, and (for the resample) BPSU.
# -----------------------------------------------------------------------------
aux_cols <- c("STUNT", union(design_cols, design_a))   # design carried to step 2

bch_pass <- function(d, prefix) {
  d <- d %>% mutate(across(where(is.numeric), ~ ifelse(is.na(.), -9999, .)))

  # ---- step 1: measurement model + BCH weights (COMPLEX on the RESAMPLED PSU) --
  s1 <- mplusObject(
    TITLE = "m3 decomp boot - step1;",
    VARIABLE = paste0(
      wrap_stmt("USEVARIABLES =", food_items),
      wrap_stmt("CATEGORICAL  =", food_items),
      "CLASSES = c(", K, ");\n",
      wrap_stmt("AUXILIARY =", c(aux_cols, "WTC","PSUC","STRATC")),
      "WEIGHT = WT;\nSTRATIFICATION = STRAT;\nCLUSTER = BPSU;\n",
      "MISSING = ALL(-9999);"),
    ANALYSIS = "TYPE = MIXTURE COMPLEX;\nESTIMATOR = MLR;\nSTARTS = 40 10;\nPROCESSORS = 2;",
    SAVEDATA = paste0("FILE = ", basename(prefix), "_s1.dat;\nSAVE = BCH;"),
    rdata = d,
    usevariables = c(food_items, aux_cols, "WT","BPSU","STRAT","WTC","PSUC","STRATC"),
    autov = FALSE)
  mplusModeler(s1, dataout = paste0(prefix, "_s1in.dat"),
               modelout = paste0(prefix, "_s1.inp"),
               run = 1L, writeData = "always", hashfilename = FALSE)
  r1 <- readModels(paste0(prefix, "_s1.out"), quiet = TRUE)
  saved <- r1$savedata
  bcols <- grep("^BCHW", names(saved), value = TRUE)
  if (is.null(saved) || length(bcols) != K) stop("step 1 failed / wrong #BCH cols")

  # profile order for relabelling: mean P(consume) over nutrient-dense groups,
  # ascending -> class order (Minimal ... Diverse), matching the main script.
  ir <- r1$parameters$probability.scale
  ir <- ir[ir$category == 2, ]
  ndv <- vapply(1:K, function(k)
    mean(ir$est[as.integer(ir$LatentClass) == k & ir$param %in% nutrient_dense]),
    numeric(1))
  ord <- order(ndv)                         # ord[1]=Minimal ... ord[3]=Diverse

  # ---- M3: the asymmetric mediation model (reuse the session's MODEL syntax) ---
  m3 <- mplusObject(
    TITLE = "m3 decomp boot - M3;",
    VARIABLE = paste0(
      wrap_stmt("USEVARIABLES =", c("STUNT", union(design_cols, design_a), bcols)),
      "CATEGORICAL = STUNT;\nCLASSES = c(", K, ");\n",
      wrap_stmt("TRAINING =", c(bcols, "(BCH)")),
      "WEIGHT = WTC;\nSTRATIFICATION = STRATC;\nCLUSTER = PSUC;\n",
      "MISSING = ALL(-9999);"),
    ANALYSIS = "TYPE = MIXTURE COMPLEX;\nESTIMATOR = MLR;\nSTARTS = 0;",
    MODEL = m3_model,
    rdata = saved,
    usevariables = c("STUNT", union(design_cols, design_a), bcols, "WTC","PSUC","STRATC"),
    autov = FALSE)
  mplusModeler(m3, dataout = paste0(prefix, "_m3.dat"),
               modelout = paste0(prefix, "_m3.inp"),
               run = 1L, writeData = "always", hashfilename = FALSE)
  par <- read_mplus_model_results(paste0(prefix, "_m3.out"))
  th  <- extract_theta(par)
  if (anyNA(th)) stop("M3 parameter(s) not found")

  # ---- g-computation on THIS resample's designs + weights --------------------
  keep <- d$STUNT != -9999
  Va <- as.matrix(d[keep, design_a]); Vb <- as.matrix(d[keep, design_cols])
  wv <- d$WT[keep]
  q  <- gcomp(th, Va, Vb, wv)

  # relabel the class-specific quantities into (Minimal, Plant/Mixed, Diverse)
  sc <- q[paste0("stunt_class", 1:3)][ord]
  # per-level quantities: label-invariant (they sum over classes), so no reorder.
  lvpat <- paste0("^(direct|viadiet|stunt)_(", paste(names(blocks), collapse = "|"), ")_")
  list(decomp = q[grep("^(TE|NDE|NIE|PROP)_", names(q))],
       gradient = diff(range(q[paste0("stunt_class", 1:3)])),   # label-invariant
       stunt_by_pattern = setNames(sc, c("Minimal","Middle","Diverse")),
       perlevel = q[grep(lvpat, names(q))])
}

# quantities-of-interest vector from one pass (flat, named)
qoi <- function(p) c(p$decomp, gradient = unname(p$gradient),
                     setNames(p$stunt_by_pattern,
                              paste0("stunt_", names(p$stunt_by_pattern))),
                     p$perlevel)

# -----------------------------------------------------------------------------
# 3. Point estimates on the original sample (BPSU = the real PSU).
#    `an` must NOT already contain BPSU (the resampler creates it; a pre-existing
#    BPSU would collide in the join and every replicate would fail).
# -----------------------------------------------------------------------------
stopifnot(!"BPSU" %in% names(an))
pt <- qoi(bch_pass(mutate(an, BPSU = PSU), file.path(bootdir, "orig")))

# -----------------------------------------------------------------------------
# 4. PSU resample within strata.
# -----------------------------------------------------------------------------
resample_psus <- function(d) {
  r <- distinct(d, STRAT, PSU) %>% group_by(STRAT) %>%
    slice_sample(prop = 1, replace = TRUE) %>% ungroup() %>%
    mutate(BPSU = row_number()) %>%
    inner_join(d, by = c("STRAT","PSU"), relationship = "many-to-many")
  stopifnot("BPSU" %in% names(r), nrow(r) > 0)
  r
}

# -----------------------------------------------------------------------------
# 5. Run.  TRIAL_RUN = TRUE -> B = 10 smoke test (CIs NOT usable, timing only).
#          TRIAL_RUN = FALSE -> B = 2000 reporting run (~4000 Mplus models).
# -----------------------------------------------------------------------------
TRIAL_RUN <- FALSE
B <- if (TRIAL_RUN) 10 else 2000
set.seed(2024)
if (TRIAL_RUN) message("TRIAL RUN: B = 10. Point estimates fine; IGNORE the CIs.")

# Checkpointing: the completed-replicate matrix is written every 50 reps and the
# loop RESUMES from it if the file exists, so a crash/kill partway through an
# overnight run loses nothing. Delete out_checkpoint.rds to force a fresh start.
ckpt <- file.path(bootdir, sprintf("out_checkpoint_B%d.rds", B))
if (file.exists(ckpt)) {
  out <- readRDS(ckpt)
  done <- which(stats::complete.cases(out))
  start_b <- if (length(done)) max(done) + 1L else 1L
  cat(sprintf("Resuming from checkpoint: %d replicates already done, starting at %d.\n",
              length(done), start_b))
} else {
  out <- matrix(NA_real_, B, length(pt), dimnames = list(NULL, names(pt)))
  start_b <- 1L
}
nfail <- sum(!stats::complete.cases(out[seq_len(start_b - 1L), , drop = FALSE]))
first_err <- NULL; t0 <- Sys.time()
for (b in start_b:B) {
  set.seed(2024 + b)                                   # replicate b's resample is
                                                       # fixed -> resume-reproducible
  r <- tryCatch(qoi(bch_pass(resample_psus(an),
                             file.path(bootdir, sprintf("rep%03d", b)))),
                error = function(e) {
                  if (is.null(first_err)) first_err <<- conditionMessage(e); NULL })
  if (is.null(r)) nfail <- nfail + 1L else out[b, ] <- r
  if (b %% 50 == 0) saveRDS(out, ckpt)                 # crash-safe checkpoint
  if (b %% (if (TRIAL_RUN) 1 else 10) == 0)
    cat(sprintf("rep %d/%d (fail %d, %.1f min)\n", b, B, nfail,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
saveRDS(out, ckpt)                                     # final checkpoint
if (!is.null(first_err)) cat("\nFirst replicate error:\n  ", first_err, "\n", sep = "")

# -----------------------------------------------------------------------------
# 6. Percentile CIs.
# -----------------------------------------------------------------------------
ci <- function(nm) quantile(out[, nm], c(.025, .975), na.rm = TRUE)
cat(sprintf("\nUsable replicates: %d of %d\n", B - nfail, B))
if (nfail == B)
  stop("Every replicate failed -- see the first error. Point estimates in `pt` are valid.")
if (nfail > 0.1 * B)
  warning(sprintf("%d of %d replicates failed. Raise STARTS in step 1.", nfail, B))
if (TRIAL_RUN) {
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("TRIAL done in %.1f min (%.2f min/rep). B=2000 ~= %.0f min (~%.1f h).\n",
              el, el / B, (el / B) * 2000, (el / B) * 2000 / 60))
  cat("Set TRIAL_RUN <- FALSE for reportable CIs. The intervals below are from 10\n",
      "replicates -- DO NOT REPORT THEM.\n")
}

res <- data.frame(
  quantity = names(pt), est = round(pt, 4),
  lo95 = round(vapply(names(pt), function(n) ci(n)[1], numeric(1)), 4),
  hi95 = round(vapply(names(pt), function(n) ci(n)[2], numeric(1)), 4),
  B = B, trial_run = TRIAL_RUN, row.names = NULL)
cat("\n=== M3 g-computation decomposition, PSU-bootstrap 95% CIs ===\n")
print(res, row.names = FALSE)
outfile <- if (TRIAL_RUN) "m3_decomp_bootstrap_TRIAL.csv" else "m3_decomp_bootstrap.csv"
write.csv(res, outfile, row.names = FALSE)
cat(sprintf("\nWrote %s\n", outfile))

# -----------------------------------------------------------------------------
# Notes:
#  - Refits step 1 per replicate, so intervals propagate BCH-weight (measurement)
#    uncertainty -- the reason this beats any TECH3 interval. Slower but honest.
#  - Relabelling: class-specific outputs are ordered by nutrient-dense item
#    probability (Minimal ... Diverse), the SAME rule as class_names in the main
#    script. The decomposition and the gradient are label-INVARIANT, so they need
#    no relabelling and are the most robust things to report.
#  - The spline basis is held FIXED (session age_basis, already baked into an's
#    AGE1..3), so the age adjustment is on a common basis across replicates rather
#    than re-knotted per resample.
#  - WEALTH's NIE is at poorest-two-vs-rest resolution (the M3 a-path collapse);
#    report it as such, consistent with the main analysis.
#  - STARTS = 40 10 keeps step 1 tractable; raise it if replicates fail or warn
#    that the best LL was not replicated.
# =============================================================================
