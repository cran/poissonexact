## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## ----library, message = FALSE-------------------------------------------------
library(poissonexact)

## ----design-------------------------------------------------------------------
age_grp <- factor(
  c("18-40", "41-64", "65+"),
  levels = c("18-40", "41-64", "65+")
)

true_ve <- 0.70 # true vaccine efficacy, constant across strata
true_rr <- 1 - true_ve # true rate ratio, vaccine vs. placebo
true_beta <- log(true_rr) # true log rate ratio (the target of inference)

trial_design <- data.frame(
  age_grp = rep(age_grp, each = 2),
  arm = factor(
    rep(c("placebo", "vaccine"), times = 3),
    levels = c("placebo", "vaccine")
  ),
  n = c(300, 300, 250, 250, 150, 150),
  person_years = c(300, 300, 250, 250, 150, 150),
  placebo_rate = rep(c(0.0060, 0.0100, 0.0180), each = 2)
)
trial_design$true_rate <- with(
  trial_design,
  ifelse(
    arm == "vaccine",
    placebo_rate * true_rr,
    placebo_rate
  )
)
trial_design$expected_cases <- with(trial_design, person_years * true_rate)
trial_design

## ----simulate-----------------------------------------------------------------
set.seed(2026)
trial_design$cases <- rpois(nrow(trial_design), trial_design$expected_cases)
trial_design[, c(
  "age_grp",
  "arm",
  "n",
  "person_years",
  "expected_cases",
  "cases"
)]

## ----aggregate-demo-----------------------------------------------------------
set.seed(20260819)
n_sites <- 3

# Same 6 cells as trial_design, but split into 3 site-level rows each,
# with person_years randomly divided across sites (summing back to the
# original cell total) and cases simulated per site.
trial_design_by_site <- do.call(
  rbind, lapply(seq_len(nrow(trial_design)), function(i) {
  cell <- trial_design[i, ]
  py_split <- as.numeric(
    rmultinom(1, cell$person_years, prob = rep(1, n_sites)))
  data.frame(
    age_grp = cell$age_grp,
    arm = cell$arm,
    site = paste0("site", seq_len(n_sites)),
    person_years = py_split,
    cases = rpois(n_sites, py_split * cell$placebo_rate *
      ifelse(cell$arm == "vaccine", true_rr, 1))
  )
}))
trial_design_by_site <-
  trial_design_by_site[trial_design_by_site$person_years > 0, ]
nrow(trial_design_by_site)

# Aggregate back down to one row per (age_grp, arm) pattern: sum cases and
# person_years within each group (no log() needed here, since this
# vignette's offset_log = FALSE throughout; person_years is already the
# raw exposure).
trial_design_agg <- aggregate(
  cbind(cases, person_years) ~ age_grp + arm,
  data = trial_design_by_site,
  FUN = sum
)

fit_by_site <- ep_closed_form(
  formula = cases ~ arm,
  data = trial_design_by_site,
  offset = "person_years",
  offset_log = FALSE,
  strata = "age_grp",
  ref_levels = list(arm = "placebo"),
  verbose = FALSE
)

fit_agg <- ep_closed_form(
  formula = cases ~ arm,
  data = trial_design_agg,
  offset = "person_years",
  offset_log = FALSE,
  strata = "age_grp",
  ref_levels = list(arm = "placebo"),
  verbose = FALSE
)

# Identical estimate, CI, and p-value either way; aggregating first only
# changed how many rows the dynamic program had to process, not the answer.
all.equal(
  fit_by_site$exactparmest[, c("Estimate", "LowerCL", "UpperCL", "PValue")],
  fit_agg$exactparmest[, c("Estimate", "LowerCL", "UpperCL", "PValue")]
)

## ----exact-fit----------------------------------------------------------------
fit_exact <- ep_closed_form(
  formula = cases ~ arm,
  data = trial_design,
  offset = "person_years",
  offset_log = FALSE,
  strata = "age_grp",
  ref_levels = list(arm = "placebo"),
  verbose = FALSE
)
fit_exact

## ----exact-ve-----------------------------------------------------------------
rr_exact <- exp(fit_exact$exactparmest$Estimate)
rr_ci_exact <- exp(c(
  fit_exact$exactparmest$LowerCL,
  fit_exact$exactparmest$UpperCL
))

ve_exact <- 1 - rr_exact
ve_ci_exact <- rev(1 - rr_ci_exact)

cat(sprintf(
  paste("Exact:  RR = %.3f (95%% CI %.3f, %.3f)",
  "   VE = %.1f%% (95%% CI %.1f%%, %.1f%%)   p = %.4f\n"),
  rr_exact,
  rr_ci_exact[1],
  rr_ci_exact[2],
  100 * ve_exact,
  100 * ve_ci_exact[1],
  100 * ve_ci_exact[2],
  fit_exact$exactparmest$PValue
))

## ----glm-fit------------------------------------------------------------------
fit_glm <- glm(
  cases ~ arm + age_grp + offset(log(person_years)),
  family = poisson(link = "log"),
  data = trial_design
)
summary(fit_glm)$coefficients

## ----glm-diagnostics----------------------------------------------------------
cat("fit_glm$converged:", fit_glm$converged, "\n")

withCallingHandlers(
  glm(
    cases ~ arm + age_grp + offset(log(person_years)),
    family = poisson(link = "log"),
    data = trial_design
  ),
  warning = function(w) cat("Warning raised:", conditionMessage(w), "\n")
)
cat("(if no \"Warning raised\" line appears above, glm() raised none)\n")

## ----glm-wald-----------------------------------------------------------------
co_glm <- summary(fit_glm)$coefficients["armvaccine", ]
z975 <- qnorm(0.975)

beta_glm <- co_glm["Estimate"]
wald_ci_beta <- beta_glm + c(-1, 1) * z975 * co_glm["Std. Error"]
pval_glm <- co_glm["Pr(>|z|)"]

rr_glm <- exp(beta_glm)
rr_ci_glm <- exp(wald_ci_beta)
ve_glm <- 1 - rr_glm
ve_ci_glm <- rev(1 - rr_ci_glm)

cat(sprintf(
  paste("Wald:   RR = %.3f (95%% CI %.3f, %.3f)",
  "   VE = %.1f%% (95%% CI %.1f%%, %.1f%%)   p = %.4f\n"),
  rr_glm,
  rr_ci_glm[1],
  rr_ci_glm[2],
  100 * ve_glm,
  100 * ve_ci_glm[1],
  100 * ve_ci_glm[2],
  pval_glm
))

## ----comparison-table---------------------------------------------------------
comparison <- data.frame(
  Method = c("Exact (ep_closed_form)", "Wald (glm)"),
  RR = c(rr_exact, rr_glm),
  RR_lo = c(rr_ci_exact[1], rr_ci_glm[1]),
  RR_hi = c(rr_ci_exact[2], rr_ci_glm[2]),
  `VE %` = 100 * c(ve_exact, ve_glm),
  `VE % lo` = 100 * c(ve_ci_exact[1], ve_ci_glm[1]),
  `VE % hi` = 100 * c(ve_ci_exact[2], ve_ci_glm[2]),
  PValue = c(fit_exact$exactparmest$PValue, pval_glm),
  check.names = FALSE
)
knitr::kable(comparison, digits = 4)

## ----cross-check-multishift---------------------------------------------------
fit_multishift <- ep_multi_shift(
  formula = cases ~ arm + age_grp,
  data = trial_design,
  offset = "person_years",
  offset_log = FALSE,
  exact_vars = "arm",
  ref_levels = list(arm = "placebo"),
  verbose = FALSE
)
fit_multishift$exactparmest

## ----cross-check-network------------------------------------------------------
fit_network <- ep_network(
  formula = cases ~ arm + age_grp,
  data = trial_design,
  offset = "person_years",
  offset_log = FALSE,
  exact_vars = "arm",
  ref_levels = list(arm = "placebo"),
  verbose = FALSE
)
fit_network$exactparmest

## ----cross-check-agree--------------------------------------------------------
all.equal(
  fit_exact$exactparmest[, c("Estimate", "LowerCL", "UpperCL", "PValue")],
  fit_multishift$exactparmest[, c("Estimate", "LowerCL", "UpperCL", "PValue")],
  tolerance = 1e-6
)
all.equal(
  fit_multishift$exactparmest[, c("Estimate", "LowerCL", "UpperCL", "PValue")],
  fit_network$exactparmest[, c("Estimate", "LowerCL", "UpperCL", "PValue")],
  tolerance = 1e-6
)

## ----outdist------------------------------------------------------------------
parm <- "armvaccine"
dist1d <- fit_exact$OUTDIST[[parm]]
head(dist1d)
t_obs <- fit_exact$exactparmest$SuffStat[
  fit_exact$exactparmest$Parameter == parm
]
t_obs

## ----margin-test--------------------------------------------------------------
beta0_margin <- log(1 - 0.50) # beta corresponding to a 50% efficacy margin

margin_test <- recompute_exact_inference(fit_exact, parm, beta0 = beta0_margin)

cat(sprintf(
  "One-sided p-value for H0: VE = 50%% vs H1: VE > 50%%:  p = %.4f\n",
  margin_test$p_lower
))

## ----alpha-90-----------------------------------------------------------------
ci_90 <- recompute_exact_inference(fit_exact, parm, alpha = 0.10)

rr_ci_90 <- exp(c(ci_90$LowerCL, ci_90$UpperCL))
ve_ci_90 <- rev(1 - rr_ci_90)

cat(sprintf(
  "90%% CI:  RR (%.3f, %.3f)   VE (%.1f%%, %.1f%%)\n",
  rr_ci_90[1],
  rr_ci_90[2],
  100 * ve_ci_90[1],
  100 * ve_ci_90[2]
))

## ----monte-carlo--------------------------------------------------------------
n_sims <- 1000
set.seed(20260731)

# On the beta (log rate ratio) scale, a well-behaved fit in this design never
# produces a standard error above about 1.5; a fit that has hit the all-zero
# vaccine-arm boundary produces one in the tens of thousands (see the single
# worked example earlier in this vignette). A threshold of 10 sits with a
# wide safety margin between the two and cleanly separates them.
se_large_cutoff <- 10

one_rep <- function() {
  d <- trial_design
  d$cases <- rpois(nrow(d), d$expected_cases)

  fit_i <- ep_closed_form(
    cases ~ arm,
    data = d,
    offset = "person_years",
    offset_log = FALSE,
    strata = "age_grp",
    ref_levels = list(arm = "placebo"),
    verbose = FALSE
  )
  exact_row <- fit_i$exactparmest
  exact_covers <- (exact_row$LowerCL <= true_beta) &&
    (true_beta <= exact_row$UpperCL)
  # "Significant" here means the entire CI for beta sits below 0, i.e., the
  # rate ratio's CI sits below 1, i.e., the VE% CI's lower limit sits above 0%.
  exact_sig <- exact_row$UpperCL < 0

  ws <- character(0)
  glm_i <- withCallingHandlers(
    glm(
      cases ~ arm + age_grp + offset(log(person_years)),
      family = poisson,
      data = d
    ),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  co_i <- summary(glm_i)$coefficients["armvaccine", ]
  se_i <- co_i["Std. Error"]
  lo_i <- co_i["Estimate"] - z975 * se_i
  hi_i <- co_i["Estimate"] + z975 * se_i
  wald_covers <- (lo_i <= true_beta) && (true_beta <= hi_i)
  wald_sig <- hi_i < 0

  data.frame(
    exact_covers = exact_covers,
    exact_sig = exact_sig,
    wald_covers = wald_covers,
    wald_sig = wald_sig,
    glm_not_converged = !isTRUE(glm_i$converged),
    se_large = se_i > se_large_cutoff,
    glm_flagged = length(ws) > 0
  )
}

mc_results <- do.call(rbind, lapply(seq_len(n_sims), function(i) one_rep()))

mc_summary <- data.frame(
  Method = c("Exact (closed-form)", "Wald (glm)"),
  `Nominal level` = "95%",
  `Empirical coverage` = c(
    mean(mc_results$exact_covers),
    mean(mc_results$wald_covers)
  ),
  `% VE significant` = c(
    100 * mean(mc_results$exact_sig),
    100 * mean(mc_results$wald_sig)
  ),
  `% glm() did not converge` = c(NA, 100 * mean(mc_results$glm_not_converged)),
  `% SE very large` = c(NA, 100 * mean(mc_results$se_large)),
  `% glm() flagged a warning` = c(NA, 100 * mean(mc_results$glm_flagged)),
  check.names = FALSE
)
knitr::kable(mc_summary, digits = 3)

## ----design-adjusted----------------------------------------------------------
set.seed(20260819)

design_adj <- expand.grid(
  age_grp = age_grp,
  arm = c("placebo", "vaccine"),
  risk_group = factor(c("standard", "high"), levels = c("standard", "high")),
  KEEP.OUT.ATTRS = FALSE
)
design_adj$arm <- factor(design_adj$arm, levels = c("placebo", "vaccine"))

placebo_rate_by_age <- c(
  "18-40" = 0.0060,
  "41-64" = 0.0100,
  "65+"   = 0.0180
)
person_years_by_age <- c(
  "18-40" = 2000,
  "41-64" = 1500,
  "65+"   = 500
)
risk_mult  <- c(standard = 1.0, high = 1.6)
risk_share <- c(standard = 0.65, high = 0.35)

design_adj$placebo_rate <-
  placebo_rate_by_age[as.character(design_adj$age_grp)]
design_adj$person_years <-
  person_years_by_age[as.character(design_adj$age_grp)] *
  risk_share[as.character(design_adj$risk_group)]
design_adj$true_rate <- with(
  design_adj,
  placebo_rate * risk_mult[as.character(risk_group)] *
    ifelse(arm == "vaccine", true_rr, 1)
)
design_adj$expected_cases <- design_adj$person_years * design_adj$true_rate
design_adj$cases <- rpois(nrow(design_adj), design_adj$expected_cases)

design_adj[, c(
  "age_grp",
  "arm",
  "risk_group",
  "person_years",
  "expected_cases",
  "cases"
)]

## ----exact-fit-adjusted-------------------------------------------------------
fit_adj <- ep_multi_shift(
  formula = cases ~ arm + risk_group,
  data = design_adj,
  offset = "person_years",
  offset_log = FALSE,
  strata = "age_grp",
  exact_vars = "arm",
  ref_levels = list(arm = "placebo", risk_group = "standard"),
  verbose = FALSE
)
fit_adj$exactparmest

## ----exact-ve-adjusted--------------------------------------------------------
rr_adj <- exp(fit_adj$exactparmest$Estimate)
rr_ci_adj <- exp(c(fit_adj$exactparmest$LowerCL, fit_adj$exactparmest$UpperCL))
ve_adj <- 1 - rr_adj
ve_ci_adj <- rev(1 - rr_ci_adj)

cat(sprintf(
  paste("Exact (adjusted for risk_group): RR = %.3f (95%% CI %.3f, %.3f)",
   "  VE = %.1f%% (95%% CI %.1f%%, %.1f%%)   p = %.4f\n"),
  rr_adj,
  rr_ci_adj[1],
  rr_ci_adj[2],
  100 * ve_adj,
  100 * ve_ci_adj[1],
  100 * ve_ci_adj[2],
  fit_adj$exactparmest$PValue
))

## ----cross-check-adjusted-----------------------------------------------------
fit_adj_net <- ep_network(
  formula = cases ~ arm + risk_group,
  data = design_adj,
  offset = "person_years",
  offset_log = FALSE,
  strata = "age_grp",
  exact_vars = "arm",
  ref_levels = list(arm = "placebo", risk_group = "standard"),
  verbose = FALSE
)
all.equal(
  fit_adj$exactparmest[, c("Estimate", "LowerCL", "UpperCL", "PValue")],
  fit_adj_net$exactparmest[, c("Estimate", "LowerCL", "UpperCL", "PValue")]
)

## ----glm-fit-adjusted---------------------------------------------------------
glm_adj <- glm(
  cases ~ arm + age_grp + risk_group + offset(log(person_years)),
  family = poisson(link = "log"),
  data = design_adj
)
summary(glm_adj)$coefficients

## ----closedform-refuses, error = TRUE-----------------------------------------
try({
ep_closed_form(
  formula = cases ~ arm + risk_group,
  data = design_adj,
  offset = "person_years",
  offset_log = FALSE,
  strata = "age_grp",
  ref_levels = list(arm = "placebo", risk_group = "standard"),
  verbose = FALSE
)
})

