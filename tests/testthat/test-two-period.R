# =============================================================================
# Title: Tests: two periods
# Description: Two-period TWFE, AIPW, RA and IPW weights reproduce feols and
#   did::att_gt(); covariate balance output; input validation errors.
# Author: Brant Callaway
# Last update: 2026-12-18
# Date created: 2024-07-08
# =============================================================================

library(testthat)
library(twfeweights)
library(causaldata)

data(castle, package = "causaldata")
castle <- as.data.frame(castle)
this_df <- subset(castle, year %in% c(2000, 2010))
this_df$G <- BMisc::get_group(this_df, "sid", tname = "year", treatname = "post")


test_that("Two period regression, base case", {
  reg_res <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    data = this_df
  )

  twfe_res <- fixest::feols(l_homicide ~ post + l_police | sid + year, data = this_df)

  expect_equal(
    unname(reg_res$est),
    unname(coef(twfe_res)[1])
  )
})

test_that("Two period regression, sampling weights", {
  reg_res <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    data = this_df,
    weightsname = "popwt"
  )

  twfe_res <- fixest::feols(l_homicide ~ post + l_police | sid + year, data = this_df, weights = this_df$popwt)

  expect_equal(
    unname(reg_res$est),
    unname(coef(twfe_res)[1])
  )
})

test_that("Two period AIPW, base case", {
  aipw_res <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    data = this_df
  )

  csdid_res <- suppressWarnings(did::att_gt(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformla = ~l_police,
    data = this_df
  ))

  expect_equal(
    unname(aipw_res$est),
    unname(csdid_res$att)
  )
})

test_that("Two period AIPW, sampling weights", {
  aipw_res <- suppressWarnings(two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    data = this_df,
    weightsname = "popwt"
  ))

  csdid_res <- suppressWarnings(did::att_gt(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformla = ~l_police,
    data = this_df,
    weightsname = "popwt"
  ))

  expect_equal(
    unname(aipw_res$est),
    unname(csdid_res$att)
  )
})

test_that("Two period regression adjustment, base case", {
  aipw_res <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    pscore_formula = ~1,
    data = this_df
  )

  csdid_res <- suppressWarnings(did::att_gt(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformla = ~l_police,
    data = this_df,
    est_method = "reg"
  ))

  expect_equal(
    unname(aipw_res$est),
    unname(csdid_res$att)
  )
})

test_that("Two period regression adjustment, sampling weights", {
  aipw_res <- suppressWarnings(two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    pscore_formula = ~1,
    data = this_df,
    weightsname = "popwt"
  ))

  csdid_res <- suppressWarnings(did::att_gt(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformla = ~l_police,
    data = this_df,
    weightsname = "popwt",
    est_method = "reg"
  ))

  expect_equal(
    unname(aipw_res$est),
    unname(csdid_res$att)
  )
})

test_that("Two period inverse pscore weighting, base case", {
  aipw_res <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~1,
    pscore_formula = ~l_police,
    data = this_df
  )

  ipw_res <- suppressWarnings(did::att_gt(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformla = ~l_police,
    data = this_df,
    est_method = "ipw"
  ))

  expect_equal(
    unname(aipw_res$est),
    unname(ipw_res$att)
  )
})

test_that("Two period inverse pscore weighting, sampling weights", {
  aipw_res <- suppressWarnings(two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~1,
    pscore_formula = ~l_police,
    data = this_df,
    weightsname = "popwt"
  ))

  ipw_res <- suppressWarnings(did::att_gt(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformla = ~l_police,
    data = this_df,
    weightsname = "popwt",
    est_method = "ipw"
  ))

  expect_equal(
    unname(aipw_res$est),
    unname(ipw_res$att)
  )
})

test_that("Covariate arguments to aipw work the same for ~1 and NULL", {
  res1 <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~1,
    data = this_df
  )

  res2 <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = NULL,
    data = this_df
  )

  expect_equal(
    unname(res1$est),
    unname(res2$est)
  )

  res3 <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    d_covs_formula = ~1,
    data = this_df
  )

  res4 <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    d_covs_formula = NULL,
    data = this_df
  )

  expect_equal(
    unname(res3$est),
    unname(res4$est)
  )

  res5 <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    pscore_formula = ~1,
    data = this_df
  )

  res6 <- suppressWarnings(two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    pscore_formula = NULL,
    data = this_df
  ))

  expect_equal(
    unname(res5$est),
    unname(res6$est)
  )

  res7 <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    pscore_d_covs_formula = ~1,
    data = this_df
  )

  # NULL is treated as ~1, with a warning
  res8 <- suppressWarnings(two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    pscore_d_covs_formula = NULL,
    data = this_df
  ))

  expect_equal(
    unname(res7$est),
    unname(res8$est)
  )
})

# ---------------------------------------------------------------------------
# Tests for balance covariate consistency between TWFE and AIPW
# ---------------------------------------------------------------------------
# Add a synthetic 4-level region factor to the test data
this_df$region <- as.factor(c("Northeast", "South", "Midwest", "West")[(this_df$sid %% 4) + 1])
min_t <- min(this_df$year)

test_that("AIPW balance includes all factor levels when xformula has a factor", {
  aipw_res <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~region,
    data = this_df
  )

  balance_covs <- aipw_res$cov_balance_df$covariate
  # region is time-invariant, so no period suffix is appended
  expected <- paste0("region", c("Midwest", "Northeast", "South", "West"))
  expect_true(all(expected %in% balance_covs))
})

test_that("TWFE and AIPW balance covariate names match for time-varying continuous covariate", {
  # TWFE: xformula is time-varying -> balance gets d_x and x_min_t automatically
  twfe_res <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    data = this_df
  )

  # AIPW: xformula for pre-period level, d_covs_formula for the change
  aipw_res <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    d_covs_formula = ~l_police,
    data = this_df
  )

  expect_setequal(
    twfe_res$cov_balance_df$covariate,
    aipw_res$cov_balance_df$covariate
  )
})

test_that("TWFE and AIPW balance covariate names match for factor covariate", {
  # TWFE: factor is balance-only via extra_balance_vars_formula (all levels via -1)
  twfe_res <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~1,
    extra_balance_vars_formula = ~region,
    data = this_df
  )

  # AIPW: factor in xformula; balance rebuilt with all levels after fix
  aipw_res <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~region,
    data = this_df
  )

  expect_setequal(
    twfe_res$cov_balance_df$covariate,
    aipw_res$cov_balance_df$covariate
  )
})

test_that("TWFE and AIPW balance covariate names match for both continuous and factor covariates", {
  # TWFE: l_police is time-varying (xformula), region is balance-only (extra_balance_vars_formula)
  twfe_res <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    extra_balance_vars_formula = ~region,
    data = this_df
  )

  # AIPW: l_police in both xformula (for pre-period level) and d_covs_formula (for change);
  # region in xformula for all factor levels
  aipw_res <- two_period_aipw_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~ l_police + region,
    d_covs_formula = ~l_police,
    data = this_df
  )

  expect_setequal(
    twfe_res$cov_balance_df$covariate,
    aipw_res$cov_balance_df$covariate
  )
})

test_that("Covariate arguments to reg functions work the same for ~1 and NULL", {
  res1 <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~1,
    time_invariant_x_formula = ~l_police,
    data = this_df
  )

  res2 <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = NULL,
    time_invariant_x_formula = ~l_police,
    data = this_df
  )

  expect_equal(
    unname(res1$est),
    unname(res2$est)
  )

  res3 <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    time_invariant_x_formula = ~1,
    data = this_df
  )

  res4 <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    time_invariant_x_formula = NULL,
    data = this_df
  )

  expect_equal(
    unname(res3$est),
    unname(res4$est)
  )

  res5 <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    extra_balance_vars_formula = ~1,
    data = this_df
  )

  res6 <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    extra_balance_vars_formula = NULL,
    data = this_df
  )

  expect_equal(
    unname(res5$est),
    unname(res6$est)
  )

  res7 <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    extra_balance_d_vars_formula = ~1,
    data = this_df
  )

  res8 <- two_period_reg_weights(
    yname = "l_homicide",
    tname = "year",
    idname = "sid",
    gname = "G",
    xformula = ~l_police,
    extra_balance_d_vars_formula = NULL,
    data = this_df
  )

  expect_equal(
    unname(res7$est),
    unname(res8$est)
  )
})

# ---------------------------------------------------------------------------
# Input validation
# ---------------------------------------------------------------------------

test_that("two_period_reg_weights errors on more than two time periods", {
  expect_error(
    two_period_reg_weights(
      yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
      xformula = ~l_police, data = castle
    ),
    "requires exactly two time periods"
  )
})

test_that("two_period_aipw_weights errors on more than two time periods", {
  expect_error(
    two_period_aipw_weights(
      yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
      xformula = ~l_police, data = castle
    ),
    "requires exactly two time periods"
  )
})

test_that("two_period_reg_weights errors on more than two groups", {
  # Artificially create three distinct groups in a two-period dataset
  three_group_df <- this_df
  treated_ids <- unique(three_group_df$sid[three_group_df$G != 0])
  half <- length(treated_ids) %/% 2
  three_group_df$G[three_group_df$sid %in% treated_ids[seq_len(half)]] <- 2000
  three_group_df$G[three_group_df$sid %in% treated_ids[(half + 1):length(treated_ids)]] <- 2005
  expect_error(
    two_period_reg_weights(
      yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
      xformula = ~l_police, data = three_group_df
    ),
    "requires exactly two groups"
  )
})

test_that("two_period_reg_weights errors on unbalanced panel", {
  # Drop one row to create an unbalanced panel
  unbalanced_df <- this_df[-1, ]
  expect_error(
    two_period_reg_weights(
      yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
      xformula = ~l_police, data = unbalanced_df
    ),
    "balanced panel"
  )
})

test_that("two_period_reg_weights errors on time-varying sampling weights", {
  # Modify weights in one period to make them time-varying
  bad_wt_df <- this_df
  bad_wt_df$popwt_vary <- bad_wt_df$popwt
  min_yr <- min(bad_wt_df$year)
  bad_wt_df$popwt_vary[bad_wt_df$year == min_yr] <-
    bad_wt_df$popwt_vary[bad_wt_df$year == min_yr] * 1.1
  expect_error(
    two_period_reg_weights(
      yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
      xformula = ~l_police, data = bad_wt_df, weightsname = "popwt_vary"
    ),
    "constant over time within each unit"
  )
})

# ---------------------------------------------------------------------------
# Output structure
# ---------------------------------------------------------------------------

test_that("two_period_reg_weights returns a two_period_covs_obj with expected fields", {
  reg_res <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df
  )

  expect_s3_class(reg_res, "two_period_covs_obj")
  expect_true(all(c("est", "weights", "dy", "D", "cov_balance_df", "ess") %in% names(reg_res)))
  expect_true(is.numeric(reg_res$est))
  expect_true(is.numeric(reg_res$weights))
  expect_s3_class(reg_res$cov_balance_df, "data.frame")
})

test_that("two_period_aipw_weights returns a two_period_covs_obj with expected fields", {
  aipw_res <- two_period_aipw_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df
  )

  expect_s3_class(aipw_res, "two_period_covs_obj")
  expect_true(all(c("est", "weights", "dy", "D", "cov_balance_df", "ess") %in% names(aipw_res)))
  expect_true(is.numeric(aipw_res$est))
  expect_s3_class(aipw_res$cov_balance_df, "data.frame")
})

test_that("cov_balance_df has expected columns", {
  reg_res <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df
  )

  expected_cols <- c(
    "covariate", "unweighted_treat", "unweighted_untreat",
    "unweighted_diff", "weighted_treat", "weighted_untreat", "weighted_diff", "sd"
  )
  expect_true(all(expected_cols %in% colnames(reg_res$cov_balance_df)))
})

test_that("first row of cov_balance_df is the outcome variable (differenced)", {
  reg_res <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df
  )

  expect_equal(reg_res$cov_balance_df$covariate[1], "d_l_homicide")
})

# ---------------------------------------------------------------------------
# Weight properties
# ---------------------------------------------------------------------------

test_that("regression weights are normalized: treated and untreated each average to 1", {
  reg_res <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df
  )

  treated_mean_wt <- mean(reg_res$weights[reg_res$D == 1])
  untreated_mean_wt <- mean(reg_res$weights[reg_res$D == 0])

  expect_equal(treated_mean_wt, 1, tolerance = 1e-6)
  expect_equal(untreated_mean_wt, 1, tolerance = 1e-6)
})

test_that("weights and D vectors have same length", {
  reg_res <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df
  )
  expect_equal(length(reg_res$weights), length(reg_res$D))
})

test_that("ESS is between 1 and number of control units", {
  reg_res <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df
  )

  n_control <- sum(reg_res$D == 0)
  expect_true(reg_res$ess >= 1)
  expect_true(reg_res$ess <= n_control + 1e-6)
})

# ---------------------------------------------------------------------------
# Balance table behavior
# ---------------------------------------------------------------------------

test_that("extra_balance_vars_formula adds rows to cov_balance_df without changing estimate", {
  reg_base <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df
  )

  reg_extra <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df,
    extra_balance_vars_formula = ~l_prisoner
  )

  expect_equal(unname(reg_base$est), unname(reg_extra$est))
  expect_gt(nrow(reg_extra$cov_balance_df), nrow(reg_base$cov_balance_df))
  expect_true(any(grepl("l_prisoner", reg_extra$cov_balance_df$covariate)))
})

test_that("balance_d_vars_post = TRUE reports post-period level; FALSE reports change", {
  reg_post <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df,
    extra_balance_d_vars_formula = ~l_prisoner,
    balance_d_vars_post = TRUE
  )

  reg_change <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df,
    extra_balance_d_vars_formula = ~l_prisoner,
    balance_d_vars_post = FALSE
  )

  max_yr <- max(this_df$year)
  expect_true(any(grepl(paste0("l_prisoner_", max_yr), reg_post$cov_balance_df$covariate)))
  expect_true(any(grepl("d_l_prisoner", reg_change$cov_balance_df$covariate)))
  # Estimate unchanged regardless of balance reporting option
  expect_equal(unname(reg_post$est), unname(reg_change$est))
})

# ---------------------------------------------------------------------------
# Helper function unit tests
# ---------------------------------------------------------------------------

test_that("pooled_sd returns positive scalar", {
  x <- c(1.2, 3.4, 5.6, 7.8, 2.1, 4.3, 6.5, 8.7)
  d_ind <- c(1, 1, 1, 1, 0, 0, 0, 0)
  result <- pooled_sd(x, d_ind)
  expect_true(is.numeric(result) && length(result) == 1)
  expect_true(result > 0)
})

test_that("pooled_sd equals common within-group sd for equal-variance groups", {
  # Both groups have the same spread (shift by 10, same variance).
  # pooled_sd uses population (biased) weighted variance internally, then pools
  # with (n-1) weights, so the result is sqrt(population_var) = sqrt(mean((0:3 - 1.5)^2)).
  x <- c(10, 11, 12, 13, 20, 21, 22, 23)
  d_ind <- c(rep(1, 4), rep(0, 4))
  result <- pooled_sd(x, d_ind)
  expected <- sqrt(mean((0:3 - mean(0:3))^2))
  expect_equal(result, expected, tolerance = 1e-6)
})

test_that("effective_sample_size equals n for uniform weights", {
  n <- 50
  ess <- effective_sample_size(rep(1, n))
  expect_equal(ess, n, tolerance = 1e-6)
})

test_that("effective_sample_size is lower for concentrated weights", {
  n <- 50
  ess_uniform <- effective_sample_size(rep(1, n))
  ess_concentrated <- effective_sample_size(c(n, rep(0.01, n - 1)))
  expect_gt(ess_uniform, ess_concentrated)
})

test_that("two-period functions report unused arguments in ...", {
  expect_warning(
    two_period_reg_weights(
      yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
      xformla = ~l_police, data = this_df
    ),
    "ignores these arguments: `xformla`"
  )
  expect_warning(
    two_period_aipw_weights(
      yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
      xformula = ~l_police, est_method = "reg", data = this_df
    ),
    "`est_method`"
  )
})

test_that("propensity-score-only covariates are named and added once", {
  # IPW: covariate only in the propensity score, named like other levels
  ipw <- two_period_aipw_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~1, pscore_formula = ~l_police, data = this_df
  )
  expect_equal(ipw$cov_balance_df$covariate, c("d_l_homicide", "l_police_2000"))
  # a covariate in both models appears once in the balance table
  aipw <- two_period_aipw_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~ l_police + unemployrt, pscore_formula = ~l_police,
    data = this_df
  )
  expect_false(anyDuplicated(aipw$cov_balance_df$covariate) > 0)
})

test_that("two-period weights include sampling weights and have mean one by group", {
  df <- this_df
  set.seed(2)
  sw <- runif(length(unique(df$sid)), 0.5, 3)
  df$w <- sw[match(df$sid, sort(unique(df$sid)))]
  tw <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = df, weightsname = "w"
  )
  ra <- two_period_aipw_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, pscore_formula = ~1, data = df, weightsname = "w"
  )
  for (o in list(tw, ra)) {
    expect_equal(mean(o$weights[o$D == 1]), 1)
    expect_equal(mean(o$weights[o$D == 0]), 1)
    expect_equal(
      mean(o$weights[o$D == 1] * o$dy[o$D == 1]) - mean(o$weights[o$D == 0] * o$dy[o$D == 0]),
      o$est
    )
  }
})

test_that("effective_sample_size uses estimation x sampling weights", {
  set.seed(99)
  ew <- runif(40, 0.2, 3)
  sw <- runif(40, 0.5, 2)
  a <- ew * sw
  expect_equal(effective_sample_size(ew, sw), sum(a)^2 / sum(a^2))
  # same as passing weights that already include the sampling weights
  expect_equal(effective_sample_size(ew, sw), effective_sample_size(a))
  # equal estimation weights: the effective sample size of the sampling weights
  expect_equal(effective_sample_size(rep(2, 40), sw), sum(sw)^2 / sum(sw^2))
  # n / (variance of the mean-one weights + 1), with divisor n
  a1 <- a / mean(a)
  expect_equal(effective_sample_size(ew, sw), 40 / (mean((a1 - 1)^2) + 1))
})

test_that("frac_treated_extreme returns NA for binary covariate", {
  x <- c(1, 1, 0, 0, 1, 0, 1, 0)
  d_ind <- c(1, 1, 1, 1, 0, 0, 0, 0)
  expect_true(is.na(frac_treated_extreme(x, d_ind)))
})

test_that("frac_treated_extreme is in [0, 1] for continuous covariate", {
  x <- c(1.2, 3.4, 5.6, 7.8, 2.1, 4.3, 6.5, 8.7)
  d_ind <- c(1, 1, 1, 1, 0, 0, 0, 0)
  result <- frac_treated_extreme(x, d_ind)
  expect_true(is.numeric(result) && result >= 0 && result <= 1)
})

test_that("log_ratio_sd returns numeric scalar", {
  x <- c(1.2, 3.4, 5.6, 7.8, 2.1, 4.3, 6.5, 8.7)
  d_ind <- c(1, 1, 1, 1, 0, 0, 0, 0)
  result <- log_ratio_sd(x, d_ind)
  expect_true(is.numeric(result) && length(result) == 1)
})

test_that("log_ratio_sd is 0 for equal-variance groups", {
  x <- c(10, 11, 12, 13, 20, 21, 22, 23)
  d_ind <- c(rep(1, 4), rep(0, 4))
  result <- log_ratio_sd(x, d_ind)
  expect_equal(result, 0, tolerance = 1e-6)
})

test_that("log_ratio_sd matches sample sds with unequal group sizes", {
  # previously each sd was scaled by sqrt(n - 1), biasing the statistic by
  # 0.5 * log((n1 - 1) / (n0 - 1)) when group sizes differ
  set.seed(123)
  D <- rep(c(1, 0), times = c(20, 80))
  x <- rnorm(100, sd = 1 + D)
  expect_equal(log_ratio_sd(x, D), log(sd(x[D == 1])) - log(sd(x[D == 0])))
})

test_that("log_ratio_sd uses weighted sds of x, not sds of x * w", {
  set.seed(456)
  D <- rep(c(1, 0), times = c(30, 70))
  x <- rnorm(100, mean = 5)
  ew <- runif(100, 0.5, 2)
  sw <- runif(100, 0.5, 2)
  wsd <- function(x, w) sqrt(stats::cov.wt(matrix(x), wt = w / sum(w))$cov[1, 1])
  w <- ew * sw
  expected <- log(wsd(x[D == 1], w[D == 1])) - log(wsd(x[D == 0], w[D == 0]))
  expect_equal(log_ratio_sd(x, D, est_weights = ew, sampling_weights = sw), expected)
  # only the product of the weights matters, and not its scale
  expect_equal(log_ratio_sd(x, D, est_weights = 3 * w), expected)
  # shifting x does not change the spread (the old version used x * w)
  expect_equal(log_ratio_sd(x + 100, D, est_weights = ew, sampling_weights = sw), expected)
})

test_that("frac_treated_extreme matches the Imbens-Rubin definition", {
  set.seed(789)
  D <- rep(c(1, 0), times = c(40, 60))
  x <- round(rnorm(100, mean = D), 1) # rounded, so there are ties
  # unweighted: quantiles of the untreated ecdf (type 1), then
  # 1 - F_1(uq) + F_1(lq)
  uq <- quantile(x[D == 0], 0.975, type = 1, names = FALSE)
  lq <- quantile(x[D == 0], 0.025, type = 1, names = FALSE)
  F1 <- ecdf(x[D == 1])
  expect_equal(frac_treated_extreme(x, D), 1 - F1(uq) + F1(lq))
})

test_that("frac_treated_extreme uses the weighted distribution of x, not of x * w", {
  set.seed(321)
  D <- rep(c(1, 0), times = c(30, 70))
  x <- rnorm(100, mean = 5 + D)
  # integer weights act like repeating each unit
  w <- sample(1:4, 100, replace = TRUE)
  rep_idx <- rep(seq_along(x), times = w)
  expected <- frac_treated_extreme(x[rep_idx], D[rep_idx])
  expect_equal(frac_treated_extreme(x, D, est_weights = w), expected)
  expect_equal(frac_treated_extreme(x, D, sampling_weights = w), expected)
  # only the product of the weights matters, and not its scale
  ew <- runif(100, 0.5, 2)
  sw <- runif(100, 0.5, 2)
  expect_equal(
    frac_treated_extreme(x, D, est_weights = ew, sampling_weights = sw),
    frac_treated_extreme(x, D, est_weights = 5 * ew * sw)
  )
  # shifting x does not change the result (the old version used x * w)
  expect_equal(
    frac_treated_extreme(x + 100, D, est_weights = ew, sampling_weights = sw),
    frac_treated_extreme(x, D, est_weights = ew, sampling_weights = sw)
  )
})

test_that("log_ratio_sd is NA when a standard deviation is not defined", {
  expect_true(is.na(log_ratio_sd(c(1, 2, 3, 4), c(1, 0, 0, 0)))) # one treated unit
  expect_true(is.na(log_ratio_sd(c(1, 1, 3, 4), c(1, 1, 0, 0)))) # constant in a group
})

# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

test_that("ggtwfeweights returns a ggplot for two_period_covs_obj", {
  reg_res <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df
  )
  p <- ggtwfeweights(reg_res)
  expect_s3_class(p, "ggplot")
})

test_that("ggtwfeweights with plot_outcome = TRUE includes outcome row in data", {
  reg_res <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~l_police, data = this_df
  )
  p_with <- ggtwfeweights(reg_res, plot_outcome = TRUE)
  p_without <- ggtwfeweights(reg_res, plot_outcome = FALSE)
  expect_s3_class(p_with, "ggplot")
  expect_s3_class(p_without, "ggplot")
  expect_gt(nrow(p_with$data), nrow(p_without$data))
})

# ---------------------------------------------------------------------------
# Covariate balance properties of the implicit weights (Caetano and Callaway)
# ---------------------------------------------------------------------------

# AIPW (and RA) weights balance every covariate in the outcome model exactly,
# levels and changes. TWFE weights balance the changes in the time-varying
# covariates exactly, but not their levels.
check_balance_properties <- function(weightsname = NULL) {
  aipw_res <- suppressWarnings(two_period_aipw_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~ l_police + unemployrt, d_covs_formula = ~l_police,
    data = this_df, weightsname = weightsname
  ))
  aipw_bal <- aipw_res$cov_balance_df
  aipw_model_covs <- c("d_l_police", "l_police_2000", "unemployrt_2000")
  expect_true(all(aipw_model_covs %in% aipw_bal$covariate))
  expect_equal(aipw_bal$weighted_diff[aipw_bal$covariate %in% aipw_model_covs],
    rep(0, 3),
    tolerance = 1e-10
  )

  reg_res <- two_period_reg_weights(
    yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
    xformula = ~ l_police + unemployrt, data = this_df, weightsname = weightsname
  )
  reg_bal <- reg_res$cov_balance_df
  changes <- c("d_l_police", "d_unemployrt")
  levels <- c("l_police_2000", "unemployrt_2000")
  expect_equal(reg_bal$weighted_diff[reg_bal$covariate %in% changes],
    rep(0, 2),
    tolerance = 1e-10
  )
  # levels are not balanced by TWFE (the point of the diagnostic)
  expect_true(all(abs(reg_bal$weighted_diff[reg_bal$covariate %in% levels]) > 1e-3))
}

test_that("AIPW weights balance model covariates; TWFE weights balance changes only", {
  check_balance_properties()
})

test_that("AIPW weights balance model covariates; TWFE weights balance changes only, sampling weights", {
  check_balance_properties(weightsname = "popwt")
})
