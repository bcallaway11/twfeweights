# Changelog

## twfeweights 1.0.0

First CRAN release.

### Functionality

- Staggered adoption without covariates:
  [`twfe_weights()`](https://bcallaway11.github.io/twfeweights/reference/twfe_weights.md)
  recovers the weights that a TWFE regression places on each group-time
  average treatment effect, ATT(g,t), from the output of
  [`did::att_gt()`](https://bcallaway11.github.io/did/reference/att_gt.html).
  [`attO_weights()`](https://bcallaway11.github.io/twfeweights/reference/attO_weights.md)
  and
  [`att_simple_weights()`](https://bcallaway11.github.io/twfeweights/reference/att_simple_weights.md)
  give the weights behind the overall ATT^o and ATT^simple of Callaway
  and Sant’Anna (2021). All three support sampling weights, gaps between
  periods, and panels observed in only some periods.
- Covariates, two periods:
  [`two_period_reg_weights()`](https://bcallaway11.github.io/twfeweights/reference/two_period_reg_weights.md)
  and
  [`two_period_aipw_weights()`](https://bcallaway11.github.io/twfeweights/reference/two_period_aipw_weights.md)
  write a TWFE regression and AIPW, regression adjustment or inverse
  probability weighting as reweighting estimators and report covariate
  balance, following Caetano and Callaway (2026).
- Covariates, staggered adoption:
  [`implicit_twfe_weights()`](https://bcallaway11.github.io/twfeweights/reference/implicit_twfe_weights.md)
  and
  [`implicit_aipw_weights()`](https://bcallaway11.github.io/twfeweights/reference/implicit_aipw_weights.md)
  decompose the estimate into weighted group-time comparisons;
  [`twfe_cov_bal()`](https://bcallaway11.github.io/twfeweights/reference/twfe_cov_bal.md)
  and
  [`aipw_cov_bal()`](https://bcallaway11.github.io/twfeweights/reference/aipw_cov_bal.md)
  add balance statistics, with
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`ggtwfeweights()`](https://bcallaway11.github.io/twfeweights/reference/ggtwfeweights.md)
  methods.
- Balance statistics that can be applied to any weights:
  [`pooled_sd()`](https://bcallaway11.github.io/twfeweights/reference/pooled_sd.md),
  [`log_ratio_sd()`](https://bcallaway11.github.io/twfeweights/reference/log_ratio_sd.md),
  [`frac_treated_extreme()`](https://bcallaway11.github.io/twfeweights/reference/frac_treated_extreme.md)
  and
  [`effective_sample_size()`](https://bcallaway11.github.io/twfeweights/reference/effective_sample_size.md).

### Changes since the GitHub development version

- The package is now licensed under GPL-3 (previously MIT).
- Removed the unfinished `did_post_lasso()` and the unused `post_lasso`
  argument of
  [`two_period_aipw_weights()`](https://bcallaway11.github.io/twfeweights/reference/two_period_aipw_weights.md).
- Internal helpers are no longer exported: `gt_weights()`,
  `mp_weights_obj()`, `two_period_covs_obj()`,
  `mp_covariate_bal_summary_helper()`, `combine_twfe_weights_gt()`,
  `twfe_cov_bal_gt()` and `aipw_cov_bal_gt()`.
- Fewer dependencies: dplyr, tidyr, magrittr, rlang and DRDID are no
  longer required. caret is now required (rather than suggested),
  because
  [`implicit_twfe_weights()`](https://bcallaway11.github.io/twfeweights/reference/implicit_twfe_weights.md)
  needs it through BMisc.
- fix:
  [`implicit_twfe_weights()`](https://bcallaway11.github.io/twfeweights/reference/implicit_twfe_weights.md)
  works without covariates (`xformula = ~1` or `NULL`). Previously this
  crashed R. Without covariates its weights now match
  [`twfe_weights()`](https://bcallaway11.github.io/twfeweights/reference/twfe_weights.md).
- fix: the number of post-treatment periods is now the number of
  observed periods at or after `g`, not `max(t) - g + 1`. Weights were
  wrong when periods were skipped.
- fix:
  [`log_ratio_sd()`](https://bcallaway11.github.io/twfeweights/reference/log_ratio_sd.md)
  now returns the log ratio of the (weighted) sample standard
  deviations. Previously it was biased when the groups differed in size,
  and with weights it used the spread of `x * w` instead of the weighted
  spread of `x`. It returns `NA` when a standard deviation is not
  defined (e.g., a single treated unit), and the staggered-adoption
  balance summaries average it over the cells where it is defined; for
  [`aipw_cov_bal()`](https://bcallaway11.github.io/twfeweights/reference/aipw_cov_bal.md)
  it was previously not computed and reported as 0.
- fix: with estimation weights,
  [`frac_treated_extreme()`](https://bcallaway11.github.io/twfeweights/reference/frac_treated_extreme.md)
  now uses the weighted distribution of `x` instead of the distribution
  of `x * w` (unweighted results are unchanged).
  [`aipw_cov_bal()`](https://bcallaway11.github.io/twfeweights/reference/aipw_cov_bal.md)
  now computes it; previously it was reported as 0.
- fix:
  [`effective_sample_size()`](https://bcallaway11.github.io/twfeweights/reference/effective_sample_size.md)
  now applies Kish’s formula to the estimation weights times the
  sampling weights. Previously the sampling weights had no effect, so
  with sampling weights the effective sample size reported for TWFE
  ([`two_period_reg_weights()`](https://bcallaway11.github.io/twfeweights/reference/two_period_reg_weights.md),
  [`implicit_twfe_weights()`](https://bcallaway11.github.io/twfeweights/reference/implicit_twfe_weights.md))
  ignored them, while the one for AIPW and regression adjustment
  included them. Results without sampling weights, and all AIPW and
  regression adjustment results, are unchanged.
- fix:
  [`implicit_aipw_weights()`](https://bcallaway11.github.io/twfeweights/reference/implicit_aipw_weights.md)
  no longer warns once per group-time cell when `pscore_d_covs_formula`
  is left at its default.
- fix: in
  [`two_period_aipw_weights()`](https://bcallaway11.github.io/twfeweights/reference/two_period_aipw_weights.md)
  balance tables, covariates that are only in the propensity score are
  now named `<var>_<first period>` like the other covariates, and a
  covariate in both models is listed once.
- Arguments passed through `...` that are not used now give a warning
  instead of being silently ignored (e.g., `xformla`, the did package’s
  name for `xformula`).
- [`implicit_aipw_weights()`](https://bcallaway11.github.io/twfeweights/reference/implicit_aipw_weights.md)
  gains a `base_period` argument; only `"gmin1"` is supported, matching
  [`implicit_twfe_weights()`](https://bcallaway11.github.io/twfeweights/reference/implicit_twfe_weights.md).
- [`twfe_weights()`](https://bcallaway11.github.io/twfeweights/reference/twfe_weights.md),
  [`attO_weights()`](https://bcallaway11.github.io/twfeweights/reference/attO_weights.md)
  and
  [`att_simple_weights()`](https://bcallaway11.github.io/twfeweights/reference/att_simple_weights.md)
  now return their results visibly, so they print when called at the
  console.
- `two_period_reg_weights()$est` is now an unnamed number.
- Clearer error and warning messages, which name the function, the
  requirement and an alternative where there is one.
- New vignettes:
  [`vignette("twfe-weights")`](https://bcallaway11.github.io/twfeweights/articles/twfe-weights.md)
  and
  [`vignette("covariate-balance")`](https://bcallaway11.github.io/twfeweights/articles/covariate-balance.md).
  Every exported function now has examples, and the documentation
  describes what each function computes and returns.
