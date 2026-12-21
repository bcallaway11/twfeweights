## Submission summary

This is a new submission (twfeweights 1.0.0).

twfeweights computes the implicit weights behind difference-in-differences
estimators, with two periods or staggered treatment adoption:

- Without covariates: the weights that a two-way fixed effects (TWFE)
  regression places on each group-time average treatment effect (as in
  de Chaisemartin and D'Haultfoeuille, 2020), compared
  with the weights behind the overall average treatment effects of
  Callaway and Sant'Anna (2021).
- With covariates: TWFE regressions and AIPW, regression adjustment and
  inverse probability weighting estimators written as reweighting
  estimators, with diagnostics for how well the implied weights balance
  covariates, following Caetano and Callaway (2026).
- Balance statistics that apply to any weights (standardized differences,
  log ratio of standard deviations, fraction of treated units with extreme
  values, effective sample size), with summary and plot methods.

## Test environments

- Local: Ubuntu 26.04.1 LTS, R 4.6.2 (`R CMD check --as-cran`)
- GitHub Actions (`R CMD check --no-manual`), all Status: OK
  (0 errors | 0 warnings | 0 notes):
    - Ubuntu 26.04.1 LTS, R 4.6.2
    - Ubuntu 26.04.1 LTS, R-devel (2026-12-20 r91124)
    - Windows Server 2022 x64, R 4.6.2 (ucrt)
    - Windows Server 2022 x64, R-devel (2026-12-20 r91124 ucrt)
    - macOS Tahoe 26.7.3 (aarch64), R 4.6.2

## R CMD check results

`R CMD check --as-cran`: 0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Brantly Callaway <brantly.callaway@uga.edu>'
  New submission

  This is a new submission.

## Downstream dependencies

There are currently no downstream dependencies for this package.
