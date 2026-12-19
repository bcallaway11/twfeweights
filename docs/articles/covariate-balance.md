# Covariates: Implicit Weights and Covariate Balance

When parallel trends holds only conditional on covariates, researchers
often add the covariates to a TWFE regression. Caetano and Callaway
(2026) show that the TWFE coefficient can then be written as a
reweighting estimator: a weighted comparison of changes in outcomes
between treated and untreated units. The implicit weights balance the
covariates that enter the regression in the form they enter it (for
example, the change in a time-varying covariate), but not other
functions of them, such as their levels. If parallel trends depends on
covariates that the weights do not balance, the TWFE estimate can be
biased even when treatment effects are the same for everyone.

This suggests a diagnostic: compute the implicit weights and check how
well they balance the covariates that parallel trends is thought to
depend on. The same diagnostic applies to augmented inverse probability
weighting (AIPW) and regression adjustment, whose implicit weights
balance every covariate in the outcome model.

The example follows the application in Caetano and Callaway (2026): the
effect of stand-your-ground laws on homicides (Cheng and Hoekstra,
2013), using a state-level panel for 2000-2010 from the `causaldata`
package.

``` r
library(twfeweights)
data(castle, package = "causaldata")
castle <- as.data.frame(castle)
```

## Two periods

With two periods, take 2000 (before any state adopted a law) and 2010.
The group variable is 0 for states that had not adopted by 2010 and 2010
for those that had.

``` r
castle2 <- subset(castle, year %in% c(2000, 2010))
castle2$G <- BMisc::get_group(castle2, "sid", tname = "year", treatname = "post")
```

### TWFE regression

With two periods, a TWFE regression with time-varying covariates is a
regression of the change in log homicides on the treatment indicator and
the change in the covariates.
[`two_period_reg_weights()`](https://bcallaway11.github.io/twfeweights/reference/two_period_reg_weights.md)
returns its coefficient, the implicit weights and a balance table:

``` r
tw <- two_period_reg_weights(
  yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
  xformula = ~ l_police + unemployrt, data = castle2
)
tw$est
#> [1] 0.1218008
tw$cov_balance_df[, c("covariate", "unweighted_diff", "weighted_diff")]
#>         covariate unweighted_diff weighted_diff
#> 1    d_l_homicide     0.118358801  1.218008e-01
#> 2      d_l_police    -0.006490046 -1.040834e-17
#> 3    d_unemployrt     0.078160863 -3.552714e-15
#> 4   l_police_2000     0.034479255  2.800713e-02
#> 5 unemployrt_2000     0.362725820  3.609457e-01
```

The first row is the outcome; its weighted difference is the TWFE
estimate. The weights balance the *changes* in police and unemployment
exactly, but the 2000 *levels* stay about as unbalanced as before
weighting. If trends in homicides depend on the level of these
covariates, TWFE does not adjust for it.
[`ggtwfeweights()`](https://bcallaway11.github.io/twfeweights/reference/ggtwfeweights.md)
plots standardized differences (differences divided by the pooled
standard deviation, see
[`pooled_sd()`](https://bcallaway11.github.io/twfeweights/reference/pooled_sd.md)):

``` r
ggtwfeweights(tw)
```

![](covariate-balance_files/figure-html/unnamed-chunk-5-1.png)

### AIPW and regression adjustment

[`two_period_aipw_weights()`](https://bcallaway11.github.io/twfeweights/reference/two_period_aipw_weights.md)
does the same for AIPW. The outcome model below includes the 2000 levels
of both covariates and the change in police; setting
`pscore_formula = ~1` and `pscore_d_covs_formula = ~1` (no covariates in
the propensity score) gives regression adjustment.

``` r
ra <- two_period_aipw_weights(
  yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
  xformula = ~ l_police + unemployrt, d_covs_formula = ~l_police,
  pscore_formula = ~1, pscore_d_covs_formula = ~1, data = castle2
)
ra$est
#> [1] 0.1216572
ra$cov_balance_df[, c("covariate", "unweighted_diff", "weighted_diff")]
#>         covariate unweighted_diff weighted_diff
#> 1    d_l_homicide     0.118358801  1.216572e-01
#> 2      d_l_police    -0.006490046  6.158268e-17
#> 3   l_police_2000     0.034479255  0.000000e+00
#> 4 unemployrt_2000     0.362725820 -1.776357e-15
```

Every covariate in the outcome model is balanced exactly, in levels and
in changes. The `weightsname` argument adds sampling weights, and
`extra_balance_vars_formula` reports balance for covariates that are not
in the model.

``` r
ggtwfeweights(ra)
```

![](covariate-balance_files/figure-html/unnamed-chunk-7-1.png)

Two further diagnostics are worth reporting alongside balance. The `ess`
element is the effective sample size of the comparison group under the
implicit weights (see
[`effective_sample_size()`](https://bcallaway11.github.io/twfeweights/reference/effective_sample_size.md)):
the more the weights are concentrated on a few units, the smaller it is.
Out of 29 untreated states:

``` r
c(TWFE = tw$ess, regression_adjustment = ra$ess)
#>                  TWFE regression_adjustment 
#>              28.96760              24.28676
```

And `ggtwfeweights(..., plot_relative_to_target = TRUE)` shows whether
the weights also move the treated group away from its own covariate
distribution.

## Staggered adoption

States adopted stand-your-ground laws in different years, so the full
panel has staggered adoption. The group variable is now the first year a
state is treated (0 if never treated in the sample).

``` r
castle$G <- BMisc::get_group(castle, "sid", tname = "year", treatname = "post")
table(castle$G[castle$year == 2000])
#> 
#>    0 2006 2007 2008 2009 2010 
#>   29    1   13    4    2    1
```

### TWFE regression

[`implicit_twfe_weights()`](https://bcallaway11.github.io/twfeweights/reference/implicit_twfe_weights.md)
decomposes the TWFE coefficient into weighted comparisons between each
treated group and the never-treated group in each year. With
`base_period = "gmin1"`, each comparison uses the year before the group
was first treated as its base period, as in
`did::att_gt(base_period = "universal")`.

``` r
twm <- implicit_twfe_weights(
  yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
  xformula = ~ l_police + unemployrt, base_period = "gmin1", data = castle
)
twm$est
#> [1] 0.07016711
coef(fixest::feols(l_homicide ~ post + l_police + unemployrt | sid + year,
  data = castle
))["post"]
#>       post 
#> 0.07016711
```

[`summary()`](https://rdrr.io/r/base/summary.html) splits the estimate.
`alpha post only` is the part that comes from post-treatment
comparisons; `pta violations bias` is the part that comes from
pre-treatment comparisons, which should be close to zero if parallel
trends holds before treatment. Here most of the TWFE estimate comes from
pre-treatment comparisons. `ess` counts effective comparison
state-cells: the number of post-treatment cells times the average
effective sample size of the comparison group in each cell (see
[`?summary.decomposed_twfe`](https://bcallaway11.github.io/twfeweights/reference/summary.decomposed_twfe.md)),
so it is larger than the number of never-treated states.
[`summary()`](https://rdrr.io/r/base/summary.html) also returns the
decomposition, one row per group and year, with groups and years
numbered 1, 2, … (so group 7 is the states first treated in 2006); the
post-treatment rows are:

``` r
s <- summary(twm)
#> alpha twfe:           0.0702 
#> alpha decomp:         0.0701 
#> alpha post only:      0.0181 
#> pta violations bias:  0.052 
#> remainders:           1e-04 
#> ess:                  434.8558 
#> 
#> summary of twfe decomposition
s[s$post == 1, ]
#>    group time.period post twfe_att_gt alpha_weight
#> 7      7           7    1  0.21988867  0.021197934
#> 8      7           8    1  0.29647683  0.012803579
#> 9      7           9    1  0.26806902  0.010140467
#> 10     7          10    1  0.26161811  0.008634515
#> 11     7          11    1  0.23254743  0.007865982
#> 19     8           8    1  0.05291384  0.202674445
#> 20     8           9    1 -0.04494065  0.170326525
#> 21     8          10    1  0.02096033  0.152686585
#> 22     8          11    1 -0.01922117  0.144919050
#> 31     9           9    1 -0.20997556  0.063956280
#> 32     9          10    1  0.12288672  0.059049469
#> 33     9          11    1  0.01162889  0.056685254
#> 43    10          10    1  0.22395403  0.035259440
#> 44    10          11    1  0.03311486  0.033870772
#> 55    11          11    1 -0.21070216  0.019929701
```

[`twfe_cov_bal()`](https://bcallaway11.github.io/twfeweights/reference/twfe_cov_bal.md)
adds balance statistics for any covariates, which are averaged over time
within each state first.
[`summary()`](https://rdrr.io/r/base/summary.html) then reports them
averaged over post-treatment cells (one row per covariate), and
[`ggtwfeweights()`](https://bcallaway11.github.io/twfeweights/reference/ggtwfeweights.md)
plots the standardized differences:

``` r
twm <- twfe_cov_bal(twm, ~ l_police + unemployrt + poverty + l_income)
bal <- summary(twm)
#> alpha twfe:           0.0702 
#> alpha decomp:         0.0701 
#> alpha post only:      0.0181 
#> pta violations bias:  0.052 
#> remainders:           1e-04 
#> ess:                  434.8558 
#> 
#> summary of twfe covariate balance:
round(bal[, c("unweighted_diff", "weighted_diff", "sd")], 3)
#>                 unweighted_diff weighted_diff    sd
#> mean_l_police             0.046         0.045 0.193
#> mean_unemployrt           0.477         0.469 0.979
#> mean_poverty              3.101         3.110 2.430
#> mean_l_income            -0.163        -0.163 0.125
ggtwfeweights(twm)
```

![](covariate-balance_files/figure-html/unnamed-chunk-12-1.png)

### Regression adjustment

[`implicit_aipw_weights()`](https://bcallaway11.github.io/twfeweights/reference/implicit_aipw_weights.md)
estimates the overall average treatment effect on the treated,
$`ATT^o`$, by AIPW or regression adjustment for each group and
post-treatment year, and combines them as in Callaway and Sant’Anna
(2021). With few states in each timing group, the propensity score is
hard to estimate, so regression adjustment is a natural choice here.
Covariates in `xformula` enter through their level in the base period
($`g-1`$), as in
[`did::att_gt()`](https://bcallaway11.github.io/did/reference/att_gt.html);
`d_covs_formula` adds their change since the base period.

``` r
ram <- implicit_aipw_weights(
  yname = "l_homicide", tname = "year", idname = "sid", gname = "G",
  xformula = ~ l_police + unemployrt, d_covs_formula = ~ l_police + unemployrt,
  pscore_formula = ~1, pscore_d_covs_formula = ~1, data = castle
)
ram$est
#> [1] 0.1051381
```

Without `d_covs_formula`, the estimate equals
[`did::att_gt()`](https://bcallaway11.github.io/did/reference/att_gt.html)
with the same covariates and `est_method = "reg"`, aggregated with
`did::aggte(type = "group")`.

``` r
ram <- aipw_cov_bal(ram, ~ l_police + unemployrt + poverty + l_income)
bal_ra <- summary(ram)
#> overall att:            0.1051 
#> ess:                    137.9935 
#> 
#> summary of aipw covariate balance:
round(bal_ra[, c("unweighted_diff", "weighted_diff", "sd")], 3)
#>                 unweighted_diff weighted_diff    sd
#> mean_l_police             0.034         0.054 0.193
#> mean_unemployrt           0.441         0.038 0.976
#> mean_poverty              3.107         1.899 2.422
#> mean_l_income            -0.167        -0.093 0.125
ggtwfeweights(ram)
```

![](covariate-balance_files/figure-html/unnamed-chunk-14-1.png)

Comparing the two balance plots shows which covariates each estimator
balances, and how well. The same comparison with other covariates, in
the outcome model or only in the balance check, is a way to see how
sensitive the estimate is to how covariates enter.

## References

Caetano, Carolina and Brantly Callaway. “Difference-in-Differences when
Parallel Trends Holds Conditional on Covariates.” Working paper (2026).
arXiv:2406.15288.

Callaway, Brantly and Pedro H. C. Sant’Anna. “Difference-in-Differences
with Multiple Time Periods.” *Journal of Econometrics* 225.2 (2021):
200-230.

Cheng, Cheng and Mark Hoekstra. “Does Strengthening Self-Defense Law
Deter Crime or Escalate Violence? Evidence from Expansions to Castle
Doctrine.” *Journal of Human Resources* 48.3 (2013): 821-854.
