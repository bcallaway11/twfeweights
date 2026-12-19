# =============================================================================
# Title: Internal argument-checking helpers
# Description: Small internal helpers shared by the two-period and
#   staggered-adoption functions: warn about arguments passed through `...`
#   that are not used, and resolve NULL propensity score formulas.
# Author: Brant Callaway
# Last update: 2026-11-25
# Date created: 2026-11-25
# =============================================================================

# Warn when arguments passed through `...` are ignored. The exported
# functions keep `...` so existing calls with extra arguments do not break,
# but silently ignoring a misspelled argument (e.g. did's `xformla` instead
# of `xformula`) would run a different model than intended.
#   fun_name: name of the calling function, for the message.
#   ...: the caller's `...`; only their names (expressions) are inspected,
#     they are not evaluated.
warn_unused_dots <- function(fun_name, ...) {
  if (...length() == 0) {
    return(invisible(NULL))
  }
  arg_names <- names(substitute(list(...)))[-1]
  if (is.null(arg_names)) arg_names <- rep("", ...length())
  arg_names[arg_names == ""] <- "<unnamed>"
  msg <- paste0(
    fun_name, "() ignores these arguments: ",
    paste0("`", arg_names, "`", collapse = ", "), "."
  )
  if ("xformla" %in% arg_names) {
    msg <- paste0(msg, " Did you mean `xformula`? (`xformla` is the name used in the did package.)")
  }
  warning(msg, call. = FALSE)
  invisible(NULL)
}

# Turn a NULL propensity score formula into ~1 (no covariates), with a
# warning, because NULL is ambiguous: it could mean "no covariates" or "the
# same covariates as the outcome model" (the default when the argument is
# missing).
#   formula: the propensity score formula (or NULL).
#   arg: its argument name ("pscore_formula" or "pscore_d_covs_formula").
#   outcome_arg: the matching outcome-model argument ("xformula" or
#     "d_covs_formula").
resolve_pscore_formula <- function(formula, arg, outcome_arg) {
  if (!is.null(formula)) {
    return(formula)
  }
  what <- if (arg == "pscore_formula") "covariates" else "covariate changes"
  warning(
    arg, " = NULL means no ", what, " are used in the propensity score.\n",
    "  * To use the outcome-regression covariates, set ", arg, " = ", outcome_arg, ".\n",
    "  * To use no covariates without this warning, set ", arg, " = ~1.",
    call. = FALSE
  )
  ~1
}
