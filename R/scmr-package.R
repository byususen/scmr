#' Spatially Clustered Multinomial Regression
#'
#' Start with [scmr_en()], which fits the model with elastic-net penalties and
#' an estimated spatial interaction. [scmr_en_tune()] chooses the penalty,
#' [scmr_en_select()] compares regime counts and [simulate_scmr_blocks()]
#' generates data to practise on. `vignette("scmr")` walks through an analysis.
#'
#' [fit_scmr()] and the functions around it are the earlier interface. It offers
#' unpenalised, ridge and lasso fits, fixed memberships and panel dynamics.
#'
#' @useDynLib scmr, .registration = TRUE
#' @keywords internal
"_PACKAGE"
