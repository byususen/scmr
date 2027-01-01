# scmr: Spatially Clustered Multinomial Regression

[![R-CMD-check](https://github.com/byususen/scmr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/byususen/scmr/actions/workflows/R-CMD-check.yaml)

`scmr` models a categorical response whose relationship with the predictors differs
between places. It fits a small number of multinomial regressions (regimes) with an
elastic-net penalty and assigns every spatial unit to one of them. A Potts model
favours equal labels for neighbouring units.

It is written for surveys that visit blocks of sites repeatedly. You can let a whole
block carry one regime or let every site carry its own, and predict at blocks without
any observed response.

## Install

```r
# install.packages("remotes")
remotes::install_github("byususen/scmr")
```

The package contains C++ code. Windows users need
[Rtools](https://cran.r-project.org/bin/windows/Rtools/), and macOS users need the
Xcode command line tools (`xcode-select --install`).

## Quick start

```r
library(scmr)
d <- simulate_scmr_blocks(n_blocks = 60, n_new = 20, visits = 4, seed = 1)
train <- d$train
test  <- d$test

# 1. Penalty: cross-validation over whole blocks
tuned <- scmr_en_tune(train$x, train$y, unit_id = train$block, coords = train$coords,
                      alpha = 0.5, lambda = 0.032 * 2^-(0:5), min_per_class = 3)

# 2. Number of regimes
sel <- scmr_en_select(train$x, train$y, train$block, train$coords, G = 1:4,
                      lambda = tuned$lambda, alpha = 0.5, min_per_class = 3)
sel$table

# 3. Class probabilities at new blocks
fit <- scmr_en(train$x, train$y, train$block, train$coords, G = 3,
               lambda = tuned$lambda, alpha = 0.5, min_per_class = 3)
p <- predict(fit, test$x, new_unit_id = test$block, new_coords = test$coords)
block_log_loss(p, test$y, test$block)
```

For your own data, supply one row per observation:

| Argument | Content |
|---|---|
| `x` | numeric predictor matrix without missing values |
| `y` | observed class (two or more classes) |
| `unit_id` | block identifier for block labels, site identifier for site labels |
| `coords` | two columns of coordinates; Euclidean distance is used |
| `block_id` | in `scmr_en_tune()` only: the block to hold out together |

To read the full walk-through, install with
`remotes::install_github("byususen/scmr", build_vignettes = TRUE)` and run
`vignette("scmr")`, or open [vignettes/scmr.Rmd](vignettes/scmr.Rmd).

## Main functions

| Function | Purpose |
|---|---|
| `scmr_en()` | fit the model for a given number of regimes and penalty |
| `scmr_en_tune()` | choose the penalty with whole blocks held out |
| `scmr_en_select()` | fit several regime counts and compare PLIC-AIC and PLIC-BIC |
| `predict()`, `coef()`, `logLik()` | use a fitted model |
| `block_log_loss()` | log loss with equal weight per block |
| `simulate_scmr_blocks()` | simulate a block-structured panel |
| `scmr_block_folds()` | folds of whole blocks for outer validation |
| `fit_scr_original()`, `fit_gw_multinom_en()` | comparators |

`fit_scmr()` and related functions are the earlier interface. They use `glmnet`, a
different tuning scheme and other defaults, and cover unpenalised, ridge and lasso
fits, fixed memberships and panel dynamics. Results from the two interfaces are not
interchangeable.

## Before you interpret a fit

- The algorithm finds a local optimum. Compare the grouping across seeds. Boundaries
  that change between seeds should not be interpreted.
- `print()` tells you when the interaction reaches its upper bound of 20. Its size then
  carries no information.
- Every regime needs at least `min_units` units and `min_per_class` observations of
  every class. If no start is valid, the error message says why.
- Neither PLIC version accounts for the search over partitions.
- Regimes describe spatial differences in a regression. Compare the predictive loss
  with other methods before relying on the model for prediction alone.

## Simulation study of the article

[`simulation/`](simulation) contains the Python and C++ code of the simulation study, the
results of every replication and a script that recomputes the tables from them. It is
separate from the R package. The folder `inst/simulation` holds earlier studies.

## Data

The repository contains no survey data. All examples use simulated data.

## Cite

Run `citation("scmr")`. Questions and bug reports are welcome in the
[issue tracker](https://github.com/byususen/scmr/issues).

MIT licence. Copyright Bayu Suseno.
