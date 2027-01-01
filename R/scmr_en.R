# Spatially clustered multinomial regression with elastic-net penalties:
# alternating penalised regressions, Potts label moves and a pseudo-likelihood
# estimate of the interaction. Compiled code is in src/solver.cpp.

logsm_rows <- function(z) {
  z <- z - do.call(pmax, unname(as.list(as.data.frame(z))))
  z - log(rowSums(exp(z)))
}

# b: K x (1 + p), intercept first
en_logprob <- function(x, b) logsm_rows(sweep(x %*% t(b[, -1, drop = FALSE]), 2, b[, 1], "+"))

# One location per unit: the centroid of its distinct coordinate pairs.
en_unit_coords <- function(unit_id, coords) {
  coords <- as.matrix(coords)
  if (!is.numeric(coords) || ncol(coords) != 2L || nrow(coords) != length(unit_id) || any(!is.finite(coords))) {
    stop("coords must be a finite numeric matrix with two columns and one row per observation.", call. = FALSE)
  }
  d <- unique(data.frame(unit = as.character(unit_id), a = coords[, 1], b = coords[, 2], stringsAsFactors = FALSE))
  units <- sort(unique(d$unit))
  out <- cbind(tapply(d$a, factor(d$unit, units), mean), tapply(d$b, factor(d$unit, units), mean))
  dimnames(out) <- list(units, c("coord1", "coord2"))
  out
}

# Validation, scaling and the training graph, shared by all functions below.
en_prepare <- function(x, y, unit_id, coords, k_neighbors = 8L) {
  x <- as.matrix(x)
  if (!is.numeric(x) || !nrow(x) || any(!is.finite(x))) stop("x must be a finite numeric matrix.", call. = FALSE)
  if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(ncol(x)))
  if (anyDuplicated(colnames(x))) stop("Column names of x must be unique.", call. = FALSE)
  y <- if (is.factor(y)) y else factor(y)
  if (length(y) != nrow(x) || anyNA(y)) stop("y must have one nonmissing class per row of x.", call. = FALSE)
  if (nlevels(y) < 2L || any(table(y) == 0L)) stop("Every level of y must occur, and there must be at least two.", call. = FALSE)
  if (length(unit_id) != nrow(x) || anyNA(unit_id)) stop("unit_id must have one nonmissing label per row of x.", call. = FALSE)
  features <- colnames(x)
  keep <- apply(x, 2, function(v) max(v) > min(v))
  if (!any(keep)) stop("All predictors are constant.", call. = FALSE)
  pre <- make_pre_transform(x[, keep, drop = FALSE])
  z <- apply_pre_transform(x[, keep, drop = FALSE], pre)
  storage.mode(z) <- "double"
  co <- en_unit_coords(unit_id, coords)
  units <- rownames(co)
  idx <- match(as.character(unit_id), units)
  w <- if (length(units) > 1L) build_unit_weights(co, k_neighbors, "binary")$W else Matrix::Matrix(0, 1, 1, sparse = TRUE)
  cc <- table(factor(idx, levels = seq_along(units)), y)
  list(z = z, y = y, yy = as.integer(y), idx = idx, units = units, coords = co, w = w,
       counts = matrix(as.integer(cc), nrow(cc)), pre = pre, keep = keep, features = features, raw = x,
       unit_id = as.character(unit_id), k_neighbors = k_neighbors)
}

en_solve <- function(z, yy, K, kappa, alpha, prior = NULL, tol = 3.5e-5, limit = 9216L) {
  size <- K * (ncol(z) + 1L)
  v <- .Call(scmr_solve, z, yy, if (is.null(prior)) numeric(size) else as.double(prior),
             c(kappa, alpha, !is.null(prior), tol, limit, K))
  a <- utils::tail(v, 6)
  if (any(!is.finite(v)) || a[1] != 1) {
    stop(sprintf("The penalised regression did not converge (KKT residual %.3g). Try a larger lambda.", a[5]), call. = FALSE)
  }
  b <- matrix(utils::head(v, -6), K)
  b[, 1] <- b[, 1] - mean(b[, 1])
  list(b = as.vector(b), pen = a[4], kkt = a[5], steps = a[2])
}

en_check <- function(lambda, alpha, G, min_units, min_per_class) {
  if (length(lambda) != 1L || !is.finite(lambda) || lambda <= 0) stop("lambda must be one positive number.", call. = FALSE)
  if (length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha >= 1) stop("alpha must be in [0, 1).", call. = FALSE)
  if (length(G) != 1L || !is.finite(G) || G < 1 || G != floor(G)) stop("G must be a positive integer.", call. = FALSE)
  if (min_units < 1 || any(min_per_class < 1)) stop("min_units and min_per_class must be at least one.", call. = FALSE)
}

# Separate penalised regressions in a fixed partition.
en_fixed <- function(d, u, lambda, alpha, prior = NULL, tol = 3.5e-5) {
  G <- max(u)
  kappa <- lambda * length(d$yy) / G
  B <- matrix(0, nlevels(d$y) * (ncol(d$z) + 1L), G)
  pen <- kkt <- numeric(G)
  for (g in seq_len(G)) {
    i <- which(u[d$idx] == g)
    f <- en_solve(d$z[i, , drop = FALSE], d$yy[i], nlevels(d$y), kappa, alpha,
                  if (is.null(prior)) NULL else prior[, g], tol)
    B[, g] <- f$b; pen[g] <- f$pen; kkt[g] <- f$kkt
  }
  list(B = B, pen = pen, kkt = kkt, kappa = kappa)
}

# Algorithm: alternate regressions, one ordered sweep of label moves, interaction.
en_alternate <- function(d, u, lambda, alpha, min_units, min_class, phi_fixed = NULL,
                         seed_order = 7301L, tol = 3.5e-5, max_sweeps = 50L) {
  G <- max(u); K <- nlevels(d$y); m <- length(d$units)
  kappa <- lambda * length(d$yy) / G
  nb <- potts_neighbors(d$w)$index
  nb <- lapply(nb, as.integer)
  phi_at <- function(u, p) if (is.null(phi_fixed)) as.numeric(scmr_potts_phi(d$w, u, G, p, 20)) else phi_fixed
  pl <- function(u, p) potts_logpl_from_support(potts_support(d$w, u, G), u, p)
  lo <- as.integer(c(min_units, min_class))
  phi <- phi_at(u, 1)
  B <- matrix(0, K * (ncol(d$z) + 1L), G)
  pen <- kkt <- numeric(G)
  prev <- NULL; last <- NA_real_; trace <- list()
  for (it in seq_len(max_sweeps)) {
    g <- u[d$idx]
    todo <- if (is.null(prev)) seq_len(G) else sort(unique(c(prev[prev != g], g[prev != g])))
    for (j in todo) {
      i <- which(g == j)
      f <- en_solve(d$z[i, , drop = FALSE], d$yy[i], K, kappa, alpha, if (is.null(prev)) NULL else B[, j], tol)
      B[, j] <- f$b; pen[j] <- f$pen; kkt[j] <- f$kkt
    }
    prev <- g
    ul <- matrix(0, m, G)
    for (j in seq_len(G)) {
      lp <- en_logprob(d$z, matrix(B[, j], K))
      ul[, j] <- rowsum(lp[cbind(seq_along(d$yy), d$yy)], factor(d$idx, seq_len(m)))[, 1]
    }
    order <- with_scmr_seed(scmr_seed(seed_order, it), sample.int(m))
    r <- .Call(scmr_sweep, ul, u, nb, order, phi, d$counts, lo)
    new <- as.integer(utils::head(r, m))
    Q <- function(v, p) sum(ul[cbind(seq_len(m), v)]) - sum(pen) + pl(v, p)
    q0 <- Q(u, phi); q1 <- Q(new, phi)
    phi <- phi_at(new, phi); q2 <- Q(new, phi)
    if (!is.finite(q2) || (!is.na(last) && q0 < last - 1e-6) || q2 < q0 - 1e-6 || abs(q1 - q0 - r[m + 1L]) > 1e-6) {
      stop("The objective did not increase as expected.", call. = FALSE)
    }
    trace[[it]] <- data.frame(sweep = it, phi = phi, objective = q2, moves = sum(new != u))
    moved <- any(new != u)
    u <- new; last <- q2
    if (!moved) return(list(u = u, B = B, pen = pen, kkt = kkt, phi = phi, kappa = kappa, Q = q2, trace = do.call(rbind, trace)))
  }
  stop("No move-free sweep within max_sweeps.", call. = FALSE)
}

en_profiles <- function(d, k_profile, seed) {
  # Rare classes in a neighbourhood are harmless here: the profiles only propose a starting partition.
  f <- withCallingHandlers(
    scmr_local_coefficients(d$raw[, d$keep, drop = FALSE], d$y, d$unit_id, d$coords[d$idx, , drop = FALSE], k = k_profile,
                            alpha = .1, lambda = .0625, anchors = 600L, type_multinomial = "ungrouped", seed = seed),
    warning = function(w) if (grepl("fewer than 8", conditionMessage(w))) invokeRestart("muffleWarning"))
  f <- as.matrix(f)[d$units, , drop = FALSE]
  if (any(!is.finite(f))) stop("Local coefficient profiles are not finite.", call. = FALSE)
  f
}

en_start <- function(d, G, s, min_units, min_class, seed, profiles = NULL) {
  initialize_feasible_groups(d$coords, G, rowSums(d$counts), d$counts, min_units, min_class, 200,
                             scmr_seed(seed, 1000 + G + 31L * (s - 1L)),
                             if (s == 2L) "coefficient" else "kmeans", NULL, if (s == 2L) profiles else NULL)
}

#' Spatially clustered multinomial regression with elastic-net penalties
#'
#' Fits `G` multinomial elastic-net regressions and assigns every spatial unit
#' to one of them. A Potts model on a nearest-neighbour graph favours equal
#' labels for neighbouring units, and its interaction is estimated by maximum
#' pseudo-likelihood. Choose what carries a label through `unit_id`: pass block
#' identifiers to share one regime among all sites of a survey block, or site
#' identifiers to give every site its own regime.
#'
#' The algorithm alternates penalised regressions, one ordered sweep of label
#' moves and the interaction update, and never decreases its objective. It is
#' run from up to three starts and keeps the fit with the largest objective:
#' k-means on coordinates (starts 1 and 3, with different seeds) and k-means on
#' local coefficient profiles (start 2). The result is a local optimum. Compare
#' partitions across seeds before interpreting their boundaries.
#'
#' `lambda` is on the scale of the mean log-likelihood for a regime of average
#' size. Predictors are standardised internally; constant columns are dropped.
#' @param x Numeric predictor matrix, one row per observation.
#' @param y Factor (or vector) of observed classes. Two or more classes.
#' @param unit_id Label-carrying unit of every row.
#' @param coords Two-column coordinate matrix, one row per observation. If the
#'   rows of a unit have different coordinates, their centroid is used. Distances
#'   are Euclidean, so project longitude and latitude first for large regions.
#' @param G Number of regimes.
#' @param lambda Penalty. See [scmr_en_tune()].
#' @param alpha Elastic-net mixing parameter in `[0, 1)`.
#' @param k_neighbors Number of nearest units linked in the graph and used for
#'   prediction at new units.
#' @param min_units Minimum number of units per regime.
#' @param min_per_class Minimum number of observations of every class per regime.
#' @param phi `NULL` to estimate the interaction on `[0, 20]`, or a fixed value.
#' @param starts Which starts to run, a subset of `1:3`.
#' @param k_profile Number of nearest units in the local fits of start 2. Three
#'   suits block labels; use about twelve for site labels.
#' @param seed Random seed. The caller's random state is restored.
#' @return An object of class `scmr_en` with components `membership` (unit,
#'   coordinates, regime), `phi`, `objective`, `plic` (log-likelihood, effective
#'   dimension, PLIC-AIC, PLIC-BIC), `starts`, `trace` and `kkt`. Methods:
#'   `predict()`, `coef()`, `logLik()`, `print()`.
#' @examples
#' d <- simulate_scmr_blocks(n_blocks = 40, n_new = 5, visits = 4, seed = 1)
#' tr <- d$train
#' fit <- scmr_en(tr$x, tr$y, unit_id = tr$block, coords = tr$coords, G = 3,
#'                lambda = 0.005, alpha = 0.5, starts = 1)
#' fit
#' p <- predict(fit, d$test$x, new_unit_id = d$test$block, new_coords = d$test$coords)
#' block_log_loss(p, d$test$y, d$test$block)
#' @export
scmr_en <- function(x, y, unit_id, coords, G, lambda, alpha = 0.9, k_neighbors = 8L, min_units = 5L,
                    min_per_class = 5L, phi = NULL, starts = 1:3, k_profile = 3L, seed = 123L) {
  en_check(lambda, alpha, G, min_units, min_per_class)
  d <- en_prepare(x, y, unit_id, coords, k_neighbors)
  en_fit(d, as.integer(G), lambda, alpha, min_units, min_per_class, phi, starts, k_profile, seed)
}

en_fit <- function(d, G, lambda, alpha, min_units, min_per_class, phi, starts, k_profile, seed, profiles = NULL) {
  min_class <- as.integer(resolve_min_class(min_per_class, levels(d$y)))
  info <- NULL
  if (G == 1L) {
    f <- en_fixed(d, rep(1L, length(d$units)), lambda, alpha)
    f$u <- rep(1L, length(d$units)); f$phi <- 0
  } else {
    if (length(d$units) < G * min_units) stop("Too few units for G = ", G, " with min_units = ", min_units, ".", call. = FALSE)
    if (!length(starts) || !all(starts %in% 1:3)) stop("starts must be a subset of 1:3.", call. = FALSE)
    if (2L %in% starts && is.null(profiles)) profiles <- tryCatch(en_profiles(d, k_profile, seed), error = function(e) e)
    best <- NULL
    for (s in starts) {
      r <- tryCatch({
        if (s == 2L && inherits(profiles, "error")) stop(profiles)
        u0 <- en_start(d, G, s, min_units, min_class, seed, profiles)
        en_alternate(d, u0, lambda, alpha, min_units, min_class, phi)
      }, error = function(e) e)
      bad <- inherits(r, "error")
      info <- rbind(info, data.frame(start = s, objective = if (bad) NA_real_ else r$Q,
                                     sweeps = if (bad) NA_integer_ else nrow(r$trace),
                                     message = if (bad) conditionMessage(r) else ""))
      if (!bad && (is.null(best) || r$Q > best$Q)) best <- c(r, list(start = s))
    }
    if (is.null(best)) {
      stop("No start gave a valid fit for G = ", G, ". Reduce G, min_units or min_per_class, or increase lambda.\n",
           paste0("  start ", info$start, ": ", info$message, collapse = "\n"), call. = FALSE)
    }
    f <- best
  }
  out <- list(G = G, lambda = lambda, alpha = alpha, kappa = f$kappa, phi = f$phi, B = f$B, kkt = max(f$kkt),
              membership = data.frame(unit = d$units, d$coords, regime = f$u, row.names = NULL),
              objective = f$Q, start = f$start, starts = info, trace = f$trace, classes = levels(d$y),
              features = d$features, keep = d$keep, pre = d$pre, k_neighbors = d$k_neighbors, nobs = length(d$yy))
  out$plic <- en_plic(d, f$u, f$B, f$phi, f$kappa, alpha)
  class(out) <- "scmr_en"
  out
}

# Effective dimension of one regime: trace of (H + ridge)^+ H on the intercepts
# and active slopes, computed from the spectrum of the ridge-adjusted curvature.
en_edf <- function(z, prob, active, ridge) {
  K <- ncol(active); cols <- c(0L, cumsum(colSums(active))); q <- cols[K + 1L]
  at <- lapply(seq_len(K), function(a) (cols[a] + 1L):cols[a + 1L])
  x <- lapply(seq_len(K), function(a) z[, active[, a], drop = FALSE])
  H <- matrix(0, q, q)
  for (a in seq_len(K)) for (b in seq_len(a)) {
    M <- crossprod(x[[a]], x[[b]] * (prob[, a] * ((a == b) - prob[, b])))
    H[at[[a]], at[[b]]] <- M; H[at[[b]], at[[a]]] <- t(M)
  }
  H <- (H + t(H)) / 2
  sv <- abs(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
  rank <- sum(sv > max(sv) * 1e-8)
  first <- cols[seq_len(K)] + 1L
  D <- rep(ridge, q); D[first] <- 0
  diag(H) <- diag(H) + D
  e <- eigen(H, symmetric = TRUE)
  keep <- e$values > max(abs(e$values)) * sqrt(.Machine$double.eps)
  V <- e$vectors[, keep, drop = FALSE]
  s <- colSums(V^2) - colSums(V[first, , drop = FALSE]^2)
  min(rank, max(0, sum(keep) - ridge * sum(s / e$values[keep])))
}

en_plic <- function(d, u, B, phi, kappa, alpha) {
  G <- ncol(B); K <- nlevels(d$y); ll <- df <- 0
  for (g in seq_len(G)) {
    i <- which(u[d$idx] == g)
    b <- matrix(B[, g], K)
    L <- en_logprob(d$z[i, , drop = FALSE], b)
    ll <- ll + sum(L[cbind(seq_along(i), d$yy[i])])
    active <- t(cbind(TRUE, abs(b[, -1, drop = FALSE]) > 1e-8))
    df <- df + en_edf(cbind(1, d$z[i, , drop = FALSE]), exp(L), active, kappa * (1 - alpha))
  }
  pl <- if (G == 1L) 0 else potts_logpl_from_support(potts_support(d$w, u, G), u, phi)
  df <- df + (G > 1L)
  dev <- -2 * (ll + pl)
  data.frame(G = G, loglik = ll, log_pl = pl, df = df, plic_aic = dev + 2 * df, plic_bic = dev + log(length(d$yy)) * df)
}

# Regime weights of prediction rows.
en_weights <- function(object, new_unit_id, new_coords, n) {
  G <- object$G
  if (G == 1L) return(matrix(1, n, 1L))
  if (length(new_unit_id) != n || anyNA(new_unit_id)) stop("Supply one new_unit_id per row of newx.", call. = FALSE)
  id <- as.character(new_unit_id); m <- object$membership
  known <- match(id, m$unit)
  W <- matrix(0, n, G)
  i <- which(!is.na(known))
  W[cbind(i, m$regime[known[i]])] <- 1
  j <- which(is.na(known))
  if (length(j)) {
    if (is.null(new_coords)) stop("Supply new_coords for units outside the training data.", call. = FALSE)
    co <- en_unit_coords(id[j], as.matrix(new_coords)[j, , drop = FALSE])
    tc <- t(as.matrix(m[, c("coord1", "coord2")]))
    w <- t(vapply(seq_len(nrow(co)), function(r) {
      near <- order(sqrt(colSums((tc - co[r, ])^2)))[seq_len(min(object$k_neighbors, ncol(tc)))]
      a <- object$phi * tabulate(m$regime[near], G)
      e <- exp(a - max(a)); e / sum(e)
    }, numeric(G)))
    W[j, ] <- w[match(id[j], rownames(co)), , drop = FALSE]
  }
  W
}

#' Predict from a spatially clustered multinomial regression
#'
#' For a unit outside the training data, the regimes are weighted by the Potts
#' conditional probabilities given the labels of its `k_neighbors` nearest
#' training units. Class probabilities are computed under every regime and then
#' averaged with these weights. Rows of a training unit use its fitted regime.
#' @param object,x A fitted `scmr_en` object.
#' @param newx Predictor matrix with the training columns.
#' @param new_unit_id Unit of every new row, on the level used for fitting.
#' @param new_coords Coordinates of the new rows, needed for new units.
#' @param type `"prob"` (matrix), `"class"` (factor), `"logprob"` or `"weights"`
#'   (regime weights).
#' @param ... Unused.
#' @return A matrix or factor with one row or element per row of `newx`.
#' @export
predict.scmr_en <- function(object, newx, new_unit_id = NULL, new_coords = NULL,
                            type = c("prob", "class", "logprob", "weights"), ...) {
  type <- match.arg(type)
  newx <- as.matrix(newx)
  if (is.null(colnames(newx)) && ncol(newx) == length(object$features)) colnames(newx) <- object$features
  newx <- check_newx(newx, object$features)
  n <- nrow(newx)
  W <- en_weights(object, new_unit_id, new_coords, n)
  if (type == "weights") return(structure(W, dimnames = list(NULL, paste0("regime", seq_len(object$G)))))
  z <- apply_pre_transform(newx[, object$keep, drop = FALSE], object$pre)
  K <- length(object$classes)
  A <- array(0, c(n, K, object$G))
  for (g in seq_len(object$G)) A[, , g] <- en_logprob(z, matrix(object$B[, g], K)) + log(W[, g])
  top <- apply(A, c(1, 2), max)
  L <- top + log(apply(exp(A - as.vector(top)), c(1, 2), sum))
  dim(L) <- c(n, K)
  colnames(L) <- object$classes
  switch(type, logprob = L, prob = exp(L),
         class = factor(object$classes[max.col(L, ties.method = "first")], levels = object$classes))
}

#' @rdname predict.scmr_en
#' @return `coef()` returns a regime by class by term array on the original
#'   predictor scale.
#' @export
coef.scmr_en <- function(object, ...) {
  K <- length(object$classes); terms <- c("(Intercept)", object$features)
  out <- array(0, c(object$G, K, length(terms)), list(paste0("regime", seq_len(object$G)), object$classes, terms))
  for (g in seq_len(object$G)) {
    b <- matrix(object$B[, g], K)
    s <- sweep(b[, -1, drop = FALSE], 2, object$pre$scale, "/")
    out[g, , 1] <- b[, 1] - s %*% object$pre$center
    out[g, , 1L + which(object$keep)] <- s
  }
  out
}

#' @rdname predict.scmr_en
#' @export
logLik.scmr_en <- function(object, ...) {
  structure(object$plic$loglik, df = object$plic$df, nobs = object$nobs, class = "logLik")
}

#' @rdname predict.scmr_en
#' @export
print.scmr_en <- function(x, ...) {
  cat("Spatially clustered multinomial regression with elastic-net penalties\n")
  cat("  ", x$nobs, " observations, ", nrow(x$membership), " units, ", length(x$classes), " classes, ", sum(x$keep), " predictors\n", sep = "")
  cat("  regimes: ", x$G, " (units: ", paste(tabulate(x$membership$regime, x$G), collapse = ", "), ")\n", sep = "")
  cat("  lambda = ", format(x$lambda), ", alpha = ", format(x$alpha), ", interaction = ", format(x$phi, digits = 3), "\n", sep = "")
  cat("  PLIC-AIC ", format(x$plic$plic_aic, nsmall = 1), ", PLIC-BIC ", format(x$plic$plic_bic, nsmall = 1), "\n", sep = "")
  if (x$G > 1L && x$phi >= 20) cat("  The interaction reached its upper bound of 20 and is not informative.\n")
  invisible(x)
}

#' Mean log loss with equal weight per block
#'
#' Averages the negative log probability of the observed class within each block
#' and then over blocks.
#' @param prob Probability matrix with named class columns.
#' @param y Observed classes.
#' @param block Block of every row.
#' @param by_block Return the loss of every block instead of their mean.
#' @return One number, or a named vector.
#' @export
block_log_loss <- function(prob, y, block, by_block = FALSE) {
  prob <- as.matrix(prob)
  j <- match(as.character(y), colnames(prob))
  if (length(y) != nrow(prob) || length(block) != nrow(prob) || anyNA(j) || anyNA(block)) {
    stop("prob, y and block must match, and every class in y needs a column in prob.", call. = FALSE)
  }
  v <- tapply(-log(prob[cbind(seq_along(j), j)]), as.character(block), mean)
  if (by_block) v else mean(v)
}

#' Choose the penalty by cross-validation over whole blocks
#'
#' Holds out whole blocks, fits every `lambda` and takes the value with the
#' smallest block-averaged log loss (ties favour the larger penalty). By default
#' a k-means partition into three regimes stays fixed during tuning, which is
#' fast and gives one penalty for all values of `G`. `G = 1` tunes a single
#' global regression. `update_labels = TRUE` refits the complete model for every
#' penalty, which is slower.
#' @inheritParams scmr_en
#' @param block_id Blocks to hold out together. For site labels, pass the block
#'   of every row so that no site of a held-out block remains in training.
#' @param lambda Candidate penalties.
#' @param G Number of regimes used for tuning.
#' @param update_labels Update the labels for every candidate.
#' @param nfolds Number of folds.
#' @param strata Optional stratum of every row, constant within blocks.
#' @return A list with `lambda` (the choice), `table` (mean loss and number of
#'   valid folds per candidate) and `folds`.
#' @examples
#' d <- simulate_scmr_blocks(n_blocks = 40, n_new = 1, visits = 4, seed = 1)$train
#' scmr_en_tune(d$x, d$y, d$block, d$coords, alpha = 0.5,
#'              lambda = c(0.02, 0.005), nfolds = 3, min_per_class = 2)$table
#' @export
scmr_en_tune <- function(x, y, unit_id, coords, block_id = unit_id, lambda = 0.0128 * 2^-(0:9), alpha = 0.9,
                         G = 3L, update_labels = FALSE, nfolds = 5L, strata = NULL, k_neighbors = 8L,
                         min_units = 5L, min_per_class = 5L, seed = 123L) {
  for (l in lambda) en_check(l, alpha, G, min_units, min_per_class)
  x <- as.matrix(x); coords <- as.matrix(coords); y <- if (is.factor(y)) y else factor(y)
  if (length(block_id) != nrow(x)) stop("block_id must have one label per row of x.", call. = FALSE)
  if (any(tapply(as.character(block_id), as.character(unit_id), function(b) length(unique(b))) > 1L)) {
    stop("Every unit must lie in one block.", call. = FALSE)
  }
  lambda <- sort(unique(lambda), decreasing = TRUE); G <- as.integer(G)
  folds <- scmr_block_folds(block_id, strata, nfolds, seed)
  loss <- matrix(NA_real_, length(lambda), nfolds); note <- character()
  for (i in seq_len(nfolds)) {
    a <- which(folds != i); b <- which(folds == i)
    d <- tryCatch(en_prepare(x[a, , drop = FALSE], y[a], unit_id[a], coords[a, , drop = FALSE], k_neighbors),
                  error = function(e) stop("Fold ", i, ": ", conditionMessage(e), call. = FALSE))
    min_class <- as.integer(resolve_min_class(min_per_class, levels(y)))
    u <- if (G == 1L) rep(1L, length(d$units)) else
      tryCatch(en_start(d, G, 1L, min_units, min_class, seed), error = function(e) stop("Fold ", i, ": ", conditionMessage(e), call. = FALSE))
    prior <- NULL
    for (l in seq_along(lambda)) {
      r <- tryCatch({
        if (G > 1L && update_labels) {
          f <- en_alternate(d, u, lambda[l], alpha, min_units, min_class)
        } else {
          f <- en_fixed(d, u, lambda[l], alpha, prior); prior <- f$B; f$u <- u; f$phi <- as.numeric(G > 1L)
        }
        o <- list(G = G, phi = f$phi, B = f$B, classes = levels(d$y), features = d$features, keep = d$keep, pre = d$pre,
                  k_neighbors = k_neighbors, membership = data.frame(unit = d$units, d$coords, regime = f$u))
        L <- predict.scmr_en(o, x[b, , drop = FALSE], unit_id[b], coords[b, , drop = FALSE], "logprob")
        mean(tapply(-L[cbind(seq_along(b), as.integer(y[b]))], as.character(block_id[b]), mean))
      }, error = function(e) { note <<- c(note, conditionMessage(e)); NA_real_ })
      loss[l, i] <- r
    }
  }
  tab <- data.frame(lambda = lambda, loss = rowMeans(loss), valid = rowSums(is.finite(loss)))
  ok <- which(tab$valid == nfolds)
  if (!length(ok)) stop("No penalty was valid in every fold. ", paste(unique(note), collapse = " "), call. = FALSE)
  best <- ok[which.min(tab$loss[ok])]
  if (length(lambda) > 1L && best %in% c(1L, length(lambda))) {
    warning("The chosen lambda is at the edge of the grid; extend the grid.", call. = FALSE)
  }
  tab$selected <- seq_along(lambda) == best
  list(lambda = lambda[best], table = tab, folds = folds)
}

#' Fit several regime counts and compare them
#'
#' Fits [scmr_en()] for every value in `G` and selects one with a
#' pseudo-likelihood information criterion. PLIC-BIC is more conservative than
#' PLIC-AIC and can choose too few regimes when panels are short. Neither
#' accounts for the search over partitions. Check the predictive loss on
#' held-out blocks as well.
#' @inheritParams scmr_en
#' @param G Candidate numbers of regimes.
#' @param criterion Criterion for the selection.
#' @return A list with `fit` (the selected model), `table`, `fits` (all models,
#'   `NULL` when no valid fit was found) and `criterion`.
#' @examples
#' d <- simulate_scmr_blocks(n_blocks = 40, n_new = 1, visits = 4, seed = 1)$train
#' sel <- scmr_en_select(d$x, d$y, d$block, d$coords, G = 1:3, lambda = 0.005,
#'                       alpha = 0.5, starts = 1)
#' sel$table
#' @export
scmr_en_select <- function(x, y, unit_id, coords, G = 1:6, lambda, alpha = 0.9, criterion = c("BIC", "AIC"),
                           k_neighbors = 8L, min_units = 5L, min_per_class = 5L, phi = NULL, starts = 1:3,
                           k_profile = 3L, seed = 123L) {
  criterion <- match.arg(criterion)
  G <- sort(unique(G))
  for (g in G) en_check(lambda, alpha, g, min_units, min_per_class)
  d <- en_prepare(x, y, unit_id, coords, k_neighbors)
  prof <- if (2L %in% starts && any(G > 1L)) tryCatch(en_profiles(d, k_profile, seed), error = function(e) e)
  fits <- lapply(G, function(g) tryCatch(
    en_fit(d, as.integer(g), lambda, alpha, min_units, min_per_class, phi, starts, k_profile, seed, prof),
    error = function(e) { warning(conditionMessage(e), call. = FALSE); NULL }))
  names(fits) <- paste0("G", G)
  ok <- !vapply(fits, is.null, NA)
  if (!any(ok)) stop("No candidate could be fitted.", call. = FALSE)
  tab <- do.call(rbind, lapply(fits[ok], function(f) cbind(f$plic, phi = f$phi)))
  rownames(tab) <- NULL
  tab$selected <- seq_len(nrow(tab)) == which.min(tab[[if (criterion == "BIC") "plic_bic" else "plic_aic"]])
  list(fit = fits[[paste0("G", tab$G[tab$selected])]], table = tab, fits = fits, criterion = criterion)
}

#' Simulate a block-structured survey panel
#'
#' Draws blocks of nine sites observed repeatedly, with regression regimes that
#' follow a spatial pattern and, optionally, some sites per block that follow a
#' different regime. Use it to try the functions or to compare block and site
#' labels.
#' @param n_blocks,n_new Number of training and of new blocks.
#' @param visits Number of visits per site.
#' @param minority Number of the nine sites per block that follow a second regime.
#' @param classes Number of response classes.
#' @param p Number of Gaussian predictors; the first five affect the response.
#' @param tau Strength of the differences between the three regimes. Zero gives
#'   one common regression.
#' @param seed Random seed. The caller's random state is restored.
#' @return A list with `train` and `test`. Each holds `x`, `y`, `block`, `site`,
#'   `time`, `coords` (site coordinates) and the true `regime` of every row.
#' @examples
#' str(simulate_scmr_blocks(n_blocks = 10, n_new = 2)$train)
#' @export
simulate_scmr_blocks <- function(n_blocks = 80, n_new = 20, visits = 4, minority = 0, classes = 6, p = 15,
                                 tau = 0.5, seed = 123L) {
  if (minority < 0 || minority > 9 || p < 5 || classes < 2 || visits < 1 || n_blocks < 1 || n_new < 0) {
    stop("Invalid simulation setting.", call. = FALSE)
  }
  with_scmr_seed(seed, {
    B <- n_blocks + n_new; xy <- matrix(0, 0, 2)
    while (nrow(xy) < B) {
      v <- cbind(stats::runif(2 * B, -1, 1), stats::runif(2 * B, 0, 2))
      xy <- rbind(xy, v[v[, 1]^2 + .5 * v[, 2]^2 >= .25, , drop = FALSE])
    }
    xy <- xy[seq_len(B), , drop = FALSE]
    major <- 1 + (floor(1.5 * (xy[, 1] + 1)) + floor(1.5 * xy[, 2])) %% 3
    offs <- as.matrix(expand.grid(c(-1, 0, 1), c(-1, 0, 1))) * .02
    block <- rep(seq_len(B), each = 9); site <- seq_len(9 * B)
    regime <- rep(major, each = 9)
    if (minority > 0) for (b in seq_len(B)) {
      i <- which(block == b)[sample.int(9, minority)]
      regime[i] <- sample(setdiff(1:3, major[b]), 1)
    }
    sxy <- xy[block, ] + offs[rep(1:9, B), ]
    centre <- function(m) sweep(m, 1, rowMeans(m))
    base <- matrix(stats::rnorm(5 * classes, 0, .6), 5)
    slope <- lapply(1:3, function(g) centre(base + tau * matrix(stats::rnorm(5 * classes), 5)))
    icpt <- lapply(1:3, function(g) { a <- tau * stats::rnorm(classes, 0, .5); a - mean(a) })
    row <- rep(site, each = visits); n <- length(row)
    x <- matrix(stats::rnorm(n * p), n) %*% chol(.5^abs(outer(seq_len(p), seq_len(p), "-")))
    colnames(x) <- paste0("x", seq_len(p))
    eta <- matrix(0, n, classes)
    for (g in 1:3) {
      i <- which(regime[row] == g)
      eta[i, ] <- sweep(x[i, 1:5, drop = FALSE] %*% slope[[g]], 2, icpt[[g]], "+")
    }
    y <- factor(max.col(eta - log(-log(matrix(stats::runif(n * classes), n)))), levels = seq_len(classes))
    time <- rep(seq_len(visits), 9 * B)
    lab <- function(a, v) paste0(a, formatC(v, width = 5, flag = "0"))
    part <- function(i) list(x = x[i, , drop = FALSE], y = y[i], block = lab("b", block[row[i]]), site = lab("s", row[i]),
                             time = time[i], coords = sxy[row[i], , drop = FALSE], regime = regime[row[i]])
    list(train = part(which(block[row] <= n_blocks)), test = part(which(block[row] > n_blocks)))
  })
}
