sim <- function(...) simulate_scmr_blocks(n_blocks = 40, n_new = 6, visits = 4, classes = 4, tau = 1, seed = 11, ...)

test_that("one regime agrees with glmnet", {
  d <- sim()$train
  f <- scmr_en(d$x, d$y, d$block, d$coords, G = 1, lambda = 0.01, alpha = 0.5)
  z <- scale(d$x) * sqrt(nrow(d$x) / (nrow(d$x) - 1))
  g <- suppressWarnings(glmnet::glmnet(z, d$y, family = "multinomial", alpha = 0.5, lambda = c(0.05, 0.01),
                                       standardize = FALSE, thresh = 1e-12))
  p <- predict(g, z, s = 0.01, type = "response")[, , 1]
  expect_equal(unname(predict(f, d$x)), unname(p), tolerance = 1e-3)
  expect_lt(f$kkt, 3.6e-5)
})

test_that("the objective rises and matches an independent calculation", {
  d <- sim()$train
  f <- scmr_en(d$x, d$y, d$block, d$coords, G = 3, lambda = 0.005, alpha = 0.5)
  expect_true(all(diff(f$trace$objective) >= -1e-6))
  expect_equal(f$objective, max(f$starts$objective, na.rm = TRUE))
  m <- f$membership
  D <- as.matrix(dist(m[, c("coord1", "coord2")])); diag(D) <- Inf
  A <- matrix(0, nrow(D), nrow(D)); for (i in seq_len(nrow(D))) A[i, order(D[i, ])[1:8]] <- 1
  A <- pmax(A, t(A)); S <- sapply(1:3, function(g) A %*% (m$regime == g))
  pl <- sum(f$phi * S[cbind(seq_len(nrow(S)), m$regime)] - log(rowSums(exp(f$phi * S))))
  expect_equal(f$plic$log_pl, pl, tolerance = 1e-8)
  p <- predict(f, d$x, d$block)
  ll <- sum(log(p[cbind(seq_along(d$y), as.integer(d$y))]))
  expect_equal(f$plic$loglik, ll, tolerance = 1e-8)
  n <- length(d$y); b <- f$B[-(1:4), ]
  pen <- 0.005 * n / 3 * sum(0.5 * abs(b) + 0.25 * b^2)
  expect_equal(f$objective, ll + pl - pen, tolerance = 1e-8)
})

test_that("a label sweep agrees with brute-force objective changes", {
  set.seed(4); m <- 25; G <- 3
  xy <- matrix(runif(2 * m), m); w <- scmr:::build_unit_weights(xy, 5, "binary")$W
  nb <- lapply(scmr:::potts_neighbors(w)$index, as.integer)
  L <- matrix(rnorm(m * G, sd = 2), m); u <- rep_len(1:G, m); phi <- 0.7
  cc <- matrix(3L, m, 2); o <- sample.int(m)
  obj <- function(v) sum(L[cbind(1:m, v)]) + scmr:::potts_logpl_from_support(scmr:::potts_support(w, v, G), v, phi)
  v <- u
  for (i in o) {
    if (sum(v == v[i]) <= 2) next
    val <- sapply(1:G, function(h) { a <- v; a[i] <- h; obj(a) })
    if (max(val) > obj(v) + 1e-10) v[i] <- which.max(val)
  }
  r <- .Call(scmr:::scmr_sweep, L, u, nb, o, phi, cc, c(2L, 1L, 1L))
  expect_equal(r[1:m], as.numeric(v))
  expect_equal(r[m + 1], obj(v) - obj(u), tolerance = 1e-10)
})

test_that("prediction at a new block mixes regime probabilities", {
  s <- sim(); d <- s$train; t <- s$test
  f <- scmr_en(d$x, d$y, d$block, d$coords, G = 3, lambda = 0.005, alpha = 0.5, starts = 1)
  w <- predict(f, t$x, t$block, t$coords, type = "weights")
  i <- which(t$block == t$block[1]); co <- colMeans(unique(t$coords[i, ]))
  m <- f$membership; near <- order((m$coord1 - co[1])^2 + (m$coord2 - co[2])^2)[1:8]
  a <- exp(f$phi * tabulate(m$regime[near], 3))
  expect_equal(unname(w[i[1], ]), a / sum(a))
  cf <- coef(f); p <- 0
  for (g in 1:3) { e <- exp(cbind(1, t$x) %*% t(cf[g, , ])); p <- p + w[, g] * e / rowSums(e) }
  q <- predict(f, t$x, t$block, t$coords)
  expect_equal(unname(q), unname(p), tolerance = 1e-8)
  expect_equal(rowSums(q), rep(1, nrow(q)))
  expect_equal(block_log_loss(q, t$y, t$block),
               mean(tapply(-log(q[cbind(seq_along(t$y), as.integer(t$y))]), t$block, mean)))
  expect_error(predict(f, t$x, t$block), "new_coords")
})

test_that("results do not depend on row order and are reproducible", {
  d <- sim()$train; o <- sample(length(d$y))
  a <- scmr_en(d$x, d$y, d$block, d$coords, G = 2, lambda = 0.01, alpha = 0.5, starts = 1)
  b <- scmr_en(d$x[o, ], d$y[o], d$block[o], d$coords[o, ], G = 2, lambda = 0.01, alpha = 0.5, starts = 1)
  expect_equal(a$membership$regime, b$membership$regime)
  expect_equal(a$objective, b$objective, tolerance = 1e-6)
})

test_that("block labels recover strong regimes and sites can carry labels", {
  s <- simulate_scmr_blocks(n_blocks = 60, n_new = 1, visits = 8, tau = 1, seed = 3); d <- s$train
  f <- scmr_en(d$x, d$y, d$block, d$coords, G = 3, lambda = 0.005, alpha = 0.5)
  tab <- table(f$membership$regime, tapply(d$regime, d$block, `[`, 1)[f$membership$unit])
  expect_gt(sum(apply(tab, 1, max)) / sum(tab), 0.95)
  g <- scmr_en(d$x, d$y, d$site, d$coords, G = 2, lambda = 0.01, alpha = 0.5, min_units = 10, starts = 1)
  expect_equal(nrow(g$membership), 540L)
})

test_that("tuning holds out blocks and selection returns the smallest criterion", {
  d <- sim()$train
  a <- scmr_en_tune(d$x, d$y, d$site, d$coords, block_id = d$block, lambda = c(0.1, 0.01, 0.001), alpha = 0.5,
                    nfolds = 3, min_per_class = 2)
  expect_true(a$lambda %in% c(0.1, 0.01, 0.001))
  expect_true(all(tapply(a$folds, d$block, function(v) length(unique(v))) == 1))
  s <- scmr_en_select(d$x, d$y, d$block, d$coords, G = 1:3, lambda = 0.01, alpha = 0.5, starts = 1)
  expect_equal(s$fit$G, s$table$G[which.min(s$table$plic_bic)])
})

test_that("inputs are checked", {
  d <- sim()$train
  expect_error(scmr_en(d$x, d$y, d$block, d$coords, G = 2, lambda = 0), "lambda")
  expect_error(scmr_en(d$x, d$y, d$block, d$coords, G = 30, lambda = 0.01), "Too few units")
  expect_error(scmr_en(d$x, d$y, d$block, d$coords[, 1], G = 2, lambda = 0.01), "coords")
  x <- cbind(d$x, const = 1)
  f <- scmr_en(x, d$y, d$block, d$coords, G = 1, lambda = 0.01)
  expect_true(all(coef(f)[, , "const"] == 0))
})
