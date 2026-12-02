
load(testthat::test_path("refmod.Rdata"))

test_that("post-intervention shifts produce the expected effect changes", {
  y <- as.matrix(exd[, c("y1", "y2", "y3")])
  X <- as.matrix(exd[, c("x1", "x2", "x3", "x4")])

  post <- dates >= int.date
  delta <- c(2, -1, 0.5)

  # Two time horizons
  horizons <- as.Date(c("2019-02-10", "2019-02-18"))

  fit <- function(y) {
    set.seed(12)

    CausalMBSTS(
      y = y,
      components = c("trend", "seasonal"),
      seas.period = 7,
      X = X,
      dates = dates,
      int.date = int.date,
      s0.r = 0.1 * diag(3),
      s0.eps = 0.1 * diag(3),
      niter = 10,
      burn = 1,
      horizon = horizons
    )
  }

  baseline <- fit(y)

  # Shifting post-intervention outcomes by known values delta
  shifted_y <- y
  shifted_y[post, ] <- sweep(
    y[post, , drop = FALSE], 2, delta, "+"
  )
  shifted <- fit(shifted_y)

  # Testing that post-intervention shift do not affect fit and predictions
  expect_equal(shifted$mcmc, baseline$mcmc, tolerance = 1e-8)
  expect_equal(shifted$predict, baseline$predict, tolerance = 1e-8)

  # Testing that time-wise causal effects are incremented by delta
  expected_shift <- array(
    rep(delta, each = sum(post)),
    dim = dim(baseline$general)
  )

  expect_equal(
    shifted$general - baseline$general,
    expected_shift,
    tolerance = 1e-8
  )

  # Testing that cumulative effects are incremented by delta * N.obs
  for (i in seq_along(horizons)) {
    original_effect <- baseline$general.effect[[i]]
    shifted_effect <- shifted$general.effect[[i]]
    n_post <- sum(post & dates <= horizons[i])

    expect_equal(
      shifted_effect[, "mean"] - original_effect[, "mean"],
      delta,
      tolerance = 1e-8
    )

    expect_equal(
      shifted_effect[, "cum.sum"] - original_effect[, "cum.sum"],
      n_post * delta,
      tolerance = 1e-8
    )
  }
})

test_that("matrix and data.frame inputs give equivalent results", {
  y <- as.matrix(exd[, c("y1", "y2", "y3")])
  X <- as.matrix(exd[, c("x1", "x2", "x3", "x4")])

  fit <- function(y, X) {
    set.seed(12)

    CausalMBSTS(
      y = y,
      components = c("trend", "seasonal"),
      seas.period = 7,
      X = X,
      dates = dates,
      int.date = int.date,
      s0.r = 0.1 * diag(3),
      s0.eps = 0.1 * diag(3),
      niter = 10,
      burn = 1,
      horizon = as.Date(c("2019-02-19", "2019-03-10"))
    )
  }

  matrix_result <- fit(y, X)
  dataframe_result <- fit(as.data.frame(y), as.data.frame(X))

  expect_equal(
    matrix_result,
    dataframe_result,
    tolerance = 1e-8
  )
})
