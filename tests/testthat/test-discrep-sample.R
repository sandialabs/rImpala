# The discrepancy update draws from N(P^-1 m, P^-1 / itemp) with
# P = I / tau + D' inv D. Several methods passed the precision P to
# chol_sample(), which takes a covariance; the draws were finite and had the
# right mean, so these check the spread against the closed form.

classes <- c("ModelmvBayes", "ModelmvBayes_GP", "ModelmvBayes_elastic",
             "ModelmvBayes_elastic_GP", "ModelBassPca_func")

mk_discrep <- function(cls, ny = 20) {
  set.seed(21)
  A <- matrix(stats::rnorm(ny * ny), ny)
  list(
    obj = structure(
      list(nd = 2, discrep_tau = 0.5,
           D = cbind(1, seq(0, 1, length.out = ny))),
      class = cls
    ),
    # correlated noise, so the off-diagonals of inv matter
    inv = solve(0.01 * (diag(ny) + crossprod(A) / ny)),
    yobs = stats::rnorm(ny, 0.3, 0.1),
    pred = stats::rnorm(ny, 0, 0.1)
  )
}

for (cls in classes) {
  test_that(paste("discrep_sample matches its full conditional:", cls), {
    s <- mk_discrep(cls)
    itemp <- 0.5
    P <- diag(2) / s$obj$discrep_tau + t(s$obj$D) %*% s$inv %*% s$obj$D
    V <- solve(P)
    mu <- c(V %*% t(s$obj$D) %*% s$inv %*% (s$yobs - s$pred))

    set.seed(22)
    n <- 5000
    draws <- t(replicate(n, c(discrep_sample(s$obj, s$yobs, s$pred,
                                             list(inv = s$inv), itemp))))

    # whitened draws should be standard normal
    z <- sweep(draws, 2, mu) %*% t(chol(P * itemp))
    expect_lt(max(abs(colMeans(z))), 5 / sqrt(n))
    expect_lt(max(abs(stats::cov(z) - diag(2))), 0.1)
  })

  test_that(paste("discrep_sample accepts vectors and one-row matrices:", cls), {
    s <- mk_discrep(cls)
    draw <- function(yobs, pred) {
      set.seed(23)
      c(discrep_sample(s$obj, yobs, pred, list(inv = s$inv), 1))
    }
    ref <- draw(s$yobs, s$pred)
    expect_length(ref, 2)
    expect_equal(draw(matrix(s$yobs, 1), matrix(s$pred, 1)), ref)
    expect_equal(draw(s$yobs, matrix(s$pred, 1)), ref)
  })
}

test_that("discrep_sample applies observation weights: ModelBassPca_func", {
  s <- mk_discrep("ModelBassPca_func")
  wt <- seq(0.2, 2, length.out = length(s$yobs))
  W <- diag(sqrt(wt))
  set.seed(24)
  got <- discrep_sample(s$obj, s$yobs, s$pred, list(inv = s$inv), 1, wt = wt)
  set.seed(24)
  want <- discrep_sample(s$obj, s$yobs, s$pred, list(inv = W %*% s$inv %*% W), 1)
  expect_equal(got, want)
})
