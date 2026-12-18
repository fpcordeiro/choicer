# Identification before the draws (run_mxlogit(identification = )), the
# preparation's two keep-back rules, and pinned parameters in the variance.
#
# A mixed logit's likelihood depends on the parameters only through the law of
# each unit's utility differences: their location (linear in the fixed
# coefficients, the constants and the random coefficients' means) and their
# spread (the random coefficients' covariance on the unit's own differences).
# Along a direction that leaves every unit's location as it is the likelihood
# is exactly flat, whatever the draws; along one that leaves every unit's law
# of the spread as it is, the integrated likelihood is, and the simulated one
# moves by simulation error. A location dependence is pinned at 0 with a
# warning where the other parameters can absorb the pin, and stops the fit
# where their ranges may not let them; a spread dependence stops it; so does a
# lone column of zeros with an outside option; a direction that only a
# log-normal coefficient's shape determines passes with a message.

# A fit with S draws per likelihood unit; its messages muffled unless `loud`
id_fit <- function(p, S = 30L, ..., loud = FALSE) {
  U <- if (is.null(p$Ti)) p$N else length(p$Ti)
  fit <- function() {
    run_mxlogit(input_data = p, eta_draws = get_halton_normals(S, U, ncol(p$W)), ...)
  }
  if (loud) fit() else suppressMessages(fit())
}

# The value of `expr`, with the messages and warnings it signalled, muffled
# (a fit's messages reach it only from id_fit(loud = TRUE))
id_collect <- function(expr) {
  msgs <- character()
  warns <- list()
  value <- withCallingHandlers(expr,
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warns[[length(warns) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
  list(value = value, messages = msgs, warnings = warns)
}
id_warnings <- function(res) {
  Filter(function(w) inherits(w, "choicer_unidentified_specification"), res$warnings)
}

# The check's own list, on the parameters run_mxlogit() would give the model;
# `fixed` pins some by name, `lower` and `upper` bound some
id_check <- function(p, rc_dist = NULL, rc_mean = FALSE, use_asc = TRUE, fixed = NULL,
                     lower = NULL, upper = NULL) {
  K <- ncol(p$W)
  ij <- if (isTRUE(p$rc_correlation)) which(upper.tri(diag(K), TRUE), arr.ind = TRUE)[, 2:1, drop = FALSE]
  L <- if (is.null(ij)) paste0("L_", seq_len(K), seq_len(K)) else paste0("L_", ij[, 1L], ij[, 2L])
  codes <- p$alt_mapping[[1L]]
  asc <- if (use_asc) paste0("ASC_", codes[codes != if (p$include_outside_option) 0L else 1L])
  blocks <- list(beta = colnames(p$X), mu = if (rc_mean) paste0("Mu_", colnames(p$W)),
                 sigma = L, asc = asc)
  nm <- unlist(blocks, use.names = FALSE)
  map <- split(seq_along(nm), factor(rep(names(blocks), lengths(blocks)), names(blocks)))
  at <- match(names(fixed), nm)
  stopifnot(!anyNA(at))
  bounds <- lapply(c(-Inf, Inf), function(b) replace(rep(b, length(nm)), at, fixed))
  if (length(lower)) bounds[[1L]][match(names(lower), nm)] <- lower
  if (length(upper)) bounds[[2L]][match(names(upper), nm)] <- upper
  .mxl_identification(p, rc_dist %||% rep(0L, K), rc_mean, bounds[[1L]], bounds[[2L]],
                      nm, map[lengths(map) > 0L])
}

# A location space whose exact directions are a given null space's, over
# parameters 1 to nrow(null) on unit-norm columns: their R factor spans the
# complement
id_space <- function(null) {
  p <- nrow(null)
  list(core = null, full = identity, null = null, cand = seq_len(p), lscale = numeric(p),
       unit = integer(p), alone = list(),
       ex = list(nt = p, parts = list(list(cols = seq_len(p), Rw = t(.complement(null)),
                                           lam = rep(1, p))),
                 tau = .ident_tau(p), Q = matrix(0, 0L, p), QA = matrix(0, 0L, p),
                 G = matrix(0, 0L, 0L)))
}

# x and z vary over alternatives, age is the situation's own, and
# xa = x + age + e z: within situations xa and x differ by e z alone
id_near <- function(e = 2^-24, seed = 317L, N = 450L, J = 3L) {
  set.seed(seed)
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  d$x <- sample(-2:2, n, TRUE)
  d$z <- sample(-2:2, n, TRUE)
  d$age <- rep(sample(10:40, N, TRUE), each = J)
  d$w <- stats::rnorm(n)
  d$xa <- d$x + d$age + e * d$z
  u <- 0.5 * d$x + 1.8 * d$z - log(-log(stats::runif(n)))
  d$choice <- as.integer(d$alt == rep(max.col(t(matrix(u, J)), "first"), each = J))
  d
}

# A cross-section of N situations of J alternatives: x and w vary over
# alternatives, age is the situation's own, xa = x + age
id_b1 <- function(seed = 2L, N = 300L, J = 3L) {
  set.seed(seed)
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  d$price <- stats::runif(nrow(d), 1, 3)
  d$age <- rep(stats::runif(N, 20, 60), each = J)
  d$xa <- d$x + d$age
  d$cl <- ceiling(d$id / 4)
  v <- 1.5 * d$x - d$price + d$w * stats::rnorm(nrow(d), 0.5, 0.8)
  u <- matrix(v - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  d
}

# A panel of P decision makers with T situations of J alternatives; with
# `markets`, odd decision makers choose among alternatives 1 and 2 and even
# ones among 3 and 4, so the two groups share no situation
id_panel <- function(seed, P = 150L, T = 4L, J = 4L, markets = FALSE) {
  set.seed(seed)
  N <- P * T
  d <- data.frame(person = rep(seq_len(P), each = T * J),
                  id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  if (markets) {
    mkt <- rep(rep(1:2, length.out = P), each = T * J)
    d$alt <- ifelse(mkt == 1L, 0L, J) + rep(seq_len(J), N)
  }
  d$x <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  d$q <- c(1.5, -0.2, 0.7, 2.4, 0.1, -1, 0.3, 0.9)[d$alt]
  b <- stats::rnorm(P, 0.5, 1)
  v <- c(0, 0.4, -0.2, 0.3, 0.1, -0.1, 0.2, 0)[d$alt] + d$x + d$w * b[d$person]
  u <- matrix(v - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(rep(seq_len(J), N) == rep(apply(u, 2L, which.max), each = J))
  d
}

# Alternative dummies dA, dB (and dC) in a panel of P decision makers with T
# situations of all J alternatives
id_dummies <- function(seed, P, T, J) {
  set.seed(seed)
  N <- P * T
  d <- data.frame(person = rep(seq_len(P), each = T * J),
                  id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  for (j in seq_len(J)) d[[paste0("d", LETTERS[j])]] <- as.numeric(d$alt == j)
  b <- matrix(stats::rnorm(P * J), P)
  v <- c(0, 0.3, -0.3)[d$alt] + d$x + b[cbind(d$person, d$alt)]
  u <- matrix(v - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  d
}

# --- the preparation's keep-backs ---------------------------------------------

test_that("rule (a) keeps back columns collinear only at their levels, without an outside option", {
  set.seed(3L)
  N <- 300L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  # two time stamps seconds apart, at the scale of 1.7e9 seconds
  d$t1 <- 1.7e9 + stats::rnorm(nrow(d), 0, 30)
  d$t2 <- d$t1 + 5 + stats::rnorm(nrow(d), 0, 1)
  u <- matrix(d$x + 0.05 * (d$t2 - d$t1) - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  # the levels QR alone drops t2
  expect_lt(qr(as.matrix(d[c("t1", "t2", "x")]), tol = 1e-7)$rank, 3L)
  # kept back in its place, so that the fit's parameters follow covariate_cols
  res <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("t1", "t2", "x"), "x"))
  expect_identical(colnames(res$value$X), c("t1", "t2", "x"))
  expect_false(any(grepl("collinearity", res$messages)))
  # with an outside option the levels decide, as before
  res <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("t1", "t2", "x"), "x",
                                     include_outside_option = TRUE))
  expect_identical(colnames(res$value$X), c("t1", "x"))
  expect_true(any(grepl("dropped due to collinearity: t2", res$messages)))
})

test_that("rule (b) keeps back W's drops when every diagonal spread is identified", {
  set.seed(31L)
  P <- 200L
  T <- 3L
  J <- 3L
  N <- P * T
  d <- data.frame(person = rep(seq_len(P), each = T * J),
                  id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w1 <- stats::rnorm(nrow(d))
  d$w2 <- stats::rnorm(nrow(d))
  d$w3 <- d$w1 + d$w2
  d$choice <- as.integer(d$alt == rep(sample(seq_len(J), N, TRUE), each = J))
  for (person in list("person", NULL)) {
    res <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2", "w3"),
                                       person_col = person))
    expect_identical(colnames(res$value$W), c("w1", "w2", "w3"))
    expect_identical(res$value$random_var_dropped,
                     list(within = integer(), collinear = integer(), kept_back = 3L))
    expect_length(res$messages, 0L)
  }
  # under a full factor the drop stands, as before
  res <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2", "w3"),
                                     person_col = "person", rc_correlation = TRUE))
  expect_identical(colnames(res$value$W), c("w1", "w2"))
  expect_identical(res$value$random_var_dropped, list(within = integer(), collinear = 3L))
  # a column twice another: no spread separates them, and the drop restricts nothing
  d$w2 <- 2 * d$w1
  res <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2"),
                                     person_col = "person"))
  expect_identical(colnames(res$value$W), "w1")
  expect_identical(res$messages, "The following variables were dropped due to collinearity: w2\n")
})

test_that("rule (b) keeps the columns whose variances add up to every other's", {
  # w2 is zero for half of the decision makers and w1 for the others, and
  # w3 = w1 - w2: w1's coefficient gives both groups one variance, w2's the
  # second's and w3's the first's. w2 and w3 cover any pair of variances, w1
  # and w2 only those with the second group's the larger. Every order keeps
  # w2 and w3.
  set.seed(4L)
  P <- 40L
  T <- 3L
  J <- 3L
  N <- P * T
  d <- data.frame(person = rep(seq_len(P), each = T * J),
                  id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w1 <- stats::rnorm(nrow(d))
  d$w2 <- ifelse(d$person %% 2 == 0, d$w1, 0)
  d$w3 <- d$w1 - d$w2
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  w <- c("w1", "w2", "w3")
  for (o in list(1:3, c(1L, 3L, 2L), c(2L, 1L, 3L), c(2L, 3L, 1L), c(3L, 1L, 2L), 3:1)) {
    res <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", "x", w[o], person_col = "person"))
    expect_setequal(colnames(res$value$W), c("w2", "w3"))
    expect_identical(res$value$random_var_dropped$collinear, match(1L, o))
    expect_true(any(res$messages == "The following variables were dropped due to collinearity: w1\n"))
    expect_false(any(grepl("restricts the model", res$messages)))
  }
  # in the first order the levels' check would have dropped w3: a message
  # says why w1 went instead, and w3 follows W's others
  res <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", "x", w, person_col = "person"))
  expect_identical(colnames(res$value$W), c("w2", "w3"))
  expect_identical(res$value$random_var_dropped,
                   list(within = integer(), collinear = 1L, kept_back = 3L, swapped = 1L))
  expect_true(any(grepl("the collinearity check drops w1 rather than w3: the variances",
                        res$messages, fixed = TRUE)))
  # under a full factor either pair is the same model: the levels decide
  res <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", "x", w, person_col = "person",
                                     rc_correlation = TRUE))
  expect_identical(colnames(res$value$W), c("w1", "w2"))

  # four groups of decision makers, and four columns that are z in two of
  # them each, around a ring: w1 + w3 = w2 + w4 = z. No three of them cover
  # the fourth's variances, and the four spreads are not identified: the drop
  # stands and restricts the model, with a message.
  g <- d$person %% 4
  for (k in 1:4) d[[paste0("w", k)]] <- ifelse(g == k - 1 | g == k %% 4, d$x, 0)
  res <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", "x", paste0("w", 1:4),
                                     person_col = "person"))
  expect_identical(colnames(res$value$W), c("w1", "w2", "w3"))
  expect_true(any(grepl("Under a diagonal Cholesky factor, dropping w4 restricts the model",
                        res$messages, fixed = TRUE)))
})

test_that("rule (b) keeps the same columns in every order of random_var_cols", {
  # b = a + age varies within situations as a does, and c = b + z: a, z and c
  # add up to any variance that b's could add, and none of the three is
  # redundant, whichever the levels' check drops first
  set.seed(8L)
  P <- 40L
  T <- 3L
  J <- 3L
  N <- P * T
  d <- data.frame(person = rep(seq_len(P), each = T * J),
                  id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$a <- stats::rnorm(nrow(d))
  d$b <- d$a + rep(stats::rnorm(N), each = J)
  d$z <- stats::rnorm(nrow(d))
  d$c <- d$b + d$z
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  cols <- c("a", "b", "z", "c")
  orders <- as.matrix(expand.grid(rep(list(1:4), 4L)))
  orders <- orders[apply(orders, 1L, function(o) !anyDuplicated(o)), ]
  expect_identical(nrow(orders), 24L)
  for (i in seq_len(24L)) {
    p <- suppressMessages(prepare_mxl_data(d, "id", "alt", "choice", "x", cols[orders[i, ]],
                                           person_col = "person"))
    expect_setequal(colnames(p$W), c("a", "z", "c"))
    expect_identical(id_check(p)$n_spread, 0L)
  }
})

test_that("a vector is in a cone where nonnegative weights give it", {
  A <- cbind(c(1, 0, 0), c(0, 1, 0), c(1, 1, 0) / sqrt(2))
  expect_true(.in_cone(A, c(0.6, 0.8, 0)))
  expect_true(.in_cone(A, c(0, 1, 0)))
  expect_false(.in_cone(A, c(1, -0.01, 0) / sqrt(1 + 1e-4)))
  expect_false(.in_cone(A, c(0, 0, 1)))
  expect_false(.in_cone(A[, 0L], c(1, 0, 0)))
  # a ring of four rays in three dimensions: each outside the others' cone
  R <- rbind(c(1, 0, 0, 1), c(1, 1, 0, 0), c(0, 1, 1, 0), c(0, 0, 1, 1)) / sqrt(2)
  for (k in 1:4) expect_false(.in_cone(R[, -k], R[, k]))
  expect_true(.in_cone(R, rep(0.5, 4)))
})

test_that("a situation where W takes one value reveals no spread (rule (b), the check)", {
  # Half the situations vary only w1 and half only w2; the first few take one
  # value of both. With w3 = w1 + w2 under a diagonal factor, a situation
  # reveals s1^2 + s3^2 or s2^2 + s3^2, never the three spreads apart, so
  # rule (b) leaves the levels QR's drop of w3. Centering a situation of one
  # value on its mean left rounding, which a unit's relative rank counted as
  # variation of every column.
  sim <- function(n_const, seed, N = 600L, J = 6L) {
    set.seed(seed)
    d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
    kind <- rep(1:2, length.out = N)[d$id]
    kind[d$id <= n_const] <- 3L
    d$x <- stats::rnorm(nrow(d))
    d$w1 <- ifelse(kind == 1L, stats::rnorm(nrow(d)), stats::rnorm(N)[d$id])
    d$w2 <- ifelse(kind == 2L, stats::rnorm(nrow(d)), stats::rnorm(N)[d$id])
    d$w3 <- d$w1 + d$w2
    d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
    d
  }
  for (seed in 1:3) {
    d <- sim(5L, seed)
    res <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2", "w3")))
    expect_identical(colnames(res$value$W), c("w1", "w2"))
    expect_identical(res$value$random_var_dropped, list(within = integer(), collinear = 3L))
    expect_false(any(grepl("restricts the model", res$messages)))
  }
  # with w3 in W (an input_data built by hand), the check finds the spread
  # that no situation reveals, and the fit stops
  p <- res$value
  expect_identical(unname(p$W[, "w1"]), d$w1)
  p$W <- cbind(p$W, w3 = d$w3)
  expect_error(id_fit(p), "The random coefficients' covariance is not identified", fixed = TRUE)
  # under a full factor, the correlation of w1's and w2's coefficients stays
  # unrevealed with situations of one value
  p <- prepare_mxl_data(sim(20L, 101L, N = 1200L), "id", "alt", "choice", "x", c("w1", "w2"),
                        rc_correlation = TRUE)
  expect_error(id_fit(p), "no choice situation reveals Sigma_21 (", fixed = TRUE)
})

test_that("a kept-back random coefficient goes after W's others; rc_dist follows it", {
  set.seed(32L)
  N <- 300L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w1 <- stats::rnorm(nrow(d))
  d$w2 <- stats::rnorm(nrow(d))
  d$w3 <- d$w1 + d$w2
  d$w4 <- stats::rnorm(nrow(d))
  d$choice <- as.integer(d$alt == rep(sample(seq_len(J), N, TRUE), each = J))
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2", "w3", "w4"))
  expect_identical(colnames(p$W), c("w1", "w2", "w4", "w3"))
  expect_identical(p$random_var_dropped$kept_back, 3L)
  # rc_dist given for random_var_cols follows the columns to W's order
  f <- id_fit(p, 10L, rc_dist = c(0L, 0L, 1L, 0L), control = list(maxeval = 5L))
  expect_identical(as.integer(f$rc_dist), c(0L, 0L, 0L, 1L))
  # bounds named by the Cholesky factor would bind other coefficients
  expect_error(id_fit(p, 10L, lower = c(L_33 = -5), control = list(maxeval = 5L)),
               "kept w3 at the end of W, which its collinearity check would have dropped")
})

test_that("after an exchange of columns, an argument by position binds none of them", {
  # w1 is w2 or w3 by the decision maker: W keeps w2 and w3 where the levels'
  # check alone keeps w1 and w2. An rc_dist or bounds meant for w1 and w2
  # would fit another model without a word.
  set.seed(4L)
  P <- 40L
  T <- 3L
  J <- 3L
  N <- P * T
  d <- data.frame(person = rep(seq_len(P), each = T * J),
                  id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w1 <- stats::rnorm(nrow(d))
  d$w2 <- ifelse(d$person %% 2 == 0, d$w1, 0)
  d$w3 <- d$w1 - d$w2
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  d$w0 <- stats::rnorm(nrow(d))
  prep <- function(w) {
    suppressMessages(prepare_mxl_data(d, "id", "alt", "choice", "x", w, person_col = "person"))
  }
  quick <- list(maxeval = 3L)
  fit <- function(p, ...) id_fit(p, 10L, use_asc = FALSE, control = quick, ...)
  p <- prep(c("w1", "w2", "w3"))
  fix <- "Leave w1 out of `random_var_cols` and put w3 last in it, or leave out w3 to keep w1."
  expect_error(fit(p, rc_dist = c(1L, 0L)), fix, fixed = TRUE)
  expect_error(fit(p, rc_dist = c(1L, 0L)), "the columns kept are w2, w3, in this order", fixed = TRUE)
  expect_error(fit(p, rc_dist = c(1L, 0L, 0L)), fix, fixed = TRUE)
  expect_error(fit(p, lower = c(-Inf, 0, -Inf), upper = c(Inf, 0, Inf)), fix, fixed = TRUE)
  expect_error(fit(p, lower = c(-Inf, -5, -5)), "the random coefficients they bind are those on w2, w3",
               fixed = TRUE)
  expect_error(fit(p, lower = c(L_11 = -5)), fix, fixed = TRUE)
  # what treats both alike, or names the parameter, means one thing
  expect_identical(fit(p, rc_dist = c(0L, 0L))$rc_dist, c(0L, 0L))
  expect_identical(unname(fit(p, lower = c(0.2, -Inf, -Inf))$coefficients[[1L]] >= 0.2), TRUE)
  expect_identical(fit(p, rc_mean = TRUE, upper = c(Mu_w3 = 0), lower = c(Mu_w3 = 0))$pinned,
                   c(Mu_w3 = 3L))
  # either choice of columns takes them
  expect_identical(fit(prep(c("w2", "w3")), rc_dist = c(1L, 0L))$rc_dist, c(1L, 0L))
  f <- fit(prep(c("w1", "w2")), lower = c(-Inf, 0, -Inf), upper = c(Inf, 0, Inf))
  expect_identical(colnames(f$data$W), c("w1", "w2"))
  expect_identical(f$pinned, c(L_11 = 2L))
  # with w0 before them, the first position is w0's in either reading: a
  # setting there binds w0, one on the exchanged positions does not
  p <- prep(c("w0", "w1", "w2", "w3"))
  expect_identical(colnames(p$W), c("w0", "w2", "w3"))
  expect_identical(fit(p, rc_dist = c(1L, 0L, 0L))$rc_dist, c(1L, 0L, 0L))
  expect_identical(colnames(fit(p, lower = c(-Inf, -3, -Inf, -Inf))$data$W), c("w0", "w2", "w3"))
  fix <- "Leave w1 out of `random_var_cols` and put w3 last in it, or leave out w3 to keep w1."
  expect_error(fit(p, rc_dist = c(0L, 1L, 0L)), fix, fixed = TRUE)
  expect_error(fit(p, lower = c(-Inf, -Inf, -3, -Inf)), fix, fixed = TRUE)
})

test_that("after a move, an argument by position must read the same in both orders", {
  set.seed(32L)
  N <- 150L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w1 <- stats::rnorm(nrow(d))
  d$w2 <- stats::rnorm(nrow(d))
  d$w3 <- d$w1 + d$w2
  d$w4 <- stats::rnorm(nrow(d))
  d$age <- rep(stats::rnorm(N), each = J)
  d$choice <- as.integer(d$alt == rep(sample(seq_len(J), N, TRUE), each = J))
  prep <- function(w) {
    suppressWarnings(prepare_mxl_data(d, "id", "alt", "choice", "x", w))
  }
  fit <- function(p, ...) id_fit(p, 10L, use_asc = FALSE, control = list(maxeval = 3L), ...)
  # W is w1, w2, w4, w3: the third spread is w4's, not w3's
  p <- prep(paste0("w", 1:4))
  third <- c(-Inf, -Inf, -Inf, 0, -Inf)
  expect_error(fit(p, lower = third, upper = replace(third, third < 0, Inf)),
               "those on w1, w2, w4, w3, in this order. Put w3 last in `random_var_cols`.", fixed = TRUE)
  expect_error(fit(p, lower = c(L_33 = 0)), "Put w3 last in `random_var_cols`.", fixed = TRUE)
  expect_identical(fit(p, lower = c(-Inf, rep(-5, 4L)))$data_spec$random_var_cols, paste0("w", 1:4))
  # a bound on the first spread alone, or one for both of the two that
  # change places, reads the same in both orders
  expect_identical(fit(p, lower = c(-Inf, -3, -Inf, -Inf, -Inf))$data_spec$random_var_cols,
                   paste0("w", 1:4))
  expect_identical(fit(p, lower = c(-Inf, -Inf, -Inf, -4, -4))$data_spec$random_var_cols,
                   paste0("w", 1:4))
  q <- prep(paste0("w", c(1, 2, 4, 3)))
  expect_identical(colnames(q$W), colnames(p$W))
  expect_identical(fit(q, lower = third, upper = replace(third, third < 0, Inf))$pinned, c(L_33 = 4L))
  # a column dropped besides: an entry per column kept could follow either order
  p <- prep(c("age", "w1", "w2", "w3", "w4"))
  expect_identical(colnames(p$W), c("w1", "w2", "w4", "w3"))
  expect_error(fit(p, rc_dist = c(0L, 0L, 1L, 0L)),
               "Leave age out of `random_var_cols` and put w3 last in it.", fixed = TRUE)
  expect_identical(fit(p, rc_dist = c(1L, 0L, 0L, 0L))$rc_dist, c(1L, 0L, 0L, 0L))
  expect_identical(fit(p, rc_dist = c(0L, 0L, 0L, 1L, 0L))$rc_dist, c(0L, 0L, 0L, 1L))
  # under a full factor, time stamps that look collinear at their levels: t2
  # goes last (rule (a)). Row k of the Cholesky factor has on column j an
  # entry that depends on the first j columns, in their order, and a diagonal
  # that depends on the set of the columns before it. So w4's and t2's
  # entries on w1 and t1, which keep their places, are the same in both
  # orders, each in its own row; the others are not
  S <- matrix(c(4, 1, 0.5, 1.2, 1, 3, 0.8, -0.6, 0.5, 0.8, 2, 0.3, 1.2, -0.6, 0.3, 2.5), 4L)
  caller <- t(chol(S))
  moved <- t(chol(S[c(1, 2, 4, 3), c(1, 2, 4, 3)]))
  expect_equal(moved[3:4, 1:2], caller[4:3, 1:2])
  expect_gt(min(abs(diag(moved)[3:4] - diag(caller)[4:3])), 0.01)
  d$t1 <- 1e9 + stats::rnorm(nrow(d))
  d$t2 <- 1e9 + stats::rnorm(nrow(d))
  p <- suppressWarnings(prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "t1", "t2", "w4"),
                                         rc_correlation = TRUE))
  expect_identical(colnames(p$W), c("w1", "t1", "w4", "t2"))
  # x, then L_11, L_21, L_22, L_31, L_32, L_33, L_41, L_42, L_43, L_44: the
  # rows of w1 and t1 stand; the entries on w1 and t1 stand where w4's and
  # t2's rows have the same bounds (5 and 8, 6 and 9); L_33, L_43 and L_44
  # take none
  b <- rep(-Inf, 11L)
  for (at in list(2L, 3:4, c(5L, 8L), c(6L, 9L), c(5:6, 8:9))) {
    expect_identical(colnames(fit(p, lower = replace(b, at, -3))$data$W), colnames(p$W))
  }
  for (at in list(5L, 7L, 10L, c(7L, 11L), c(5:6, 8:10))) {
    expect_error(fit(p, lower = replace(b, at, -3)),
                 "the random coefficients they bind are those on w1, t1, w4, t2, in this order. Put t2 last in `random_var_cols`.",
                 fixed = TRUE)
  }
})

test_that("a malformed argument or design gets the error it got before the check", {
  d <- id_panel(9L, P = 40L, T = 2L, J = 3L)
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("w", "q"), person_col = "person")
  fit <- function(p, ...) id_fit(p, 5L, control = list(maxeval = 3L), se_method = "bhhh", ...)
  for (bad in list(1L, c(1L, 0L, 1L), "a", c("0", "1"), list(0, 1))) {
    expect_error(fit(p, rc_dist = bad), "rc_dist must be a vector of length K_w (2), one entry per column of W (w, q)",
                 fixed = TRUE)
  }
  # anything but 1 is normal, NA too
  expect_identical(id_check(p, rc_dist = c(1L, NA))$sp$rc_dist, c(1L, 0L))
  expect_s3_class(fit(p, rc_dist = c(TRUE, FALSE)), "choicer_mxl")
  edit <- function(name, f) {
    p[[name]] <- f(p[[name]])
    p
  }
  expect_error(fit(edit("M", function(M) replace(M, 1L, M[1L] + 1L))), "X has 240 rows but sum(M) is 241", fixed = TRUE)
  expect_error(fit(edit("M", function(M) replace(M, 1L, 0L))), "M must be positive")
  expect_error(fit(edit("Ti", function(Ti) replace(Ti, 2L, NA))), "Ti must be positive")
  expect_error(fit(edit("Ti", function(Ti) replace(Ti, 1L, 7L))), "sum(Ti) (85) does not match", fixed = TRUE)
  expect_error(fit(edit("X", function(X) X[-1L, , drop = FALSE])), "X has 239 rows but sum(M) is 240", fixed = TRUE)
  expect_error(fit(edit("alt_idx", function(a) replace(a, 1L, 9L))), "alt_idx references alternative 9")
  expect_error(fit(edit("alt_idx", function(a) a[-1L])), "does not match the number of rows of X")
})

test_that("the check reads a W with a row per alternative as the kernels do", {
  d <- id_panel(9L, P = 60L, T = 2L, J = 4L)
  d$q2 <- c(0.2, 1, -0.4, 0.6)[d$alt]
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("q", "q2"), person_col = "person")
  a <- p
  a$W <- p$W[match(1:4, p$alt_idx), , drop = FALSE]
  for (rc_dist in list(c(0L, 0L), c(1L, 0L))) {
    x <- id_check(p, rc_dist = rc_dist, rc_mean = TRUE)
    y <- id_check(a, rc_dist = rc_dist, rc_mean = TRUE)
    expect_equal(y, x, tolerance = 1e-12)
    expect_length(x$location, 2L)
  }
  f <- lapply(list(p, a), id_fit, polish = "newton", control = list(maxeval = 200L))
  expect_equal(f[[2L]]$loglik, f[[1L]]$loglik, tolerance = 1e-9)
})

# --- the check before the draws ---------------------------------------------------

test_that("a location dependence is pinned at 0 with a warning, as the model without it", {
  d <- id_b1()
  p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("x", "xa"), "w"))$value
  p0 <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w")
  res <- id_collect(id_fit(p, polish = "newton"))
  w <- id_warnings(res)
  expect_length(w, 1L)
  expect_match(conditionMessage(w[[1L]]),
               "xa is not identified, so it is pinned at 0: within every choice situation its column is a combination of the column of x",
               fixed = TRUE)
  f <- res$value
  f0 <- id_fit(p0, polish = "newton")
  expect_identical(f$pinned, c(xa = 2L))
  expect_identical(f$identification$pinned, c(xa = 2L))
  expect_identical(unname(coef(f)[["xa"]]), 0)
  expect_true(is.na(f$se[["xa"]]))
  V <- vcov(f)
  expect_true(all(is.na(V["xa", ])) && all(is.na(V[, "xa"])))
  sh <- names(coef(f0))
  expect_equal(coef(f)[sh], coef(f0)[sh], tolerance = 1e-7)
  expect_equal(f$se[sh], f0$se[sh], tolerance = 1e-6)
  expect_equal(f$loglik, f0$loglik, tolerance = 1e-10)
  # "stop" stops before the draws; "none" fits as before, to the same maximum
  expect_error(id_fit(p, identification = "stop"), class = "choicer_unidentified_specification")
  expect_error(id_fit(p, identification = "stop"), "xa is not identified: within")
  res <- id_collect(id_fit(p, identification = "none", control = list(maxeval = 200L)))
  expect_length(id_warnings(res), 0L)
  expect_null(res$value$pinned)
  expect_null(res$value$identification)
  expect_equal(res$value$loglik, f0$loglik, tolerance = 1e-8)
  # Its information is singular only up to the rounding of x + age: whether
  # the inversion fails turns on the last bits, which vary with the platform
  # and, at two threads, from run to run. With xa an exact copy of x, the
  # information's two rows are equal bit for bit, the inversion fails every
  # time, and its message names the flat direction.
  p_copy <- p0
  p_copy$X <- cbind(p_copy$X, xa = p_copy$X[, "x"])
  res <- id_collect(id_fit(p_copy, identification = "none", control = list(maxeval = 200L),
                           loud = TRUE))
  expect_true(all(is.na(res$value$se)))
  expect_true(any(grepl("Its flat directions, one per eigenvalue below 1e-10 of the largest: x, xa (pin xa)",
                        res$messages, fixed = TRUE)))
})

test_that("a dependence that a column enters by little pins the parameter that needs it", {
  # xa = x + age + 2^-24 z and z at most 0: z enters the dependence by 2^-24
  # of what x and xa do, but it needs it, and only z's pin leaves the
  # maximum, x and xa absorbing it. The start is the model's own point with z
  # at -0.5 (x's and xa's coefficients, 3.9e7, cancel but for 0.5 x), and
  # each fit evaluates it alone. One thread: at two, the threads' order of
  # summation moves the last bits of such utilities.
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  e <- 2^-24
  d <- id_near(e)
  fit <- function(...) {
    id_collect(suppressMessages(run_mxlogit(
      d, "id", "alt", "choice", c("x", "xa", "z"), "w", S = 20L, use_asc = FALSE,
      lower = c(L_11 = -2), upper = c(z = 0, L_11 = -2),
      theta_init = c(0.5 - 2.3 / e, 2.3 / e, -0.5, -2), control = list(maxeval = 1L), ...)))
  }
  free <- fit(identification = "none")$value
  res <- fit()
  f <- res$value
  expect_identical(f$identification$pinned, c(z = 3L))
  # the start moves along the whole direction, z's part with it: its
  # log-likelihood stays
  expect_identical(coef(f)[["z"]], 0)
  expect_equal(unname(coef(f)[c("x", "xa")]), c(0.5 - 1.8 / e, 1.8 / e))
  expect_equal(f$loglik, free$loglik, tolerance = 1e-7)
  a <- f$identification$aliases$z
  expect_equal(unname(a[c("x", "xa")] / a[["z"]]), c(1, -1) / e, tolerance = 1e-6)
  # x and xa alone are nearly collinear, which is said, not pinned
  near <- Filter(function(w) inherits(w, "choicer_near_dependence"), res$warnings)
  expect_length(near, 1L)
})

test_that("a dependence among columns at a large level moves no constant", {
  # x at a level of 1e8 and xa = x + age: within situations their
  # differences are about 1, with the rounding of values of 1e8, and so are
  # the constants' levels of the dependence, which are 0. A bounded constant
  # (ASC_2, whose maximum is 0.59) is then no part of it, and xa is pinned.
  mk <- function(level) {
    set.seed(1L)
    N <- 300L
    J <- 3L
    d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
    n <- nrow(d)
    d$x <- level + stats::rnorm(n)
    d$age <- rep(stats::runif(N, 0, 50), each = J)
    d$xa <- d$x + d$age
    d$w <- stats::rnorm(n)
    u <- 0.5 * (d$x - level) + 0.6 * (d$alt == 2) - log(-log(stats::runif(n)))
    d$choice <- as.integer(d$alt == rep(max.col(t(matrix(u, J)), "first"), each = J))
    d
  }
  fit <- function(level) {
    res <- id_collect(suppressMessages(run_mxlogit(
      mk(level), "id", "alt", "choice", c("x", "xa"), "w", S = 20L,
      upper = c(ASC_2 = 1), control = list(maxeval = 300L))))
    expect_length(id_warnings(res), 1L)
    res$value
  }
  f0 <- fit(0)
  f8 <- fit(1e8)
  for (f in list(f0, f8)) {
    expect_identical(names(f$identification$pinned), "xa")
    expect_identical(names(f$identification$aliases$xa), c("x", "xa"))
    expect_gt(coef(f)[["ASC_2"]], 0.5)
  }
  expect_equal(f8$loglik, f0$loglik, tolerance = 1e-8)
})

test_that("the warning says when a column's variation is itself rounding", {
  # age2 = (x + age) - x is age but for the rounding of x + age, a few
  # thousandths of an ulp of its values in root mean square: no value per
  # situation removes that, and the warning says so; 1e15 + k varies by
  # 0.2 of its rounding, and its warning does not
  set.seed(3L)
  N <- 450L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  d$price <- stats::runif(nrow(d), 1, 3)
  d$age <- rep(stats::runif(N, 20, 60), each = J)
  d$age2 <- (d$x + d$age) - d$x
  d$xk <- 1e15 + sample(0:3, nrow(d), TRUE)
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  chk <- id_check(prepare_mxl_data(d, "id", "alt", "choice", c("price", "x", "age2"), "w"))
  expect_identical(names(chk$ill), "age2")
  expect_match(.ident_ill_text(chk$ill), fixed = TRUE, paste0(
    "Where the variation of age2 within situations is itself rounding, as that of a ",
    "variable that is constant within situations but computed through others can be, ",
    "it has none to estimate a coefficient from"))
  chk <- id_check(prepare_mxl_data(d, "id", "alt", "choice", c("price", "xk"), "w"))
  expect_identical(names(chk$ill), "xk")
  expect_no_match(.ident_ill_text(chk$ill), "itself rounding", fixed = TRUE)
})

test_that("a column that varies within situations stays free, whatever its values", {
  # x varies over alternatives in every situation but the first, where it is
  # 1e18 throughout: no situation's values set another's rounding, so x keeps
  # its slope, with a warning that its values dwarf its variation; so does
  # x = 1e15 + k, whose integer differences rounding cannot account for
  # alone. The fits are compared bit for bit, on one thread.
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  cls <- "choicer_near_dependence"
  set.seed(2026L)
  N <- 120L
  J <- 4L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- sample(0:3, nrow(d), TRUE)
  d$w <- stats::rnorm(nrow(d))
  d$price <- stats::runif(nrow(d), 1, 3)
  u <- 0.9 * d$x - d$price - log(-log(stats::runif(nrow(d))))
  d$choice <- as.integer(d$alt == rep(max.col(t(matrix(u, J)), "first"), each = J))
  big <- transform(d, x = ifelse(id == 1L, 1e18, x))
  shift <- transform(d, x = 1e15 + x)
  for (e in list(big, shift)) {
    chk <- id_check(prepare_mxl_data(e, "id", "alt", "choice", c("price", "x"), "w"))
    expect_length(chk$location, 0L)
    expect_null(chk$near)
    expect_identical(names(chk$ill), "x")
    # as a random coefficient, alone: its spread too
    chk <- id_check(prepare_mxl_data(e, "id", "alt", "choice", "price", "x"))
    expect_identical(chk$n_spread, 0L)
    expect_identical(names(chk$ill), "x")
  }
  # next to another random coefficient, the first situation's values leave
  # the other situations' forms as they are
  expect_identical(id_check(prepare_mxl_data(big, "id", "alt", "choice", "price", c("w", "x")))$n_spread,
                   0L)
  # where every situation's values dwarf x's variation, the units read x's
  # differences, as of the centered column, which the model cannot tell from
  # it: next to w, its spread is identified too, whatever the sample's size
  # or the factor (the forms' errors once charged x's values' rounding, and
  # the verdict turned on which units' largest rows lay along x)
  mk <- function(n) {
    e <- data.frame(id = rep(seq_len(n), each = J), alt = rep(seq_len(J), n))
    e$x <- 1e15 + sample(0:3, nrow(e), TRUE)
    e$w <- stats::rnorm(nrow(e))
    e$price <- stats::runif(nrow(e), 1, 3)
    e$choice <- as.integer(e$alt == rep(sample(J, n, TRUE), each = J))
    e
  }
  for (n in c(60L, 120L, 240L, 450L)) for (rcc in c(FALSE, TRUE)) {
    chk <- id_check(prepare_mxl_data(mk(n), "id", "alt", "choice", "price", c("w", "x"),
                                     rc_correlation = rcc))
    expect_identical(chk$n_spread, 0L)
    expect_identical(names(chk$ill), "x")
  }
  # the fit is the unchecked one, with the warning
  p <- prepare_mxl_data(big, "id", "alt", "choice", c("price", "x"), "w")
  res <- id_collect(id_fit(p, 10L, control = list(maxeval = 40L)))
  ill <- Filter(function(w) inherits(w, cls), res$warnings)
  expect_length(ill, 1L)
  expect_match(conditionMessage(ill[[1L]]), "x varies within choice situations by only ",
               fixed = TRUE)
  expect_length(id_warnings(res), 0L)
  g <- suppressWarnings(id_fit(p, 10L, control = list(maxeval = 40L), identification = "none"))
  expect_identical(res$value$loglik, g$loglik)
  # a dependence of the columns counts against the values of its own
  # situations: xa = x + age, with x 1e15 more in the first one (where x - xa
  # is 1e15 - age, one value but for the rounding of 1e15). It is x, whose
  # values dwarf its variation, that is pinned: xa then carries the effect
  # without the 1e15
  d$age <- rep(stats::runif(N, 20, 60), each = J)
  d$xa <- d$x + d$age
  big <- transform(d, x = x + 1e15 * (id == 1L))
  chk <- id_check(prepare_mxl_data(big, "id", "alt", "choice", c("price", "x", "xa"), "w"))
  expect_identical(vapply(chk$location, `[[`, 1L, "pivot"), 2L)
})

test_that("a column that a dependence does not involve cannot hide where it breaks", {
  # B = A but in the last three situations, where C, which no dependence
  # involves, is 1e14 more: divided by all the columns' magnitudes, those
  # rows took B - A's break down to rounding, and the check pinned B, a
  # change of the fit. Read against the dependence's own columns, the break
  # counts. So in W, where it stopped the fit, and where the level is in
  # the situation that first links alternative 4 to the others, through the
  # constants' levels.
  set.seed(1L)
  N <- 60L
  J <- 4L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$price <- stats::runif(nrow(d), 1, 3)
  d$A <- stats::rnorm(nrow(d))
  s <- d$id > N - 3L
  d$B <- d$A + ifelse(s, stats::rnorm(nrow(d)), 0)
  d$C <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  chk <- id_check(prepare_mxl_data(transform(d, C = C + 1e14 * s), "id", "alt", "choice",
                                   c("price", "A", "B", "C"), "w"))
  expect_length(chk$location, 0L)
  chk <- id_check(prepare_mxl_data(transform(d, C = C + 1e15 * s), "id", "alt", "choice",
                                   "price", c("A", "B", "C")))
  expect_identical(chk$n_spread, 0L)
  alts <- lapply(seq_len(N), function(i) if (i <= 5L) 1:3 else 1:4)
  e <- data.frame(id = rep(seq_len(N), lengths(alts)), alt = unlist(alts))
  n <- nrow(e)
  e$price <- stats::runif(n, 1, 3)
  e$A <- stats::rnorm(n)
  e$w <- stats::rnorm(n)
  e$C <- stats::rnorm(n)
  e$B <- e$A + ifelse(e$alt == 4L, stats::rnorm(n), 0)
  e$choice <- as.integer(stats::ave(seq_len(n), e$id, FUN = function(i) {
    seq_along(i) == sample(length(i), 1L)
  }))
  chk <- id_check(prepare_mxl_data(transform(e, C = C + 1e15 * (id == 6L)), "id", "alt",
                                   "choice", c("price", "A", "B", "C"), "w"))
  expect_length(chk$location, 0L)
  # nor can a column of another exact dependence: x2 = x1, with x1 1e15
  # more in the situations where B breaks from A (kept by hand, as the
  # preparation would drop x2), is pinned alone
  d$x1 <- stats::rnorm(nrow(d)) + 1e15 * s
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("price", "A", "B", "x1"), "w")
  p$X <- cbind(p$X, x2 = d$x1)
  chk <- id_check(p)
  expect_identical(vapply(chk$location, `[[`, 1L, "pivot"), 5L)
  # a break that is small next to B's variation, but well beyond rounding,
  # is a near dependence, which warns, and not an exact one (a level per
  # situation keeps B through the preparation)
  d$z <- stats::rnorm(nrow(d))
  d$age <- rep(stats::runif(N), each = J)
  chk <- id_check(prepare_mxl_data(transform(d, B = A + age + 1e-9 * s * z, C = C + 1e14 * s),
                                   "id", "alt", "choice", c("price", "A", "B", "C"), "w"))
  expect_length(chk$location, 0L)
  expect_identical(sort(chk$near$par), c(2L, 3L))
})

test_that("a dependence that shares a column cannot hide where another breaks", {
  # D = C + A + age exactly, and B = A but in the last three situations,
  # where C and D are 1e15 more: read on all four columns, B - A's break was
  # rounding there, beside D - C - A, and the check pinned B too. B - A
  # leaves out C and D, and on A and B alone it breaks: one pin, of the
  # dependence that holds on its own columns, in either order of the columns
  set.seed(1L)
  N <- 60L
  J <- 4L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$price <- stats::runif(nrow(d), 1, 3)
  d$A <- stats::rnorm(nrow(d))
  d$C <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  s <- d$id > N - 3L
  d$B <- d$A + ifelse(s, stats::rnorm(nrow(d)), 0)
  d$D <- d$C + d$A + rep(stats::runif(N, 20, 60), each = J)
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  for (cols in list(c("price", "A", "B", "C", "D"), c("D", "C", "B", "A", "price"))) {
    p <- prepare_mxl_data(d, "id", "alt", "choice", cols, "w")
    p$X[s, c("C", "D")] <- p$X[s, c("C", "D")] + 1e15
    chk <- id_check(p)
    expect_length(chk$location, 1L)
    expect_identical(sort(cols[chk$location[[1L]]$support]), c("A", "C", "D"))
    expect_null(chk$near)
  }
})

test_that("a column whose coefficient a dependence needs is taken back where others crush it", {
  # D = A + B + 1e-9 F + age, F varying only in the last ten situations,
  # where C, which no dependence involves, is 1e9 more: read on all the
  # columns, F's term was rounding's there, and read without F, D - A - B
  # broke by 1e-9 F: no pin, and a near dependence. F's values, not C's
  # magnitudes, bring the dependence back: F is taken back and D pinned
  set.seed(1L)
  N <- 120L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$A <- stats::rnorm(nrow(d))
  d$B <- stats::rnorm(nrow(d))
  d$C <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  s <- d$id > N - 10L
  d$F <- ifelse(s, stats::rnorm(nrow(d)), 0)
  d$D <- d$A + d$B + 1e-9 * d$F + rep(stats::runif(N, 20, 60), each = J)
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("A", "B", "D", "F", "C"), "w")
  p$X[s, "C"] <- p$X[s, "C"] + 1e9
  chk <- id_check(p)
  expect_identical(vapply(chk$location, `[[`, 1L, "pivot"), 3L)
  expect_identical(sort(chk$location[[1L]]$support), 1:4)
  expect_null(chk$near)
})

test_that("an orthonormal basis keeps the span of nearly parallel columns", {
  # R's default QR moves a column whose norm after the others is below
  # 1e-7 of its own to the end, and qr.Q() applies only the reflections
  # before it: the last vector left the columns' span. Exact directions
  # scaled by the columns' rounding weights are such columns: the check
  # lost dependences, or pinned a parameter that none involves
  X <- cbind(c(1e12, 1, 0, 0), c(1e12, 0, 1, 0))
  Q <- .orth(X)
  expect_equal(crossprod(Q), diag(2L), tolerance = 1e-12)
  expect_equal(sum(crossprod(Q, c(0, 1, -1, 0) / sqrt(2))^2), 1, tolerance = 1e-12)
})

test_that("a set's distance from exact is measured where its directions' cross-product is not", {
  # a set's exact directions, normalized by its rounding weights: 4 directions
  # over 7 columns, weights from 2e-13 to 1.65. chol() of the weighted
  # directions' cross-product, whose condition is the square of theirs
  # (1e11), failed with "the leading minor of order 4 is not positive", and
  # the fit with it, on a random design whose columns' values dwarf their
  # variation within situations
  F <- matrix(c(
    -0x1.665dead903a06p-1, -0x1.3703c6b105204p-8, -0x1.3693949cb109cp-8,
    -0x1.3693f5a8331d7p-8, 0x1.6da641945aa0cp-1, -0x1.43dfd5a3a8f2dp-40,
    -0x1.43dfd5a3a109dp-40, -0x1.04630adedfca9p-1, 0x1.ffbd3b7d26f3bp-2,
    0x1.ffbe25d8f09ep-2, 0x1.c87e599348b51p-11, -0x1.f7996a2ed4e54p-2,
    0x1.235bf22388685p-41, 0x1.235bf22385806p-41, -0x1.d0890715f5fd1p-3,
    -0x1.c9b2bedcca57ap-3, -0x1.cc4e0b13ca2c6p-3, 0x1.c9f091a6d7466p-1,
    -0x1.c13952e9ccb67p-3, 0x1.0927b99ac85d4p-32, 0x1.0927b99ac288bp-32,
    0x1.9fb5fe9acf9bp-13, 0x1.6a243cdb7c065p-1, -0x1.69ef6598a2732p-1,
    -0x1.a6beef261cbb7p-11, 0x1.9fb5da4a7a94dp-13, 0x1.6e1d6b2805fdp-11,
    0x1.6e1d6b2805fcep-11), 7L)
  lam <- c(
    0x1.af043cdad00f2p-43, 0x1.af1f03e3e2211p-43, 0x1.aee95e3a2fb4fp-43,
    0x1.5db15f1c1a688p-6, 0x1.af043cdad00f2p-43, 0x1.a689d7e4a7e69p+0,
    0x1.a689d7e4a7e69p+0)
  Rw <- matrix(c(
    -0x1.18a300e45f27bp-44, 0x1.d4abdb46322ep-53, 0x1.9c941738e2c59p-64,
    0x1.1e35491ccb578p-68, 0x1.2ceb9380bf016p-98, 0x1.0d61a2f78ad88p-98,
    0x1.35cae2db17ffdp-109, -0x1.18a299d0071b2p-44, 0x1.22c30d5ef7815p-52,
    0x1.f94a9ce036e77p-64, -0x1.75ac6d1f6465p-63, -0x1.2cd82ec70a018p-98,
    -0x1.042bff9f35886p-114, -0x1.35ca8cabe4a9dp-109, -0x1.18a3560c7b685p-44,
    0x1.63d1c3df7aa57p-53, 0x1.3fddb0b9c4175p-64, 0x1.878ed3cd90939p-63,
    -0x1.2cd8e960aac2ep-98, -0x1.042ca0ffb553ep-114, -0x1.35cb4cd34b86p-109,
    -0x1.18a2eaa870cd3p-44, 0x1.d482bd5c39f21p-53, -0x1.9c944589b6c31p-62,
    -0x1.1e26a994211f4p-66, 0x1.f48faf84a5a99p-137, 0x1.0872fdcdf7d6p-146,
    0x1.589f8b191bb61p-143, -0x1.18a300e45f27cp-44, 0x1.d4abdb4632339p-53,
    0x1.9c941738e77p-64, 0x1.1e35491c786cp-68, 0x1.2cc571708c747p-98,
    -0x1.0d5f9a9efad8p-98, 0x1.35cae2db1844ap-109, -0x1.62bd23fbb04ddp-51,
    -0x1.be611ddb3d55ap-45, 0x1.7b6097163d146p-76, -0x1.82e3553203e74p-73,
    0x1.f2ddfc2fa556p-106, -0x1.3c800e37d6743p-105, -0x1.78dcc3ac3b0bfp-100,
    -0x1.62bd23fbb04dfp-51, -0x1.be611ddb3d559p-45, 0x1.7b60973819117p-76,
    -0x1.82e355322d4dap-73, -0x1.f2ddfc2f9cbe7p-106, 0x1.3c800e37d6761p-105,
    0x1.78dcc3ac3b0bfp-100), 7L)
  g <- .ident_gsv(list(found = F, pass = list(lam = lam, Rw = Rw)))
  s <- svd(lam * F)
  expect_equal(g, max(svd(Rw %*% F %*% s$v %*% diag(1 / s$d), nu = 0L, nv = 0L)$d),
               tolerance = 1e-4)
  # a direction that the weights take to 0 is at no finite distance: the zero
  # it leaves on the triangle's diagonal stopped backsolve()
  F0 <- cbind(c(1, 0, 0), c(0, 1, 0))
  expect_identical(.ident_gsv(list(found = F0, pass = list(lam = c(1, 0, 1), Rw = diag(3L)))), Inf)
})

test_that("situations without rows are read as having none", {
  # with an outside option, an input_data built by hand can have situations
  # whose only alternative is the outside one: the situations' largest
  # magnitudes gave such a situation the next one's first row, and the last
  # read past the rows
  set.seed(3L)
  N <- 40L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x1 <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  d$choice <- as.integer(d$alt == rep(sample(0:J, N, TRUE), each = J))
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x1", "w", include_outside_option = TRUE)
  p$X <- cbind(p$X, x2 = 2 * p$X[, "x1"])
  at <- c(1:5, NA, 6:N, NA)
  q <- p
  q$M <- replace(p$M[at], is.na(at), 0L)
  q$N <- length(at)
  q$weights <- replace(p$weights[at], is.na(at), 1)
  q$choice_idx <- replace(p$choice_idx[at], is.na(at), 0L)
  q$situation_ids <- seq_along(at)
  expect_identical(vapply(id_check(q)$location, `[[`, 1L, "pivot"), 2L)
  expect_identical(.situation_max(matrix(c(1, 5, 2, 7, 3, 4), 3L, 2L), c(1L, 0L, 2L)),
                   rbind(c(1, 7), c(0, 0), c(5, 4)))
})

test_that("the sets that one depth reads again share their walks over the rows", {
  # groups of c = a + b + age and f = d + e + age, bridged by d - c, which
  # breaks only in the situations where h is 1e15 more: each group's sets
  # were read again in a walk of their own, a cost that grew with the
  # square of the number of groups
  walks <- function(m) {
    set.seed(5L)
    N <- 300L
    J <- 3L
    d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
    n <- nrow(d)
    s <- d$id > N - 3L
    d$price <- stats::runif(n, 1, 3)
    cols <- "price"
    for (g in seq_len(m)) {
      a <- stats::rnorm(n)
      b <- stats::rnorm(n)
      e <- stats::rnorm(n)
      cc <- a + b + rep(stats::runif(N, 20, 60), each = J)
      dd <- cc + ifelse(s, stats::rnorm(n), 0)
      nm <- paste0(c("a", "b", "c", "d", "e", "f"), g)
      d[nm] <- list(a, b, cc, dd, e, dd + e + rep(stats::runif(N, 20, 60), each = J))
      cols <- c(cols, nm)
    }
    d$h <- stats::rnorm(n)
    d$w <- stats::rnorm(n)
    d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
    p <- prepare_mxl_data(d, "id", "alt", "choice", c(cols, "h"), "w")
    p$X[s, "h"] <- p$X[s, "h"] + 1e15
    count <- new.env()
    count$n <- 0L
    ns <- asNamespace("choicer")
    suppressMessages(trace(".ident_pass", where = ns, print = FALSE, tracer = bquote(
      if (length(sets)) assign("n", get("n", .(count)) + 1L, .(count)))))
    on.exit(suppressMessages(untrace(".ident_pass", where = ns)))
    chk <- id_check(p)
    expect_length(chk$location, 2L * m)
    count$n
  }
  expect_identical(walks(5L), walks(2L))
})

test_that("a dependence's small coefficient that its exactness needs is kept, down to the pooled rounding", {
  # x2 = x1 + age + e x3: within situations x2 - x1 is e x3, beyond the
  # rounding of some rows' own x1 and x2, so the dependence needs x3 however
  # small its coefficient, and x2 is pinned with it. Down to e = 2^-40 the
  # pooled search finds x3 below 1e-12 of the others; at 2^-44 it takes x2 -
  # x1 alone for exact, which the rows break, and the direction is settled
  # again with x3. At 2^-48 the search reads it without x3's column: the rows
  # break x2 - x1 alone, so nothing is pinned, and the fit warns that x1 and
  # x2 are nearly collinear (a limit: with x3 the dependence is exact)
  set.seed(5L)
  N <- 450L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x1 <- stats::rnorm(nrow(d))
  d$x3 <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  age <- rep(1e-3 * stats::runif(N), each = J)
  for (e in 2^-c(24, 40, 44, 48)) {
    p <- prepare_mxl_data(transform(d, x2 = x1 + age + e * x3), "id", "alt", "choice",
                          c("x1", "x2", "x3"), "w")
    chk <- id_check(p)
    if (e > 2^-48) {
      expect_identical(vapply(chk$location, `[[`, 1L, "pivot"), 2L)
      expect_identical(chk$location[[1L]]$support, 1:3)
      expect_null(chk$near)
    } else {
      expect_length(chk$location, 0L)
      expect_identical(chk$near$par, 1:2)
      expect_false(chk$near$constants)
    }
  }
})

test_that("a column whose values dwarf its variation can be pinned with others, alone kept", {
  # w = 1e15 + x1 - x2 differs from x1 - x2 within situations by the
  # rounding of 1e15 alone, so next to x1 and x2 it is pinned, with no
  # warning about its values (its coefficient enters no utility); alone it
  # keeps its coefficient, and the warning
  set.seed(5L)
  N <- 60L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x1 <- stats::rnorm(nrow(d))
  d$x2 <- stats::rnorm(nrow(d))
  d$w <- 1e15 + d$x1 - d$x2
  d$z <- stats::rnorm(nrow(d))
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x1", "x2", "w"), "z")
  expect_identical(colnames(p$X), c("x1", "x2", "w"))
  chk <- id_check(p)
  expect_identical(vapply(chk$location, `[[`, 1L, "pivot"), 3L)
  expect_null(chk$ill)
  chk <- id_check(prepare_mxl_data(d, "id", "alt", "choice", "w", "z"))
  expect_length(chk$location, 0L)
  expect_identical(names(chk$ill), "w")
})

test_that("a dependence through a column whose values dwarf its variation pins that column, or stops", {
  # q = s + 1e-15 (w - x / 2), s one value per situation: q varies within
  # situations by 6e-16 of its values, all of it along w - x / 2 but for its
  # values' rounding, so q, w and x make an exact dependence. A pin of Mu_w
  # (or of x) has q absorb its effect with a coefficient of order 1e15,
  # whose utilities carry the rounding of q's values at that scale: the fit
  # could not use it and lost the effect of w (36 log-likelihood units
  # here). Pinned, q enters no utility, so the fit is the unchecked one, in
  # either order of the columns.
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  set.seed(11L)
  N <- 300L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  d$x <- stats::rnorm(n)
  d$w <- stats::rnorm(n)
  d$q <- rep(stats::runif(N, 1, 2), each = J) + 1e-15 * (d$w - d$x / 2)
  u <- 0.8 * d$x + exp(log(0.6) + 0.3 * rep(stats::rnorm(N), each = J)) * d$w -
    log(-log(stats::runif(n)))
  d$choice <- as.integer(stats::ave(u, d$id, FUN = function(v) v == max(v)))
  for (xc in list(c("q", "x"), c("x", "q"))) {
    p <- prepare_mxl_data(d, "id", "alt", "choice", xc, "w")
    res <- id_collect(id_fit(p, rc_mean = TRUE, keep_data = FALSE))
    expect_identical(names(res$value$identification$pinned), "q")
    none <- suppressWarnings(id_fit(p, rc_mean = TRUE, identification = "none", keep_data = FALSE))
    expect_equal(res$value$loglik, none$loglik, tolerance = 1e-8)
  }
  # with w's coefficient log-normal, q's pin would have exp(Mu_w), which is
  # positive, absorb a move of either sign, and every other pin, by hand
  # too, has q absorb one (a pin of Mu_w lost 47 units): no pin leaves the
  # maximum where it is, so the fit stops, under "warn" as under "stop", and
  # says to leave q out or to compute it again without s (then Mu_w's pin
  # passes): subtracting s from the stored values can keep their rounding,
  # which the check would take for variation. q's pin held, q stays in the
  # utilities, and the warning on its values says so too
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("q", "x"), "w")
  expect_warning(
    expect_error(id_fit(p, rc_mean = TRUE, rc_dist = 1L, keep_data = FALSE),
                 paste("A pin of q at 0 could move the fit's maximum: the log-normal shift",
                       "exp(Mu_w) is positive, so it cannot absorb the pin; pinned by hand, each of",
                       "x, Mu_w would leave q in the utilities, whose values dwarf its variation",
                       "within choice situations, at a scale where their rounding can swamp the",
                       "pin. Leave q out, or compute it again from its sources without the large",
                       "part that its values share within each choice situation. Subtracting that",
                       "part from the stored values instead can keep their rounding, which the fit",
                       "would then take for variation."),
                 fixed = TRUE, class = "choicer_unidentified_specification"),
    "Within situations, q varies as a combination of other columns but for this rounding",
    fixed = TRUE, class = "choicer_near_dependence")
  expect_error(suppressWarnings(
    id_fit(p, rc_mean = TRUE, rc_dist = 1L, identification = "stop", keep_data = FALSE)),
    "q is not identified", class = "choicer_unidentified_specification")
})

test_that("a pin whose effect such a column would carry, swamped by its rounding, stops the fit", {
  # x3 = x1 + x2 + 1e-5 z and q = s + 1e-15 z: within situations x3 - x1 -
  # x2 is 1e10 q but for the rounding of q's values, an exact dependence. A
  # pin of x1, x2 or x3 moves its effect onto q's coefficient, which must
  # reach 2.6e13 here, where q's values carry 3.4e-6 of the effect in
  # rounding: with x1 pinned, the fit fell 0.35 log-likelihood units short
  # from its start. A pin of q, which takes q out, is the fit's, unless x1 is
  # bounded: q's pin then moves x1 either way. No pin left, the fit stops,
  # under "warn" as under "stop"; the warning on q's values, before it, says
  # what the stop does: q enters the dependence through its rounding
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  set.seed(7L)
  N <- 300L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  d$x1 <- stats::rnorm(n)
  d$x2 <- stats::rnorm(n)
  d$z <- stats::rnorm(n)
  d$x3 <- d$x1 + d$x2 + 1e-5 * d$z
  d$q <- rep(stats::runif(N, 1, 2), each = J) + 1e-15 * d$z
  d$w <- stats::rnorm(n)
  u <- -d$x1 + 0.5 * d$x2 + 0.3 * d$x3 + 0.5 * d$w * rep(stats::rnorm(N), each = J) -
    log(-log(stats::runif(n)))
  d$choice <- as.integer(stats::ave(u, d$id, FUN = function(v) v == max(v)))
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x1", "x2", "x3", "q"), "w")
  res <- id_collect(id_fit(p, keep_data = FALSE))
  expect_identical(names(res$value$identification$pinned), "q")
  expect_warning(
    expect_error(id_fit(p, upper = c(x1 = 0), keep_data = FALSE),
                 paste("A pin of x1 at 0 would move its effect onto the coefficient of q,",
                       "whose values dwarf its variation within choice situations, at a scale",
                       "where their rounding can swamp it. Leave q out, drop the bounds, or",
                       "compute it again from its sources without the large part that its values",
                       "share within each choice situation. Subtracting that part from the stored",
                       "values instead can keep their rounding, which the fit would then take for",
                       "variation."),
                 fixed = TRUE, class = "choicer_unidentified_specification"),
    paste("Within situations, q varies as a combination of other columns but for this",
          "rounding, a dependence that the fit reports. Leave q out"),
    fixed = TRUE, class = "choicer_near_dependence")
  expect_error(suppressWarnings(
    id_fit(p, upper = c(x1 = 0), identification = "stop", keep_data = FALSE)),
    "x1 is not identified", class = "choicer_unidentified_specification")
})

test_that("a log-normal mean whose column's values dwarf its variation is not pinned", {
  # w = 4e15 + k and x = k: within situations w is x but for the rounding of
  # 4e15, so Mu_w and x make an exact dependence. Pinned at 0, Mu_w leaves w
  # in the utilities at a shift of 1, with that rounding (0.9 of its effect),
  # and a pin of x moves its effect onto exp(Mu_w), which is positive: the
  # fit stops. Computed again without 4e15, w is x, and Mu_w is pinned.
  # Centered within situations instead, w keeps the rounding of 4e15 (0.14
  # of its variation), which no check can tell from variation: the
  # dependence is gone, as the message says
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  set.seed(3L)
  N <- 300L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  d$k <- stats::rnorm(n)
  d$price <- stats::runif(n, 1, 3)
  d$x <- d$k
  d$w <- 4e15 + d$k
  u <- d$k - d$price - log(-log(stats::runif(n)))
  d$choice <- as.integer(stats::ave(u, d$id, FUN = function(v) v == max(v)))
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("price", "x"), "w")
  expect_warning(
    expect_error(id_fit(p, rc_mean = TRUE, rc_dist = 1L, keep_data = FALSE),
                 paste("A pin of Mu_w at 0 would leave w in the utilities (its log-normal",
                       "coefficient's shift at 1), and w's values dwarf its variation within",
                       "choice situations, so their rounding can swamp its effect. Leave w out",
                       "(which leaves no random coefficient: what remains is a multinomial",
                       "logit, which run_mnlogit() fits), or compute it again from its sources",
                       "without the large part that its values share within each choice",
                       "situation. Subtracting"),
                 fixed = TRUE, class = "choicer_unidentified_specification"),
    "Within situations, w varies as a combination of other columns", fixed = TRUE,
    class = "choicer_near_dependence")
  # with x bounded, dropping the bounds alone would leave no pin either
  # (Mu_w's column stays in, x's pin moves exp(Mu_w) either way), and w
  # computed again still stops on x's bound: the stop says that this then
  # needs, where the fit still stops, a pin by hand or the bounds dropped,
  # as the refits show. How to
  # take Mu_w's shift to 0 comes with that pin: on the stored w, Mu_w = -30
  # leaves w's rounding in (the optimizer fails, the log-likelihood 1.25
  # above the clean fit's), so it is no remedy of its own
  msg <- tryCatch(suppressWarnings(
    id_fit(p, rc_mean = TRUE, rc_dist = 1L, lower = c(x = -5), keep_data = FALSE)),
    error = conditionMessage)
  expect_match(msg, "x is bounded, so it cannot absorb the pin", fixed = TRUE)
  expect_match(msg, paste("each choice situation, and then, where the fit still stops, pin one of",
                          "x, Mu_w yourself (`lower` and `upper` at one value its bounds allow; a",
                          "large negative Mu_w makes its shift vanish) or drop the bounds."),
               fixed = TRUE)
  expect_no_match(msg, "out, drop the bounds", fixed = TRUE)
  expect_no_match(msg, ". A large negative", fixed = TRUE)
  d$w <- d$k
  pk <- prepare_mxl_data(d, "id", "alt", "choice", c("price", "x"), "w")
  expect_error(id_fit(pk, rc_mean = TRUE, rc_dist = 1L, lower = c(x = -5), keep_data = FALSE),
               paste("Pin one of x, Mu_w yourself (`lower` and `upper` at one value its bounds",
                     "allow; a large negative Mu_w makes its shift vanish), or drop the bounds."),
               fixed = TRUE, class = "choicer_unidentified_specification")
  res <- id_collect(id_fit(pk, rc_mean = TRUE, rc_dist = 1L, keep_data = FALSE))
  expect_identical(names(res$value$identification$pinned), "Mu_w")
  d$w <- 4e15 + d$k
  d$w <- d$w - stats::ave(d$w, d$id)
  pc <- prepare_mxl_data(d, "id", "alt", "choice", c("price", "x"), "w")
  expect_length(id_check(pc, rc_dist = 1L, rc_mean = TRUE)$location, 0L)
})

test_that("a stop names what holds the pins, and offers to drop the bounds where that leaves one", {
  # w = 1e15 + x1 - x2 next to x1 and x2, all three bounded away from 0. The
  # rounding of w's values gives the constants rows in the null space, and
  # one was taken as the pivot of a direction that does not move it (the
  # message named NA). The pivot is w, whose bounds exclude 0. Every pin by
  # hand leaves w in the utilities, where the rounding of its values is 0.16
  # of its effect (x1 at 0.5 ended in an optimizer failure), so the stop
  # offers none: it says to leave w out or compute it again and then, where
  # the fit still stops, pin one by hand, or to drop the bounds (w's pin
  # then passes). The warning on w's values, which a pin that passes would
  # take out, says why
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  N <- 300L
  J <- 3L
  set.seed(5L)
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  d$x1 <- stats::rnorm(n)
  d$x2 <- stats::rnorm(n)
  d$w <- 1e15 + d$x1 - d$x2
  d$z <- stats::rnorm(n)
  u <- d$x1 - 0.5 * d$x2 + 0.5 * d$z * rep(stats::rnorm(N), each = J) -
    log(-log(stats::runif(n)))
  d$choice <- as.integer(stats::ave(u, d$id, FUN = function(v) v == max(v)))
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x1", "x2", "w"), "z")
  expect_warning(
    expect_error(id_fit(p, lower = c(x1 = 0.1, x2 = 0.1, w = 0.1), keep_data = FALSE),
                 paste("w is not identified: within every choice situation its column is a",
                       "combination of the columns of x1, x2, so those coefficients absorb its",
                       "effect. 0 is outside w's bounds, so it cannot be pinned there; pinned by",
                       "hand, each of x1, x2, w would leave w in the utilities, whose values dwarf",
                       "its variation within choice situations, at a scale where their rounding",
                       "can swamp the pin. Leave w out, or compute it again from its sources",
                       "without the large part that its values share within each choice",
                       "situation, and then, where the fit still stops, pin one of x1, x2, w",
                       "yourself (`lower` and `upper` at one value its bounds allow); or drop the",
                       "bounds."),
                 fixed = TRUE, class = "choicer_unidentified_specification"),
    "Within situations, w varies as a combination of other columns but for this rounding",
    fixed = TRUE, class = "choicer_near_dependence")
  # among the columns of X alone, w computed again (x1 - x2) is a combination
  # of the others at its levels too: the preparation drops it, and the fit,
  # with the bounds on the columns kept, needs no pin and does not stop.
  # The stop's pin by hand is for where the fit still stops
  d$w <- d$x1 - d$x2
  expect_message(pa <- prepare_mxl_data(d, "id", "alt", "choice", c("x1", "x2", "w"), "z"),
                 "dropped due to collinearity: w", fixed = TRUE)
  res <- id_collect(id_fit(pa, lower = c(x1 = 0.1, x2 = 0.1), keep_data = FALSE))
  expect_null(res$value$identification)
  expect_length(id_warnings(res), 0L)
  # x3 = x1 + x2 + 1e-6 z and q = s + 1e-15 z, with x1, x2 and x3 bounded
  # below: each pin moves a bounded parameter either way, and q's rounding
  # swamps none (its share is 1e-6). The stop says to pin one by hand or to
  # drop the bounds; the warning on q's values, to leave q out or compute it
  # again
  set.seed(7L)
  e <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  e$x1 <- stats::rnorm(n)
  e$x2 <- stats::rnorm(n)
  e$z <- stats::rnorm(n)
  e$x3 <- e$x1 + e$x2 + 1e-6 * e$z
  e$q <- rep(stats::runif(N, 1, 2), each = J) + 1e-15 * e$z
  e$w <- stats::rnorm(n)
  u <- -e$x1 + 0.5 * e$x2 + 0.5 * e$w * rep(stats::rnorm(N), each = J) -
    log(-log(stats::runif(n)))
  e$choice <- as.integer(stats::ave(u, e$id, FUN = function(v) v == max(v)))
  pd <- prepare_mxl_data(e, "id", "alt", "choice", c("x1", "x2", "x3", "q"), "w")
  expect_warning(
    expect_error(id_fit(pd, lower = c(x1 = -5, x2 = -5, x3 = -5), keep_data = FALSE),
                 paste("A pin of x3 at 0 could move the fit's maximum: x1, x2 are bounded, so",
                       "they cannot absorb the pin. Pin one of x1, x2, x3, q yourself (`lower`",
                       "and `upper` at one value its bounds allow), or drop the bounds."),
                 fixed = TRUE, class = "choicer_unidentified_specification"),
    "a dependence that the fit reports. Leave q out", fixed = TRUE,
    class = "choicer_near_dependence")
  # with x2's share 1e-3, a pin of x2 by hand has q absorb 1e-3 of it, with
  # q's rounding at 3.5e-4 of the pin: the stop leaves x2 out of the pins by
  # hand that it offers, and names it
  e$x3 <- e$x1 + 1e-3 * e$x2 + 1e-6 * e$z
  pe <- prepare_mxl_data(e, "id", "alt", "choice", c("x1", "x2", "x3", "q"), "w")
  expect_warning(
    expect_error(id_fit(pe, lower = c(x1 = -5, x3 = -5), keep_data = FALSE),
                 paste("A pin of x3 at 0 could move the fit's maximum: x1 is bounded, so it",
                       "cannot absorb the pin; pinned by hand, x2 would leave q in the utilities,",
                       "whose values dwarf its variation within choice situations, at a scale",
                       "where their rounding can swamp the pin. Leave q out, or compute it again",
                       "from its sources without the large part that its values share within each",
                       "choice situation, and then, where the fit still stops, pin one of x1, x2,",
                       "x3, q yourself (`lower` and `upper` at one value its bounds allow); or",
                       "drop the bounds, or pin one of x1, x3 yourself (`lower` and `upper` at one",
                       "value its bounds allow)."),
                 fixed = TRUE, class = "choicer_unidentified_specification"),
    "a dependence that the fit reports. Leave q out", fixed = TRUE,
    class = "choicer_near_dependence")
})

test_that("a pin by hand that alone leaves the rest passing is judged along its own direction", {
  # x2 = 1e12 s2 - x1 / 2 and x4 = 1e12 s4 - 2 w1 (bounded above at 0),
  # each with a level of its own, are ill; x3 = w1 - 2 x1 (bounded below)
  # and w1 (log-normal, free mean) make Mu_w1's dependence, which x3's bound
  # holds. In the dependence that the check's pin of x4 takes out, a pin of
  # x3 by hand would move x4, whose rounding would swamp it; but with x3
  # pinned, the check's pins of x2 and x4 take out the rest, and x3's pin
  # then moves only x1 and Mu_w1. So the stop offers it, with Mu_w1's, and
  # names nothing to compute again. With x1 pinned, no pins of the rest pass
  # (the fit stops again): the stop refuses it, by the rounding of the
  # columns it moves in any dependence. On the stored values, x3 pinned at
  # its bound or Mu_w1 pinned fits as with x2 and x4 computed again, and
  # both reach one maximum (x3 at 0 would leave the shift exp(Mu_w1), which
  # is positive, a negative effect to carry)
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  N <- 300L
  J <- 3L
  set.seed(11L)
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  s2 <- rep(stats::runif(N, 1, 2), each = J)
  s4 <- rep(stats::runif(N, 1, 2), each = J)
  d$x1 <- stats::rnorm(n)
  d$w1 <- stats::rnorm(n)
  d$x2 <- 1e12 * s2 - 0.5 * d$x1
  d$x3 <- d$w1 - 2 * d$x1
  d$x4 <- 1e12 * s4 - 2 * d$w1
  b <- rep(exp(-0.3 + 0.4 * stats::rnorm(N)), each = J)
  u <- 0.6 * d$x1 + b * d$w1 - log(-log(stats::runif(n)))
  d$choice <- as.integer(stats::ave(u, d$id, FUN = function(v) v == max(v)))
  fit <- function(d, ...) {
    p <- prepare_mxl_data(d, "id", "alt", "choice", c("x1", "x2", "x3", "x4"), "w1")
    id_fit(p, rc_mean = TRUE, rc_dist = 1L, keep_data = FALSE, ...)
  }
  msg <- tryCatch(suppressWarnings(fit(d, lower = c(x3 = -5), upper = c(x4 = 0))),
                  error = conditionMessage)
  expect_match(msg, paste("x3 is bounded, so it cannot absorb the pin; pinned by hand, x1 would",
                          "leave x2, x4 in the utilities, whose values dwarf their variation within",
                          "choice situations, at a scale where their rounding can swamp the pin. Pin",
                          "one of x3, Mu_w1 yourself (`lower` and `upper` at one value its bounds",
                          "allow; a large negative Mu_w1 makes its shift vanish), or drop the bounds."),
               fixed = TRUE)
  expect_no_match(msg, "compute", fixed = TRUE)
  expect_error(suppressWarnings(fit(d, lower = c(x3 = -5, x1 = 0), upper = c(x4 = 0, x1 = 0))),
               class = "choicer_unidentified_specification")
  d2 <- d
  d2$x2 <- -0.5 * d$x1 + 3 * s2
  d2$x4 <- -2 * d$w1 + 3 * s4
  ll <- numeric()
  for (pins in list(list(lower = c(x3 = -5), upper = c(x3 = -5, x4 = 0)),
                    list(lower = c(x3 = -5, Mu_w1 = 0), upper = c(x4 = 0, Mu_w1 = 0)))) {
    res <- id_collect(do.call(fit, c(list(d), pins)))
    expect_equal(res$value$loglik, id_collect(do.call(fit, c(list(d2), pins)))$value$loglik,
                 tolerance = 1e-8)
    ll <- c(ll, res$value$loglik)
  }
  expect_equal(ll[1L], ll[2L], tolerance = 1e-7)
})

test_that("the pins offered for after the computing pass once the columns named are computed again", {
  # x2 = 1e15 + x (bounded above at -0.1), x5 = x (bounded below at 0) and
  # w1 = 1e15 + x with a random coefficient of free mean: within situations
  # each is x but for the rounding of 1e15. Both pins tried move an effect
  # onto x2, whose bound holds it. x2 and w1 have the same rounding, so with
  # both as they are neither swamps a pin of the other's parameter; with x2
  # computed again alone, w1 would swamp a pin of x2 by hand (the fit that
  # pins x2 and x5 ended in an optimizer failure, its log-likelihood 0.28
  # above the clean fit's). So the stop names w1 too, in x5's paragraph as
  # well, which offers that pin: with both computed again, the pins it
  # offers fit as with w1 = x. x5's dependence lies among X's columns alone,
  # so computed again, x2 can be a combination of x5 at its levels too,
  # which prepare_mxl_data() drops: both paragraphs offer their pins for
  # where the fit still stops
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  N <- 300L
  J <- 3L
  set.seed(270L)
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  s <- rep(stats::runif(N, 1, 2), each = J)
  d$x <- stats::rnorm(n)
  d$x1 <- stats::rnorm(n)
  d$x2 <- 1e15 + d$x
  d$x5 <- d$x
  d$w1 <- 1e15 + d$x
  u <- 0.5 * d$x1 - 0.7 * d$x + 0.4 * d$x * rep(stats::rnorm(N), each = J) -
    log(-log(stats::runif(n)))
  d$choice <- as.integer(stats::ave(u, d$id, FUN = function(v) v == max(v)))
  fit <- function(d, ...) {
    p <- prepare_mxl_data(d, "id", "alt", "choice", c("x1", "x2", "x5"), "w1")
    id_fit(p, rc_mean = TRUE, keep_data = FALSE, ...)
  }
  bounds <- list(upper = c(x2 = -0.1), lower = c(x5 = 0))
  msg <- tryCatch(suppressWarnings(do.call(fit, c(list(d), bounds))), error = conditionMessage)
  expect_match(msg, paste("pinned by hand, x2 would leave its own column in the utilities, whose",
                          "values dwarf its variation within choice situations"), fixed = TRUE)
  expect_match(msg, paste("Leave x2, w1 out (which leaves no random coefficient: what remains is",
                          "a multinomial logit, which run_mnlogit() fits), or compute them again",
                          "from their sources without the large part that their values share",
                          "within each choice situation, and then, where the fit still stops, pin",
                          "one of x2, Mu_w1 yourself (`lower` and `upper` at one value its bounds",
                          "allow); or drop the bounds, or pin Mu_w1 yourself (`lower` and `upper`",
                          "at one value its bounds allow)."), fixed = TRUE)
  expect_match(msg, paste("A pin of x5 at 0 could move the fit's maximum: x2 is bounded, so it",
                          "cannot absorb the pin, and the pin would move its effect onto the",
                          "coefficient of x2, whose values dwarf its variation within choice",
                          "situations, at a scale where their rounding can swamp it. Leave x2, w1",
                          "out (which leaves no random coefficient: what remains is a multinomial",
                          "logit, which run_mnlogit() fits), or compute them again from their",
                          "sources without the large part that their values share within each",
                          "choice situation, and then, where the fit still stops, pin one of x2, x5",
                          "yourself (`lower` and `upper` at one value its bounds allow); or drop the",
                          "bounds."), fixed = TRUE)
  # x2 alone computed again: w1's rounding would swamp a pin of x2 by hand
  d2 <- d
  d2$x2 <- d$x + 3 * s
  expect_error(suppressWarnings(do.call(fit, c(list(d2), bounds))),
               "pinned by hand, x2 would leave w1 in the utilities", fixed = TRUE,
               class = "choicer_unidentified_specification")
  # both computed again: x2 pinned at -0.1 and x5 at 0, as offered
  pins <- list(upper = c(x2 = -0.1, x5 = 0), lower = c(x2 = -0.1, x5 = 0))
  d2$w1 <- d$x + 5 * s
  res <- id_collect(do.call(fit, c(list(d2), pins)))
  expect_length(id_warnings(res), 0L)
  expect_null(res$value$identification)
  d2$w1 <- d$x
  expect_equal(res$value$loglik, do.call(fit, c(list(d2), pins))$loglik, tolerance = 1e-8)
})

test_that("a stop offers its pins for where the fit still stops where the preparation can drop a column computed again", {
  # The design above with X's columns in the order x1, x5, x2: Mu_w1's
  # dependence is on x2 and Mu_w1, across X and W, but x5's lies among X's
  # columns alone. Computed again as x2 = x, x2 is x5 at its levels too, and
  # prepare_mxl_data() drops x2, the later column: a pin of x2 would then be
  # of a parameter that is not there, and none is needed (x5's pin at 0
  # holds). Mu_w1's paragraph offered its pins unhedged
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  N <- 300L
  J <- 3L
  set.seed(270L)
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  d$x <- stats::rnorm(n)
  d$x1 <- stats::rnorm(n)
  d$x2 <- 1e15 + d$x
  d$x5 <- d$x
  d$w1 <- 1e15 + d$x
  u <- 0.5 * d$x1 - 0.7 * d$x + 0.4 * d$x * rep(stats::rnorm(N), each = J) -
    log(-log(stats::runif(n)))
  d$choice <- as.integer(stats::ave(u, d$id, FUN = function(v) v == max(v)))
  prep <- function(d) prepare_mxl_data(d, "id", "alt", "choice", c("x1", "x5", "x2"), "w1")
  msg <- tryCatch(suppressWarnings(id_fit(prep(d), rc_mean = TRUE, keep_data = FALSE,
                                          upper = c(x2 = -0.1), lower = c(x5 = 0))),
                  error = conditionMessage)
  expect_match(msg, "and then, where the fit still stops, pin one of x2, Mu_w1 yourself",
               fixed = TRUE)
  expect_match(msg, "and then, where the fit still stops, pin one of x5, x2 yourself", fixed = TRUE)
  expect_no_match(msg, "situation and then pin", fixed = TRUE)
  d$x2 <- d$x
  d$w1 <- d$x
  expect_message(p <- prep(d), "dropped due to collinearity: x2", fixed = TRUE)
  res <- id_collect(id_fit(p, rc_mean = TRUE, keep_data = FALSE, lower = c(x5 = 0)))
  expect_identical(names(res$value$identification$pinned), "x5")
})

test_that("a stop names every column whose rounding would swamp a pin it offers, in any dependence that moves it", {
  # Within situations x1 = x2 = 2a + b/2, x3 = x5 = b, x4 = (b - a)/2 and
  # w1 = -2a + [alternative 2]/2, a log-normal coefficient of free mean; the
  # values of x1, x2, x3, x5 and w1 dwarf that variation, and x4 is bounded
  # above at -0.1, x3 at 0. Four dependences share x4 and Mu_w1: those of
  # x5, x2 and x1 are held, x3's passes (the check pins x3, which takes its
  # column out). Each held paragraph offers pins of x4 and Mu_w1 for after
  # the computing, which x3's dependence moves onto x3, whose rounding would
  # swamp them. No paragraph named x3: computing again the columns named,
  # and pinning x5, Mu_w1 and x4 as offered, left x3's rounding at 0.49 of
  # its effect, and the optimizer failed 60.5 log-likelihood units below the
  # fit with x3 computed again too
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  N <- 300L
  J <- 2L
  set.seed(1L)
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  lv <- function() rep(stats::runif(N, 1, 2), each = J)
  a <- stats::rnorm(n)
  b <- stats::rnorm(n)
  s <- replicate(5L, lv())
  d$x1 <- 4e15 * s[, 1L] + 2 * a + 0.5 * b
  d$x2 <- 1e15 * s[, 2L] + 2 * a + 0.5 * b
  d$x3 <- 1.5e15 * s[, 3L] + b
  d$x4 <- -0.5 * a + 0.5 * b
  d$x5 <- 1e12 * s[, 4L] + b
  d$w1 <- 1e15 * s[, 5L] + 0.5 * (d$alt == 2) - 2 * a
  u <- 0.8 * a - 0.5 * b + 0.3 * (d$alt == 2) - log(-log(stats::runif(n)))
  d$choice <- as.integer(stats::ave(u, d$id, FUN = function(v) v == max(v)))
  # the columns computed again, with levels of their own
  clean <- list(x1 = 2 * a + 0.5 * b + 3 * lv(), x2 = 2 * a + 0.5 * b + 3 * lv(),
                x3 = b + 3 * lv(), x5 = b + 3 * lv(),
                w1 = 0.5 * (d$alt == 2) - 2 * a + 3 * lv())
  fit <- function(d, lower, upper) {
    p <- prepare_mxl_data(d, "id", "alt", "choice", paste0("x", 1:5), "w1")
    id_fit(p, rc_dist = 1L, rc_mean = TRUE, keep_data = FALSE, lower = lower, upper = upper)
  }
  msg <- tryCatch(suppressWarnings(fit(d, c(x2 = 0, x5 = -5), c(x3 = 0, x4 = -0.1))),
                  error = conditionMessage)
  expect_identical(lengths(gregexpr("Leave x1, x2, x3, x5, w1 out", msg, fixed = TRUE)), 3L)
  expect_match(msg, paste("pinned by hand, each of x4, Mu_w1 would leave some of x1, x2, x3, x5,",
                          "w1 in the utilities"), fixed = TRUE)
  # all computed again, and one pin per paragraph, as offered
  d2 <- d
  for (k in names(clean)) d2[[k]] <- clean[[k]]
  pins <- c(x5 = 0, Mu_w1 = 0, x4 = -0.1)
  res <- id_collect(fit(d2, c(x2 = 0, pins), c(x3 = 0, pins)))
  expect_identical(names(res$value$identification$pinned), "x2")
  expect_false(any(vapply(res$warnings, inherits, NA, "choicer_near_dependence")))
  expect_false(any(vapply(res$warnings, inherits, NA, "choicer_optimizer_failed")))
  # x3 as it is: its rounding swamps the pins' effect
  d2$x3 <- d$x3
  res <- id_collect(fit(d2, c(x2 = 0, pins), c(x3 = 0, pins)))
  expect_true(any(vapply(res$warnings, function(w) {
    inherits(w, "choicer_near_dependence") && startsWith(conditionMessage(w), "x3 varies")
  }, NA)))
})

test_that("a stop names no parameter for a direction that does not move its pivot", {
  # .mxl_location_pins() holds such a direction with NA among the parameters
  # whose columns' rounding would swamp its pin: the text names the others,
  # and where there are none, says why the pin cannot hold the dependence
  set.seed(3L)
  N <- 100L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  d$k <- stats::rnorm(n)
  d$x <- d$k
  d$w <- 4e15 + d$k
  d$choice <- as.integer(stats::ave(stats::rnorm(n), d$id, FUN = function(v) v == max(v)))
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w")
  chk <- id_check(p, rc_dist = 1L, rc_mean = TRUE)
  x <- chk$location[[1L]]
  expect_gt(length(x$swamped), 0L)
  txt <- .ident_held_text(x, chk$sp)
  x$swamped <- c(NA, x$swamped)
  expect_identical(.ident_held_text(x, chk$sp), txt)
  x$swamped <- NA_integer_
  txt <- .ident_held_text(x, chk$sp)
  expect_match(txt, paste0(chk$sp$names[x$pivot], "'s part in this dependence is within the ",
                           "rounding of the columns' values, so a pin of it at 0 cannot hold ",
                           "the dependence"), fixed = TRUE)
  expect_no_match(txt, "\\bNA\\b", perl = TRUE)
})

test_that("a stop with no column of its own to compute again and no pin to offer names those that refused its pins", {
  # Within situations x3 = 2 x1 + w1, w1 = x1 + 0.01 e, and x2, x4, x6 vary
  # as x1, 2 w1 - x1 and w1 at values near 1e10; x1 is bounded and w1's
  # coefficient is log-normal. No pin at 0 holds Mu_w1's dependence, and
  # each pin by hand would leave some of x2, x4, x6 in the utilities, none
  # of them in Mu_w1's own dependence; with them computed again a set of
  # pins passes, so the paragraph offers no pin for after the computing. It
  # named no column and offered no pin: "Pin  yourself"
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  N <- 200L
  J <- 3L
  set.seed(1L)
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  lv <- function() rep(stats::runif(N, 1, 2), each = J)
  d$x1 <- stats::rnorm(n)
  d$w1 <- d$x1 + 0.01 * stats::rnorm(n)
  d$x3 <- 2 * d$x1 + d$w1
  d$x2 <- 2e10 * lv() + d$x1
  d$x4 <- 2e10 * lv() - d$x1 + 2 * d$w1
  d$x6 <- 5e9 * lv() + d$w1
  u <- 0.6 * d$x1 + 0.7 * d$w1 - log(-log(stats::runif(n)))
  d$choice <- as.integer(stats::ave(u, d$id, FUN = function(v) v == max(v)))
  prep <- function(d) prepare_mxl_data(d, "id", "alt", "choice", c("x1", "x2", "x3", "x4", "x6"), "w1")
  fit <- function(p, lower) id_fit(p, rc_dist = 1L, rc_mean = TRUE, keep_data = FALSE, lower = lower)
  p <- prep(d)
  msg <- tryCatch(suppressWarnings(fit(p, c(x1 = -5, x4 = -5))), error = conditionMessage)
  expect_match(msg, paste("pinned by hand, each of x1, x3, Mu_w1 would leave some of x2, x4, x6 in",
                          "the utilities, whose values dwarf their variation within choice",
                          "situations, at a scale where their rounding can swamp the pin. Leave",
                          "x2, x4, x6 out, drop the bounds, or compute them again from their",
                          "sources without the large part that their values share within each",
                          "choice situation."), fixed = TRUE)
  expect_no_match(msg, "Pin  yourself", fixed = TRUE)
  # a held paragraph with neither says why, and that dropping the bounds
  # would do where it would
  chk <- id_check(p, rc_dist = 1L, rc_mean = TRUE, lower = c(x1 = -5, x4 = -5))
  x <- Filter(function(x) chk$sp$names[x$pivot] == "Mu_w1", chk$location)[[1L]]
  x$rough <- x$hand <- integer()
  expect_match(.ident_held_text(x, chk$sp), "can swamp the pin. Drop the bounds.$")
  x$free <- FALSE
  expect_match(.ident_held_text(x, chk$sp), "can swamp the pin.$")
  # computed again, with levels of their own, the fit pins what it can
  d2 <- d
  d2$x2 <- d$x1 + 3 * lv()
  d2$x4 <- 2 * d$w1 - d$x1 + 3 * lv()
  d2$x6 <- d$w1 + 3 * lv()
  res <- id_collect(fit(prep(d2), c(x1 = -5, x4 = -5)))
  expect_setequal(names(res$value$identification$pinned), c("x1", "x4", "x6", "Mu_w1"))
  # computed again as the combinations that they are, prepare_mxl_data()
  # drops them, and the fit stops on the dependence that remains, naming its
  # pins
  d2$x2 <- d$x1
  d2$x4 <- 2 * d$w1 - d$x1
  d2$x6 <- d$w1
  expect_message(p2 <- prep(d2), "dropped due to collinearity: x2, x4, x6", fixed = TRUE)
  expect_error(suppressWarnings(fit(p2, c(x1 = -5))), "Pin one of x1, x3, Mu_w1 yourself",
               fixed = TRUE, class = "choicer_unidentified_specification")
})

test_that("a column whose values dwarf its variation in a spread dependence is not to be centered", {
  # w1 = 1e15 + x next to w2 = x, random coefficients of mean zero: within
  # situations w1 is w2 but for the rounding of 1e15, so Sigma_11 - Sigma_22
  # is flat and the fit stops. Centered within situations, w1 kept that
  # rounding (3.5% of x's variation), and the fit read Sigma from it with no
  # warning: the warning says to leave w1 out or compute it again, not to
  # subtract a value per situation. A column whose values dwarf its
  # variation outside the dependence keeps that advice
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  set.seed(11L)
  N <- 300L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  d$x <- stats::rnorm(n)
  d$z <- stats::rnorm(n)
  d$price <- stats::runif(n, 1, 3)
  d$w1 <- 1e15 + d$x
  d$w2 <- d$x
  u <- rep(stats::rnorm(N, 1, 0.8), each = J) * d$x - d$price
  d$choice <- as.integer(stats::ave(u - log(-log(stats::runif(n))), d$id,
                                    FUN = function(v) v == max(v)))
  for (rcc in c(FALSE, TRUE)) {
    p <- prepare_mxl_data(d, "id", "alt", "choice", "price", c("w1", "w2"),
                          rc_correlation = rcc)
    expect_warning(
      expect_error(id_fit(p, keep_data = FALSE),
                   "The random coefficients' covariance is not identified",
                   fixed = TRUE, class = "choicer_unidentified_specification"),
      paste("Within situations, w1 varies as a combination of other columns but for this",
            "rounding, a dependence that the fit reports. Leave w1 out (which drops its random",
            "coefficient's spread too), or compute it again"),
      fixed = TRUE, class = "choicer_near_dependence")
  }
  d$w1 <- 1e15 + d$z
  d$w2 <- 1e15 + d$x
  d$w3 <- d$x
  p <- prepare_mxl_data(d, "id", "alt", "choice", "price", c("w1", "w2", "w3"),
                        rc_correlation = TRUE)
  msg <- character()
  withCallingHandlers(
    tryCatch(id_fit(p, keep_data = FALSE), choicer_unidentified_specification = function(e) NULL),
    choicer_near_dependence = function(w) {
      msg <<- c(msg, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_length(msg, 1L)
  expect_match(msg, paste("Subtracting from w1 any one value per choice situation (its mean",
                          "there, say) leaves the model as it is and removes them. Within",
                          "situations, w2 varies as a combination of other columns"),
               fixed = TRUE)
})

test_that("the warning on such columns says how each enters its dependence", {
  sp <- list(w_names = c("w1", "w2"))
  txt <- .ident_ill_text(c(x2 = 4.8e-16, w2 = 4.6e-15), c(w2 = "lone", x2 = "comb"), sp)
  expect_match(txt, paste("Within situations, x2 varies as a combination of other columns, and w2",
                          "takes one value, but for this rounding, dependences that the fit",
                          "reports. Leave x2, w2 out (which drops the spread of the random",
                          "coefficient on w2 too), or compute them again"),
               fixed = TRUE)
  # left out, the only column of W takes the only random coefficient with
  # it: what remains is a multinomial logit, which run_mxlogit() does not fit
  txt <- .ident_ill_text(c(x2 = 4.8e-16, w2 = 4.6e-15), c(w2 = "lone", x2 = "comb"),
                         list(w_names = "w2"))
  expect_match(txt, paste("Leave x2, w2 out (which leaves no random coefficient: what remains is",
                          "a multinomial logit, which run_mnlogit() fits), or compute them again"),
               fixed = TRUE)
  txt <- .ident_ill_text(c(w = 1e-15), c(w = "alt"))
  expect_match(txt, paste("Within situations, w varies only as the constants do but for this",
                          "rounding, a dependence that the fit reports. Leave w out, or compute",
                          "it again"),
               fixed = TRUE)
})

test_that("a near dependence warns and pins nothing: the fit is the unchecked one", {
  # x and xa = x + age + 2^-24 z: within situations xa is x but for 2^-24 z,
  # more than rounding, so the model is the one with x and z. Its fits are
  # compared bit for bit, on one thread: at two, the threads' order of
  # summation moves their last bits, and the nearly flat direction moves
  # these far.
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  d <- id_near()
  fit <- function(...) {
    suppressMessages(run_mxlogit(d, "id", "alt", "choice", c("x", "xa"), "w", S = 20L,
                                 use_asc = FALSE, ...))
  }
  # the optimizer stops short of a maximum along the nearly flat direction,
  # with a warning, checked or not
  none <- id_collect(fit(identification = "none"))$value
  for (action in c("warn", "stop")) {
    res <- id_collect(fit(identification = action))
    expect_null(res$value$identification)
    expect_length(id_warnings(res), 0L)
    near <- Filter(function(w) inherits(w, "choicer_near_dependence"), res$warnings)
    expect_length(near, 1L)
    expect_match(conditionMessage(near[[1L]]),
                 "x, xa are nearly collinear: within every choice situation a combination of their columns varies by only",
                 fixed = TRUE)
    expect_identical(res$value$loglik, none$loglik)
    expect_identical(coef(res$value), coef(none))
  }
  # at 2^-52, x + age + e z rounds to x + age: an exact dependence, pinned
  d <- id_near(2^-52)
  expect_identical(names(suppressWarnings(fit(), classes = "choicer_unidentified_specification")$pinned),
                   "xa")
})

test_that("a user's pin of the dependence's other parameter needs no other", {
  d <- id_b1()
  p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("x", "xa"), "w"))$value
  res <- id_collect(id_fit(p, lower = c(x = 0), upper = c(x = 0)))
  expect_length(id_warnings(res), 0L)
  expect_identical(res$value$pinned, c(x = 1L))
  expect_null(res$value$identification)
  expect_true(is.na(res$value$se[["x"]]))
  expect_true(is.finite(res$value$se[["xa"]]))
})

test_that("the bounds decide which parameter of a location dependence is pinned, or stop the fit", {
  # Only the sum of x's and xa's coefficients is identified. With
  # upper = c(x = 0) the check pins x, which xa absorbs: the fit reaches the
  # maximum of the model without the pin. A pin of xa would hold the sum
  # below 0.
  d <- id_b1()
  p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("x", "xa"), "w"))$value
  f_none <- id_fit(p, upper = c(x = 0), identification = "none", polish = "newton")
  res <- id_collect(id_fit(p, upper = c(x = 0), polish = "newton"))
  expect_identical(res$value$identification$pinned, c(x = 1L))
  expect_match(conditionMessage(id_warnings(res)[[1L]]), "x is not identified, so it is pinned at 0",
               fixed = TRUE)
  expect_equal(res$value$loglik, f_none$loglik, tolerance = 1e-8)
  expect_equal(sum(coef(res$value)[c("x", "xa")]), sum(coef(f_none)[c("x", "xa")]),
               tolerance = 1e-4)
  # a bound on the parameter that would absorb the pin: no pin at 0 is
  # neutral, so the fit stops, saying how to pin one by hand
  expect_error(id_fit(p, lower = c(xa = 1)),
               paste("A pin of x at 0 could move the fit's maximum: xa is bounded, so it cannot",
                     "absorb the pin. Pin one of x, xa yourself (`lower` and `upper` at one value",
                     "its bounds allow), or drop the bounds."),
               fixed = TRUE)
  expect_error(id_fit(p, lower = c(xa = 1)), class = "choicer_unidentified_specification")
  # a user's own pin of one of them is the normalization
  res <- id_collect(id_fit(p, lower = c(xa = 1), upper = c(xa = 1),
                           control = list(maxeval = 200L)))
  expect_length(id_warnings(res), 0L)
  expect_identical(res$value$pinned, c(xa = 2L))
})

test_that("a log-normal coefficient's shift is positive: it absorbs a pin only upwards", {
  # x has a fixed coefficient and a shifted log-normal one, so that its
  # location effect is beta_x + exp(Mu_x), of which the second is positive
  sim <- function(b) {
    set.seed(1L)
    N <- 250L
    J <- 3L
    d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
    d$x <- stats::rnorm(nrow(d))
    u <- matrix(b * d$x - log(-log(stats::runif(nrow(d)))), J)
    d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
    prepare_mxl_data(d, "id", "alt", "choice", "x", "x")
  }
  fit <- function(p, lower = NULL, upper = NULL, ...) {
    id_fit(p, rc_dist = 1L, rc_mean = TRUE, use_asc = FALSE, lower = c(L_11 = -2, lower),
           upper = c(L_11 = -2, upper), control = list(maxeval = 2000L), ...)
  }
  p <- sim(-3)
  best <- fit(p, identification = "none")$loglik
  # beta_x free: it absorbs a shift of 1
  res <- id_collect(fit(p))
  expect_identical(res$value$identification$pinned, c(Mu_x = 2L))
  expect_equal(res$value$loglik, best, tolerance = 1e-8)
  # beta_x at most 0: with beta_x at 0 the effect is positive, with the shift
  # at 1 it is at most 1
  expect_error(fit(p, upper = c(x = 0)),
               "A pin of Mu_x at 0 could move the fit's maximum: x is bounded, so it cannot absorb the pin",
               fixed = TRUE)
  expect_error(fit(p, upper = c(x = 0)),
               "at one value its bounds allow; a large negative Mu_x makes its shift vanish)",
               fixed = TRUE)
  # and so it does
  res <- id_collect(fit(p, lower = c(Mu_x = -30), upper = c(x = 0, Mu_x = -30)))
  expect_length(id_warnings(res), 0L)
  expect_equal(res$value$loglik, best, tolerance = 1e-8)
  # beta_x at least 0: at 0, the shift rises by what beta_x had
  p <- sim(2)
  res <- id_collect(fit(p, lower = c(x = 0)))
  expect_identical(res$value$identification$pinned, c(x = 1L))
  expect_equal(res$value$loglik, fit(p, lower = c(x = 0), identification = "none")$loglik,
               tolerance = 1e-8)
})

test_that("a location null space gets pins that its other parameters absorb, or none", {
  # on unit-norm columns: effects e1, e2, e3 that enter as e1 + e2 + e3
  sp <- list(lower = rep(-Inf, 3), upper = rep(Inf, 3), idx = list(mu = 3L), rc_dist = 1L,
             solved = NULL, priority = 3:1)
  null <- qr.Q(qr(cbind(c(1, -1, 0), c(0, 1, -1))))
  pins <- function(...) {
    sp[...names()] <- list(...)
    r <- .mxl_location_pins(id_space(null), sp)
    list(pivot = sort(vapply(r, `[[`, 1L, "pivot")),
         neutral = !any(vapply(r, function(x) x$fixed || length(x$stuck) > 0L, NA)))
  }
  # e3 = exp(mu) > 0 is pinned first, then the later of the two others
  expect_identical(pins(), list(pivot = 2:3, neutral = TRUE))
  # one bounded on both sides is pinned; one unbounded absorbs
  expect_identical(pins(lower = c(-1, -Inf, -Inf), upper = c(1, Inf, Inf)),
                   list(pivot = c(1L, 3L), neutral = TRUE))
  # nothing is unbounded: e1, e2 <= 0 and e3 > 0 span all sums, which no
  # two pins leave
  expect_false(pins(upper = c(0, 0, Inf))$neutral)
  # e1, e2 >= 0 as e3 is: at 0, e3 takes their sum
  expect_identical(pins(lower = c(0, 0, -Inf)), list(pivot = 1:2, neutral = TRUE))
  # a parameter whose bounds exclude 0 cannot be pinned there, nor can it
  # absorb any pin of the others
  expect_false(pins(lower = c(1, -Inf, -Inf))$neutral)
  # the constants that concentrate_out_asc solves absorb, and cannot be pinned
  expect_identical(pins(solved = 1L), list(pivot = 2:3, neutral = TRUE))
  expect_false(pins(solved = 1:2)$neutral)
})

test_that("the search for pins that the others absorb reaches them among many constants", {
  # x has a fixed coefficient of at least 0 and a log-normal one: only x's own
  # pin at 0 leaves exp(Mu_x) to take their sum. Two product characteristics
  # next to it make directions of the constants, of their own: 5,456 sets of
  # three pins among 33 parameters, and one to find for x.
  set.seed(3L)
  J <- 30L
  N <- 120L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  q <- matrix(stats::rnorm(2L * J), J)
  d$q1 <- q[d$alt, 1L]
  d$q2 <- q[d$alt, 2L]
  d$choice <- as.integer(d$alt == rep(c(seq_len(J), sample(J, N - J, TRUE)), each = J))
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x", "q1", "q2"), "x")
  nm <- c("x", "q1", "q2", "Mu_x", "L_11", paste0("ASC_", 2:J))
  map <- list(beta = 1:3, mu = 4L, sigma = 5L, asc = 5L + seq_len(J - 1L))
  lower <- replace(rep(-Inf, length(nm)), 1L, 0)
  loc <- .mxl_identification(p, 1L, TRUE, lower, rep(Inf, length(nm)), nm, map)$location
  expect_setequal(nm[vapply(loc, `[[`, 1L, "pivot")], c("x", "q1", "q2"))
  expect_true(all(vapply(loc, function(x) !x$fixed && !length(x$stuck), NA)))
  # directions that share parameters: the first parameters are tried
  sp <- list(lower = rep(-Inf, 43L), upper = rep(Inf, 43L), idx = list(mu = integer()),
             rc_dist = integer(), solved = NULL, priority = 43:1)
  sp$lower[1:3] <- 0
  set.seed(1L)
  null <- qr.Q(qr(rbind(diag(3), matrix(stats::rnorm(120L), 40L))))
  loc <- .mxl_location_pins(id_space(null), sp)
  expect_setequal(vapply(loc, `[[`, 1L, "pivot"), 1:3)
  expect_true(all(vapply(loc, function(x) !x$fixed && !length(x$stuck), NA)))
})

test_that("sets of pivots whose system the doubles cannot solve are passed over", {
  # random spaces with nearly parallel rows (1e-13 to 1e-9 apart) and rows of
  # three orders of size: a set of pivots that the search tries can give a
  # system whose reciprocal condition is below epsilon, though the space's is
  # fine, and solve() refused it (9e-17 and 1.5e-16 here)
  for (seed in c(128L, 214L)) {
    set.seed(seed)
    p <- sample(6:12, 1L)
    k <- sample(2:min(5L, p - 2L), 1L)
    B <- matrix(stats::rnorm(p * k), p, k)
    for (j in seq_len(sample(1:3, 1L))) {
      i <- sample(p, 2L)
      B[i[2L], ] <- B[i[1L], ] * sample(c(1, -2, 0.5), 1L) +
        10^stats::runif(1L, -13, -9) * stats::rnorm(k)
    }
    null <- qr.Q(qr(B * 10^stats::runif(p, -3, 0)))
    sp <- list(lower = rep(-Inf, p), upper = rep(Inf, p), idx = list(mu = integer()),
               rc_dist = integer(), solved = NULL, priority = sample(p))
    b <- sample(p, sample(1:(p - 1L), 1L))
    sp$lower[b] <- sample(c(-5, 0), length(b), TRUE)
    ill <- numeric(p)
    i <- sample(p, sample(0:3, 1L))
    ill[i] <- 10^stats::runif(length(i), -7, -3)
    expect_length(.mxl_location_pins(id_space(null), sp, ill), k)
  }
})

test_that("a column with one value per alternative is pinned, the constants absorbing it", {
  d <- id_panel(21L)
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x", "q"), "w", person_col = "person")
  for (conc in c("none", "profile_likelihood")) {
    res <- id_collect(id_fit(p, concentrate_out_asc = conc, control = list(maxeval = 300L)))
    w <- id_warnings(res)
    expect_length(w, 1L)
    expect_match(conditionMessage(w[[1L]]), "q is not identified, so it is pinned at 0: its column takes one value per alternative")
    expect_match(conditionMessage(w[[1L]]), "projecting the estimated constants on the column")
    expect_identical(res$value$pinned, c(q = 2L))
  }
  # a random coefficient's mean on a column that is also a fixed one
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x", "w"), "w", person_col = "person")
  res <- id_collect(id_fit(p, rc_mean = TRUE, control = list(maxeval = 200L)))
  expect_identical(res$value$pinned, c(Mu_w = 3L))
})

test_that("a pin's direction moves the columns that a pinned constant links to it", {
  # y takes one value per alternative and enters twice, as y and as Mu_y,
  # and the constants absorb each. Bounded away from 0, y cannot be pinned,
  # so ASC_2 is; Mu_y's direction, ASC_2 held at 0, moves y, which stops the
  # fit. Each pin's moves leave every situation's utility differences as
  # they are
  set.seed(3)
  N <- 200L
  d <- data.frame(id = rep(seq_len(N), each = 2L), alt = rep(1:2, N))
  d$x <- stats::rnorm(2 * N)
  d$y <- c(0.4, -1.3)[d$alt]
  d$choice <- as.integer(d$alt == rep(sample.int(2L, N, TRUE), each = 2L))
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x", "y"), "y")
  nm <- c("x", "y", "Mu_y", "L_11", "ASC_2")
  val <- cbind(p$X, Mu_y = p$W[, "y"], L_11 = 0, ASC_2 = p$alt_idx == 2L)[, nm]
  for (lower in list(c(y = 0.2), c(y = 0.2, ASC_2 = 0))) {
    chk <- id_check(p, rc_mean = TRUE, lower = lower)
    expect_setequal(nm[vapply(chk$location, `[[`, 1L, "pivot")], c("Mu_y", "ASC_2"))
    for (e in chk$location) {
      expect_true("y" %in% nm[e$support])
      expect_true("y" %in% nm[e$stuck])
      m <- drop(val[, e$support, drop = FALSE] %*% e$v)
      expect_lt(max(tapply(m, rep(seq_along(p$M), p$M), function(z) diff(range(z)))), 1e-12)
    }
  }
  expect_error(id_fit(p, rc_mean = TRUE, lower = c(y = 0.2)), fixed = TRUE,
               "Mu_y is not identified: within every choice situation its column is a combination of the column of y")
})

test_that("a column with one value per alternative but for rounding near 0 is read alike, whatever comes first", {
  # q is computed through w: alternatives 1 and 3 hold its rounding, about
  # 1e-16, beside the -2 and -1 of 2 and 4. On those rows' own values that
  # rounding is all the variation there is, whichever alternative comes
  # first and whichever is the reference: the pooled search takes q for one
  # value per alternative, the rows do not, and the fit pins nothing and
  # warns that q is nearly absorbed by the constants
  set.seed(7)
  N <- 300L
  J <- 4L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  d$q <- d$w - ((d$w + c(1, 1, -1, 2)[d$alt]) + c(-1, 1, 1, -1)[d$alt])
  d$choice <- as.integer(d$alt == rep(sample.int(J, N, TRUE), each = J))
  expect_gt(sum(d$q[d$alt == 1L] != 0), N / 4)
  expect_lt(max(abs(d$q[d$alt %in% c(1L, 3L)])), 1e-15)
  for (code in list(1:4, c(3L, 1L, 4L, 2L))) {
    e <- transform(d, alt = code[alt])
    e <- e[order(e$id, e$alt), ]
    chk <- id_check(prepare_mxl_data(e, "id", "alt", "choice", c("x", "q"), "w"))
    expect_length(chk$location, 0L)
    expect_identical(chk$near$par, 2L)
    expect_true(chk$near$constants)
  }
})

test_that("a large level in one situation or one alternative pins no slope that the rows identify", {
  # x's level differs by alternative, which the constants absorb, and x
  # varies within situations by z: identified. 2^48 added to every
  # alternative of one situation leaves its differences as they were; where
  # it is the first situation, its rows link the alternatives, and the
  # pooled search read every other row's levels with their magnitudes. Read
  # row by row, on the rows' own terms, the other situations break it
  set.seed(317)
  N <- 450L
  J <- 3L
  n <- N * J
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$w <- stats::rnorm(n)
  z <- sample(-1:1, n, TRUE)
  z[d$id %in% c(1L, N)] <- 0
  u <- matrix(1.5 * z - log(-log(stats::runif(n))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  x0 <- 12 * (d$alt - 1L) + z
  for (at in c(1L, N)) {
    d$x <- x0 + 2^48 * (d$id == at)
    expect_length(id_check(prepare_mxl_data(d, "id", "alt", "choice", "x", "w"))$location, 0L)
  }
  # the fit is the unchecked one's (to the optimizer's tolerance: a pin of x
  # gave it 0 for 1.5)
  fit <- function(check) {
    suppressWarnings(suppressMessages(run_mxlogit(
      d, "id", "alt", "choice", "x", "w", S = 15L, lower = c(L_11 = -2), upper = c(L_11 = -2),
      use_asc = TRUE, identification = check)))
  }
  d$x <- x0 + 2^48 * (d$id == 1L)
  f <- fit("warn")
  expect_identical(names(f$pinned), "L_11")
  expect_null(f$identification)
  expect_equal(coef(f), coef(fit("none")), tolerance = 1e-6)
  # one alternative 2^47 below the others in every situation: its values,
  # every situation's largest, hid x's variation between the other two
  d$x <- ifelse(d$alt == 3L, -2^47, z)
  expect_length(id_check(prepare_mxl_data(d, "id", "alt", "choice", "x", "w"))$location, 0L)
})

test_that("a dependence's constants hold on every row's own values, not its first link's", {
  # q takes one value per alternative, 12.3 apart, which the constants
  # absorb; situation 1 adds 2^48 to every alternative. The levels read from
  # it, the first that links them, are 12.3125 apart; the other rows keep
  # 12.3, on their own values, and so does the pin's dependence, which the
  # estimation data then keep too
  set.seed(11)
  N <- 400L
  J <- 3L
  n <- N * J
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(n)
  d$w <- stats::rnorm(n)
  u <- matrix(d$x - log(-log(stats::runif(n))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  d$q <- 12.3 * (d$alt - 1L) + 2^48 * (d$id == 1L)
  f <- suppressWarnings(id_fit(prepare_mxl_data(d, "id", "alt", "choice", c("x", "q"), "w"),
                               S = 15L), classes = "choicer_unidentified_specification")
  expect_identical(names(f$pinned), "q")
  expect_equal(f$identification$aliases$q, c(q = 1, ASC_2 = -12.3, ASC_3 = -24.6),
               tolerance = 1e-12)
  expect_no_warning(predict(f, type = "shares", newdata = d))
})

test_that("a column's large common level hides no row that breaks a dependence", {
  # x, D and H have rank 3 within situations: D = x + h / 1024 + age + z,
  # where z is not 0 in the last 90 situations, and there H = h + 2^46. The
  # pooled search divided each row by its columns' magnitudes before the
  # direction's coefficients, so H's level shrank the rows that break 1024 x
  # - 1024 D + H by up to 2,048; on each row's own terms, they break it
  set.seed(317)
  N <- 450L
  J <- 3L
  n <- N * J
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$w <- stats::rnorm(n)
  d$x <- sample(-2:2, n, TRUE)
  h <- sample(-2:2, n, TRUE)
  age <- rep(sample(0:3, N, TRUE), each = J)
  z <- sample(-1:1, n, TRUE) * (d$id > 360)
  u <- matrix(1.5 * h + d$x - log(-log(stats::runif(n))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  d$D <- d$x + h / 1024 + age + z
  d$H <- h + 2^46 * (d$id > 360)
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x", "D", "H"), "w")
  expect_length(id_check(p, use_asc = FALSE)$location, 0L)
  # one evaluation from a start: the unchecked fit's
  fit <- function(check) {
    suppressWarnings(suppressMessages(run_mxlogit(
      d, "id", "alt", "choice", c("x", "D", "H"), "w", S = 15L, lower = c(L_11 = -2),
      upper = c(L_11 = -2), use_asc = FALSE, identification = check,
      theta_init = c(1, 0, 1.5, -2), control = list(maxeval = 1L))))
  }
  expect_equal(fit("warn")$loglik, fit("none")$loglik)
})

test_that("the rows' levels must agree through the links between alternatives", {
  # three situations of two rows: alternatives 1 and 2, 2 and 3, 1 and 3,
  # 1's level fixed. Each pair's interval holds alone; around the cycle they
  # must hold together
  alt <- c(1L, 2L, 2L, 3L, 1L, 3L)
  run <- function(x, outside = FALSE, node = 0:2, prop = numeric(3L)) {
    # a row per node, node 0's first
    n_nodes <- max(node) + 1L
    .ident_certify_pass(matrix(x), matrix(0, 6L, 0L), FALSE, alt, c(2L, 2L, 2L), 0L, 0L, 0L, 1,
                        0L, -1L, node, n_nodes, outside, 1e-3,
                        matrix(c(numeric(n_nodes - length(prop)), prop)), matrix(0, n_nodes),
                        matrix(FALSE, n_nodes), 1e6, 2^20)
  }
  x <- c(10, 10.01, 10, 10.01, 10, 9.98)
  expect_identical(run(x)$status, 1L)
  expect_identical(run(replace(x, 6L, 9.9))$status, 0L)
  # with an outside option each row's level is its alternative's, alone
  expect_identical(run(replace(x, 6L, 10.005), TRUE, 1:3)$status, 1L)
  expect_identical(run(x, TRUE, 1:3)$status, 0L)
  expect_identical(run(replace(x, 6L, 10.005), TRUE)$status, 0L)
  # levels that they keep, where the proposed do not: 2 and 3 within 0.02001
  # of 1 and 2 by 0.01, 1 within 0.01998 of 3 by 0.02; 2 can stay at 0, and
  # then 3 is in [-0.01001, -0.00002], at its middle
  expect_true(all(is.na(run(x, prop = c(0, 0, -0.005))$level)))
  expect_equal(drop(run(x)$level), c(0, 0, -0.005015), tolerance = 1e-12)
})

test_that("the rows' levels are found through any order of links, however large", {
  run <- function(x, alt, M, node, n_nodes, cap = 2^20) {
    .ident_certify_pass(matrix(x), matrix(0, length(x), 0L), FALSE, as.integer(alt), as.integer(M),
                        0L, 0L, 0L, 1, 0L, -1L, as.integer(node), as.integer(n_nodes), FALSE,
                        64 * .Machine$double.eps, matrix(0, n_nodes), matrix(0, n_nodes),
                        matrix(FALSE, n_nodes), 2e8, cap)$status
  }
  # situations {1,2}, {2,3}, {3,4} and {2,4}, 1's level fixed: x moves by
  # -B in the first, 0 in the next two and brk in the last, which no levels
  # keep where brk is not 0, however large B, in any order of the situations
  # and labels of the alternatives
  cycle <- function(B, brk, ord = 1:4, lab = 1:4) {
    S <- list(list(a = c(1L, 2L), x = c(0, -B)), list(a = c(2L, 3L), x = c(0, 0)),
              list(a = c(3L, 4L), x = c(0, 0)), list(a = c(2L, 4L), x = c(0, brk)))[ord]
    node <- integer(4L)
    node[lab] <- 0:3
    run(unlist(lapply(S, `[[`, "x")), lab[unlist(lapply(S, `[[`, "a"))], rep(2L, 4L), node, 4L)
  }
  for (B in c(1, 2^60, 2^100, 2^200, 2^1000)) {
    expect_identical(cycle(B, 1), 0L)
    expect_identical(cycle(B, 1e-9), 0L)
    expect_identical(cycle(B, 0), 1L)
  }
  expect_identical(cycle(2^100, 1, c(4L, 2L, 1L, 3L), c(1L, 4L, 2L, 3L)), 0L)
  # end to end: x is identified by the cycle, where the rows' values are
  # about 1, beside situations whose x moves by 2^100
  set.seed(1)
  N <- 400L
  type <- rep_len(1:4, N)
  A <- rbind(c(1L, 2L), c(2L, 3L), c(3L, 4L), c(2L, 4L))
  d <- data.frame(id = rep(seq_len(N), each = 2L), alt = as.vector(t(A[type, ])))
  ty <- rep(type, each = 2L)
  d$x <- rep(stats::rnorm(N), each = 2L) + ifelse(rep(c(FALSE, TRUE), N), c(-2^100, 0, 0, 1)[ty], 0)
  d$w <- stats::rnorm(2L * N)
  d$choice <- as.integer(rep(1:2, N) == rep(sample(2L, N, TRUE), each = 2L))
  chk <- id_check(prepare_mxl_data(d, "id", "alt", "choice", "x", "w"))
  expect_length(chk$location, 0L)
  # markets offering windows of K of J products, x the product's own level:
  # kept, in either order of the markets
  win <- function(J, K, ord) {
    T <- J - K + 1L
    alt <- unlist(lapply(ord(T), function(t) t:(t + K - 1L)))
    run(alt / 7, alt, rep(K, T), c(0L, seq_len(J - 1L)), J)
  }
  for (ord in list(seq_len, function(T) rev(seq_len(T)))) expect_identical(win(20000L, 5L, ord), 1L)
  # past the cap on pairs of nodes: no verdict
  expect_identical(run((1:6) / 7, c(1:3, 2:4), c(3L, 3L), 0:3, 4L, cap = 2), NA_integer_)
})

test_that("the rows' reading refits coefficients that the pooled factor gives only to its rounding", {
  run <- function(X, alt, M, node, n_nodes, cf, fix, unit = integer(ncol(X)), outside = FALSE) {
    p <- ncol(X)
    .ident_certify_pass(X, matrix(0, nrow(X), 0L), FALSE, as.integer(alt), as.integer(M),
                        integer(p), integer(p), seq_len(p) - 1L, cf, as.integer(unit), fix,
                        as.integer(node), n_nodes, outside, 64 * .Machine$double.eps,
                        matrix(0, n_nodes), matrix(0, n_nodes), matrix(FALSE, n_nodes), 2e8, 2^20)
  }
  # xa = x + age + q / 1024: q's coefficient 6e-13 off, as the pooled factor
  # can give it, breaks the rows where x and xa are small; a step of least
  # squares on the rows' moments gives it exactly, and a false dependence
  # near it (q / 1024 with a small variation of its own) stays broken
  set.seed(1)
  N <- 300L
  J <- 3L
  n <- N * J
  x <- sample(-2:2, n, TRUE)
  age <- rep(sample(0:3, N, TRUE), each = J)
  q <- sample(-1:1, n, TRUE)
  X <- cbind(x, x + age + q / 1024, q)
  alt <- rep(seq_len(J), N)
  exact <- c(-1, 1, -1 / 1024)
  off <- exact * c(1, 1, 1 + 6e-13)
  expect_identical(run(X, alt, rep(J, N), integer(J), 1L, exact, -1L)$status, 1L)
  expect_identical(run(X, alt, rep(J, N), integer(J), 1L, off, -1L)$status, 0L)
  r <- run(X, alt, rep(J, N), integer(J), 1L, off, 1L)
  expect_identical(r$status, 1L)
  expect_identical(r$coef, exact)
  X[, 2L] <- x + age + q / 1024 + sample(-1:1, n, TRUE) / 2^20
  expect_identical(run(X, alt, rep(J, N), integer(J), 1L, exact, 1L)$status, 0L)
  # x2 = x1 / 2 with 2^30 on alternative 1, which an outside option's
  # constants absorb: each pair's moments are taken about its anchor, so that
  # the level leaves the rows' small differences as they are, and the refit
  # is exact from 1e-6 off; the rows of zeros (x1 = 0 off alternative 1),
  # whose weight outweighs the others' past the doubles' precision, take the
  # pair's means whole, leaving none of the lighter rows' rounding for their
  # weight to multiply
  x1 <- sample(-2:2, 120L, TRUE)
  alt <- rep(seq_len(J), 40L)
  X <- cbind(x1, x1 / 2 + 2^30 * (alt == 1L))
  r <- run(X, alt, rep(J, 40L), 1:3, 4L, c(-2^-31 * (1 + 1e-6), 1), 1L, c(1L, 31L), TRUE)
  expect_identical(r$status, 1L)
  expect_identical(r$coef[1L], -2^-31)
  # x3 = x1 / 3 + 0.7 x2 + age on rows at three scales, 1, 2^-26 and 2^-52,
  # the largest first: each row's terms less those of the pair's anchor (a
  # row of the largest), and their means, are kept in double-double, so the
  # smallest rows keep their own digits, which their weights multiply, and
  # the refit is exact from 1e-6 off. In doubles they lost them, and the
  # refit was refused
  set.seed(7)
  N <- 90L
  s <- rep(c(rep(1, 60L), rep(2^-26, 15L), rep(2^-52, 15L)), each = 2L)
  x1 <- s * sample(-3:3, 2L * N, TRUE)
  x2 <- s * round(stats::rnorm(2L * N) * 64) / 64
  X <- cbind(x1, x2, x1 / 3 + 0.7 * x2 + s * rep(sample(-2:2, N, TRUE), each = 2L))
  unit <- as.integer(ceiling(log2(apply(abs(X), 2L, max))))
  exact <- c(-1 / 3, -0.7, 1) * 2^(unit - unit[3L])
  alt <- rep(1:2, N)
  r <- run(X, alt, rep(2L, N), 0:1, 2L, exact * c(1 + 1e-6, 1, 1), 2L, unit)
  expect_identical(r$status, 1L)
  expect_equal(r$coef, exact, tolerance = 1e-14)
  # end to end: the pin's alias is the rows' (the pooled factor gave x1's
  # coefficient 5e-8 off)
  set.seed(1)
  N <- 200L
  n <- N * J
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x1 <- sample(-2:2, n, TRUE)
  d$x2 <- d$x1 / 2 + 2^30 * (d$alt == 1L)
  d$w <- stats::rnorm(n)
  u <- rbind(-log(-log(stats::runif(N))), matrix(0.5 * d$x1 - log(-log(stats::runif(n))), J))
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max) - 1L, each = J))
  chk <- id_check(prepare_mxl_data(d, "id", "alt", "choice", c("x1", "x2"), "w",
                                   include_outside_option = TRUE))
  expect_identical(vapply(chk$location, `[[`, 1L, "pivot"), 2L)
  expect_equal(chk$location[[1L]]$v[1L] / chk$location[[1L]]$v[2L], -0.5, tolerance = 1e-12)
  # and with the pooled factor's coefficients (x, xa, q above): pinned
  for (seed in c(1L, 2L, 6L)) {
    set.seed(seed)
    N <- 450L
    n <- N * J
    d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
    d$w <- stats::rnorm(n)
    d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
    d$x <- sample(-2:2, n, TRUE)
    d$age <- rep(sample(0:3, N, TRUE), each = J)
    d$q <- sample(-1:1, n, TRUE)
    d$xa <- d$x + d$age + d$q / 1024
    chk <- id_check(prepare_mxl_data(d, "id", "alt", "choice", c("x", "xa", "q"), "w"))
    expect_identical(lapply(chk$location, `[[`, "support"), list(1:3))
  }
})

test_that("a refitted dependence is pinned once, on the direction that the rows keep", {
  # x3 = 2^-20 (x1 + x2) + a level per alternative, with 2^42 in one
  # situation's x1: one dependence, while the pooled factor takes x1's
  # variation (2^-10, on 6 rows) for rounding and offers a second direction,
  # pinned at x1. Under ASC_2 >= 0 or Mu_x3 >= 1, ASC_2 is the other
  # direction's pin, and the rows keep x1's only refitted, with ASC_2 moved:
  # what ASC_2's pin leaves of it is x1's variation, which the rows do not
  # keep, so it is the same dependence again. x1 is no pin: it got one, on
  # the pooled direction (which pairs of rows break by 0.3% of their terms)
  # or on the refitted one, two pins for one dependence. Each pin taken
  # keeps every situation's two rows within the rounding of their own terms
  set.seed(1L)
  N <- 40L
  J <- 2L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  z <- numeric(n)
  z[sample(n, 6L)] <- sample(c(-1, 1), 6L, TRUE)
  d$x1 <- c(0.5, -1.25)[d$alt] + rep(sample(-3:3, N, TRUE), each = J) + z / 1024
  d$x1[d$id == 1L] <- d$x1[d$id == 1L] + 2^42
  d$x2 <- sample(-2:2, n, TRUE)
  d$x3 <- 2^-20 * d$x1 + 2^-20 * d$x2 + c(0.75, 2)[d$alt] + 2^20 * (d$alt == 1L)
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  p <- suppressWarnings(suppressMessages(
    prepare_mxl_data(d, "id", "alt", "choice", c("x1", "x2"), "x3")))
  nm <- c("x1", "x2", "Mu_x3", "L_11", "ASC_2")
  # the least t, in units of 2^-46, at which one level keeps a pin's
  # direction on every situation: its rows' combinations differ by that level
  # within t times their terms' magnitudes
  t_star <- function(x) {
    on <- !startsWith(nm[x$support], "ASC_")
    Z <- as.matrix(d[sub("^Mu_", "", nm[x$support][on])])
    U <- Z %*% x$v[on]
    G <- abs(Z) %*% abs(x$v[on])
    del <- U[d$alt == 2L] - U[d$alt == 1L]
    mag <- G[d$alt == 2L] + G[d$alt == 1L]
    max(vapply(seq_along(del), function(i) max(abs(del[i] - del) / (mag[i] + mag)), 0)) / 2^-46
  }
  cases <- list(list(lower = NULL, pins = "Mu_x3"),
                list(lower = c(ASC_2 = 0), pins = "ASC_2"),
                list(lower = c(Mu_x3 = 1), pins = "ASC_2"))
  for (cs in cases) {
    chk <- id_check(p, rc_mean = TRUE, lower = cs$lower)
    expect_identical(nm[vapply(chk$location, `[[`, 1L, "pivot")], cs$pins)
    for (x in chk$location) expect_lt(t_star(x), 1)
  }
})

test_that("a dependence whose refit moved another pin's pivot is pinned too", {
  # z = 3 on alternative 2, which the constants absorb, and xa = x / 2 + a
  # level per alternative + 2^10 on alternative 1, ASC_2 bounded below: two
  # dependences. In the order x, xa, z, z's direction normalized against
  # ASC_2 (the pin of xa's) needs x and xa to keep ASC_2 still: settled on z
  # alone, the rows kept it only with ASC_2 moving, and it got no pin
  set.seed(11L)
  N <- 400L
  J <- 4L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  u <- matrix(d$x + c(0, 0.4, -0.2, 0.3)[d$alt] - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  d$xa <- d$x / 2 + c(1.5, -0.2, 0.7, 2.4)[d$alt] + 2^10 * (d$alt == 1L)
  d$z <- 3 * (d$alt == 2L)
  # a direction's combination of its columns and constants, within each
  # situation: its largest range, relative to its terms
  spread <- function(x, nm) {
    s <- nm[x$support]
    on <- !startsWith(s, "ASC_")
    Z <- as.matrix(d[s[on]])
    lev <- numeric(J)
    lev[as.integer(sub("ASC_", "", s[!on]))] <- x$v[!on]
    U <- drop(Z %*% x$v[on]) + lev[d$alt]
    G <- drop(abs(Z) %*% abs(x$v[on])) + abs(lev[d$alt])
    max(tapply(U, d$id, function(u) diff(range(u))) / tapply(G, d$id, max))
  }
  for (cols in list(c("x", "xa", "z"), c("x", "z", "xa"))) {
    p <- suppressWarnings(suppressMessages(
      prepare_mxl_data(d, "id", "alt", "choice", cols, "w")))
    chk <- id_check(p, lower = c(ASC_2 = 0))
    nm <- chk$sp$names
    pins <- nm[vapply(chk$location, `[[`, 1L, "pivot")]
    expect_identical(pins, c("ASC_2", cols[3L]))
    expect_null(chk$near)
    # each pin's direction leaves the other pin's parameter where it is, and
    # holds in every situation, to the rounding of its terms: z's, read with
    # ASC_2 held, needs x and xa
    for (k in 1:2) {
      expect_false(pins[3L - k] %in% nm[chk$location[[k]]$support])
      expect_lt(spread(chk$location[[k]], nm), 2^-40)
    }
    if (cols[3L] == "z") {
      expect_setequal(nm[chk$location[[2L]]$support], c("x", "xa", "z", "ASC_3", "ASC_4"))
    }
  }
})

test_that("each dependence that the rows keep is pinned, so that any start gives one fit", {
  # The data above with 1250 on alternative 1 and z = 4 on alternative 2,
  # where in the order x, xa, z only ASC_2 was pinned: fits started along
  # z's dependence reached one likelihood with shares after removing z of
  # 34% and 52%, and neither predict() nor consumer_surplus() said that the
  # data do not determine them. Both orders pin two parameters, and each
  # start, moved along z's dependence (which leaves every utility as it is),
  # gives the same fit
  cls <- "choicer_unidentified_specification"
  set.seed(11L)
  N <- 400L
  J <- 4L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  u <- matrix(d$x + c(0, 0.4, -0.2, 0.3)[d$alt] - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  d$xa <- d$x / 2 + c(1.5, -0.2, 0.7, 2.4)[d$alt] + 1250 * (d$alt == 1L)
  d$z <- 4 * (d$alt == 2L)
  cf <- transform(d, z = 0)
  for (cols in list(c("x", "xa", "z"), c("x", "z", "xa"))) {
    p <- suppressWarnings(suppressMessages(
      prepare_mxl_data(d, "id", "alt", "choice", cols, "w")))
    fit <- function(k) {
      start <- stats::setNames(c(0, 0, 0, -2, 0, 0, 0), c(cols, "L_11", "ASC_2", "ASC_3", "ASC_4"))
      start[c("z", "ASC_2")] <- c(-k / 4, k)
      suppressWarnings(id_fit(p, S = 15L, theta_init = unname(start),
                              lower = c(ASC_2 = 0, L_11 = -2), upper = c(L_11 = -2)),
                       classes = cls)
    }
    fits <- lapply(c(0, 1, 4), fit)
    expect_setequal(names(fits[[1L]]$identification$pinned), c("ASC_2", cols[3L]))
    expect_error(suppressWarnings(id_fit(p, S = 15L, identification = "stop",
                                         lower = c(ASC_2 = 0, L_11 = -2), upper = c(L_11 = -2))),
                 class = cls)
    after <- lapply(fits, function(f) {
      expect_warning(s <- predict(f, type = "shares", newdata = cf), class = cls,
                     "`newdata` breaks the dependence")
      s
    })
    for (k in 2:3) {
      expect_equal(fits[[k]]$loglik, fits[[1L]]$loglik, tolerance = 1e-10)
      expect_equal(predict(fits[[k]], type = "shares"), predict(fits[[1L]], type = "shares"),
                   tolerance = 1e-6)
      expect_equal(after[[k]], after[[1L]], tolerance = 1e-6)
    }
    expect_error(consumer_surplus(fits[[1L]], "z"), "z is identified only jointly with",
                 fixed = TRUE)
  }
})

test_that("a dependence that no pin at 0 can remove stops the fit, also under \"warn\"", {
  # q = 1 on alternative 2, plus 2^46 in one situation, with ASC_2 bounded
  # below: one dependence. Read on the rows, it moves ASC_2, which its bound
  # keeps from absorbing q's pin, and a pin of ASC_2 would leave q in the
  # utilities at a scale where its rounding swamps the pin. It got no pin:
  # identification = "stop" fitted the model, as did the default
  set.seed(11L)
  N <- 400L
  J <- 4L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  u <- matrix(d$x + c(0, 0.4, -0.2, 0.3)[d$alt] - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  d$q <- (d$alt == 2L) + 2^46 * (d$id == 1L)
  for (cols in list(c("q", "x"), c("x", "q"))) {
    p <- suppressWarnings(suppressMessages(
      prepare_mxl_data(d, "id", "alt", "choice", cols, "w")))
    for (action in c("warn", "stop")) {
      msg <- tryCatch(suppressWarnings(id_fit(p, S = 15L, identification = action,
                                              lower = c(ASC_2 = 0, L_11 = -2),
                                              upper = c(L_11 = -2))),
                      choicer_unidentified_specification = conditionMessage)
      expect_type(msg, "character")
      expect_match(msg, "^The model is not identified, so it is not fitted\\. q is not identified")
      if (action == "warn") {
        expect_match(msg, paste("ASC_2 is bounded, so it cannot absorb the pin; pinned by",
                                "hand, ASC_2 would leave q in the utilities"), fixed = TRUE)
        expect_match(msg, "Leave q out, drop the bounds, or compute it again", fixed = TRUE)
      }
    }
  }
})

test_that("a dependence that the pooled factor gives part of another is pinned on the rows' line", {
  # z = 4 on alternative 3 (plus 2^46 in one situation) and q = 1 there
  # (plus 2^44 in another), which the constants absorb, and xa = x / 2 + a
  # level per alternative + 1024 on alternative 1, with ASC_2 bounded below:
  # three dependences. The pooled factor, whose rounding grows with z's
  # values, gives z's direction a part of xa's: the rows keep it only with
  # ASC_2 (the pin of xa's) moving, or not at all, and in the order q, z, x,
  # xa it got no pin, and fits started along z's dependence ended apart.
  # What the other pins leave of the line that the rows keep is z's
  # dependence alone, pinned in both orders
  cls <- "choicer_unidentified_specification"
  mk <- function(seed) {
    set.seed(seed)
    N <- 400L
    J <- 3L
    d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
    n <- nrow(d)
    d$x <- round(stats::rnorm(n) * 8) / 8
    d$w <- stats::rnorm(n)
    d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
    d$xa <- d$x / 2 + c(-1.25, 0.25, -0.75)[d$alt] + 1024 * (d$alt == 1L)
    d$z <- 4 * (d$alt == 3L) + 2^46 * (d$id == 1L)
    d$q <- (d$alt == 3L) + 2^44 * (d$id == 2L)
    d
  }
  # a direction's combination of its columns and constants, within each
  # situation: its largest range, relative to its terms
  spread <- function(x, nm, d) {
    s <- nm[x$support]
    on <- !startsWith(s, "ASC_")
    Z <- as.matrix(d[s[on]])
    lev <- numeric(3L)
    lev[as.integer(sub("ASC_", "", s[!on]))] <- x$v[!on]
    U <- drop(Z %*% x$v[on]) + lev[d$alt]
    G <- drop(abs(Z) %*% abs(x$v[on])) + abs(lev[d$alt])
    max(tapply(U, d$id, function(u) diff(range(u))) / tapply(G, d$id, max))
  }
  for (seed in c(3L, 5L)) {
    d <- mk(seed)
    for (cols in list(c("q", "z", "x", "xa"), c("xa", "x", "z", "q"))) {
      p <- suppressWarnings(suppressMessages(prepare_mxl_data(d, "id", "alt", "choice", cols, "w")))
      chk <- id_check(p, lower = c(ASC_2 = 0))
      nm <- chk$sp$names
      expect_setequal(nm[vapply(chk$location, `[[`, 1L, "pivot")], c("z", "q", "ASC_2"))
      expect_null(chk$near)
      for (x in chk$location) expect_lt(spread(x, nm, d), 2^-40)
      if (seed != 3L) next
      # the fit, from starts moved along z's dependence (which leaves every
      # utility difference as it is), and what is computed from it
      fit <- function(k) {
        start <- stats::setNames(numeric(length(cols) + 3L), c(cols, "L_11", "ASC_2", "ASC_3"))
        start[c("L_11", "z", "ASC_3")] <- c(-2, k, -4 * k)
        suppressWarnings(id_fit(p, S = 15L, theta_init = unname(start),
                                lower = c(ASC_2 = 0, L_11 = -2), upper = c(L_11 = -2)),
                         classes = cls)
      }
      fits <- lapply(c(0, 0.5, -0.5), fit)
      expect_setequal(names(fits[[1L]]$identification$pinned), c("z", "q", "ASC_2"))
      for (k in 2:3) {
        expect_equal(fits[[k]]$loglik, fits[[1L]]$loglik, tolerance = 1e-10)
        expect_equal(predict(fits[[k]], type = "shares"), predict(fits[[1L]], type = "shares"),
                     tolerance = 1e-6)
      }
      expect_warning(predict(fits[[1L]], type = "shares", newdata = transform(d, z = 0)),
                     "`newdata` breaks the dependence", class = cls)
      expect_error(consumer_surplus(fits[[1L]], "z"), "z is identified only jointly with",
                   fixed = TRUE)
      expect_error(suppressWarnings(id_fit(p, S = 15L, identification = "stop",
                                           lower = c(ASC_2 = 0, L_11 = -2), upper = c(L_11 = -2))),
                   class = cls)
    }
  }
})

test_that("a dependence whose pins the bounds hold is pinned with new pivots for all", {
  # xa = x + a level per alternative + 2^10 on alternative 3, z = 3 on
  # alternative 4, q = 1 on alternative 3 and y = x / 4 + 1 on alternative
  # 2, with ASC_2, ASC_3 and q at least 0 and xa at least -5: four
  # dependences. The search pins q, ASC_2 and z and holds xa's, whose pin
  # would move ASC_3 against its bound, as would its others but those that
  # another direction moves. It got no pin: the rows kept it only with ASC_2
  # moving. Pins of q, ASC_3, ASC_2 and z pass, q's and ASC_3's directions
  # each with a part of xa's
  cls <- "choicer_unidentified_specification"
  N <- 80L
  J <- 4L
  mk <- function(seed) {
    set.seed(seed)
    d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
    d$x <- round(stats::rnorm(nrow(d)) * 8) / 8
    d$w <- stats::rnorm(nrow(d))
    d$choice <- 0L
    d$choice[(seq_len(N) - 1L) * J + sample.int(J, N, replace = TRUE)] <- 1L
    d$xa <- d$x + c(-2, 2.25, -0.75, -0.75)[d$alt] + 1024 * (d$alt == 3L)
    d$z <- 3 * (d$alt == 4L)
    d$q <- 1 * (d$alt == 3L)
    d$y <- d$x / 4 + (d$alt == 2L)
    d
  }
  lower <- c(ASC_2 = 0, ASC_3 = 0, xa = -5, q = 0)
  # in seed 1 the search holds xa's pin; in seed 2 the rows' reading does
  for (seed in 1:2) {
    d <- mk(seed)
    for (cols in list(c("xa", "z", "q", "x", "y"), c("y", "x", "q", "z", "xa"))) {
      p <- suppressWarnings(suppressMessages(prepare_mxl_data(d, "id", "alt", "choice", cols, "w")))
      chk <- id_check(p, lower = lower)
      nm <- chk$sp$names
      expect_setequal(nm[vapply(chk$location, `[[`, 1L, "pivot")], c("q", "ASC_3", "ASC_2", "z"))
      for (x in chk$location) {
        expect_false(x$fixed || length(x$stuck) > 0L || length(x$swamped) > 0L)
      }
      # the fit: the pins leave its maximum where it is, a change of xa
      # breaks a dependence that they name, and "stop" stops
      lo <- c(lower, L_11 = -2)
      f <- suppressWarnings(id_fit(p, S = 15L, lower = lo, upper = c(L_11 = -2)), classes = cls)
      expect_setequal(names(f$identification$pinned), c("q", "ASC_3", "ASC_2", "z"))
      free <- id_fit(p, S = 15L, identification = "none", lower = lo, upper = c(L_11 = -2))
      expect_equal(f$loglik, free$loglik, tolerance = 1e-10)
      expect_warning(predict(f, type = "shares", newdata = transform(d, xa = x)),
                     "`newdata` breaks the dependence", class = cls)
      expect_error(suppressWarnings(id_fit(p, S = 15L, identification = "stop", lower = lo,
                                           upper = c(L_11 = -2))),
                   class = cls)
    }
  }
})

test_that("a pin of a parameter that its dependence barely moves stops the fit", {
  # In the first design, z2 = a level per alternative and xc = x / 4 +
  # x2 / 2 + a level per alternative + 2^24 on alternative 5, with
  # ASC_2 >= -1 and 0 <= ASC_3 <= 5: two dependences, whose pins only ASC_2
  # and ASC_3 can take (the bounds keep the others from absorbing one).
  # xc's then moves ASC_3 by 2e-7 of what it moves ASC_5, and a pin of
  # ASC_3 puts the coefficients that absorb it at millions, where the fit
  # stopped (a success code) 2.3 below the likelihood's maximum; with the
  # pins dropped, identification = "stop" fitted the model. In the second,
  # xa = x / 2 + a level per alternative + 2^30 on alternative 4, z3 = 1 on
  # alternatives 3 and 4 and q = 1 on alternative 4 (plus 2^24 in two
  # situations), with ASC_2 >= 0 and ASC_4 >= 0: three dependences, of
  # which only ASC_4's was pinned, and the fit left the other two free. No
  # pin removes such a dependence safely, so the fit stops before the
  # draws, saying why
  dy <- function(n) round(stats::rnorm(n) * 256) / 256
  mk <- function(seed, J, N, lev, ...) {
    set.seed(seed)
    d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
    n <- nrow(d)
    d$x <- dy(n)
    d$x2 <- dy(n)
    d$w <- dy(n)
    u <- d$x + c(0, 0.4, -0.2, 0.3, 0.1, -0.1)[d$alt] + stats::rnorm(N, 0.5, 0.8)[d$id] * d$w -
      log(-log(stats::runif(n)))
    d$choice <- as.integer(seq_len(n) %in% tapply(seq_len(n), d$id, function(r) r[which.max(u[r])]))
    d
  }
  d1 <- mk(120L, 6L, 300L)
  d1$z2 <- c(0, -0.625, -0.9375, -1.6875, -0.75, -0.9375)[d1$alt]
  d1$xc <- d1$x / 4 + d1$x2 / 2 + c(0, -1.5625, 0.3125, 0.5625, 0.25, -0.625)[d1$alt] +
    2^24 * (d1$alt == 5L)
  d2 <- mk(40L, 4L, 400L)
  d2$xa <- d2$x / 2 + c(0.8125, -1, 0, 0)[d2$alt] + 2^30 * (d2$alt == 4L)
  d2$z3 <- as.numeric(d2$alt %in% 3:4)
  d2$q <- (d2$alt == 4L) + 2^24 * (d2$id %in% c(29L, 203L))
  designs <- list(
    list(d = d1, cols = c("xc", "x", "x2", "z2"), lower = c(ASC_2 = -1, ASC_3 = 0),
         upper = c(ASC_3 = 5), pin = "ASC_3"),
    list(d = d2, cols = c("q", "z3", "x", "xa", "x2"), lower = c(ASC_2 = 0, ASC_4 = 0, L_11 = -2),
         upper = c(L_11 = -2), pin = "ASC_2"))
  for (ds in designs) {
    for (cols in list(ds$cols, rev(ds$cols))) {
      p <- suppressWarnings(suppressMessages(prepare_mxl_data(ds$d, "id", "alt", "choice", cols, "w")))
      for (action in c("warn", "stop")) {
        msg <- tryCatch(suppressWarnings(id_fit(p, S = 15L, identification = action,
                                                lower = ds$lower, upper = ds$upper)),
                        choicer_unidentified_specification = conditionMessage)
        expect_type(msg, "character")
        expect_match(msg, "^The model is not identified, so it is not fitted\\.")
        if (action == "warn") {
          expect_match(msg, paste("A pin of", ds$pin, "at 0 would put the coefficients that",
                                  "absorb it at scales that the fit does not reach from its start"),
                       fixed = TRUE)
        }
      }
    }
  }
})

test_that("new pivots skip a column whose values dwarf its variation where the search reads its share as rounding", {
  # Within each situation x1 = -s3 / 2, x2 = s1 / 2 - 2 s3 + 1 on
  # alternative 1 and w1 = s3 - s1 + 1/2 on alternative 4, so that
  # w1 = 6 x1 - 2 x2 + 2 on alternative 1 + 1/2 on alternative 4: Mu_w1's
  # column is a combination of x1's, x2's and the constants'. Each column
  # also has a large level per situation (x1's 4e15 to 8e15, whose rounding
  # is as large as x1's variation). The search's pin, Mu_w1, would move its
  # effect onto x1's coefficient, which x1's rounding swamps: the fit stops.
  # New pivots for all the dependences moved that pin onto x1 itself, whose
  # share of the dependence the rows read only up to its rounding and the
  # search's reading at that pivot takes for rounding: the fit pinned x1,
  # where moving the unchecked fit's estimates along the dependence to
  # x1 = 0 lowers the log-likelihood by about 1 (the stored values break the
  # dependence by x1's rounding, which the fit reads as variation)
  set.seed(1L)
  N <- 80L
  J <- 4L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  s1 <- stats::rnorm(n)
  s3 <- stats::rnorm(n)
  lev <- function() stats::runif(N, 1, 2)[d$id]
  d$x1 <- 4e15 * lev() - s3 / 2
  d$x2 <- 1e15 * lev() + (d$alt == 1L) - 2 * s3 + s1 / 2
  d$w1 <- 1e15 * lev() + (d$alt == 4L) / 2 - s1 + s3
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  for (cols in list(c("x1", "x2"), c("x2", "x1"))) {
    p <- suppressWarnings(suppressMessages(prepare_mxl_data(d, "id", "alt", "choice", cols, "w1")))
    for (action in c("warn", "stop")) {
      msg <- tryCatch(suppressWarnings(id_fit(p, S = 15L, identification = action,
                                              rc_dist = 0L, rc_mean = TRUE)),
                      choicer_unidentified_specification = conditionMessage)
      expect_type(msg, "character")
      expect_match(msg, "^The model is not identified, so it is not fitted\\.")
      if (action == "warn") {
        expect_match(msg, paste("A pin of Mu_w1 at 0 would move its effect onto the coefficient",
                                "of x1, whose values dwarf its variation"),
                     fixed = TRUE)
      }
    }
  }
})

test_that("new pivots keep a column whose values dwarf its variation where another pin holds the others' dependence", {
  # x2 is a combination of the constants, pinned at ASC_2, and x4 one of
  # x1, x2, x3 and the constants. x3 has 2^50 in one situation and x4 2^40
  # in another, where their values dwarf their variation. In the order x1,
  # x2, x3, x4 the search pins x4, whose pin would move its effect onto x3's
  # coefficient; new pivots move it onto x3, whose pin moves nothing rough.
  # The check refused x3 as a column whose share the search's reading takes
  # for rounding, as the other columns had a dependence of their own: x2's,
  # which the pin of ASC_2 holds. That order stopped and the other pinned x3
  # (at 9cbf2c2 neither pinned x4's dependence)
  set.seed(1L)
  N <- 80L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  d$x1 <- sample(-2:2, n, TRUE)
  d$x2 <- c(-5.5, -4, 4)[d$alt]
  d$x3 <- sample(-2:2, n, TRUE)
  d$x4 <- d$x1 / 2 - 2 * d$x2 + 3 * d$x3 + c(0.5, -1, 2)[d$alt] + sample(-3:3, N, TRUE)[d$id]
  d$x4[d$id == 1L] <- d$x4[d$id == 1L] + 2^40
  d$x3[d$id == 50L] <- d$x3[d$id == 50L] + 2^50
  d$w <- sample(-2:2, n, TRUE)
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  ll <- numeric()
  for (cols in list(c("x1", "x2", "x3", "x4"), c("x4", "x3", "x2", "x1"))) {
    p <- suppressWarnings(suppressMessages(prepare_mxl_data(d, "id", "alt", "choice", cols, "w")))
    fit <- suppressWarnings(id_fit(p, S = 15L, rc_dist = 0L, upper = c(ASC_2 = 0)))
    expect_setequal(names(fit$identification$pinned), c("x3", "ASC_2"))
    ll <- c(ll, fit$loglik)
  }
  expect_equal(ll[2L], ll[1L], tolerance = 1e-6)
})

test_that("new pivots skip a column whose values dwarf its variation where another pin's constant does not hold the others' dependence", {
  # The recipe of the test above, its variation three times as large, with
  # z the indicator of alternative 3, ASC_3 <= 0 (z's dependence is pinned
  # at ASC_3), and alternative 3's levels 101 on x2 and -200 on w1. New
  # pivots move the pin of x2 onto x1, and the search's reading at them
  # takes x1's share for rounding: x2 alone is its levels within the check's
  # tolerance, a dependence that moves ASC_3 and that the other dependences
  # do not span (with z standing in for ASC_3 it moves no pin), which the
  # pin of x1 would leave free. The check counted it as held, as one that
  # moves another pin's constant, and pinned x1, Mu_w1 and ASC_3: with 30
  # draws, the best of several starts for those pins falls 0.46 short in
  # log-likelihood of the best for Mu_w1 and ASC_3 pinned alone. With x2
  # before x1 the search picks x1 itself, and its own picks are not read so:
  # those orders pin x1, as at 9cbf2c2 (a limit that the help states)
  set.seed(1L)
  N <- 80L
  J <- 4L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  s1 <- stats::rnorm(n)
  s3 <- stats::rnorm(n)
  lev <- function() stats::runif(N, 1, 2)[d$id]
  d$x1 <- 4e15 * lev() - 1.5 * s3
  d$x2 <- 1e15 * lev() + (d$alt == 1L) + 101 * (d$alt == 3L) - 6 * s3 + 1.5 * s1
  d$w1 <- 1e15 * lev() + (d$alt == 4L) / 2 - 200 * (d$alt == 3L) - 3 * s1 + 3 * s3
  d$z <- as.numeric(d$alt == 3L)
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  p <- suppressWarnings(suppressMessages(prepare_mxl_data(d, "id", "alt", "choice", c("x1", "x2", "z"), "w1")))
  for (action in c("warn", "stop")) {
    msg <- tryCatch(suppressWarnings(id_fit(p, S = 15L, identification = action, rc_dist = 0L,
                                            rc_mean = TRUE, upper = c(ASC_3 = 0))),
                    choicer_unidentified_specification = conditionMessage)
    expect_type(msg, "character")
    expect_match(msg, "^The model is not identified, so it is not fitted\\.")
    if (action == "warn") {
      expect_match(msg, paste("A pin of x2 at 0 would move its effect onto the coefficient",
                              "of x1, whose values dwarf its variation"),
                   fixed = TRUE)
    }
  }
})

test_that("a joined group's level counts in a settled direction's moves of the constants", {
  # alternatives 1 and 2, and 3 to 5, never share a situation, and z = 1 on
  # alternative 4, with z >= 1, ASC_3 <= 0, ASC_4 >= 0 and ASC_5 >= -5: one
  # group's level joins the columns' combinations. Settled again without
  # that level, a direction that moved the other pin's constant only
  # through it would pass for one that does not (as an earlier form of
  # these settles did), and the fit would stop where the pins of ASC_4 and
  # ASC_3 pass
  set.seed(5L)
  N <- 300L
  d <- do.call(rbind, lapply(seq_len(N), function(i) {
    data.frame(id = i, alt = if (i %% 2L) 1:2 else 3:5)
  }))
  d$x <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  d$choice <- 0L
  for (i in unique(d$id)) {
    r <- which(d$id == i)
    d$choice[r[sample.int(length(r), 1L)]] <- 1L
  }
  d$z <- as.numeric(d$alt == 4L)
  p <- suppressWarnings(suppressMessages(prepare_mxl_data(d, "id", "alt", "choice", c("x", "z"), "w")))
  chk <- id_check(p, lower = c(z = 1, ASC_4 = 0, ASC_5 = -5), upper = c(ASC_3 = 0))
  nm <- chk$sp$names
  expect_setequal(nm[vapply(chk$location, `[[`, 1L, "pivot")], c("ASC_4", "ASC_3"))
  expect_warning(.mxl_ident_respond(chk, "warn", "none", "choice situation"),
                 "ASC_4 is not identified, so it is pinned at 0",
                 class = "choicer_unidentified_specification")
})

test_that("a dependence whose line needs another's own pivot to keep the others still is pinned", {
  # z1 = 1 on alternatives 3 and 4, z2 = 2 on alternatives 2 and 3, and
  # xa3 = x / 2 + a level per alternative + 2^10 on alternative 3, with
  # ASC_3 >= 0: three dependences. In the order z2, z1, xa3, x only ASC_3
  # was pinned, and every standard error was NA. Both orders pin three
  # parameters, and each start moved along z1's dependence (which leaves
  # every utility as it is) gives one fit
  cls <- "choicer_unidentified_specification"
  set.seed(1L)
  N <- 300L
  J <- 5L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  d$x <- round(stats::rnorm(n) * 8) / 8
  d$w <- round(stats::rnorm(n) * 8) / 8
  u <- d$x + c(0, 0.4, -0.2, 0.3, 0.1)[d$alt] - log(-log(stats::runif(n)))
  d$choice <- as.integer(seq_len(n) %in% tapply(seq_len(n), d$id, function(r) r[which.max(u[r])]))
  d$z1 <- as.numeric(d$alt %in% 3:4)
  d$z2 <- 2 * (d$alt %in% 2:3)
  d$xa3 <- d$x / 2 + c(1.9375, 1.1875, -0.5, 1.5625, -0.5)[d$alt] + 2^10 * (d$alt == 3L)
  cf <- transform(d, z1 = 0)
  lo <- c(ASC_3 = 0, L_11 = -2)
  up <- c(L_11 = -2)
  for (cols in list(c("z2", "z1", "xa3", "x"), c("x", "xa3", "z1", "z2"))) {
    p <- suppressWarnings(suppressMessages(
      prepare_mxl_data(d, "id", "alt", "choice", cols, "w")))
    fit <- function(k) {
      start <- stats::setNames(c(0, 0, 0, 0, -2, 0, 0, 0, 0),
                               c(cols, "L_11", paste0("ASC_", 2:5)))
      start[c("z1", "z2", "ASC_2", "ASC_4")] <- c(k, -k / 2, k, -k)
      suppressWarnings(id_fit(p, S = 15L, theta_init = unname(start), lower = lo, upper = up),
                       classes = cls)
    }
    fits <- lapply(c(0, 1, 4), fit)
    pinned <- names(fits[[1L]]$identification$pinned)
    expect_length(pinned, 3L)
    expect_true(all(c("ASC_3", "z1") %in% pinned))
    # the five that are neither pinned nor fixed (L_11)
    expect_identical(sum(is.finite(fits[[1L]]$se)), 5L)
    expect_error(suppressWarnings(id_fit(p, S = 15L, identification = "stop", lower = lo,
                                         upper = up)),
                 class = cls)
    after <- lapply(fits, function(f) {
      expect_warning(s <- predict(f, type = "shares", newdata = cf), class = cls,
                     "`newdata` breaks the dependence")
      s
    })
    for (k in 2:3) {
      expect_equal(fits[[k]]$loglik, fits[[1L]]$loglik, tolerance = 1e-10)
      expect_equal(after[[k]], after[[1L]], tolerance = 1e-6)
    }
    expect_error(consumer_surplus(fits[[1L]], "z1"), "z1 is identified only jointly with",
                 fixed = TRUE)
  }
})

test_that("a dependence that the rows keep through a third alternative's rows is pinned", {
  # x on a grid of eighths, xa = x + a level per alternative + 2^20 on
  # alternative 2, z = 1 on alternative 1 + 2^40 in one situation, q = 2 on
  # alternative 3 + 2^47 in another, y = x / 4 + 1 on alternative 1, with
  # ASC_2 <= 0: four dependences. In both orders z got no pin, with no
  # message. Read with ASC_2 (another pin) held, z's line must also be
  # refitted with each alternative's level shared across its pairs: taken
  # pair by pair, as if no row tied alternative 1's level to alternative
  # 2's where the rows meet through alternative 3's, the refit took the
  # step that it takes with nothing held, and the rows broke it. Both orders
  # pin z, and each start moved along its dependence gives one fit
  cls <- "choicer_unidentified_specification"
  set.seed(58L)
  N <- 80L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  n <- nrow(d)
  d$x <- round(stats::rnorm(n) * 8) / 8
  d$w <- stats::rnorm(n)
  d$choice <- as.integer(stats::ave(stats::runif(n), d$id, FUN = function(u) u == max(u)))
  d$xa <- d$x + c(0.75, -0.75, -0.25)[d$alt] + 2^20 * (d$alt == 2L)
  d$z <- (d$alt == 1L) + 2^40 * (d$id == 1L)
  d$q <- 2 * (d$alt == 3L) + 2^47 * (d$id == 2L)
  d$y <- d$x / 4 + (d$alt == 1L)
  cf <- transform(d, z = 0)
  lo <- c(y = -5, L_11 = -2)
  up <- c(ASC_2 = 0, L_11 = -2)
  for (cols in list(c("xa", "y", "z", "x", "q"), c("q", "x", "z", "y", "xa"))) {
    p <- suppressWarnings(suppressMessages(
      prepare_mxl_data(d, "id", "alt", "choice", cols, "w")))
    chk <- id_check(p, lower = lo, upper = up)
    nm <- chk$sp$names
    expect_setequal(nm[vapply(chk$location, `[[`, 1L, "pivot")], c("q", "z", "y", "ASC_2"))
    expect_null(chk$near)
    fit <- function(k) {
      start <- stats::setNames(c(0, 0, 0, 0, 0, -2, 0, 0), c(cols, "L_11", "ASC_2", "ASC_3"))
      start[c("z", "ASC_2", "ASC_3")] <- k
      suppressWarnings(id_fit(p, S = 15L, theta_init = unname(start), lower = lo, upper = up),
                       classes = cls)
    }
    fits <- lapply(c(0, -1, -4), fit)
    expect_setequal(names(fits[[1L]]$identification$pinned), c("q", "z", "y", "ASC_2"))
    expect_error(suppressWarnings(id_fit(p, S = 15L, identification = "stop", lower = lo,
                                         upper = up)),
                 class = cls)
    after <- lapply(fits, function(f) {
      expect_warning(s <- predict(f, type = "shares", newdata = cf), class = cls,
                     "`newdata` breaks the dependence")
      s
    })
    for (k in 2:3) {
      expect_equal(fits[[k]]$loglik, fits[[1L]]$loglik, tolerance = 1e-10)
      expect_equal(after[[k]], after[[1L]], tolerance = 1e-6)
    }
    expect_error(consumer_surplus(fits[[1L]], "z"), "z is identified only jointly with",
                 fixed = TRUE)
  }
})

test_that("a held constant of a group of alternatives takes the group's level, which is free", {
  # alternatives 1 and 2, and 3 to 5, never share a situation, so ASC_5 sets
  # the second group's level. xa = x + a level per alternative + 2^10 on
  # alternative 3, z = 1 on alternative 1 + 2^40 in one situation, q = 2 on
  # alternative 3 + 2^47 in another and y = x / 4 + 1/2 on alternative 4,
  # with ASC_2 >= 0, ASC_3 >= 0, ASC_4 >= -5, z <= 0 and y <= 0: five
  # dependences, of which only z's and y's got pins, with no message. Read
  # with the constants of ASC_3 and ASC_4 (other pins) held, q's direction
  # must leave the group's level free: held at its own move of ASC_5, the
  # pooled factor's to its rounding, which the rows resolve far more
  # finely, their alternatives' levels break it, and q is left free
  cls <- "choicer_unidentified_specification"
  set.seed(1L)
  N <- 80L
  d <- do.call(rbind, lapply(seq_len(N), function(i) {
    data.frame(id = i, alt = if (i %% 2L) 1:2 else 3:5)
  }))
  n <- nrow(d)
  d$x <- round(stats::rnorm(n) * 8) / 8
  d$w <- stats::rnorm(n)
  d$choice <- as.integer(stats::ave(stats::runif(n), d$id, FUN = function(u) u == max(u)))
  d$xa <- d$x + c(0.25, 0.25, 1023.75, -0.75, -1.5)[d$alt]
  d$z <- (d$alt == 1L) + 2^40 * (d$id == 1L)
  d$q <- 2 * (d$alt == 3L) + 2^47 * (d$id == 2L)
  d$y <- d$x / 4 + 0.5 * (d$alt == 4L)
  lo <- c(ASC_2 = 0, ASC_3 = 0, ASC_4 = -5)
  up <- c(z = 0, y = 0)
  pins <- c("z", "q", "y", "ASC_4", "ASC_3")
  orders <- list(c("q", "x", "xa", "z", "y"), c("y", "z", "xa", "x", "q"),
                 c("x", "xa", "y", "q", "z"))
  for (cols in orders) {
    p <- suppressWarnings(suppressMessages(
      prepare_mxl_data(d, "id", "alt", "choice", cols, "w")))
    chk <- id_check(p, lower = lo, upper = up)
    nm <- chk$sp$names
    expect_setequal(nm[vapply(chk$location, `[[`, 1L, "pivot")], pins)
    expect_null(chk$near)
  }
  for (cols in orders[1:2]) {
    p <- suppressWarnings(suppressMessages(
      prepare_mxl_data(d, "id", "alt", "choice", cols, "w")))
    f <- suppressWarnings(id_fit(p, S = 15L, lower = lo, upper = up), classes = cls)
    expect_setequal(names(f$identification$pinned), pins)
    expect_error(suppressWarnings(id_fit(p, S = 15L, identification = "stop", lower = lo,
                                         upper = up)),
                 class = cls)
  }
})

test_that("a bounded column that a dependence moves only by its rounding holds no pin", {
  # xa1 = x / 4 + a level per alternative + 2^30 on alternative 1, and xa2 =
  # x + a level + 2^24 on alternative 4, in situations of two to four
  # alternatives, with x2 >= 0, ASC_2 >= -5 and ASC_4 >= 0: two dependences,
  # pinned at ASC_4 and ASC_2. x2 is in neither, but the pooled factor and
  # the rows' refit leave it a move at their rounding (1e-26 of the largest
  # in these seeds); where that move made x2 a column that ASC_4's pin
  # would push past its bound, the fit stopped, and no other pins passed
  for (seed in c(1L, 3L, 16L)) {
    set.seed(seed)
    N <- 400L
    J <- 4L
    d <- do.call(rbind, lapply(seq_len(N), function(i) {
      data.frame(id = i, alt = sort(sample(J, sample(2:J, 1L))))
    }))
    n <- nrow(d)
    g8 <- function(n) round(stats::rnorm(n) * 8) / 8
    d$x <- g8(n)
    d$x2 <- g8(n)
    d$w <- g8(n)
    d$choice <- 0L
    u <- d$x + 0.5 * d$x2 - log(-log(stats::runif(n)))
    d$choice[unlist(tapply(seq_len(n), d$id, function(r) r[which.max(u[r])]))] <- 1L
    d$xa1 <- d$x / 4 + (round(stats::rnorm(J) * 16) / 16)[d$alt] + 2^30 * (d$alt == 1L)
    d$xa2 <- d$x + (round(stats::rnorm(J) * 16) / 16)[d$alt] + 2^24 * (d$alt == 4L)
    p <- suppressWarnings(suppressMessages(
      prepare_mxl_data(d, "id", "alt", "choice", c("x2", "xa2", "xa1", "x"), "w")))
    chk <- id_check(p, lower = c(ASC_2 = -5, ASC_4 = 0, x2 = 0))
    nm <- chk$sp$names
    expect_setequal(nm[vapply(chk$location, `[[`, 1L, "pivot")], c("ASC_4", "ASC_2"))
    for (x in chk$location) expect_false("x2" %in% nm[x$stuck])
    expect_warning(.mxl_ident_respond(chk, "warn", "none", "choice situation"),
                   "ASC_4 is not identified, so it is pinned at 0",
                   class = "choicer_unidentified_specification")
  }
})

test_that("a held constant of a group pinned at once takes its own level: the group's is fixed", {
  # Alternatives 1 and 2, and 3 to 5, share no choice situation, and none of
  # the second group's constants is bounded: its level is pinned at once,
  # at ASC_5, which no direction then moves. xa1 = x / 4 + a level + 2^30 on
  # alternative 3, y2 = x / 4 + 1024 on alternative 3 and z23 = 1 on
  # alternatives 3 and 4. Read with ASC_3 (another pin) held, y2's and
  # z23's dependences took the group's level as free, as where no constant
  # of the group is pinned: the shift that kept ASC_3 still moved ASC_5,
  # which the directions do not carry, and both were recorded off the rows
  # by up to 5e-7 of their terms
  set.seed(1L)
  N <- 80L
  d <- do.call(rbind, lapply(seq_len(N), function(i) {
    data.frame(id = i, alt = if (i %% 2L) 1:2 else 3:5)
  }))
  n <- nrow(d)
  g8 <- function(n) round(stats::rnorm(n) * 8) / 8
  d$x <- g8(n)
  d$x2 <- g8(n)
  d$w <- g8(n)
  d$choice <- as.integer(stats::ave(stats::runif(n), d$id, FUN = function(u) u == max(u)))
  d$xa1 <- d$x / 4 + (round(stats::rnorm(5L) * 16) / 16)[d$alt] + 2^30 * (d$alt == 3L)
  d$y2 <- d$x / 4 + 1024 * (d$alt == 3L)
  d$z23 <- as.numeric(d$alt %in% 3:4)
  p <- suppressWarnings(suppressMessages(
    prepare_mxl_data(d, "id", "alt", "choice", c("z23", "y2", "xa1", "x2", "x"), "w")))
  chk <- id_check(p, lower = c(z23 = -5, xa1 = 1, x = 1))
  nm <- chk$sp$names
  # a direction's combination of its columns and constants, within each
  # situation that it involves: its largest range, relative to its terms
  spread <- function(x) {
    s <- nm[x$support]
    on <- !startsWith(s, "ASC_")
    Z <- as.matrix(d[s[on]])
    lev <- numeric(5L)
    lev[as.integer(sub("ASC_", "", s[!on]))] <- x$v[!on]
    U <- drop(Z %*% x$v[on]) + lev[d$alt]
    G <- drop(abs(Z) %*% abs(x$v[on])) + abs(lev[d$alt])
    r <- tapply(U, d$id, function(u) diff(range(u)))
    g <- tapply(G, d$id, max)
    max(r[g > 0] / g[g > 0])
  }
  piv <- nm[vapply(chk$location, `[[`, 1L, "pivot")]
  expect_setequal(piv, c("z23", "y2", "ASC_3", "ASC_5"))
  for (x in chk$location) expect_lt(spread(x), 2^-40)
})

test_that("a dependence among columns of very different sizes is refitted on each row's terms", {
  # with an outside option, xa = x / 2 + a level per alternative + big on
  # alternative 1: exact to each row's rounding. The pooled factor gives x's
  # coefficient to the rounding of alternative 1's rows (off by 1e-10 at
  # big = 2^20, by 4e-6 at 2^36), so the other rows break it, and a refit by
  # plain least squares fits it only as closely as alternative 1's rows
  # allow, whose allowances are 2^20 to 2^36 times the others': the fit
  # pinned nothing, and warned that more than rounding broke the dependence.
  # The refit weighs each row by its own allowance (and, at 2^36, is not
  # refused for the rounding of the sums it predicts from), and finds -1/2
  set.seed(2L)
  N <- 300L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  d$price <- stats::runif(nrow(d), 1, 3)
  v <- 1.5 * d$x - d$price + d$w * stats::rnorm(nrow(d), 0.5, 0.8)
  u <- rbind(-log(-log(stats::runif(N))), matrix(v - log(-log(stats::runif(nrow(d)))), J))
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max) - 1L, each = J))
  for (big in c(2^20, 2^36)) {
    d$xa <- d$x / 2 + c(0.7, -1.2, 3.1)[d$alt] + big * (d$alt == 1L)
    p <- suppressWarnings(suppressMessages(prepare_mxl_data(
      d, "id", "alt", "choice", c("price", "x", "xa"), "w", include_outside_option = TRUE)))
    chk <- id_check(p)
    expect_length(chk$location, 1L)
    expect_null(chk$near)
    x <- chk$location[[1L]]
    nm <- chk$sp$names
    expect_identical(nm[x$pivot], "xa")
    expect_lt(abs(x$v[nm[x$support] == "x"] / x$v[nm[x$support] == "xa"] + 0.5), 1e-14)
  }
})

test_that("a column in both X and W is named once where its values dwarf its variation", {
  # without rc_mean, a random coefficient's column is in X and in W
  txt <- .ident_ill_text(c(x = 1e-12, x = 1e-12))
  expect_match(txt, "^x varies within choice situations by only 1e-12 of its values")
  expect_match(txt, "Subtracting from it any one value per choice situation", fixed = TRUE)
})

test_that("a situation of one row with a large value leaves the check's weights finite", {
  # situation 1 has one row, whose `big` dwarfs the column's other values:
  # the summary took that row's square away again from a sum that held it,
  # which cancelled to 0, and the check stopped where the unchecked fit runs
  set.seed(1)
  N <- 60L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d <- d[!(d$id == 1L & d$alt > 1L), ]
  n <- nrow(d)
  d$x <- sample(-2:2, n, TRUE)
  d$w <- sample(-2:2, n, TRUE)
  d$big <- sample(-2:2, n, TRUE) + 2^40 * (d$id == 1L)
  first <- !duplicated(d$id)
  d$choice <- as.integer(first)
  fit <- function(...) {
    suppressWarnings(suppressMessages(run_mxlogit(d, "id", "alt", "choice", ..., S = 10L,
                                                  control = list(maxeval = 1L))))
  }
  expect_no_error(fit(c("x", "big"), "w", use_asc = FALSE))
  expect_no_error(fit("x", "big", rc_mean = TRUE, use_asc = FALSE))
})

test_that("a near dependence below the pooled norms' resolution is worded as such", {
  # and, since other columns can account for the small variation where their
  # part in it is below the pooled rows' rounding, the text claims that the
  # likelihood determines the coefficients only where none does
  sp <- list(names = "x", outside = FALSE)
  expect_match(.ident_near_text(list(par = 1L, constants = TRUE, size = 0), sp),
               "takes one value per alternative but for less than 1e-15 of its own variation",
               fixed = TRUE)
  expect_match(.ident_near_text(list(par = 1L, constants = FALSE, size = 3e-15), sp),
               "Unless other columns account for that small variation, the likelihood",
               fixed = TRUE)
  expect_match(.ident_near_text(list(par = 1L, constants = TRUE, size = 9.1e-13), sp),
               "takes one value per alternative but for 9.1e-13 of its own variation", fixed = TRUE)
  expect_match(.ident_near_text(list(par = 1L, constants = TRUE, size = 1e-13, undecided = TRUE), sp),
               "which the check could not trace to rounding or not row by row", fixed = TRUE)
})

test_that("what the constants absorb is read by blocks, as the joint summary has it", {
  # one value per alternative (q), but for one row (q1); log(price / income),
  # whose income each situation's alternatives have in common; two columns
  # that differ by one value per alternative
  set.seed(5L)
  n_alt <- 7L
  M <- sample(2:5, 150L, TRUE)
  id <- rep(seq_along(M), M)
  alt <- unlist(lapply(M, function(m) sort(sample(n_alt, m))))
  q <- stats::rnorm(n_alt)
  e <- stats::rnorm(length(id))
  X <- cbind(q = q[alt], q1 = q[alt] + (seq_along(alt) == 400L), e = e)
  W <- cbind(lpy = log(1:7)[alt] - log(id), e2 = 3 * e + c(2, 0, 1, 1, -1, 0, 0.5)[alt])
  d <- list(X = X, W = W, alt_idx = alt, M = M)
  # the levels' walk, then the null space of what the levels leave, by blocks
  # of `rows`
  absorbed <- function(summ, outside, known, rows) {
    walk <- .mxl_row_walker(d, summ, 1:5, outside, n_alt)
    lv <- .mxl_levels(function(f, ...) walk(f, rows, ...), 5L, known, seq_len(n_alt))
    R <- NULL
    walk(function(Z, a, b) {
      f <- qr(rbind(R, Z - lv$q[a, , drop = FALSE] + lv$q[b, , drop = FALSE]), LAPACK = TRUE)
      R <<- qr.R(f)[, order(f$pivot), drop = FALSE]
      FALSE
    }, rows)
    list(t = .null_space(R), q = lv$q[seq_len(n_alt), , drop = FALSE])
  }
  for (outside in c(FALSE, TRUE)) {
    summ <- .mxl_within_summary(X, W, alt, M, outside)
    for (fixed in list(1L, c(1L, 4L))) {
      free <- setdiff(seq_len(n_alt), if (outside) fixed[-1L] else fixed)
      # the joint summary: the free constants' indicators as columns
      joint <- .mxl_within_summary(cbind(X, outer(alt, free, "==") + 0), W, alt, M, outside)
      on_z <- .null_space(joint$R)[c(1:3, 3L + length(free) + 1:2), , drop = FALSE]
      ab <- lapply(c(7, 64, 4096), function(rows) {
        absorbed(summ, outside, !seq_len(n_alt) %in% free, rows)
      })
      for (x in ab) {
        # the same combinations, whatever the blocks
        expect_identical(ncol(x$t), ncol(on_z))
        expect_lt(max(abs(on_z - x$t %*% crossprod(x$t, on_z))), 1e-8)
        # and their levels, which the rows have but for a situation's own amount
        z <- cbind(X, W) %*% (x$t / summ$s1 / summ$cn)
        level <- (x$q %*% x$t)[alt, , drop = FALSE]
        if (!outside) {
          z <- z - z[match(id, id), , drop = FALSE]
          level <- level - level[match(id, id), , drop = FALSE]
        }
        expect_lt(max(abs(z - level), 0), 1e-8)
      }
      # with an outside option the income is in the levels; a fixed constant
      # more leaves one combination fewer
      expect_identical(ncol(on_z), 3L - outside - (length(fixed) > 1L))
    }
  }
})

test_that("the chunk loops' paced collection runs from its row threshold", {
  # below `from`, no collection; from it, a minor collection once the work
  # since the last took 20 times the fastest one (1 ms before the first); the
  # loops reach it from 2^22 rows
  expect_null(.gc_pacer(10, from = 100)())
  collect <- .gc_pacer(10, from = 0)
  work <- function(s) {
    t0 <- proc.time()[[3L]]
    while (proc.time()[[3L]] - t0 < s) NULL
  }
  expect_true(is.na(environment(collect)$fixed))
  work(0.03)
  expect_null(collect())
  expect_true(environment(collect)$fixed >= 0)
  expect_null(collect())
})

test_that("groups of alternatives that share no situation get one constant pinned", {
  d <- id_panel(4L, P = 200L, T = 3L, J = 2L, markets = TRUE)
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w", person_col = "person")
  for (max_asc in c(64L, 1L)) {
    res <- id_collect(id_fit(p, identification_control = list(max_asc = max_asc),
                             control = list(maxeval = 200L)))
    w <- id_warnings(res)
    expect_length(w, 1L)
    expect_match(conditionMessage(w[[1L]]),
                 "ASC_4 is not identified, so it is pinned at 0: the alternatives of ASC_3, ASC_4 share no choice situation",
                 fixed = TRUE)
    expect_identical(res$value$pinned, c(ASC_4 = 5L))
    expect_identical(is.null(res$value$identification_control), max_asc == 64L)
  }
  # concentrated constants are solved, not bounded: the fit stops
  expect_error(id_fit(p, concentrate_out_asc = "profile_likelihood"),
               "cannot be pinned: fit without concentrate_out_asc")
})

test_that("a market of its own is settled with its bounds when no column is free", {
  # binary markets (1, 2), (3, 4) and (5, 6), x and the spread fixed: each
  # group's constants have no common level with the reference's, and no
  # free column shares their problem
  mk <- function(G, seed) {
    set.seed(seed)
    N <- 80L * G
    d <- data.frame(id = rep(seq_len(N), each = 2L))
    d$alt <- 2L * ((d$id - 1L) %/% 80L) + rep(1:2, N)
    d$w <- stats::rnorm(nrow(d))
    d$x <- stats::rnorm(nrow(d))
    d$choice <- as.integer(rep(1:2, N) == rep(sample(1:2, N, TRUE), each = 2L))
    d
  }
  fixed <- c(x = 0, L_11 = -3)
  fit <- function(d, upper, ...) {
    run_mxlogit(d, "id", "alt", "choice", "x", "w", S = 20L, lower = fixed,
                upper = c(fixed, upper), ...)
  }
  # both of the second market's constants bounded: a pin of one at 0 would
  # need the other to absorb it, past its bound
  d <- mk(2L, 708L)
  expect_error(suppressMessages(fit(d, c(ASC_3 = 0, ASC_4 = 0))),
               class = "choicer_unidentified_specification",
               "A pin of ASC_4 at 0 could move the fit's maximum: ASC_3 is bounded")
  # one bounded constant in each of two markets: it is pinned at its bound,
  # the other absorbing it, and the fit is the unchecked one
  d <- mk(3L, 709L)
  f <- suppressMessages(suppressWarnings(fit(d, c(ASC_3 = 0, ASC_5 = 0)),
                                         classes = "choicer_unidentified_specification"))
  expect_setequal(names(f$identification$pinned), c("ASC_3", "ASC_5"))
  expect_equal(unname(f$identification$aliases$ASC_3), c(1, 1))
  expect_equal(unname(f$identification$aliases$ASC_5), c(1, 1))
  g <- suppressMessages(suppressWarnings(fit(d, c(ASC_3 = 0, ASC_5 = 0), identification = "none")))
  expect_equal(f$loglik, g$loglik, tolerance = 1e-8)
})

test_that("a group of constants is settled with the columns, whatever their number", {
  # 66 alternatives: 65 and 66 make a market of their own, q marks 65, and
  # both of their constants are at most 0. The group's level and q's column
  # are one problem: both constants are pinned, q absorbing 65's, whatever
  # identification_control's cap (which names a singular information's flat
  # directions only)
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  set.seed(12L)
  N <- 1500L
  rows <- lapply(seq_len(N), function(i) if (i %% 5L == 0L) 65:66 else sort(sample(64L, 4L)))
  d <- data.frame(id = rep(seq_len(N), lengths(rows)), alt = unlist(rows))
  n <- nrow(d)
  d$x <- stats::rnorm(n)
  d$w <- stats::rnorm(n)
  d$q <- as.numeric(d$alt == 65L)
  u <- 0.7 * d$x + 0.6 * d$q - log(-log(stats::runif(n)))
  d$choice <- as.integer(stats::ave(u, d$id, FUN = function(v) seq_along(v) == which.max(v)))
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x", "q"), "w")
  fits <- lapply(c(64L, 65L), function(cap) {
    suppressWarnings(id_fit(p, 10L, upper = c(ASC_65 = 0, ASC_66 = 0), control = list(maxeval = 50L),
                            identification_control = list(max_asc = cap)),
                     classes = "choicer_unidentified_specification")
  })
  expect_setequal(names(fits[[1L]]$identification$pinned), c("ASC_65", "ASC_66"))
  expect_identical(fits[[2L]]$identification, fits[[1L]]$identification)
  expect_identical(fits[[2L]]$loglik, fits[[1L]]$loglik)
  expect_equal(unname(fits[[1L]]$identification$aliases$ASC_65[c("q", "ASC_65")]), c(-1, 1),
               tolerance = 1e-12)
})

test_that("the constants that are free absorb a column, whichever are fixed", {
  # q marks an alternative, or takes one value for each; some constants are
  # fixed. The same columns depend on the free constants, whatever the
  # number of constants (identification_control's cap names a singular
  # information's flat directions only).
  set.seed(6L)
  N <- 150L
  J <- 7L
  M <- 4L
  d <- data.frame(id = rep(seq_len(N), each = M), alt = as.vector(replicate(N, sort(sample(J, M)))))
  d$x <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  d$q3 <- as.numeric(d$alt == 3L)
  d$qj <- c(0.3, 1.2, -0.7, 0.3, 2, -1, 0.5)[d$alt]
  d$choice <- as.integer(seq_len(nrow(d)) %in% ((seq_len(N) - 1L) * M + sample(M, N, TRUE)))
  found <- function(q, fixed) {
    p <- prepare_mxl_data(d, "id", "alt", "choice", c("x", q), "w")
    chk <- id_check(p, fixed = fixed)
    lapply(chk$location, function(x) chk$sp$names[sort(x$support)])
  }
  # q3 is ASC_3's column, free whether ASC_2 is fixed or not
  expect_identical(found("q3", NULL), list(c("q3", "ASC_3")))
  expect_identical(found("q3", c(ASC_2 = 0)), list(c("q3", "ASC_3")))
  expect_length(found("q3", c(ASC_3 = 0.4)), 0L)
  # qj takes the reference's value at alternative 4, so it needs every
  # other constant
  expect_identical(found("qj", NULL), list(c("qj", paste0("ASC_", c(2, 3, 5:7)))))
  expect_identical(found("qj", c(ASC_4 = -1)), list(c("qj", paste0("ASC_", c(2, 3, 5:7)))))
  expect_length(found("qj", c(ASC_5 = 0)), 0L)
  # with two such columns, what one fixed constant leaves to one it
  # leaves to a combination of the two
  expect_identical(found(c("q3", "qj"), c(ASC_3 = 0)),
                   list(c("q3", "qj", paste0("ASC_", c(2, 5:7)))))
  # nor need a column take one value per alternative: log(price / income)
  # has the situation's income too, and two columns can do so between them
  d$lpy <- log(c(2, 3, 5, 4, 1, 6, 2.5))[d$alt] - log(d$id)
  d$x2 <- 2 * d$x + c(0, 1, -1, 0.5, 2, 0.3, 0)[d$alt]
  expect_identical(found("lpy", NULL), list(c("lpy", paste0("ASC_", 2:7))))
  expect_identical(found("x2", NULL), list(c("x", "x2", paste0("ASC_", 2:6))))
  expect_length(found("lpy", c(ASC_5 = 0)), 0L)
  # at the fit, in strict mode
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x", "lpy"), "w")
  for (cap in c(64L, 2L)) {
    expect_error(id_fit(p, identification = "stop", identification_control = list(max_asc = cap)),
                 "lpy is not identified: its column takes one value per alternative (but for what",
                 fixed = TRUE)
  }
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x", "q3"), "w")
  for (cap in c(64L, 2L)) {
    expect_error(id_fit(p, lower = c(ASC_2 = 0), upper = c(ASC_2 = 0), identification = "stop",
                        identification_control = list(max_asc = cap)),
                 "q3 is not identified: its column takes one value per alternative")
  }
})

test_that("the constants absorb a log-normal coefficient's mean", {
  # each situation has an odd alternative and an even one, so its variance is
  # the sum of the two log-normal coefficients': their means would tell the two
  # spreads apart, but the constants absorb them, unless these are fixed
  set.seed(3L)
  N <- 60L
  d <- data.frame(id = rep(seq_len(N), each = 2L))
  d$alt <- 2L * sample(3L, 2L * N, TRUE) - c(1L, 0L)
  d$x <- stats::rnorm(2L * N)
  d$odd <- as.numeric(d$alt %% 2L == 1L)
  d$even <- 1 - d$odd
  d$choice <- c(1L, 0L)
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("odd", "even"))
  consts <- paste0("ASC_", 2:6)
  chk <- id_check(p, rc_dist = c(1L, 1L))
  expect_length(chk$location, 0L)
  expect_identical(chk$sp$names[chk$shape], c("L_11", "L_22", "ASC_2", "ASC_4", "ASC_6"))
  chk <- id_check(p, rc_dist = c(1L, 1L), fixed = stats::setNames(numeric(5L), consts))
  expect_length(chk$shape, 0L)
})

test_that("a spread dependence stops the fit, naming the covariance combination", {
  # two dummies with two alternatives under a diagonal factor: only the
  # spread of their difference is revealed
  d <- id_dummies(5L, 100L, 3L, 2L)
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("dA", "dB"), person_col = "person")
  expect_error(id_fit(p), class = "choicer_unidentified_specification")
  expect_error(id_fit(p), "no decision maker reveals Sigma_11 - Sigma_22", fixed = TRUE)
  expect_error(id_fit(p, identification = "stop"), "leave dB out of `random_var_cols`")
  # a pinned spread identifies it
  res <- id_collect(id_fit(p, lower = c(L_22 = 0), upper = c(L_22 = 0),
                           control = list(maxeval = 200L)))
  expect_length(id_warnings(res), 0L)
  expect_true(is.finite(res$value$se[["L_11"]]))
  # three alternatives' dummies under a full factor: the diagonal factor's
  # spreads are identified, the full one's are not
  d <- id_dummies(11L, 100L, 3L, 3L)
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("dA", "dB", "dC"),
                        person_col = "person", rc_correlation = TRUE)
  expect_error(id_fit(p), "leave dC out of `random_var_cols` (a normalization under a full factor)",
               fixed = TRUE)
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("dA", "dB", "dC"),
                        person_col = "person")
  res <- id_collect(id_fit(p, control = list(maxeval = 50L)))
  expect_length(id_warnings(res), 0L)
})

test_that("random coefficients on nearly collinear columns warn and fit; exact ones stop", {
  # xa = x + age + e z: at e = 2^-28, within situations xa differs from x by
  # more than rounding, and the fit goes on as the unchecked one does (bit
  # for bit, on one thread); at 2^-52, x + age + e z rounds to x + age
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  for (e in 2^-c(28, 52)) {
    d <- id_near(e)
    for (rcc in c(FALSE, TRUE)) {
      fit <- function(...) {
        suppressMessages(run_mxlogit(d, "id", "alt", "choice", "w", c("x", "xa"), S = 20L,
                                     use_asc = FALSE, rc_correlation = rcc, ...))
      }
      if (e > 2^-40) {
        res <- id_collect(fit())
        near <- Filter(function(w) inherits(w, "choicer_near_dependence"), res$warnings)
        expect_length(near, 1L)
        expect_match(conditionMessage(near[[1L]]),
                     "The random coefficients on x, xa are nearly collinear: within every choice situation",
                     fixed = TRUE)
        expect_identical(res$value$loglik, fit(identification = "none")$loglik)
      } else {
        expect_error(fit(), "The random coefficients' covariance is not identified",
                     class = "choicer_unidentified_specification")
      }
    }
  }
})

test_that("a covariance that the units reveal only by a small weight warns and fits", {
  # binary situations whose differences of (w1, w2) are (1, 0), (0, 1) and
  # (1, e): the first two give the variances, the third
  # Sigma_11 + 2 e Sigma_21 + e^2 Sigma_22, so Sigma_21 with a weight of 2e.
  # At e = 2^-26 that is more than rounding can account for; at 2^-60 it is
  # not. The fits are compared bit for bit, on one thread.
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  mk <- function(e) {
    set.seed(5L)
    N <- 300L
    d <- data.frame(id = rep(seq_len(N), each = 2L), alt = rep(1:2, N))
    g <- rep((seq_len(N) - 1L) %% 3L + 1L, each = 2L)
    two <- d$alt == 2L
    d$w1 <- ifelse(two, c(1, 0, 1)[g], 0)
    d$w2 <- ifelse(two, c(0, 1, e)[g], 0)
    d$x <- stats::rnorm(nrow(d))
    d$choice <- as.integer(d$alt == rep(sample(1:2, N, TRUE), each = 2L))
    prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2"), rc_correlation = TRUE)
  }
  p <- mk(2^-26)
  chk <- id_check(p)
  expect_identical(chk$n_spread, 0L)
  expect_lt(chk$weak$size, 1e-7)
  expect_gt(chk$weak$size, 2^-30)
  res <- id_collect(id_fit(p, 10L, control = list(maxeval = 20L)))
  weak <- Filter(function(w) inherits(w, "choicer_near_dependence"), res$warnings)
  expect_length(weak, 1L)
  expect_match(conditionMessage(weak[[1L]]), fixed = TRUE, paste0(
    "The choice situations reveal Sigma_21 (Sigma_<i><j> numbers the columns of W: 1 = w1, 2 = w2) ",
    "only through forms of their differences of W that weigh it by "))
  g <- id_fit(p, 10L, control = list(maxeval = 20L), identification = "none")
  expect_identical(res$value$loglik, g$loglik)
  # what rounding can account for reveals nothing: a weight 2e of 2^-39
  # still warns, one of 2^-47 is the fit's rounding
  chk <- id_check(mk(2^-40))
  expect_identical(chk$n_spread, 0L)
  expect_false(is.null(chk$weak))
  for (e in c(2^-48, 2^-60)) {
    chk <- id_check(mk(e))
    expect_identical(chk$n_spread, 1L)
    expect_null(chk$weak)
  }
})

test_that("a covariance revealed by a small weight is judged on every unit, whatever their order", {
  # 66 binary situations whose differences of (w1, w2) are (1, 0), (0, 1)
  # and (1, 2^-26), and 240 that are (1, 1), which reveal Sigma_21 by a
  # weight of 2: whether these come first or last, the check reads them,
  # and finds nothing weak (it once stopped at full rank, after the first
  # 64 units); without them, Sigma_21 is weak
  e <- 2^-26
  mk <- function(types) {
    set.seed(5L)
    N <- length(types)
    d <- data.frame(id = rep(seq_len(N), each = 2L), alt = rep(1:2, N))
    g <- rep(types, each = 2L)
    two <- d$alt == 2L
    d$w1 <- ifelse(two, c(1, 0, 1, 1)[g], 0)
    d$w2 <- ifelse(two, c(0, 1, e, 1)[g], 0)
    d$x <- stats::rnorm(nrow(d))
    d$choice <- as.integer(d$alt == rep(sample(1:2, N, TRUE), each = 2L))
    prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2"), rc_correlation = TRUE)
  }
  abc <- rep(1:3, 22L)
  for (types in list(c(abc, rep(4L, 240L)), c(rep(4L, 240L), abc))) {
    chk <- id_check(mk(types))
    expect_identical(chk$n_spread, 0L)
    expect_null(chk$weak)
  }
  chk <- id_check(mk(rep(1:3, 100L)))
  expect_identical(chk$n_spread, 0L)
  expect_false(is.null(chk$weak))
})

test_that("the spread stop writes the flat direction in the columns' own units", {
  # Half the situations vary along (w1, c w1), half along w1 alone: they
  # reveal Sigma_11 and 2 c Sigma_21 + c^2 Sigma_22, so the likelihood is
  # flat along (Sigma_21, Sigma_22) = (c, -2), whatever the columns' norms
  sim <- function(c) {
    set.seed(7L)
    N <- 600L
    J <- 3L
    d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
    d$x <- stats::rnorm(nrow(d))
    d$w1 <- stats::rnorm(nrow(d))
    u <- rep(stats::rnorm(N), each = J)
    d$w2 <- ifelse(rep(seq_len(N) <= N / 2, each = J), c * d$w1 + u, u)
    d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
    prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2"), rc_correlation = TRUE)
  }
  expect_error(id_fit(sim(1)), "no choice situation reveals 0.5 Sigma_21 - Sigma_22 (",
               fixed = TRUE)
  expect_error(id_fit(sim(10)), "no choice situation reveals Sigma_21 - 0.2 Sigma_22 (",
               fixed = TRUE)
  expect_error(id_fit(sim(1000)), "no choice situation reveals Sigma_21 - 0.002 Sigma_22 (",
               fixed = TRUE)
  # two significant digits, unpadded: a coefficient that shows as 1 is left
  # out, also where it is not within 1e-3 of 1
  expect_identical(.ident_sigma_text(c(1, 0, -0.998), c(0, 0)), "Sigma_11 - Sigma_22")
  expect_identical(.ident_sigma_text(c(1, 0, -0.5), c(0, 0)), "Sigma_11 - 0.5 Sigma_22")
})

test_that("the pins of the Cholesky factor count at their values, one row against another", {
  # w2 = w1 + age varies within situations as w1 does, so the units reveal
  # the variance of c1 + c2 and its covariance with c3 alone: with L_11 = 2,
  # the pins of L_21 and L_22 decide what they leave free. A divisor for each
  # row of the factor would change the sum.
  set.seed(7L)
  N <- 60L
  d <- data.frame(id = rep(seq_len(N), each = 3L), alt = rep(1:3, N), person = rep(1:20, each = 9L))
  d$x <- stats::rnorm(nrow(d))
  d$w1 <- stats::rnorm(nrow(d))
  d$w2 <- d$w1 + rep(stats::runif(N, 1, 5), each = 3L)
  d$w3 <- stats::rnorm(nrow(d))
  d$choice <- as.integer(d$alt == rep(sample(3L, N, TRUE), each = 3L))
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2", "w3"),
                        person_col = "person", rc_correlation = TRUE)
  flat <- function(...) id_check(p, use_asc = FALSE, fixed = c(...))$n_spread
  # with the first two coefficients fixed, Cov(c1 + c2, c3) is one equation
  # for L_31 and L_32, and with L_32 = 0 it gives L_31: c1 + c2 = e1 + 0.5 e2
  expect_identical(flat(L_11 = log(2), L_21 = -1, L_22 = log(0.5)), 1L)
  expect_identical(flat(L_11 = log(2), L_21 = -1, L_22 = log(0.5), L_32 = 0), 0L)
  # with L_21 = -2, c1 + c2 has nothing of e1, the only one that c3 shares
  expect_identical(flat(L_11 = log(2), L_21 = -1, L_32 = 0), 0L)
  expect_identical(flat(L_11 = log(2), L_21 = -2, L_32 = 0), 1L)
  expect_identical(flat(L_11 = 0, L_21 = -1, L_22 = log(2), L_32 = 0), 1L)
  # the same pins in other units of the columns, at their effects on utility
  d[c("w1", "w2")] <- d[c("w1", "w2")] * 1000
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2", "w3"),
                        person_col = "person", rc_correlation = TRUE)
  expect_identical(flat(L_11 = log(2 / 1000), L_21 = -1 / 1000, L_32 = 0), 0L)
  expect_identical(flat(L_11 = log(2 / 1000), L_21 = -2 / 1000, L_32 = 0), 1L)
})

test_that("a spread pinned at a negligible value leaves the entries below it nothing to say", {
  # with the first coefficient's spread switched off by a pin of its logarithm
  # at -20, w2's variance is L_21^2 + exp(2 L_22), one equation for the two
  d <- id_b1(5L)
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("w", "price"), rc_correlation = TRUE)
  off <- c(L_11 = -20)
  e <- tryCatch(id_fit(p, lower = off, upper = off), error = identity)
  expect_s3_class(e, "choicer_unidentified_specification")
  expect_match(conditionMessage(e), fixed = TRUE, paste0(
    "With L_11 pinned at -20, the random coefficient on w has a negligible spread of its own, ",
    "so the likelihood does not tell L_21, L_22 apart"))
  expect_match(conditionMessage(e), fixed = TRUE,
               "Fix: leave w out of `random_var_cols` (a column of `covariate_cols` keeps its mean effect); or use a diagonal factor (rc_correlation = FALSE); or pin L_21 at 0")
  # each of the three does
  expect_identical(id_check(p, fixed = c(off, L_21 = 0))$n_spread, 0L)
  # a spread that is small and not negligible has a covariance to reveal
  expect_identical(id_check(p, fixed = c(L_11 = -5))$n_spread, 0L)
  p$rc_correlation <- FALSE
  expect_identical(id_check(p, fixed = off)$n_spread, 0L)
})

test_that("the fixes that the stop names identify the model", {
  # two dummies of a binary choice have one spread between them: a diagonal
  # factor's two are too many, as one pin of the full factor's three is
  fixes <- function(d, w) {
    p <- prepare_mxl_data(d, "id", "alt", "choice", "x", w, person_col = "person", rc_correlation = TRUE)
    chk <- id_check(p)
    expect_gt(chk$n_spread, 0L)
    f <- chk$fixes
    if (length(f$leave)) {
      q <- p
      q$W <- p$W[, -f$leave, drop = FALSE]
      expect_identical(id_check(q)$n_spread, 0L)
    }
    diagonal <- p
    diagonal$rc_correlation <- FALSE
    expect_identical(isTRUE(f$diagonal), id_check(diagonal)$n_spread == 0L)
    expect_length(f$pins, chk$n_spread)
    expect_identical(id_check(p, fixed = stats::setNames(numeric(length(f$pins)), chk$sp$names[f$pins]))$n_spread,
                     0L)
    tryCatch(id_fit(p), error = conditionMessage)
  }
  two <- fixes(id_dummies(5L, 60L, 3L, 2L), c("dA", "dB"))
  expect_match(two, "Fix: leave dB out of `random_var_cols` (a normalization under a full factor); or pin L_21 at 0 and L_22 at a value you choose",
               fixed = TRUE)
  d <- id_dummies(5L, 60L, 3L, 3L)
  three <- fixes(d, c("dA", "dB", "dC"))
  expect_match(three, "or use a diagonal factor (rc_correlation = FALSE); or pin L_", fixed = TRUE)
})

test_that("a correlation that no situation of a cross-section reveals stops; a panel's passes", {
  sim <- function(panel) {
    set.seed(101L)
    P <- 300L
    T <- 4L
    J <- 3L
    N <- P * T
    d <- data.frame(person = rep(seq_len(P), each = T * J),
                    id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
    kind <- rep(rep(1:2, length.out = T), P)[d$id]
    d$x <- stats::rnorm(nrow(d))
    d$w1 <- ifelse(kind == 1L, stats::rnorm(nrow(d)), stats::rnorm(N)[d$id])
    d$w2 <- ifelse(kind == 2L, stats::rnorm(nrow(d)), stats::rnorm(N)[d$id])
    u <- matrix(d$x - log(-log(stats::runif(nrow(d)))), J)
    d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
    prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2"),
                     person_col = if (panel) "person", rc_correlation = TRUE)
  }
  p <- sim(FALSE)
  expect_error(id_fit(p), "no choice situation reveals Sigma_21 (Sigma_<i><j> numbers the columns of W: 1 = w1, 2 = w2)",
               fixed = TRUE)
  res <- id_collect(id_fit(p, lower = c(L_21 = 0), upper = c(L_21 = 0),
                           control = list(maxeval = 100L)))
  expect_length(id_warnings(res), 0L)
  res <- id_collect(id_fit(sim(TRUE), control = list(maxeval = 50L)))
  expect_length(id_warnings(res), 0L)
  expect_null(res$value$pinned)
})

test_that("what a log-normal coefficient's shape determines passes with a message", {
  set.seed(55L)
  P <- 200L
  T <- 4L
  J <- 2L
  N <- P * T
  d <- data.frame(person = rep(seq_len(P), each = T * J),
                  id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$dA <- as.numeric(d$alt == 1L)
  d$dB <- as.numeric(d$alt == 2L)
  u <- matrix(d$x - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("dA", "dB"), person_col = "person")
  res <- id_collect(id_fit(p, rc_dist = c(1L, 1L), control = list(maxeval = 30L),
                           loud = TRUE))
  expect_length(id_warnings(res), 0L)
  expect_true(any(grepl("do not determine L_11, L_22, ASC_2: they rest on the log-normal distribution's shape",
                        res$messages, fixed = TRUE)))
  expect_identical(res$value$identification$undetermined, c("L_11", "L_22", "ASC_2"))
  expect_null(res$value$pinned)
})

test_that("a covariance that no unit involves stops, whatever the distributions", {
  # A cross-section: w1 varies within odd situations only, w2 within even
  # ones, w3 within all. No situation involves w1's and w2's coefficients
  # together, so the likelihood is flat in their covariance, also when w3's
  # coefficient is log-normal and the Cholesky factor's rows couple them
  # through it.
  set.seed(101L)
  N <- 1200L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  kind <- rep(1:2, length.out = N)[d$id]
  d$x <- stats::rnorm(nrow(d))
  d$w1 <- ifelse(kind == 1L, stats::rnorm(nrow(d)), stats::rnorm(N)[d$id])
  d$w2 <- ifelse(kind == 2L, stats::rnorm(nrow(d)), stats::rnorm(N)[d$id])
  d$w3 <- stats::runif(nrow(d), 0.5, 1.5)
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2", "w3"), rc_correlation = TRUE)
  for (rd in list(c(0L, 0L, 0L), c(0L, 0L, 1L))) {
    expect_error(id_fit(p, rc_dist = rd), "no choice situation reveals Sigma_21 (", fixed = TRUE)
  }
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("w3", "w1", "w2"), rc_correlation = TRUE)
  expect_error(id_fit(p, rc_dist = c(1L, 0L, 0L)), "no choice situation reveals Sigma_32 (",
               fixed = TRUE)
})

test_that("what is flat and what rests on a log-normal's shape do not depend on W's order", {
  # A cross-section where odd situations vary w1 and even ones w2, and w3 in
  # all as the one that varies: w3 = z + age. w1's coefficient is log-normal.
  # No situation involves w1's and w2's coefficients together, so their
  # covariance is flat; so is a combination of w2's and w3's, normal and
  # collinear where w2 varies. W's order changes the two moments' null space's
  # basis, whose vectors can each mix the flat directions with one that rests
  # on the log-normal's shape.
  set.seed(3L)
  N <- 120L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  z <- stats::rnorm(nrow(d))
  d$x <- stats::rnorm(nrow(d))
  d$w1 <- ifelse(d$id %% 2 == 1, z, 0)
  d$w2 <- ifelse(d$id %% 2 == 0, z, 0)
  d$w3 <- z + rep(stats::rnorm(N), each = J)
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  w <- c("w1", "w2", "w3")
  for (o in list(1:3, c(1L, 3L, 2L), c(2L, 1L, 3L), c(2L, 3L, 1L), c(3L, 1L, 2L), 3:1)) {
    p <- prepare_mxl_data(d, "id", "alt", "choice", "x", w[o], rc_correlation = TRUE)
    expect_error(id_fit(p, rc_dist = as.integer(w[o] == "w1"), identification = "stop"),
                 class = "choicer_unidentified_specification")
    chk <- id_check(p, as.integer(w[o] == "w1"))
    expect_identical(chk$n_spread, 2L)
    # Sigma_12 is in the span, whatever the order
    k <- sort(match(1:2, o))
    e <- replace(numeric(6), k[2L] * (k[2L] - 1L) / 2 + k[1L], 1)
    expect_lt(max(abs(stats::lm.fit(chk$spread, e)$residuals)), 1e-10)
  }
  # normal coefficients on w1 and w2 = 2 w1 + age, with a log-normal one on
  # w3: the situations reveal one covariance of w3's with the two, that of
  # D(c1 + 2 c2), whichever entries of L are pinned
  d$w1 <- z
  d$w2 <- 2 * z + d$id
  d$w3 <- stats::rnorm(nrow(d))
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", w, rc_correlation = TRUE)
  expect_identical(id_check(p, c(0L, 0L, 1L), fixed = c(L_21 = 0, L_22 = 0))$n_spread, 1L)
  expect_identical(id_check(p, c(0L, 0L, 1L), fixed = c(L_21 = 0, L_22 = 0, L_32 = 0))$n_spread, 0L)
})

test_that("a direction that is nearly flat at one generic point alone is not counted", {
  # alternative 2's utility has c1 + c2 + 2 c3 + 3 c4, alternative 3's c5, c3
  # and c4 log-normal: the units' laws have ten entries of Sigma, or sums of
  # them, for the ten free entries of L, whose pins leave one direction flat.
  # At the first point that the check tries, a second one is flat to 2.5e-7.
  set.seed(1L)
  d <- data.frame(id = rep(1:8, each = 4L), alt = rep(1:4, 8L))
  d$x <- stats::rnorm(nrow(d))
  d$w <- as.numeric(d$alt == 2L)
  d$choice <- as.integer(d$alt == rep(rep(1:4, 2L), each = 4L))
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w", rc_correlation = TRUE,
                        include_outside_option = TRUE)
  p$W <- cbind(w1 = d$w, w2 = d$w, w3 = 2 * d$w, w4 = 3 * d$w, w5 = as.numeric(d$alt == 3L))
  pins <- c(L_31 = 0, L_54 = 0.5, L_22 = -1, L_44 = 0, L_32 = log(0.5))
  chk <- id_check(p, rc_dist = c(0L, 0L, 1L, 1L, 0L), use_asc = FALSE, fixed = pins)
  expect_identical(chk$n_spread, 1L)
  expect_identical(dim(chk$flat), c(10L, 1L))
})

test_that("the check counts what every unit's own differences leave undetermined", {
  # A brute-force count on small random designs: the location's null space
  # from all the units' rows, and the spread's from each unit's D_n Sigma_nn
  # D_n', D_n Sigma_nl and, for the log-normal coefficients that the unit
  # involves, Sigma_ll, at a random Cholesky factor
  count <- function(p, rc_dist, use_asc, fixed) {
    K <- ncol(p$W)
    codes <- seq_len(nrow(p$alt_mapping) - p$include_outside_option)
    if (!p$include_outside_option) codes <- codes[-1L]
    A <- cbind(p$X, p$W, if (use_asc) outer(p$alt_idx, codes, "==") + 0)
    sit <- rep(seq_along(p$M), p$M)
    if (!p$include_outside_option) A <- A - A[match(sit, sit), , drop = FALSE]
    unit <- if (is.null(p$Ti)) sit else rep(seq_along(p$Ti), p$Ti)[sit]
    ij <- if (p$rc_correlation) which(upper.tri(diag(K), TRUE), arr.ind = TRUE)[, 2:1, drop = FALSE] else cbind(seq_len(K), seq_len(K))
    L <- matrix(0, K, K)
    L[ij] <- ifelse(ij[, 1L] == ij[, 2L], 1, 0.3) * stats::runif(nrow(ij), 0.7, 1.3)
    nm <- paste0("L_", ij[, 1L], ij[, 2L])
    L[ij[nm %in% names(fixed), , drop = FALSE]] <- fixed[nm[nm %in% names(fixed)]]
    free <- which(!nm %in% names(fixed))
    D <- A[, ncol(p$X) + seq_len(K), drop = FALSE]
    D <- D / rep(pmax(sqrt(colSums(D^2)), 1e-300), each = nrow(D))
    ln <- rc_dist == 1L
    J <- do.call(rbind, lapply(split(seq_along(unit), unit), function(r) {
      Dn <- D[r, !ln, drop = FALSE]
      on <- which(ln & colSums(abs(D[r, , drop = FALSE])) > 0)
      out <- vapply(free, function(k) {
        dL <- matrix(0, K, K)
        dL[ij[k, 1L], ij[k, 2L]] <- 1
        S <- dL %*% t(L) + L %*% t(dL)
        c(Dn %*% S[!ln, !ln] %*% t(Dn), Dn %*% S[!ln, on], S[on, on])
      }, numeric(length(r)^2 + length(r) * length(on) + length(on)^2))
      matrix(out, ncol = length(free))
    }))
    nullity <- function(M) {
      len <- sqrt(colSums(M^2))
      ncol(M) - sum(svd(M / rep(pmax(len, 1e-300), each = nrow(M)), 0L, 0L)$d > 1e-7)
    }
    c(location = nullity(A), spread = nullity(J))
  }
  n <- 0
  for (seed in 1:60) {
    set.seed(seed)
    outside <- seed %% 3L == 0L
    panel <- seed %% 2L == 0L
    J <- sample(2:4, 1L)
    N <- 12L
    d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
    d$person <- ceiling(d$id / 2)
    kind <- d[[if (panel) "person" else "id"]] %% 2 == 0
    V <- list()
    for (k in seq_len(5L)) {
      v <- if (k > 1L) V[[sample(k - 1L, 1L)]] else stats::rnorm(nrow(d))
      V[[k]] <- switch(sample(5L, 1L), stats::rnorm(nrow(d)), as.numeric(d$alt == sample(J, 1L)),
                       ifelse(kind, v, 0), 2 * v + stats::rnorm(N)[d$id],
                       v + stats::rnorm(J)[d$alt])
    }
    M <- matrix(unlist(V), nrow(d), dimnames = list(NULL, c("x1", "x2", "w1", "w2", "w3")))
    K <- sample(2:3, 1L)
    # an input_data built by hand, so that no column is dropped
    d$y <- stats::rnorm(nrow(d))
    d$choice <- as.integer(d$alt == 1L)
    p <- prepare_mxl_data(d, "id", "alt", "choice", "y", "y", person_col = if (panel) "person",
                          include_outside_option = outside, rc_correlation = seed %% 5L > 1L)
    p$X <- M[, 1:2]
    p$W <- M[, 2L + seq_len(K), drop = FALSE]
    if (outside && any(colSums(M != 0) == 0)) next
    rc_dist <- if (seed %% 4L > 1L) sample(0:1, K, TRUE) else integer(K)
    fixed <- if (seed %% 7L > 3L) c(L_22 = 0)
    chk <- id_check(p, rc_dist, TRUE, fixed = fixed)
    want <- count(p, rc_dist, TRUE, if (length(fixed)) c(L_22 = 1))
    expect_identical(c(location = length(chk$location), spread = chk$n_spread),
                     c(location = as.integer(want[[1L]]), spread = as.integer(want[[2L]])),
                     info = paste("seed", seed))
    n <- n + any(want > 0)
  }
  expect_gt(n, 30)
})

test_that("a lone column of zeros stops with an outside option, and is pinned without one", {
  d <- id_panel(21L, P = 100L, T = 3L, J = 4L)
  d$z <- 0
  o <- d
  o$choice[o$alt == 4L] <- 0L
  o <- o[o$alt != 4L, ]
  p <- id_collect(prepare_mxl_data(o, "id", "alt", "choice", "z", "w", person_col = "person",
                                   include_outside_option = TRUE))$value
  expect_error(id_fit(p), "z is zero in every row: it enters no utility, so z is not identified. Leave it out.",
               fixed = TRUE)
  p <- id_collect(prepare_mxl_data(o, "id", "alt", "choice", "x", "z", person_col = "person",
                                   include_outside_option = TRUE))$value
  expect_error(id_fit(p), "so L_11 is not identified", fixed = TRUE)
  # whatever the coefficient's distribution
  expect_error(id_fit(p, rc_dist = 1L), "z is zero in every row: it enters no utility, so L_11",
               fixed = TRUE)
  # an input_data built by hand: a column that varies within no situation,
  # without an outside option, cancels from every difference
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w", person_col = "person")
  p$X <- cbind(p$X, z = 0)
  res <- id_collect(id_fit(p, control = list(maxeval = 100L)))
  expect_match(conditionMessage(id_warnings(res)[[1L]]),
               "z is not identified, so it is pinned at 0: its column takes one value within every choice situation")
  expect_identical(res$value$pinned, c(z = 2L))
})

test_that("the check leaves the random-number stream alone and validates its control", {
  d <- id_b1()
  p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("x", "xa"), "w"))$value
  set.seed(9L)
  before <- .Random.seed
  chk <- id_check(p)
  expect_identical(.Random.seed, before)
  expect_identical(vapply(chk$location, `[[`, 1L, "pivot"), 2L)
  expect_identical(.identification_control(NULL), list(max_asc = 64L))
  expect_identical(.identification_control(list(max_asc = 3)), list(max_asc = 3L))
  expect_identical(.identification_control(list(max_asc = NULL)), list(max_asc = 64L))
  expect_error(.identification_control(list(max_ac = 3)), "Unknown `identification_control` setting")
  expect_error(.identification_control(3), "must be a list")
  expect_error(.identification_control(list(3)), "named list")
  for (bad in list(-1, 1.5, NA, Inf, "a", c(1, 2))) {
    expect_error(.identification_control(list(max_asc = bad)), "whole number >= 0")
  }
  expect_error(id_fit(p, identification = "maybe"), "should be one of")
})

test_that("a column in tiny units keeps its log-normal coefficient's mean", {
  set.seed(1L)
  N <- 150L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  z <- stats::rnorm(nrow(d))
  u <- matrix(d$x + 2 * z - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  fits <- lapply(c(1, 1e-12), function(s) {
    d$w <- s * z
    p <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w")
    res <- id_collect(id_fit(p, rc_dist = 1L, rc_mean = TRUE, use_asc = FALSE,
                             lower = c(L_11 = -20), upper = c(L_11 = -20),
                             theta_init = c(1, 0.5 - log(s), -20)))
    expect_length(id_warnings(res), 0L)
    expect_identical(res$value$pinned, c(L_11 = 3L))
    res$value
  })
  # the same fit: at so small a spread, w's coefficient is exp(Mu_w) + 1
  expect_equal(fits[[2L]]$loglik, fits[[1L]]$loglik, tolerance = 1e-8)
  effect <- vapply(fits, function(f) exp(coef(f)[["Mu_w"]]) + 1, 0)
  expect_equal(effect[2L] * 1e-12, effect[1L], tolerance = 1e-4)
})

test_that("the verdict does not depend on the columns' units", {
  set.seed(22L)
  N <- 200L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$z <- stats::rnorm(nrow(d))
  d$xz <- d$x + d$z + rep(stats::rnorm(N), each = J)
  d$choice <- as.integer(d$alt == rep(sample(J, N, TRUE), each = J))
  for (s in c(1, 1e-12, 1e12, 1e-160, 1e160)) {
    d$w <- s * d$z
    p <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w")
    # identified: a log-normal coefficient with its spread fixed, whose mean
    # moves the location by its column, and a normal one
    chk <- id_check(p, 1L, TRUE, use_asc = FALSE, fixed = c(L_11 = 0))
    expect_length(chk$location, 0L)
    chk <- id_check(p, 1L, TRUE, use_asc = FALSE)
    expect_length(chk$location, 0L)
    expect_identical(chk$n_spread, 0L)
    expect_length(chk$shape, 0L)
    # not identified: xz varies within situations as x + z does. The
    # direction's moves are in the columns' own units.
    p <- prepare_mxl_data(d, "id", "alt", "choice", c("x", "xz"), "w")
    chk <- id_check(p, 0L, TRUE, use_asc = FALSE)
    expect_length(chk$location, 1L)
    expect_identical(chk$location[[1L]]$support, 1:3)
    expect_equal(chk$location[[1L]]$v * c(1, 1, s), c(-1, 1, -1) * chk$location[[1L]]$v[2L],
                 tolerance = 1e-8)
    # nor the spreads of w and of a column that varies as it does
    p <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w")
    p$W <- cbind(p$W, w2 = 3 * d$w + s * d$id)
    expect_identical(id_check(p, use_asc = FALSE)$n_spread, 1L)
  }
})

# The log-likelihood at theta of a model without constants, given its draws
id_loglik <- function(p, theta, eta) {
  -mxl_loglik_gradient_parallel(
    theta = theta, X = p$X, W = p$W, alt_idx = p$alt_idx, choice_idx = p$choice_idx,
    M = p$M, weights = p$weights, eta_draws = eta, rc_dist = rep(0L, ncol(p$W)),
    rc_correlation = isTRUE(p$rc_correlation), use_asc = FALSE,
    include_outside_option = p$include_outside_option, Ti = p$Ti)$objective
}

test_that("along a location direction every draw's likelihood is flat, along a spread's the integral", {
  # two coefficients that no situation involves together: their correlation
  # enters no situation's likelihood. It enters the simulated one: the same
  # draws give w2's coefficient other values.
  set.seed(10L)
  N <- 150L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  kind <- rep(1:2, length.out = N)[d$id]
  d$x <- stats::rnorm(nrow(d))
  d$xa <- d$x + rep(stats::runif(N, 20, 60), each = J)
  d$w1 <- ifelse(kind == 1L, stats::rnorm(nrow(d)), 0)
  d$w2 <- ifelse(kind == 2L, stats::rnorm(nrow(d)), 0)
  u <- matrix(d$x - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("x", "xa"), c("w1", "w2"),
                                   rc_correlation = TRUE))$value
  expect_error(id_fit(p), "no choice situation reveals Sigma_21 (Sigma_<i><j> numbers", fixed = TRUE)
  expect_error(id_fit(p), "along it the likelihood is flat, but for that rounding and simulation error",
               fixed = TRUE)
  theta <- function(b, rho) c(b, 0, rho, log(1 - rho^2) / 2)  # both variances 1
  moves <- vapply(c(5L, 2000L), function(S) {
    eta <- get_halton_normals(S, N, 2L)
    l0 <- id_loglik(p, theta(c(1, 0), 0), eta)
    c(location = abs(id_loglik(p, theta(c(0.3, 0.7), 0), eta) - l0),
      spread = abs(id_loglik(p, theta(c(1, 0), 0.7), eta) - l0))
  }, numeric(2))
  expect_lt(max(moves["location", ]), 1e-8)
  expect_gt(moves["spread", 1L], 0.05)
  expect_lt(moves["spread", 2L], moves["spread", 1L] / 20)
})

test_that("a pass is about the utility differences' law, not the choice probabilities", {
  # binary situations with no location effect: the random utility difference
  # is symmetric around 0, so each choice has probability one half at any
  # spread. The spread moves the difference's variance, and passes.
  d <- id_b1(10L, N = 100L, J = 2L)
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w")
  chk <- id_check(p, use_asc = FALSE, fixed = c(x = 0))
  expect_length(chk$location, 0L)
  expect_identical(chk$n_spread, 0L)
  eta <- get_halton_normals(20L, 100L, 1L)
  both <- array(0, c(1L, 40L, 100L))  # antithetic: exactly symmetric
  both[, 1:20, ] <- eta
  both[, 21:40, ] <- -eta
  for (l in c(-2, 0, 1)) expect_equal(id_loglik(p, c(0, l), both), 100 * log(0.5), tolerance = 1e-12)
})

test_that("the walk stops once the units read identify what the pooled design allows", {
  set.seed(202L)
  N <- 3000L
  d <- data.frame(id = seq_len(N), alt = sample(1:2, N, TRUE))
  d$x <- stats::rnorm(N)
  d$dA <- as.numeric(d$alt == 1L)
  d$dB <- as.numeric(d$alt == 2L)
  d$choice <- stats::rbinom(N, 1L, 0.5)
  prep <- function(d) {
    prepare_mxl_data(d, "id", "alt", "choice", "x", c("dA", "dB"),
                     rc_correlation = TRUE, include_outside_option = TRUE)
  }
  p <- prep(d)
  # every situation reveals one dummy's spread: Sigma_21 never, read to the end
  chk <- id_check(p)
  expect_identical(chk$units_read, N)
  expect_identical(chk$n_spread, 1L)
  expect_equal(chk$spread, cbind(c(0, 1, 0)), tolerance = 1e-12)
  # pinned, the model is identified by the first situation of each kind, in
  # the first block of 64
  chk <- id_check(p, fixed = c(L_21 = 0))
  expect_identical(chk$n_spread, 0L)
  expect_identical(chk$units_read, 64L)
  # one late situation offering both reveals it
  p2 <- prep(rbind(d, data.frame(id = N + 1L, alt = 1:2, x = 0, dA = c(1, 0), dB = c(0, 1),
                                 choice = c(1L, 0L))))
  chk <- id_check(p2)
  expect_identical(chk$n_spread, 0L)
  expect_identical(chk$units_read, N + 1L)
})

test_that("a wide diagonal model costs the check what its parameters do", {
  # 64 random coefficients: their covariance has 2080 entries and a diagonal
  # factor 64. The most the pooled design can reveal used to be computed over
  # all pairs of columns, 0.5 GB here.
  set.seed(11L)
  K <- 64L
  J <- 4L
  N <- 40L
  p <- list(X = matrix(stats::rnorm(N * J), dimnames = list(NULL, "x")),
            W = matrix(stats::rnorm(N * J * K), ncol = K, dimnames = list(NULL, paste0("w", 1:K))),
            alt_idx = rep(seq_len(J), N), M = rep(J, N), N = N, Ti = NULL, weights = rep(1, N),
            include_outside_option = FALSE, rc_correlation = FALSE,
            alt_mapping = data.table::data.table(alt_int = seq_len(J), alt = seq_len(J)))
  base <- sum(gc(reset = TRUE)[, 2L])
  chk <- id_check(p)
  g <- gc()
  expect_lt(sum(g[, ncol(g)]) - base, 60)
  expect_length(chk$location, 0L)
  expect_identical(chk$n_spread, 0L)
  # two situations reveal six variances between them
  short <- p
  short$X <- p$X[1:8, , drop = FALSE]
  short$W <- p$W[1:8, ]
  short$alt_idx <- p$alt_idx[1:8]
  short$M <- p$M[1:2]
  short$N <- 2L
  short$weights <- c(1, 1)
  chk <- id_check(short, use_asc = FALSE)
  expect_identical(chk$n_spread, K - 12L)
  # 52 pins would identify it, too many to advise one by one
  expect_length(chk$fixes$pins, 0L)
  expect_match(.ident_spread_text(chk, "choice situation"), fixed = TRUE,
               "Fix: leave w7, w8, w9, w10, w11 and 53 more out of `random_var_cols`.")
})

test_that("a wide full factor's forms count beyond rounding, on cross-sections and panels", {
  # Random columns reveal every entry of Sigma: the cross-section's 600 forms
  # over 528 entries have a smallest singular value of 0.009 of their
  # largest, and each decision maker's 30 rows have rank 24, so that one
  # alone reveals Sigma. The forms' errors used to compound, column by column
  # of the pooled basis and vector by vector of a decision maker's own, and
  # the check stopped these fits over 43 and 29 flat directions
  mk <- function(K, P, T) {
    set.seed(3L)
    J <- 4L
    N <- P * T
    list(X = matrix(stats::rnorm(N * J), dimnames = list(NULL, "x")),
         W = matrix(stats::rnorm(N * J * K), ncol = K, dimnames = list(NULL, paste0("w", 1:K))),
         alt_idx = rep(seq_len(J), N), M = rep(J, N), N = N, Ti = if (T > 1L) rep(T, P),
         weights = rep(1, N), include_outside_option = FALSE, rc_correlation = TRUE,
         alt_mapping = data.table::data.table(alt_int = seq_len(J), alt = seq_len(J)))
  }
  for (p in list(mk(32L, 100L, 1L), mk(24L, 30L, 10L))) {
    chk <- id_check(p)
    expect_length(chk$location, 0L)
    expect_identical(chk$n_spread, 0L)
  }
})

test_that("the triangle's rows turn with the basis's vectors", {
  # r1 is x2 but for 1e-8 along x4, within its error of 1e-6; r2 and r3 are
  # exact and span x2 and x3, so a third direction, toward x4, is r1's
  # rounding alone. Made orthogonal to the basis again, a vector turns its
  # sign where its first coordinate is zero (x1 is in no row). Read in three
  # calls, r2's vector turned but its row of the triangle did not: r3,
  # 1.2 r1 - r2 but for rounding, was read as r2 alone, its residual's error
  # lost r1's, and the third direction went in
  rows <- rbind(c(0, 1, 0, 1e-8), c(0, 0.6, 0.8, 0), c(0, 0.6, -0.8, 0))
  err <- c(1e-6, 1e-14, 1e-14)
  for (calls in list(list(1L, 2L, 3L), list(1L, 2:3), list(1:3))) {
    B <- matrix(0, 4L, 0L)
    st <- .forms_state(B)
    for (i in calls) B <- .grow_forms(B, rows[i, , drop = FALSE], err[i], st)
    expect_identical(ncol(B), 2L)
  }
})

test_that("a flat entry of Sigma stays flat where the basis's vectors turn", {
  # w2 and w4 vary together only by rounding: in the first 64 situations w4
  # moves by k ulps of 1e6 (the check allows some 245). These reveal
  # Sigma_22; the next 612, nearly parallel to them, Sigma_22 with a little
  # of Sigma_23 and Sigma_33 either way; the last 500 every entry but
  # Sigma_42. Until w1 varies, the basis's vectors have a zero first
  # coordinate and turn when made orthogonal again: with the triangle's rows
  # unturned, one ulp went in as Sigma_42's direction, and the fit ran
  mk <- function(k) {
    set.seed(11L)
    along <- function(a, z) c(0, cos(a), sin(a), 0) * z
    W <- c(
      lapply(1:64, function(i) {
        rbind(c(0, 0, 0, 1e6), c(0, stats::rnorm(1), 0, 1e6 + sample(c(-1, 1), 1) * k * 2^-33))
      }),
      lapply(1:512, function(i) rbind(numeric(4), along(0.005, stats::rnorm(1)))),
      lapply(1:100, function(i) rbind(numeric(4), along(-0.005, stats::rnorm(1)))),
      lapply(1:100, function(i) {
        rbind(numeric(4), along(1, stats::rnorm(1)), along(1, stats::rnorm(1)))
      }),
      lapply(1:400, function(i) {
        pr <- list(c(1, 2), c(1, 3), c(1, 4), c(3, 4))[[(i - 1) %% 4 + 1]]
        r1 <- r2 <- r3 <- numeric(4)
        r1[pr[1]] <- stats::rnorm(1)
        r2[pr[2]] <- stats::rnorm(1)
        r3[pr] <- stats::rnorm(2)
        rbind(numeric(4), r1, r2, r3)
      }))
    M <- vapply(W, nrow, 0L)
    W <- do.call(rbind, W)
    colnames(W) <- paste0("w", 1:4)
    list(X = matrix(stats::rnorm(nrow(W)), dimnames = list(NULL, "x")), W = W,
         alt_idx = sequence(M), M = M, N = length(M), Ti = NULL, weights = rep(1, length(M)),
         include_outside_option = FALSE, rc_correlation = TRUE,
         alt_mapping = data.table::data.table(alt_int = 1:4, alt = 1:4))
  }
  for (k in 0:2) expect_identical(id_check(mk(k))$n_spread, 1L)
})

test_that("the triangle's columns are held to their errors together", {
  # two rows, each 0.79 of its error from one exact row: alone, each would
  # be a column with an error of 0.9, but the exact rows can have rank 1,
  # and the errors' squares would sum to 1.62
  e <- 1e-6
  B <- matrix(0, 3L, 0L)
  st <- .forms_state(B)
  B <- .grow_forms(B, rbind(c(1, 0, 0), c(0, 1, 0)) * e / 0.9, c(e, e), st)
  expect_identical(ncol(B), 1L)
  expect_lt(sum(st$err^2), 1)
})

test_that("the pooled bound counts what the triangle's bounds lose, and only that", {
  # 400 unit rows in 40 dimensions, each within 0.05 of its exact value: the
  # triangle's bounds reach 1 before 40 columns, where the rows over their
  # errors have a smallest singular value well above the root of the sum of
  # their errors' squares
  set.seed(3L)
  rows <- matrix(stats::rnorm(400 * 40), 400)
  rows <- rows / sqrt(rowSums(rows^2))
  run <- function(rows) {
    B <- matrix(0, 40L, 0L)
    st <- .forms_state(B)
    for (i in split(seq_len(400), rep(1:20, each = 20))) {
      B <- .grow_forms(B, rows[i, , drop = FALSE], rep(0.05, 20), st, 40 - ncol(B))
    }
    B <- .forms_pool_end(B, st, 40)
    list(B = B, st = st)
  }
  a <- run(rows)
  k <- ncol(a$st$R)
  expect_true(is.finite(a$st$pool$at))
  expect_lt(k, 40L)
  expect_identical(ncol(a$B), 40L)
  expect_true(all(is.na(a$st$err[-seq_len(k)])))
  # the last coordinate within the rows' errors: the exact rows can all lie
  # in the first 39 dimensions, and neither bound counts a 40th. Each column
  # that the triangle put in is within its error of the exact rows' span,
  # so of those 39 dimensions, and the flat direction is mostly the 40th
  rows[, 40] <- 0.045 * sign(stats::rnorm(400))
  b <- run(rows)
  k <- ncol(b$st$R)
  expect_identical(ncol(b$B), 39L)
  expect_true(all(abs(b$B[40, seq_len(k)]) <= b$st$err[seq_len(k)]))
  expect_gt(abs(.complement(b$B)[40, 1]), 0.5)
})

test_that("the pooled bound counts the exact columns that the basis starts with", {
  # two exact columns, then 400 rows in the other 38 dimensions, each within
  # 0.05 of its exact value: the triangle's bounds stop it short, and the
  # pooled bound, its sums started with the two columns, counts all 40; with
  # the rows alone it would count 38
  set.seed(3L)
  rows <- cbind(0, 0, matrix(stats::rnorm(400 * 38), 400))
  rows <- rows / sqrt(rowSums(rows^2))
  B <- diag(40L)[, 1:2]
  st <- .forms_state(B)
  for (i in split(seq_len(400), rep(1:20, each = 20))) {
    B <- .grow_forms(B, rows[i, , drop = FALSE], rep(0.05, 20), st, 40 - ncol(B))
  }
  B <- .forms_pool_end(B, st, 40)
  expect_true(is.finite(st$pool$at))
  expect_lt(ncol(st$R), 38L)
  expect_identical(ncol(B), 40L)
  expect_identical(B[, 1:2], diag(40L)[, 1:2])
})

test_that("the pooled sums leave out the forms within their error of zero", {
  B <- matrix(0, 3L, 0L)
  st <- .forms_state(B)
  R <- cbind(c(1, 0, 0), c(0, 1e-9, 0))
  .forms_pool_add(st, R, sqrt(colSums(R^2)), c(1e-12, 1e-6))
  pl <- st$pool
  expect_identical(pl$m, 1)
  expect_identical(pl$rows, 1L)
  expect_equal(pl$G[1L, 1L], pl$cap^2)
  expect_identical(sum(pl$G != 0), 1L)
})

test_that("the pooled sums are added in place, on the lower triangle alone", {
  set.seed(4L)
  for (p in c(1L, 5L, 127L, 128L, 129L, 300L)) for (n in c(1L, 7L)) {
    Y <- matrix(stats::rnorm(p * n), p)
    G <- matrix(stats::rnorm(p * p), p)
    # a copy: `G0 <- G` would share G's memory, and change with it
    G0 <- G + 0
    .ident_add_outer(G, Y)
    lo <- lower.tri(G, diag = TRUE)
    expect_equal(G[lo], (G0 + tcrossprod(Y))[lo], tolerance = 1e-13)
    expect_identical(G[!lo], G0[!lo])
  }
  G <- matrix(as.numeric(1:9), 3L)
  .ident_fill_upper(G)
  expect_identical(G, matrix(c(1, 2, 3, 2, 5, 6, 3, 6, 9), 3L))
  # anything but a double matrix would be converted, and the copy changed
  expect_error(.ident_add_outer(matrix(0L, 2L, 2L), matrix(1, 2L, 1L)), "double matrix")
  expect_error(.ident_fill_upper(matrix(0L, 2L, 2L)), "double matrix")
  expect_error(.ident_add_outer(matrix(0, 2L, 2L), matrix(1, 3L, 1L)), "non-conformable")
})

test_that("wide panels whose columns sit far above their spread keep every direction", {
  # half of 32 columns 1e9 above a spread of 1: in each person's 20 rows the
  # forms' rounding bounds are loose, and the triangle alone left 31 of
  # Sigma's directions flat; the forms together determine them all
  set.seed(2L)
  K <- 32L
  N <- 200L
  W <- matrix(stats::rnorm(N * 3L * K), ncol = K, dimnames = list(NULL, paste0("w", 1:K)))
  W[, 1:16] <- W[, 1:16] + 1e9
  p <- list(X = matrix(stats::rnorm(N * 3L), dimnames = list(NULL, "x")), W = W,
            alt_idx = rep(1:3, N), M = rep(3L, N), N = N, Ti = rep(10L, 20L),
            weights = rep(1, N), include_outside_option = FALSE, rc_correlation = TRUE,
            alt_mapping = data.table::data.table(alt_int = 1:3, alt = 1:3))
  chk <- id_check(p)
  expect_identical(chk$n_spread, 0L)
  expect_null(chk$weak)
})

test_that("thin cross-sections whose columns sit far above their spread keep every direction", {
  # half of 40 columns 1e8 above a spread of 1, a situation of three
  # alternatives a person: the 900 forms barely outnumber Sigma's 820
  # entries. Summed only from where the triangle first held a row back,
  # they left 25 of its directions flat; summed from the first form, they
  # determine them all, the least by some 24 times the rounding's bound
  set.seed(1L)
  K <- 40L
  N <- 300L
  W <- matrix(stats::rnorm(N * 3L * K), ncol = K, dimnames = list(NULL, paste0("w", 1:K)))
  W[, 1:20] <- W[, 1:20] + 1e8
  p <- list(X = matrix(stats::rnorm(N * 3L), dimnames = list(NULL, "x")), W = W,
            alt_idx = rep(1:3, N), M = rep(3L, N), N = N, Ti = rep(1L, N),
            weights = rep(1, N), include_outside_option = FALSE, rc_correlation = TRUE,
            alt_mapping = data.table::data.table(alt_int = 1:3, alt = 1:3))
  chk <- id_check(p)
  expect_identical(chk$n_spread, 0L)
  expect_null(chk$weak)
})

test_that("what the units' laws take from Sigma is read entry by entry", {
  # a normal coefficient and two log-normal ones that every unit involves:
  # the log-normal ones' entries, and each one's covariance with the normal
  # one, picked from Sigma's changes, never a matrix over all its entries
  set.seed(4L)
  N <- 40L
  W <- matrix(stats::rnorm(N * 3L * 3L), ncol = 3L)
  law <- .mxl_lognormal_rows(W, rep(3L, N), NULL, FALSE, rep(1, 3), rep(1, 3),
                             c(FALSE, TRUE, TRUE))
  rows <- law(diag(6L))
  expect_identical(rows[1:3, ], diag(6L)[c(3L, 5L, 6L), ])
  expect_identical(abs(rows[4:5, ]), diag(6L)[c(2L, 4L), ])
  moved <- matrix(stats::rnorm(12L), 6L)
  expect_equal(law(moved), rows %*% moved, tolerance = 1e-15)
})

test_that("a start moves along a direction whose units are beyond the doubles' range", {
  # tiny = 2^-520 x and big = 2^520 (x + age): a coefficient of 2^-520 on big
  # is one of 2^520 on tiny, whose ratio, 2^1040, no double holds
  set.seed(14L)
  N <- 400L
  J <- 3L
  n <- N * J
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- sample(-2:2, n, TRUE) + 0
  d$age <- rep(sample(1:5, N, TRUE), each = J) + 0
  d$w <- stats::rnorm(n)
  u <- d$x - log(-log(stats::runif(n)))
  d$choice <- as.integer(d$alt == rep(max.col(t(matrix(u, J)), "first"), each = J))
  d$tiny <- 2^-520 * d$x
  d$big <- 2^520 * (d$x + d$age)
  for (cols in list(c("tiny", "big"), c("big", "tiny"))) {
    fit <- function(...) {
      suppressMessages(suppressWarnings(run_mxlogit(
        d, "id", "alt", "choice", cols, "w", S = 20L, use_asc = FALSE,
        lower = c(L_11 = -2), upper = c(L_11 = -2), control = list(maxeval = 1L),
        theta_init = c(unname(c(tiny = 0, big = 2^-520)[cols]), -2), ...)))
    }
    f <- fit()
    expect_identical(names(f$identification$pinned), cols[2L])
    expect_identical(coef(f)[[cols[2L]]], 0)
    expect_equal(f$loglik, fit(identification = "none")$loglik, tolerance = 1e-12)
  }
})

test_that("a start, or the point of an optimizer without bounds, moves to the pins", {
  d <- id_b1(3L)
  p <- prepare_mxl_data(d, "id", "alt", "choice", c("x", "xa"), "w")
  cls <- "choicer_unidentified_specification"
  fit <- function(...) suppressWarnings(id_fit(p, ..., se_method = "bhhh"), classes = cls)
  free <- fit(identification = "none", use_asc = FALSE, theta_init = c(1, 1, 0))
  start <- stats::setNames(c(0.7, 0.9, -0.2), names(coef(free)))
  at <- function(theta, ...) fit(use_asc = FALSE, theta_init = theta, control = list(maxeval = 1L), ...)
  # the start's log-likelihood is the one it had: x takes xa's effect
  expect_equal(at(start)$loglik, at(start, identification = "none")$loglik, tolerance = 1e-10)
  expect_equal(coef(at(start)), c(x = 1.6, xa = 0, L_11 = -0.2), tolerance = 1e-12)
  # an optimizer that ignores the bounds returns a point on the flat line
  loose <- function(theta_init, eval_f, lower, upper, control, ...) {
    o <- stats::optim(theta_init + 0.3, function(t) eval_f(t)$objective,
                      function(t) eval_f(t)$gradient, method = "BFGS")
    list(par = o$par, value = o$value, convergence = o$convergence, message = "BFGS")
  }
  f <- fit(optimizer = loose)
  g <- fit(control = list(maxeval = 300L))
  expect_identical(coef(f)[["xa"]], 0)
  expect_equal(f$loglik, g$loglik, tolerance = 1e-7)
  expect_equal(coef(f), coef(g), tolerance = 1e-3)
  # a log-normal coefficient's mean moves as its shift exp(mu) does, on
  # effects in units of 2^unit
  theta <- c(x = 0.4, Mu_x = 0.3, L_11 = 0)
  unit <- c(x = 0L, Mu_x = 0L)
  scaled <- list(unit = unit, aliases = list(x = c(x = 1, Mu_x = -1)))
  to <- .mxl_to_pins(theta, scaled, names(theta), 2L)
  expect_equal(to, c(x = 0, Mu_x = log(exp(0.3) + 0.4), L_11 = 0), tolerance = 1e-14)
  scaled <- list(unit = unit, aliases = list(Mu_x = c(x = -1, Mu_x = 1)))
  to <- .mxl_to_pins(theta, scaled, names(theta), 2L)
  expect_equal(to, c(x = 0.4 + exp(0.3) - 1, Mu_x = 0, L_11 = 0), tolerance = 1e-14)
  # a shift cannot go below zero: it stays, and only the pin moves
  expect_equal(.mxl_to_pins(c(x = -3, Mu_x = 0.3), list(unit = unit, aliases = list(x = c(x = 1, Mu_x = -1))),
                            c("x", "Mu_x"), 2L),
               c(x = 0, Mu_x = 0.3), tolerance = 1e-14)
  expect_identical(.mxl_to_pins(to, scaled, names(theta), 2L), to)
  # units beyond the doubles' range: a coefficient of 2^-520 on 2^520 (x +
  # age) is one of 2^520 on 2^-520 x, whose natural ratio 2^1040 overflows
  scaled <- list(unit = c(tiny = -519L, big = 526L), aliases = list(big = c(tiny = -2^-5, big = 1)))
  to <- .mxl_to_pins(c(tiny = 0, big = 2^-520), scaled, c("tiny", "big"), integer())
  expect_identical(to, c(tiny = 2^520, big = 0))
})

# --- pins in the variance ---------------------------------------------------------

test_that("every variance of a pinned fit is the model's without the pinned parameter", {
  d <- id_b1(7L, N = 400L)
  p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("x", "xa", "price"), "w",
                                   cluster_col = "cl"))$value
  p0 <- prepare_mxl_data(d, "id", "alt", "choice", c("x", "price"), "w", cluster_col = "cl")
  cases <- list(list(se_method = "bhhh", polish = "newton"),
                list(se_method = "sandwich", polish = "newton"),
                list(se_method = "cluster", polish = "newton"),
                list(concentrate_out_asc = "blp"))
  for (args in cases) {
    f <- suppressWarnings(do.call(id_fit, c(list(p, rc_mean = TRUE), args)),
                          classes = "choicer_unidentified_specification")
    f0 <- do.call(id_fit, c(list(p0, rc_mean = TRUE), args))
    sh <- names(coef(f0))
    expect_identical(f$pinned, c(xa = 2L))
    expect_equal(coef(f)[sh], coef(f0)[sh], tolerance = 1e-7)
    expect_equal(f$se[sh], f0$se[sh], tolerance = 1e-6)
    expect_true(is.na(f$se[["xa"]]))
    expect_true(all(is.na(f$vcov[2L, ])) && all(is.na(f$vcov[, 2L])))
  }
  # post hoc, from a fit that keeps its data
  f <- suppressWarnings(id_fit(p, rc_mean = TRUE, polish = "newton"),
                        classes = "choicer_unidentified_specification")
  f0 <- id_fit(p0, rc_mean = TRUE, polish = "newton")
  sh <- names(coef(f0))
  for (type in c("bhhh", "robust", "cluster", "hessian")) {
    V <- vcov(f, type = type)
    expect_equal(V[sh, sh], vcov(f0, type = type), tolerance = 1e-6)
    expect_true(all(is.na(V["xa", ])))
  }
  # summary() marks the pin
  s <- summary(f)
  expect_identical(s$coefficients$Signif[2L], "pinned")
  expect_identical(s$pinned$check, "xa")
  expect_output(print(s), "Not identified, so pinned at 0 (see the fit's warning): xa", fixed = TRUE)
})

test_that("what depends on the pin of a flat direction is not reported as an estimate", {
  # price and pa = price + age enter only through the sum of their
  # coefficients: the later column is pinned and the other takes the sum, so
  # neither is a price coefficient, whichever comes first
  d <- id_b1(7L)
  d$pa <- d$price + d$age
  fits <- lapply(list(c("x", "price", "pa"), c("x", "pa", "price")), function(cols) {
    p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", cols, "w"))$value
    f <- suppressWarnings(id_fit(p, rc_mean = TRUE, control = list(maxeval = 300L)),
                          classes = "choicer_unidentified_specification")
    expect_identical(names(f$pinned), cols[3L])
    expect_equal(f$identification$aliases, stats::setNames(list(stats::setNames(c(-1, 1), cols[2:3])), cols[3L]),
                 tolerance = 1e-8)
    for (price in c("price", "pa")) {
      other <- setdiff(c("price", "pa"), price)
      msg <- paste0(price, " is identified only jointly with ", other)
      expect_error(wtp(f, price), msg, fixed = TRUE)
      expect_error(consumer_surplus(f, price), msg, fixed = TRUE)
      expect_warning(elasticities(f, price), msg, class = "choicer_unidentified_specification",
                     fixed = TRUE)
    }
    f
  })
  # in x's units the other columns' values are defined, and these two's are not
  w <- wtp(fits[[1L]], "x")
  w0 <- wtp(id_fit(prepare_mxl_data(d, "id", "alt", "choice", c("x", "price"), "w"),
                   rc_mean = TRUE, control = list(maxeval = 300L)), "x")
  expect_true(all(is.na(w[c("price", "pa"), c("Estimate", "Std_Error", "CI_lower", "CI_upper")])))
  expect_identical(attr(w, "unidentified_rows"), c("price", "pa"))
  expect_output(print(w), "Note: not identified on its own (see fit$identification$aliases): price, pa",
                fixed = TRUE)
  rows <- setdiff(rownames(w), c("price", "pa"))
  expect_equal(w[rows, "Estimate"], w0[rows, "Estimate"], tolerance = 1e-4)
  expect_equal(w[rows, "Std_Error"], w0[rows, "Std_Error"], tolerance = 1e-4)
  expect_null(attr(w0, "unidentified_rows"))
  # a fixed coefficient cancels from the diversion ratios, the pinned one's too
  for (v in c("pa", "price")) {
    expect_equal(diversion_ratios(fits[[1L]], v), diversion_ratios(fits[[1L]], "x"), tolerance = 1e-12)
  }
  # the caller's own pin of one is a restriction that identifies the other
  p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("x", "price", "pa"), "w"))$value
  f <- id_fit(p, rc_mean = TRUE, lower = c(pa = 0), upper = c(pa = 0), control = list(maxeval = 300L))
  expect_true(is.finite(wtp(f, "price")["x", "Std_Error"]))
})

test_that("diversion ratios with respect to the one fixed coefficient, pinned, are the model's", {
  # q takes one value per alternative and is the only covariate: pinned at 0,
  # its effect is in the constants, and no other coefficient stands in for it
  d <- id_panel(21L, P = 60L, T = 2L, J = 3L)
  p <- prepare_mxl_data(d, "id", "alt", "choice", "q", "w", person_col = "person")
  f <- suppressWarnings(id_fit(p, polish = "newton"), classes = "choicer_unidentified_specification")
  expect_identical(f$pinned, c(q = 1L))
  # their limit as q's coefficient goes to 0, said so
  expect_message(dr <- diversion_ratios(f, "q"),
                 "q is pinned at 0 by the identification check: these diversion ratios are their limit",
                 fixed = TRUE)
  expect_true(all(colSums(dr) > 0.999999 & colSums(dr) < 1.000001))
  # the same utilities with part of the constants back in q
  g <- f
  g$coefficients[c("q", "ASC_2", "ASC_3")] <- coef(f)[c("q", "ASC_2", "ASC_3")] +
    0.4 * f$identification$aliases$q[c("q", "ASC_2", "ASC_3")]
  g$identification <- NULL
  expect_equal(diversion_ratios(g, "q"), dr, tolerance = 1e-10)
  # the price of such a column is in the constants, and blp() says they hold it
  expect_error(wtp(f, "q"), "Its effect is in the constants: a projection of them on the column recovers it",
               fixed = TRUE)
  shares <- predict(f, type = "shares")
  expect_message(blp(f, shares), "The constants include the effect of q, which the fit pinned at 0",
                 fixed = TRUE)
  # the caller's own zero leaves x without effect: its ratios are 0 / 0, as
  # are those of a coefficient estimated at exactly 0
  f <- id_fit(prepare_mxl_data(d, "id", "alt", "choice", c("x", "w"), "w", person_col = "person"),
              lower = c(x = 0), upper = c(x = 0))
  expect_warning(dr <- diversion_ratios(f, "x"),
                 "x's coefficient is 0, where its bounds fix it: a change in x moves no shares",
                 fixed = TRUE, class = "choicer_undefined_ratios")
  expect_identical(unname(is.nan(dr)), row(dr) != col(dr))
  expect_identical(unname(diag(dr)), numeric(3L))
  g <- f
  g$pinned <- g$pinned[0L]
  expect_warning(diversion_ratios(g, "x"), "x's coefficient is 0: a change in x moves no shares",
                 fixed = TRUE, class = "choicer_undefined_ratios")
  expect_no_message(blp(f, predict(f, type = "shares")))
  # a random coefficient's ratios depend on its mean
  d$wa <- d$w + d$id
  p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("x", "wa"), "w",
                                   person_col = "person"))$value
  f <- suppressWarnings(id_fit(p, rc_mean = TRUE, control = list(maxeval = 100L)),
                        classes = "choicer_unidentified_specification")
  expect_identical(f$pinned, c(Mu_w = 3L))
  expect_warning(diversion_ratios(f, "w", is_random_coef = TRUE),
                 "Mu_w is identified only jointly with wa", fixed = TRUE,
                 class = "choicer_unidentified_specification")
})

test_that("predictions on data that break a pinned dependence warn", {
  cls <- "choicer_unidentified_specification"
  pinned <- function(...) suppressWarnings(id_fit(...), classes = cls)
  # xa = x + age: the pin of xa changes nothing while the two columns move
  # together, or by one amount in each situation
  d <- id_b1()
  f <- pinned(prepare_mxl_data(d, "id", "alt", "choice", c("x", "xa"), "w"))
  expect_identical(names(f$pinned), "xa")
  expect_no_warning(same <- predict(f, type = "shares", newdata = d))
  expect_equal(same, predict(f, type = "shares"), tolerance = 1e-12)
  up <- transform(d, x = x + (alt == 2L), xa = xa + (alt == 2L))
  expect_no_warning(predict(f, type = "shares", newdata = up))
  expect_no_warning(predict(f, newdata = transform(d, x = x + age)))
  alone <- transform(d, x = x + (alt == 2L))
  expect_warning(predict(f, type = "shares", newdata = alone), class = cls,
                 "`newdata` breaks the dependence for which the fit pinned xa at 0", fixed = TRUE)
  expect_warning(logsum(f, newdata = alone), class = cls)
  # the warning says how far, each row against its situation's row with the
  # smallest terms, on the two rows' terms: by a step of 1e-6 for
  # alternative 2, a finite difference breaks it by 1e-6 over the two rows'
  # |x| + |x + age|; stored with six digits, the estimation data break it by
  # more, so that no cutoff above rounding tells them apart
  brk <- function(newdata) {
    msg <- grep("breaks the dependence", capture_warnings(predict(f, newdata = newdata)),
                value = TRUE)
    expect_length(msg, 1L)
    expect_match(msg, "of the values that it combines in two rows of a choice situation",
                 fixed = TRUE)
    as.numeric(sub(".* by up to (\\S+) of the values .*", "\\1", msg))
  }
  pair <- function(h) {
    m <- abs(d$x + h * (d$alt == 2L)) + abs(d$xa)
    vapply(split(seq_along(m), d$id), function(i) {
      ref <- i[which.min(m[i])]
      two <- i[d$alt[i] == 2L]
      h / ((if (two != ref) m[two] else min(m[setdiff(i, ref)])) + m[ref])
    }, 0)
  }
  # (to two digits)
  expect_equal(brk(alone), max(pair(1)), tolerance = 0.06)
  step <- brk(transform(d, x = x + 1e-6 * (alt == 2L)))
  expect_equal(step, max(pair(1e-6)), tolerance = 0.06)
  expect_gt(brk(transform(d, x = signif(x, 6), xa = signif(xa, 6))), step)
  # one situation's values, however large, measure only its own break
  huge <- transform(alone, x = x + 1e15 * (id == 1L), xa = xa + 1e15 * (id == 1L))
  expect_equal(brk(huge), max(pair(1)[-1L]), tolerance = 0.06)
  # nor does one alternative's: with alternative 3 2^40 below the others in
  # both columns, the break between 1 and 2 is still read on their own
  # values (against the row with the smallest terms, a pair's break is at
  # least half its own; the message has two digits)
  low <- transform(alone, x = x - 2^40 * (alt == 3L), xa = xa - 2^40 * (alt == 3L))
  m <- abs(d$x + (d$alt == 2L)) + abs(d$xa)
  one_two <- tapply(seq_along(m), d$id, function(i) {
    1 / (m[i[d$alt[i] == 1L]] + m[i[d$alt[i] == 2L]])
  })
  expect_gte(brk(low), 0.45 * max(one_two))
  # a row whose values are the rounding of others breaks it on its own
  # values, whichever alternative comes first: x is 1e-17 beside 2 and 0,
  # and xa = (x + 1) - 1 is 0 there, a break of all of their values
  for (ord in list(1:3, c(2L, 1L, 3L))) {
    nd <- data.frame(id = 1L, alt = 1:3, x = c(1e-17, 2, 0)[ord], w = 0)
    expect_equal(brk(transform(nd, xa = (x + 1) - 1)), 1)
  }
  # what the warning says: an equal fit of the estimation data predicts otherwise
  g <- f
  g$coefficients[c("x", "xa")] <- coef(f)[c("x", "xa")] + 0.5 * f$identification$aliases$xa[c("x", "xa")]
  g$identification <- NULL
  expect_equal(predict(g, type = "shares"), same, tolerance = 1e-10)
  expect_gt(max(abs(predict(g, type = "shares", newdata = alone) -
                      suppressWarnings(predict(f, type = "shares", newdata = alone)))), 0.01)

  # q takes one value per alternative: its effect is in the constants, so a
  # new value for one alternative predicts no change
  d$q <- c(0.2, 1, -0.5)[d$alt]
  f <- pinned(prepare_mxl_data(d, "id", "alt", "choice", c("x", "q"), "w"))
  expect_identical(names(f$pinned), "q")
  expect_no_warning(predict(f, newdata = d[d$alt != 2L | d$id %% 2L == 0L, ]))
  expect_no_warning(predict(f, newdata = transform(d, q = q + 1)))
  expect_warning(same <- predict(f, type = "shares", newdata = transform(d, q = q + (alt == 2L))),
                 class = cls)
  expect_equal(same, predict(f, type = "shares"), tolerance = 1e-12)
  # against an outside option (chosen in a fifth of the situations), one more
  # unit for all the alternatives counts
  d$choice[d$id %% 5L == 0L] <- 0L
  f <- pinned(prepare_mxl_data(d, "id", "alt", "choice", c("x", "q"), "w",
                               include_outside_option = TRUE, outside_opt_label = 0L))
  expect_identical(names(f$pinned), "q")
  expect_no_warning(predict(f, newdata = d))
  expect_warning(predict(f, newdata = transform(d, q = q + 1)), class = cls)

  # a choice set across two groups of alternatives that never met: their
  # constants have no common level
  d <- id_b1(N = 200L, J = 2L)
  d$alt <- d$alt + 2L * (d$id %% 2L)
  f <- pinned(prepare_mxl_data(d, "id", "alt", "choice", "x", "w"))
  expect_identical(names(f$pinned), "ASC_4")
  expect_no_warning(predict(f, newdata = d))
  expect_warning(predict(f, newdata = data.frame(id = 1L, alt = 1:4, x = 0, w = 0)), class = cls,
                 "pinned ASC_4 at 0")
})

test_that("the newdata checks read blocks and keep summaries alone", {
  # 64 binary markets of their own: 63 aliases of constants. The pass's
  # summaries are the same in blocks of a few situations as in one, and it
  # keeps nothing as long as the data
  set.seed(77L)
  G <- 64L
  N <- 8L * G
  d <- data.frame(id = rep(seq_len(N), each = 2L))
  d$alt <- 2L * ((d$id - 1L) %% G) + rep(1:2, N)
  d$x <- stats::rnorm(nrow(d))
  d$w <- stats::rnorm(nrow(d))
  # each market's situations choose either alternative in turn
  pick <- (seq_len(N) - 1L) %/% G %% 2L + 1L
  d$choice <- as.integer(rep(1:2, N) == rep(pick, each = 2L))
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w")
  f <- suppressWarnings(id_fit(p, 5L, control = list(maxeval = 5L)),
                        classes = "choicer_unidentified_specification")
  expect_length(f$identification$aliases, G - 1L)
  nd <- prepare_newdata(f, d)
  wts <- seq_len(N) / N
  one <- .alias_pass(f, nd, weights = wts, base = f$data, base_weights = rep(1, N))
  few <- .alias_pass(f, nd, weights = wts, base = f$data, base_weights = rep(1, N), block = 6)
  expect_equal(few, one, tolerance = 1e-12)
  expect_length(one, G - 1L)
  expect_lt(max(lengths(unlist(one, recursive = FALSE))), 5L)
  expect_no_warning(predict(f, type = "shares", newdata = d))
})

test_that("a welfare change from data that move a pinned dependence's level warns", {
  # xa = x + age, xa pinned: along the alias every situation's utilities
  # move together, by the situation's age, which the choices do not see; a
  # welfare change between data with the same ages is determined, one with
  # other ages is not
  cls <- "choicer_unidentified_specification"
  d <- id_b1()
  f <- suppressWarnings(id_fit(prepare_mxl_data(d, "id", "alt", "choice", c("price", "x", "xa"), "w")),
                        classes = cls)
  expect_identical(names(f$pinned), "xa")
  expect_no_warning(logsum(f, newdata = d))
  expect_no_warning(consumer_surplus(f, "price", newdata = transform(d, price = price + (alt == 2L))))
  up <- transform(d, xa = xa + 1)
  expect_warning(consumer_surplus(f, "price", newdata = up), class = cls,
                 "`newdata` changes, from the estimation data's, the amount that the dependence for which the fit pinned xa at 0",
                 fixed = TRUE)
  expect_warning(l1 <- logsum(f, newdata = up), class = cls,
                 "so the change in logsum from the estimation data depends on the pin", fixed = TRUE)
  # what the warning says: an equal fit of the estimation data changes otherwise
  g <- f
  g$coefficients[c("x", "xa")] <- coef(f)[c("x", "xa")] + 0.5 * f$identification$aliases$xa[c("x", "xa")]
  g$identification <- NULL
  expect_equal(predict(g, type = "shares"), predict(f, type = "shares"), tolerance = 1e-10)
  expect_gt(abs(mean(logsum(g, newdata = up) - logsum(g)) - mean(l1 - logsum(f))), 0.1)
  # nothing to compare with: other situations, or no data kept
  expect_warning(logsum(f, newdata = d[d$id <= 100L, ]), class = cls,
                 "`newdata` has another number of choice situations than the estimation data",
                 fixed = TRUE)
  # where the new data's levels are all 0, the estimation data's still give
  # the change a level
  flat <- transform(d[d$id <= 100L, ], xa = x)
  expect_warning(logsum(f, newdata = flat), class = cls,
                 "`newdata` has another number of choice situations than the estimation data",
                 fixed = TRUE)
  h <- f
  h[["data"]] <- NULL
  expect_warning(logsum(h, newdata = d), class = cls, "the fit keeps no data (keep_data = FALSE)",
                 fixed = TRUE)
  # the estimation data with weights of their own: each situation's level is
  # the same, but their weighted mean is not, and nor is the mean consumer
  # surplus's change, which an equal fit gives otherwise
  age <- d$age[!duplicated(d$id)]
  wts <- ifelse(age > stats::median(age), 10, 1)
  expect_no_warning(consumer_surplus(f, "price", newdata = d, weights = rep(2, length(age))))
  expect_warning(cs <- consumer_surplus(f, "price", newdata = d, weights = wts), class = cls,
                 "so the change in the mean consumer surplus (mean_cs) from the estimation data depends on the pin",
                 fixed = TRUE)
  change <- function(fit) consumer_surplus(fit, "price", newdata = d, weights = wts)$mean_cs -
    consumer_surplus(fit, "price")$mean_cs
  expect_gt(abs(suppressWarnings(change(f)) - change(g)), 0.01)
})

test_that("one alternative far below the others hides no counterfactual that depends on the pin", {
  # xa = x + age, pinned. A counterfactual that puts alternative 3's x and
  # xa 2^40 below the others' and adds 2 to alternative 2's xa breaks the
  # dependence between 1 and 2 on their own values, which alternative 3's,
  # every situation's largest, hid. Kept, the dependence moves each
  # situation's level by its age, read on its own row: weights that follow
  # age move the levels' weighted mean
  cls <- "choicer_unidentified_specification"
  d <- id_b1()
  f <- suppressWarnings(id_fit(prepare_mxl_data(d, "id", "alt", "choice", c("price", "x", "xa"), "w")),
                        classes = cls)
  expect_identical(names(f$pinned), "xa")
  cf <- d
  cf$x[cf$alt == 3L] <- -2^40
  cf$xa <- cf$x + cf$age + 2 * (cf$alt == 2L)
  expect_warning(predict(f, type = "shares", newdata = cf), class = cls,
                 "`newdata` breaks the dependence for which the fit pinned xa at 0", fixed = TRUE)
  expect_warning(consumer_surplus(f, "price", newdata = cf), class = cls,
                 "`newdata` breaks the dependence for which the fit pinned xa at 0", fixed = TRUE)
  cf$xa <- cf$x + cf$age
  age <- d$age[!duplicated(d$id)]
  wts <- ifelse(age > stats::median(age), 10, 1)
  expect_no_warning(consumer_surplus(f, "price", newdata = cf))
  expect_warning(consumer_surplus(f, "price", newdata = cf, weights = wts), class = cls,
                 "so the change in the mean consumer surplus (mean_cs) from the estimation data depends on the pin",
                 fixed = TRUE)
})

test_that("a level common to a pair's rows hides no counterfactual that breaks the pin", {
  # xa = x + age, pinned. A counterfactual that adds 2 to alternative 2's xa
  # breaks the dependence where it also adds 2^40 to every row's xa, as a
  # timestamp in milliseconds would: by 1e-12 of the values that the two
  # rows combine, which a cutoff of 1e-12 of those values passed. The check
  # took the pin where every row kept it within 64 units in the last place
  # of its terms, and the 2^40 alone leaves only its rounding
  cls <- "choicer_unidentified_specification"
  d <- id_b1()
  f <- suppressWarnings(id_fit(prepare_mxl_data(d, "id", "alt", "choice", c("price", "x", "xa"), "w")),
                        classes = cls)
  expect_identical(names(f$pinned), "xa")
  cf <- d
  cf$xa <- cf$x + cf$age + 2^40
  expect_no_warning(predict(f, type = "shares", newdata = cf))
  cf$xa <- cf$xa + 2 * (cf$alt == 2L)
  expect_warning(predict(f, type = "shares", newdata = cf), class = cls,
                 "`newdata` breaks the dependence for which the fit pinned xa at 0", fixed = TRUE)
})

test_that("a pair's break is read on the pair's own values, whatever alternative is the reference", {
  # q takes one value per alternative (1e4, 0.5 and 1), which the constants
  # absorb, and newdata moves the third's by sqrt(eps): a break of about
  # 1e-8 of the values that the pair combines, which moves the shares in
  # proportion to the pin. Measured against the reference's or the first
  # alternative's values, it was rounding
  cls <- "choicer_unidentified_specification"
  set.seed(21)
  N <- 300L
  J <- 3L
  n <- N * J
  d0 <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d0$x <- stats::rnorm(n)
  d0$w <- stats::rnorm(n)
  d0$price <- stats::runif(n, 1, 3)
  u <- matrix(d0$x - d0$price + c(0, 0.5, -0.3)[d0$alt] - log(-log(stats::runif(n))), J)
  d0$choice <- as.integer(d0$alt == rep(apply(u, 2L, which.max), each = J))
  for (code in list(1:3, c(2L, 1L, 3L))) {
    d <- d0
    d$q <- c(1e4, 0.5, 1)[d$alt]
    d$alt <- code[d$alt]
    d <- d[order(d$id, d$alt), ]
    p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("price", "x", "q"), "w"))$value
    f <- suppressWarnings(id_fit(p, S = 15L, lower = c(L_11 = -2), upper = c(L_11 = -2)),
                          classes = cls)
    expect_true("q" %in% names(f$pinned))
    nd <- d
    nd$q[nd$q == 1] <- 1 + sqrt(.Machine$double.eps)
    expect_warning(predict(f, type = "shares", newdata = nd), class = cls,
                   "`newdata` breaks the dependence for which the fit pinned q at 0", fixed = TRUE)
  }
})

test_that("a newdata break is its pairs' largest, not the reference row's alone", {
  # the reference (the smallest magnitudes) and two rows whose moves are 20
  # apart: their pair breaks by 20 / 2.001, more than either does with the
  # reference
  expect_identical(.pair_break(c(0, 10, -10), c(0.001, 1, 1.001), 3L), 20 / 2.001)
  set.seed(3)
  m <- sample(0:5, 200L, TRUE)
  a <- stats::rnorm(sum(m))
  g <- stats::rexp(sum(m))
  rows <- split(seq_along(a), rep(seq_along(m), m))
  brute <- max(vapply(rows, function(r) max(outer(a[r], a[r], "-") / outer(g[r], g[r], "+")), 0))
  expect_identical(.pair_break(a, g, m), brute)
  # a pair with no magnitudes breaks it without bound where its moves differ
  expect_identical(.pair_break(c(1, 2), c(0, 0), 2L), Inf)
  expect_identical(.pair_break(c(1, 1), c(0, 0), 2L), 0)
})

test_that("a dominated alternative hides no weighted or moved counterfactual that depends on the pin", {
  # xa = x + age, pinned, with ages from -2 to 2 and alternative 3's x 2^40
  # below the others': weights that follow age move the levels' weighted
  # mean, and age + 1 everywhere moves the logsums by the pin's
  cls <- "choicer_unidentified_specification"
  d <- id_b1()
  d$age <- rep(sample(-2:2, 300L, TRUE), each = 3L)
  d$xa <- d$x + d$age
  f <- suppressWarnings(id_fit(prepare_mxl_data(d, "id", "alt", "choice", c("price", "x", "xa"), "w")),
                        classes = cls)
  expect_identical(names(f$pinned), "xa")
  cf <- d
  cf$x[cf$alt == 3L] <- -2^40
  cf$xa <- cf$x + cf$age
  age <- d$age[!duplicated(d$id)]
  expect_warning(consumer_surplus(f, "price", newdata = cf, weights = ifelse(age > 0, 10, 1)),
                 class = cls,
                 "so the change in the mean consumer surplus (mean_cs) from the estimation data depends on the pin",
                 fixed = TRUE)
  set.seed(3124)
  N <- 450L
  J <- 3L
  n <- N * J
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- sample(0:3, n, TRUE)
  d$w <- stats::rnorm(n)
  d$price <- stats::rnorm(n)
  d$age <- rep(sample(-2:2, N, TRUE), each = J)
  d$xa <- d$x + d$age
  u <- matrix(1.5 * d$x - d$price - log(-log(stats::runif(n))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  f <- suppressWarnings(id_fit(prepare_mxl_data(d, "id", "alt", "choice", c("price", "x", "xa"), "w"),
                               S = 15L, lower = c(L_11 = -2), upper = c(L_11 = -2), use_asc = FALSE),
                        classes = cls)
  expect_true("xa" %in% names(f$pinned))
  cf <- d
  cf$x[cf$alt == 3L] <- -2^40
  cf$xa <- cf$x + cf$age + 1
  expect_warning(logsum(f, newdata = cf), class = cls,
                 "`newdata` changes, from the estimation data's, the amount that the dependence",
                 fixed = TRUE)
})

test_that("conditional tastes warn where a random coefficient's mean rests on a pin", {
  d <- id_panel(21L, P = 60L, T = 2L, J = 3L)
  d$wa <- d$w + d$id
  f <- suppressWarnings(id_fit(prepare_mxl_data(d, "id", "alt", "choice", c("x", "wa"), "w",
                                                person_col = "person"), rc_mean = TRUE),
                        classes = "choicer_unidentified_specification")
  expect_identical(names(f$pinned), "Mu_w")
  expect_warning(conditional_tastes(f), "so these conditional means are those of one of many",
                 class = "choicer_unidentified_specification")
  # with no mean of its own w's coefficient has nothing to pin
  f <- id_fit(prepare_mxl_data(d, "id", "alt", "choice", c("x", "wa"), "w", person_col = "person"))
  expect_no_warning(conditional_tastes(f))
})

test_that("logLik(), AIC(), BIC() and gof() count the parameters estimated", {
  d <- id_b1()
  p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("x", "xa"), "w"))$value
  p0 <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w")
  f <- suppressWarnings(id_fit(p, polish = "newton"), classes = "choicer_unidentified_specification")
  f0 <- id_fit(p0, polish = "newton")
  expect_length(coef(f), 5L)
  expect_equal(f$n_params, 5)
  expect_equal(attr(logLik(f), "df"), 4)
  expect_identical(attr(logLik(f), "df"), attr(logLik(f0), "df"))
  expect_equal(AIC(f), AIC(f0), tolerance = 1e-10)
  expect_equal(BIC(f), BIC(f0), tolerance = 1e-10)
  expect_equal(gof(f)$mcfadden_r2_adj, gof(f0)$mcfadden_r2_adj, tolerance = 1e-10)
  expect_equal(gof(f)$n_params, 4)
  expect_output(print(f), "Parameters: 4 (and 1 pinned)", fixed = TRUE)
  expect_output(print(summary(f)), "Parameters: 4 (and 1 pinned)", fixed = TRUE)
  expect_output(print(f0), "Parameters: 4 \n", fixed = TRUE)
  # the caller's own pins are not estimated either
  f <- id_fit(p0, lower = c(L_11 = -1), upper = c(L_11 = -1), control = list(maxeval = 100L))
  expect_equal(attr(logLik(f), "df"), 3)
})

test_that("share matching keeps the constants' variance when nothing else is free", {
  # with no covariate effect and no spread, the constants are those of a
  # multinomial logit with constants alone: delta_j = log(n_j / n_1), whose
  # variance is 1 / n_j + 1 / n_1
  d <- id_b1(5L)
  d$cl <- ceiling(d$id / 3)
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", "w", cluster_col = "cl")
  n <- tabulate(d$alt[d$choice == 1L], 3L)
  fix <- c(x = 0, L_11 = -40)
  for (se in c("hessian", "bhhh", "sandwich", "cluster")) {
    f <- id_fit(p, lower = fix, upper = fix, concentrate_out_asc = "blp", se_method = se)
    expect_null(f$variance_error)
    expect_equal(unname(coef(f)[3:4]), log(n[2:3] / n[1L]), tolerance = 1e-8)
    expect_true(all(is.na(f$se[1:2])))
    if (se != "cluster") {
      expect_equal(unname(f$se[3:4]), sqrt(1 / n[2:3] + 1 / n[1L]), tolerance = 1e-6)
      expect_equal(vcov(f)[3L, 4L], 1 / n[1L], tolerance = 1e-6)
    }
    expect_true(all(is.finite(f$se[3:4])))
  }
})


test_that("a covariance entry is pinned when it moves with no free parameter", {
  set.seed(8L)
  N <- 300L
  J <- 3L
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$x <- stats::rnorm(nrow(d))
  d$w1 <- stats::rnorm(nrow(d))
  d$w2 <- stats::rnorm(nrow(d))
  u <- matrix(d$x + d$w1 * stats::rnorm(nrow(d)) - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("w1", "w2"), rc_correlation = TRUE)
  f <- id_fit(p, lower = c(L_21 = 0), upper = c(L_21 = 0), control = list(maxeval = 200L))
  s <- summary(f)
  tab <- s$coefficients
  row <- match(c("Sigma_11", "Sigma_21", "Sigma_22"), tab$Parameter %||% rownames(tab))
  expect_identical(tab$Signif[row[2L]], "pinned")
  expect_true(is.na(tab$Std_Error[row[2L]]))
  expect_false(identical(tab$Signif[row[3L]], "pinned"))
  expect_identical(s$pinned$bounds, "L_21")
  # a pinned diagonal of a full factor leaves its row's covariance entry free
  f <- id_fit(p, lower = c(L_22 = -1), upper = c(L_22 = -1), control = list(maxeval = 200L))
  tab <- summary(f)$coefficients
  row <- match("Sigma_22", tab$Parameter %||% rownames(tab))
  expect_false(identical(tab$Signif[row], "pinned"))
  expect_true(is.finite(tab$Std_Error[row]))
  # also where the free entry is estimated at a bound of 0, where Sigma_22's
  # derivative in it, 2 L_21, is zero: estimated, with no first-order variance
  if (coef(f)[["L_21"]] > 0) p$W[, "w2"] <- -p$W[, "w2"]
  f <- id_fit(p, lower = c(L_22 = -1, L_21 = 0), upper = c(L_22 = -1), control = list(maxeval = 200L))
  expect_identical(coef(f)[["L_21"]], 0)
  tab <- summary(f)$coefficients
  row <- match("Sigma_22", tab$Parameter %||% rownames(tab))
  expect_equal(tab$Estimate[row], exp(-2), tolerance = 1e-12)
  expect_false(identical(tab$Signif[row], "pinned"))
  expect_true(is.na(tab$Std_Error[row]))
})

test_that("an entry of Sigma is known where no free entry of L enters it", {
  # L_11, L_21, L_22, L_31, L_32, L_33: Sigma's entries in the same order
  known <- function(L, free) .mxl_sigma_known(L, free, 3L, TRUE)
  L <- c(-1, 0, -1, 0.5, 0, -1)
  expect_identical(known(L, rep(FALSE, 6)), rep(TRUE, 6))
  # L_11 enters its column's: Sigma_11, and through L_21 = 0, pinned, nothing
  # of row 2; through L_31 = 0.5, Sigma_31
  expect_identical(known(L, c(TRUE, rep(FALSE, 5))), c(FALSE, TRUE, TRUE, FALSE, TRUE, TRUE))
  # L_21, at 0: Sigma_21, Sigma_22 and, through L_31, Sigma_32
  expect_identical(known(L, c(FALSE, TRUE, rep(FALSE, 4))), c(TRUE, FALSE, FALSE, TRUE, FALSE, TRUE))
  # L_21 and L_32 free at 0: they meet in Sigma_32 through L_22
  expect_identical(known(L, c(FALSE, TRUE, FALSE, FALSE, TRUE, FALSE)),
                   c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_identical(.mxl_sigma_known(L[1:3], c(TRUE, FALSE, TRUE), 3L, FALSE), c(FALSE, TRUE, FALSE))
})

test_that("a pinned log-normal shift is reported as exp(Mu) at 1", {
  d <- id_b1(9L, N = 300L)
  d$wl <- stats::runif(nrow(d), 0.5, 1.5)
  d$xl <- d$wl + d$age
  # a log-normal taste for wl, so that its spread is not at zero
  J <- 3L
  v <- 1.5 * d$x - d$price + d$wl * exp(stats::rnorm(nrow(d) / J, 0, 0.8))[d$id]
  u <- matrix(v - log(-log(stats::runif(nrow(d)))), J)
  d$choice <- as.integer(d$alt == rep(apply(u, 2L, which.max), each = J))
  p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("x", "xl"), "wl"))$value
  res <- id_collect(id_fit(p, rc_mean = TRUE, rc_dist = 1L, control = list(maxeval = 200L)))
  expect_match(conditionMessage(id_warnings(res)[[1L]]),
               "Mu_wl is not identified, so it is pinned at 0 (its log-normal coefficient's shift exp(Mu_wl) at 1)",
               fixed = TRUE)
  tab <- summary(res$value)$coefficients
  row <- match("exp(Mu_wl)", tab$Parameter %||% rownames(tab))
  expect_identical(tab$Estimate[row], 1)
  expect_identical(tab$Signif[row], "pinned")
})
