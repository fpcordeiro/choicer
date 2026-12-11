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
# `fixed` pins some by name
id_check <- function(p, rc_dist = NULL, rc_mean = FALSE, use_asc = TRUE, fixed = NULL) {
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
       ex = list(nt = p, R2 = t(.complement(null)), lam = rep(1, p), tau = .ident_tau(p),
                 Q = matrix(0, 0L, p), QA = matrix(0, 0L, p), G = matrix(0, 0L, 0L)))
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
               "A pin of x at 0 could move the fit's maximum: xa is bounded, so it cannot absorb the pin. Pin one of x, xa yourself",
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
  expect_error(fit(p, upper = c(x = 0)), "A large negative Mu_x makes its shift vanish",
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
  expect_error(id_fit(p), "along it the likelihood is flat, but for simulation error", fixed = TRUE)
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
  # the warning says how far: by a step of 1e-6, a finite difference breaks it
  # by 1e-6 over the largest |x + age|; stored with six digits, the estimation
  # data break it by more, so that no cutoff above rounding tells them apart
  brk <- function(newdata) {
    msg <- grep("breaks the dependence", capture_warnings(predict(f, newdata = newdata)),
                value = TRUE)
    expect_length(msg, 1L)
    as.numeric(sub(".* by up to (\\S+) of the largest value .*", "\\1", msg))
  }
  # (to two digits)
  expect_equal(brk(alone), 1 / max(abs(d$xa)), tolerance = 0.06)
  step <- brk(transform(d, x = x + 1e-6 * (alt == 2L)))
  expect_equal(step, 1e-6 / max(abs(d$xa)), tolerance = 0.06)
  expect_gt(brk(transform(d, x = signif(x, 6), xa = signif(xa, 6))), step)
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
  h <- f
  h[["data"]] <- NULL
  expect_warning(logsum(h, newdata = d), class = cls, "the fit keeps no data (keep_data = FALSE)",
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
