# Identification before the draws (run_mxlogit(identification = )), the
# preparation's two keep-back rules, and pinned parameters in the variance.
#
# A mixed logit's likelihood depends on the parameters only through the law of
# each unit's utility differences: their location (linear in the fixed
# coefficients, the constants and the random coefficients' means) and their
# spread (the random coefficients' covariance on the unit's own differences).
# A direction the two moments leave undetermined is, for normal coefficients,
# a direction along which the likelihood is exactly flat. A location
# dependence is pinned at 0 with a warning (any value of one of its
# parameters gives the same maximum); a spread dependence stops the fit; a
# lone column of zeros with an outside option stops it; a direction that only
# a log-normal coefficient's shape determines passes with a message.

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

test_that("the one-value test reads its columns by chunks", {
  set.seed(5L)
  n_alt <- 7L
  alt <- sample(n_alt, 500L, TRUE)
  alt[1:60] <- 1L
  q <- stats::rnorm(n_alt)
  mat <- cbind(a = q[alt], b = q[alt] + (seq_along(alt) == 400L), c = stats::rnorm(500L))
  for (rows in c(7L, 64L, 1000L)) {
    expect_identical(.one_value_per_alt(mat, 1:3, alt, n_alt, rows = rows), c(TRUE, FALSE, FALSE))
    expect_identical(.one_value_per_alt(mat, c(3L, 1L), alt, n_alt, rows = rows), c(FALSE, TRUE))
  }
  expect_identical(.one_value_per_alt(mat, integer(), alt, n_alt), logical())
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
  pn <- c("x", "xa", "L_11", "ASC_2", "ASC_3")
  pm <- list(beta = 1:2, sigma = 3L, asc = 4:5)
  set.seed(9L)
  before <- .Random.seed
  chk <- .mxl_identification(p, 0L, FALSE, TRUE, rep(-Inf, 5), rep(Inf, 5), pn, pm)
  expect_identical(.Random.seed, before)
  expect_identical(vapply(chk$directions, `[[`, 1L, "pivot"), 2L)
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

test_that("the check is skipped, with a message, where a column's scale overflows its moments", {
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)  # (identical results at one thread)
  d <- id_b1()
  p <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", "x", "w"))$value
  p$W <- p$W * 1e-160
  res <- id_collect(id_fit(p, control = list(maxeval = 20L), loud = TRUE))
  expect_true(any(grepl("The identification check is skipped: at the scale of w its moments overflow.",
                        res$messages, fixed = TRUE)))
  f_none <- suppressWarnings(id_fit(p, control = list(maxeval = 20L), identification = "none"))
  expect_identical(coef(res$value), coef(f_none))
  expect_null(res$value$identification)
})

test_that("the walk stops once the units read identify what the pooled design allows", {
  set.seed(202L)
  N <- 3000L
  d <- data.frame(id = seq_len(N), alt = sample(1:2, N, TRUE))
  d$x <- stats::rnorm(N)
  d$dA <- as.numeric(d$alt == 1L)
  d$dB <- as.numeric(d$alt == 2L)
  d$choice <- stats::rbinom(N, 1L, 0.5)
  p <- prepare_mxl_data(d, "id", "alt", "choice", "x", c("dA", "dB"),
                        rc_correlation = TRUE, include_outside_option = TRUE)
  pn <- c("x", "L_11", "L_21", "L_22", "ASC_1", "ASC_2")
  pm <- list(beta = 1L, sigma = 2:4, asc = 5:6)
  chk <- .mxl_identification(p, c(0L, 0L), FALSE, TRUE, rep(-Inf, 6), rep(Inf, 6), pn, pm)
  # every situation reveals one dummy's spread: Sigma_21 never, read to the end
  expect_identical(chk$units_read, N)
  expect_length(chk$directions, 1L)
  expect_identical(chk$directions[[1L]]$block, "spread")
  expect_true(3L %in% chk$directions[[1L]]$support)
  # pinned, the model is identified by the first situation of each kind
  lo <- c(-Inf, -Inf, 0, -Inf, -Inf, -Inf)
  chk <- .mxl_identification(p, c(0L, 0L), FALSE, TRUE, lo, -lo, pn, pm)
  expect_length(chk$directions, 0L)
  expect_identical(chk$units_read, max(match(1:2, d$alt)))
  # one late situation offering both reveals it
  d2 <- rbind(d, data.frame(id = N + 1L, alt = 1:2, x = 0, dA = c(1, 0), dB = c(0, 1),
                            choice = c(1L, 0L)))
  p2 <- prepare_mxl_data(d2, "id", "alt", "choice", "x", c("dA", "dB"),
                         rc_correlation = TRUE, include_outside_option = TRUE)
  chk <- .mxl_identification(p2, c(0L, 0L), FALSE, TRUE, rep(-Inf, 6), rep(Inf, 6), pn, pm)
  expect_length(chk$directions, 0L)
  # the batched units of one row span what one SVD a unit spans
  B <- .mxl_unit_forms(p2$W, p2$M, NULL, TRUE, c(1, 1), c(1, 1), 3L)
  expect_identical(ncol(B), 3L)
  expect_equal(crossprod(B), diag(3), tolerance = 1e-12)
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
  # summary() marks the pin; wtp() reads it as known
  s <- summary(f)
  expect_identical(s$coefficients$Signif[2L], "pinned")
  expect_identical(s$pinned$check, "xa")
  expect_output(print(s), "Not identified, so pinned at 0 (see the fit's warning): xa", fixed = TRUE)
  w <- wtp(f, "price")
  w0 <- wtp(f0, "price")
  expect_equal(w["x", "Std_Error"], w0["x", "Std_Error"], tolerance = 1e-6)
  expect_identical(w["xa", "Estimate"], 0)
  expect_true(is.na(w["xa", "Std_Error"]))
  # a price the check pinned has no willingness to pay in its units
  d$pa <- d$price + d$age
  pp <- id_collect(prepare_mxl_data(d, "id", "alt", "choice", c("x", "pa", "price"), "w"))$value
  fp <- suppressWarnings(id_fit(pp, rc_mean = TRUE, control = list(maxeval = 200L)),
                         classes = "choicer_unidentified_specification")
  expect_identical(fp$pinned, c(price = 3L))
  expect_error(wtp(fp, "price"), "is not identified, so the fit pinned it at 0")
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
