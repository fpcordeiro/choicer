# Covariates that vary within no choice situation (prepare_mnl_data(), and so
# prepare_nl_data(), run_mnlogit() and run_nestlogit()).
#
# As in the mixed logit (test-mxl-within-variation.R): a covariate with one
# value on all of a situation's alternatives, in every situation (a decision
# maker's age entered alone), adds the same amount to every alternative's
# utility in each situation. Without an outside option it cancels from every
# utility difference, in the nested logit whatever the nests, and is not
# identified: the preparation drops it with a warning (class
# choicer_unidentified_covariates). With an outside option it moves the
# inside alternatives against it and is kept, with a message; a lone column
# of zeros, which moves nothing, stops the preparation.

# N situations of J = 4 alternatives, in prepared order, in two nests of two,
# so that the nests split every situation's alternatives. `age` is the
# decision maker's, `x` varies over alternatives. Choices come from a logit
# in which age shifts the inside alternatives against the outside option;
# without an outside option it cancels.
lwv_data <- function(seed, N = 80L, J = 4L, outside = FALSE) {
  set.seed(seed)
  d <- data.frame(id = rep(seq_len(N), each = J), alt = rep(seq_len(J), N))
  d$nest <- ifelse(d$alt <= J / 2, "a", "b")
  d$age <- rep(stats::runif(N, 20, 80), each = J)
  d$x <- stats::rnorm(nrow(d))
  v <- 1 + d$x - 0.02 * d$age
  u <- matrix(v - log(-log(stats::runif(nrow(d)))), J)
  pick <- apply(u, 2L, which.max)
  if (outside) pick[apply(u, 2L, max) < -log(-log(stats::runif(N)))] <- 0L
  d$choice <- as.integer(d$alt == rep(pick, each = J))
  d
}

# The value of `expr`, with the messages and warnings it signalled, muffled
lwv_collect <- function(expr) {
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

# The warnings of class choicer_unidentified_covariates among those collected
lwv_unidentified <- function(res) {
  Filter(function(w) inherits(w, "choicer_unidentified_covariates"),
         res$warnings)
}

# The model's preparation, or its fit
lwv_prep <- function(model, d, cols, ...) {
  if (model == "mnl") {
    prepare_mnl_data(d, "id", "alt", "choice", cols, ...)
  } else {
    prepare_nl_data(d, "id", "alt", "choice", cols, "nest", ...)
  }
}
lwv_fit <- function(model, d, cols, ...) {
  if (model == "mnl") {
    run_mnlogit(data = d, id_col = "id", alt_col = "alt",
                choice_col = "choice", covariate_cols = cols, ...)
  } else {
    run_nestlogit(data = d, id_col = "id", alt_col = "alt",
                  choice_col = "choice", covariate_cols = cols,
                  nest_col = "nest", ...)
  }
}

test_that("such a covariate is dropped without an outside option, in MNL and NL", {
  # What is left is the preparation without the covariate, bit for bit
  d <- lwv_data(11L)
  for (model in c("mnl", "nl")) {
    res <- lwv_collect(lwv_prep(model, d, c("x", "age")))
    w <- lwv_unidentified(res)
    expect_length(w, 1L)
    expect_match(conditionMessage(w[[1L]]), "dropped: age \\(covariate_cols\\)\\.",
                 label = model)
    expect_length(res$warnings, 1L)
    expect_length(res$messages, 0L)
    a <- res$value
    expect_identical(a$dropped_cols, "age", label = model)
    b <- lwv_prep(model, d, "x")
    same <- setdiff(names(b), c("dropped_cols", "data_spec"))
    expect_identical(a[same], b[same], label = model)
    expect_identical(class(a), class(b), label = model)
    expect_identical(a$data_spec$covariate_cols, c("x", "age"), label = model)
  }
  # An integer column is checked as the double it is gathered to
  d$age_i <- as.integer(round(d$age))
  for (model in c("mnl", "nl")) {
    res <- lwv_collect(lwv_prep(model, d, c("age_i", "x")))
    expect_length(lwv_unidentified(res), 1L)
    expect_identical(colnames(res$value$X), "x", label = model)
    expect_identical(res$value$dropped_cols, "age_i", label = model)
  }
})

test_that("a covariate that varies within one situation is kept", {
  d <- lwv_data(12L)
  d$age[2L] <- d$age[2L] + 1  # the first situation's second alternative
  for (model in c("mnl", "nl")) {
    res <- lwv_collect(lwv_prep(model, d, c("x", "age")))
    expect_length(res$warnings, 0L)
    expect_length(res$messages, 0L)
    expect_identical(colnames(res$value$X), c("x", "age"), label = model)
    expect_identical(res$value$dropped_cols, character(), label = model)
  }
})

test_that("in the nested logit the check reads the whole situation, not each nest", {
  # A covariate constant within each nest of a situation, but not across its
  # nests, varies within the situation and moves one nest against the
  # other: it is kept. One constant over the whole situation is dropped,
  # though the nests split the situation's alternatives: the nested logit's
  # probabilities are homogeneous of degree zero in the exponentiated
  # utilities, so its likelihood does not move with that coefficient.
  d <- lwv_data(13L)
  d$age_a <- d$age * (d$nest == "a")
  res <- lwv_collect(prepare_nl_data(d, "id", "alt", "choice",
                                     c("x", "age_a", "age"), "nest"))
  p <- res$value
  expect_identical(colnames(p$X), c("x", "age_a"))
  expect_identical(p$dropped_cols, "age")
  expect_length(lwv_unidentified(res), 1L)
  # The design with age put back by hand (d is in prepared order: by id, then
  # alternative)
  expect_identical(p$situation_ids, unique(d$id))
  expect_identical(p$alt_idx, d$alt)
  X <- cbind(p$X, age = d$age)
  ll <- function(b_age) {
    # beta (x, age_a, age), the two nests' lambdas, three constants
    theta <- c(0.8, -0.02, b_age, 0.5, 0.7, 0.2, -0.1, 0.3)
    nl_loglik_gradient_parallel(theta, X, p$alt_idx, p$choice_idx,
                                p$nest_idx, p$M, p$weights)
  }
  r0 <- ll(0)
  r1 <- ll(0.7)
  expect_equal(r1$objective, r0$objective, tolerance = 1e-12)
  expect_lt(abs(r1$gradient[3L]), 1e-9 * sum(abs(r1$gradient)))
})

test_that("with an outside option such a covariate is kept, with a message", {
  # The message speaks of fixed coefficients only: these models have no
  # random ones
  d <- lwv_data(14L, outside = TRUE)
  for (model in c("mnl", "nl")) {
    res <- lwv_collect(lwv_prep(model, d, c("x", "age"),
                                include_outside_option = TRUE))
    expect_length(res$warnings, 0L)
    expect_identical(res$messages, paste0(
      "Covariate(s) that vary within no choice situation kept: age ",
      "(covariate_cols). With an outside option they move the inside ",
      "alternatives against it. With constants, only their variation ",
      "between choice situations identifies their coefficients.\n"),
      label = model)
    expect_identical(colnames(res$value$X), c("x", "age"), label = model)
    expect_identical(res$value$dropped_cols, character(), label = model)
  }
})

test_that("with an outside option and one alternative per situation there is no message", {
  # A binary choice against the outside option: every covariate has one value
  # in each situation, and each moves its alternative against the outside.
  # The situations offer one of two alternatives, in two nests.
  set.seed(15L)
  N <- 60L
  d <- data.frame(id = seq_len(N), alt = rep(1:2, length.out = N))
  d$nest <- ifelse(d$alt == 1L, "a", "b")
  d$x <- stats::rnorm(N)
  d$age <- stats::runif(N, 20, 80)
  d$choice <- as.integer(stats::runif(N) < 0.5)
  for (model in c("mnl", "nl")) {
    res <- lwv_collect(lwv_prep(model, d, c("x", "age"),
                                include_outside_option = TRUE))
    expect_length(res$messages, 0L)
    expect_length(res$warnings, 0L)
    expect_identical(colnames(res$value$X), c("x", "age"), label = model)
  }
})

test_that("the preparation stops when no covariate remains", {
  # The kernels need a covariate. Two columns of zeros vary within no
  # situation either; with an outside option that check keeps them, and
  # collinearity leaves none, which reached the kernels ("K must be
  # positive, got 0")
  d <- lwv_data(16L)
  d$z1 <- 0
  d$z2 <- 0
  for (model in c("mnl", "nl")) {
    w <- NULL
    expect_error(withCallingHandlers(
      lwv_prep(model, d, c("age", "z1")),
      choicer_unidentified_covariates = function(cnd) {
        w <<- cnd
        invokeRestart("muffleWarning")
      }), "No covariate remains", label = model)
    expect_match(conditionMessage(w),
                 "dropped: age \\(covariate_cols\\), z1 \\(covariate_cols\\)\\.")
    expect_error(suppressMessages(lwv_prep(model, d, c("z1", "z2"),
                                           include_outside_option = TRUE)),
                 "No covariate remains", label = model)
    expect_error(suppressMessages(lwv_fit(model, d, c("z1", "z2"),
                                          include_outside_option = TRUE)),
                 "No covariate remains", label = model)
  }
})

test_that("with an outside option a lone column of zeros stops, with no message", {
  # A column of zeros enters no utility, yet the QR keeps a lone column. Kept,
  # it got the message that it moves the inside alternatives against the
  # outside option, and both fits reported success with every standard error
  # NA. Next to other columns the QR drops it (the test of the drop's order).
  d <- lwv_data(23L, outside = TRUE)
  d$zero <- 0
  for (model in c("mnl", "nl")) {
    expect_no_warning(expect_no_message(expect_error(
      lwv_prep(model, d, "zero", include_outside_option = TRUE),
      "No covariate remains", label = model)))
    expect_no_warning(expect_no_message(expect_error(
      lwv_fit(model, d, "zero", include_outside_option = TRUE),
      "No covariate remains", label = model)))
  }
  # A lone column that is zero in every row but one situation's is kept,
  # with the message: it moves that situation's inside alternatives
  d$zero[d$id == 1L] <- 1
  for (model in c("mnl", "nl")) {
    res <- lwv_collect(lwv_prep(model, d, "zero",
                                include_outside_option = TRUE))
    expect_match(res$messages, "kept: zero \\(covariate_cols\\)\\.",
                 all = FALSE)
    expect_identical(colnames(res$value$X), "zero", label = model)
  }
})

test_that("shuffled rows are checked in prepared order", {
  # The check reads the design the preparation sorted
  d <- lwv_data(17L)
  s <- d[sample.int(nrow(d)), ]
  for (model in c("mnl", "nl")) {
    a <- lwv_collect(lwv_prep(model, d, c("x", "age")))$value
    b <- lwv_collect(lwv_prep(model, s, c("x", "age")))$value
    expect_identical(b$dropped_cols, "age", label = model)
    keys <- c("X", "M", "choice_idx", "alt_idx")
    expect_identical(b[keys], a[keys], label = model)
  }
  # One situation's age varies: kept, wherever its rows fall
  s$age[which(s$id == s$id[1L])[1L]] <- 99
  for (model in c("mnl", "nl")) {
    b <- lwv_collect(lwv_prep(model, s, c("x", "age")))
    expect_length(b$warnings, 0L)
    expect_identical(b$value$dropped_cols, character(), label = model)
  }
})

test_that("such columns are dropped before collinear ones are looked for", {
  # `start`, a time stamp with one value per situation, and `end`, seconds
  # later with one value per row: at their scale the QR finds the two
  # collinear and drops the later column. `start` goes first, so `end` is
  # kept in either order.
  d <- lwv_data(18L)
  d$start <- 1.6e9 + d$id
  d$end <- d$start + stats::runif(nrow(d), 0, 10)
  qr_kept <- function(cols) {
    colnames(suppressMessages(check_collinearity(as.matrix(d[cols])))$mat)
  }
  expect_identical(qr_kept(c("start", "end")), "start")
  expect_identical(qr_kept(c("end", "start")), "end")
  for (model in c("mnl", "nl")) {
    for (cols in list(c("start", "end"), c("end", "start"),
                      c("x", "start", "end"))) {
      lab <- paste0(model, ": ", paste(cols, collapse = ", "))
      res <- lwv_collect(lwv_prep(model, d, cols))
      expect_identical(colnames(res$value$X), setdiff(cols, "start"), label = lab)
      expect_identical(res$value$dropped_cols, "start", label = lab)
      expect_length(lwv_unidentified(res), 1L)
      expect_length(res$messages, 0L)  # nothing collinear is left
    }
  }
  # With an outside option the check comes after the QR, so that its message
  # names only columns kept
  d$zero <- 0
  for (model in c("mnl", "nl")) {
    res <- lwv_collect(lwv_prep(model, d, c("x", "zero", "age"),
                                include_outside_option = TRUE))
    expect_identical(colnames(res$value$X), c("x", "age"), label = model)
    expect_identical(res$value$dropped_cols, "zero", label = model)
    expect_match(res$messages, "dropped due to collinearity: zero", all = FALSE)
    kept <- grep("kept:", res$messages, value = TRUE)
    expect_length(kept, 1L)
    expect_match(kept, "kept: age \\(covariate_cols\\)\\. ")
  }
  # Both kinds in one call: `dropped_cols` lists the columns that vary within
  # no situation first, then the collinear ones, whatever the columns' order;
  # the warning and the collinearity message name each its own
  d$x2 <- 2 * d$x
  for (model in c("mnl", "nl")) {
    for (cols in list(c("x", "x2", "age"), c("age", "x2", "x"))) {
      lab <- paste0(model, ": ", paste(cols, collapse = ", "))
      later <- intersect(cols, c("x", "x2"))[2L]  # the QR drops the later one
      res <- lwv_collect(lwv_prep(model, d, cols))
      expect_identical(res$value$dropped_cols, c("age", later), label = lab)
      expect_identical(colnames(res$value$X), setdiff(cols, c("age", later)),
                       label = lab)
      w <- lwv_unidentified(res)
      expect_length(w, 1L)
      expect_match(conditionMessage(w[[1L]]),
                   "dropped: age \\(covariate_cols\\)\\.")
      expect_identical(res$messages, paste0(
        "The following variables were dropped due to collinearity: ", later,
        "\n"), label = lab)
    }
  }
})

test_that("a dependence within situations alone drops no column", {
  # The collinearity check reads the columns' levels: x next to
  # x + age (age a decision maker's), or a dummy for every alternative, keeps
  # all its columns, and a combination of their coefficients stays
  # unidentified. Only a column that varies within no situation goes.
  d <- lwv_data(19L)
  d$xa <- d$x + d$age
  for (j in 1:4) d[[paste0("d", j)]] <- as.numeric(d$alt == j)
  for (model in c("mnl", "nl")) {
    for (cols in list(c("x", "xa"), c("age", "x", "xa"), c("xa", "age", "x"),
                      paste0("d", 1:4))) {
      lab <- paste0(model, ": ", paste(cols, collapse = ", "))
      res <- lwv_collect(lwv_prep(model, d, cols))
      expect_identical(colnames(res$value$X), setdiff(cols, "age"), label = lab)
      expect_identical(res$value$dropped_cols, intersect("age", cols),
                       label = lab)
      expect_length(res$messages, 0L)
    }
  }
})

test_that("run_mnlogit() and run_nestlogit() fit the identified model after the drop", {
  # The fit is the one without the column, bit for bit at one thread
  on.exit(set_omp_threads(2L), add = TRUE)
  set_omp_threads(1L)
  d <- lwv_data(20L, N = 150L)
  for (model in c("mnl", "nl")) {
    res <- lwv_collect(lwv_fit(model, d, c("x", "age")))
    expect_length(lwv_unidentified(res), 1L)
    f1 <- res$value
    f0 <- lwv_fit(model, d, "x")
    expect_identical(coef(f1), coef(f0), label = model)
    expect_identical(f1$se, f0$se, label = model)
    expect_identical(f1$vcov, f0$vcov, label = model)
    expect_identical(f1$loglik, f0$loglik, label = model)
    expect_identical(f1$data, f0$data, label = model)
    expect_true(all(is.finite(f1$se)), label = model)
    # Post-estimation builds its design from the coefficients' names, so new
    # data need not hold the dropped column
    nd <- d[c("id", "alt", "x", if (model == "nl") "nest")]
    expect_identical(predict(f1, newdata = nd), predict(f0, newdata = nd),
                     label = model)
  }
})

test_that("with an outside option such a covariate is estimated", {
  d <- lwv_data(21L, N = 400L, outside = TRUE)
  for (model in c("mnl", "nl")) {
    res <- lwv_collect(lwv_fit(model, d, c("x", "age"),
                               include_outside_option = TRUE))
    expect_match(res$messages, "kept: age \\(covariate_cols\\)\\.", all = FALSE)
    expect_length(lwv_unidentified(res), 0L)
    expect_true("age" %in% names(coef(res$value)), label = model)
    expect_true(all(is.finite(res$value$se)), label = model)
  }
})

test_that("a start or names written for a dropped column stop, whatever scale_vars", {
  # run_nestlogit() checks a start's length unscaled too. Before, a start one
  # value too long reached the optimizer, which stopped with an error about
  # the nest parameters (nloptr) or returned a coefficient named NA (optim).
  # run_mnlogit() takes no start.
  d <- lwv_data(22L)
  # x, age, the two nests' parameters, three constants: age is dropped
  theta7 <- c(0.5, 0, 0.5, 0.5, 0, 0, 0)
  for (sv in c("none", "bhhh")) {
    for (opt in c("nloptr", "optim")) {
      expect_error(suppressWarnings(lwv_fit(
        "nl", d, c("x", "age"), theta_init = theta7, scale_vars = sv,
        optimizer = opt)),
        "`theta_init` must have one value per parameter (6); got 7.",
        fixed = TRUE, label = paste(sv, opt))
    }
  }
  expect_error(suppressWarnings(lwv_fit(
    "nl", d, c("x", "age"),
    param_names = c("x", "age", "l1", "l2", "a2", "a3", "a4"))),
    "`param_names` has 7 names; the model has 6 parameters.", fixed = TRUE)
  # A start written for the columns kept is used, unscaled too
  f <- suppressWarnings(lwv_fit("nl", d, c("x", "age"),
                                theta_init = theta7[-2L], scale_vars = "none"))
  expect_identical(names(coef(f))[1L], "x")
  expect_length(coef(f), 6L)
})
