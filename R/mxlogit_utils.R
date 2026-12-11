
# Normalize a bounds vector to nloptr's full-length representation. Accepts
# NULL (returns the default), a full-length unnamed numeric (returned as-is
# after a length check), or a named partial numeric whose names must be a
# subset of `param_names`. Used by run_mxlogit() for both `lower` and `upper`.
.normalize_bound <- function(b, param_names, default, which) {
  if (is.null(b) || length(b) == 0L) {
    return(rep(default, length(param_names)))
  }
  if (!is.numeric(b)) stop("`", which, "` must be numeric or NULL.")
  if (anyNA(b)) stop("`", which, "` must not contain NA/NaN.")
  if (is.null(names(b))) {
    if (length(b) != length(param_names)) {
      stop("Unnamed `", which, "` must have length n_params (",
           length(param_names), "); got ", length(b), ".")
    }
    return(b)
  }
  dups <- unique(names(b)[duplicated(names(b))])
  if (length(dups)) {
    stop("Duplicate name(s) in `", which, "`: ",
         paste(dups, collapse = ", "), ".")
  }
  bad <- setdiff(names(b), param_names)
  if (length(bad)) {
    stop("Unknown parameter name(s) in `", which, "`: ",
         paste(bad, collapse = ", "),
         ". Valid names: ", paste(param_names, collapse = ", "), ".")
  }
  out <- rep(default, length(param_names))
  names(out) <- param_names
  out[names(b)] <- b
  unname(out)
}

# What the preparation did to random_var_cols, and how to have the columns of
# W in the caller's hands, for the errors about arguments that it makes
# ambiguous: `rv_cols` are the columns asked for, `w_drop` the record of the
# drops (random_var_dropped).
.kept_columns_text <- function(rv_cols, w_drop) {
  named <- function(i) paste(rv_cols[i], collapse = ", ")
  gone <- sort(c(w_drop$within, w_drop$collinear))
  back <- w_drop$kept_back
  swapped <- w_drop$swapped
  # the collinearity check's own drops, which leave the columns it would keep
  alone <- sort(setdiff(c(w_drop$collinear, back), swapped))
  list(
    what = paste0("the preparation ", paste(c(
      if (length(gone)) paste0("dropped ", named(gone), " from `random_var_cols`"),
      if (length(back)) paste0("kept ", named(back), " at the end of W, which its ",
                               "collinearity check would have dropped")),
      collapse = " and ")),
    fix = paste0(
      if (length(gone)) paste0("Leave ", named(gone), " out of `random_var_cols`"),
      if (length(gone) && length(back)) " and put " else if (length(back)) "Put ",
      if (length(back)) paste0(named(back), " last in ",
                               if (length(gone)) "it" else "`random_var_cols`"),
      if (length(swapped)) paste0(", or leave out ", named(alone), " to keep ",
                                  named(swapped)),
      "."))
}

# The orders of W's columns that an argument by position could have been
# written for, where the preparation moved or exchanged columns: W's own,
# `w_kept` (positions in random_var_cols), against the kept columns in
# random_var_cols' order (where some moved to the end of W) and, where
# columns were dropped in place of others (`swapped`), the columns that its
# collinearity check alone keeps, in that order. Returns a list: `others`,
# the orders to compare with W's, each as long as `w_kept`; NULL where an
# exchange leaves no such order (more columns kept back than exchanged), so
# that no entry by position reads the same in every order.
.w_readings <- function(w_kept, w_drop) {
  others <- list()
  if (is.unsorted(w_kept)) others <- c(others, list(sort(w_kept)))
  if (length(w_drop$swapped)) {
    alone <- sort(c(setdiff(w_kept, w_drop$kept_back), w_drop$swapped))
    if (length(alone) != length(w_kept)) return(list(others = NULL))
    others <- c(others, list(alone))
  }
  list(others = others)
}

# What each random-coefficient parameter means under an order of W's
# columns, as a key: `cols` are the columns (positions in random_var_cols) in
# that order. Along c(Mu_<column>, L in theta's order): a mean is its
# column's; under a diagonal factor, L_kk is the k-th column's spread; under
# a full factor, L_kk is the k-th column's spread given the set of the
# columns before it, and L_kj (j < k) is the covariance of the k-th and j-th
# columns given the set of the columns before the j-th, over the j-th's
# spread given that set. Two orders bind one parameter where they give it
# one key.
.w_param_keys <- function(cols, rc_mean, rc_correlation) {
  K <- length(cols)
  before <- function(i) paste(sort(cols[seq_len(i - 1L)]), collapse = ",")
  mu <- if (rc_mean) paste0("m", cols)
  if (!rc_correlation) return(c(mu, paste0("s", cols)))
  k <- rep(seq_len(K), seq_len(K))
  j <- sequence(seq_len(K))
  set <- vapply(j, before, "")
  c(mu, ifelse(k == j, paste0("d", cols[k], "|", set),
               paste0("o", cols[k], "|", cols[j], "|", set)))
}

# Labels of the random-coefficient covariance block, in the order of its
# Cholesky parameters: <prefix>_<i><j> over the lower triangle by rows, or
# the diagonal <prefix>_<k><k> without correlation. "L" names the Cholesky
# factor in the parameter vector; summary() shows "Sigma", the covariance
# L L' it implies.
.mxl_cov_names <- function(prefix, K_w, rc_correlation) {
  if (!rc_correlation) {
    return(paste0(prefix, "_", seq_len(K_w), seq_len(K_w), recycle0 = TRUE))
  }
  i <- rep(seq_len(K_w), seq_len(K_w))
  sprintf("%s_%d%d", prefix, i, sequence(seq_len(K_w)))
}

# Labels summary() prints for a mixed logit's parameters: the covariance
# block as Sigma_<i><j>, and the mean of a log-normal coefficient as
# exp(Mu_<variable>). run_mxlogit() checks them for repeats before the
# kernels have validated rc_dist, so only its first K_w entries are read.
.mxl_summary_labels <- function(param_names, param_map, K_w, rc_dist,
                                rc_correlation, rc_mean) {
  labels <- param_names
  if (!is.null(param_map$sigma)) {
    labels[param_map$sigma] <- .mxl_cov_names("Sigma", K_w, rc_correlation)
  }
  if (rc_mean && !is.null(param_map$mu)) {
    idx <- param_map$mu[rc_dist[seq_len(K_w)] %in% 1L]
    labels[idx] <- paste0("exp(", labels[idx], ")")
  }
  labels
}

# run_mxlogit()'s default start, in the columns' units: zero for beta, mu, the
# Cholesky factor's off-diagonal entries and the constants; on its diagonal
# (which holds log L_pp), L_pp = 1 / h_p for a normal random coefficient, where
# h_p is the typical step of its column (design_column_step(), reading W in
# place): the distance between its values for a column with two (a dummy, a
# two-level attribute), the mean distance from a value that fills more than
# half of the column over the other rows (a mostly-zero column), the standard
# deviation otherwise. A step of h_p in the column then moves the utility by a
# random amount with standard deviation 1 at the start. For a dummy with a
# share q of ones the standard deviation, sqrt(q (1 - q)), would understate the
# step: with one of J alternatives marked per situation, L_pp would start about
# sqrt(J) times higher, which took about 1.7 times the evaluations on a
# census-style design. Rescaling a column, W_p -> a W_p, gives the same model
# with row p of L (and mu_p) divided by a, and this start moves with it, so the
# optimizer's problem does not depend on the units: in exact arithmetic under
# scale_vars = "sd" (whose map undoes the rescaling), up to the power-of-two
# rounding of its scales under "bhhh". From L_pp = 0.5 in each column's own
# units, fits of rescaled designs stopped hundreds to thousands of
# log-likelihood units short under every scale_vars. The level errs high:
# "bhhh" fixes its scales at the start, and too little heterogeneity there
# makes them too generous for the Cholesky diagonal, whose curvature grows with
# L_pp (from 0.25 / sd(W_p) a fit reported convergence 554 log-likelihood
# units short). A log-normal coefficient keeps L_pp = 0.5, the standard
# deviation of the logarithm of its random part, which has no units; that
# random part, exp((L eta)_p), has median 1 in the column's units, so no start
# makes a log-normal column's units irrelevant. A column with no variation
# (relative to its level), or a step that is not finite, starts at L_pp = 1;
# steps are clamped to [2^-500, 2^500]. A W that is not double (a hand-built
# input_data) is read through a double copy.
.mxl_default_start <- function(n_params, param_map, W, rc_dist,
                               rc_correlation) {
  theta <- rep(0, n_params)
  K_w <- ncol(W)
  if (!K_w) return(theta)
  diag_idx <- .mxl_diag_idx(param_map, K_w, rc_correlation)
  if (!is.double(W)) storage.mode(W) <- "double"
  s <- design_column_step(W)
  ok <- is.finite(s) & s > 0
  log_L <- numeric(K_w)
  log_L[ok] <- -log(pmin(pmax(s[ok], 2^-500), 2^500))
  log_L[rc_dist[seq_len(K_w)] %in% 1L] <- log(0.5)
  theta[diag_idx] <- log_L
  theta
}

#' The positions of the log-Cholesky diagonal in theta
#'
#' @param param_map The fit's parameter map.
#' @param K_w Number of random coefficients.
#' @param rc_correlation Whether L is lower triangular (else diagonal).
#' @returns Integer positions, one per random coefficient.
#' @noRd
.mxl_diag_idx <- function(param_map, K_w, rc_correlation) {
  if (rc_correlation) param_map$sigma[cumsum(seq_len(K_w))] else param_map$sigma
}

#' The log-Cholesky diagonals on a zero-variance plateau
#'
#' A diagonal L_pp is on the plateau where its standard deviation exp(L_pp) is
#' numerically zero: below 1e-4 of the default start's level (`levels`), so
#' that its typical effect on a utility is below 1e-4 for a normal coefficient,
#' whose start is one over its column's typical step. The likelihood is flat
#' there because the score in L_pp is the standard deviation times the score in
#' the standard deviation, so it and the curvature vanish together, while the
#' Newton decrement falls below any tolerance on the way down. In the study
#' behind this rule (a stated-preference panel, its composite likelihood, logit
#' data), no certified fit had a diagonal between about 6.5 and 14.4 log units
#' below that level. A diagonal pinned, or bounded above below that line, is the
#' caller's.
#'
#' @param theta Parameters, in natural units.
#' @param levels The default start (`.mxl_default_start()`).
#' @param diag_idx `.mxl_diag_idx()`.
#' @param lower,upper Bounds.
#' @returns The positions in theta of the diagonals on the plateau.
#' @noRd
.mxl_variance_plateau <- function(theta, levels, diag_idx, lower, upper) {
  cut <- levels[diag_idx] + log(1e-4)
  diag_idx[which(theta[diag_idx] < cut & upper[diag_idx] >= cut & lower[diag_idx] < upper[diag_idx])]
}

#' Warn of a variance at zero
#'
#' Class `choicer_variance_plateau`: the fit's estimates stand, but the
#' diagonal's standard error says nothing, and the point may be a local maximum
#' of a simulated likelihood that the draws' asymmetry created. What the restart
#' can say holds only for the diagonals it raised, and only if it ran.
#'
#' @param names,values The parameters' names and values.
#' @param restart The polish's restart record, or NULL.
#' @param can_restart Whether `polish = "newton"` would restart.
#' @returns NULL, invisibly.
#' @noRd
.warn_variance_plateau <- function(names, values, restart, can_restart) {
  many <- length(names) > 1L
  ran <- !is.null(restart) && is.null(restart$error) && all(names %in% restart$parameters)
  local <- "It can be a local maximum below a higher one: "
  warning(warningCondition(paste0(
    "The log-Cholesky diagonal", if (many) "s ", if (!many) " ",
    paste0(names, " (", format(signif(values, 3)), ")", collapse = ", "),
    if (many) " have" else " has", " gone to minus infinity: the variance of ",
    if (many) "those random coefficients" else "that random coefficient",
    ", given those before ", if (many) "them" else "it",
    ", is numerically zero. The score of such a diagonal vanishes with it, so ",
    "its standard error says nothing and the Newton decrement cannot tell this ",
    "point from a maximum. ",
    if (ran && restart$adopted) {
      paste0("A restart from a larger standard deviation raised the likelihood by ",
             format(signif(restart$gain, 3)), " and ended here again.")
    } else if (ran) {
      "A restart from a larger standard deviation found no higher likelihood."
    } else if (!is.null(restart$error)) {
      paste0("The restart from a larger standard deviation stopped with an error (",
             restart$error, "), so it says nothing: ", local, "start elsewhere (theta_init).")
    } else if (!is.null(restart)) {
      paste0(local, "it went there during a restart from a larger standard deviation of ",
             paste(restart$parameters, collapse = ", "), ". Start elsewhere (theta_init).")
    } else if (can_restart) {
      paste0(local, "fit with polish = \"newton\", which restarts once from it, or start ",
             "elsewhere (theta_init).")
    } else {
      paste0(local, "start elsewhere (theta_init).")
    }), class = "choicer_variance_plateau"))
  invisible(NULL)
}

#' The profile likelihood's requirements on the constants
#'
#' `concentrate_out_asc = "profile_likelihood"` solves the constants'
#' first-order condition at every value of the other parameters, without
#' bounds, factoring their block of the information densely: it needs
#' constants, none of them bounded (or pinned), each with a finite
#' maximum-likelihood estimate (every case `.unbounded_constants()` flags is
#' an error, with the warning's remedies), and at most `max_dense` of them.
#' An alternative listed twice in a situation counts twice in
#' `alt_mapping$N_OBS`, which can hide one chosen wherever it is offered, so
#' the inside alternatives' counts are taken from the data instead
#' (`.unchosen_offers()`). Checked before the draws.
#'
#' @param n_asc Number of free constants.
#' @param asc_lower,asc_upper Their bounds.
#' @param asc_names Their names.
#' @param alt_mapping The preparation's `alt_mapping`.
#' @param ctl From `.concentrate_control()`.
#' @param d The prepared `input_data`.
#' @returns NULL, invisibly.
#' @noRd
.check_profile_inputs <- function(n_asc, asc_lower, asc_upper, asc_names,
                                  alt_mapping, ctl, d) {
  what <- "concentrate_out_asc = \"profile_likelihood\""
  if (n_asc == 0L) {
    stop(what, " concentrates the alternative-specific constants out of the ",
         "likelihood, so it needs them: use_asc = TRUE and more than one ",
         "alternative.", call. = FALSE)
  }
  b <- is.finite(asc_lower) | is.finite(asc_upper)
  if (any(b)) {
    stop(what, " solves the constants' first-order condition without bounds, ",
         "but `lower`/`upper` bound ",
         paste(utils::head(asc_names[b], 5L), collapse = ", "),
         if (sum(b) > 5L) paste0(" and ", sum(b) - 5L, " more"),
         ". Remove those bounds, or fit without concentrate_out_asc.",
         call. = FALSE)
  }
  am <- alt_mapping
  if (all(c("alt_int", "N_OBS", "N_CHOICES") %in% names(am))) {
    am <- as.list(am)
    code <- am$alt_int
    inside <- code >= 1L & !is.na(code)
    un <- .unchosen_offers(d, max(c(0L, code[inside])))
    # chosen wherever offered: no row in a situation that chose another
    am$N_OBS[inside] <- am$N_CHOICES[inside] + un[code[inside]]
  }
  u <- .unbounded_constants(am)
  if (!is.null(u)) {
    msg <- .unbounded_constants_text(u, alt_mapping)
    stop(errorCondition(paste(c(paste0(
      what, " needs every alternative-specific constant to have a finite ",
      "maximum-likelihood estimate, so that the constants' first-order ",
      "condition has a solution at every value of the other parameters."),
      msg[-1L]), collapse = "\n"),
      class = "choicer_unbounded_constants", call = NULL))
  }
  if (n_asc > ctl$max_dense) {
    stop(what, " factors the constants' block of the information densely, up ",
         "to concentrate_control$max_dense = ", ctl$max_dense, " constants; ",
         "this model has ", n_asc, ". A solve holds two J x J matrices (8 J^2 ",
         "bytes each) and each Newton step factors one (about J^3 / 3 ",
         "operations): raise max_dense, or fit without concentrate_out_asc.",
         call. = FALSE)
  }
  invisible(NULL)
}

#' Rows of each alternative in situations that chose another
#'
#' For each inside alternative code, the rows that carry it in the choice
#' situations whose chosen alternative is another (or the outside option): 0
#' exactly when the alternative is chosen in every situation that offers it,
#' however often a situation lists it. In blocks of about 2^22 rows.
#'
#' @param d A prepared `input_data`.
#' @param J The largest inside code.
#' @returns Numeric vector of length J.
#' @noRd
.unchosen_offers <- function(d, J) {
  M <- d$M
  n <- length(M)
  out <- numeric(J)
  if (!n || !J) return(out)
  off <- c(0, cumsum(as.numeric(M)))
  inside <- d$choice_idx > 0L
  chosen <- integer(n)
  chosen[inside] <- d$alt_idx[off[which(inside)] + d$choice_idx[inside]]
  step <- max(1, floor(2^22 / max(1, off[n + 1L] / n)))
  lo <- 1
  while (lo <= n) {
    hi <- min(n, lo + step - 1)
    code <- d$alt_idx[seq.int(off[lo] + 1, off[hi + 1L])]
    other <- code != rep.int(chosen[lo:hi], M[lo:hi])
    out <- out + tabulate(code[other], J)
    lo <- hi + 1
  }
  out
}

#' Weighted chosen counts of the free constants
#'
#' The data side of the constants' first-order condition: for each free
#' constant (`param_map$asc`'s order), the summed weights of the choice
#' situations whose chosen alternative carries it, and the same sum for the
#' reference (the outside option, or the base alternative, coded 1), whose
#' constant is normalized.
#'
#' @param d A prepared `input_data`.
#' @param n_asc Number of free constants.
#' @returns List with `obs` (n_asc) and `ref`.
#' @noRd
.chosen_counts <- function(d, n_asc) {
  M <- d$M
  first <- c(0, cumsum(as.numeric(M)))[seq_along(M)]
  inside <- d$choice_idx > 0L
  code <- integer(length(M))
  code[inside] <- d$alt_idx[first[inside] + d$choice_idx[inside]]
  # the free constant of the chosen alternative; 0 for the reference
  k <- if (isTRUE(d$include_outside_option)) code else code - 1L
  w <- as.numeric(d$weights)
  free <- k >= 1L
  obs <- numeric(n_asc)
  if (any(free)) {
    s <- rowsum(w[free], k[free])
    obs[as.integer(rownames(s))] <- s[, 1L]
  }
  list(obs = obs, ref = sum(w[!free]))
}

#' The inner solve of the mixed logit's profile likelihood
#'
#' The maximum over the free constants at fixed continuous parameters
#' theta_c, by `run_polish()` on delta: Newton steps on the constants' block
#' of the information, Levenberg-Marquardt damping where it is not positive
#' definite, and the line search that, near the maximum of a likelihood
#' summed over millions of units, also accepts a step whose gain is below
#' the objective's rounding by reading the gradient. The kernel's one pass
#' gives the objective, the full gradient and the block, so a trial point
#' the line search accepts is the next step's curvature; the pass is kept
#' (one point, the previous result released before the next call) and never
#' carried from one solve to the next. A solve stops converged when the
#' Newton decrement over the mean weight falls below `tol_decrement` (so that
#' the rule does not depend on the weights' scale), or when every constant's
#' score, and the reference's (minus their sum: the scores of all the
#' alternatives' constants sum to zero), is below `tol_residual` relative to
#' its weighted chosen count plus the mean weight; within `max_iter` steps
#' and three kernel passes per step.
#'
#' @param kernel_f Function of the full parameter vector returning the
#'   kernel's `list(objective, gradient, overflow, nonfinite, hessian)`.
#' @param c_idx,d_idx Positions of theta_c and of the free constants.
#' @param obs Weighted chosen counts of the free constants.
#' @param ref The reference's weighted chosen count.
#' @param w_bar Mean weight.
#' @param ctl From `.concentrate_control()`.
#' @returns Function(theta_c, delta0, max_iter) returning `list(converged,
#'   value, delta, gradient, iterations, passes, residual, decrement,
#'   message, error)`: the negated log-likelihood, the constants and the full
#'   gradient at the point returned (value and gradient only for a converged
#'   solve), and the error that ended the solve, if one did.
#' @noRd
.mxl_profile_solver <- function(kernel_f, c_idx, d_idx, obs, ref, w_bar, ctl) {
  n <- length(c_idx) + length(d_idx)
  force(kernel_f)
  residual <- function(g) {
    max(abs(g) / (obs + w_bar), abs(sum(g)) / (ref + w_bar))
  }
  function(theta_c, delta0, max_iter) {
    full <- numeric(n)
    full[c_idx] <- theta_c
    stash <- NULL
    passes <- 0L
    budget <- 3 * max_iter + 1
    spent <- FALSE
    at <- function(dl, within_budget = TRUE) {
      if (!is.null(stash) && identical(dl, stash$delta, num.eq = FALSE)) {
        return(stash$r)
      }
      stash <<- NULL
      if (within_budget && passes >= budget) {
        spent <<- TRUE
        stop("the budget is spent")
      }
      passes <<- passes + 1L
      th <- full
      th[d_idx] <- dl
      r <- kernel_f(th)
      stash <<- list(delta = dl, r = r)
      r
    }
    eval_f <- function(dl) {
      r <- at(dl)
      list(objective = r$objective, gradient = r$gradient[d_idx],
           overflow = isTRUE(r$overflow) || isTRUE(r$nonfinite))
    }
    curv_f <- function(dl) at(dl)$hessian
    stop_f <- function(dl, g) {
      if (residual(g) < ctl$tol_residual) {
        "every constant's score is below tol_residual"
      }
    }
    pol <- run_polish(delta0, eval_f, curv_f,
                      control = .polish_control(list(
                        max_iter = max_iter,
                        tol_decrement = ctl$tol_decrement * w_bar)),
                      method = "newton", stop_f = stop_f)
    # the budget's stop is a failure to converge, not an error
    out <- list(converged = FALSE, value = NA_real_, delta = pol$par,
                gradient = NULL, iterations = pol$iterations, passes = passes,
                residual = NA_real_,
                decrement = if (is.na(pol$decrement)) NA_real_ else pol$decrement / w_bar,
                message = if (spent) {
                  paste0("the solve used its ", budget, " passes")
                } else pol$message,
                error = if (!spent) pol$error)
    if (!isTRUE(pol$converged) || !is.null(pol$error) || !is.finite(pol$value)) {
      return(out)
    }
    r <- at(pol$par, within_budget = FALSE)
    out$converged <- !isTRUE(r$overflow) && !isTRUE(r$nonfinite)
    out$value <- r$objective
    out$gradient <- r$gradient
    out$passes <- passes
    out$residual <- residual(r$gradient[d_idx])
    out
  }
}

#' Runs mixed logit estimation
#'
#' Estimates a mixed logit model via simulated maximum likelihood.
#'
#' Two workflows are supported:
#' \describe{
#'   \item{Convenience}{Supply \code{data} and column names. Data preparation
#'     (\code{\link{prepare_mxl_data}}) and Halton draw generation
#'     (\code{\link{get_halton_normals}}) are handled automatically.}
#'   \item{Advanced}{Call \code{\link{prepare_mxl_data}} and
#'     \code{\link{get_halton_normals}} yourself, then pass the results via
#'     \code{input_data} and \code{eta_draws}.}
#' }
#'
#' \strong{Cross-section vs panel.} With \code{person_col}, each decision
#' maker \eqn{n} draws one taste vector \eqn{\beta_n} from the mixing
#' distribution \eqn{f(\beta \mid \theta)} and keeps it in all of their choice
#' situations \eqn{t = 1, \dots, T_n}. The likelihood integrates the product
#' of their conditional logit probabilities (Revelt and Train 1998),
#' \deqn{L_n(\theta) = \int \prod_{t=1}^{T_n} P_{nt}(j_{nt} \mid \beta)
#'   f(\beta \mid \theta) \, d\beta,}
#' simulated with \code{S} draws per decision maker, so repeated choices
#' speak to each decision maker's tastes, and
#' \code{\link{conditional_tastes}} recovers what they reveal. Without
#' \code{person_col} (the default), each choice situation is an independent
#' draw from the mixing distribution: \eqn{L_i(\theta) = \int P_i(j_i \mid
#' \beta) f(\beta \mid \theta) \, d\beta}. That is the right model when tastes
#' are redrawn in every situation (or each decision maker chooses once). On
#' panel data with stable tastes it is a composite (pseudo-) likelihood: it
#' still targets the population mixing distribution, but it ignores the
#' within-person correlation of choices, so it is less efficient, its
#' standard errors must be clustered by decision maker (\code{cluster_col}),
#' and its log-likelihood, AIC and BIC are not comparable with those of the
#' panel fit.
#'
#' @param data Data frame containing choice data (convenience workflow).
#'   Mutually exclusive with \code{input_data}.
#' @param id_col Name of the column identifying choice situations.
#' @param alt_col Name of the column identifying alternatives.
#' @param choice_col Name of the column indicating chosen alternative (1/0).
#' @param covariate_cols Vector of column names for fixed covariates; \code{NULL}
#'   where every coefficient is random. None
#'   may take a name the model gives its parameters, or prints for them in
#'   \code{summary()}: \code{L_<i><j>} and \code{Sigma_<i><j>}, with
#'   \code{use_asc = TRUE} \code{ASC_<label>}, and with
#'   \code{rc_mean = TRUE} \code{Mu_<variable>} and, for a log-normal
#'   coefficient, \code{exp(Mu_<variable>)}.
#' @param random_var_cols Vector of column names for random coefficients.
#' @param input_data List output from \code{\link{prepare_mxl_data}} (advanced
#'   workflow). Mutually exclusive with \code{data}. Its weights must be
#'   finite and strictly positive and its \code{X} and \code{W} finite, which
#'   \code{prepare_mxl_data()} ensures; the fit checks them again, in case the
#'   object was edited, before it first evaluates the likelihood (integer64
#'   weights are converted to double).
#' @param eta_draws Array of shape K_w x S x U with standard normal draws, one
#'   K_w x S block per likelihood unit: U is the number of decision makers
#'   when \code{input_data} was prepared with \code{person_col}
#'   (\code{length(input_data$Ti)}), and the number of choice situations
#'   otherwise. Required for the advanced workflow, where its values must be
#'   finite; auto-generated from \code{S} in the convenience workflow.
#'   Post-hoc methods (\code{vcov(fit, type = )}, \code{\link{wesml_vcov}},
#'   \code{\link{conditional_tastes}}, prediction)
#'   regenerate the Halton draws \code{\link{get_halton_normals}} builds from
#'   the recorded draw count, so build \code{eta_draws} with it for them to
#'   reproduce the estimation draws.
#' @param S Integer number of Halton draws per decision maker, or per choice
#'   situation without \code{person_col} (convenience workflow only). Default
#'   100.
#' @param rc_dist Integer vector indicating the distribution of each random
#'   coefficient (0 = normal, 1 = log-normal), one entry per column of
#'   \code{random_var_cols}. Where the preparation drops columns that vary
#'   within no choice situation (without an outside option), the entries
#'   follow the kept columns: those columns cancel from the likelihood. Where
#'   it drops a column as collinear with the others, their coefficients absorb
#'   its coefficient, so their distributions could differ from those asked
#'   for; an entry for every column of \code{random_var_cols} is then an
#'   error, and \code{rc_dist} takes one entry per column kept. One entry per
#'   column of \code{input_data$W} is read as it is, as is an
#'   \code{input_data} whose \code{W} no longer has the columns the
#'   preparation kept. But where the preparation kept a column that its
#'   collinearity check would have dropped, \code{W} has other columns, or
#'   another order, than the check alone would leave
#'   (\code{\link{prepare_mxl_data}} says when): an entry of 1 that could then
#'   bind another column than the one meant is an error, which says how to
#'   order \code{random_var_cols}. Default: all normal.
#' @param rc_mean Logical indicating whether to estimate means for random
#'   coefficients.
#' @param rc_correlation Logical indicating whether random coefficients are
#'   correlated (convenience workflow). Ignored when \code{input_data} is used
#'   (taken from the prepared data).
#' @param use_asc Logical indicating whether to include alternative-specific
#'   constants: one per inside alternative with the outside option, otherwise
#'   one per alternative but the first (\code{outside_opt_label} when it is
#'   given, else the first label in \code{sort()} order, which for a factor
#'   is the first of its levels present), whose constant is normalized to 0.
#'   With \code{FALSE} the utilities have no constants, so alternatives
#'   differ only through their covariates. An alternative's constant has no
#'   finite maximum-likelihood estimate when the alternative is never chosen
#'   in the data, or is chosen in every choice situation that offers it (the
#'   likelihood keeps rising as the constant falls, or grows); when the
#'   outside option or the base alternative is never chosen, or chosen
#'   wherever it is offered, the other constants have none together. The fit
#'   then warns (class \code{choicer_unbounded_constants}) before the
#'   optimizer runs, naming them; a finite bound in the direction a constant
#'   diverges (\code{lower} for a never-chosen alternative's, \code{upper}
#'   for an always-chosen one's) holds it, and that alternative is not named
#'   (the outside option's and the base's cases, which move every constant
#'   together, are named whatever the bounds). It counts rows
#'   (\code{alt_mapping}), so an alternative listed twice in a choice
#'   situation can hide being chosen wherever it is offered.
#' @param theta_init Initial parameter vector in natural-scale units. If
#'   \code{NULL} (default), the start is in the columns' units: zero for the
#'   \eqn{\beta}, \eqn{\mu} and ASC blocks and the Cholesky factor's
#'   off-diagonal entries; on its diagonal, \eqn{L_{pp} = 1 / h_p} for a
#'   normal random coefficient, where \eqn{h_p} is the typical step of its
#'   column of \eqn{W}: the distance between its values for a column with two
#'   (a dummy: 1), the mean distance from a value that fills more than half of
#'   the column over the other rows (a mostly-zero column), and the standard
#'   deviation otherwise; a column with no variation starts at
#'   \eqn{L_{pp} = 1}. At the start, a step of \eqn{h_p} in the column then
#'   moves the utility by a random amount with standard deviation 1, whatever
#'   the column's units of measurement. A log-normal coefficient starts at
#'   \eqn{L_{pp} = 0.5}, the standard deviation of the logarithm of its random
#'   part, which has no units (that random part has median 1 in the column's
#'   units, so a log-normal covariate belongs in units where its coefficient is
#'   of order one). Where the default start falls outside
#'   \code{lower}/\code{upper}, it is moved to the nearest bound, with a
#'   message. A supplied \code{theta_init} follows the fit's parameters (the
#'   order of \code{coef()}) and is used as given, except that a parameter
#'   the identification check pins at 0 moves there, and those that absorb
#'   the pin move with it, which leaves every choice probability as it was.
#'   With
#'   \code{concentrate_out_asc = "profile_likelihood"} the constants start
#'   instead at the first inner solve's solution, from the log ratios of the
#'   alternatives' weighted chosen counts to the reference's (default start)
#'   or from \code{theta_init}'s constants.
#' @param lower,upper Optional parameter bounds for the optimizer, in
#'   natural-scale units (mapped to the optimizer's coordinates when
#'   \code{scale_vars != "none"}); \code{lower} must not exceed \code{upper},
#'   nor be \code{Inf} (nor \code{upper} \code{-Inf}). Each accepts three
#'   forms:
#'   \describe{
#'     \item{\code{NULL}}{(default) Unbounded (\code{-Inf}/\code{Inf}).}
#'     \item{Unnamed numeric vector of length \code{n_params}}{Full-length
#'       vector ordered exactly like \code{theta_init} (the nloptr-native form).
#'       An error where the preparation kept a column of
#'       \code{random_var_cols} that its collinearity check would have dropped
#'       (at the end of \code{W}) and the bounds would then bind other random
#'       coefficients than the ones meant: where they read the same in
#'       \code{W}'s order as in \code{random_var_cols}', they stand. Under a
#'       full factor, the Cholesky factor's row of a column after those that
#'       keep their places has the same entries on these columns in both
#'       orders, and they stand where they read the same in its row of each
#'       order. Its other entries mean other things in the two orders (its
#'       diagonal, unless the columns before it are the same in both), and
#'       take no bound.}
#'     \item{Named numeric vector}{Names must be a subset of the parameter
#'       names (\eqn{\beta} block: column names of \code{X};
#'       \eqn{\mu} block: \code{Mu_<col>} (if \code{rc_mean = TRUE});
#'       Cholesky block: \code{L_<i><j>} for \eqn{i \ge j}; ASC block:
#'       \code{ASC_<level>}). Unlisted parameters default to \eqn{\pm\infty}.
#'       This is the recommended form for typical use, e.g.
#'       \code{lower = c(L_11 = -5, L_22 = -5)} to clip Cholesky diagonals.
#'       \code{L_<i><j>} number the random coefficients the fit keeps, in
#'       \code{W}'s order, so where the preparation drops a column of
#'       \code{random_var_cols} (collinear, or varying within no choice
#'       situation), or moves one to the end of \code{W} (one its
#'       collinearity check would have dropped, kept back), bounds named by
#'       them are an error. So they are for a preparation saved by an
#'       earlier version whose names show such a drop: \code{W} names some
#'       of \code{random_var_cols}, in order, and \code{dropped_cols} the
#'       rest, or \code{random_var_cols} repeats a name. An
#'       \code{input_data} built by hand, or whose \code{W} gained or lost
#'       columns after the preparation, is taken as it is.}
#'   }
#' @param optimizer Optimizer to use: \code{"nloptr"} (default), \code{"optim"},
#'   or a custom function. See \code{\link{run_mnlogit}} for details. A custom
#'   function must keep to the \code{lower} and \code{upper} it is given: the
#'   variance takes a parameter that they pin as known.
#' @param control List of optimizer-specific control parameters. With
#'   \code{scale_vars} other than \code{"none"}, settings in parameter units
#'   apply to the scaled coordinates.
#' @param se_method Method for computing standard errors. One of
#'   \code{"hessian"} (default) for the analytical Hessian of the simulated
#'   log-likelihood, \code{"bhhh"} for the BHHH/outer-product-of-gradients
#'   (OPG) estimator, \code{"sandwich"} for the robust (Huber-White)
#'   variance \eqn{V = A^{-1} B A^{-1}} (bread \eqn{A} = weighted negated
#'   Hessian, meat \eqn{B} = weight-squared OPG), or \code{"cluster"} for the
#'   cluster-robust sandwich (requires \code{cluster_col} or a prepared
#'   \code{input_data} with a \code{cluster} field). Use \code{"sandwich"} for
#'   valid inference under choice-based / WESML weighting, where the
#'   inverse-Hessian and ordinary BHHH are invalid; it reduces to the usual
#'   robust variance under uniform weights. BHHH needs no second derivatives
#'   and so costs less than the Hessian. For both, the work per decision maker
#'   involves only the parameters that enter that decision maker's likelihood
#'   (the fixed coefficients, the random coefficients' means and Cholesky
#'   factor, and the constants of the alternatives they faced), so it does not
#'   grow with the number of alternatives in the data; the
#'   parameters-by-parameters matrix and its inversion do. BHHH may
#'   underestimate standard errors in finite samples or away from the
#'   optimum. Any of these variances can also be recomputed post hoc via
#'   \code{vcov(fit, type = )}. Without \code{person_col}, clustering repairs
#'   the inference, not the likelihood: the cross-sectional likelihood still
#'   treats each choice situation as an
#'   independent draw from the mixing distribution, and on panel data is a
#'   less efficient composite likelihood for the same taste distribution.
#'   With \code{person_col} the likelihood unit is the decision maker, so
#'   scores are per decision maker and
#'   \code{"sandwich"} is already robust to dependence across a decision
#'   maker's choice situations; \code{"cluster"} is then needed only for
#'   coarser groups (e.g. households or markets) that nest decision makers.
#' @param cluster_col Optional name of a column in \code{data} holding cluster
#'   labels for cluster-robust standard errors (e.g. a person id when the same
#'   decision maker contributes several choice situations to a
#'   cross-sectional fit). Must be constant within each \code{id_col}, and
#'   within each decision maker when \code{person_col} is used (clusters must
#'   nest decision makers). Supplying \code{cluster_col} without an explicit
#'   \code{se_method} selects \code{se_method = "cluster"}.
#' @param scale_vars How the optimizer's coordinates are scaled. The choice
#'   does not change the estimator; it changes how fast, and whether, the
#'   optimizer reaches the maximum. \code{"bhhh"} (default) scales each
#'   parameter by the inverse square root of the diagonal of the BHHH (outer
#'   product of gradients) matrix at the start values, rounded to a power of
#'   two, from one extra gradient pass, so that the BHHH diagonal, an estimate
#'   of the curvature, is near one at the start values in every coordinate: it
#'   reaches the constants and the Cholesky factor, whose curvatures can differ
#'   by orders of magnitude that no column scale reaches (the constants of
#'   large and small alternatives, say). A start near the estimates
#'   (\code{theta_init}) gives it a better diagonal. Where the diagonal is
#'   unusable (no finite, positive entry, as when the likelihood overflows at
#'   the start values), the parameters are left unscaled, with a message.
#'   \code{"none"} hands the optimizer the parameters as they are (the default
#'   in choicer 0.2.x). With \code{"sd"} (sample standard deviation),
#'   \code{"mad"} (\code{stats::mad}, i.e. 1.4826 \eqn{\times} median absolute
#'   deviation; SD-equivalent under normality) or \code{"iqr"}
#'   (\code{stats::IQR(x) / 1.349}; also SD-equivalent under normality), the
#'   optimizer works on the parameters the design would have with every column
#'   of \code{X} and \code{W} divided by the chosen scale; the constants keep
#'   their scale, the data are not divided, and the fit holds no scaled copy of
#'   them. Robust scales (\code{"mad"}/\code{"iqr"}) better capture the bulk
#'   for heavy-tailed columns where SD is dominated by outliers, but
#'   \code{stats::mad} can return zero when more than half of a column's
#'   entries are identical (e.g., a sparse 0/1 dummy) and will then trigger the
#'   same near-constant-column error as \code{"sd"}. The parameters of
#'   log-normal random coefficients (\code{rc_dist == 1}) keep their scale
#'   under these three, since the shifted log-normal parameterization does not
#'   admit a closed-form rescaling under multiplicative column scaling. With
#'   any choice but \code{"none"} (so by default), the optimizer, a custom one
#'   included, works in the scaled coordinates (\code{theta_init}, \code{lower}
#'   and \code{upper} are given in natural units and mapped), so settings in
#'   parameter units in \code{control} (nloptr's \code{xtol_abs}; optim's
#'   \code{parscale}, and \code{pgtol}, which then applies to the scaled
#'   gradient) apply to the scaled coordinates; \code{"none"} keeps the
#'   parameters' units. Coefficients are reported in natural units and the
#'   standard errors computed in them, from the information matrix
#'   equilibrated before it is inverted, whatever the choice, so, where the
#'   likelihood is well identified and every choice reaches its maximum,
#'   reported quantities do not depend on this choice beyond the optimizer's
#'   tolerance.
#' @param weights Optional weight vector (convenience workflow), one weight per
#'   choice situation in ascending-id order (see
#'   \code{\link{prepare_mxl_data}}). With \code{person_col}, situations are
#'   reordered by decision maker, so a positional vector is accepted only when
#'   that leaves the id order unchanged; otherwise supply
#'   \code{weights_col}. If \code{NULL},
#'   equal weights are used. All weights must be finite and strictly positive.
#'   With \code{person_col} they are decision-maker weights, constant within
#'   each decision maker: the objective is \eqn{\sum_n w_n \log L_n}.
#' @param weights_col Optional name of a column in \code{data} holding a per-row
#'   weight (constant within each choice situation, finite and strictly positive).
#'   Mutually exclusive with
#'   \code{weights}; the recommended way to pass WESML weights from
#'   \code{\link{sample_by_choice}} / \code{\link{wesml_weights}}, since
#'   alignment is by id rather than by position. Convenience workflow only. If
#'   \code{data} carries choice-based-sampling provenance (a
#'   \code{"choice_sampling"} attribute, as attached by
#'   \code{\link{sample_by_choice}} / \code{\link{wesml_weights}}) and neither
#'   \code{weights} nor \code{weights_col} is supplied, the recorded weight
#'   column is auto-detected and applied (with a message); if that column is
#'   absent the call errors rather than silently fitting an unweighted model
#'   under a WESML label. With \code{person_col} the weight must also be
#'   constant within each decision maker, and WESML is not supported:
#'   choice-based weights vary with the chosen alternative across a decision
#'   maker's situations, so they cannot weight the panel likelihood.
#' @param outside_opt_label (Convenience workflow.) The label of the outside
#'   option or of the base alternative, given in the class of the alternative
#'   column. With \code{include_outside_option = TRUE} it names the outside
#'   option's row of \code{alt_mapping}; rows of the data that carry it are
#'   kept, unlike in \code{prepare_mnl_data()}, as an inside alternative, so
#'   drop them first. Without the outside option it names the base
#'   alternative, coded first (with constants, its constant is normalized to
#'   0); it must be one of the alternatives, and \code{NULL} (the default)
#'   makes the first alternative in sort order the base.
#' @param include_outside_option Logical whether to include an outside option
#'   (convenience workflow).
#' @param draws Draw storage mode. One of \code{"store"} (default) or \code{"generate"}.
#'   \code{"store"} pre-materializes the full \eqn{K_w \times S \times U} Halton cube
#'   (\eqn{8 K_w S U} bytes), one block per likelihood unit (\code{U} decision
#'   makers with \code{person_col}, choice situations otherwise; existing
#'   behavior, exact reproducibility). It supports at most \eqn{2^{31} - 1}
#'   points (\eqn{S \times U}). \code{predict()}, \code{logsum()},
#'   \code{consumer_surplus()}, \code{elasticities()},
#'   \code{diversion_ratios()}, \code{blp()} and \code{gof()} (hence
#'   \code{summary()}'s fit statistics) integrate over one block per choice
#'   situation instead (see \code{\link{get_halton_normals}}). With up to 128
#'   random coefficients they form each block on the fly, in parallel, from
#'   the points \code{get_halton_normals(S, N, K_w)} would hold for the
#'   \eqn{N} choice situations, mapped by R's \code{qnorm()}, so they never
#'   hold that cube and have no limit on the number of points; with more,
#'   they build the cube. Their draws, and so their results, are the cube's,
#'   bit for bit where randtoolbox and choicer are compiled with the same
#'   floating-point contraction, as on CRAN's platforms (otherwise some of the
#'   underlying uniforms differ in their last bit, which moves those draws by
#'   at most a few parts in \eqn{10^9}, in the far tails); sums over choice
#'   situations are bit for bit at one thread, and at more threads vary in
#'   their last bits with the threads' order, as they always did.
#'   \code{blp()} may keep the draws it forms across its iterations, within
#'   its \code{keep_draws_bytes} (4 GiB by default), with either storage
#'   mode. In the convenience workflow, \code{run_mxlogit()} warns before it
#'   builds an estimation cube above 1 GiB: the cube is held while the model is
#'   fitted, and \code{vcov(type = )}, \code{\link{wesml_vcov}} and
#'   \code{\link{conditional_tastes}} rebuild it whole. \code{"generate"}
#'   computes each unit's draws on-the-fly in C++ from a stored seed, eliminating the O(U)
#'   cube; recommended for memory-constrained or large-N settings. With
#'   \code{scramble = "permuted"}, each base-\eqn{b} digit position in each
#'   dimension receives a seeded permutation shared across sequence indices.
#'   This is not Owen's nested-uniform scramble and does not carry standard
#'   randomized-QMC unbiasedness or error-estimation guarantees. Only supported
#'   in the convenience workflow.
#' @param seed Integer master seed for the on-the-fly generator. Used only when
#'   \code{draws = "generate"}. If \code{NULL} (default), a seed is drawn from R's
#'   RNG at call time (so \code{set.seed()} governs reproducibility). Ignored when
#'   \code{draws = "store"}.
#' @param scramble Scrambling mode for on-the-fly Halton draws. One of
#'   \code{"permuted"} (default) for seeded position-wise digit permutations or
#'   \code{"none"} for plain Halton (identity permutations). The historical value
#'   \code{"owen"} is accepted with a deprecation warning as an alias for
#'   \code{"permuted"}; the implementation is not Owen's nested-uniform scramble.
#'   \code{"none"} uses the points of the randtoolbox sequence, mapped to
#'   normals by choicer's own inverse normal CDF, which is within about
#'   \eqn{10^{-14}} of \code{qnorm()}: its draws agree with store mode's to
#'   that precision, not bit for bit. Simulation-draw
#'   sensitivity should be assessed by increasing \code{S} and, for
#'   \code{"permuted"}, varying \code{seed}. Used only when
#'   \code{draws = "generate"}.
#' @param keep_data Logical. If \code{TRUE} (default), stores prepared data in
#'   the returned object for post-estimation functions.
#' @param nloptr_opts Deprecated. Use \code{optimizer} and \code{control}
#'   instead.
#' @param person_col Optional name of the column in \code{data} identifying
#'   decision makers (respondents). When supplied, all choice situations of a
#'   decision maker share one draw of the random coefficients (panel
#'   likelihood); \code{id_col} must still identify choice situations uniquely
#'   across the data set: an id under two decision makers is an error, even
#'   where a missing or infinite value would drop it, and a choice situation
#'   whose decision maker is missing is dropped like one with any other
#'   missing value. That drop goes by id, so a shared id one of whose copies
#'   has no decision maker in any row is dropped whole rather than reported.
#'   \code{NULL} (default) makes each choice situation its own
#'   decision maker (cross-sectional likelihood). Convenience workflow only;
#'   in the advanced workflow pass \code{person_col} to
#'   \code{\link{prepare_mxl_data}}.
#' @param polish A Newton phase after the optimizer (see the section
#'   below): \code{"none"} (default) has none; \code{"newton"} steps on the
#'   analytic Hessian of the simulated log-likelihood, \code{"bhhh"} on the
#'   BHHH (outer product of the gradients) matrix, both with the fit's draws
#'   and weights.
#' @param polish_control List of settings of the Newton phase, any of
#' \code{max_iter} (20; 0 evaluates the decrement at the optimizer's solution
#' without stepping), \code{tol_decrement} (\eqn{10^{-8}}{1e-8}, in
#' log-likelihood units of weights with mean one: the decrement is taken
#' over the mean weight, so that the rule does not depend on the weights'
#' scale), \code{tol_step} (\eqn{10^{-12}}{1e-12}: a step
#' shorter than this, relative to the parameters' magnitudes plus their
#' scales in the optimizer's coordinates, stops the polish unconverged) and
#' \code{restart} (\code{TRUE}: run the optimizer and the polish once more from
#' a zero-variance plateau; see the section below).
#' @param concentrate_out_asc How the alternative-specific constants are
#'   estimated (see the section below). \code{"none"} (default): with the
#'   other parameters, by the optimizer. \code{"profile_likelihood"}: the
#'   optimizer moves the other parameters only, and at each of its points the
#'   constants are solved from their first-order condition; the estimator, and
#'   so the estimates and their standard errors, are the same, to the
#'   optimizers' tolerance. \code{"blp"}: the constants are held at the
#'   solution of the share equations, the model's shares on the estimation
#'   draws equal to \code{target_shares} (the sample's own shares by
#'   default), and the other parameters maximize the likelihood given them:
#'   a different estimator, with its own standard errors.
#' @param concentrate_control List of settings of the constants' inner
#'   solve. For \code{concentrate_out_asc = "blp"}: \code{max_iter} (1000
#'   evaluations of the shares per solve; the first may take four times as
#'   many), \code{tol_shares} (\eqn{10^{-12}}{1e-12}: the largest absolute
#'   log-share residual accepted) and \code{max_dense} (10000: the most
#'   constants whose share Jacobian is formed and factored densely). Otherwise
#'   any of \code{max_iter} (25 Newton steps per solve; the first, from
#'   the start values, may take four times as many), \code{tol_residual}
#'   (\eqn{10^{-10}}{1e-10}: the solve stops when every constant's score, and
#'   the reference's, is below it relative to its alternative's weighted
#'   chosen count plus the mean weight), \code{tol_decrement}
#'   (\eqn{10^{-12}}{1e-12}: or when the Newton decrement over the mean
#'   weight falls below it, in log-likelihood units of weights with mean one,
#'   so that neither rule depends on the weights' scale) and
#'   \code{max_dense} (10000: the most constants whose block of the
#'   information is formed and factored densely, more being an error before
#'   the draws; for \eqn{J}{J} constants a
#'   solve holds two \eqn{J \times J}{J x J} matrices, \eqn{8 J^2}{8 J^2} bytes
#'   each (0.8 GB at \eqn{J = 10^4}{J = 1e4}), besides the kernel's
#'   accumulators, and each Newton step factors one, about
#'   \eqn{J^3 / 3}{J^3 / 3} operations).
#' @param target_shares For \code{concentrate_out_asc = "blp"}: the shares the
#'   constants match, each inside alternative's share within its market (a
#'   group of alternatives that share choice situations), named by the
#'   alternatives' labels or in their order; with an outside option and one
#'   market, also \code{blp()}'s convention, the outside option's share first.
#'   NULL (default): the sample's own weighted shares, or a choice-based
#'   sample's population shares (its \code{Q}).
#' @param target_vcov For \code{concentrate_out_asc = "blp"} with
#'   \code{target_shares}: their sampling covariance, a positive
#'   semi-definite matrix over the inside alternatives in
#'   \code{target_shares}' order, or in the order of its row and column
#'   names when it has them, the alternatives' labels (for shares from
#'   \eqn{n} independent choices in a market, \eqn{(\mathrm{diag}(s) -
#'   s s') / n}{(diag(s) - s s') / n} on that market's block). NULL (default):
#'   the targets are exact.
#' @param identification What the fit does with parameters the data do not
#'   identify, found before the draws (see Identification below):
#'   \code{"warn"} (default) pins one parameter of each location dependence
#'   at 0, with a warning, where the ranges of the others let them absorb the
#'   pin, and stops where they may not; \code{"stop"} stops either way;
#'   \code{"none"} skips the check, and a model that is not identified is
#'   fitted as before: its information is singular, and its standard errors
#'   are \code{NA} or, where rounding or the draws' simulation error hides
#'   the singularity, finite and of no meaning. A spread dependence, and a
#'   lone column of zeros with an outside option, stop the fit under
#'   \code{"warn"} and \code{"stop"} alike.
#' @param identification_control List of settings of the check:
#'   \code{max_asc} (64, a whole number), the most constants for which the
#'   message of a singular information names its flat directions (from an
#'   eigendecomposition of the information, whose cost grows with the cube of
#'   the parameters' number). The check itself reads what the constants
#'   absorb alternative by alternative, whatever their number.
#' @section Newton phase (polish):
#' The polish does not change the estimator. From wherever the optimizer
#' stopped (at its tolerance or at \code{maxeval}), it finishes the climb to
#' a maximum, as a rule the one the optimizer approached, which first-order
#' methods such as L-BFGS reach slowly when curvatures differ by orders of
#' magnitude (thousands of constants, say), and certifies it. It converges
#' when the Newton decrement
#' \eqn{\nu = \frac{1}{2} g^\top C^{-1} g}{nu = g' C^-1 g / 2}, with \eqn{g}
#' the gradient and \eqn{C} the curvature on the parameters it moves, over
#' the mean weight (as if the weights had mean one, whatever their scale),
#' falls below \code{tol_decrement}. On a positive definite Hessian (of the
#' weights scaled to mean one),
#' \eqn{\sqrt{2\nu}}{sqrt(2 nu)} is the distance from the estimates to the
#' maximum of the log-likelihood's quadratic model in Hessian standard
#' errors: at the default \eqn{10^{-8}}{1e-8}, every linear combination of
#' the estimates lies within \eqn{1.4 \times 10^{-4}}{1.4e-4} of its standard
#' error of that maximum. BHHH is positive semi-definite everywhere and
#' cheaper per step, but converges linearly; where the Hessian \eqn{H} is
#' positive definite, its \eqn{\sqrt{2\nu}}{sqrt(2 nu)} is that distance in
#' the standard errors of the sandwich \eqn{H^{-1} B H^{-1}}{H^-1 B H^-1}
#' (the robust standard errors of an unweighted fit), but on its own it shows
#' a stationary point, not a maximum. \code{"bhhh"} needs at least as many
#' likelihood units as the parameters it moves.
#'
#' In a validation study on census- and claims-style designs (see
#' \code{news(package = "choicer")}), the default optimizer stopped within
#' \eqn{1.2 \times 10^{-4}}{1.2e-4} standard errors of the maximum, and
#' \code{polish = "newton"} after it certified that maximum at once, or in
#' one step, for at most 4% of the fit's time (modeled from the kernels'
#' calls), its Hessian then serving the variance. The certificate shows that
#' the estimates are at a maximum, not that it is the highest. Handing over to
#' Newton sooner (a small \code{maxeval}) saves time where the optimizer is
#' slow, at a risk. On the two claims-style designs, where the optimizer takes
#' 175 and 224 evaluations to stop on its own, hand-overs after 50 and 100
#' certified the same maximum in 50 to 62% of the time of the default fit and
#' its polish. Those after 25 stopped uncertified at the default
#' \code{max_iter} (20), with a warning; allowed 50 steps, one certified
#' another local maximum, 13.4 log-likelihood units lower, and the other did
#' not converge. For a reportable fit with many constants,
#' \code{polish = "newton"} after the optimizer's own stop is the recommended
#' check.
#'
#' Where the curvature is not positive definite the steps are damped
#' (Levenberg-Marquardt); they respect \code{lower}/\code{upper} and pass a
#' line search. The constants of inside alternatives without a finite
#' estimate (see \code{use_asc}) are held at the optimizer's values, and the
#' certificate concerns the other parameters given them. Where the base
#' alternative or the outside option is the one without, the other constants
#' diverge together, and the polish does not report convergence, unless the
#' reference is never chosen and the constants held or bounded above anchor
#' all the others, which stops their rise: each other constant's alternative
#' is offered in a choice situation that chooses an alternative whose
#' constant is held or bounded above, or one anchored so. A random coefficient
#' whose variance's local maximum is at zero drives its log-Cholesky diagonal
#' toward \eqn{-\infty} by Newton steps of \eqn{\frac{1}{2}}{1/2} to 1, each
#' shrinking the decrement by a factor of about \eqn{e}: \code{"newton"} may
#' certify a point where the variance is negligible but that diagonal, and
#' its standard error, depend on \code{tol_decrement}; \code{"bhhh"}, whose
#' curvature in that direction vanishes faster, comes to hold the diagonal
#' and stops unconverged. Such a point (a standard deviation below
#' \eqn{10^{-4}}{1e-4} of the default start's) can be a false stop: the first
#' derivative of a simulated likelihood in a standard deviation at zero is not
#' zero with finitely many draws, and where it is negative, zero is a local
#' maximum, often below a higher one. So the polish restarts once from there:
#' the optimizer and the polish again from the same point with those standard
#' deviations raised, a normal coefficient's to the default start's (one over
#' its column's typical step), a log-normal's to 1, in coordinates taken afresh.
#' The higher likelihood stands. On a stated-preference panel of 200 persons, 4
#' of 40 fits stopped so, 4.1 to 10.3 log-likelihood units below the maximum, and
#' the restart reached it in all 4. On composite fits of those data, 57 of 100
#' stopped so, and 54 of them then stood at or above the fit from the true
#' parameters; certified fits more than 0.01 below it fell from 47 to 6. On logit
#' data, whose variances are zero, 23 of 40 stopped so and all 23 ended at zero
#' again. Where a variance ends at zero the fit warns (class
#' \code{choicer_variance_plateau}), with or without a polish: the standard
#' error of that diagonal says nothing (a clustered one is of order one where
#' the Hessian's reads \eqn{10^4}{1e4}). The restart took 0.5 to 1 times the first
#' fit's time at the median and 2.4 at most, on the fits that stop there, and
#' where the first point stands the variance evaluates its matrix once more;
#' \code{polish_control = list(restart = FALSE)} turns it off. Under
#' \code{concentrate_out_asc = "profile_likelihood"} the fit warns without
#' restarting. A parameter without usable curvature (no
#' information at the point, or a curvature that has all but vanished, giving
#' a step more than 100 times its scale in the optimizer's coordinates) is
#' held for the step and stops the polish unconverged. Under
#' \code{scale_vars = "none"}, whose coordinates are the parameters' natural
#' units, those scales come from one BHHH pass at the optimizer's solution
#' (one gradient evaluation), so that a badly scaled column far from its
#' maximum is not held as if its curvature had vanished. The
#' standard errors are computed at the polished estimates, by
#' \code{se_method}. The polish evaluates its curvature at the point it
#' returns before it stops (unless it falls back to the optimizer's solution
#' after steps that ended worse, the curvature itself failed, or the start
#' could not be evaluated), so that matrix serves the variance whenever it is
#' the one
#' \code{se_method} needs, instead of being evaluated again: after
#' \code{"newton"}, the Hessian of \code{"hessian"} and the bread of
#' \code{"sandwich"} and \code{"cluster"}; after \code{"bhhh"}, the BHHH
#' matrix of \code{"bhhh"} (the sandwich's meat squares the weights, so it is
#' computed). Where it serves so, a polish that certifies the optimizer's
#' solution at once costs one evaluation of the log-likelihood and its
#' gradient and one factorization of the curvature more than the fit without
#' it.
#'
#' Each step costs a curvature evaluation and a line search. A smaller
#' \code{maxeval} (nloptr) or \code{maxit} (optim) in \code{control} hands
#' the polish a point sooner, but from farther away its steps are shortened
#' (and damped where the curvature is not positive definite), more of them
#' are needed (\code{max_iter} caps them), and they can lead to another local
#' maximum, as in the study above. That is why the polish is recommended after
#' the optimizer's own stop, although a sooner hand-over can be faster.
#' @section Profile likelihood of the constants (concentrate_out_asc):
#' With many alternatives the constants \eqn{\delta}{delta} are most of the
#' parameters. \code{concentrate_out_asc = "profile_likelihood"} maximizes the
#' profile log-likelihood
#' \eqn{\ell^*(\theta_c) = \max_\delta \ell(\theta_c, \delta)}{l*(theta_c) =
#' max_delta l(theta_c, delta)} over the other parameters \eqn{\theta_c}{theta_c},
#' so the optimizer works on those alone. The estimator does not change: the
#' profile's maximizer is the joint one, and the variance is the joint fit's,
#' computed at \eqn{(\hat\theta_c, \hat\delta)}{(theta_c_hat, delta_hat)}
#' from the full matrices. The full Hessian's inverse gives
#' \eqn{\theta_c}{theta_c} the inverse of the Schur complement
#' \eqn{H_{cc} - H_{c\delta} H_{\delta\delta}^{-1} H_{\delta c}}{H_cc - H_cd
#' H_dd^-1 H_dc}, the curvature of the profile; the inverse of
#' \eqn{H_{cc}}{H_cc} alone would treat the constants as known and
#' understate the standard errors. At each point the optimizer tries, the
#' constants solve their first-order condition: each alternative's weighted
#' chosen count equals its predicted count, the probabilities weighted by
#' each decision maker's posterior over the draws given their choices (not
#' the unconditional shares that BLP share matching equates). The solve takes
#' damped Newton steps on the constants' block of the information,
#' warm-started from the best point the optimizer has reached, and the
#' optimizer's gradient is the joint gradient at the solution (the envelope
#' theorem). The optimizer, its \code{control} and a custom optimizer see the
#' other parameters only. Where the constants cannot be solved at the start
#' values the fit stops there (class \code{choicer_profile_unconverged}; an
#' error inside that solve is reported as itself). A
#' later solve that does not converge is an overflow to the optimizer, which
#' then backtracks, and is counted; the fit warns (the same class) when such
#' solves come after the optimizer's best point, which may have stopped it,
#' or when the constants cannot be solved at its solution.
#'
#' Every constant needs a finite maximum-likelihood estimate: with an
#' alternative never chosen, or chosen wherever it is offered, or such a
#' reference (see \code{use_asc}), the fit stops before the draws (class
#' \code{choicer_unbounded_constants}). Bounds on the constants are an error
#' too; bounds on the other parameters go to the optimizer. The counts
#' do not reveal every such pattern (a group of alternatives chosen only
#' where nothing outside the group is offered, say): the constants then drift
#' as in a joint fit, and their standard errors are huge or missing.
#'
#' It is an expert option. Each of the optimizer's evaluations costs an inner
#' solve, whose Newton steps each take a pass of the constants' kernel (about
#' three gradient passes) and a dense factorization of their block. On the
#' study's census- and claims-style designs the profile reached the joint
#' fit's maximum, and ended closer to it, in 21 to 49 evaluations of the
#' optimizer, but at 1.8 to 4.3 times the joint fit's time (modeled from the
#' kernels' calls; the same range on the clock), L-BFGS in the default
#' coordinates needing 46 to 224 evaluations of the joint problem;
#' \code{polish = "newton"} certifies either.
#' @section Share-matching constants (concentrate_out_asc = "blp"):
#' \code{concentrate_out_asc = "blp"} holds the constants at the solution of
#' the share equations and maximizes the likelihood over the other parameters
#' \eqn{\theta_c}{theta_c} given them (Train and Winston 2007): at every
#' \eqn{\theta_c}{theta_c}, the constants \eqn{\delta(\theta_c)}{delta(theta_c)}
#' (unique where a solution exists, Berry 1994) make each inside
#' alternative's predicted share in its market equal its target, the
#' predicted share averaging the probabilities over the weighted
#' sample and over each decision maker's own estimation draws with equal
#' weights (unconditional shares, not the posterior-weighted counts of
#' \code{"profile_likelihood"}). It is a different estimator from maximum
#' likelihood. It coincides with it in the logit with the sample's shares as
#' targets, and with the maximum-likelihood fit's own predicted shares on its
#' estimation draws as targets; with external shares known more precisely
#' than the sample's it
#' can estimate the constants more precisely than maximum likelihood.
#'
#' The targets (\code{target_shares}) are each inside alternative's share
#' within its market, a market being a group of alternatives that share
#' choice situations (most data have one): with an outside option a market's
#' outside share is one minus its inside targets; without one, a market's
#' targets sum to one, and data with more than one market are an error, the
#' groups' constants having no common level. By default the targets are the
#' sample's own weighted shares, which the fit then reproduces, or, for a
#' choice-based sample (\code{\link{wesml_weights}}), its population shares
#' \code{Q}, taken as exact. The targets are checked before the draws by the
#' share inversion's rules (each alternative offered in some situation of
#' positive weight; each target below the weight of the situations that offer
#' it and, without an outside option, above that of the situations that offer
#' it alone; each market's outside share positive). The sample's own shares
#' must be attainable, checked on the exact chosen counts: an alternative
#' never chosen, or chosen wherever it is offered, a market where no one
#' chooses the outside option, or, without one, an alternative chosen only
#' where it is offered alone, is an error (class
#' \code{choicer_unbounded_constants}). The constants may not be bounded,
#' \code{polish} must be \code{"none"} (a Newton phase on the likelihood
#' would move the estimate to maximum likelihood's), and
#' \code{concentrate_control}'s \code{max_dense} (10,000) bounds their count.
#'
#' At each point the optimizer tries, the share inversion of \code{\link{blp}}
#' runs on the estimation draws to a log-share residual of
#' \code{tol_shares}, from the best point's constants advanced along the
#' implicit function's tangent; the optimizer's gradient adds the
#' implicit-function term, from one dense factorization of the share
#' Jacobian, and its objective is corrected to second order in the inner
#' solve's error (\code{fit$loglik} is the log-likelihood at the estimate). A
#' solve that does not converge is an overflow to the optimizer. One at the
#' start values stops the fit (an error inside that solve is reported as
#' itself); ones after the optimizer's best point, or at its solution, make
#' the fit warn. Both conditions have class \code{choicer_blp_unconverged}.
#' On the census- and claims-style designs of the profile likelihood's study
#' a fit took about as long as the profile likelihood's, half (census) to
#' two-thirds (claims) of it in the passes of the share Jacobian.
#'
#' The standard errors are the share-constrained estimator's, for every
#' \code{se_method}: the stacked equations of the score projected along the
#' share constraint and the share residuals, including the targets' sampling
#' error (the sample's: under \code{"hessian"} and \code{"bhhh"} the model's
#' variance of the chosen counts; \code{target_vcov} for supplied
#' targets, for shares from \eqn{n} independent choices in a market
#' \eqn{(\mathrm{diag}(s) - s s^\top)/n}{(diag(s) - s s')/n} on its block, not
#' its diagonal alone). Every type assumes correctly specified choice
#' probabilities; \code{"sandwich"} and \code{"cluster"} relax the
#' information equality (sampling weights, dependence within clusters), and
#' with targets other than the sample's over several markets each decision
#' maker, and each cluster, must lie in one market. In a Monte Carlo
#' (\code{vignette("mxl")}) exact targets cut the constants' standard
#' deviations to about half of maximum likelihood's, while targets estimated
#' from as many choices as the sample's made them noisier and moved the other
#' parameters toward zero (the largest bias 0.29 standard deviations, 0.13
#' with exact targets), the intervals still covering; fewer choices bias them
#' more.
#' \code{logLik()}, AIC and BIC are the likelihood at the constrained
#' estimate (likelihood-ratio tests between such fits are not
#' \eqn{\chi^2}{chi-squared}), \code{\link{conditional_tastes}}'s identities
#' do not hold, and \code{predict(type = "shares")} and \code{\link{blp}}
#' reproduce the targets (as shares of the whole sample,
#' \code{fit$share_targets$engine}) and the constants only on a
#' cross-section.
#' @section Identification:
#' The likelihood of each unit (a choice situation, or with
#' \code{person_col} a decision maker's situations) depends on the
#' parameters only through the law of its utility differences: their
#' location, linear in the fixed coefficients, the constants and the random
#' coefficients' means, and their spread, the covariance of the random
#' coefficients on the unit's own differences, which a unit reveals only for
#' combinations of the columns that vary within it. Before the draws, the fit
#' finds the combinations of the free parameters (those not pinned by
#' \code{lower == upper}) that leave every unit's location and spread as they
#' are: the null space of these two moments' Jacobian at a generic point of
#' the parameter space (deterministic, and the random-number stream is not
#' touched), from one pass over the design and a walk over the units. With
#' such a combination the integrated likelihood has no unique maximum. Fitted
#' all the same, the model's estimates are wherever the optimizer stops, and
#' its standard errors \code{NA} or, where rounding or the draws' simulation
#' error hides the singular information, finite and of no meaning.
#' \itemize{
#'   \item A location dependence: within every choice situation (in every
#'   row, with an outside option) a column is a combination of other columns
#'   (as \code{x} and \code{x + age} differ by \code{age}); or a column takes
#'   one value per alternative, so that the constants absorb it (it may add
#'   something that a situation's alternatives have in common, as the
#'   logarithm of price over income does where each product has one price);
#'   or a group of alternatives shares no choice situation with the rest,
#'   directly or through others, so that its constants have no common level
#'   with theirs. Along it the likelihood is exactly flat, whatever the
#'   draws, and any value of one of its parameters gives the same maximum if
#'   the others can absorb it. A dependence is exact where rounding can
#'   account for it: with each column scaled by a power of two to at most 1
#'   in magnitude, the combination's differences within situations are within
#'   64 units of the doubles' rounding (\eqn{2^{-52}}{2^-52}) of the values
#'   that they come from (more with many columns), each row against the
#'   largest values of its own situation, whichever alternative comes first,
#'   in the dependence's own columns (and those of any exact dependence that
#'   shares a column or a constant with it, as long as each of their
#'   combinations that leaves out one of those columns holds on the columns
#'   that it involves), in root mean square over the rows, so that no
#'   situation's values set another's allowance and no other column hides
#'   where it breaks; and within half of what its columns themselves vary.
#'   Before it is pinned, every row must hold it too, on its own: the
#'   combination of the row, less that of the row of its situation whose
#'   terms are smallest (with an outside option, alone) and less the two
#'   alternatives' levels (any levels that the constants could take, the same
#'   for every row), within those 64 units of the two rows' terms, each the
#'   column's value times its coefficient in the dependence, so that no
#'   other row's values hide where it breaks: not a large level common to
#'   one column, nor one situation's large values, nor one alternative's; and
#'   its constants (\code{fit$identification$aliases}) are levels that every
#'   row keeps so, up to the constants' own rounding, not those of the rows
#'   that first link the alternatives. Variation within that allowance counts
#'   as rounding, whatever its source: columns whose values near 1e15 vary by
#'   tens of units in their last place can show a dependence that the sources
#'   of their values do not have, which the fit treats as exact.
#'   The coefficients come from the pooled rows, accurate to the rounding of
#'   their largest values: where the rows break a dependence, its coefficients
#'   but the pinned parameter's are refitted on the rows themselves (a step of
#'   least squares, each row weighted by its own rounding, twice at most) and
#'   the rows read again. Where the dependence that the rows keep moves another
#'   pinned parameter (a constant: the rows leave the constants' levels free, so
#'   a refit can trade the dependence for its combination with another, or move
#'   a level by its rounding), it is read again with the other pins' constants
#'   held (each alternative's level one across its pairs; for a group of
#'   alternatives that shares no choice situation with the rest, the group's own
#'   level, which one of its constants sets, stays free where that constant is
#'   not pinned): as it is, and then what the other pins leave of it. Where the
#'   rows keep one, it is pinned; where they keep none, the dependence was the
#'   others' again, and what is left is identified by variation that the search
#'   took for rounding (a near dependence where that variation is small). Where
#'   the rows' reading changed the dependence so, or the pin's tests read it
#'   otherwise than the one the pin was chosen for (it moves a bounded constant
#'   that the other did not, say), the pin stands where its tests pass and it
#'   moves the dependence by more than 1e-3 of what it moves most, each move
#'   times its column's norm (a smaller move puts the coefficients that absorb
#'   the pin at scales that the fit does not reach from its start): at the
#'   parameter chosen, else at another of the dependence's parameters. A
#'   pin that the search chose, where the rows' reading leaves its tests
#'   as they were, is not held to that size: where it barely moves its
#'   dependence, the fit can fall short, from its start, of the maximum
#'   that the fit without the check reaches; started at that fit's estimates
#'   (\code{theta_init}), it reaches it, to the optimizer's tolerance. Where a
#'   dependence that the rows keep has no pin that passes, by these tests or by
#'   the search's, the pins are tried as they are with each dependence's moves
#'   below 1e-12 of its largest dropped (the rounding that the pooled factor and
#'   the refits leave on columns outside it, which can make a bounded column one
#'   that a pin would push past its bound), and then other parameters for all
#'   the dependences at once (64 sets at most, each with one or two pins moved),
#'   on the directions that the rows keep: the first set at which every pin
#'   passes so and the rows keep each dependence with the others' constants held
#'   is pinned. A pin moved off the parameter chosen, to another of its
#'   dependence's parameters or in a new set, never goes to a column whose
#'   values dwarf its variation where the search's reading of the dependences at
#'   the new pins takes its share for rounding (the other columns have a
#'   dependence of their own that the other dependences do not span), or where
#'   that reading cannot be made: the rows read such a share only up to the
#'   column's rounding, and the pin would leave the other columns' dependence
#'   free. The search's own first pins are not read so: it pins such a column
#'   first, whatever its share, so that the same data can stop with the
#'   columns in one order and pin such a column with them in another. Where no
#'   set passes, the fit stops before the draws, under \code{"warn"} too,
#'   saying why, as where no pin at 0 leaves the maximum where it is. The
#'   rows' reading keeps up to \eqn{2^{20}}{2^20} pairs of alternatives per
#'   dependence and takes up to 2e8 steps to find its levels;
#'   past either it has no verdict, and the fit pins nothing for that dependence
#'   and warns that the check could not decide (class
#'   \code{choicer_near_dependence}). The levels are found in
#'   double-double sums, about 106 bits: where alternatives are linked by rows
#'   whose terms span more than about \eqn{2^{100}}{2^100} (a column whose
#'   values span 30 orders of magnitude across situations), the smallest rows'
#'   breaks can be lost in the sums, and a dependence that only they break can
#'   pass. A row whose values are themselves the
#'   rounding of others breaks a dependence so (\code{(x + 1) - 1} is 0
#'   beside \code{x = 1e-17}) where the constants cannot take the difference,
#'   as without them; the fit then pins nothing and warns of a near
#'   dependence, as below. A dependence that needs a column whose part in it
#'   is below the pooled rows' rounding (a coefficient \eqn{2^{-48}}{2^-48}
#'   of the others', or a column whose variation one situation's large
#'   values dwarf) can go unfound: the fit pins nothing for it, as without the
#'   check (it may warn of a near dependence among the other columns), and
#'   its information matrix is singular, with the flat directions named. A
#'   column alone that varies within any situation is never exact: \code{1e15
#'   + k}, for \code{k} from 0 to 3, varies within situations by 3e-15 of its
#'   values and keeps its coefficient, with a warning (class
#'   \code{choicer_near_dependence}) that the utility differences carry its
#'   values' rounding, about 0.2 times what it adds to them; centered
#'   (\code{x - 1e15}), it carries none. Where the variation is itself
#'   rounding, as that of a variable constant within situations but computed
#'   through others (\code{(x + age) - x}), the warning says to leave the
#'   column out: no value per situation removes it. Next to columns that
#'   account for its variation it can be part of an exact dependence: \code{w
#'   = 1e15 + x1 - x2}, next to \code{x1} and \code{x2}, differs from
#'   \code{x1 - x2} within situations by the rounding of 1e15 alone, and is
#'   pinned. Where the warning on such a column's values remains (on a
#'   random coefficient, say), it says to leave the column out or to compute
#'   it again without its large common part, not to subtract a value per
#'   situation: that can keep the rounding, as variation, and the dependence
#'   would then no longer be seen. One whose differences are larger, but
#'   below 1e-7 of the columns' own variation (\code{x} and \code{x + age + 1e-9 * z}, say), is a near
#'   dependence: unless other columns account for that small variation (the
#'   limit above), the likelihood determines it through that variation
#'   alone. The fit pins nothing for it and warns (class
#'   \code{choicer_near_dependence}) under \code{"warn"} and \code{"stop"}
#'   alike: expect large standard errors and a slow fit.
#'
#'   Under \code{"warn"} the fit pins one parameter of an exact dependence at
#'   0 and warns (class \code{choicer_unidentified_specification}), naming
#'   what absorbs its effect; it reports it as \code{lm()} reports an aliased
#'   coefficient: estimate 0, standard error \code{NA}, marked
#'   \code{"pinned"} by \code{summary()}. It pins a random coefficient's mean
#'   before a fixed coefficient, a fixed coefficient before a constant, and a
#'   later column before an earlier one; but first the fixed coefficient or
#'   normal coefficient's mean of a column whose values dwarf its variation
#'   within situations (by a factor above \eqn{2^{32}}{2^32}). The fit
#'   computes the utilities from the values, so such a column's utilities
#'   carry the rounding of its values. Pinned at 0, a fixed coefficient takes
#'   the column out of them, and a normal coefficient's mean takes out all but
#'   its spread's part, which the unchecked fit has too; a log-normal mean
#'   leaves the column in, at a shift of 1. The pin of another parameter
#'   would move that parameter's effect onto the column's coefficient, where
#'   the rounding can swamp it. The fit takes no pin under which a moved
#'   effect would carry more than \eqn{2^{-20}}{2^-20} of it in rounding, and
#'   more than twice what it carried before, nor the pin of a log-normal mean
#'   whose column would keep more than \eqn{2^{-20}}{2^-20} of its effect in
#'   rounding. Where every pin of a dependence is refused, the fit stops, as
#'   where no pin at 0 leaves the maximum where it is (below), and warns on
#'   such a column's values. It says to leave the column out, or to compute
#'   it again from its sources without the large part that its values share
#'   within each situation, and then, where the fit would still stop, to pin
#'   a parameter by hand, or to drop the bounds where that would leave a pin
#'   (computed again, a column can be a combination of other covariates at
#'   its levels too, which \code{prepare_mxl_data()} drops, and its values'
#'   rounding can have hidden how it differs from them: where the fit still
#'   stops, its message names any pins that remain); it names every column
#'   whose rounding would swamp such a pin, in any dependence that the pinned
#'   parameter enters. It reads off the stored values whether computing the
#'   columns again would do, so the fit can still stop where it says that
#'   computing them again would do (as where the columns' sources are
#'   themselves nearly dependent). Of the pins by hand for the columns as they
#'   are, it offers those that pass the same tests of rounding: along the
#'   direction the pin moves where the fit's own pins of the other dependences
#'   then pass (among the first sets of them it tries), and otherwise in every
#'   dependence that the pinned parameter enters. With the pin taken, the fit
#'   checks again, and at such columns' rounding it can find a dependence that
#'   the pin leaves. A column with one value per alternative (a product
#'   characteristic in a cross-section of markets, say) has its mean effect in
#'   the constants: project the estimated constants on it, with instruments if
#'   it is endogenous (\code{vignette("mxl")}); \code{use_asc = FALSE}
#'   identifies it only by setting the constants to zero, a restriction to
#'   test.
#'
#'   The others absorb a pin only within their ranges: the bounds in
#'   \code{lower} and \code{upper}, and the positive numbers for a log-normal
#'   coefficient, whose shift \eqn{\exp(\mu)}{exp(mu)} is what enters the
#'   location (pinned at 0, its mean \eqn{\mu}{mu} puts the shift at 1). With
#'   a fixed coefficient \eqn{\beta \le 0}{beta <= 0} and a log-normal one on
#'   the same column, their joint effect \eqn{\beta + \exp(\mu)}{beta +
#'   exp(mu)} takes any value, but only positive ones at \eqn{\beta = 0}{beta
#'   = 0} and none above 1 at \eqn{\mu = 0}{mu = 0}. So the fit pins a
#'   parameter whose range has an end before one that can take any value
#'   (after such a column's fixed coefficient or normal mean). It
#'   lets a parameter with an end absorb a pin only where the pin moves it
#'   away from that end whatever the estimates, which takes a pin at the
#'   pinned parameter's own bound of 0. Where no pin at 0 leaves the maximum
#'   where it is, the fit stops and says how to pin one of the parameters by
#'   hand, and to drop the bounds where that would leave a pin. Whether a pin
#'   by hand leaves the maximum where it is depends on its value and, where
#'   the fit stops on several dependences, on the pins taken together: the
#'   others still absorb it only within their ranges, and pins together can
#'   move an effect onto a column whose rounding swamps it.
#'
#'   A fit with such pins records the directions they remove in
#'   \code{fit$identification$aliases}. None of the coefficients that one of
#'   them moves has a value of its own, the pinned one or those that absorb
#'   it: \code{\link{wtp}} and \code{\link{consumer_surplus}} stop at such a
#'   price, \code{wtp()} is \code{NA} for such an attribute, and
#'   \code{elasticities()} and \code{\link{conditional_tastes}} warn. Choice
#'   probabilities do not depend on the pin in the estimation data. In other
#'   data the dependence may not hold: changing a product characteristic whose
#'   effect is in the constants then predicts no change, whatever its effect,
#'   and \code{predict()}, \code{\link{logsum}} and
#'   \code{consumer_surplus()} warn, measuring each pair of rows' break
#'   against the values that the two combine (the largest over a situation's
#'   pairs), so that no other row's values hide it; the constants' levels
#'   are allowed their rounding. Without an outside option the direction also moves all
#'   of a situation's utilities by one amount (with \code{x + age},
#'   \code{age} times the pin's move), which the choices do not determine:
#'   \code{logsum()} and \code{consumer_surplus()} warn where \code{newdata}
#'   changes it, since a welfare change from the estimation data then depends
#'   on the pin, and \code{consumer_surplus()} also where \code{newdata}'s
#'   weights change that amount's weighted mean, which the mean consumer
#'   surplus moves with (each situation's amount read on its row of the
#'   smallest terms).
#'   \item A spread dependence: a combination of the covariance's entries
#'   that no unit reveals, such as the correlation of two random coefficients
#'   whose columns never vary within the same choice situation of a
#'   cross-section (a panel whose decision makers meet both kinds of situation
#'   reveals it), or the covariance of a random intercept for every
#'   alternative, whose differences have fewer covariance entries than the
#'   intercepts have parameters. The integrated likelihood is flat along it.
#'   The simulated one is not: another Cholesky factor gives the same draws
#'   other values, so at a given number of draws the log-likelihood moves by
#'   simulation error, which an optimizer can climb. A normalization of the
#'   covariance can restrict the model, so the fit does not choose one. It
#'   stops before the draws, naming the combination of
#'   \eqn{\Sigma}{Sigma}'s entries and the changes that identify the
#'   covariance: to leave a column out of \code{random_var_cols}, to use a
#'   diagonal Cholesky factor, or to pin entries of the factor with
#'   \code{lower} and \code{upper}. A pin can also make such a dependence.
#'   Random coefficients on columns that are nearly collinear within every
#'   situation, beyond rounding as above, leave their covariance free with a
#'   warning (class \code{choicer_near_dependence}). So does a combination
#'   of \eqn{\Sigma}{Sigma}'s entries that the units reveal only by a small
#'   weight, beyond the rounding of their differences: binary situations
#'   whose differences of \code{(w1, w2)} are \code{(1, 0)}, \code{(0, 1)}
#'   and \code{(1, e)} reveal \eqn{\Sigma_{11}}{Sigma_11},
#'   \eqn{\Sigma_{22}}{Sigma_22} and \eqn{\Sigma_{11} + 2e\Sigma_{21} +
#'   e^2\Sigma_{22}}{Sigma_11 + 2e Sigma_21 + e^2 Sigma_22}: with
#'   \code{e} at \eqn{2^{-43}}{2^-43} the fit warns, and at
#'   \eqn{2^{-44}}{2^-44}, a weight \code{2e} of 1.1e-13, within the
#'   rounding of the differences, it stops. Where a column's values dwarf
#'   its variation within situations, the units' differences read it as
#'   they would the column centered within situations, which the model
#'   cannot tell from it: a random coefficient on \code{1e15 + k} is
#'   identified, alone or next to others, with the warning above. Where such
#'   a column is part of a dependence among the spreads (\code{w1 = 1e15 +
#'   x} next to \code{w2 = x}, say), the fit stops, and the warning says to
#'   leave the column out or to compute it again: centered, it can keep its
#'   rounding as variation, from which the fit would then read the spreads,
#'   with no warning of the dependence. The rounding that the check allows
#'   for in a unit's differences grows with the values of all its columns
#'   at once, and it can hide directions of \eqn{\Sigma}{Sigma} that the
#'   units reveal: the fit then stops where the unchecked fit would run.
#'   That takes columns whose values exceed their variation within
#'   situations many times over, though by less than \eqn{2^{32}}{2^32}
#'   (beyond which the differences read them centered): by about 1e9 with
#'   24 to 40 random coefficients, and 1e8 with 80 to 96, on cross-sections
#'   of about 0.4 situations of three alternatives per entry of
#'   \eqn{\Sigma}{Sigma} (panels, and more situations, hold out further);
#'   or, next to two columns that nearly depend on each other within
#'   situations, by far less: about 1e6 to 1e7 for one such column and a
#'   dependence to 1e-3 of their variation, sooner as the dependence is
#'   closer and such columns more (1e4 for three at 1e-4, 1e3 for twenty at
#'   1e-3). Without an outside option, a column computed without the part
#'   that its values share within situations (its situation's mean, say)
#'   gives the same model and carries no such rounding. With one, where
#'   values count as they are, such columns nearly depend on each other
#'   through their levels: three of them, 1e6 times their variation, stop a
#'   fit of 12 random coefficients (1e8, of 6).
#'   With a diagonal entry of a full factor pinned so low that its coefficient
#'   has no spread of its own (an effect on utility below about 1e-7), the
#'   entries below it only add to the variances that their own rows already
#'   give, and the fit stops.
#'   \item With an outside option, a column of zeros enters no utility: the
#'   fit stops, whatever the coefficient's distribution.
#'   \item Next to a log-normal coefficient a unit's law is not its two
#'   moments. It takes from \eqn{\Sigma}{Sigma} the entries among the
#'   log-normal coefficients that the unit's differences involve, their
#'   covariances with the combinations of normal ones that vary within it,
#'   and these combinations' covariance. A direction that moves none of them,
#'   in any unit, is a spread dependence. One that moves some and leaves the
#'   two moments as they are passes, with a message: the log-normal's shape
#'   can identify what they do not. Its standard errors say how well it does.
#' }
#' A pass does not prove that the choices identify the model. It says that,
#' near a generic value of the parameters, every change of the free ones moves
#' the law of some unit's utility differences to first order, which
#' identification requires. It does not say that the choice probabilities
#' move with it: in a cross-section of binary situations with no location
#' effect, a random utility difference symmetric around zero gives each
#' alternative probability one half at any spread. Nor does it speak of
#' particular values, such as a spread of zero, or of precision, which the
#' standard errors measure.
#'
#' A fit records the parameters pinned by \code{lower == upper}, its own and
#' the check's, and inverts the information of the free ones: the pinned
#' rows and columns of \code{vcov()} are \code{NA}, \code{summary()}'s
#' covariance entries and \code{\link{wtp}} take them as known, and
#' \code{logLik()}'s degrees of freedom do not count them. Without
#' pins the variance is unchanged. A singular information's message, with or
#' without the check, names its flat directions, one parameter to pin in
#' each (at most \code{max_asc} constants). The walk over the units stops as
#' soon as the units read identify all that the pooled design can: a model
#' that is identified reads few. One whose spread they do not identify can
#' read them all, at two values of the parameters and for the changes it
#' tries, before it stops: at one thread, with two or three random
#' coefficients, 0.8 seconds a million units of one row (a cross-section's
#' situations with one inside alternative and an outside option, say) and 3
#' to 7 seconds a million units of two to ten rows.
#' @returns A \code{choicer_mxl} object (inherits from \code{choicer_fit}).
#'   Standard S3 methods available: \code{summary()}, \code{coef()},
#'   \code{vcov()}, \code{logLik()}, \code{AIC()}, \code{BIC()},
#'   \code{nobs()}. A panel fit (\code{person_col}) also carries
#'   \code{n_persons}, the number of decision makers; \code{nobs()} remains
#'   the number of choice situations, which is also the \eqn{n} in BIC's
#'   \eqn{\log n} penalty. A fit with parameters pinned by
#'   \code{lower == upper} carries \code{pinned}, their positions named by
#'   parameter; one in which the identification check found something,
#'   \code{identification}: \code{pinned} (the parameters it pinned),
#'   \code{aliases} (for each, the changes along which the likelihood is
#'   flat, 1 for the pinned one: of a coefficient, of a constant and, for a
#'   log-normal coefficient's mean, of \eqn{\exp(\mu)}{exp(mu)}; where
#'   another's would then be beyond the doubles' range, the largest is 1),
#'   \code{scaled} (the same directions in the columns' own units:
#'   \code{unit}, each parameter's power of two, \code{aliases}, the changes
#'   of each effect times \eqn{2^{unit}}{2^unit}, 1 for the pinned one and
#'   finite whatever the units, and \code{tau}, the rounding allowed) and \code{undetermined} (those that rest on a log-normal
#'   coefficient's shape); one fitted with a \code{max_asc} other than 64,
#'   \code{identification_control}. \code{logLik()}'s degrees of freedom,
#'   and AIC and BIC, count the parameters estimated, not those pinned;
#'   \code{coef()} and \code{n_params} keep them all. The variance is
#'   computed once the optimizer has
#'   stopped. If that step fails with an error (the kernels' memory check,
#'   see \code{\link{set_num_threads}}, say), the fit returns its estimates
#'   without it (\code{vcov} \code{NULL}, \code{NA} standard errors, the
#'   error's message in \code{variance_error}) and warns, naming the
#'   \code{vcov(fit, type = )} that computes the variance later from a fit
#'   that keeps its data (\code{keep_data = TRUE}); the memory check's message
#'   names the threads that fit or how to lift its limit. With \code{polish},
#'   \code{fit$optimizer$polish} records the Newton phase: \code{method},
#'   \code{converged}, \code{iterations} (steps taken) and \code{damped},
#'   \code{decrement} (over the mean weight; \code{NA} where the curvature
#'   on the parameters moved was not positive definite) and \code{lambda}
#'   (its damping) at the last
#'   curvature evaluated, \code{message} (why it stopped),
#'   \code{evaluations} (of the objective and the curvature), \code{active},
#'   \code{held} and \code{flat} (the parameters on a bound, held, and left
#'   out of the last steps for want of usable curvature), \code{improvement}
#'   (the log-likelihood gained), \code{error}, \code{elapsed_time} (the
#'   polish's seconds, which \code{fit$optimizer$elapsed_time} includes), and
#'   \code{optimizer}, the optimizer's own \code{convergence},
#'   \code{message}, \code{iterations} and \code{elapsed_time}. Where the
#'   polish restarted from a zero-variance plateau (see the section), the
#'   record, of the point that stands, also has \code{restart}:
#'   \code{parameters}, \code{adopted}, \code{gain} (the log-likelihood
#'   gained by the restart, negative where it ended lower), \code{converged},
#'   \code{optimizer_iterations} and \code{polish_iterations} (the restart's),
#'   \code{error} and \code{elapsed_time}. A converged
#'   polish sets \code{convergence} to the optimizer's success code (1 for
#'   nloptr, 0 for optim and a custom optimizer) and leads \code{message}
#'   with its verdict; otherwise both keep the optimizer's, the polish's
#'   reason appended to the message. A polish that stops with an error (the
#'   Hessian's memory check, say) keeps its last accepted point and warns
#'   (class \code{choicer_polish_failed}). An optimizer that reports a failure
#'   (nloptr's negative codes, such as \code{NLOPT_FAILURE} where L-BFGS's line
#'   search gives up, and optim's 10, 51 and 52) may have returned its start
#'   values or stopped at the maximum, which its code cannot tell. Without a
#'   polish, a Newton phase of no steps then checks its point:
#'   \code{fit$optimizer$polish} records it (\code{iterations} 0), and a point
#'   it certifies takes the success code as above; under
#'   \code{concentrate_out_asc = "blp"}, which takes no polish, the outer
#'   decrement below \code{polish_control}'s \code{tol_decrement} does, in the
#'   outer objective's own curvature (below). A point
#'   nothing certified keeps the failure code and warns (class
#'   \code{choicer_optimizer_failed}). So too an optimizer stopped at its cap,
#'   whoever set it (nloptr's 5, \code{maxeval}, and 6, \code{maxtime}; optim's
#'   1, \code{maxit}; no custom optimizer): the same check reads its point (a
#'   pass of the Hessian that the variance reuses except under
#'   \code{se_method = "bhhh"}; under \code{"blp"}, the outer decrement), and a
#'   point nothing certified keeps its code and warns (class
#'   \code{choicer_optimizer_capped}), giving the Newton decrement where the
#'   Hessian is positive definite, roughly the log-likelihood still to gain under
#'   weights of mean one.
#'   \code{suppressWarnings(classes = "choicer_optimizer_capped")} silences a
#'   deliberate short run. With
#'   \code{concentrate_out_asc = "profile_likelihood"}, \code{fit$optimizer}
#'   describes the optimizer over the other parameters, and
#'   \code{fit$optimizer$concentration} records the inner solves:
#'   \code{method}, \code{evaluations} (the optimizer's calls of the
#'   profile, the start's and the cached point's included; the optimizer's own
#'   count is \code{fit$optimizer$iterations}), \code{solves},
#'   \code{failed} (solves at the points the optimizer tried that did not
#'   converge; the final solve, at its solution, is reported below),
#'   \code{inner_iterations} (Newton steps), \code{passes} (of the
#'   constants' kernel), \code{max_residual} (the largest relative score of
#'   the constants at a converged solve, above \code{tol_residual} where the
#'   decrement stopped the solve), \code{residual} and \code{decrement} (over
#'   the mean weight; NA where the residual rule stopped the solve) at the
#'   profile's solution, before any polish, and \code{elapsed_time} (the
#'   optimizer's seconds, its solves and the first one included, as in
#'   \code{fit$optimizer$elapsed_time} without a polish). Failed solves after
#'   the optimizer's best point, and a failed solve at its solution, are
#'   reported in the warning and appended to \code{fit$message}.
#'   With \code{concentrate_out_asc = "blp"}, \code{fit$share_targets}
#'   holds the targets: \code{source} (\code{"sample"}, \code{"supplied"}
#'   or \code{"wesml"}), \code{shares} (each inside alternative's target
#'   within its market, named by label), \code{market} (each inside
#'   alternative's market, the markets numbered by their smallest codes),
#'   \code{market_weight} (each market's weight), \code{vcov}
#'   (\code{target_vcov} in the alternatives' order, or \code{NULL}), and
#'   the share inversion's \code{engine} targets, the free constants'
#'   target \code{counts} and each likelihood unit's market
#'   (\code{unit_market}); it is \code{NULL} on other fits. Its
#'   \code{fit$optimizer$concentration} records \code{method},
#'   \code{evaluations}, \code{solves} and \code{failed} as the profile
#'   likelihood's do, \code{inner_iterations} (evaluations of the shares),
#'   \code{jacobians} (passes of the share Jacobian, one per solve whose
#'   share inversion converged), \code{max_residual} (the largest log-share
#'   residual of a converged solve) and \code{residual} (at the estimate),
#'   \code{lambda} (\eqn{C_\delta^{-1} g_\delta}{C_d^(-1) g_d} at the
#'   estimate, by constant, \eqn{C_\delta}{C_d} the Jacobian of the weighted
#'   predicted counts in the constants and
#'   \eqn{g_\delta}{g_d} the gradient of the negated log-likelihood in the
#'   constants: the derivative of the negated log-likelihood with respect to
#'   each free constant's target count, positive where the micro data would
#'   put that alternative's share below its target), \code{decrement}
#'   (\eqn{g^\top \tilde I^{-1} g / 2}{g' It^(-1) g / 2} over the mean
#'   weight, \eqn{g}{g} the total gradient in \eqn{\theta_c}{theta_c} and
#'   \eqn{\tilde I}{It} the curvature along the share constraint, from the
#'   fit's variance: the BHHH matrix's under \code{se_method = "bhhh"};
#'   \code{NA} without a variance, or where that curvature is not positive
#'   definite. Where the optimizer reports a failure or stops at its cap, it
#'   is the decrement in the outer objective's own Hessian whatever \code{se_method}, from central
#'   differences of the outer gradient, two solves of the constants per
#'   continuous parameter: \eqn{\tilde I}{It} omits the constants' score times
#'   the curvature of the constants in \eqn{\theta_c}{theta_c}, a score that is
#'   not zero where the shares match (the share equations average the choice
#'   probabilities over the draws, the score weights each draw by its
#'   posterior), so it can be positive definite at a minimum, and the BHHH
#'   matrix is positive semidefinite at any point) and \code{elapsed_time}.
#' @references Revelt, D. and Train, K. (1998). Mixed logit with repeated
#'   choices: households' choices of appliance efficiency level.
#'   \emph{Review of Economics and Statistics} 80(4), 647-657.
#'
#'   Train, K. E. and Winston, C. (2007). Vehicle choice behavior and the
#'   declining market share of U.S. automakers. \emph{International Economic
#'   Review} 48(4), 1469-1496.
#'
#'   Berry, S. (1994). Estimating discrete-choice models of product
#'   differentiation. \emph{RAND Journal of Economics} 25(2), 242-262.
#' @seealso \code{\link{conditional_tastes}}, \code{\link{run_hmnlogit}} (the
#'   hierarchical Bayes counterpart), \code{\link{set_num_threads}} (threads
#'   and the memory check of the compiled routines),
#'   \code{vignette("mxl")} (many alternatives: constants, convergence and
#'   standard errors)
#' @inheritSection prepare_mxl_data Covariates that vary within no choice situation
#' @inheritSection prepare_mnl_data Column names
#' @inheritSection prepare_mnl_data Missing and non-finite values
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 100; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), w1 = rnorm(.N), w2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#'
#' fit <- run_mxlogit(
#'   data = dt, id_col = "id", alt_col = "alt", choice_col = "choice",
#'   covariate_cols = "x1", random_var_cols = c("w1", "w2"), S = 50L
#' )
#' summary(fit)
#' }
#' @importFrom nloptr nloptr
#' @export
run_mxlogit <- function(
    data = NULL,
    id_col = NULL,
    alt_col = NULL,
    choice_col = NULL,
    covariate_cols = NULL,
    random_var_cols = NULL,
    input_data = NULL,
    eta_draws = NULL,
    S = 100L,
    rc_dist = NULL,
    rc_mean = FALSE,
    rc_correlation = FALSE,
    use_asc = TRUE,
    theta_init = NULL,
    lower = NULL,
    upper = NULL,
    optimizer = NULL,
    control = list(),
    se_method = c("hessian", "bhhh", "sandwich", "cluster"),
    scale_vars = c("bhhh", "none", "sd", "mad", "iqr"),
    weights = NULL,
    outside_opt_label = NULL,
    include_outside_option = FALSE,
    draws       = c("store", "generate"),
    seed        = NULL,
    scramble    = c("permuted", "none", "owen"),
    keep_data = TRUE,
    nloptr_opts = NULL,
    weights_col = NULL,
    cluster_col = NULL,
    person_col = NULL,
    polish = c("none", "newton", "bhhh"),
    polish_control = list(),
    concentrate_out_asc = c("none", "profile_likelihood", "blp"),
    concentrate_control = list(),
    target_shares = NULL,
    target_vcov = NULL,
    identification = c("warn", "stop", "none"),
    identification_control = list()
) {
  cl <- match.call()

  se_method_default <- missing(se_method)
  se_method <- match.arg(se_method)
  if (!is.null(cluster_col) && se_method_default) se_method <- "cluster"
  scale_vars <- match.arg(scale_vars)
  polish <- match.arg(polish)
  polish_control <- .polish_control(polish_control, restart = TRUE)
  concentrate_out_asc <- match.arg(concentrate_out_asc)
  concentrate_control <- .concentrate_control(concentrate_control,
                                              concentrate_out_asc)
  identification <- match.arg(identification)
  identification_control <- .identification_control(identification_control)
  # The concentration of the constants, by method. "profile_likelihood"
  # maximizes over them at every value of the other parameters (an inner
  # Newton solve of their first-order condition: observed counts equal to
  # posterior-weighted predicted counts), which leaves the estimator
  # unchanged, and differentiates the profile by the envelope theorem.
  # "blp" holds them at the solution of the share equations instead (Berry,
  # Levinsohn and Pakes 1995), which changes the estimator: the share
  # inversion on the estimation's draws (a panel fit's per decision maker)
  # to a tight tolerance (Dube, Fox and Su 2012); the outer gradient with the
  # implicit-function term -C_c' C_d^{-1} g_d, since the shares' solution
  # does not set the likelihood's score of the constants to zero; and the
  # share-constrained (micro-BLP) estimator's variance (.mxl_blp_solver(),
  # .blp_vcov()).
  profile <- identical(concentrate_out_asc, "profile_likelihood")
  blp <- identical(concentrate_out_asc, "blp")
  if (!blp && (!is.null(target_shares) || !is.null(target_vcov))) {
    stop("`target_shares` and `target_vcov` are the targets of ",
         "concentrate_out_asc = \"blp\".", call. = FALSE)
  }
  draws   <- match.arg(draws)
  scramble <- match.arg(scramble)
  if (identical(scramble, "owen")) {
    warning("scramble = \"owen\" is a deprecated alias for ",
            "scramble = \"permuted\". The implemented position-wise digit ",
            "permutation is not Owen's nested-uniform scramble.",
            call. = FALSE)
    scramble <- "permuted"
  }

  # Validate seed parameter
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed < 0) {
      stop("'seed' must be NULL or a single non-negative integer.")
    }
    seed <- as.integer(seed)
    if (draws != "generate") {
      message("'seed' is ignored when draws = 'store'.")
    }
  }

  # Backward compatibility: nloptr_opts -> optimizer + control
  if (!is.null(nloptr_opts)) {
    message("'nloptr_opts' is deprecated. Use 'optimizer' and 'control' instead.")
    optimizer <- optimizer %||% "nloptr"
    control <- nloptr_opts
  }

  # --- Resolve input pathway --------------------------------------------------
  has_data <- !is.null(data)
  has_input <- !is.null(input_data)
  cs_meta <- if (has_data) attr(data, "choice_sampling") else attr(input_data, "choice_sampling")

  if (has_data && has_input) {
    stop("Supply either 'data' (convenience) or 'input_data' (advanced), not both.")
  }
  if (!has_data && !has_input) {
    stop("Supply either 'data' (convenience) or 'input_data' (advanced).")
  }
  if (has_input && !is.null(weights_col)) {
    stop("`weights_col` is only supported in the convenience (data) workflow. ",
         "Bake weights into `input_data` via prepare_mxl_data(weights_col = ) ",
         "or supply `weights` to prepare_mxl_data().")
  }
  if (has_input && !is.null(cluster_col)) {
    stop("`cluster_col` is only supported in the convenience (data) workflow. ",
         "Bake cluster labels into `input_data` via ",
         "prepare_mxl_data(cluster_col = ).")
  }
  if (has_input && !is.null(person_col)) {
    stop("`person_col` is only supported in the convenience (data) workflow. ",
         "Bake the panel structure into `input_data` via ",
         "prepare_mxl_data(person_col = ).")
  }

  if (has_data) {
    # Convenience workflow: validate required column-name arguments
    if (is.null(id_col) || is.null(alt_col) || is.null(choice_col) ||
        is.null(random_var_cols)) {
      stop("Convenience workflow requires: id_col, alt_col, choice_col, ",
           "and random_var_cols.")
    }
    # WESML provenance present but no weights supplied: auto-adopt the recorded
    # weight column, or error -- never silently fit unweighted under a WESML label.
    # (With person_col, prepare_mxl_data() rejects WESML provenance outright.)
    if (has_data && !is.null(cs_meta) && is.null(person_col) &&
        is.null(weights) && is.null(weights_col)) {
      wn <- cs_meta$weight_name
      if (!is.null(wn) && wn %in% names(data)) {
        weights_col <- wn
        message("Detected WESML choice-based-sampling provenance; applying attached ",
                "weights from column '", wn, "'.")
      } else {
        stop("Data carries WESML choice-based-sampling provenance but no weights were ",
             "supplied, and the recorded weight column (",
             if (is.null(wn)) "unknown" else paste0("'", wn, "'"),
             ") is not present in `data`. Pass `weights_col=` or `weights=` explicitly.",
             call. = FALSE)
      }
    }
    input_data <- prepare_mxl_data(
      data = data,
      id_col = id_col,
      alt_col = alt_col,
      choice_col = choice_col,
      covariate_cols = covariate_cols,
      random_var_cols = random_var_cols,
      weights = weights,
      weights_col = weights_col,
      outside_opt_label = outside_opt_label,
      include_outside_option = include_outside_option,
      rc_correlation = rc_correlation,
      cluster_col = cluster_col,
      person_col = person_col
    )
  } else {
    # Advanced workflow
    if (draws == "generate") {
      stop("draws=generate is only supported in the convenience workflow. ",
           "In the advanced workflow, supply 'eta_draws' directly.")
    }
    if (is.null(eta_draws)) {
      stop("'eta_draws' is required when using 'input_data' (advanced workflow).")
    }
    # input_data's weights (finite and strictly positive), X and W (finite),
    # and the draws below (finite), checked before any evaluation of the
    # likelihood
    input_data <- .check_input_data(input_data, c("X", "W"))
    # The kernels read the cube in place as doubles: one stored as integers
    # would be converted into a temporary that R may free while they read it.
    if (!is.double(eta_draws) || inherits(eta_draws, "integer64")) {
      if (!is.integer(eta_draws) && !is.logical(eta_draws)) {
        stop("`eta_draws` must be a numeric array of draws (K_w x S x units).",
             call. = FALSE)
      }
      storage.mode(eta_draws) <- "double"
    }
    if (!.all_finite(eta_draws)) {
      stop("`eta_draws` must contain only finite values.", call. = FALSE)
    }
    # `S` is a convenience-workflow argument; record the draws actually used so
    # post-hoc methods regenerate the same Halton blocks.
    S <- dim(eta_draws)[2L]
  }

  if (se_method == "cluster" && is.null(input_data$cluster)) {
    stop("se_method = \"cluster\" needs cluster labels: pass `cluster_col=` ",
         "(convenience workflow) or prepare `input_data` with ",
         "prepare_mxl_data(cluster_col = ).", call. = FALSE)
  }

  # Parameter dimensions. alt_mapping has one row per alternative, the outside
  # option's first when there is one, so use_asc frees J - 1 constants: every
  # inside alternative's with the outside option, all but the first's
  # (normalized to 0) without it.
  J <- nrow(input_data$alt_mapping)
  K_x <- ncol(input_data$X)
  K_w <- ncol(input_data$W)
  rc_correlation <- input_data$rc_correlation
  L_size <- if (rc_correlation) K_w * (K_w + 1) / 2 else K_w
  mu_size <- if (rc_mean) K_w else 0
  n_asc <- if (use_asc) J - 1 else 0
  n_params <- K_x + mu_size + L_size + n_asc

  # The columns of random_var_cols the preparation dropped, by position: those
  # that vary within no choice situation (without an outside option) and the
  # collinear ones; and those its collinearity check kept back, which follow
  # the others at the end of W. The record is read only while W has the
  # columns it leaves, as many and, where W has names, by name in that order:
  # a design built or edited by hand is taken as it is. A preparation saved before the
  # record existed dropped columns for collinearity only, and its names still
  # show which: W names the rest of random_var_cols, in order. A repeated
  # name lost its repeat. A name gone from W was dropped from it where
  # dropped_cols (X's drops, then W's) lists it more often than X's own drop
  # explains: a column in both lists that only X lost, then taken out of W
  # by hand, is a hand edit.
  rv_cols <- input_data$data_spec$random_var_cols
  w_drop <- input_data[["random_var_dropped", exact = TRUE]]
  w_names <- colnames(input_data$W)
  if (is.null(w_drop) && !is.null(w_names) && K_w < length(rv_cols)) {
    gone <- !rv_cols %in% w_names
    lost <- gone | duplicated(rv_cols)
    dropped <- input_data[["dropped_cols", exact = TRUE]]
    x_cols <- input_data$data_spec$covariate_cols
    x_lost <- x_cols[!x_cols %in% colnames(input_data$X)]
    by_w <- vapply(rv_cols[gone], function(g) {
      sum(dropped == g) > (g %in% x_lost)
    }, NA)
    if (identical(as.character(w_names), as.character(rv_cols[!lost])) &&
        all(by_w)) {
      w_drop <- list(within = integer(), collinear = which(lost))
    }
    rm(gone, lost, dropped, x_cols, x_lost, by_w)
  }
  w_kept <- if (!is.null(w_drop)) {
    c(setdiff(seq_along(rv_cols), unlist(w_drop, use.names = FALSE)),
      w_drop$kept_back)
  }
  if (length(w_kept) != K_w ||
      (!is.null(w_names) && !identical(w_names, as.character(rv_cols[w_kept])))) {
    w_drop <- w_kept <- NULL
  }
  rm(w_names)

  # rc_dist gives each random coefficient's distribution. Given for every
  # column of random_var_cols, it follows the kept columns, in W's order,
  # when those dropped vary within no choice situation: they cancel from
  # every utility difference, so the likelihood is the same without them. A
  # column dropped for collinearity is another matter: the kept columns'
  # coefficients absorb its coefficient (a normal and twice a log-normal draw
  # on w and 2 * w are one coefficient on w that neither distribution gives),
  # so rc_dist must then be given for the kept columns, in W's order.
  #
  # That order is random_var_cols' less the columns dropped, unless the
  # preparation kept some back, at W's end (w_moved). And where it dropped a
  # column in place of another (w_swapped), because normal coefficients'
  # variances add up, W does not have the columns that its collinearity check
  # alone would keep. By position, an entry for a log-normal coefficient, or a
  # bound (below), could then mean another column than the one it binds: an
  # error, where the readings differ (.w_readings()), position by position.
  w_moved <- is.unsorted(w_kept)
  w_swapped <- length(w_drop$swapped) > 0L
  w_text <- if (!is.null(w_drop)) .kept_columns_text(rv_cols, w_drop)
  w_read <- if (w_moved || w_swapped) .w_readings(w_kept, w_drop)
  if (!is.null(w_drop) && length(rc_dist) == length(rv_cols)) {
    if (length(w_drop$collinear) > 0L) {
      stop("`rc_dist` has an entry for each column of `random_var_cols`, but ",
           "the preparation dropped ",
           paste(rv_cols[w_drop$collinear], collapse = ", "), " as collinear ",
           "with the others, whose random coefficients then absorb the ",
           "dropped ones': their distributions can differ from those asked ",
           "for. ",
           if (w_swapped) {
             w_text$fix
           } else {
             paste0("Give `rc_dist` one entry per column kept (",
                    paste(rv_cols[w_kept], collapse = ", "), "), or leave the ",
                    "collinear columns out of `random_var_cols`.")
           }, call. = FALSE)
    }
    rc_dist <- rc_dist[w_kept]
  } else if (length(rc_dist) == K_w && (w_moved || w_swapped)) {
    logn <- rc_dist %in% 1L
    # under each reading the entry at position k is the distribution of its
    # k-th column: a column of two readings takes one distribution in both,
    # one of a single reading is normal
    differs <- function(cols) {
      at <- match(cols, w_kept)
      both <- !is.na(at)
      any(logn[both] != logn[at[both]]) || any(logn[!both]) || any(logn[!w_kept %in% cols])
    }
    if (if (is.null(w_read$others)) any(logn) else any(vapply(w_read$others, differs, NA))) {
      stop("`rc_dist` with one entry per column kept is ambiguous: ", w_text$what,
           ", so the columns kept are ", paste(rv_cols[w_kept], collapse = ", "),
           ", in this order. ", w_text$fix, call. = FALSE)
    }
  }
  if (is.null(rc_dist)) rc_dist <- rep(0L, K_w)
  if (!is.atomic(rc_dist) || is.character(rc_dist) || length(rc_dist) != K_w) {
    stop("rc_dist must be a vector of length K_w (", K_w, "), one entry per ",
         "column of W",
         if (!is.null(colnames(input_data$W))) {
           paste0(" (", paste(colnames(input_data$W), collapse = ", "), ")")
         }, ": 0 for a normal random coefficient, 1 for a log-normal one.",
         call. = FALSE)
  }

  # Parameter index map (built early so the scaling layer can address blocks)
  pos <- 0
  param_map <- list(beta = seq_len(K_x))
  pos <- K_x
  if (mu_size > 0) {
    param_map$mu <- pos + seq_len(mu_size)
    pos <- pos + mu_size
  }
  param_map$sigma <- pos + seq_len(L_size)
  pos <- pos + L_size
  if (n_asc > 0) param_map$asc <- pos + seq_len(n_asc)

  # Parameter names (built early; reused for theta_hat, vcov, se downstream)
  beta_names <- colnames(input_data$X)
  mu_names <- if (rc_mean) {
    paste0("Mu_", colnames(input_data$W), recycle0 = TRUE)
  } else {
    character(0)
  }
  sigma_names <- .mxl_cov_names("L", K_w, rc_correlation)
  alt_col <- names(input_data$alt_mapping)[2]
  asc_names <- if (use_asc) {
    paste0("ASC_", input_data$alt_mapping[[alt_col]][seq_len(J)[-1L]],
           recycle0 = TRUE)
  } else {
    character(0)
  }
  param_names <- c(beta_names, mu_names, sigma_names, asc_names)
  # A hand-built input_data's X (and W, with rc_mean) needs a name per column:
  # they name the parameters, before the optimizer rather than after it.
  if (length(param_names) != n_params) {
    stop("`input_data$X` and `input_data$W` need one column name per ",
         "covariate: they name the parameters.", call. = FALSE)
  }
  # summary() relabels some parameters: its labels may not repeat either
  .check_param_names(
    list(param_names,
         .mxl_summary_labels(param_names, param_map, K_w, rc_dist,
                             rc_correlation, rc_mean)),
    c("ASC_<label>", "Mu_<variable>", "L_<i><j>", "Sigma_<i><j>",
      "exp(Mu_<variable>)")
  )

  # The Cholesky factor's names number W's random coefficients. Where the
  # preparation dropped some of random_var_cols, or moved some to the end of
  # W, a bound named L_<i><j> could mean either numbering and would bind
  # another coefficient than the one meant, so it is an error (Mu_<variable>
  # names the column). Unnamed bounds have the wrong length after a drop, but
  # not where a column moved or took another's place.
  named_L <- intersect(c(names(lower), names(upper)), sigma_names)
  if (!is.null(w_drop) && !identical(as.integer(w_kept), seq_along(rv_cols)) &&
      length(named_L) > 0L) {
    stop("Bounds named by the Cholesky factor (",
         paste(unique(named_L), collapse = ", "), ") are ambiguous: ",
         w_text$what, ", so L_<i><j> number the columns kept (",
         paste(rv_cols[w_kept], collapse = ", "), "). ", w_text$fix,
         call. = FALSE)
  }

  # Normalize lower/upper bounds (natural units); a box that holds no start
  # is an error here, before the draws, rather than at the optimizer.
  by_position <- c(if (is.null(names(lower))) "lower",
                   if (is.null(names(upper))) "upper")
  lower <- .normalize_bound(lower, param_names, -Inf, "lower")
  upper <- .normalize_bound(upper, param_names,  Inf, "upper")
  if (w_moved || w_swapped) {
    # clear: each reading of the columns (.w_readings()) puts the bounds on
    # the same parameters, by what each one means (.w_param_keys()): a
    # column's mean and, under a diagonal factor, its spread; under a full
    # factor, row k's entry on column j < k, the covariance of the k-th and
    # j-th columns given the set of those before the j-th over the latter's
    # spread given that set, and row k's diagonal, the k-th column's spread
    # given the set of those before it. A bound on a parameter of one
    # reading only means another thing in the other, or nothing.
    ent <- c(param_map$mu, param_map$sigma)
    keys <- function(cols) .w_param_keys(cols, rc_mean, rc_correlation)
    clear <- function(b, default) {
      on <- b[ent] != default
      if (is.null(w_read$others)) return(!any(on))
      v <- b[ent][on]
      k1 <- keys(w_kept)[on]
      all(vapply(w_read$others, function(cols) {
        k2 <- keys(cols)[on]
        setequal(k1, k2) && all(v[match(k1, k2)] == v)
      }, NA))
    }
    defaults <- c(lower = -Inf, upper = Inf)
    if (!all(vapply(by_position, function(s) {
      clear(list(lower = lower, upper = upper)[[s]], defaults[[s]])
    }, NA))) {
      stop("Unnamed `lower` and `upper` are ambiguous: ", w_text$what, ", so the ",
           "random coefficients they bind are those on ",
           paste(rv_cols[w_kept], collapse = ", "), ", in this order. ",
           w_text$fix, call. = FALSE)
    }
  }
  bad <- lower > upper | lower == Inf | upper == -Inf
  if (any(bad)) {
    stop("Invalid bounds for ", paste(param_names[bad], collapse = ", "),
         ": `lower` must not exceed `upper`, `lower` must not be Inf, and ",
         "`upper` must not be -Inf.", call. = FALSE)
  }

  # The variance's inputs, checked here, before the draws, the column scales,
  # the "bhhh" pass and the optimizer, as the variance step checks them: the
  # weights against se_method and the choice-based-sampling provenance, then
  # the cluster labels, one per likelihood unit (nesting decision makers with
  # person_col). A Ti that does not split the situations into decision makers
  # is left to the kernels, which report it at their first call, as before.
  choice_sampling <- .resolve_choice_sampling(
    weights = input_data$weights, se_method = se_method,
    cs_meta = cs_meta, has_input = has_input, prepare_fn = "prepare_mxl_data"
  )
  Ti <- input_data$Ti
  if (se_method == "cluster" &&
      (is.null(Ti) || (is.numeric(Ti) && !anyNA(Ti) && all(Ti >= 1) &&
                       isTRUE(sum(as.numeric(Ti)) == length(input_data$M))))) {
    .check_cluster_labels(
      .to_units(input_data$cluster, input_data, "`cluster_col`"),
      length(.unit_first(input_data))
    )
  }

  # Constants without a finite estimate (alternatives never chosen, or chosen
  # wherever offered), warned before a fit that can take hours; a finite bound
  # in the direction a constant diverges holds it. A polish holds the constants
  # of the alternatives named, the reference's case aside, which moves every
  # constant together (row r >= 2 of alt_mapping has the constant asc[r - 1]).
  # The profile likelihood needs every constant to have a finite estimate:
  # those cases are errors there, and so are bounds on the constants. The
  # share-matching constants need attainable targets (the sample's shares, a
  # choice-based sample's population shares Q, or target_shares), resolved
  # and checked here by the share inversion's rules.
  unbounded <- NULL
  share_tg <- NULL
  if (profile) {
    .check_profile_inputs(n_asc, lower[param_map$asc], upper[param_map$asc],
                          param_names[param_map$asc], input_data$alt_mapping,
                          concentrate_control, input_data)
    if (!is.null(theta_init)) .check_theta_init(theta_init, n_params)
  } else if (blp) {
    wesml_q <- is.list(choice_sampling) &&
      identical(choice_sampling$scheme, "wesml") && !is.null(choice_sampling$Q)
    .check_blp_inputs(n_asc, lower[param_map$asc], upper[param_map$asc],
                      param_names[param_map$asc], input_data$alt_mapping,
                      concentrate_control, input_data, polish,
                      sample_targets = is.null(target_shares) && !wesml_q)
    if (is.null(target_shares) && wesml_q) {
      message("concentrate_out_asc = \"blp\": the targets are the choice-based ",
              "sample's population shares (its Q), taken as exact.")
    }
    share_tg <- .blp_resolve_targets(target_shares, target_vcov, input_data,
                                     n_asc, choice_sampling)
    if (se_method == "cluster" && !identical(share_tg$source, "sample") &&
        length(unique(share_tg$unit_market)) > 1L) {
      cl_u <- .to_units(input_data$cluster, input_data, "`cluster_col`")
      if (any(tapply(share_tg$unit_market, cl_u,
                     function(m) length(unique(m))) > 1L)) {
        stop("se_method = \"cluster\" with concentrate_out_asc = \"blp\" and ",
             "targets other than the sample's own shares needs clusters within ",
             "markets (groups of alternatives that share choice situations); a ",
             "cluster here spans two.", call. = FALSE)
      }
    }
    if (!is.null(theta_init)) .check_theta_init(theta_init, n_params)
  }
  # Identification, from the design and the arguments, before the draws
  # (.mxl_identification()): a flat direction of the free parameters' two
  # moments of the utility differences, at a generic point. A location
  # dependence is pinned at 0 (lower = upper = 0, and a supplied start's
  # value with it), with one warning ("stop": an error); a spread
  # dependence, or a lone column of zeros, stops; a direction that only the
  # log-normal distribution's shape determines passes, with a message. A
  # layout that the kernels refuse is left to them, which report it at their
  # first call.
  ident_record <- NULL
  to_pins <- identity
  if (identification != "none" &&
      .mxl_layout_ok(input_data, J - isTRUE(input_data$include_outside_option), n_asc)) {
    ident <- .mxl_ident_respond(
      .mxl_identification(input_data, rc_dist, rc_mean, lower, upper,
                          param_names, param_map, solved = profile || blp),
      identification, concentrate_out_asc,
      units = if (is.null(input_data$Ti)) "choice situation" else "decision maker")
    if (length(ident$pins)) {
      lower[ident$pins] <- 0
      upper[ident$pins] <- 0
      # a start, or the point of a custom optimizer that ignores the bounds,
      # moves to the pins along the flat directions, which leaves its
      # utilities as they are
      scaled <- ident$record$scaled
      shifts <- param_map$mu[rc_dist %in% 1L]
      to_pins <- function(theta) .mxl_to_pins(theta, scaled, param_names, shifts)
      if (is.numeric(theta_init) && length(theta_init) == n_params &&
          all(is.finite(theta_init))) {
        theta_init <- to_pins(theta_init)
      }
    }
    ident_record <- ident$record
    rm(ident)
  }
  # The parameters pinned by lower == upper (the identification check's and
  # the caller's): the variance is the free block's (.free_params())
  pinned <- which(lower == upper)
  names(pinned) <- param_names[pinned]
  if (!profile && !blp && n_asc > 0) {
    unbounded <- .warn_unbounded_constants(input_data$alt_mapping,
                                           asc_lower = lower[param_map$asc],
                                           asc_upper = upper[param_map$asc])
  }
  # The constants a polish holds, and, for "bhhh", the rank of the BHHH
  # matrix of the likelihood units against the parameters it moves; where the
  # reference is never chosen, the alternatives that anchor the constants
  # against a common rise (.polish_anchors()), before the draws
  polish_setup <- function(polish) {
    held <- .polish_held(polish, unbounded, param_map$asc, n_params,
                         n_units = length(.unit_first(input_data)),
                         units = if (is.null(input_data$Ti)) "choice situations"
                                 else "decision makers",
                         lower = lower, upper = upper)
    list(held = held,
         anchors = .polish_anchors(polish, unbounded, held, upper, param_map$asc,
                                   input_data$alt_mapping,
                                   list(alt_idx = input_data$alt_idx,
                                        choice_idx = input_data$choice_idx,
                                        M = input_data$M)))
  }
  setup <- polish_setup(polish)

  # Store-mode draws: their checks and the size warning before the column
  # scales below, the cube itself after them
  if (has_data && draws == "store") {
    n_units <- length(.unit_first(input_data))
    if (!.whole_number(S)) {
      stop("`S` must be a single positive whole number.", call. = FALSE)
    }
    if (!.halton_points_ok(S, n_units)) {
      stop(.halton_points_msg(as.numeric(S) * n_units), call. = FALSE)
    }
    .warn_store_cube(S, n_units, K_w, !is.null(input_data$Ti))
  }

  # A supplied start must have one finite value per parameter where the
  # optimizer works in scaled coordinates (checked again once the map is
  # built); with scale_vars = "none" the kernels check its length.
  if (!profile && !blp && !is.null(theta_init) && scale_vars != "none") {
    .check_theta_init(theta_init, n_params)
  }

  # --- The optimizer's coordinates: column scales (scale_vars) ----------------
  # scale_vars chooses the optimizer's coordinates, theta = m * theta_t + c
  # (.coordinate_map()); the kernels evaluate the model at theta on the
  # natural design, and estimates and variances are reported in natural
  # units. "sd", "mad" and "iqr" take the map from the columns' scales
  # (computed here; log-normal W columns at 1), so that the optimizer sees
  # the likelihood of the design with its columns divided by them; "bhhh"
  # takes it from the BHHH diagonal at the start values. theta_init and the
  # bounds are in natural units and mapped below; sX and sW are returned as
  # 1s unless the columns are scaled.
  col_scaled <- scale_vars %in% c("sd", "mad", "iqr")
  sX <- rep(1, K_x); names(sX) <- colnames(input_data$X)
  sW <- rep(1, K_w); names(sW) <- colnames(input_data$W)
  if (col_scaled) {
    if (K_x > 0) {
      sX_raw <- .column_scales(input_data$X, scale_vars)
      .assert_scales_ok(sX_raw, scale_vars, "fixed-coefficient")
      sX <- sX_raw
    }
    if (K_w > 0) {
      sW_raw <- .column_scales(input_data$W, scale_vars)
      normal_cols <- which(rc_dist == 0L)
      if (length(normal_cols) > 0L) {
        .assert_scales_ok(sW_raw, scale_vars, "normal random-coefficient",
                          idx = normal_cols)
      }
      # Preserve names from sW_raw; carve out log-normal columns (their
      # parameters keep the identity map).
      sW <- sW_raw
      sW[rc_dist == 1L] <- 1
      n_lognormal <- sum(rc_dist == 1L)
      if (K_w > 0L && n_lognormal == K_w) {
        message("scale_vars='", scale_vars,
                "': all random coefficients are log-normal; their parameters ",
                "keep their scale.")
      } else if (n_lognormal > 0L) {
        message("scale_vars='", scale_vars,
                "': the parameters of log-normal random coefficient(s) keep ",
                "their scale (no closed-form rescaling).")
      }
    }
  }
  # Draws for the convenience workflow, built once the inputs have passed
  # the checks above (the column scales' among them): a store-mode cube can
  # take gigabytes.
  if (has_data) {
    if (draws == "store") {
      # One K_w x S draw block per likelihood unit: per decision maker with
      # person_col, per choice situation otherwise (n_units, above).
      eta_draws <- get_halton_normals(S, n_units, K_w)
    } else {
      # generate mode: no cube ever materialized; empty placeholder
      eta_draws <- array(0, dim = c(K_w, 0L, 0L))
      # Draw seed from R RNG when not supplied (like run_mnprobit)
      if (is.null(seed)) {
        seed <- sample.int(.Machine$integer.max, 1L)
      }
    }
  }

  # Resolve theta_init (natural units). The default start is in the columns'
  # units (.mxl_default_start()), moved to the nearest bound where it falls
  # outside the box (the optimizer refuses a start outside it), with a
  # message. A supplied theta_init is used as given.
  start_default <- is.null(theta_init)
  start_levels <- NULL
  if (start_default) {
    theta_init <- start_levels <- .mxl_default_start(n_params, param_map, input_data$W,
                                                     rc_dist, rc_correlation)
    moved <- theta_init < lower | theta_init > upper
    if (any(moved)) {
      # Parameters pinned by lower == upper are moved without a word.
      named <- param_names[moved & lower < upper]
      if (length(named)) {
        message("The default start of ", paste(utils::head(named, 5L), collapse = ", "),
                if (length(named) > 5L) paste0(" and ", length(named) - 5L, " more"),
                " lies outside `lower`/`upper`; it starts at the nearest bound.")
      }
      theta_init <- pmin(pmax(theta_init, lower), upper)
    }
  }

  # Resolve generate-mode parameters for C++ kernels.
  # In store mode (draws="store"): gen_seed_cpp = -1L triggers cube path (unchanged behavior).
  gen_seed_cpp     <- if (draws == "generate") seed else -1L
  gen_scramble_cpp <- if (draws == "generate") (if (scramble == "permuted") 1L else 0L) else 1L
  gen_S_cpp        <- if (draws == "generate") S else 0L

  # The model's objective and gradient at theta; `...` takes opg_diag.
  model_f <- function(theta, ...) {
    mxl_loglik_gradient_parallel(
      theta = theta,
      X = input_data$X,
      W = input_data$W,
      alt_idx = input_data$alt_idx,
      choice_idx = input_data$choice_idx,
      M = input_data$M,
      weights = input_data$weights,
      rc_dist = rc_dist,
      rc_correlation = rc_correlation,
      rc_mean = rc_mean,
      eta_draws = eta_draws,
      use_asc = use_asc,
      include_outside_option = input_data$include_outside_option,
      gen_seed = gen_seed_cpp,
      gen_scramble = gen_scramble_cpp,
      gen_S = gen_S_cpp,
      Ti = input_data$Ti,
      ...
    )
  }

  # --- The profile likelihood of the constants (concentrate_out_asc) ---------
  # The constants delta are solved at the start's continuous parameters
  # theta_c, from the log ratio of each alternative's weighted chosen count to
  # the reference's under the default start (theta_init's constants
  # otherwise), so that the "bhhh" pass and the outer optimizer start on the
  # profile.
  if (profile) {
    c_idx <- setdiff(seq_len(n_params), param_map$asc)
    d_idx <- param_map$asc
    cc <- .chosen_counts(input_data, n_asc)
    if (start_default) theta_init[d_idx] <- log(cc$obs / cc$ref)
    delta_kernel <- function(theta) {
      mxl_delta_hessian_parallel(
        theta = theta, X = input_data$X, W = input_data$W,
        alt_idx = input_data$alt_idx, choice_idx = input_data$choice_idx,
        M = input_data$M, weights = input_data$weights, eta_draws = eta_draws,
        rc_dist = rc_dist, rc_correlation = rc_correlation, rc_mean = rc_mean,
        use_asc = use_asc,
        include_outside_option = input_data$include_outside_option,
        gen_seed = gen_seed_cpp, gen_scramble = gen_scramble_cpp,
        gen_S = gen_S_cpp, Ti = input_data$Ti
      )
    }
    profile_solve <- .mxl_profile_solver(delta_kernel, c_idx, d_idx, cc$obs,
                                         cc$ref, mean(input_data$weights),
                                         concentrate_control)
    t_first <- system.time(
      s0 <- profile_solve(theta_init[c_idx], theta_init[d_idx],
                          min(4 * concentrate_control$max_iter,
                              .Machine$integer.max)),
      gcFirst = FALSE)
    if (!is.null(s0$error)) {
      # an error, not a failure to converge (a kernel's memory check, say)
      stop("concentrate_out_asc = \"profile_likelihood\": the constants' ",
           "solve at the start values stopped with an error: ", s0$error,
           call. = FALSE)
    }
    if (!s0$converged) {
      # run_polish()'s reason, its tol_step (1e-12) not a setting here
      why <- sub("the step is below tol_step",
                 "the steps fell below 1e-12 of the constants' scale",
                 s0$message, fixed = TRUE)
      stop(errorCondition(paste0(
        "concentrate_out_asc = \"profile_likelihood\": the constants could ",
        "not be solved at the start values (", why, "). Start ",
        "elsewhere (theta_init), allow more steps ",
        "(concentrate_control$max_iter), or fit without ",
        "concentrate_out_asc."), class = "choicer_profile_unconverged",
        call = NULL))
    }
    theta_init[d_idx] <- s0$delta
  }

  # --- The share-matching constants (concentrate_out_asc = "blp") -------------
  # The constants solve the share equations on the estimation draws (the
  # share inversion: Anderson acceleration, exponentials kept, compensated
  # sums at scale, to tol_shares), at the start's continuous parameters from
  # the targets' log ratios to the reference's (theta_init's constants
  # otherwise); each solve ends with one pass of the share Jacobian
  # (.mxl_blp_solver()).
  if (blp) {
    c_idx <- setdiff(seq_len(n_params), param_map$asc)
    d_idx <- param_map$asc
    setup <- .mxl_blp_setup(input_data, isTRUE(input_data$include_outside_option),
                            eta_draws,
                            list(seed = gen_seed_cpp, scramble = gen_scramble_cpp,
                                 S = gen_S_cpp),
                            rc_dist, rc_correlation, rc_mean, param_map,
                            n_params, share_tg, concentrate_control)
    if (start_default) theta_init[d_idx] <- setup$start
    blp_solve <- setup$solve
    t_first <- system.time(
      s0 <- blp_solve(theta_init[c_idx], theta_init[d_idx],
                      min(4 * concentrate_control$max_iter, .Machine$integer.max)),
      gcFirst = FALSE)
    if (!is.null(s0$error)) {
      stop("concentrate_out_asc = \"blp\": the constants' solve at the start ",
           "values stopped with an error: ", s0$error, call. = FALSE)
    }
    if (!s0$converged) {
      stop(errorCondition(paste0(
        "concentrate_out_asc = \"blp\": at the start values, ", s0$message,
        ". Start elsewhere (theta_init), allow more evaluations of the shares ",
        "(concentrate_control$max_iter), or check that the targets are ",
        "attainable."), class = "choicer_blp_unconverged", call = NULL))
    }
    theta_init[d_idx] <- s0$delta
  }

  # --- The optimizer's coordinates --------------------------------------------
  #   theta_natural = map$scale * theta_t + map$shift
  # "bhhh": the BHHH diagonal at the start values, from one gradient pass;
  # unusable where the likelihood overflows there (unit entries: the identity).
  if (scale_vars != "none") .check_theta_init(theta_init, n_params)
  coordinates_at <- function(theta, where = "the start values (check theta_init)") {
    opg0 <- NULL
    if (scale_vars == "bhhh") {
      g0 <- model_f(theta, opg_diag = TRUE)
      if (isTRUE(g0$overflow)) {
        message("scale_vars = \"bhhh\": the likelihood overflows at ", where,
                "; the parameters are left unscaled.")
        opg0 <- rep(1, n_params)
      } else {
        opg0 <- g0$opg_diag
      }
    }
    .coordinate_map(scale_vars, param_map, n_params, sX = sX, sW = sW,
                    rc_correlation = rc_correlation, opg_diag = opg0)
  }
  t_bpass <- system.time(map <- coordinates_at(theta_init), gcFirst = FALSE)

  # Run the optimizer in the map's coordinates on the objective with the
  # kernel's overflow sentinel kept above the path
  elapsed <- system.time({
    if (!profile && !blp) {
      opt <- .optimize_in_coordinates(
        map = if (scale_vars != "none") map, optimizer = optimizer,
        theta_init = theta_init, eval_f = .lift_sentinel(model_f),
        lower = lower, upper = upper, control = control
      )
    } else {
      # The outer problem: the optimizer on theta_c alone, in the map's
      # coordinates restricted to it, on the negated profile log-likelihood
      # and its envelope gradient, or the share-matching constants'
      # corrected objective and implicit gradient (.profile_objective()),
      # warm-started from the best converged point (along its tangent for
      # "blp").
      conc_solve <- if (blp) {
        blp_solve
      } else {
        function(theta_c, delta0, max_iter, best = NULL) {
          profile_solve(theta_c, delta0, max_iter)
        }
      }
      prof <- .profile_objective(
        function(theta_c, delta0, best) {
          conc_solve(theta_c, delta0, concentrate_control$max_iter, best)
        },
        c_idx, list(theta_c = theta_init[c_idx], value = s0$value,
                    delta = s0$delta, gradient = s0$gradient,
                    residual = s0$residual, decrement = s0$decrement,
                    extra = s0$extra))
      opt <- .optimize_in_coordinates(
        map = if (scale_vars != "none") {
          list(scale = map$scale[c_idx], shift = map$shift[c_idx])
        },
        optimizer = optimizer, theta_init = theta_init[c_idx],
        eval_f = .lift_sentinel(prof$f, f_max = max(0, s0$value)),
        lower = lower[c_idx], upper = upper[c_idx], control = control
      )
      # The constants at the optimizer's solution: the best point's, when it
      # is that point; solved from it otherwise; the best point itself when
      # that solve fails (the optimizer then returned a point it never
      # evaluated well)
      st <- prof$state
      best <- st$best
      if (identical(unname(opt$par), unname(best$theta_c), num.eq = FALSE)) {
        s_hat <- c(best, list(converged = TRUE))
      } else {
        s_hat <- conc_solve(opt$par, best$delta, concentrate_control$max_iter, best)
        st$solves <- st$solves + 1L
        st$inner_iterations <- st$inner_iterations + s_hat$iterations
        st$passes <- st$passes + s_hat$passes
        if (isTRUE(s_hat$converged)) {
          st$max_residual <- max(st$max_residual, s_hat$residual)
        }
      }
      final_ok <- isTRUE(s_hat$converged)
      final_error <- if (!final_ok) s_hat$error
      theta_c_hat <- if (final_ok) opt$par else best$theta_c
      if (!final_ok) s_hat <- c(best, list(converged = TRUE))
      opt$par <- numeric(n_params)
      opt$par[c_idx] <- theta_c_hat
      opt$par[d_idx] <- s_hat$delta
      # the log-likelihood at the returned point ("blp": not its corrected
      # objective, which the optimizer saw)
      opt$value <- if (blp) s_hat$extra$objective else s_hat$value
    }
  })
  opt$par <- to_pins(opt$par)

  elapsed <- elapsed + t_bpass  # "bhhh"'s gradient pass counts
  conc_record <- NULL
  if (profile) {
    elapsed <- elapsed + t_first
    conc_record <- list(
      method = "profile_likelihood", evaluations = st$evaluations,
      solves = st$solves + 1L, failed = st$failed,
      inner_iterations = st$inner_iterations + s0$iterations,
      passes = st$passes + s0$passes,
      max_residual = max(st$max_residual, s0$residual),
      residual = s_hat$residual, decrement = s_hat$decrement,
      elapsed_time = elapsed[["elapsed"]])
    message("Profile likelihood: ", st$evaluations, " evaluations of the ",
            "optimizer, ", conc_record$solves, " inner solves (",
            conc_record$inner_iterations, " Newton steps, ",
            conc_record$passes, " passes)",
            if (st$failed > 0L) {
              paste0(", ", st$failed, " of them unconverged at trial points ",
                     "(overflows to the optimizer)")
            })
    # Failed solves before the best point's last improvement are the line
    # search's ordinary backtracking; later ones may have stopped the optimizer
    if (st$failed_late > 0L || !final_ok) {
      why <- paste0(
        if (st$failed_late > 0L) {
          paste0(st$failed_late, " of the inner solves after the optimizer's ",
                 "best point did not converge (it saw them as overflows, so ",
                 "its success code can mislead",
                 if (!is.null(st$error)) {
                   paste0("; the last error: ", st$error)
                 }, ")")
        },
        if (st$failed_late > 0L && !final_ok) "; ",
        if (!final_ok) {
          paste0("the constants could not be solved at the optimizer's ",
                 "solution",
                 if (!is.null(final_error)) paste0(" (", final_error, ")"),
                 ", so the best point solved is returned")
        })
      opt$message <- paste0(paste(as.character(opt$message), collapse = "; "),
                            "; profile likelihood: ", why)
      warning(warningCondition(paste0(
        "concentrate_out_asc = \"profile_likelihood\": ", why,
        ". Fit with polish = \"newton\" to check that the estimates are at ",
        "the maximum."),
        class = "choicer_profile_unconverged"))
    }
  }
  if (blp) {
    elapsed <- elapsed + t_first
    n_eval <- st$inner_iterations + s0$iterations
    conc_record <- list(
      method = "blp", evaluations = st$evaluations,
      solves = st$solves + 1L, failed = st$failed,
      inner_iterations = n_eval,
      jacobians = st$passes + s0$passes - n_eval,
      max_residual = max(st$max_residual, s0$residual),
      residual = s_hat$residual,
      lambda = stats::setNames(s_hat$extra$lambda, param_names[d_idx]),
      decrement = NA_real_,
      elapsed_time = elapsed[["elapsed"]])
    message("Share-matching constants: ", st$evaluations, " evaluations of the ",
            "optimizer, ", conc_record$solves, " inner solves (", n_eval,
            " evaluations of the shares, ", conc_record$jacobians,
            " passes of the share Jacobian)",
            if (st$failed > 0L) {
              paste0(", ", st$failed, " of them unconverged at trial points ",
                     "(overflows to the optimizer)")
            })
    if (st$failed_late > 0L || !final_ok) {
      why <- paste0(
        if (st$failed_late > 0L) {
          paste0(st$failed_late, " of the inner solves after the optimizer's ",
                 "best point did not converge (it saw them as overflows, so ",
                 "its success code can mislead",
                 if (!is.null(st$error)) {
                   paste0("; the last error: ", st$error)
                 }, ")")
        },
        if (st$failed_late > 0L && !final_ok) "; ",
        if (!final_ok) {
          paste0("the share equations could not be solved at the optimizer's ",
                 "solution",
                 if (!is.null(final_error)) paste0(" (", final_error, ")"),
                 ", so the best point solved is returned")
        })
      opt$message <- paste0(paste(as.character(opt$message), collapse = "; "),
                            "; share-matching constants: ", why)
      warning(warningCondition(paste0(
        "concentrate_out_asc = \"blp\": ", why, ". Check that the targets ",
        "are attainable, or allow more evaluations of the shares ",
        "(concentrate_control$max_iter)."),
        class = "choicer_blp_unconverged"))
    }
  }
  message("Optimization run time ", convertTime(elapsed))

  # --- The Newton phase (polish) ----------------------------------------------
  # From the optimizer's solution, damped Newton steps on the analytic Hessian
  # ("newton") or the BHHH matrix ("bhhh", its weights unsquared, the
  # objective's curvature) of the same draws, in natural units
  # (.polish_fit()); under scale_vars = "none" the steps' scales come from one
  # BHHH pass at the optimizer's solution. The estimator is unchanged. Where
  # the optimizer reports a failure or stops at its cap and no polish was asked
  # for, a phase of no steps checks its point ("blp" has no such phase: its
  # outer decrement checks it, below, with the variance).
  polish_record <- NULL
  curv <- NULL
  polish_asked <- polish != "none"
  if (!blp && .check_optimizer_stop(polish, opt, optimizer)) {
    polish <- "newton"
    polish_control$max_iter <- 0L
    setup <- polish_setup(polish)
  }
  if (polish != "none") {
    curv_kernel <- if (polish == "newton") mxl_hessian_parallel else mxl_bhhh_parallel
    curv_f <- function(theta) {
      curv_kernel(
        theta = theta, X = input_data$X, W = input_data$W,
        alt_idx = input_data$alt_idx, choice_idx = input_data$choice_idx,
        M = input_data$M, weights = input_data$weights, eta_draws = eta_draws,
        rc_dist = rc_dist, rc_correlation = rc_correlation, rc_mean = rc_mean,
        use_asc = use_asc,
        include_outside_option = input_data$include_outside_option,
        gen_seed = gen_seed_cpp, gen_scramble = gen_scramble_cpp,
        gen_S = gen_S_cpp, Ti = input_data$Ti
      )
    }
    # The polish's last curvature, evaluated at the point it returns (unless
    # it falls back to the start after steps that ended worse, or its
    # curvature fails), is the variance's own
    # matrix there when se_method needs that one: the Hessian as the bread of
    # "hessian", "sandwich" and "cluster", the BHHH matrix with the weights
    # unsquared for "bhhh" (the robust meat squares them). Only then is it
    # kept, and taken out of the result at once; otherwise it is released
    # with the polish. The variance's peak then does not grow for "hessian"
    # and "bhhh"; for "sandwich" and "cluster" the bread is held while the
    # meat is computed, which adds at most one p x p where the meat's own
    # buffers (the squared weights; the cluster kernel's 8 (U + 2G) bytes and
    # labels) outweigh the Hessian kernel's.
    reuse <- switch(polish, newton = se_method != "bhhh", bhhh = se_method == "bhhh")
    polish_from <- function(opt, elapsed) {
      .polish_fit(polish, opt, elapsed, param_names, model_f, curv_f,
                  lower = lower, upper = upper,
                  scale = if (scale_vars != "none") map$scale,
                  control = polish_control, held = setup$held,
                  keep_curvature = reuse, unbounded = unbounded,
                  asc_idx = param_map$asc,
                  alt_mapping = input_data$alt_mapping,
                  anchors = setup$anchors,
                  weights = input_data$weights, optimizer = optimizer,
                  asked = polish_asked)
    }
    pf <- polish_from(opt, elapsed)
    opt <- pf$opt
    polish_record <- pf$record
    curv <- pf$curvature
    elapsed <- elapsed + pf$time
    # the list's reference to a kept curvature, dropped so that curv <- NULL
    # after the variance frees it
    pf <- NULL
  }

  # A diagonal on a zero-variance plateau: the decrement cannot tell a false
  # stop, where the draws' asymmetry makes zero a local maximum below a higher
  # one, from a variance whose maximum is at zero. A restart can: from the same
  # point with those standard deviations raised, the optimizer and the polish
  # climb to the higher maximum, or come back. The higher likelihood stands (by
  # more than 1e-6 over the mean weight, so that the same point met twice leaves
  # the first fit as it was). The level is the default start's for a normal
  # coefficient, one over its column's step; a log-normal's standard deviation
  # has no units, and from 1 the study's fits came back less often than from the
  # default start's 0.5 (3 of 37 still short of the maximum, against 10). The
  # coordinates are taken afresh: "bhhh"'s scales at the first start can be
  # wrong for this one. Only a polish asked for restarts (polish_control$restart,
  # which a fit that takes hours may turn off): a profile fit's constants have
  # their own solver, and a fit without a polish has not asked to spend a Newton
  # phase.
  diag_idx <- .mxl_diag_idx(param_map, K_w, rc_correlation)
  if (is.null(start_levels)) {
    start_levels <- .mxl_default_start(n_params, param_map, input_data$W, rc_dist,
                                       rc_correlation)
  }
  on_plateau <- function(par) .mxl_variance_plateau(par, start_levels, diag_idx, lower, upper)
  restart_record <- NULL
  low <- on_plateau(opt$par)
  if (polish_asked && !profile && polish_control$restart && length(low)) {
    low_names <- paste(param_names[low], collapse = ", ")
    message("The log-Cholesky diagonal", if (length(low) > 1L) "s ", if (length(low) == 1L) " ",
            low_names, " went to minus infinity: restarting from a larger standard deviation.")
    from <- opt$par
    from[low] <- ifelse(rc_dist[match(low, diag_idx)] %in% 1L, 0, start_levels[low])
    from <- pmin(pmax(from, lower), upper)
    # (held while the restart runs, the first point's curvature would add to its
    # peak; the variance evaluates it again where the first point stands)
    curv <- NULL
    map_first <- map
    polish_failed <- NULL
    t_restart <- system.time(second <- tryCatch({
      map <- coordinates_at(from, "the restart's start")
      t_opt <- system.time(opt2 <- .optimize_in_coordinates(
        map = if (scale_vars != "none") map, optimizer = optimizer, theta_init = from,
        eval_f = .lift_sentinel(model_f), lower = lower, upper = upper, control = control
      ), gcFirst = FALSE)
      opt2$par <- to_pins(opt2$par)
      # (an error in this polish speaks only of a point that stands: below)
      withCallingHandlers(polish_from(opt2, t_opt), choicer_polish_failed = function(w) {
        polish_failed <<- w
        invokeRestart("muffleWarning")
      })
    }, error = function(e) conditionMessage(e)), gcFirst = FALSE)
    elapsed <- elapsed + t_restart
    failed <- is.character(second)
    gain <- if (failed) NA_real_ else opt$value - second$opt$value
    adopted <- isTRUE(gain > 1e-6 * mean(input_data$weights))
    restart_record <- list(
      parameters = param_names[low], adopted = adopted, gain = gain,
      converged = if (!failed) second$record$converged,
      optimizer_iterations = if (!failed) second$record$optimizer$iterations,
      polish_iterations = if (!failed) second$record$iterations,
      error = if (failed) second,
      elapsed_time = t_restart[["elapsed"]])
    message("Restart: ", if (failed) {
      paste0("stopped with an error, so the first point stands: ", second)
    } else if (adopted) {
      paste0("the log-likelihood rose by ", format(signif(gain, 3)))
    } else {
      "no higher log-likelihood, so the first point stands"
    })
    if (adopted) {
      opt <- second$opt
      polish_record <- second$record
      curv <- second$curvature
      if (!is.null(polish_failed)) warning(polish_failed)
    } else {
      map <- map_first
    }
    opt$message <- paste0(paste(as.character(opt$message), collapse = "; "),
                          "; a restart from a larger standard deviation of ", low_names,
                          if (failed) {
                            paste0(" stopped with an error: ", restart_record$error)
                          } else if (adopted) {
                            paste0(" raised the log-likelihood by ", format(signif(gain, 3)))
                          } else {
                            " found no higher log-likelihood"
                          })
    polish_record$restart <- restart_record
    second <- NULL
  }
  low <- on_plateau(opt$par)
  if (length(low)) {
    .warn_variance_plateau(param_names[low], opt$par[low], restart_record,
                           can_restart = !profile && !blp)
  }

  # (a share-matching fit's stop is judged with the variance, below)
  if (!blp) {
    .warn_optimizer_stop(opt, optimizer, theta_init, polish_record, scale_vars,
                         polish_asked, scale = if (scale_vars != "none") map$scale)
  }

  # Estimate at the optimum (natural units)
  theta_hat <- opt$par
  names(theta_hat) <- param_names

  # Reconstruct Sigma for display (from the natural-scale L params)
  L_params <- theta_hat[param_map$sigma]
  sigma_mat <- build_var_mat(L_params, K_w, rc_correlation)
  w_names <- colnames(input_data$W)
  if (!is.null(w_names)) {
    rownames(sigma_mat) <- w_names
    colnames(sigma_mat) <- w_names
  }

  # Draws info (metadata only, not the full array). N is the number of choice
  # situations, the draw-block count of the per-situation prediction sites;
  # estimation-type sites use one block per likelihood unit (.unit_first()).
  draws_info <- list(
    S       = S,
    N       = input_data$N,
    K_w     = K_w,
    mode    = draws,
    seed    = if (draws == "generate") seed else NULL,
    scramble = if (draws == "generate") scramble else NULL
  )

  # The optimizer's record, with the polish's only when there is one
  opt_info <- list(
    name = if (is.function(optimizer)) "custom" else (optimizer %||% "nloptr"),
    control = control,
    elapsed_time = elapsed[["elapsed"]],
    iterations = opt$iterations
  )
  if (!is.null(polish_record)) opt_info$polish <- polish_record
  if (!is.null(conc_record)) opt_info$concentration <- conc_record

  # Build S3 object. It holds the data until its variance is computed below.
  fit <- new_choicer_mxl(
    call = cl,
    coefficients = theta_hat,
    loglik = -opt$value,
    nobs = input_data$N,
    n_params = n_params,
    convergence = opt$convergence,
    message = opt$message,
    data_spec = input_data$data_spec,
    alt_mapping = input_data$alt_mapping,
    param_map = param_map,
    use_asc = use_asc,
    include_outside_option = input_data$include_outside_option,
    optimizer = opt_info,
    vcov = NULL,
    se = NULL,
    data = list(
      X = input_data$X,
      W = input_data$W,
      alt_idx = input_data$alt_idx,
      choice_idx = input_data$choice_idx,
      M = input_data$M,
      weights = input_data$weights,
      cluster = input_data$cluster,
      situation_ids = input_data$situation_ids,
      Ti = input_data$Ti,
      person_ids = input_data$person_ids
    ),
    draws_info = draws_info,
    rc_dist = rc_dist,
    rc_correlation = rc_correlation,
    rc_mean = rc_mean,
    sigma = sigma_mat,
    se_method = se_method,
    scale_vars = scale_vars,
    sX = sX,
    sW = sW,
    choice_sampling = choice_sampling,
    n_persons = if (!is.null(input_data$Ti)) length(input_data$Ti),
    param_scale = stats::setNames(map$scale, param_names),
    param_shift = stats::setNames(map$shift, param_names),
    share_targets = share_tg,
    pinned = pinned,
    identification = ident_record,
    identification_control = if (identification_control$max_asc != 64L) {
      identification_control
    }
  )

  # Compute vcov eagerly using the selected SE method, by the route
  # vcov(fit, type = ) takes post hoc, with the fit's own draws: at the
  # natural estimates, in natural units, inverted equilibrated. For
  # "sandwich" (robust / WESML) standard errors, V = A^{-1} B A^{-1} with
  # bread A = weighted negated Hessian and meat B = weight-squared OPG (the
  # BHHH kernel with weights^2, its per-unit score being weight-free). For
  # "cluster", the meat is the outer product of within-cluster sums of
  # weighted scores, summed in C++ without the U x p score matrix. Scores,
  # weights and cluster labels are per likelihood unit (decision maker with
  # person_col). After a polish, its last curvature stands in for the matrix
  # the variance would otherwise evaluate at the same point (curv, above). An
  # error here (a kernel's memory check, say) returns the estimates without a
  # variance, with a warning (.vcov_failed()).
  vcov_result <- tryCatch(
    .assemble_score_vcov(
      fit, type = if (se_method == "sandwich") "robust" else se_method,
      gp = list(eta_draws = eta_draws, gen_seed = gen_seed_cpp,
                gen_scramble = gen_scramble_cpp, gen_S = gen_S_cpp),
      what = "`cluster_col`",
      bread = if (polish == "newton") curv,
      bhhh = if (polish == "bhhh") curv
    ),
    error = function(e) {
      .vcov_failed(e, se_method, param_names, keep_data)
    }
  )
  curv <- NULL
  if (!is.null(vcov_result$vcov)) {
    rownames(vcov_result$vcov) <- param_names
    colnames(vcov_result$vcov) <- param_names
    names(vcov_result$se) <- param_names
  }
  if (blp) {
    # The outer convergence certificate: half the total gradient's squared
    # length in the curvature along the share constraint, over the mean weight
    # (NA where that curvature is not positive definite)
    # (the free continuous parameters': a pinned one's gradient need not be 0)
    fc <- match(setdiff(c_idx, pinned), c_idx)
    g_c <- s_hat$gradient[c_idx][fc]
    w_bar <- mean(input_data$weights)
    if (!is.null(vcov_result$It)) {
      fit$optimizer$concentration$decrement <- .blp_outer_decrement(vcov_result$It, g_c, w_bar)
    }
  }
  # The optimizer's failure code or cap at the share constraint's maximum: the
  # outer decrement certifies the point, where the curvature is positive definite and
  # the decrement below polish_control's tolerance. The curvature is the outer
  # objective's own, whatever the standard errors, from central differences of
  # its gradient (.blp_outer_hessian()): the variance's curvature along the
  # constraint omits the constants' score times the curvature of
  # delta(theta_c), which can turn a minimum's curvature positive, and under
  # "bhhh" it is the BHHH matrix's. The steps are 1e-3 of the BHHH diagonal's
  # scales at the estimate, as the polish takes them.
  if (blp && (.optimizer_failed(opt, optimizer) || .optimizer_capped(opt, optimizer))) {
    oh <- tryCatch(
      .blp_outer_hessian(blp_solve, opt$par[c_idx], s_hat,
                         1e-3 * .polish_scales(model_f, opt$par)[c_idx],
                         concentrate_control$max_iter),
      error = function(e) list(hessian = NULL, why = conditionMessage(e)))
    if (!is.null(oh$why)) {
      message("The outer certificate's differences could not be formed: ", oh$why, ".")
    }
    fit$optimizer$concentration$decrement <- if (is.null(oh$hessian)) {
      NA_real_
    } else {
      .blp_outer_decrement(oh$hessian[fc, fc, drop = FALSE], g_c, w_bar)
    }
    rm(oh)
    dec <- fit$optimizer$concentration$decrement
    if (isTRUE(dec < polish_control$tol_decrement)) {
      fit$message <- paste0("Outer decrement ", format(signif(dec, 3)),
                            " below tol_decrement; the optimizer: ",
                            paste(as.character(opt$message), collapse = "; "))
      fit$convergence <- if (identical(optimizer %||% "nloptr", "nloptr")) 1L else 0L
    } else {
      .warn_optimizer_stop(opt, optimizer, theta_init, NULL, scale_vars, FALSE,
                           decrement = dec %||% NA_real_, can_polish = FALSE,
                           scale = if (scale_vars != "none") map$scale)
    }
  }
  fit["vcov"] <- list(vcov_result$vcov)
  fit["se"] <- list(vcov_result$se)
  # A variance step that failed is recorded, on such fits only
  if (!is.null(vcov_result$error)) {
    fit["variance_error"] <- list(vcov_result$error)
  }
  if (keep_data) return(fit)
  fit["data"] <- list(NULL)  # the slot is kept, NULL
  fit
}


#' Prepare inputs for mixed logit estimation
#'
#' Prepares and validates inputs for mixed logit estimation routine.
#'
#' Rows are ordered by choice-situation id and, within a situation, by
#' alternative. With \code{person_col}, rows are ordered by decision maker
#' first, then by situation id and alternative, so that each decision maker's
#' situations are contiguous. A positional \code{weights} vector is read in
#' the prepared order, which is ascending id in the cross-section; with
#' \code{person_col} it is accepted only when the prepared order is also
#' ascending id, and an error otherwise points to \code{weights_col}, which is
#' aligned by id and is the safer interface.
#'
#' @param data Data frame containing choice data
#' @param id_col Name of the column identifying choice situations
#' @param alt_col Name of the column identifying alternatives
#' @param choice_col Name of the column indicating chosen alternative (1 = chosen, 0 = not chosen)
#' @param covariate_cols Vector of names of columns to be used as covariates;
#'   \code{NULL} where every coefficient is random. Each column is named
#'   once.
#' @param random_var_cols Vector of names of columns to be used as random
#'   variables, each named once (a column may also be in
#'   \code{covariate_cols}).
#' @param weights Optional vector of weights, one per choice situation in the
#'   prepared order (ascending id; see Details). If NULL, equal weights are
#'   used. All weights
#'   must be finite and strictly positive. With \code{person_col} they are
#'   decision-maker weights and must be constant within each decision maker.
#' @param weights_col Optional name of a column in \code{data} holding a
#'   per-row weight (constant within each choice situation, and within each
#'   decision maker when \code{person_col} is used; finite and strictly
#'   positive). Mutually exclusive with \code{weights}.
#' @param outside_opt_label The label of the outside option or of the base
#'   alternative, given in the class of the alternative column. With
#'   \code{include_outside_option = TRUE} it names the outside option's row of
#'   \code{alt_mapping}; rows of the data that carry it are kept, unlike in
#'   \code{prepare_mnl_data()}, as an inside alternative, so drop them first.
#'   Without the outside option it names the base alternative, coded first
#'   (with constants, its constant is normalized to 0); it must be one of the
#'   alternatives, and \code{NULL} (the default) makes the first alternative
#'   in sort order the base.
#' @param include_outside_option Logical indicating whether to include an outside option in the model.
#' @param rc_correlation Logical indicating whether random coefficients are correlated. Default is FALSE.
#' @param cluster_col Optional name of a column in \code{data} holding cluster
#'   labels for cluster-robust standard errors. Must be constant within each
#'   \code{id_col}, and within each decision maker when \code{person_col} is
#'   used (clusters must nest decision makers); collapsed to one label per
#'   choice situation and returned as \code{cluster}.
#' @param person_col Optional name of the column identifying decision makers
#'   (respondents). When supplied, all choice situations of a decision maker
#'   share one draw of the random coefficients (panel likelihood);
#'   \code{id_col} must still identify choice situations uniquely across the
#'   data set: an id under two decision makers is an error, even where a
#'   missing or infinite value would drop it, and a choice situation whose
#'   decision maker is missing is dropped like one with any other missing
#'   value. That drop goes by id, so a shared id one of whose copies has no
#'   decision maker in any row is dropped whole rather than reported.
#'   \code{NULL} (default) makes each choice situation its own decision maker
#'   (cross-sectional likelihood). Choice-based (WESML) samples
#'   are not supported with \code{person_col}: their weights vary with the
#'   chosen alternative, not by decision maker.
#' @returns A `choicer_data_mxl` object (list) containing:
#'   \itemize{
#'     \item `X`: Fixed-coefficient design matrix (sum(M) x K_x, double).
#'     \item `W`: Random-coefficient design matrix (sum(M) x K_w, double).
#'     \item `alt_idx`: Integer vector of alternative indices.
#'     \item `choice_idx`: Integer vector of chosen alternative indices.
#'     \item `M`: Integer vector with number of alternatives per choice situation.
#'     \item `N`: Number of choice situations.
#'     \item `weights`: Vector of weights.
#'     \item `cluster`: Vector of cluster labels (or `NULL`).
#'     \item `situation_ids`: Choice-situation ids in prepared (sorted) order.
#'     \item `Ti`: Number of choice situations of each decision maker, in
#'       prepared order (`NULL` without `person_col`).
#'     \item `person_ids`: Decision-maker ids in prepared order (`NULL`
#'       without `person_col`).
#'     \item `include_outside_option`: Logical flag.
#'     \item `rc_correlation`: Logical flag.
#'     \item `alt_mapping`: data.table mapping alternatives to summary statistics.
#'     \item `dropped_cols`: Names of the columns dropped, if any: without an
#'       outside option those that vary within no choice situation (see
#'       below), then collinear ones.
#'     \item `data_spec`: List with column-name metadata (incl. `person_col`).
#'     \item `random_var_dropped`: Only where columns of `random_var_cols`
#'       were dropped, or kept back from the collinearity check (see below):
#'       their positions in it, as a list of `within` (varying within no
#'       choice situation), `collinear` and, where columns were kept back,
#'       `kept_back` (at the end of `W`, in this order) and, of the collinear
#'       ones, `swapped` (dropped in place of a column kept back).
#'       `run_mxlogit()` reads it to match `rc_dist` and bounds to the columns
#'       of `W`.
#'   }
#' @section Covariates that vary within no choice situation:
#' A covariate with one value on all of a choice situation's alternatives, in
#' every situation (a decision maker's age, say, entered on its own), adds the
#' same amount to every alternative's utility within each situation. Without
#' an outside option it cancels from every utility difference, so the
#' likelihood does not depend on its coefficient: neither a fixed coefficient
#' nor a random coefficient's mean and its row of the Cholesky factor is
#' identified (with correlated random coefficients, the entries below it in
#' its column then count only jointly with the rest of their rows). The
#' preparation drops such columns of `covariate_cols` and
#' `random_var_cols` with a warning that names them (class
#' `choicer_unidentified_covariates`), and stops when no random coefficient
#' remains; `prepare_mxl_data()` lists them in `dropped_cols`. It compares
#' each choice situation's alternatives on their own, so in a panel a
#' covariate that changes between a decision maker's situations but within
#' none of them is dropped too. The comparison is exact and takes each column
#' alone: a covariate whose values differ across a situation's alternatives
#' only by rounding is not found, and leaves the information nearly singular.
#' Nor is a combination of columns that varies within no situation (`x` and
#' `x + age` differ by `age`), which leaves a combination of their fixed
#' coefficients, or of their random coefficients' means, unidentified:
#' `run_mxlogit()` finds it before the draws and pins one of them at 0, with a
#' warning (see "Identification" in its help). Such a
#' characteristic can still
#' shift choices through its interaction with an alternative's attribute or
#' constant. Dropping a random coefficient's column moves the random
#' coefficients after it to other dimensions of the Halton sequence, so their
#' estimates differ by simulation error from those of a fit that kept it.
#'
#' These columns are dropped before collinear ones are looked for, so that a
#' column of no use to the likelihood cannot decide which column that check
#' drops: entered after a task's start time (a timestamp, one value per task),
#' its end time is too close to it at that scale for the QR, which would drop
#' the end and keep the start. The check for collinear columns reads the
#' columns' levels, as before; two rules keep back columns that it would
#' drop, in their place in `X` and at the end of `W` (where the other random
#' coefficients keep their dimensions of the Halton sequence, and an `rc_dist`
#' with an entry for each of `random_var_cols` follows them). Without an outside
#' option a common origin cancels from every utility difference, so a column
#' comes back when the check run on the columns centered on their sample means
#' keeps it: two timestamps that differ by seconds look collinear at their
#' levels, not as deviations from their means. And under a diagonal Cholesky
#' factor a dropped column of `random_var_cols` can take part of the model
#' with it. Each random coefficient then adds a variance of its own to the
#' utility differences, and variances add up, none of them negative: with
#' random coefficients on `w1`, `w2` and `w1 + w2`, the third's spread is the
#' covariance of the first two's effects, which the choices reveal, where
#' dropping the third would restrict them to be uncorrelated. So where the
#' variances of the columns kept cannot add up to what a dropped column's
#' would add, that column comes back, and a column goes only where the others
#' make it redundant, in its levels and in its variance. The one that goes can
#' then be another than the check drops, and a message names the two: where
#' `w2` is `w1` for some decision makers and zero for the others, random
#' coefficients on `w2` and `w1 - w2` give the two groups any two variances,
#' and those on `w1` and `w2` only a larger one to the first. After such an
#' exchange, `run_mxlogit()` takes no `rc_dist` with a log-normal coefficient,
#' and no bounds on the random coefficients, by position: name the columns
#' that `W` keeps in `random_var_cols` to give them. Where the choice
#' situations
#' (a panel's decision makers) do not tell those columns' variances apart the
#' drop stands, and a message says when it restricts the model
#' (`rc_correlation = TRUE` covers what it leaves out, as a covariance of the
#' coefficients kept). The rule takes the random coefficients as normal. A set
#' of columns that depends only within choice situations keeps all of its
#' columns; the fit decides what its parameters identify (see "Identification"
#' in `run_mxlogit()`'s help). A random intercept for every alternative is
#' such a set. The intercepts enter the likelihood only through their
#' differences across alternatives, whose covariance has J(J - 1)/2 entries
#' for J alternatives. With three or more alternatives and a diagonal Cholesky
#' factor (J spreads), dropping one intercept would make the other
#' alternatives' differences from it uncorrelated, while the choices identify
#' every spread. With two alternatives, or with a full factor (J(J + 1)/2
#' entries), the intercepts have more parameters than that covariance has
#' entries, and the fit stops before the draws: leave one intercept out, which
#' under a full factor normalizes rather than restricts.
#'
#' With an outside option such a covariate moves the inside alternatives
#' against the outside option and is kept, with a message (none where no
#' situation has two alternatives: there every covariate is such a
#' covariate). With constants (`use_asc = TRUE` in `run_mxlogit()`), only its
#' variation between choice situations identifies a fixed coefficient or a
#' random coefficient's mean: a covariate with one value over the whole
#' sample is then collinear with the constants. A random coefficient's spread
#' can be identified otherwise too. Its draw moves every inside alternative of
#' a situation alike, which correlates their utilities within the situation
#' and, in a panel, across a decision maker's situations: with one value over
#' the whole sample, it is a random intercept for the inside alternatives. A
#' decision maker's repeated choices can identify that spread, as can
#' variation between choice situations in the other covariates or in the
#' choice sets. The shares of a single choice situation cannot: free
#' constants match them at any spread.
#'
#' A design built or edited by hand, or prepared by an earlier version, and
#' passed as `input_data` skips these drops. Without an outside option,
#' `run_mxlogit()` then pins such a covariate's fixed coefficient or random
#' coefficient's mean at 0, with a warning, and stops for its spread (see
#' "Identification" in its help); with `identification = "none"` the
#' Hessian's rows for such a covariate are zero, the information is singular,
#' and every standard error taken from the Hessian (`se_method` `"hessian"`,
#' `"sandwich"` and `"cluster"`) is `NA`.
#' @inheritSection prepare_mnl_data Column names
#' @inheritSection prepare_mnl_data Missing and non-finite values
#' @examples
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), w1 = rnorm(.N), w2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' input <- prepare_mxl_data(dt, "id", "alt", "choice", "x1", c("w1", "w2"))
#' str(input$X)
#' str(input$W)
#' @export
prepare_mxl_data <- function(
    data,
    id_col,
    alt_col,
    choice_col,
    covariate_cols,
    random_var_cols,
    weights = NULL,
    outside_opt_label = NULL,
    include_outside_option = FALSE,
    rc_correlation = FALSE,
    weights_col = NULL,
    cluster_col = NULL,
    person_col = NULL
) {

  ## Preliminary housekeeping --------------------------------------------------
  # Capture any choice-based-sampling provenance before column drops / coercion,
  # so it can be carried onto the returned object for the advanced pathway.
  cs_provenance <- attr(data, "choice_sampling")
  if (!is.null(person_col) && !is.null(cs_provenance)) {
    stop("`person_col` cannot be used with a choice-based (WESML) sample: ",
         "WESML weights are defined per choice situation (they vary with the ",
         "chosen alternative), so they cannot weight the panel likelihood ",
         "sum_n w_n log L_n, which has one weight per decision maker. Fit the ",
         "cross-sectional likelihood with the WESML weights instead, clustering ",
         "on the decision maker via `cluster_col`.", call. = FALSE)
  }

  # Check if all relevant variables are available
  needed <- c(id_col, alt_col, choice_col, covariate_cols, random_var_cols)
  if (!is.null(weights) && !is.null(weights_col)) {
    stop("Supply only one of `weights` or `weights_col`.")
  }
  if (!is.null(weights_col)) needed <- c(needed, weights_col)
  if (!is.null(cluster_col)) needed <- c(needed, cluster_col)
  if (!is.null(person_col)) needed <- c(needed, person_col)
  # Names first: they need no data, and reading the data can stop for a
  # missing bit64.
  .check_col_names(needed, alt_col)
  # A column named twice in one list would be two identical columns, one of
  # them dropped for collinearity without a word, and rc_dist and the bounds
  # named by the Cholesky factor could no longer say which (a column may be
  # in both lists: a fixed mean and a random deviation from it).
  for (arg in c("covariate_cols", "random_var_cols")) {
    cols <- if (arg == "covariate_cols") covariate_cols else random_var_cols
    if (anyDuplicated(cols)) {
      stop("`", arg, "` names a column more than once: ",
           paste(unique(cols[duplicated(cols)]), collapse = ", "), ".",
           call. = FALSE)
    }
  }
  rm(arg, cols)
  # The covariates are read in place from `src` (the caller's data, never
  # modified, when possible); only the index columns are copied into `dt`,
  # and X and W are gathered by source row at the end.
  prep_src <- .prep_source(data, needed)
  src <- prep_src$src
  if (!all(needed %in% names(src)))
    stop("Missing columns: ",
         paste(setdiff(needed, names(src)), collapse = ", "))
  dt <- .copy_cols(src, c(id_col, alt_col, choice_col, weights_col,
                          cluster_col, person_col))
  dt[, .choicer_row := seq_len(.N)]
  .int64_cols_to_double(dt, weights_col)

  ## Panel: choice situations nest in decision makers. Checked first: the
  ## drops below go by id, and would remove an id shared by decision makers
  ## from all of them, leaving this check nothing to find (and the per-id
  ## choice counts would misfire). Rows whose id or person is missing are
  ## left to the missing-value drop.
  if (!is.null(person_col)) {
    ids <- dt[[id_col]]
    persons <- dt[[person_col]]
    if (anyNA(ids) || anyNA(persons)) {
      known <- !(is.na(ids) | is.na(persons))
      ids <- ids[known]
      persons <- persons[known]
      rm(known)
    }
    n_persons_per_id <- .n_distinct_by(
      data.table::setDT(list(id = ids, person = persons)), "person", "id")
    rm(ids, persons)
    if (any(n_persons_per_id != 1L)) {
      stop("Each '", id_col, "' must belong to exactly one '", person_col,
           "': `id_col` must identify choice situations uniquely across ",
           "decision makers, but ", sum(n_persons_per_id != 1L), " id(s) ",
           "appear under several. If situation ids restart within each ",
           "decision maker, build a unique id, e.g. paste(", person_col, ", ",
           id_col, ").", call. = FALSE)
    }
  }

  ## Drop ids with missing observations ----------------------------------------
  has_na <- .rows_with_na(src, prep_src$scan)
  ids_to_drop <- unique(dt[[id_col]][has_na[dt$.choicer_row]])
  if (length(ids_to_drop) > 0) {
    # computed outside dt[...], where a column named ids_to_drop would mask it
    keep <- !(dt[[id_col]] %in% ids_to_drop)
    dt <- dt[keep]
    warning("Removed ", length(ids_to_drop),
            " choice situations containing missing values.")
  }
  if (nrow(dt) == 0) {
    stop("All choice situations removed due to missing values.")
  }

  ## Sanity checks ---------------------------------------------------------

  ## covariates must be numeric
  if (!all(vapply(match(covariate_cols, names(src)),
                  function(j) is.numeric(.subset2(src, j)), NA)))
    stop("All covariates must be numeric.")
  if (!all(vapply(match(random_var_cols, names(src)),
                  function(j) is.numeric(.subset2(src, j)), NA)))
    stop("All covariates must be numeric.")

  ## Drop ids with non-finite covariate values (Inf, -Inf) too, which would
  ## otherwise stop the collinearity check's qr() or the final checks with an
  ## error that does not name the column
  not_finite <- .rows_not_finite(
    src, unique(match(c(covariate_cols, random_var_cols), names(src))),
    dt$.choicer_row)
  ids_not_finite <- unique(dt[[id_col]][not_finite$rows])
  if (length(ids_not_finite) > 0) {
    # computed outside dt[...], where a column named ids_not_finite would
    # mask it
    keep <- !(dt[[id_col]] %in% ids_not_finite)
    dt <- dt[keep]
    .warn_not_finite(length(ids_not_finite), not_finite$cols)
  }
  rm(not_finite)
  if (nrow(dt) == 0) {
    stop("All choice situations removed due to non-finite covariate values.")
  }

  ## choice column must be 0 or 1
  if (!.is_zero_one(dt[[choice_col]]))
    stop("`", choice_col, "` must contain only 0 and 1.")

  ## Exactly one '1' per choice situation
  n_chosen <- .n_chosen_by(dt, choice_col, id_col)
  if (include_outside_option == FALSE && any(n_chosen != 1)) {
    stop("Each ", id_col, " must have exactly one chosen alternative (one '1' in ",
         choice_col, ").")
  }
  if (include_outside_option && any(n_chosen > 1)) {
    stop("Each ", id_col, " must have at most one chosen alternative (one '1' in ",
         choice_col, "). An id with no explicit choice is assumed to be outside option.")
  }

  ## Create integer alternative codes ------------------------------------------

  base_label <- !is.null(outside_opt_label) && include_outside_option==FALSE
  if (base_label) {
    levels <- c(outside_opt_label, sort(setdiff(unique(dt[[alt_col]]), outside_opt_label)))
  } else {
    levels <- sort(unique(dt[[alt_col]]))
  }

  dt <- .code_alternatives(dt, alt_col, levels)
  if (base_label) {
    .check_base_codes(dt$.choicer_alt_int, outside_opt_label, dt[[alt_col]],
                      alt_col, length(ids_to_drop), length(ids_not_finite))
  }

  ## Order rows ----------------------------------------------------------------
  ##   within each id: ascending alternative id
  ##   between ids   : ascending id
  ##   with person_col, first by decision maker, so that each decision maker's
  ##   situations are contiguous (the kernels' unit layout)
  data.table::setorderv(dt, c(person_col, id_col, ".choicer_alt_int"))

  ## index of each row within its choice set (computed outside dt[...], where
  ## a column named id_col would take the local's place)
  .choicer_idx <- data.table::rowidv(dt, cols = id_col)
  dt[, .choicer_idx_in_group := .choicer_idx]
  rm(.choicer_idx)

  ## Build objects -------------------------------------------------------------
  ## design matrices
  warn_once <- .int64_warn_once()  # a column can be in both X and W
  X <- warn_once(.gather_matrix(src, covariate_cols, dt$.choicer_row))
  W <- warn_once(.gather_matrix(src, random_var_cols, dt$.choicer_row))
  dt[, .choicer_row := NULL]
  .check_index_covariates(c(covariate_cols, random_var_cols),
                          c(id_col, alt_col, choice_col, weights_col,
                            cluster_col, person_col))

  ## alternative ids used for delta coefficients
  alt_idx <- as.integer(dt$.choicer_alt_int)                    # length == sum(M)

  ## M[i] - # alternatives per choice situation
  M <- .n_rows_by(dt, id_col)                                   # length N

  ## N: number of individuals / choice situations
  ids <- dt[[id_col]][!duplicated(dt[[id_col]])]  # vector of ids in *current* order
  N   <- length(ids)

  ## Panel layout: Ti[u] consecutive situations for decision maker u, in
  ## sorted person order; NULL in the cross-section. Built before the
  ## collinearity check, whose rule for W goes by likelihood unit (a person's
  ## situations are one unit). It cannot stop here: each id has one person,
  ## checked above, and the drops remove whole ids.
  Ti <- person_ids <- NULL
  if (!is.null(person_col)) {
    person <- .collapse_situation_col(dt, person_col, id_col, ids)
    person_ids <- unique(person)
    person_pos <- match(person, person_ids)
    Ti <- tabulate(person_pos, length(person_ids))
    stopifnot(!is.unsorted(person_pos))  # contiguous by construction (sort)
  }

  ## Covariates that vary within no choice situation, then collinear ones -----
  ## A covariate with one value on all of a situation's alternatives, in every
  ## situation, moves every alternative's utility alike. Without an outside
  ## option it cancels from the choice probabilities: neither its fixed
  ## coefficient nor a random coefficient's mean and row of the Cholesky factor
  ## is identified, and the Hessian's rows for them are exactly zero (each
  ## situation's covariates are centered on one of its alternatives), so every
  ## Hessian-based standard error would be NA. Such columns are dropped with a
  ## warning; with an outside option they are kept, with a message
  ## (.check_within_variation()). The design is read in prepared order, a
  ## situation at a time, after the index columns' check (an index column
  ## entered as a covariate is that check's error). Without an outside option
  ## this comes before the collinearity check, as in the hierarchical Bayes
  ## preparation: such a column, of no use to the likelihood, could otherwise
  ## decide which column that check drops (a timestamp next to the time a
  ## task ended: at their scale the QR finds the two collinear). With one, it
  ## comes after, so that its message names no column the QR drops.
  ##
  ## The collinearity check reads the columns' levels, as before, and two
  ## rules keep back columns it drops (.collinear_keep(), .mxl_diag_spreads()):
  ## in their place in X, so that the fit's parameters follow covariate_cols,
  ## and after W's other columns, so that those keep their dimensions of the
  ## Halton sequence and their Cholesky names:
  ## (a) without an outside option, a common origin cancels from every
  ##     utility difference, so a column is kept back when the QR on the
  ##     columns centered on their sample means keeps it (two time stamps
  ##     seconds apart look collinear at their levels);
  ## (b) under a diagonal Cholesky factor, a drop leaves the model as it was
  ##     only where the variance that the dropped column's random coefficient
  ##     adds to the units' utility differences is a sum, with nonnegative
  ##     weights, of those the kept columns' add (a random coefficient on
  ##     w1 + w2 next to those on w1 and w2 carries a covariance that they do
  ##     not). Elsewhere W keeps columns that add up to all the others':
  ##     drops come back, and a kept column that they make redundant, in its
  ##     level and in its variance, can go instead. Where the units do not
  ##     tell those columns' variances apart, the drops stand, and a message
  ##     says that they restrict the model.
  ## Neither rule drops a column for a dependence within choice situations
  ## alone (a dummy for every alternative, or x next to x + age): that is
  ## decided when the model is fitted, which knows rc_dist and the bounds
  ## (run_mxlogit()'s identification check). A matrix is subset only where it
  ## loses or reorders a column.
  ## w_pos: the positions in random_var_cols of W's columns, which
  ## run_mxlogit() needs to match rc_dist and bounds to the kept columns (the
  ## names repeat nowhere, but a W edited by hand may have lost them).
  ## w_swapped: those dropped in place of a column that comes back.
  w_pos <- seq_along(random_var_cols)
  w_within <- integer()
  dropped_vars <- character()
  if (!include_outside_option) {
    keep <- .check_within_variation(
      list(covariate_cols = X, random_var_cols = W), M, FALSE)
    if (!all(keep$covariate_cols)) {
      dropped_vars <- colnames(X)[!keep$covariate_cols]
      X <- X[, keep$covariate_cols, drop = FALSE]
      if (ncol(X) == 0L) dimnames(X) <- NULL  # as gathered for no covariates
    }
    if (!all(keep$random_var_cols)) {
      dropped_vars <- c(dropped_vars, colnames(W)[!keep$random_var_cols])
      w_within <- w_pos[!keep$random_var_cols]
      w_pos <- w_pos[keep$random_var_cols]
      W <- W[, keep$random_var_cols, drop = FALSE]
    }
    rm(keep)
  }
  X_res <- .collinear_keep(X, include_outside_option)
  W_res <- .collinear_keep(W, include_outside_option)
  w_restricts <- FALSE
  w_swap <- NULL
  w_swapped <- integer()
  if (!isTRUE(rc_correlation) && length(W_res$gone) > 0L) {
    rule_b <- .mxl_diag_spreads(W, M, Ti, include_outside_option,
                                c(W_res$kept, W_res$back), W_res$gone)
    W_res <- list(
      kept = setdiff(W_res$kept, rule_b$out),
      back = sort(c(setdiff(W_res$back, rule_b$out), rule_b$back)),
      gone = sort(c(setdiff(W_res$gone, rule_b$back), rule_b$out)))
    if (length(rule_b$out) > 0L) {
      w_swap <- c(out = paste(colnames(W)[rule_b$out], collapse = ", "),
                  back = paste(colnames(W)[rule_b$back], collapse = ", "))
      w_swapped <- w_pos[rule_b$out]
    }
    w_restricts <- rule_b$restricts
    rm(rule_b)
  }
  x_gone <- colnames(X)[X_res$gone]
  w_gone <- colnames(W)[W_res$gone]
  w_collinear <- w_pos[W_res$gone]
  w_back <- w_pos[W_res$back]
  X <- .keep_columns(X, X_res)
  W <- .keep_columns(W, W_res, at_end = TRUE)
  for (gone in list(x_gone, w_gone)) {
    if (length(gone) > 0L) {
      message("The following variables were dropped due to collinearity: ",
              paste(gone, collapse = ", "))
    }
  }
  if (!is.null(w_swap)) {
    message("Under a diagonal Cholesky factor, the collinearity check drops ",
            w_swap[["out"]], " rather than ", w_swap[["back"]], ": the variances ",
            "of the random coefficients kept add up to any that those dropped ",
            "would give the utilities, which would not hold the other way ",
            "around, since no variance is negative.")
  }
  if (w_restricts) {
    message("Under a diagonal Cholesky factor, dropping ",
            paste(w_gone, collapse = ", "), " restricts the model: the choices ",
            "can reveal variances that the random coefficients dropped would ",
            "add and that those kept cannot add up to. rc_correlation = TRUE ",
            "covers them, as a covariance of the coefficients kept.")
  }
  # The columns dropped: those that vary within no choice situation, of X
  # then of W, then the collinear ones of X and of W
  dropped_vars <- c(dropped_vars, x_gone, w_gone)
  rm(X_res, W_res, w_pos, x_gone, w_gone, w_swap, w_restricts, gone)
  if (include_outside_option) {
    .check_within_variation(list(covariate_cols = X, random_var_cols = W), M,
                            TRUE)
  }
  if (length(random_var_cols) > 0L && ncol(W) == 0L) {
    stop("No random coefficient remains: the preparation dropped every ",
         "column of `random_var_cols` (collinear columns, and without an ",
         "outside option those that vary within no choice situation).",
         call. = FALSE)
  }

  ## With person_col, a positional `weights` vector is read in the prepared
  ## order, which is decision maker first; unless that is also ascending-id
  ## order, a vector built in id order would be silently misaligned.
  if (!is.null(person_col) && !is.null(weights) && !.ids_sorted(ids)) {
    stop("With `person_col`, choice situations are reordered by decision ",
         "maker, so a positional `weights` vector is ambiguous. Supply the ",
         "weights as a column via `weights_col` (aligned by id).",
         call. = FALSE)
  }

  ## Collapse a row-level weight column to one weight per choice situation.
  ## Done AFTER ordering/filtering so alignment is by id, never by position.
  if (!is.null(weights_col)) {
    if (!is.numeric(dt[[weights_col]])) {
      stop("`", weights_col, "` must be numeric.")
    }
    nuniq <- .n_distinct_by(dt, weights_col, id_col)
    if (any(nuniq != 1L)) {
      stop("`", weights_col, "` must be constant within each '", id_col,
           "' (one weight per choice situation).")
    }
    weights <- .first_by(dt, weights_col, id_col, ids)
    if (any(!is.finite(weights))) {
      stop("`", weights_col, "` produced non-finite weights.")
    }
  }

  ## Collapse a row-level cluster column to one label per choice situation
  ## (same alignment discipline as weights_col).
  cluster <- if (!is.null(cluster_col)) {
    .collapse_situation_col(dt, cluster_col, id_col, ids)
  }

  ## choice_idx[i] - 1-based index *within* the choice set data
  ## 0 == outside option (only if chosen = 0 for all inside options & include_outside_option == TRUE)
  chosen <- dt[[choice_col]] == 1
  if (include_outside_option) {
    # start with all-zero (everyone assumed to pick the outside good), then
    # match the chosen rows' ids (at most one per id) to the master index
    choice_idx <- integer(N)
    choice_idx[match(dt[[id_col]][chosen], ids)] <-
      dt$.choicer_idx_in_group[chosen]
  } else {
    # exactly one explicit choice per id
    choice_idx <- dt$.choicer_idx_in_group[chosen]
  }
  rm(chosen)

  # Weights default = 1
  if (is.null(weights)) weights <- rep(1, N)
  weights <- .int64_to_double(weights, "`weights`")

  ## Weights must be finite and strictly positive. Validated here so every
  ## resolution path (weights=, weights_col=, and the uniform default) is
  ## covered.
  .check_weights(weights)

  ## Panel: the likelihood has one term per decision maker, so weights and
  ## cluster labels must be constant within each (identity otherwise).
  units <- list(M = M, Ti = Ti)
  .to_units(weights, units, "Weights")
  .to_units(cluster, units, "`cluster_col`")

  ## Alternative summary -------------------------------------------------------
  ## One inside-alternative aggregation; the outside branch only prepends its
  ## synthetic alt_int = 0 row.
  alt_mapping <- .alt_counts(dt, alt_col, choice_col)
  if (include_outside_option) {
    outside_alt_mapping <- data.table::data.table(alt_int=0L, N_OBS = N, N_CHOICES = sum(choice_idx == 0L))
    outside_alt_mapping[[alt_col]] <- outside_opt_label
    alt_mapping <- list(outside_alt_mapping, alt_mapping) |>
      data.table::rbindlist(use.names = TRUE, fill = TRUE)
    data.table::setcolorder(alt_mapping, c("alt_int", alt_col, "N_OBS", "N_CHOICES"))
  }

  alt_mapping[, `:=`(
    TAKE_RATE = N_CHOICES / N_OBS,
    MKT_SHARE = N_CHOICES / sum(N_CHOICES)
  )]

  ## Final validity checks -----------------------------------------------------
  stopifnot(
    length(alt_idx)    == nrow(X),
    length(choice_idx) == N,
    length(M)          == N,
    length(weights)    == N,
    is.null(Ti) || sum(Ti) == N,
    all(is.finite(X)),
    all(is.finite(W))
  )

  ## Return output -------------------------------------------------------------
  out <- structure(
    list(
      X           = X,
      W           = W,
      alt_idx     = alt_idx,
      choice_idx  = as.integer(choice_idx),
      M           = M,
      N           = N,
      weights     = weights,
      cluster     = cluster,
      situation_ids = ids,
      Ti          = Ti,
      person_ids  = person_ids,
      include_outside_option = include_outside_option,
      rc_correlation = rc_correlation,
      alt_mapping = alt_mapping[],
      dropped_cols = dropped_vars,
      data_spec = list(
        id_col = id_col,
        alt_col = alt_col,
        choice_col = choice_col,
        covariate_cols = covariate_cols,
        random_var_cols = random_var_cols,
        outside_opt_label = outside_opt_label,
        person_col = person_col
      )
    ),
    class = "choicer_data_mxl"
  )
  if (length(w_within) > 0L || length(w_collinear) > 0L ||
      length(w_back) > 0L) {
    out$random_var_dropped <- list(within = w_within, collinear = w_collinear)
    if (length(w_back) > 0L) out$random_var_dropped$kept_back <- w_back
    if (length(w_swapped) > 0L) out$random_var_dropped$swapped <- w_swapped
  }
  if (!is.null(cs_provenance)) {
    attr(out, "choice_sampling") <- cs_provenance
  }
  out
}

#' Halton draws for mixed logit
#'
#' Create halton normal draws in appropriate format for mixed logit estimation
#'
#' Draw unit \eqn{i} receives the \eqn{S} consecutive points
#' \eqn{(i - 1)S + 1, \ldots, iS} of the \eqn{K_w}-dimensional Halton sequence
#' of \code{randtoolbox::halton()}, mapped to standard normals. The cube
#' takes \eqn{8 K_w S N} bytes and is filled a block of units at a time, so it
#' never holds a second copy of the sequence. Store mode supports at most
#' \eqn{2^{31} - 1} points (\eqn{S \times N}), the largest starting index
#' \code{halton(start = )} accepts; \code{draws = "generate"} in
#' \code{\link{run_mxlogit}} has no such limit and never materializes the cube.
#' \code{predict()}, \code{logsum()}, \code{consumer_surplus()},
#' \code{elasticities()}, \code{diversion_ratios()}, \code{blp()} and
#' \code{gof()} on a store-mode fit with up to 128 random coefficients do not
#' build their cube (one block per choice situation) with this function: they
#' form the same draws on the fly, from the same uniforms mapped by R's
#' \code{qnorm()} (bit for bit where randtoolbox and choicer are compiled
#' with the same floating-point contraction, as on CRAN's platforms).
#'
#' @param S Number of draws per draw unit
#' @param N number of draw units: choice situations, or decision makers for a
#'   panel fit (\code{person_col} in \code{\link{run_mxlogit}})
#' @param K_w dimension of random coefficients (number of columns in W matrix)
#' @returns K_w x S x N array with halton standard normal draws
#' @examples
#' draws <- get_halton_normals(S = 50, N = 10, K_w = 2)
#' dim(draws)  # 2 x 50 x 10
#' @importFrom randtoolbox halton
#' @export
get_halton_normals <- function(S, N, K_w) {
  if (!.whole_number(S)) stop("`S` must be a single positive whole number.")
  if (!.whole_number(N)) stop("`N` must be a single positive whole number.")
  if (!.whole_number(K_w)) stop("`K_w` must be a single positive whole number.")
  if (!.halton_points_ok(S, N)) stop(.halton_points_msg(as.numeric(S) * N))
  .halton_cube(S, N, K_w)
}

#' A single positive whole number, as get_halton_normals() takes S, N, K_w
#' @noRd
.whole_number <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 && x == round(x)
}

#' Whether S * N points of the Halton sequence are within randtoolbox's reach
#'
#' `randtoolbox::halton(start = )` takes an int start, so store-mode draws
#' reach at most 2^31 - 1 points.
#' @noRd
.halton_points_ok <- function(S, N) as.numeric(S) * N <= .Machine$integer.max

#' The error for store-mode draws past randtoolbox's largest start
#' @param n_points S * N.
#' @noRd
.halton_points_msg <- function(n_points) {
  paste0("A store-mode draw cube needs S * N = ",
         format(n_points, big.mark = ",", scientific = FALSE),
         " points of the Halton sequence, more than 2^31 - 1, the largest ",
         "starting index randtoolbox::halton(start = ) accepts. Refit with ",
         "run_mxlogit(draws = \"generate\").")
}

#' Points start, ..., start + n - 1 of the Halton sequence, as normals
#'
#' `randtoolbox::halton()`'s n x K_w matrix (a vector when K_w = 1).
#' `halton(start = )` (randtoolbox >= 1.31.0) reproduces any slice of the
#' sequence bit for bit, so every way of cutting it into calls gives the same
#' draws.
#' @noRd
.halton_points <- function(start, n, K_w) {
  randtoolbox::halton(n = n, dim = K_w, normal = TRUE, start = start)
}

#' Fill the store-mode Halton cube a block of draw units at a time
#'
#' Unit i's draws are points (i - 1) * S + 1, ..., i * S of the sequence.
#' `randtoolbox::halton(start = )` (randtoolbox >= 1.31.0) reproduces any slice
#' of the full sequence bit for bit, so the blocks give exactly the draws of a
#' single call over all S * N points. They avoid that call's copies of the
#' whole sequence and its 32-bit offsets into the output, which overflow past
#' 2^31 - 1 values.
#'
#' @param S,N,K_w As in [get_halton_normals()], already validated.
#' @param block Target number of values generated per `halton()` call; a
#'   block holds at least one unit.
#' @returns K_w x S x N array.
#' @noRd
.halton_cube <- function(S, N, K_w, block = 2^22) {
  eta <- array(0, dim = c(K_w, S, N))
  units_per_block <- max(1, floor(block / (as.numeric(S) * K_w)))
  i0 <- 1
  while (i0 <= N) {
    i1 <- min(N, i0 + units_per_block - 1)
    # (S * (i1 - i0 + 1)) x K_w, or a vector when K_w = 1; its transpose is
    # eta[, , i0:i1] in memory order either way.
    h <- .halton_points((i0 - 1) * S + 1, S * (i1 - i0 + 1), K_w)
    eta[, , i0:i1] <- t(h)
    i0 <- i1 + 1
  }
  eta
}


#' Keep the likelihood kernel's overflow sentinel above the optimizer's path
#'
#' `mxl_loglik_gradient_parallel()` returns `objective = 1e10` with a zero
#' gradient and `overflow = TRUE` where the utilities overflow, so that a
#' line search backtracks. A finite objective can also equal 1e10, so only
#' the explicit flag identifies the sentinel. That flag marks the sentinel
#' alone; the multinomial and nested logit kernels' flag also marks a clamped
#' log-probability, whose objective is finite, and gradient entries set to
#' 0, so their objectives must not be wrapped here.
#' Its objective is otherwise finite however poor the fit, and unbounded, so
#' after a start above 1e10 (a badly scaled warm start at population scale)
#' the fixed sentinel would look like an improvement. Wraps `eval_f` to report
#' the sentinel as ten times the largest objective seen so far, and never
#' below 1e10; objectives are negated log-likelihoods, hence nonnegative.
#'
#' @param eval_f Function of theta returning `list(objective, gradient, overflow)`.
#' @param f_max The largest objective known before the first call (the
#'   profile likelihood's solved start), 0 by default.
#' @returns The wrapped function.
#' @noRd
.lift_sentinel <- function(eval_f, f_max = 0) {
  force(f_max)
  function(theta) {
    res <- eval_f(theta)
    if (isTRUE(res$overflow)) {
      res$objective <- max(1e10, min(10 * f_max, .Machine$double.xmax))
    } else if (is.finite(res$objective)) {
      f_max <<- max(f_max, res$objective)
    }
    res$overflow <- NULL
    res
  }
}


#' Resolve draw parameters for post-estimation regeneration sites
#'
#' When the fitted object used generate mode, returns an empty placeholder cube
#' plus the three gen_* integers. When in store mode, materialises the Halton
#' cube from the stored metadata. The estimation-type sites (Hessian, scores,
#' conditional tastes) use it; the prediction sites use .mxl_pred_draws(),
#' whose kernels form the store-mode draws on the fly.
#'
#' @param draws_info List from a fitted choicer_mxl object.
#' @param N Number of draw blocks: the number of likelihood units,
#'   `length(.unit_first(d))`, which is the number of decision makers for a
#'   panel fit.
#' @noRd
.mxl_gen_params <- function(draws_info, N = draws_info$N) {
  mode <- draws_info$mode %||% "store"
  if (mode == "generate") {
    list(
      eta_draws    = array(0, dim = c(draws_info$K_w, 0L, 0L)),
      gen_seed     = as.integer(draws_info$seed),
      # "owen" is the legacy serialized label for the same position-wise
      # permutation. Read it silently so old fitted objects keep working.
      gen_scramble = if (draws_info$scramble %in% c("permuted", "owen")) 1L else 0L,
      gen_S        = as.integer(draws_info$S)
    )
  } else {
    list(
      eta_draws    = get_halton_normals(draws_info$S, N, draws_info$K_w),
      gen_seed     = -1L,
      gen_scramble = 1L,
      gen_S        = 0L
    )
  }
}

#' Bytes as a size in binary units (1 GiB = 2^30 bytes), for messages
#' @noRd
.format_bytes <- function(bytes) {
  format(structure(bytes, class = "object_size"), units = "auto",
         standard = "IEC", digits = 2L)
}

#' Warn before a store-mode fit builds a draw cube above the budget
#'
#' The cube is held for the whole fit, and the estimation-type post-estimation
#' functions rebuild it; generate mode stores none. Called only where
#' get_halton_normals() will build it: above 2^31 - 1 points it stops instead.
#'
#' @param S,n_units,K_w Draws per unit, likelihood units, random coefficients.
#' @param panel Whether the units are decision makers (`person_col`).
#' @noRd
.warn_store_cube <- function(S, n_units, K_w, panel) {
  # get_halton_normals() reports invalid arguments, and stops past 2^31 - 1
  # points
  if (!.whole_number(S) || !.whole_number(n_units) || !.whole_number(K_w) ||
      !.halton_points_ok(S, n_units)) {
    return(invisible())
  }
  bytes <- 8 * as.numeric(K_w) * S * n_units
  if (bytes <= .mxl_cube_budget()) return(invisible())
  big <- function(x) format(x, big.mark = ",", scientific = FALSE)
  # immediate.: the fit that follows can take hours, or run out of memory
  # (unless the user ignores warnings, options(warn = -1), which it would
  # override)
  warning(sprintf(paste0(
    "draws = \"store\" will hold %s of Halton draws (%s %s x %s %s x %d ",
    "random %s) while the model is fitted, and vcov(type = ), wesml_vcov() ",
    "and conditional_tastes() rebuild them whole. draws = \"generate\" forms ",
    "the draws on the fly and stores none (with scramble = \"none\", the same ",
    "Halton points)."),
    .format_bytes(bytes), big(n_units),
    if (panel) "decision makers" else "choice situations", big(S),
    ngettext(S, "draw", "draws"), K_w,
    ngettext(K_w, "coefficient", "coefficients")),
    call. = FALSE, immediate. = !isTRUE(getOption("warn") < 0))
}

#' Byte budget of a store-mode estimation cube
#'
#' `run_mxlogit()` warns before it builds an estimation cube larger than it
#' (`.warn_store_cube()`). 1 GiB; a function so that tests can lower it with
#' `local_mocked_bindings()`.
#' @noRd
.mxl_cube_budget <- function() 2^30

#' The `gen_scramble` code of store-mode draws formed on the fly
#'
#' The prediction kernels map the generator's identity-permutation uniforms,
#' which are `randtoolbox::halton()`'s points (bit for bit when both are
#' compiled with the same floating-point contraction; see
#' `HaltonGen::fill_uniforms()`), to normals with R's `qnorm()`, as
#' [get_halton_normals()] does (`MXL_STORE_POINTS` in src/mxlogit.cpp).
#' @noRd
.MXL_STORE_POINTS <- 2L

#' Dimensions the on-the-fly generator supports (its primes table,
#' `HALTON_N_PRIMES` in src/halton.h)
#' @noRd
.HALTON_MAX_DIM <- 128L

#' Draw arguments of an MXL prediction kernel
#'
#' Generate mode: an empty cube and the generator's seed, scramble and S.
#' Store mode: an empty cube and the generator's arguments for the store-mode
#' points (`.MXL_STORE_POINTS`): the kernel forms each choice situation's
#' block of S draws on the fly, those of the K_w x S x N cube
#' [get_halton_normals()] builds (see `.MXL_STORE_POINTS` for the
#' bit-for-bit condition), which it never holds. With more random
#' coefficients than the generator's primes table covers, the cube itself.
#' S and K_w are checked as get_halton_normals() checks them.
#'
#' @param draws_info The fit's draw metadata.
#' @param N Number of choice situations.
#' @param what The calling function, named in the error when `draws_info` is
#'   missing.
#' @returns List with `eta_draws`, `gen_seed`, `gen_scramble` and `gen_S`.
#' @noRd
.mxl_pred_draws <- function(draws_info, N, what) {
  if (is.null(draws_info)) {
    stop(what, " requires draws_info from a fitted MXL model.", call. = FALSE)
  }
  if ((draws_info$mode %||% "store") == "generate") {
    return(.mxl_gen_params(draws_info))
  }
  K_w <- draws_info$K_w
  S <- draws_info$S
  if (!.whole_number(S)) {
    stop("`S` must be a single positive whole number.", call. = FALSE)
  }
  if (!.whole_number(K_w)) {
    stop("`K_w` must be a single positive whole number.", call. = FALSE)
  }
  if (K_w > .HALTON_MAX_DIM) {
    return(list(eta_draws = get_halton_normals(S, N, K_w), gen_seed = -1L,
                gen_scramble = 1L, gen_S = 0L))
  }
  list(eta_draws = array(0, dim = c(K_w, 0L, 0L)), gen_seed = 0L,
       gen_scramble = .MXL_STORE_POINTS, gen_S = as.integer(S))
}
