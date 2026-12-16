
# S3 methods for choicer_fit objects

# Display names for model types
model_display_name <- function(model) {
  switch(model,
    mnl = "Multinomial Logit (MNL)",
    mxl = "Mixed Logit (MXL)",
    nl  = "Nested Logit (NL)",
    mnp = "Bayesian Multinomial Probit (MNP)",
    hmnl = "Hierarchical Bayesian Multinomial Logit (HMNL)",
    hmnp = "Hierarchical Bayesian Multinomial Probit (HMNP)",
    model
  )
}

# --- print -------------------------------------------------------------------

#' Print a choicer_fit object
#'
#' Prints a brief summary of the fitted model.
#' Coefficient rows are displayed by `summary(x, print_asc = )`; see
#' [summary.choicer_mnl()] for ASC display selection.
#'
#' @param x A choicer_fit object.
#' @param ... Additional arguments (ignored).
#' @returns The object invisibly.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' print(fit)
#' }
#' @export
print.choicer_fit <- function(x, ...) {
  cat(model_display_name(x$model), "model\n")
  cat("  N obs:", x$nobs, " | Parameters:", .n_params_label(x), "\n")
  if (!is.null(x$n_persons)) {
    cat("  Respondents:", x$n_persons, "(panel likelihood)\n")
  }
  cat("  Log-likelihood:", format(x$loglik, digits = 6), "\n")
  cat("  AIC:", format(-2 * x$loglik + 2 * .n_free(x), digits = 6), "\n")
  if (!is.na(x$convergence)) {
    cat("  Convergence:", x$convergence, "(", x$message, ")\n")
  }
  invisible(x)
}

#' The number of parameters a fit estimated
#'
#' All but those pinned by `lower == upper`, the caller's or the
#' identification check's: a fit that pins a parameter at 0 is the fit
#' without it, and has its degrees of freedom.
#' @param x A fit, or its summary.
#' @returns A whole number.
#' @noRd
.n_free <- function(x) {
  x$n_params - length(unlist(x[["pinned", exact = TRUE]]))
}

#' The number of parameters, for a print
#' @param x As for `.n_free()`.
#' @returns The number estimated, with the number pinned, if any.
#' @noRd
.n_params_label <- function(x) {
  n <- .n_free(x)
  if (isTRUE(n < x$n_params)) paste0(n, " (and ", x$n_params - n, " pinned)") else n
}

# --- coef --------------------------------------------------------------------

#' Extract coefficients from a choicer_fit object
#'
#' @param object A choicer_fit object.
#' @param ... Additional arguments (ignored).
#' @returns Named numeric vector of estimated coefficients.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' coef(fit)
#' }
#' @export
coef.choicer_fit <- function(object, ...) {
  object$coefficients
}

# --- vcov --------------------------------------------------------------------

#' Extract variance-covariance matrix from a choicer_fit object
#'
#' With no arguments, returns the variance-covariance matrix implied by the
#' fit's own \code{se_method} (triggering lazy computation if needed). Passing
#' \code{type} recomputes a different variance estimator post hoc from the
#' stored data — no refit needed (requires \code{keep_data = TRUE}):
#' \describe{
#'   \item{\code{"hessian"}}{Inverse of the analytical negated Hessian (the
#'     numerical one for a nested logit fitted with
#'     \code{se_method = "numeric"}).}
#'   \item{\code{"bhhh"}}{Inverse of the BHHH/OPG information
#'     \eqn{\sum_i w_i s_i s_i'}.}
#'   \item{\code{"robust"}}{Huber-White sandwich
#'     \eqn{A^{-1} (\sum_i w_i^2 s_i s_i') A^{-1}} — also the valid WESML
#'     variance under choice-based weighting.}
#'   \item{\code{"cluster"}}{Cluster-robust sandwich
#'     \eqn{A^{-1} (\sum_g g_g g_g') A^{-1}} with
#'     \eqn{g_g = \sum_{i \in g} w_i s_i} the within-cluster sum of weighted
#'     scores. Requires \code{cluster} (or a fit made with
#'     \code{cluster_col}). No small-sample correction is applied.}
#' }
#' Here \eqn{i} indexes \emph{likelihood units}: choice situations, or
#' decision makers for a mixed logit fitted with \code{person_col} (panel
#' likelihood). For repeated choices by the same decision maker in a
#' cross-sectional fit, cluster on the decision maker.
#'
#' Note (mixed logit): without \code{person_col}, clustering repairs the
#' \emph{inference}, not the \emph{likelihood}. The cross-sectional
#' likelihood treats each choice situation as an independent draw from the
#' mixing distribution; on panel data it is a composite likelihood that
#' still targets the population taste distribution \eqn{f(\beta \mid
#' \theta)}, just inefficiently. \code{type = "cluster"} makes the point
#' estimates' standard errors robust to within-person dependence but does
#' not recover the efficiency of the panel likelihood (\code{person_col}).
#' With \code{person_col} the scores are per decision maker, so
#' \code{type = "robust"} is already clustered by decision maker; cluster
#' labels must then nest decision makers (be constant within each), and
#' \code{type = "cluster"} adds something only for coarser groups such as
#' households or markets.
#'
#' For a mixed logit fitted with \code{concentrate_out_asc = "blp"}, every
#' \code{type} is the share-constrained estimator's variance, with the same
#' meaning of the types (\code{\link{run_mxlogit}}, "Share-matching
#' constants").
#'
#' @param object A choicer_fit object.
#' @param type \code{NULL} (default; return the as-fitted vcov) or one of
#'   \code{"hessian"}, \code{"bhhh"}, \code{"robust"}, \code{"cluster"}.
#' @param cluster Cluster labels for \code{type = "cluster"}, one per choice
#'   situation (collapsed to one per decision maker for a panel mixed logit
#'   fit). Alignment to the prepared (id-sorted) choice situations is
#'   handled as follows:
#'   \itemize{
#'     \item \strong{Named} (recommended): names are matched against the
#'       choice-situation ids, so the vector is safe in any order. Build it by
#'       naming your per-situation labels with the id values.
#'     \item \strong{Unnamed}: taken to be in the prepared order (ascending
#'       id), with a warning; for a panel fit whose prepared order (decision
#'       maker, then id) differs from id order, an unnamed vector is
#'       rejected — name it by choice-situation id or use \code{cluster_col}.
#'   }
#'   Defaults to the labels stored at fit time via \code{cluster_col} (already
#'   aligned). Supplying \code{cluster} without \code{type} implies
#'   \code{type = "cluster"}. The safest route is to pass \code{cluster_col=}
#'   at fit time, which sidesteps post-hoc alignment entirely.
#' @param ... Additional arguments (ignored).
#' @returns Named variance-covariance matrix, or NULL if unavailable: when
#'   the information is singular, or when the variance failed at fit time (the
#'   fit warned, and its \code{variance_error} holds the error; see
#'   \code{\link{run_mnlogit}}). For such a fit, \code{type} computes the
#'   variance from the stored data and returns it; the fit itself keeps its
#'   \code{NA} standard errors. Removing the record,
#'   \code{fit$variance_error <- NULL}, lets \code{summary()} and the other
#'   methods compute the variance each time they need it.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, person := rep(1:10, each = 5)[id]]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' vcov(fit)                          # as fitted (hessian)
#' vcov(fit, type = "robust")         # Huber-White, post hoc
#' # named by situation id -> safe regardless of order
#' cl <- dt[, person[1L], by = id]
#' vcov(fit, type = "cluster", cluster = setNames(cl$V1, cl$id))
#' }
#' @export
vcov.choicer_fit <- function(object, type = NULL, cluster = NULL, ...) {
  if (is.null(type)) {
    if (is.null(cluster)) {
      object <- ensure_vcov(object)
      return(object$vcov)
    }
    type <- "cluster"
  }
  type <- match.arg(type, c("hessian", "bhhh", "robust", "cluster"))
  res <- .assemble_score_vcov(object, type = type, cluster = cluster)
  if (!is.null(res$vcov)) {
    nms <- names(object$coefficients)
    rownames(res$vcov) <- nms
    colnames(res$vcov) <- nms
  }
  res$vcov
}

# --- wesml_vcov (robust / sandwich) -----------------------------------------

#' Robust (sandwich) variance for a weighted / choice-based logit fit
#'
#' Recomputes the robust Huber-White sandwich variance
#' \eqn{V = A^{-1} B A^{-1}} for a fitted multinomial (MNL), mixed (MXL) or
#' nested (NL) logit, where the bread
#' \eqn{A = \sum_i w_i (-H_i)} is the weighted negated Hessian and the meat
#' \eqn{B = \sum_i w_i^2 s_i s_i'} is the weight-squared outer product of the
#' per-individual scores. This is the appropriate variance under choice-based
#' (endogenous stratified) / WESML weighting, where the inverse-Hessian and the
#' ordinary BHHH variance are invalid. It can be called on any fitted model
#' (e.g. one estimated with \code{se_method = "hessian"}) to obtain robust
#' standard errors post hoc, without refitting.
#'
#' If the stored weights are uniform (all equal), a warning is emitted: the
#' returned variance is then the ordinary robust (Huber-White) variance, not a
#' WESML-weighted variance. Refit with WESML weights for a choice-based-sampling
#' correction.
#'
#' @param object A fitted \code{choicer_mnl}, \code{choicer_mxl} or
#'   \code{choicer_nl} object (requires \code{keep_data = TRUE}).
#' @param type Either \code{"vcov"} (default) to return the variance-covariance
#'   matrix or \code{"se"} to return the standard-error vector.
#' @param ... Unused.
#' @returns A variance-covariance matrix (\code{type = "vcov"}) or a named
#'   numeric vector of standard errors (\code{type = "se"}), in the raw
#'   parameter space.
#' @seealso \code{\link{wesml_weights}}, \code{\link{sample_by_choice}},
#'   \code{\link{run_mxlogit}}
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(1)
#' N <- 200L; J <- 3L
#' dt <- data.table(id = rep(seq_len(N), each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), w1 = rnorm(.N))]
#' dt[, choice := as.integer(seq_len(.N) == sample.int(.N, 1L)), by = id]
#' fit <- run_mxlogit(dt, "id", "alt", "choice", "x1", "w1", S = 50L)
#' wesml_vcov(fit, "se")
#' }
#' @export
wesml_vcov <- function(object, ...) UseMethod("wesml_vcov")

# Shared implementation for the wesml_vcov methods. The model-specific dispatch
# (MNL/NL/MXL) is handled inside compute_sandwich_vcov(); the surrounding
# stored-data check, uniform-weight warning, and naming logic are identical.
.wesml_vcov_impl <- function(object, type = c("vcov", "se")) {
  type <- match.arg(type)
  if (is.null(object[["data"]])) {
    stop("wesml_vcov() needs the stored data; refit with keep_data = TRUE.")
  }
  w <- object[["data"]]$weights
  if (!is.null(w) && length(unique(w)) == 1L) {
    warning("Stored weights are uniform; wesml_vcov() returns the ordinary robust ",
            "(Huber-White) variance, not a WESML-weighted variance. Refit with WESML ",
            "weights for a choice-based-sampling correction.", call. = FALSE)
  }
  res <- compute_sandwich_vcov(object)
  nms <- names(object$coefficients)
  if (!is.null(res$vcov)) {
    rownames(res$vcov) <- nms
    colnames(res$vcov) <- nms
  }
  if (!is.null(res$se)) names(res$se) <- nms
  if (type == "se") res$se else res$vcov
}

#' @rdname wesml_vcov
#' @export
wesml_vcov.choicer_mxl <- function(object, type = c("vcov", "se"), ...) {
  .wesml_vcov_impl(object, type)
}

#' @rdname wesml_vcov
#' @export
wesml_vcov.choicer_mnl <- function(object, type = c("vcov", "se"), ...) {
  .wesml_vcov_impl(object, type)
}

#' @rdname wesml_vcov
#' @export
wesml_vcov.choicer_nl <- function(object, type = c("vcov", "se"), ...) {
  .wesml_vcov_impl(object, type)
}

# --- logLik ------------------------------------------------------------------

#' Extract log-likelihood from a choicer_fit object
#'
#' Returns a logLik object, which enables AIC() and BIC() automatically.
#'
#' @param object A choicer_fit object.
#' @param ... Additional arguments (ignored).
#' @returns A logLik object with df and nobs attributes. `df` is the number of
#'   parameters estimated: a mixed logit's parameters pinned by
#'   `lower == upper`, by the caller or by the identification check (see
#'   `run_mxlogit()`), are not counted.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' logLik(fit)
#' AIC(fit)
#' BIC(fit)
#' }
#' @export
logLik.choicer_fit <- function(object, ...) {
  val <- object$loglik
  attr(val, "df") <- .n_free(object)
  attr(val, "nobs") <- object$nobs
  class(val) <- "logLik"
  val
}

# --- nobs --------------------------------------------------------------------

#' Extract number of observations from a choicer_fit object
#'
#' @param object A choicer_fit object.
#' @param ... Additional arguments (ignored).
#' @returns Integer number of choice situations.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' nobs(fit)
#' }
#' @export
nobs.choicer_fit <- function(object, ...) {
  object$nobs
}

# --- summary: shared helpers -------------------------------------------------

#' A summary's record of a variance that failed at fit time
#'
#' The fit's `variance_error` and whether the fit keeps the data that
#' `vcov(fit, type = )` needs; a summary of any other fit is returned
#' unchanged.
#' @noRd
.summary_variance_error <- function(out, object) {
  err <- object[["variance_error"]]
  if (is.null(err)) return(out)
  out$variance_error <- err
  out$keeps_data <- !is.null(object[["data"]])
  out
}

#' Significance codes for p-values
#' @noRd
significance_code <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("***")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  ""
}

#' Build the standard coefficient table
#' @noRd
build_coef_table <- function(estimates, se, param_names) {
  zval <- estimates / se
  pval <- 2 * (1 - pnorm(abs(zval)))

  data.frame(
    Estimate  = estimates,
    Std_Error = se,
    z_value   = zval,
    Pr_z      = pval,
    Signif    = vapply(pval, significance_code, character(1)),
    row.names = param_names,
    stringsAsFactors = FALSE
  )
}

# --- summary: MNL ------------------------------------------------------------

#' Summary for multinomial logit model
#'
#' Computes and returns a coefficient summary table with standard errors,
#' z-values, p-values, and significance codes. Triggers lazy Hessian
#' computation if standard errors have not been computed yet.
#'
#' @param object A choicer_mnl object.
#' @param gof Logical; compute goodness-of-fit measures (McFadden R-squared,
#'   hit rate) for the summary footer. Involves an in-sample prediction pass
#'   (for mixed logit, a full simulation over draws); set to FALSE to skip.
#' @param print_asc Which alternative-specific constants (ASCs) to print:
#'   a non-negative whole number prints the first that many (default `20L`),
#'   `TRUE` prints all and `FALSE` none. A character vector selects ASCs by
#'   their alternatives' labels as `as.character()` writes them, not by
#'   coefficient names, so integer-coded alternatives are selected with
#'   `c("3", "5")`; an empty vector selects none. Rows keep their table
#'   order, every other row is printed, and a notice reports how many ASCs
#'   are shown and hidden. Only printing is limited: the returned object
#'   keeps every row. For hierarchical Bayes summaries the ASCs are the
#'   alternative effects (`delta` and `xi`).
#' @param ... Additional arguments (ignored).
#' @returns A summary.choicer_mnl object (list with coefficients table and
#'   metadata, including a `gof` element with goodness-of-fit measures from
#'   \code{\link{gof}}; its fields are NA when the model was fitted with
#'   \code{keep_data = FALSE}).
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' summary(fit, print_asc = 1L)
#' print(summary(fit), print_asc = TRUE)
#' }
#' @export
summary.choicer_mnl <- function(object, gof = TRUE, print_asc = 20L, ...) {
  asc <- .fit_asc_rows(object)
  .select_asc_rows(length(object$coefficients), asc, print_asc)
  object <- ensure_vcov(object)

  coef_table <- build_coef_table(
    estimates = object$coefficients,
    se = object$se %||% rep(NA_real_, length(object$coefficients)),
    param_names = names(object$coefficients)
  )

  out <- structure(
    list(
      asc = asc,
      print_asc = print_asc,
      model = object$model,
      coefficients = coef_table,
      loglik = object$loglik,
      nobs = object$nobs,
      n_params = object$n_params,
      convergence = object$convergence,
      message = object$message,
      elapsed_time = object$optimizer$elapsed_time,
      se_method = object$se_method %||% "hessian",
      weighting = object$choice_sampling$scheme,
      weights_applied = object$choice_sampling$weights_applied,
      gof = if (isTRUE(gof)) {
        # calling gof() here is safe: R skips the logical binding when
        # resolving a function call
        tryCatch(suppressMessages(gof(object)), error = function(e) NULL)
      }
    ),
    class = "summary.choicer_mnl"
  )
  .summary_variance_error(out, object)
}

#' Print summary for multinomial logit model
#' @param x A summary.choicer_mnl object.
#' @inheritParams summary.choicer_mnl
#' @details `print_asc` defaults to the selection stored by `summary()`.
#' @param ... Additional arguments (ignored).
#' @returns The object invisibly.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' print(summary(fit))
#' }
#' @export
print.summary.choicer_mnl <- function(x, print_asc = x$print_asc %||% 20L, ...) {
  selection <- .select_asc_rows(nrow(x$coefficients), x$asc, print_asc,
                                strict = !missing(print_asc))
  cat(model_display_name(x$model), "model\n\n")
  print_coef_table(x$coefficients[selection$rows, , drop = FALSE])
  .print_asc_note(selection)
  cat("\n")
  print_se_weighting(x)
  print_footer(x)
  invisible(x)
}

# --- summary: MXL ------------------------------------------------------------

#' Summary for mixed logit model
#'
#' Computes coefficient summary with delta-method transformation for variance
#' parameters (Cholesky to covariance scale) and log-normal mean parameters.
#' Triggers lazy Hessian computation if standard errors have not been computed yet.
#'
#' @param object A choicer_mxl object.
#' @param gof Logical; compute goodness-of-fit measures (McFadden R-squared,
#'   hit rate) for the summary footer. Involves an in-sample prediction pass
#'   (for mixed logit, a full simulation over draws); set to FALSE to skip.
#' @inheritParams summary.choicer_mnl
#' @param ... Additional arguments (ignored).
#' @returns A summary.choicer_mxl object (includes a `gof` element with
#'   goodness-of-fit measures from \code{\link{gof}}; its fields are NA when
#'   the model was fitted with \code{keep_data = FALSE}).
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), w1 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mxlogit(
#'   data = dt, id_col = "id", alt_col = "alt", choice_col = "choice",
#'   covariate_cols = "x1", random_var_cols = "w1", S = 50L
#' )
#' summary(fit)
#' }
#' @export
summary.choicer_mxl <- function(object, gof = TRUE, print_asc = 20L, ...) {
  asc <- .fit_asc_rows(object)
  .select_asc_rows(length(object$coefficients), asc, print_asc)
  object <- ensure_vcov(object)

  est <- object$coefficients
  se <- object$se %||% rep(NA_real_, length(est))

  # Apply delta method for log-normal mu and Cholesky -> Sigma. Without a
  # variance (a singular information, or one that failed at fit time) the
  # estimates are transformed alike and their standard errors stay NA. A
  # parameter pinned by lower == upper is known there (.vcov_pins_known()).
  pinned <- object[["pinned", exact = TRUE]]
  if (!is.null(object$param_map)) {
    delta_result <- apply_mxl_delta_method(
      est_theta = est,
      se = se,
      vcov_mat = .vcov_pins_known(object),
      param_map = object$param_map,
      rc_dist = object$rc_dist,
      rc_correlation = object$rc_correlation,
      rc_mean = object$rc_mean,
      pinned = pinned
    )
    est <- delta_result$estimates
    se <- delta_result$se
    known <- delta_result$known
  }

  # Display names: L_ij -> Sigma_ij, Mu_x -> exp(Mu_x) for log-normal
  display_names <- .mxl_summary_labels(
    names(object$coefficients), object$param_map, length(object$rc_dist),
    object$rc_dist, object$rc_correlation, object$rc_mean
  )

  coef_table <- build_coef_table(
    estimates = est,
    se = se,
    param_names = display_names
  )
  # Rows that the pins make known are marked: a pinned parameter's own, and
  # a covariance entry that moves with no free parameter
  if (length(pinned)) {
    if (is.null(object$param_map)) known <- seq_along(est) %in% pinned
    coef_table$Signif[known] <- "pinned"
  }

  out <- structure(
    list(
      asc = asc,
      print_asc = print_asc,
      model = object$model,
      coefficients = coef_table,
      loglik = object$loglik,
      nobs = object$nobs,
      n_params = object$n_params,
      convergence = object$convergence,
      message = object$message,
      elapsed_time = object$optimizer$elapsed_time,
      sigma = object$sigma,
      n_persons = object$n_persons,
      se_method = object$se_method %||% "hessian",
      weighting = object$choice_sampling$scheme,
      weights_applied = object$choice_sampling$weights_applied,
      gof = if (isTRUE(gof)) {
        # calling gof() here is safe: R skips the logical binding when
        # resolving a function call
        tryCatch(suppressMessages(gof(object)), error = function(e) NULL)
      }
    ),
    class = "summary.choicer_mxl"
  )
  # concentrate_out_asc = "blp": the targets' source (absent otherwise)
  out$share_targets <- object$share_targets$source
  # the pinned parameters, by their names in coef(): the identification
  # check's, and the bounds'
  if (length(pinned)) {
    by_check <- names(pinned) %in% names(object$identification$pinned)
    out$pinned <- list(check = names(pinned)[by_check],
                       bounds = names(pinned)[!by_check])
  }
  .summary_variance_error(out, object)
}

#' Print summary for mixed logit model
#' @param x A summary.choicer_mxl object.
#' @inheritParams summary.choicer_mnl
#' @details `print_asc` defaults to the selection stored by `summary()`.
#' @param ... Additional arguments (ignored).
#' @returns The object invisibly.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), w1 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mxlogit(
#'   data = dt, id_col = "id", alt_col = "alt", choice_col = "choice",
#'   covariate_cols = "x1", random_var_cols = "w1", S = 50L
#' )
#' print(summary(fit))
#' }
#' @export
print.summary.choicer_mxl <- function(x, print_asc = x$print_asc %||% 20L, ...) {
  selection <- .select_asc_rows(nrow(x$coefficients), x$asc, print_asc,
                                strict = !missing(print_asc))
  cat(model_display_name(x$model), "model\n\n")
  print_coef_table(x$coefficients[selection$rows, , drop = FALSE])
  .print_asc_note(selection)
  if (!is.null(x$pinned)) {
    if (length(x$pinned$check)) {
      cat("Not identified, so pinned at 0 (see the fit's warning):",
          paste(x$pinned$check, collapse = ", "), "\n")
    }
    if (length(x$pinned$bounds)) {
      cat("Pinned by lower = upper:", paste(x$pinned$bounds, collapse = ", "), "\n")
    }
  }
  cat("\n")
  if (!is.null(x$sigma)) {
    cat("Random coefficient covariance (Sigma):\n")
    print(x$sigma)
    cat("\n")
  }
  print_se_weighting(x)
  print_footer(x)
  invisible(x)
}

# --- summary: NL -------------------------------------------------------------

#' Summary for nested logit model
#'
#' Triggers lazy Hessian computation if standard errors have not been computed yet.
#'
#' @param object A choicer_nl object.
#' @param gof Logical; compute goodness-of-fit measures (McFadden R-squared,
#'   hit rate) for the summary footer. Involves an in-sample prediction pass
#'   (for mixed logit, a full simulation over draws); set to FALSE to skip.
#' @inheritParams summary.choicer_mnl
#' @param ... Additional arguments (ignored).
#' @returns A summary.choicer_nl object (includes a `gof` element with
#'   goodness-of-fit measures from \code{\link{gof}}; its fields are NA when
#'   the model was fitted with \code{keep_data = FALSE}).
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 4
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, nest := ifelse(alt <= 2, "A", "B")]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_nestlogit(
#'   data = dt, id_col = "id", alt_col = "alt", choice_col = "choice",
#'   covariate_cols = c("x1", "x2"), nest_col = "nest"
#' )
#' summary(fit)
#' }
#' @export
summary.choicer_nl <- function(object, gof = TRUE, print_asc = 20L, ...) {
  asc <- .fit_asc_rows(object)
  .select_asc_rows(length(object$coefficients), asc, print_asc)
  object <- ensure_vcov(object)

  coef_table <- build_coef_table(
    estimates = object$coefficients,
    se = object$se %||% rep(NA_real_, length(object$coefficients)),
    param_names = names(object$coefficients)
  )

  out <- structure(
    list(
      asc = asc,
      print_asc = print_asc,
      model = object$model,
      coefficients = coef_table,
      loglik = object$loglik,
      nobs = object$nobs,
      n_params = object$n_params,
      convergence = object$convergence,
      message = object$message,
      elapsed_time = object$optimizer$elapsed_time,
      se_method = object$se_method %||% "hessian",
      weighting = object$choice_sampling$scheme,
      weights_applied = object$choice_sampling$weights_applied,
      gof = if (isTRUE(gof)) {
        # calling gof() here is safe: R skips the logical binding when
        # resolving a function call
        tryCatch(suppressMessages(gof(object)), error = function(e) NULL)
      }
    ),
    class = "summary.choicer_nl"
  )
  .summary_variance_error(out, object)
}

#' Print summary for nested logit model
#' @param x A summary.choicer_nl object.
#' @inheritParams summary.choicer_mnl
#' @details `print_asc` defaults to the selection stored by `summary()`.
#' @param ... Additional arguments (ignored).
#' @returns The object invisibly.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 4
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, nest := ifelse(alt <= 2, "A", "B")]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_nestlogit(
#'   data = dt, id_col = "id", alt_col = "alt", choice_col = "choice",
#'   covariate_cols = c("x1", "x2"), nest_col = "nest"
#' )
#' print(summary(fit))
#' }
#' @export
print.summary.choicer_nl <- function(x, print_asc = x$print_asc %||% 20L, ...) {
  selection <- .select_asc_rows(nrow(x$coefficients), x$asc, print_asc,
                                strict = !missing(print_asc))
  cat(model_display_name(x$model), "model\n\n")
  print_coef_table(x$coefficients[selection$rows, , drop = FALSE])
  .print_asc_note(selection)
  cat("\n")
  print_se_weighting(x)
  print_footer(x)
  invisible(x)
}

# --- MNP (Bayesian) methods ----------------------------------------------------
# choicer_mnp is a posterior-draws object and intentionally does not inherit
# from choicer_fit: there is no log-likelihood, convergence code, or lazy
# Hessian. All summaries are computed from the identified draws
# (beta / sqrt(sigma_11), Sigma / sigma_11).

#' Print a choicer_mnp object
#'
#' Prints a brief summary of the fitted Bayesian multinomial probit model.
#' Coefficient rows are displayed by `summary(x, print_asc = )`; see
#' [summary.choicer_mnp()] for ASC display selection.
#'
#' @param x A choicer_mnp object.
#' @param ... Additional arguments (ignored).
#' @returns The object invisibly.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 100; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnprobit(dt, "id", "alt", "choice", c("x1", "x2"),
#'                     mcmc = list(R = 300, burn = 100))
#' print(fit)
#' }
#' @export
print.choicer_mnp <- function(x, ...) {
  cat(model_display_name(x$model), "model\n")
  cat("  N obs:", x$nobs, " | Parameters:", x$n_params, "\n")
  cat("  Posterior draws kept:", x$mcmc$R_keep,
      sprintf("(R = %d, burn = %d, thin = %d)\n", x$mcmc$R, x$mcmc$burn, x$mcmc$thin))
  cat("  Base alternative:", as.character(x$base_alt), "\n")
  cat("  Estimates are posterior means of identified parameters",
      "(beta / sqrt(sigma_11)).\n")
  invisible(x)
}

#' Extract coefficients from a choicer_mnp object
#'
#' Returns the posterior means of the identified coefficients
#' (\eqn{\beta / \sqrt{\sigma_{11}}}, computed per draw).
#'
#' @param object A choicer_mnp object.
#' @param ... Additional arguments (ignored).
#' @returns Named numeric vector of posterior means.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 100; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnprobit(dt, "id", "alt", "choice", c("x1", "x2"),
#'                     mcmc = list(R = 300, burn = 100))
#' coef(fit)
#' }
#' @export
coef.choicer_mnp <- function(object, ...) {
  object$coefficients
}

#' Extract variance-covariance matrix from a choicer_mnp object
#'
#' Returns the posterior covariance matrix of the identified coefficient
#' draws (computed eagerly at fit time; no Hessian is involved).
#'
#' @param object A choicer_mnp object.
#' @param ... Additional arguments (ignored).
#' @returns Named posterior covariance matrix.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 100; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnprobit(dt, "id", "alt", "choice", c("x1", "x2"),
#'                     mcmc = list(R = 300, burn = 100))
#' vcov(fit)
#' }
#' @export
vcov.choicer_mnp <- function(object, ...) {
  object$vcov
}

#' Extract number of observations from a choicer_mnp object
#'
#' @param object A choicer_mnp object.
#' @param ... Additional arguments (ignored).
#' @returns Integer number of choice situations.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 100; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnprobit(dt, "id", "alt", "choice", c("x1", "x2"),
#'                     mcmc = list(R = 300, burn = 100))
#' nobs(fit)
#' }
#' @export
nobs.choicer_mnp <- function(object, ...) {
  object$nobs
}

#' Build a Bayesian posterior summary table
#'
#' Posterior mean, SD, and equal-tailed credible interval bounds, one row per
#' column of the draw matrix. No z- or p-values: those are frequentist
#' quantities with no role in a posterior summary.
#' @noRd
build_bayes_coef_table <- function(draws, prob = 0.95) {
  alpha <- (1 - prob) / 2
  qs <- t(apply(draws, 2, stats::quantile, probs = c(alpha, 0.5, 1 - alpha)))
  data.frame(
    Mean   = colMeans(draws),
    SD     = apply(draws, 2, stats::sd),
    CI_lo  = qs[, 1],
    Median = qs[, 2],
    CI_hi  = qs[, 3],
    row.names = colnames(draws),
    stringsAsFactors = FALSE
  )
}

#' Summary for Bayesian multinomial probit model
#'
#' Posterior summaries (mean, SD, equal-tailed credible interval) of the
#' identified coefficient and covariance draws.
#'
#' @param object A choicer_mnp object.
#' @param prob Probability mass of the equal-tailed credible interval
#'   (default 0.95).
#' @inheritParams summary.choicer_mnl
#' @param ... Additional arguments (ignored).
#' @returns A summary.choicer_mnp object (list with coefficient and Sigma
#'   posterior tables plus metadata).
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 100; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnprobit(dt, "id", "alt", "choice", c("x1", "x2"),
#'                     mcmc = list(R = 300, burn = 100))
#' summary(fit)
#' }
#' @export
summary.choicer_mnp <- function(object, prob = 0.95, print_asc = 20L, ...) {
  asc <- .fit_asc_rows(object)
  .select_asc_rows(length(object$coefficients), asc, print_asc)
  if (!is.numeric(prob) || length(prob) != 1L || prob <= 0 || prob >= 1) {
    stop("prob must be a single number in (0, 1).")
  }

  structure(
    list(
      asc = asc,
      print_asc = print_asc,
      model = object$model,
      coefficients = build_bayes_coef_table(object$draws$beta, prob),
      sigma_table = build_bayes_coef_table(object$draws$sigma, prob),
      sigma = object$sigma,
      prob = prob,
      base_alt = object$base_alt,
      nobs = object$nobs,
      n_params = object$n_params,
      mcmc = object$mcmc,
      elapsed_time = object$sampler$elapsed_time
    ),
    class = "summary.choicer_mnp"
  )
}

#' Print a formatted Bayesian posterior summary table
#' @noRd
print_bayes_coef_table <- function(coef_table, prob) {
  param_width <- max(nchar(rownames(coef_table)), nchar("Parameter"))
  alpha <- (1 - prob) / 2
  lo_lab <- sprintf("%g%%", 100 * alpha)
  hi_lab <- sprintf("%g%%", 100 * (1 - alpha))

  cat(sprintf(
    "%-*s  %10s %10s %10s %10s %10s\n",
    param_width, "Parameter", "Mean", "SD", lo_lab, "Median", hi_lab
  ))

  for (i in seq_len(nrow(coef_table))) {
    cat(sprintf(
      "%-*s  %10.6f %10.6f %10.6f %10.6f %10.6f\n",
      param_width,
      rownames(coef_table)[i],
      coef_table$Mean[i],
      coef_table$SD[i],
      coef_table$CI_lo[i],
      coef_table$Median[i],
      coef_table$CI_hi[i]
    ))
  }
}

#' Print summary for Bayesian multinomial probit model
#' @param x A summary.choicer_mnp object.
#' @inheritParams summary.choicer_mnl
#' @details `print_asc` defaults to the selection stored by `summary()`.
#' @param ... Additional arguments (ignored).
#' @returns The object invisibly.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 100; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnprobit(dt, "id", "alt", "choice", c("x1", "x2"),
#'                     mcmc = list(R = 300, burn = 100))
#' print(summary(fit))
#' }
#' @export
print.summary.choicer_mnp <- function(x, print_asc = x$print_asc %||% 20L, ...) {
  selection <- .select_asc_rows(nrow(x$coefficients), x$asc, print_asc,
                                strict = !missing(print_asc))
  cat(model_display_name(x$model), "model\n\n")
  print_bayes_coef_table(x$coefficients[selection$rows, , drop = FALSE], x$prob)
  .print_asc_note(selection)
  cat("\n")
  cat("Covariance of utility differences (Sigma, identified scale):\n")
  print_bayes_coef_table(x$sigma_table, x$prob)
  cat("\nPosterior mean Sigma:\n")
  print(round(x$sigma, 6))
  cat("\n")
  cat("Base alternative:", as.character(x$base_alt), "\n")
  cat("Draws kept:", x$mcmc$R_keep,
      sprintf("(R = %d, burn = %d, thin = %d, seed = %d)\n",
              x$mcmc$R, x$mcmc$burn, x$mcmc$thin, as.integer(x$mcmc$seed)))
  cat("N:", x$nobs, " | Parameters:", x$n_params, "\n")
  if (!is.null(x$elapsed_time)) {
    cat("Sampling time:", round(x$elapsed_time, 2), "s\n")
  }
  cat("Identification: per-draw normalization by sigma_11",
      "(McCulloch-Rossi 1994).\n")
  invisible(x)
}

# --- Shared printing helpers -------------------------------------------------

#' Print a formatted coefficient table
#' @noRd
print_coef_table <- function(coef_table) {
  # Column widths
  param_width <- max(nchar(rownames(coef_table)), nchar("Parameter"))

  cat(sprintf(
    "%-*s  %10s %10s %8s %9s  %s\n",
    param_width, "Parameter", "Estimate", "Std.Error", "z-value", "Pr(>|z|)", ""
  ))

  for (i in seq_len(nrow(coef_table))) {
    cat(sprintf(
      "%-*s  %10.6f %10.6f %8.4f %9.2e  %s\n",
      param_width,
      rownames(coef_table)[i],
      coef_table$Estimate[i],
      coef_table$Std_Error[i],
      coef_table$z_value[i],
      coef_table$Pr_z[i],
      coef_table$Signif[i]
    ))
  }

  cat("---\nSignif. codes:  '***' 0.001 '**' 0.01 '*' 0.05\n")
}

#' Print model footer (log-likelihood, AIC, timing)
#' @noRd
# Print the Std. Errors method label and (optional) WESML weighting line.
# Shared by the MNL / MXL / NL summary print methods.
print_se_weighting <- function(x) {
  cat("Std. Errors:", switch(
    x$se_method %||% "hessian",
    bhhh = "BHHH (OPG)",
    sandwich = "Sandwich (robust)",
    cluster = "Cluster-robust sandwich",
    numeric = "Numerical Hessian (finite differences)",
    "Analytical Hessian"
  ), "\n")
  if (!is.null(x[["variance_error"]])) {
    retry <- sprintf("vcov(fit, type = \"%s\")",
                     .vcov_type(x$se_method %||% "hessian"))
    cat("  not computed at fit time (the fit's variance_error says why);",
        if (isTRUE(x$keeps_data)) {
          paste(retry, "computes them\n")
        } else {
          paste("refit with keep_data = TRUE for", retry, "to compute them\n")
        })
  }
  if (!is.null(x$share_targets)) {
    cat("Constants: share-constrained (concentrate_out_asc = \"blp\"; targets: ",
        switch(x$share_targets, sample = "the sample's shares",
               wesml = "the choice-based sample's Q", "supplied"),
        "), and the standard errors are the share-constrained estimator's\n",
        sep = "")
  }
  if (!is.null(x$weighting)) {
    # Backward-compat: when weights_applied is absent (older fits) treat as applied.
    applied <- !isFALSE(x$weights_applied)
    cat("Weighting:",
        if (identical(x$weighting, "wesml")) {
          if (applied) {
            "WESML choice-based"
          } else {
            "WESML provenance present but NOT applied (fit is unweighted)"
          }
        } else {
          "user-supplied"
        },
        "\n")
  }
}

print_footer <- function(x) {
  cat("Log-likelihood:", format(x$loglik, digits = 6), "\n")
  aic <- -2 * x$loglik + 2 * .n_free(x)
  bic <- -2 * x$loglik + log(x$nobs) * .n_free(x)
  cat("AIC:", format(aic, digits = 6), " | BIC:", format(bic, digits = 6), "\n")
  print_gof_lines(x$gof)
  if (is.null(x$n_persons)) {
    cat("N:", x$nobs, " | Parameters:", .n_params_label(x), "\n")
  } else {
    cat("N:", x$nobs, " | Respondents:", x$n_persons,
        " | Parameters:", .n_params_label(x), "\n")
  }
  if (!is.null(x$elapsed_time)) {
    cat("Optimization time:", round(x$elapsed_time, 2), "s\n")
  }
  if (!is.na(x$convergence)) {
    cat("Convergence:", x$convergence, "(", x$message, ")\n")
  }
}

#' Rows of a table to print under `print_asc`
#'
#' `asc` holds the constants' rows of a table of `n` rows, named by their
#' alternatives' labels (`NA` where unknown). Returns the rows to print in
#' table order, every other row included, and the numbers of constants shown
#' and hidden. A count takes the first constants, labels select by name; a
#' selection stored with a table (`strict = FALSE`) skips labels whose rows
#' a subset dropped, where one passed to `print()` must name constants in it.
#' @noRd
.select_asc_rows <- function(n, asc, print_asc, strict = TRUE) {
  ok <- !is.object(print_asc) && is.null(dim(print_asc)) && !anyNA(print_asc)
  if (ok && is.logical(print_asc) && length(print_asc) == 1L) {
    selected <- if (print_asc) asc else integer()
  } else if (ok && is.numeric(print_asc) && length(print_asc) != 1L) {
    stop("`print_asc` takes one count; to select alternatives, pass their ",
         "labels as character, e.g. `print_asc = c(\"3\", \"5\")`.",
         call. = FALSE)
  } else if (ok && is.numeric(print_asc) && print_asc >= 0 &&
             is.finite(print_asc) && print_asc == trunc(print_asc)) {
    selected <- asc[seq_len(min(print_asc, length(asc)))]
  } else if (ok && is.character(print_asc)) {
    unknown <- setdiff(print_asc, names(asc))
    if (strict && length(unknown)) {
      stop("`print_asc` contains labels without an ASC in this table: ",
           paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    selected <- asc[names(asc) %in% print_asc]
  } else {
    stop("`print_asc` must be TRUE, FALSE, a non-negative whole number, or a ",
         "character vector of alternative labels.", call. = FALSE)
  }
  rows <- seq_len(n)
  list(rows = rows[!rows %in% asc | rows %in% selected],
       shown = length(selected), hidden = length(asc) - length(selected))
}

#' Report the constants a table's print left out
#' @noRd
.print_asc_note <- function(selection) {
  if (selection$hidden > 0L) {
    cat(sprintf("ASCs: %d shown, %d hidden (print output truncated).\n",
                selection$shown, selection$hidden))
  }
}

# --- predict: MNL ------------------------------------------------------------

#' Predict from a multinomial logit model
#'
#' Computes choice probabilities or aggregate market shares, either for the
#' data used at fit time (default) or for counterfactual `newdata`.
#'
#' @param object A choicer_mnl object.
#' @param type One of "probabilities" (individual-level choice probabilities)
#'   or "shares" (aggregate market shares).
#' @param newdata Optional data for counterfactual prediction. Either:
#'   * a data.frame in the same long format used at fit time (one row per
#'     id-alternative pair, with the fit-time id, alternative, and covariate
#'     columns; a choice column is not required). Alternative labels must have
#'     been seen at fit time; per-id subsets of alternatives are allowed.
#'   * a list with elements `X`, `alt_idx`, `M` (and optionally `weights`)
#'     matching the layout of `object$data` — the "modified design matrix"
#'     path for policy simulation (e.g., perturb a column of `object$data$X`).
#'     `alt_idx` must use the fit-time integer codes from `object$alt_mapping`.
#'
#'   When `NULL` (default), the data stored at fit time is used (requires
#'   `keep_data = TRUE`).
#' @param weights Optional numeric vector with one weight per choice situation,
#'   used for `type = "shares"` aggregation. For a data.frame `newdata`,
#'   supply one weight per id in order of first appearance in `newdata`
#'   (weights are realigned internally to the sorted row order). Defaults to
#'   equal weights. Ignored when `newdata` is `NULL` (the stored fit weights
#'   apply).
#' @param ... Additional arguments (ignored).
#' @returns For "probabilities": a list with `choice_prob` and `utility`,
#'   one-column matrices with one row per row of the data; with a data.frame
#'   `newdata`, rows are ordered by id, then by fit-time alternative code
#'   (`alt_int` in `object$alt_mapping`). For "shares": the market shares as
#'   a one-column matrix with one row per alternative of `object$alt_mapping`,
#'   in its order (the outside option's first when it is modelled), 0 for an
#'   alternative that `newdata` does not offer.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' predict(fit, type = "shares")
#' predict(fit, type = "probabilities")
#'
#' # Counterfactual: increase x1 for alternative 2
#' dt_cf <- copy(dt)[alt == 2, x1 := x1 + 1]
#' predict(fit, type = "shares", newdata = dt_cf)
#' }
#' @export
predict.choicer_mnl <- function(object, type = c("probabilities", "shares"),
                                newdata = NULL, weights = NULL, ...) {
  type <- match.arg(type)

  if (is.null(newdata)) {
    if (is.null(object[["data"]])) {
      stop("Prediction requires stored data. Refit with keep_data = TRUE.")
    }
    d <- object[["data"]]
  } else {
    d <- resolve_predict_newdata(object, newdata, weights = weights)
  }

  theta <- object$coefficients

  if (type == "probabilities") {
    mnl_predict(
      theta = theta,
      X = d$X,
      alt_idx = d$alt_idx,
      M = d$M,
      use_asc = object$use_asc,
      include_outside_option = object$include_outside_option
    )
  } else {
    .pad_shares(mnl_predict_shares(
      theta = theta,
      X = d$X,
      alt_idx = d$alt_idx,
      M = d$M,
      weights = d$weights,
      use_asc = object$use_asc,
      include_outside_option = object$include_outside_option
    ), object)
  }
}

# --- predict: MXL ------------------------------------------------------------

#' Predict from a mixed logit model
#'
#' Computes simulated choice probabilities or aggregate market shares using
#' deterministic Halton draws, either for the data used at fit time (default)
#' or for counterfactual `newdata`.
#'
#' @param object A choicer_mxl object.
#' @param type Either "probabilities" (per-observation simulated choice
#'   probabilities) or "shares" (aggregate simulated market shares).
#' @param newdata Optional data for counterfactual prediction. Either:
#'   * a data.frame in the same long format used at fit time (one row per
#'     id-alternative pair, with the fit-time id, alternative, fixed-coefficient,
#'     and random-coefficient columns; a choice column is not required).
#'     Alternative labels must have been seen at fit time; per-id subsets of
#'     alternatives are allowed.
#'   * a list with elements `X`, `W`, `alt_idx`, `M` (and optionally
#'     `weights`) matching the layout of `object$data` — the "modified design
#'     matrix" path for policy simulation. `alt_idx` must use the fit-time
#'     integer codes from `object$alt_mapping`.
#'
#'   When `NULL` (default), the data stored at fit time is used (requires
#'   `keep_data = TRUE`). Halton draws are regenerated deterministically from
#'   `object$draws_info` with one block of draws per choice situation in
#'   `newdata`. Where the fit pinned a parameter that its data cannot tell
#'   from others (see `identification` in [run_mxlogit()]), data that break
#'   the dependence, such as a new value for a product characteristic whose
#'   effect is in the constants, give predictions that depend on the pin, with
#'   a warning that says how far they break it. The dependence must hold to
#'   four times the rounding that the check allowed it, of the values that two
#'   rows combine, however large (a level common to the two, such as a
#'   timestamp in milliseconds, hides no break): a finite difference (a step
#'   of 1e-6 in one alternative's value) breaks it, and so do the estimation
#'   data stored with fewer digits, by their rounding.
#' @param weights Optional numeric vector with one weight per choice situation,
#'   used for `type = "shares"` aggregation. For a data.frame `newdata`,
#'   supply one weight per id in order of first appearance in `newdata`
#'   (weights are realigned internally to the sorted row order). Defaults to
#'   equal weights. Ignored when `newdata` is `NULL` (the stored fit weights
#'   apply).
#' @param ... Additional arguments (ignored).
#' @returns For "probabilities": a list with `choice_prob` and `utility`,
#'   one-column matrices averaged across simulation draws with one row per
#'   row of the data, and with the outside option `choice_prob_outside`, one
#'   row per choice situation; with a data.frame `newdata`, rows are ordered
#'   by id, then by fit-time alternative code (`alt_int` in
#'   `object$alt_mapping`), and for a panel fit whose `person_col` is present
#'   in `newdata`, by decision maker first, which reproduces the in-sample row
#'   order. For "shares": the simulated market
#'   shares as a one-column matrix with one row per alternative of
#'   `object$alt_mapping`, in its order (the outside option's first when it
#'   is modelled), 0 for an alternative that `newdata` does not offer.
#'   Predictions are unconditional: each choice situation integrates over the
#'   population taste distribution (see [conditional_tastes()] for tastes
#'   conditional on observed choices).
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), w1 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mxlogit(
#'   data = dt, id_col = "id", alt_col = "alt", choice_col = "choice",
#'   covariate_cols = "x1", random_var_cols = "w1", S = 50L
#' )
#' predict(fit, type = "shares")
#' predict(fit, type = "probabilities")
#' }
#' @export
predict.choicer_mxl <- function(object, type = c("probabilities", "shares"),
                                newdata = NULL, weights = NULL, ...) {
  type <- match.arg(type)

  if (is.null(newdata)) {
    if (is.null(object[["data"]]) || is.null(object$draws_info)) {
      stop("Prediction requires stored data and draws. ",
           "Refit with keep_data = TRUE.")
    }
    d <- object[["data"]]
    N_draws <- length(d$M)
  } else {
    if (is.null(object$draws_info)) {
      stop("Prediction with newdata requires stored draw metadata ",
           "('draws_info'). Refit to enable newdata prediction.")
    }
    d <- resolve_predict_newdata(object, newdata, weights = weights)
    N_draws <- d$N
  }

  # One block of draws per choice situation of `d`, formed on the fly (the
  # store-mode points too, up to 128 random coefficients)
  gp <- .mxl_pred_draws(object$draws_info, N_draws, "predict()")

  args <- list(
    theta                  = object$coefficients,
    X                      = d$X,
    W                      = d$W,
    alt_idx                = d$alt_idx,
    M                      = d$M,
    eta_draws              = gp$eta_draws,
    rc_dist                = object$rc_dist,
    rc_correlation         = object$rc_correlation,
    rc_mean                = object$rc_mean,
    use_asc                = object$use_asc,
    include_outside_option = object$include_outside_option,
    gen_seed               = gp$gen_seed,
    gen_scramble           = gp$gen_scramble,
    gen_S                  = gp$gen_S
  )

  if (type == "probabilities") {
    do.call(mxl_predict, args)
  } else {
    shares <- do.call(mxl_predict_shares, c(args, list(weights = d$weights)))
    .pad_shares(shares, object)
  }
}

# --- Delta method for MXL summary -------------------------------------------

#' Apply delta method for MXL variance parameters
#'
#' Transforms Cholesky parameters to covariance scale and
#' applies delta method for log-normal mu parameters.
#' Uses param_map for stable parameter indexing.
#'
#' @param est_theta Raw parameter estimates
#' @param se Raw standard errors
#' @param vcov_mat Variance-covariance matrix, or NULL (no variance: the
#'   transformed estimates' standard errors are NA)
#' @param param_map Named list with index vectors (beta, mu, sigma, asc)
#' @param rc_dist Integer vector of distribution types
#' @param rc_correlation Logical whether correlated
#' @param rc_mean Logical whether mu estimated
#' @param pinned The positions of the parameters pinned by `lower == upper`,
#'   whose rows and columns of `vcov_mat` are 0 (`.vcov_pins_known()`); a
#'   covariance entry that depends on none of the free ones is known
#'   (`.mxl_sigma_known()`), and its standard error NA. So is the standard
#'   error of one that depends on them with derivatives of 0 at the estimate
#'   (Sigma_22 at L_21 = 0, with L_22 pinned): its first-order variance, 0,
#'   says nothing of its precision.
#' @returns List with transformed estimates and se, and `known` (logical, the
#'   entries the pins determine: a pinned parameter's own transform, and a
#'   covariance entry that depends on no free parameter)
#' @noRd
apply_mxl_delta_method <- function(est_theta, se, vcov_mat,
                                   param_map, rc_dist, rc_correlation,
                                   rc_mean, pinned = NULL) {
  est <- est_theta
  se_out <- se
  known <- seq_along(est_theta) %in% pinned

  K_w <- length(rc_dist)

  # Delta method for log-normal mu: exp(mu)
  if (rc_mean && !is.null(param_map$mu)) {
    idx_mu <- param_map$mu
    for (k in seq_len(K_w)) {
      if (rc_dist[k] == 1) {
        curr_idx <- idx_mu[k]
        mu_hat <- est[curr_idx]
        est[curr_idx] <- exp(mu_hat)
        se_out[curr_idx] <- exp(mu_hat) * se[curr_idx]
      }
    }
  }

  # Delta method for Cholesky -> Sigma
  if (!is.null(param_map$sigma)) {
    idx_sigma <- param_map$sigma
    L_params_hat <- est_theta[idx_sigma]
    Sigma_hat <- build_var_mat(L_params_hat, K_w, rc_correlation)

    if (rc_correlation) {
      est[idx_sigma] <- vech_row(Sigma_hat)
    } else {
      est[idx_sigma] <- diag(Sigma_hat)
    }

    J_mat <- jacobian_vech_Sigma(L_params_hat, K_w, rc_correlation)
    vcov_L <- if (is.null(vcov_mat)) {
      matrix(NA_real_, length(idx_sigma), length(idx_sigma))
    } else {
      vcov_mat[idx_sigma, idx_sigma]
    }
    V_sigma <- J_mat %*% vcov_L %*% t(J_mat)
    se_out[idx_sigma] <- sqrt(diag(V_sigma))
    if (length(pinned)) {
      free_L <- !idx_sigma %in% pinned
      still <- rowSums(J_mat[, free_L, drop = FALSE] != 0) == 0
      se_out[idx_sigma[still]] <- NA_real_
      known[idx_sigma] <- .mxl_sigma_known(L_params_hat, free_L, K_w, rc_correlation)
    }
  }

  list(estimates = est, se = se_out, known = known)
}

#' The entries of Sigma that no free Cholesky parameter enters
#'
#' Sigma_ij = sum_m L_im L_jm depends on a free entry of L wherever its
#' partner in a product is free or not zero (a diagonal entry, an
#' exponential, never is): by the factor's structure, not its derivatives at
#' the estimate, which vanish with a free entry estimated at 0.
#' @param L_params The Cholesky parameters.
#' @param free Logical along them: not pinned.
#' @param K_w,rc_correlation The factor's dimension and whether it is full.
#' @returns Logical along Sigma's entries, in the parameters' order.
#' @noRd
.mxl_sigma_known <- function(L_params, free, K_w, rc_correlation) {
  if (!rc_correlation) return(!free)
  at <- cbind(rep(seq_len(K_w), seq_len(K_w)), sequence(seq_len(K_w)))
  moves <- live <- matrix(0, K_w, K_w)
  moves[at] <- free
  live[at] <- free | at[, 1L] == at[, 2L] | L_params != 0
  depends <- tcrossprod(moves, live) > 0
  !(depends | t(depends))[at]
}

# --- Post-estimation generics ------------------------------------------------

#' Compute aggregate elasticities
#'
#' Computes a J x J matrix of aggregate elasticities. Entry (i, j) is the
#' percentage change in the probability of choosing alternative i when the
#' attribute of alternative j changes by 1\%.
#'
#' @param object A fitted model object.
#' @param ... Additional arguments passed to methods.
#' @returns A J x J elasticity matrix with alternative labels.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' elasticities(fit, "x1")
#' }
#' @export
elasticities <- function(object, ...) UseMethod("elasticities")

#' Compute aggregate diversion ratios
#'
#' Computes a J x J matrix of diversion ratios. Entry (i, j) is the fraction
#' of demand lost by alternative j that is captured by alternative i when
#' alternative j becomes less attractive.
#'
#' @param object A fitted model object.
#' @param ... Additional arguments passed to methods.
#' @returns A J x J diversion ratio matrix with alternative labels.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' diversion_ratios(fit)
#' }
#' @export
diversion_ratios <- function(object, ...) UseMethod("diversion_ratios")

#' BLP share inversion
#'
#' Finds the constants (ASCs, delta) at which a fitted model's predicted
#' market shares equal target shares, the share inversion of Berry (1994)
#' used by Berry, Levinsohn, and Pakes (1995) \doi{10.2307/2171802}, with the
#' other parameters held at their estimates. The iteration, its stopping rule
#' and its checks of the targets are described in
#' \code{\link{blp_contraction}()}.
#'
#' @param object A fitted model object.
#' @param target_shares Numeric vector of target market shares (length J).
#' @param ... Additional arguments passed to methods.
#' @details The methods check the targets in R before the model's solver
#'   runs (and so before a mixed logit forms its draws): a numeric vector or
#'   one-column matrix of one share per alternative (the outside option's
#'   first, when the model has one), finite, positive, and summing to 1
#'   within \code{sqrt(.Machine$double.eps)}. They start from the fitted
#'   constants (zeros for a model fitted without them) unless
#'   \code{delta_init} is given. \code{method = "anderson"}, the default,
#'   accelerates the two-level step of \code{\link{blp_contraction}()} by
#'   Anderson acceleration, its settings in \code{control}: \code{memory},
#'   how many differences between successive iterates it keeps (default 10),
#'   and \code{max_condition} (default \eqn{10^8}). \code{method = "simple"}
#'   takes that step alone: a common shift of the constants, then the rest of
#'   each residual over the exact diagonal of its derivative.
#'   \code{method = "original"} is the contraction of Berry, Levinsohn and
#'   Pakes (1995, eq. 6.8),
#'   \eqn{\delta \leftarrow \delta + \log S - \log s(\delta)}, normalized as
#'   the step is (the outside option's utility 0, or each group's reference
#'   held) and, for the nested logit, multiplied by \code{damping}.
#'   \code{method = "squarem"} extrapolates the step by SQUAREM,
#'   PyBLP's default (settings \code{scheme}, \code{step_min},
#'   \code{step_max} and \code{step_factor}; PyBLP's defaults 3, 1, 1 and 4).
#'   Every method runs under the same checks, stopping rule, evaluation
#'   budget (\code{max_iter}), warning and returned point, and halves a step
#'   whose shares are not finite (the accelerated methods first fall back
#'   where an extrapolated point's are not), so their results and
#'   \code{"convergence"} records compare directly. The step's stalls belong
#'   to \code{"simple"}; its cap to the two-level step, which
#'   \code{"anderson"} and \code{"squarem"} extrapolate; and the
#'   contraction's joining to all three. Only the accelerated methods take
#'   settings in \code{control}.
#' @returns The constants: an n x 1 matrix with one row per inside
#'   alternative, named by the alternatives' labels, and the attribute
#'   \code{"convergence"}, a list with \code{converged}, \code{status}
#'   (\code{"converged"}, \code{"max_iter"}, \code{"non_finite"} or
#'   \code{"non_finite_start"}), \code{iterations}, \code{evaluations} (of
#'   the shares), \code{residual} (the largest absolute log-share residual
#'   at the point returned), \code{tol} and \code{method}. When the
#'   iteration does not converge, the evaluated point of smallest residual,
#'   with a warning of class \code{choicer_blp_unconverged} whose
#'   \code{convergence} element is the same list.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' blp(fit, target_shares = rep(1/J, J))
#' }
#' @export
blp <- function(object, target_shares, ...) UseMethod("blp")

# --- elasticities: MNL -------------------------------------------------------

#' Elasticities for multinomial logit model
#'
#' @param object A \code{choicer_mnl} object fitted with \code{keep_data = TRUE}.
#' @param elast_var Variable for elasticity computation: a column name (character)
#'   or 1-based index into the design matrix X.
#' @param ... Additional arguments (ignored).
#' @returns A J x J elasticity matrix with alternative labels.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' elasticities(fit, "x1")
#' }
#' @export
elasticities.choicer_mnl <- function(object, elast_var, ...) {
  if (is.null(object[["data"]])) {
    stop("elasticities() requires stored data. Refit with keep_data = TRUE.")
  }
  d <- object[["data"]]
  idx <- resolve_var_index(elast_var, colnames(d$X))

  mat <- mnl_elasticities_parallel(
    theta = object$coefficients,
    X = d$X,
    alt_idx = d$alt_idx,
    choice_idx = d$choice_idx,
    M = d$M,
    weights = d$weights,
    elast_var_idx = idx,
    use_asc = object$use_asc,
    include_outside_option = object$include_outside_option
  )

  label_matrix(mat, object$alt_mapping)
}

# --- diversion_ratios: MNL ---------------------------------------------------

#' Diversion ratios for multinomial logit model
#'
#' @param object A \code{choicer_mnl} object fitted with \code{keep_data = TRUE}.
#' @param ... Additional arguments (ignored).
#' @returns A J x J diversion ratio matrix with alternative labels.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' diversion_ratios(fit)
#' }
#' @export
diversion_ratios.choicer_mnl <- function(object, ...) {
  if (is.null(object[["data"]])) {
    stop("diversion_ratios() requires stored data. Refit with keep_data = TRUE.")
  }
  d <- object[["data"]]

  mat <- mnl_diversion_ratios_parallel(
    theta = object$coefficients,
    X = d$X,
    alt_idx = d$alt_idx,
    M = d$M,
    weights = d$weights,
    use_asc = object$use_asc,
    include_outside_option = object$include_outside_option
  )

  label_matrix(mat, object$alt_mapping)
}

# --- blp: MNL ----------------------------------------------------------------

#' BLP share inversion for the multinomial logit
#'
#' @param object A \code{choicer_mnl} object fitted with \code{keep_data = TRUE}.
#' @param target_shares Numeric vector of target market shares.
#'   Length \code{J_inside} when no outside option, or \code{J_inside + 1}
#'   (with the outside option's share at index 1) when
#'   \code{include_outside_option = TRUE}.
#' @param delta_init Initial guess for delta (ASC) values. If \code{NULL},
#'   uses the estimated ASCs from the fitted model (zeros for a model fitted
#'   without them, \code{use_asc = FALSE}).
#' @param tol Convergence tolerance on the largest absolute log-share
#'   residual (default 1e-12; see \code{\link{blp_contraction}()}).
#' @param max_iter The most evaluations of the shares (default 1000).
#' @param method The solver: \code{"anderson"} (the default), Anderson
#'   acceleration of the two-level step; \code{"simple"}, that step alone;
#'   \code{"original"}, Berry, Levinsohn and Pakes's contraction; or
#'   \code{"squarem"}, SQUAREM on the step (see \code{\link{blp}()}).
#' @param control A list of the method's settings: for \code{"anderson"},
#'   \code{memory} and \code{max_condition}; for \code{"squarem"},
#'   \code{scheme}, \code{step_min}, \code{step_max} and \code{step_factor}
#'   (see \code{\link{blp_contraction}()}); none for the others.
#' @param ... Additional arguments (ignored).
#' @returns The constants, an n x 1 matrix (see \code{\link{blp}()}).
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' blp(fit, target_shares = rep(1/J, J))
#' }
#' @export
blp.choicer_mnl <- function(object, target_shares, delta_init = NULL,
                            tol = 1e-12, max_iter = 1000, method = "anderson",
                            control = list(), ...) {
  .blp_common(object, target_shares, delta_init, tol, max_iter, method = method,
              control = control, solve = function(start, target, ctl) {
    d <- object[["data"]]
    mnl_blp_solve(delta = start, target_shares = target, X = d$X,
                  beta = object$coefficients[object$param_map$beta],
                  alt_idx = d$alt_idx, M = d$M, weights = d$weights,
                  include_outside_option = isTRUE(object$include_outside_option),
                  control = ctl)
  })
}

# --- elasticities: MXL -------------------------------------------------------

#' Elasticities for mixed logit model
#'
#' @param object A \code{choicer_mxl} object fitted with \code{keep_data = TRUE}.
#' @param elast_var Variable for elasticity computation: a column name (character)
#'   or 1-based index. Indexes into X columns for fixed coefficients, or W columns
#'   for random coefficients (when \code{is_random_coef = TRUE}).
#' @param is_random_coef Logical. \code{TRUE} if the variable has a random
#'   coefficient (is in W), \code{FALSE} if fixed (in X). Default \code{FALSE}.
#' @param ... Additional arguments (ignored).
#' @returns A J x J elasticity matrix with alternative labels. Where the
#'   data identify the variable's coefficient only jointly with others'
#'   (\code{fit$identification$aliases}, see Identification in
#'   \code{\link{run_mxlogit}}), the elasticities are those of the pinned fit,
#'   one of many that fit the choices alike, and a warning says so.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), w1 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mxlogit(
#'   data = dt, id_col = "id", alt_col = "alt", choice_col = "choice",
#'   covariate_cols = "x1", random_var_cols = "w1", S = 50L
#' )
#' elasticities(fit, "x1")
#' elasticities(fit, "w1", is_random_coef = TRUE)
#' }
#' @export
elasticities.choicer_mxl <- function(object, elast_var,
                                     is_random_coef = FALSE, ...) {
  if (is.null(object[["data"]])) {
    stop("elasticities() requires stored data. Refit with keep_data = TRUE.")
  }
  d <- object[["data"]]

  col_names <- if (is_random_coef) colnames(d$W) else colnames(d$X)
  idx <- resolve_var_index(elast_var, col_names)
  .warn_alias(object, object$param_map[[if (is_random_coef) "mu" else "beta"]][idx],
              "elasticities")

  gp_el <- .mxl_pred_draws(object$draws_info, length(d$M), "elasticities()")

  mat <- mxl_elasticities_parallel(
    theta = object$coefficients,
    X = d$X,
    W = d$W,
    alt_idx = d$alt_idx,
    choice_idx = d$choice_idx,
    M = d$M,
    weights = d$weights,
    eta_draws = gp_el$eta_draws,
    rc_dist = object$rc_dist,
    elast_var_idx = idx,
    is_random_coef = is_random_coef,
    rc_correlation = object$rc_correlation,
    rc_mean = object$rc_mean,
    use_asc = object$use_asc,
    include_outside_option = object$include_outside_option,
    gen_seed = gp_el$gen_seed, gen_scramble = gp_el$gen_scramble, gen_S = gp_el$gen_S
  )

  label_matrix(mat, object$alt_mapping)
}

# --- diversion_ratios: MXL ---------------------------------------------------

#' Diversion ratios for mixed logit model
#'
#' Computes the attribute-based diversion ratio matrix. Entry (k, j) is the
#' fraction of demand lost by alternative j that is captured by alternative k
#' when a marginal change in alternative j's \code{wrt_var} attribute reduces
#' s_j.
#'
#' Unlike MNL, the MXL diversion ratio depends on which variable is perturbed:
#' the realised coefficient \eqn{\beta_{ik}^s} varies across individuals and
#' draws and does not cancel in the ratio. For a variable with a fixed
#' coefficient the result is independent of the variable (\eqn{\beta} cancels);
#' for a random-coefficient variable it is not.
#'
#' A fixed coefficient of 0 makes every ratio 0 / 0. Where the identification
#' check pinned it there (it is in \code{object$identification$pinned}), 0 is
#' a normalization of a coefficient that the likelihood cannot tell from
#' others, and the ratios returned are their limit as the coefficient goes to
#' 0: those of a change in each alternative's utility, which every nonzero
#' fixed coefficient gives; a message says so. A coefficient that its bounds
#' fix at 0, or an estimate of exactly 0, leaves the variable without effect:
#' a change in it moves no shares, and the ratios off the diagonal are
#' \code{NaN}, with a warning (of class \code{"choicer_undefined_ratios"}).
#'
#' @param object A \code{choicer_mxl} object fitted with \code{keep_data = TRUE}.
#' @param wrt_var Variable used to perturb alternative j's utility: a column
#'   name (character) or 1-based index. Indexes into X columns for fixed
#'   coefficients, or W columns for random coefficients (when
#'   \code{is_random_coef = TRUE}).
#' @param is_random_coef Logical. \code{TRUE} if the variable has a random
#'   coefficient (is in W), \code{FALSE} if fixed (in X). Default \code{FALSE}.
#' @param ... Additional arguments (ignored).
#' @returns A J x J diversion ratio matrix with alternative labels.
#'   Cross-products are averaged across simulation draws inside the
#'   integration to avoid Jensen-style bias.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), w1 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mxlogit(
#'   data = dt, id_col = "id", alt_col = "alt", choice_col = "choice",
#'   covariate_cols = "x1", random_var_cols = "w1", S = 50L
#' )
#' diversion_ratios(fit, "x1")
#' diversion_ratios(fit, "w1", is_random_coef = TRUE)
#' }
#' @export
diversion_ratios.choicer_mxl <- function(object, wrt_var,
                                         is_random_coef = FALSE, ...) {
  if (is.null(object[["data"]])) {
    stop("diversion_ratios() requires stored data. Refit with keep_data = TRUE.")
  }
  if (is.null(object$draws_info)) {
    stop("diversion_ratios() requires draws_info from a fitted MXL model.")
  }
  d <- object[["data"]]

  col_names <- if (is_random_coef) colnames(d$W) else colnames(d$X)
  idx <- resolve_var_index(wrt_var, col_names)
  theta <- object$coefficients
  X <- d$X
  undefined <- NULL
  if (is_random_coef) {
    .warn_alias(object, object$param_map$mu[idx], "diversion ratios")
  } else if (theta[[object$param_map$beta[idx]]] == 0) {
    name <- names(theta)[object$param_map$beta[idx]]
    if (name %in% names(object$identification$pinned)) {
      # A fixed coefficient cancels from the ratios, but for the 0 / 0 of one
      # at 0. The check's pin is a normalization: the ratios are their limit,
      # those of any other coefficient that is not zero, or of a column of
      # zeros with a coefficient of 1, which leaves the utilities as they are
      message(name, " is pinned at 0 by the identification check: these ",
              "diversion ratios are their limit as its coefficient goes to 0, ",
              "those of a change in each alternative's utility, which every ",
              "nonzero fixed coefficient gives.")
      other <- which(theta[object$param_map$beta] != 0)
      if (length(other) > 0L) {
        idx <- other[1L]
      } else {
        X[, idx] <- 0
        theta[object$param_map$beta[idx]] <- 1
      }
    } else {
      undefined <- paste0(
        name, "'s coefficient is 0",
        if (name %in% names(object$pinned)) ", where its bounds fix it",
        ": a change in ", name, " moves no shares, so its diversion ",
        "ratios are 0 / 0, and those off the diagonal are NaN. A fixed ",
        "coefficient's ratios are those of a change in an alternative's ",
        "utility, which any variable with a nonzero fixed coefficient gives.")
    }
  }

  gp_dr <- .mxl_pred_draws(object$draws_info, length(d$M),
                           "diversion_ratios()")

  mat <- mxl_diversion_ratios_parallel(
    theta                  = theta,
    X                      = X,
    W                      = d$W,
    alt_idx                = d$alt_idx,
    M                      = d$M,
    weights                = d$weights,
    eta_draws              = gp_dr$eta_draws,
    rc_dist                = object$rc_dist,
    elast_var_idx          = idx,
    is_random_coef         = is_random_coef,
    rc_correlation         = object$rc_correlation,
    rc_mean                = object$rc_mean,
    use_asc                = object$use_asc,
    include_outside_option = object$include_outside_option,
    gen_seed = gp_dr$gen_seed, gen_scramble = gp_dr$gen_scramble, gen_S = gp_dr$gen_S
  )
  if (!is.null(undefined)) {
    warning(warningCondition(undefined, class = "choicer_undefined_ratios"))
    mat[row(mat) != col(mat)] <- NaN
  }

  label_matrix(mat, object$alt_mapping)
}

# --- blp: MXL ----------------------------------------------------------------

#' BLP share inversion for the mixed logit
#'
#' @param object A \code{choicer_mxl} object fitted with \code{keep_data = TRUE}.
#' @param target_shares Numeric vector of target market shares.
#'   Length \code{J_inside} when no outside option, or \code{J_inside + 1}
#'   (with the outside option's share at index 1) when
#'   \code{include_outside_option = TRUE}.
#' @param delta_init Initial guess for delta (ASC) values. If \code{NULL},
#'   uses the estimated ASCs from the fitted model (zeros for a model fitted
#'   without them, \code{use_asc = FALSE}).
#' @param tol Convergence tolerance on the largest absolute log-share
#'   residual (default 1e-12; see \code{\link{blp_contraction}()}).
#' @param max_iter The most evaluations of the shares (default 1000).
#' @param keep_draws_bytes Most memory, in bytes, that the inversion may use
#'   to keep, across its iterations, the draws and then the exponentials of
#'   the choice situations' utilities. Situations read from kept exponentials
#'   round differently, so the budget can move the returned delta as two
#'   solutions within \code{tol} differ (by about \code{tol} times the
#'   conditioning of the share equations; see \code{\link{blp_contraction}()}).
#'   When the draws are formed on the fly
#'   and those of all \eqn{N} choice situations take at most this much
#'   (\eqn{8 K_w S N} bytes for \eqn{K_w} random coefficients and \eqn{S}
#'   draws), the first evaluation of the shares forms them and the later
#'   iterations reuse them, which saves up to about a quarter of each
#'   iteration on large designs; above it, every iteration forms them again,
#'   and nothing else is kept. What the draws leave (all of it where they are
#'   read from a cube) keeps the exponentials of the first choice situations'
#'   utilities at each draw, \eqn{8 S} bytes per row (and per choice
#'   situation with an outside option), for as many situations as fit within
#'   it and within half the memory limit less what the call holds (see
#'   \code{\link{set_num_threads}}). The later iterations read those
#'   situations' probabilities from them (see \code{\link{blp_contraction}()})
#'   without forming draws or exponentials: with every situation kept, an
#'   iteration takes about a third of the time. The default, \code{2^32}
#'   (4 GiB), covers the draws of up to about 1.8 million choice situations
#'   at \eqn{K_w = 3} and \eqn{S = 100}; \code{0} keeps nothing, and
#'   \code{Inf} keeps the draws whenever they are formed on the fly and can
#'   be allocated, and the exponentials up to that half of the memory limit.
#'   The memory is taken per call, on top of the fit's data (parallel workers
#'   each take their own).
#'   Where memory is committed only when used (Linux, macOS, and containers
#'   or batch jobs with memory limits), a budget above the memory actually
#'   free can end the R session rather than fall back: lower it, or use
#'   \code{0}, when memory is tight.
#' @param method The solver: \code{"anderson"} (the default), Anderson
#'   acceleration of the two-level step; \code{"simple"}, that step alone;
#'   \code{"original"}, Berry, Levinsohn and Pakes's contraction; or
#'   \code{"squarem"}, SQUAREM on the step (see \code{\link{blp}()}).
#' @param control A list of the method's settings: for \code{"anderson"},
#'   \code{memory} and \code{max_condition}; for \code{"squarem"},
#'   \code{scheme}, \code{step_min}, \code{step_max} and \code{step_factor}
#'   (see \code{\link{blp_contraction}()}); none for the others.
#' @param ... Additional arguments (ignored).
#' @details The inversion integrates each choice situation over the same
#'   draws as \code{predict()} (for a cross-sectional fit, the estimation
#'   draws; a panel fit's estimation draws are per decision maker), formed on
#'   the fly, in parallel, and kept across iterations within
#'   \code{keep_draws_bytes}, as are, within what they leave, the
#'   exponentials of as many choice situations as fit. With stored draws
#'   (\code{draws = "store"}) they are the points of the cube
#'   \code{\link{get_halton_normals}} would build, formed without it; with
#'   more than 128 random coefficients, the cube itself, read at every
#'   iteration (the exponentials are still kept, within
#'   \code{keep_draws_bytes}).
#' @returns The constants, an n x 1 matrix (see \code{\link{blp}()}). They
#'   include the effect of a column that the constants absorb and that the fit
#'   pinned at 0 (Identification in \code{\link{run_mxlogit}}), as a message
#'   says.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), w1 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_mxlogit(
#'   data = dt, id_col = "id", alt_col = "alt", choice_col = "choice",
#'   covariate_cols = "x1", random_var_cols = "w1", S = 50L
#' )
#' blp(fit, target_shares = rep(1/J, J))
#' }
#' @export
blp.choicer_mxl <- function(object, target_shares, delta_init = NULL,
                            tol = 1e-12, max_iter = 1000,
                            keep_draws_bytes = 2^32, method = "anderson",
                            control = list(), ...) {
  keep_draws_bytes <- .int64_to_double(keep_draws_bytes, "keep_draws_bytes")
  if (!is.numeric(keep_draws_bytes) || length(keep_draws_bytes) != 1L ||
      is.na(keep_draws_bytes) || keep_draws_bytes < 0) {
    stop("`keep_draws_bytes` must be a single non-negative number of bytes ",
         "(0 keeps nothing).", call. = FALSE)
  }
  .note_constants(object)
  .blp_common(object, target_shares, delta_init, tol, max_iter, method = method,
              control = control, free_ok = TRUE,
              solve = function(start, target, ctl) {
    d <- object[["data"]]
    pm <- object$param_map
    co <- object$coefficients
    # the draws only now, after every check
    gp <- .mxl_pred_draws(object$draws_info, length(d$M), "blp()")
    mu <- if (!is.null(pm$mu)) co[pm$mu] else rep(0, object$draws_info$K_w)
    mxl_blp_solve(delta = start, target_shares = target, X = d$X, W = d$W,
                  beta = co[pm$beta], mu = mu, L_params = co[pm$sigma],
                  alt_idx = d$alt_idx, M = d$M, weights = d$weights,
                  eta_draws = gp$eta_draws, rc_dist = object$rc_dist,
                  rc_correlation = object$rc_correlation, rc_mean = object$rc_mean,
                  include_outside_option = isTRUE(object$include_outside_option),
                  control = ctl, gen_seed = gp$gen_seed,
                  gen_scramble = gp$gen_scramble, gen_S = gp$gen_S,
                  cache_bytes = keep_draws_bytes)
  })
}

# --- predict: NL -------------------------------------------------------------

#' Predict from a nested logit model
#'
#' Computes choice probabilities or aggregate market shares, either for the
#' data used at fit time (default) or for counterfactual `newdata`.
#'
#' @param object A choicer_nl object.
#' @param type One of "probabilities" (individual-level choice probabilities)
#'   or "shares" (aggregate market shares).
#' @param newdata Optional data for counterfactual prediction. Either:
#'   * a data.frame in the same long format used at fit time (one row per
#'     id-alternative pair, with the fit-time id, alternative, and covariate
#'     columns; a choice column is not required). Alternative labels must have
#'     been seen at fit time; per-id subsets of alternatives are allowed. The
#'     alternative-to-nest mapping always comes from the fitted object (it
#'     indexes the estimated `lambda` parameters), so a nest column in
#'     `newdata` is not required and is ignored if present.
#'   * a list with elements `X`, `alt_idx`, `M` (and optionally `weights`)
#'     matching the layout of `object$data` — the "modified design matrix"
#'     path for policy simulation. `alt_idx` must use the fit-time integer
#'     codes from `object$alt_mapping`.
#'
#'   When `NULL` (default), the data stored at fit time is used (requires
#'   `keep_data = TRUE`).
#' @param weights Optional numeric vector with one weight per choice situation,
#'   used for `type = "shares"` aggregation. For a data.frame `newdata`,
#'   supply one weight per id in order of first appearance in `newdata`
#'   (weights are realigned internally to the sorted row order). Defaults to
#'   equal weights. Ignored when `newdata` is `NULL` (the stored fit weights
#'   apply).
#' @param ... Additional arguments (ignored).
#' @returns For "probabilities": a list with `choice_prob` and `utility`,
#'   one-column matrices with one row per row of the data; with a data.frame
#'   `newdata`, rows are ordered by id, then by fit-time alternative code
#'   (`alt_int` in `object$alt_mapping`). For "shares": the market shares as
#'   a one-column matrix with one row per alternative of `object$alt_mapping`,
#'   in its order (the outside option's first when it is modelled), 0 for an
#'   alternative that `newdata` does not offer.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 4
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, nest := rep(c(1L, 1L, 2L, 2L), N)]
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_nestlogit(dt, "id", "alt", "choice", c("x1", "x2"), "nest")
#' predict(fit, type = "shares")
#' predict(fit, type = "probabilities")
#' }
#' @export
predict.choicer_nl <- function(object, type = c("probabilities", "shares"),
                               newdata = NULL, weights = NULL, ...) {
  type <- match.arg(type)

  if (is.null(newdata)) {
    if (is.null(object[["data"]])) {
      stop("Prediction requires stored data. Refit with keep_data = TRUE.")
    }
    d <- object[["data"]]
    nest_idx <- d$nest_idx
  } else {
    # The per-alternative (length J) nest mapping is authoritative from the
    # fit since it indexes the estimated lambda parameters. New fits store it
    # top-level; older fits only carry it inside $data (keep_data = TRUE).
    nest_idx <- object$nest_idx %||% object[["data"]]$nest_idx
    if (is.null(nest_idx)) {
      stop("Cannot resolve the alternative-to-nest mapping: this fit stores ",
           "no 'nest_idx'. Refit to enable newdata prediction.")
    }
    d <- resolve_predict_newdata(object, newdata, weights = weights)
  }

  theta <- object$coefficients

  if (type == "probabilities") {
    nl_predict(
      theta = theta,
      X = d$X,
      alt_idx = d$alt_idx,
      M = d$M,
      nest_idx = nest_idx,
      use_asc = object$use_asc,
      include_outside_option = object$include_outside_option
    )
  } else {
    .pad_shares(nl_predict_shares(
      theta = theta,
      X = d$X,
      alt_idx = d$alt_idx,
      M = d$M,
      weights = d$weights,
      nest_idx = nest_idx,
      use_asc = object$use_asc,
      include_outside_option = object$include_outside_option
    ), object)
  }
}

# --- elasticities: NL --------------------------------------------------------

#' Elasticities for nested logit model
#'
#' @param object A \code{choicer_nl} object fitted with \code{keep_data = TRUE}.
#' @param elast_var Variable for elasticity computation: a column name (character)
#'   or 1-based index into the design matrix X.
#' @param ... Additional arguments (ignored).
#' @returns A J x J elasticity matrix with alternative labels.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 4
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, nest := rep(c(1L, 1L, 2L, 2L), N)]
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_nestlogit(dt, "id", "alt", "choice", c("x1", "x2"), "nest")
#' elasticities(fit, "x1")
#' }
#' @export
elasticities.choicer_nl <- function(object, elast_var, ...) {
  if (is.null(object[["data"]])) {
    stop("elasticities() requires stored data. Refit with keep_data = TRUE.")
  }
  d <- object[["data"]]
  idx <- resolve_var_index(elast_var, colnames(d$X))

  mat <- nl_elasticities_parallel(
    theta = object$coefficients,
    X = d$X,
    alt_idx = d$alt_idx,
    choice_idx = d$choice_idx,
    nest_idx = d$nest_idx,
    M = d$M,
    weights = d$weights,
    elast_var_idx = idx,
    use_asc = object$use_asc,
    include_outside_option = object$include_outside_option
  )

  label_matrix(mat, object$alt_mapping)
}

# --- diversion_ratios: NL ----------------------------------------------------

#' Diversion ratios for nested logit model
#'
#' @param object A \code{choicer_nl} object fitted with \code{keep_data = TRUE}.
#' @param ... Additional arguments (ignored).
#' @returns A J x J diversion ratio matrix with alternative labels.
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 4
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, nest := rep(c(1L, 1L, 2L, 2L), N)]
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_nestlogit(dt, "id", "alt", "choice", c("x1", "x2"), "nest")
#' diversion_ratios(fit)
#' }
#' @export
diversion_ratios.choicer_nl <- function(object, ...) {
  if (is.null(object[["data"]])) {
    stop("diversion_ratios() requires stored data. Refit with keep_data = TRUE.")
  }
  d <- object[["data"]]

  mat <- nl_diversion_ratios_parallel(
    theta = object$coefficients,
    X = d$X,
    alt_idx = d$alt_idx,
    nest_idx = d$nest_idx,
    M = d$M,
    weights = d$weights,
    use_asc = object$use_asc,
    include_outside_option = object$include_outside_option
  )

  label_matrix(mat, object$alt_mapping)
}

# --- blp: NL -----------------------------------------------------------------

#' BLP share inversion for the nested logit
#'
#' @param object A \code{choicer_nl} object fitted with \code{keep_data = TRUE}.
#' @param target_shares Numeric vector of target market shares.
#'   Length \code{J_inside} when no outside option, or \code{J_inside + 1}
#'   (with the outside option's share at index 1) when
#'   \code{include_outside_option = TRUE}.
#' @param delta_init Initial guess for delta (ASC) values. If \code{NULL},
#'   uses the estimated ASCs from the fitted model (zeros for a model fitted
#'   without them, \code{use_asc = FALSE}).
#' @param damping Multiplies each step, in (0, 1] (default 1); seldom needed
#'   (see \code{\link{nl_blp_contraction}()}).
#' @param tol Convergence tolerance on the largest absolute log-share
#'   residual (default 1e-12; see \code{\link{blp_contraction}()}).
#' @param max_iter The most evaluations of the shares (default 1000).
#' @param method The solver: \code{"anderson"} (the default), Anderson
#'   acceleration of the two-level step; \code{"simple"}, that step alone;
#'   \code{"original"}, Berry, Levinsohn and Pakes's contraction; or
#'   \code{"squarem"}, SQUAREM on the step (see \code{\link{blp}()}).
#' @param control A list of the method's settings: for \code{"anderson"},
#'   \code{memory} and \code{max_condition}; for \code{"squarem"},
#'   \code{scheme}, \code{step_min}, \code{step_max} and \code{step_factor}
#'   (see \code{\link{blp_contraction}()}); none for the others.
#' @param ... Additional arguments (ignored).
#' @returns The constants, an n x 1 matrix (see \code{\link{blp}()}).
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 4
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, nest := rep(c(1L, 1L, 2L, 2L), N)]
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' fit <- run_nestlogit(dt, "id", "alt", "choice", c("x1", "x2"), "nest")
#' blp(fit, target_shares = rep(1/J, J))
#' }
#' @export
blp.choicer_nl <- function(object, target_shares, delta_init = NULL,
                           damping = 1, tol = 1e-12, max_iter = 1000,
                           method = "anderson", control = list(), ...) {
  .blp_common(object, target_shares, delta_init, tol, max_iter, damping = damping,
              method = method, control = control,
              solve = function(start, target, ctl) {
    d <- object[["data"]]
    pm <- object$param_map
    # The full length-n_nests lambda vector the solver takes: singleton
    # nests' fixed at 1, the others' estimates scattered by ascending nest
    # index (as the kernels read them)
    n_nests <- max(d$nest_idx)
    lambda_full <- rep(1, n_nests)
    lambda_full[which(tabulate(d$nest_idx, n_nests) > 1L)] <- object$coefficients[pm$lambda]
    nl_blp_solve(delta = start, target_shares = target, X = d$X,
                 beta = object$coefficients[pm$beta], lambda = lambda_full,
                 alt_idx = d$alt_idx, nest_idx = d$nest_idx, M = d$M,
                 weights = d$weights,
                 include_outside_option = isTRUE(object$include_outside_option),
                 control = ctl)
  })
}

# --- choicer_hb (hierarchical Bayes) methods ---------------------------------
# Shared by choicer_hmnl and choicer_hmnp: posterior-draws objects with a
# b-coefficient block, a delta/xi quality ladder, and hierarchy summaries.
# Written once on the choicer_hb parent (not choicer_fit -- no loglik /
# Hessian machinery applies).

#' Print a hierarchical Bayes fit
#'
#' @param x A `choicer_hmnl` or `choicer_hmnp` object.
#' @param ... Additional arguments (ignored).
#' @returns The object invisibly.
#' @examples
#' \donttest{
#' sim <- simulate_hmnl_data(N = 50, T = 2, J = 3, seed = 42)
#' fit <- suppressWarnings(run_hmnlogit(sim$data, "task", "alt", "choice", c("x1", "x2"),
#'                     person_col = "pid",
#'                     mcmc = list(R = 300, burn = 100)))
#' print(fit)
#' }
#' @export
print.choicer_hb <- function(x, ...) {
  cat(model_display_name(x$model), "model\n")
  cat("Posterior-mean population coefficients (b):\n")
  print(round(x$coefficients, 4))
  cat("\nAlternatives:", x$J, " Respondents:", x$n_persons,
      " Choice situations:", x$nobs, "\n")
  cat("Draws kept:", x$mcmc$R_keep, " (R =", x$mcmc$R, ", burn =",
      x$mcmc$burn, ", thin =", x$mcmc$thin, ")\n")
  invisible(x)
}

#' Summarize a hierarchical Bayes fit
#'
#' Posterior summaries (mean, SD, equal-tailed credible interval) for the
#' population coefficients \eqn{b}, the mean-function coefficients
#' \eqn{\theta}, the alternative-effect variance \eqn{\sigma_d^2} (and, for
#' the HMNP, the raw shock variance trace), plus the \eqn{\delta_j} /
#' \eqn{\xi_j} quality ladder, acceptance diagnostics, and a consolidated
#' convergence-diagnostic table (rank-normalized R-hat, ESS bulk/tail, MCSE)
#' built from all retained chains (see [rhat()], [ess()], [mcse()]).
#'
#' @param object A `choicer_hmnl` or `choicer_hmnp` object.
#' @param prob Probability mass of the equal-tailed credible interval
#'   (default 0.95).
#' @inheritParams summary.choicer_mnl
#' @param ... Additional arguments (ignored).
#' @returns A `summary.choicer_hb` object.
#' @examples
#' \donttest{
#' sim <- simulate_hmnl_data(N = 50, T = 2, J = 3, seed = 42)
#' fit <- suppressWarnings(run_hmnlogit(sim$data, "task", "alt", "choice", c("x1", "x2"),
#'                     person_col = "pid",
#'                     mcmc = list(R = 300, burn = 100)))
#' summary(fit)
#' }
#' @export
summary.choicer_hb <- function(object, prob = 0.95, print_asc = 20L, ...) {
  asc <- .fit_asc_rows(object)
  .select_asc_rows(nrow(object$delta), asc, print_asc)
  if (!is.numeric(prob) || length(prob) != 1L || prob <= 0 || prob >= 1) {
    stop("prob must be a single number in (0, 1).")
  }
  structure(
    list(
      asc = asc,
      print_asc = print_asc,
      model = object$model,
      coefficients = build_bayes_coef_table(object$draws$b, prob),
      theta_table = build_bayes_coef_table(object$draws$theta, prob),
      sigma_d2_table = build_bayes_coef_table(
        matrix(object$draws$sigma_d2, ncol = 1,
               dimnames = list(NULL, "sigma_d^2")), prob),
      sigma2_table = if (!is.null(object$draws$sigma2)) {
        build_bayes_coef_table(
          matrix(object$draws$sigma2, ncol = 1,
                 dimnames = list(NULL, "sigma^2 (raw)")), prob)
      },
      delta = object$delta,
      xi = object$xi,
      W_mean = object$W_mean,
      accept = object$accept,
      rhat = object$rhat,
      diagnostic_table = .hb_diagnostic_table(object),
      prob = prob,
      nobs = object$nobs,
      n_persons = object$n_persons,
      J = object$J,
      mcmc = object$mcmc,
      elapsed_time = object$sampler$elapsed_time
    ),
    class = "summary.choicer_hb"
  )
}

#' Print the summary of a hierarchical Bayes fit
#'
#' @param x A `summary.choicer_hb` object.
#' @inheritParams summary.choicer_mnl
#' @details `print_asc` defaults to the selection stored by `summary()`.
#' @param ... Additional arguments (ignored).
#' @returns The object invisibly.
#' @export
print.summary.choicer_hb <- function(x, print_asc = x$print_asc %||% 20L, ...) {
  selection <- .select_asc_rows(nrow(x$delta), x$asc, print_asc,
                                strict = !missing(print_asc))
  cat(model_display_name(x$model), "model\n\n")
  cat("Population coefficients b (posterior):\n")
  print_bayes_coef_table(x$coefficients, x$prob)
  cat("\nDelta mean function theta (posterior):\n")
  print_bayes_coef_table(x$theta_table, x$prob)
  cat("\nAlternative-effect variance (posterior):\n")
  print_bayes_coef_table(x$sigma_d2_table, x$prob)
  if (!is.null(x$sigma2_table)) {
    cat("\nRaw shock variance (non-identified chain):\n")
    print_bayes_coef_table(x$sigma2_table, x$prob)
  }
  cat("\nQuality ladder (delta = mean utility vs the outside option;",
      "xi = delta - z'theta):\n")
  ladder <- data.frame(
    alternative = x$delta$alternative,
    delta_mean = round(x$delta$mean, 4),
    delta_sd = round(x$delta$sd, 4),
    xi_mean = round(x$xi$mean, 4),
    xi_sd = round(x$xi$sd, 4)
  )
  print(ladder[selection$rows, , drop = FALSE], row.names = FALSE,
        max = nrow(ladder) * ncol(ladder))
  .print_asc_note(selection)
  cat(sprintf("\nConvergence diagnostics (%d chain%s, %d draws each)\n",
              x$diagnostic_table$chains,
              if (x$diagnostic_table$chains == 1) "" else "s",
              x$diagnostic_table$R_keep))
  .print_hb_diagnostic_table(x$diagnostic_table)
  if (!is.null(x$accept) && !is.null(x$accept$mean_beta)) {
    cat(sprintf("Acceptance: beta %.2f, delta %.2f\n",
                x$accept$mean_beta, x$accept$mean_delta))
  } else {
    cat("Acceptance: conjugate \u2014 no acceptance step\n")
  }
  cat("\nRespondents:", x$n_persons, " Choice situations:", x$nobs,
      " Alternatives:", x$J, "\n")
  cat("Draws kept:", x$mcmc$R_keep, " Chains:", x$mcmc$chains, "\n")
  if (!is.null(x$elapsed_time)) cat("MCMC run time", x$elapsed_time, "\n")
  invisible(x)
}

#' Extract posterior means from a hierarchical Bayes fit
#'
#' @param object A `choicer_hmnl` or `choicer_hmnp` object.
#' @param component Which block to return: `"beta"` (population means b,
#'   default), `"theta"` (delta mean function), `"delta"` (alternative
#'   effects), or `"xi"` (unobserved quality, delta - z'theta).
#' @param ... Additional arguments (ignored).
#' @returns Named numeric vector of posterior means.
#' @examples
#' \donttest{
#' sim <- simulate_hmnl_data(N = 50, T = 2, J = 3, seed = 42)
#' fit <- suppressWarnings(run_hmnlogit(sim$data, "task", "alt", "choice", c("x1", "x2"),
#'                     person_col = "pid",
#'                     mcmc = list(R = 300, burn = 100)))
#' coef(fit)
#' coef(fit, component = "delta")
#' }
#' @export
coef.choicer_hb <- function(object,
                            component = c("beta", "theta", "delta", "xi"),
                            ...) {
  component <- match.arg(component)
  switch(component,
    beta = object$coefficients,
    theta = stats::setNames(colMeans(object$draws$theta),
                            colnames(object$draws$theta)),
    delta = stats::setNames(object$delta$mean, object$delta$alternative),
    xi = stats::setNames(object$xi$mean, object$xi$alternative)
  )
}

#' Posterior covariance of the population coefficients
#'
#' @param object A `choicer_hmnl` or `choicer_hmnp` object.
#' @param ... Additional arguments (ignored).
#' @returns K x K posterior covariance matrix of the b draws.
#' @export
vcov.choicer_hb <- function(object, ...) {
  object$vcov
}

#' Number of choice situations behind a hierarchical Bayes fit
#'
#' @param object A `choicer_hmnl` or `choicer_hmnp` object.
#' @param ... Additional arguments (ignored).
#' @returns Integer count of choice situations (tasks).
#' @export
nobs.choicer_hb <- function(object, ...) {
  object$nobs
}
