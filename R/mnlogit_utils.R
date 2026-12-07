
#' Runs multinomial logit estimation
#'
#' Estimates a multinomial logit model via maximum likelihood.
#'
#' Two workflows are supported:
#' \describe{
#'   \item{Convenience (default)}{Supply \code{data} and column names. Data
#'     preparation (\code{\link{prepare_mnl_data}}) is handled automatically.}
#'   \item{Advanced}{Call \code{\link{prepare_mnl_data}} yourself and pass the
#'     result via \code{input_data}.}
#' }
#'
#' @param data Data frame containing choice data (convenience workflow).
#'   Mutually exclusive with \code{input_data}.
#' @param id_col Name of the column identifying choice situations (individuals).
#' @param alt_col Name of the column identifying alternatives.
#' @param choice_col Name of the column indicating chosen alternative (1 = chosen, 0 = not chosen).
#' @param covariate_cols Vector of names of columns to be used as covariates.
#'   With \code{use_asc = TRUE}, none may be named like a constant,
#'   \code{ASC_<label>}.
#' @param input_data List output from \code{\link{prepare_mnl_data}} (advanced
#'   workflow). Mutually exclusive with \code{data}. Its weights must be
#'   finite and strictly positive and its \code{X} finite, which
#'   \code{prepare_mnl_data()} ensures; the fit checks them again, in case the
#'   object was edited, before it first evaluates the likelihood (integer64
#'   weights are converted to double).
#' @param optimizer Optimizer to use: \code{"nloptr"} (default), \code{"optim"}, or
#'   a custom function with signature \code{f(theta_init, eval_f, lower, upper, control)}
#'   where \code{eval_f(theta)} returns \code{list(objective, gradient)}.
#'   Must return a list with \code{par}/\code{value} (or \code{solution}/\code{objective}).
#'   If the custom function accepts \code{control} or \code{...}, the \code{control}
#'   argument is forwarded; otherwise it is silently ignored.
#'   With \code{scale_vars} other than \code{"none"}, it receives
#'   \code{theta_init}, \code{lower}, \code{upper} and \code{eval_f} in the
#'   scaled coordinates, and its \code{par} is mapped back.
#' @param control List of optimizer-specific control parameters passed to the
#'   chosen optimizer (e.g., \code{list(maxeval = 2000)} for nloptr). With
#'   \code{scale_vars} other than \code{"none"}, settings in parameter units
#'   apply to the scaled coordinates.
#' @param scale_vars How the optimizer's coordinates are scaled. The choice
#'   does not change the estimator; it changes how fast, and whether, the
#'   optimizer reaches the maximum. \code{"bhhh"} (default) scales each
#'   parameter by the inverse square root of the diagonal of the BHHH (outer
#'   product of gradients) matrix at the start values (all zeros), rounded to a
#'   power of two, from one extra gradient pass, so that the BHHH diagonal, an
#'   estimate of the curvature, is near one at the start values in every
#'   coordinate, the constants' included (theirs follow the alternatives'
#'   shares). Where the diagonal is unusable (no finite, positive entry), the
#'   parameters are left unscaled, with a message. \code{"none"} hands the
#'   optimizer the parameters as they are (the default in choicer 0.2.x). With
#'   \code{"sd"} (sample standard deviation), \code{"mad"} (\code{stats::mad})
#'   or \code{"iqr"} (\code{stats::IQR(x) / 1.349}), the optimizer works on the
#'   coefficients \code{X} would have with every column divided by the chosen
#'   scale (each coefficient times its column's scale); the constants keep
#'   their scale, the data are not divided, and the fit holds no scaled copy of
#'   them. With any choice but \code{"none"} (so by default), the optimizer, a
#'   custom one included, works in the scaled coordinates, so settings in
#'   parameter units in \code{control} (nloptr's \code{xtol_abs}, optim's
#'   \code{parscale}) apply to the scaled coordinates; \code{"none"} keeps the
#'   parameters' units. Coefficients are reported in natural units and the
#'   standard errors computed in them, from the information matrix
#'   equilibrated before it is inverted, whatever the choice, so, where the
#'   likelihood is well identified and every choice reaches its maximum,
#'   reported quantities do not depend on this choice beyond the optimizer's
#'   tolerance.
#' @param weights Optional vector of weights for each choice situation. If \code{NULL}, equal weights are used. All weights must be finite and strictly positive.
#' @param weights_col Optional name of a column in \code{data} holding per-row
#'   weights (convenience workflow only). The column must be constant within each
#'   \code{id_col} (one weight per choice situation) and is collapsed accordingly.
#'   Mutually exclusive with \code{weights}. All weights must be finite and strictly
#'   positive. Used for choice-based / WESML
#'   weighting; pair with \code{se_method = "sandwich"} for valid inference.
#' @param outside_opt_label The label of the outside option or of the base
#'   alternative, given in the class of the alternative column. With
#'   \code{include_outside_option = TRUE} it labels the outside option, which
#'   the model adds: rows of the data that carry it are dropped, and it names
#'   the outside option's row of \code{alt_mapping}. Without the outside option
#'   it names the base alternative, coded first (with constants, its constant is
#'   normalized to 0); it must be one of the alternatives, and \code{NULL} (the
#'   default) makes the first alternative in sort order the base.
#' @param include_outside_option Logical indicating whether to include an outside option in the model.
#' @param use_asc Logical indicating whether to include alternative-specific
#'   constants (ASCs) in the model. An alternative's constant has no finite
#'   maximum-likelihood estimate when the alternative is never chosen in the
#'   data, or is chosen in every choice situation that offers it (the
#'   likelihood keeps rising as the constant falls, or grows); when the
#'   outside option or the base alternative is never chosen, or chosen
#'   wherever it is offered, the other constants have none together. The fit
#'   then warns (class \code{choicer_unbounded_constants}) before the
#'   optimizer runs, naming them. It counts rows (\code{alt_mapping}), so an
#'   alternative listed twice in a choice situation can hide being chosen
#'   wherever it is offered.
#' @param keep_data Logical. If \code{TRUE} (default), stores prepared data in the
#'   returned object for \code{predict()} and post-estimation functions.
#' @param se_method Method for computing standard errors: \code{"hessian"}
#'   (default, analytical Hessian), \code{"bhhh"} (outer product of gradients),
#'   \code{"sandwich"} (robust Huber--White / WESML variance
#'   \eqn{A^{-1} B A^{-1}}), or \code{"cluster"} (cluster-robust sandwich;
#'   requires \code{cluster_col} or a prepared \code{input_data} with a
#'   \code{cluster} field). Use \code{"sandwich"} under choice-based / WESML
#'   weighting. Any of these can also be recomputed post hoc via
#'   \code{vcov(fit, type = )}.
#' @param cluster_col Optional name of a column in \code{data} holding cluster
#'   labels for cluster-robust standard errors (e.g. a person id when the same
#'   decision maker contributes several choice situations). Must be constant
#'   within each \code{id_col}. Supplying \code{cluster_col} without an explicit
#'   \code{se_method} selects \code{se_method = "cluster"}.
#' @param nloptr_opts Deprecated. Use \code{optimizer} and \code{control} instead.
#' @param polish A Newton phase after the optimizer (see the section
#'   below): \code{"none"} (default) has none; \code{"newton"} steps on the
#'   analytic Hessian of the log-likelihood, \code{"bhhh"} on the BHHH (outer
#'   product of the gradients) matrix, both with the fit's weights.
#' @param polish_control List of settings of the Newton phase, any of
#'   \code{max_iter} (20; 0 evaluates the decrement at the optimizer's
#'   solution without stepping), \code{tol_decrement} (\eqn{10^{-8}}{1e-8},
#'   in log-likelihood units of weights with mean one: the decrement is taken
#'   over the mean weight, so that the rule does not depend on the weights'
#'   scale) and \code{tol_step} (\eqn{10^{-12}}{1e-12}: a step shorter than
#'   this, relative to the parameters' magnitudes plus their scales, stops
#'   the polish unconverged).
#' @returns A \code{choicer_mnl} object (inherits from \code{choicer_fit}).
#'   Standard S3 methods available: \code{summary()}, \code{coef()}, \code{vcov()},
#'   \code{logLik()}, \code{AIC()}, \code{BIC()}, \code{nobs()}, \code{predict()}.
#'   The variance is computed once the optimizer has stopped. If that step
#'   fails with an error (an allocation in R, say), the fit returns its
#'   estimates without it (\code{vcov} \code{NULL}, \code{NA} standard
#'   errors, the error's message in \code{variance_error}) and warns, naming
#'   the \code{vcov(fit, type = )} that computes the variance later from a
#'   fit that keeps its data (\code{keep_data = TRUE}). The compiled
#'   Hessian, BHHH and cluster-meat routines check their memory before
#'   allocating (see \code{\link{set_num_threads}}); only small
#'   per-situation buffers are allocated inside their parallel loops, where
#'   an allocation that fails still terminates R.
#'   With \code{polish}, \code{fit$optimizer$polish} records the Newton
#'   phase, as \code{\link{run_mxlogit}}'s does: \code{method},
#'   \code{converged}, \code{iterations} and \code{damped}, \code{decrement}
#'   (over the mean weight; \code{NA} where the curvature on the parameters
#'   moved was not positive definite, or none was evaluated) and
#'   \code{lambda}, \code{message},
#'   \code{evaluations}, \code{active}, \code{held}, \code{flat},
#'   \code{improvement}, \code{error}, \code{elapsed_time} (which
#'   \code{fit$optimizer$elapsed_time} includes) and \code{optimizer}, the
#'   optimizer's own \code{convergence}, \code{message}, \code{iterations} and
#'   \code{elapsed_time}. A converged polish sets \code{convergence} to the
#'   optimizer's success code (1 for nloptr, 0 for optim and a custom
#'   optimizer) and leads \code{message} with its verdict; otherwise both keep
#'   the optimizer's, the polish's reason appended to the message. A polish
#'   that stops with an error (the Hessian's memory check, say) keeps its
#'   last accepted point and warns (class \code{choicer_polish_failed}).
#'   An optimizer that reports a failure (nloptr's negative codes, such as
#'   \code{NLOPT_FAILURE} where L-BFGS's line search gives up, and optim's 10,
#'   51 and 52) may have returned its start values or stopped at the maximum,
#'   which its code cannot tell. Without a polish, a Newton phase of no steps
#'   then checks its point: \code{fit$optimizer$polish} records it
#'   (\code{iterations} 0), and a point it certifies takes the success code
#'   as above. A point no polish certified keeps the failure code and warns
#'   (class \code{choicer_optimizer_failed}). So too an optimizer stopped at
#'   its cap, whoever set it (nloptr's 5, \code{maxeval}, and 6,
#'   \code{maxtime}; optim's 1, \code{maxit}; no custom optimizer): the same
#'   phase checks its point, one pass of the Hessian that the variance reuses
#'   except under \code{se_method = "bhhh"}, and a point nothing certified
#'   keeps its code and warns (class \code{choicer_optimizer_capped}), giving
#'   the Newton decrement where the Hessian is positive definite, roughly the
#'   log-likelihood still to gain under weights of mean one.
#'   \code{suppressWarnings(classes = "choicer_optimizer_capped")} silences a
#'   deliberate short run.
#' @section Newton phase (polish):
#' The polish does not change the estimator. From wherever the optimizer
#' stopped, it takes Newton steps on the curvature of the log-likelihood and
#' certifies the maximum: it converges when the Newton decrement
#' \eqn{\nu = \frac{1}{2} g^\top C^{-1} g}{nu = g' C^-1 g / 2}, with \eqn{g}
#' the gradient and \eqn{C} the curvature on the parameters it moves, over
#' the mean weight, falls below \code{tol_decrement}. On a positive definite
#' Hessian (of the weights scaled to mean one) every linear combination of
#' the estimates then lies within
#' \eqn{\sqrt{2\nu}}{sqrt(2 nu)} of its standard error of the maximum of the
#' log-likelihood's quadratic model (\eqn{1.4 \times 10^{-4}}{1.4e-4} at the
#' default). \code{"bhhh"} is cheaper per step but converges linearly, its
#' decrement on its own shows only a stationary point, and it needs at least
#' as many choice situations as the parameters it moves. A trial point at
#' which the likelihood kernel replaces a value (a log probability clamped
#' to \eqn{-10^{10}}{-1e10}, which it warns of, a total or gradient entry
#' that is not finite) is rejected.
#'
#' The multinomial logit's log-likelihood is concave, so the maximum the
#' polish certifies is the global one wherever the model is identified (a
#' positive definite Hessian). In a study on census- and claims-style
#' designs (about 2,500 and 500 alternatives, 17,000 to 245,000 choice
#' situations) the default fit stopped at the maximum and
#' \code{polish = "newton"} certified it at once, its Hessian then serving
#' the variance; with \code{scale_vars = "none"} the optimizer stopped up to
#' 9 log-likelihood units short (at its 1,000-evaluation limit on three of
#' the four designs), a gap the polish closed in 1 to 6 steps.
#'
#' The constants of inside alternatives without a finite estimate (see
#' \code{use_asc}) are held at the optimizer's values, and the certificate
#' concerns the other parameters given them. Where the base alternative or
#' the outside option is the one without, the other constants diverge
#' together and the polish does not report convergence, unless the reference
#' is never chosen and the held constants (of alternatives chosen wherever
#' offered) anchor all the others, which stops their rise: each other
#' constant's alternative is offered in a choice situation that chooses a
#' held alternative, or one anchored so. Under \code{scale_vars = "none"},
#' whose coordinates are the parameters' own units, the steps' scales come
#' from one BHHH pass at the optimizer's solution (one gradient evaluation).
#' The polish's last curvature serves the variance where \code{se_method}
#' needs it, unless the polish fell back to the optimizer's solution, its
#' curvature failed, or its start could not be evaluated: after
#' \code{"newton"}, the Hessian of \code{"hessian"} and the bread of
#' \code{"sandwich"} and \code{"cluster"}; after \code{"bhhh"}, the BHHH
#' matrix of \code{"bhhh"}. \code{\link{run_mxlogit}} describes the steps,
#' the damping, the bounds and the line search.
#' @inheritSection prepare_mnl_data Covariates that vary within no choice situation
#' @inheritSection prepare_mnl_data Column names
#' @inheritSection prepare_mnl_data Missing and non-finite values
#' @examples
#' \donttest{
#' library(data.table)
#' set.seed(42)
#' N <- 100; J <- 3; beta_true <- c(1.0, -0.5)
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, V := drop(as.matrix(.SD) %*% beta_true), .SDcols = c("x1","x2")]
#' dt[, prob := exp(V) / sum(exp(V)), by = id]
#' dt[, choice := as.integer(alt == sample(alt, 1, prob = prob)), by = id]
#'
#' fit <- run_mnlogit(dt, "id", "alt", "choice", c("x1", "x2"))
#' summary(fit)
#' coef(fit)
#' AIC(fit)
#' predict(fit, type = "shares")
#' }
#' @importFrom nloptr nloptr
#' @export
run_mnlogit <- function(
    data = NULL,
    id_col = NULL,
    alt_col = NULL,
    choice_col = NULL,
    covariate_cols = NULL,
    input_data = NULL,
    optimizer = NULL,
    control = list(),
    weights = NULL,
    weights_col = NULL,
    outside_opt_label = NULL,
    include_outside_option = FALSE,
    use_asc = TRUE,
    keep_data = TRUE,
    scale_vars = c("bhhh", "none", "sd", "mad", "iqr"),
    se_method = c("hessian", "bhhh", "sandwich", "cluster"),
    cluster_col = NULL,
    nloptr_opts = NULL,
    polish = c("none", "newton", "bhhh"),
    polish_control = list()
) {
  cl <- match.call()
  se_method_default <- missing(se_method)

  # Backward compatibility: nloptr_opts -> optimizer + control
  if (!is.null(nloptr_opts)) {
    message("'nloptr_opts' is deprecated. Use 'optimizer' and 'control' instead.")
    optimizer <- optimizer %||% "nloptr"
    control <- nloptr_opts
  }

  scale_vars <- match.arg(scale_vars)
  se_method <- match.arg(se_method)
  polish <- match.arg(polish)
  polish_control <- .polish_control(polish_control)
  if (!is.null(cluster_col) && se_method_default) se_method <- "cluster"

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
         "Bake weights into `input_data` via prepare_mnl_data(weights_col = ) ",
         "or supply `weights` to prepare_mnl_data().")
  }
  if (has_input && !is.null(cluster_col)) {
    stop("`cluster_col` is only supported in the convenience (data) workflow. ",
         "Bake cluster labels into `input_data` via ",
         "prepare_mnl_data(cluster_col = ).")
  }

  if (has_data) {
    # Convenience workflow: validate required column-name arguments
    if (is.null(id_col) || is.null(alt_col) || is.null(choice_col) ||
        is.null(covariate_cols)) {
      stop("Convenience workflow requires: id_col, alt_col, choice_col, ",
           "and covariate_cols.")
    }
    # WESML provenance present but no weights supplied: auto-adopt the recorded
    # weight column, or error -- never silently fit unweighted under a WESML label.
    if (!is.null(cs_meta) && is.null(weights) && is.null(weights_col)) {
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
    input_list <- prepare_mnl_data(
      data, id_col, alt_col, choice_col, covariate_cols,
      weights = weights,
      weights_col = weights_col,
      outside_opt_label = outside_opt_label,
      include_outside_option = include_outside_option,
      cluster_col = cluster_col
    )
  } else {
    # Advanced workflow: use input_data directly, once its weights (finite
    # and strictly positive) and X (finite) are checked, before any
    # evaluation of the likelihood
    input_list <- .check_input_data(input_data)
  }

  if (se_method == "cluster" && is.null(input_list$cluster)) {
    stop("se_method = \"cluster\" needs cluster labels: pass `cluster_col=` ",
         "(convenience workflow) or prepare `input_data` with ",
         "prepare_mnl_data(cluster_col = ).", call. = FALSE)
  }

  # Resolve alt_col for parameter naming (needed by both workflows)
  if (is.null(alt_col)) alt_col <- names(input_list$alt_mapping)[2]

  # Parameter dimensions
  K_x <- ncol(input_list$X)
  J <- nrow(input_list$alt_mapping)
  n_asc <- if (use_asc) J - 1 else 0
  n_params <- K_x + n_asc
  theta_init <- rep(0, n_params)

  # Parameter names and index map (built early so the scaling layer can address
  # blocks and so theta_hat/vcov/se can be named downstream).
  asc_names <- if (use_asc) {
    paste0("ASC_", input_list$alt_mapping[[alt_col]][seq_len(J)[-1L]],
           recycle0 = TRUE)
  } else {
    character(0)
  }
  param_names <- c(colnames(input_list$X), asc_names)
  .check_param_names(list(param_names), "ASC_<label>")
  # Checked here, not where the estimates are named after the optimizer:
  # a hand-built input_data's X needs a name per column.
  if (length(param_names) != n_params) {
    stop("`input_data$X` needs one column name per covariate (", K_x,
         " columns, ", length(colnames(input_list$X)), " names): they name the ",
         "coefficients.", call. = FALSE)
  }
  param_map <- list(beta = seq_len(K_x))
  if (n_asc > 0) param_map$asc <- K_x + seq_len(n_asc)

  # The variance's inputs, checked here, before the column scales, the
  # "bhhh" pass and the optimizer, as the variance step checks them: the
  # weights against se_method and the choice-based-sampling provenance, then
  # the cluster labels, one per choice situation.
  choice_sampling <- .resolve_choice_sampling(
    weights = input_list$weights, se_method = se_method,
    cs_meta = cs_meta, has_input = has_input, prepare_fn = "prepare_mnl_data"
  )
  if (se_method == "cluster") {
    .check_cluster_labels(input_list$cluster, length(input_list$M))
  }

  # Constants without a finite estimate (alternatives never chosen, or chosen
  # wherever offered), warned before the fit. A polish holds those of the
  # inside alternatives; with "bhhh", the BHHH matrix of the choice situations
  # must have the rank of the parameters it moves.
  unbounded <- if (n_asc > 0) .warn_unbounded_constants(input_list$alt_mapping)
  # Where the reference is never chosen, the alternatives that anchor the
  # constants against a common rise (.polish_anchors())
  polish_setup <- function(polish) {
    held <- .polish_held(polish, unbounded, param_map$asc, n_params,
                         n_units = length(input_list$M))
    list(held = held,
         anchors = .polish_anchors(polish, unbounded, held, NULL, param_map$asc,
                                   input_list$alt_mapping,
                                   list(alt_idx = input_list$alt_idx,
                                        choice_idx = input_list$choice_idx,
                                        M = input_list$M)))
  }
  setup <- polish_setup(polish)

  # --- The optimizer's coordinates: column scales (scale_vars) ----------------
  # scale_vars chooses the optimizer's coordinates, theta = m * theta_t + c
  # (.coordinate_map()); the kernels evaluate the model at theta on the
  # natural X, and estimates and variances are reported in natural units.
  # "sd", "mad" and "iqr" take the map from the columns' scales (their sample
  # SD or a robust SD-equivalent), so that the optimizer sees the likelihood
  # of X with its columns divided by them; "bhhh" takes it from the BHHH
  # diagonal at the start values.
  sX <- rep(1, K_x); names(sX) <- colnames(input_list$X)
  col_scaled <- scale_vars %in% c("sd", "mad", "iqr")
  if (col_scaled && K_x > 0) {
    sX <- .column_scales(input_list$X, scale_vars)
    .assert_scales_ok(sX, scale_vars, "fixed-coefficient")
  }

  # The model's objective, gradient and overflow flag at theta (captures data
  # in environment); `...` takes opg_diag
  model_f <- function(theta, ...) {
    mnl_loglik_gradient_parallel(
      theta = theta,
      X = input_list$X,
      alt_idx = input_list$alt_idx,
      choice_idx = input_list$choice_idx,
      M = input_list$M,
      weights = input_list$weights,
      use_asc = use_asc,
      include_outside_option = input_list$include_outside_option,
      ...
    )
  }

  # --- The optimizer's coordinates --------------------------------------------
  #   theta_natural = map$scale * theta_t + map$shift
  # "bhhh": the BHHH diagonal at the start values, from one gradient pass.
  t_bpass <- system.time(
    opg0 <- if (scale_vars == "bhhh") model_f(theta_init, opg_diag = TRUE)$opg_diag,
    gcFirst = FALSE
  )
  map <- .coordinate_map(scale_vars, param_map, n_params, sX = sX,
                         opg_diag = opg0)

  # Run the optimizer in the map's coordinates, on the objective and gradient
  # alone (the list it saw before the kernel returned its overflow flag)
  elapsed <- system.time({
    opt <- .optimize_in_coordinates(
      map = if (scale_vars != "none") map, optimizer = optimizer,
      theta_init = theta_init, eval_f = function(theta) {
        res <- model_f(theta)
        res$overflow <- NULL
        res
      },
      control = control
    )
  })

  elapsed <- elapsed + t_bpass  # "bhhh"'s gradient pass counts
  message("Optimization run time ", convertTime(elapsed))

  # --- The Newton phase (polish) ----------------------------------------------
  # From the optimizer's solution, damped Newton steps on the analytic Hessian
  # ("newton") or the BHHH matrix ("bhhh", its weights unsquared), in natural
  # units (.polish_fit()), on the raw objective, whose overflow flag fails a
  # trial point; under scale_vars = "none" the steps' scales come from one
  # BHHH pass at the optimizer's solution. The estimator is unchanged. Where
  # the optimizer reports a failure or stops at its cap and no polish was asked
  # for, a phase of no steps checks its point.
  polish_record <- NULL
  curv <- NULL
  polish_asked <- polish != "none"
  if (.check_optimizer_stop(polish, opt, optimizer)) {
    polish <- "newton"
    polish_control$max_iter <- 0L
    setup <- polish_setup(polish)
  }
  if (polish != "none") {
    curv_kernel <- if (polish == "newton") mnl_loglik_hessian_parallel else mnl_bhhh_parallel
    curv_f <- function(theta) {
      curv_kernel(
        theta = theta, X = input_list$X, alt_idx = input_list$alt_idx,
        choice_idx = input_list$choice_idx, M = input_list$M,
        weights = input_list$weights, use_asc = use_asc,
        include_outside_option = input_list$include_outside_option
      )
    }
    # The polish's last curvature, when evaluated at the point it returns, is
    # the variance's own matrix there where se_method needs that one: the
    # Hessian, as the bread of "hessian", "sandwich" and "cluster"; the BHHH
    # matrix with the weights unsquared, for "bhhh" (the robust meat squares
    # them)
    reuse <- switch(polish, newton = se_method != "bhhh", bhhh = se_method == "bhhh")
    pf <- .polish_fit(polish, opt, elapsed, param_names, model_f, curv_f,
                      lower = NULL, upper = NULL,
                      scale = if (scale_vars != "none") map$scale,
                      control = polish_control, held = setup$held,
                      keep_curvature = reuse, unbounded = unbounded,
                      asc_idx = param_map$asc,
                      alt_mapping = input_list$alt_mapping,
                      anchors = setup$anchors,
                      weights = input_list$weights, optimizer = optimizer,
                      asked = polish_asked)
    opt <- pf$opt
    polish_record <- pf$record
    curv <- pf$curvature
    elapsed <- elapsed + pf$time
    # the list's reference to a kept curvature, dropped so that curv <- NULL
    # after the variance frees it
    pf <- NULL
  }
  .warn_optimizer_stop(opt, optimizer, theta_init, polish_record, scale_vars,
                       polish_asked, scale = if (scale_vars != "none") map$scale)

  theta_hat <- opt$par
  names(theta_hat) <- param_names

  # The optimizer's record, with the polish's only when there is one
  opt_info <- list(
    name = if (is.function(optimizer)) "custom" else (optimizer %||% "nloptr"),
    control = control,
    elapsed_time = elapsed[["elapsed"]],
    iterations = opt$iterations
  )
  if (!is.null(polish_record)) opt_info$polish <- polish_record

  # Build S3 object
  fit <- new_choicer_mnl(
    call = cl,
    coefficients = theta_hat,
    loglik = -opt$value,
    nobs = input_list$N,
    n_params = n_params,
    convergence = opt$convergence,
    message = opt$message,
    data_spec = input_list$data_spec %||% list(
      id_col = id_col,
      alt_col = alt_col,
      choice_col = choice_col,
      covariate_cols = covariate_cols,
      outside_opt_label = outside_opt_label
    ),
    alt_mapping = input_list$alt_mapping,
    param_map = param_map,
    use_asc = use_asc,
    include_outside_option = input_list$include_outside_option,
    optimizer = opt_info,
    data = list(
      X = input_list$X,
      alt_idx = input_list$alt_idx,
      choice_idx = input_list$choice_idx,
      M = input_list$M,
      weights = input_list$weights,
      cluster = input_list$cluster,
      situation_ids = input_list$situation_ids
    ),
    scale_vars = scale_vars,
    sX = sX,
    se_method = se_method,
    choice_sampling = choice_sampling,
    param_scale = stats::setNames(map$scale, param_names),
    param_shift = stats::setNames(map$shift, param_names)
  )
  # Compute vcov eagerly using the selected SE method, by the route
  # vcov(fit, type = ) takes post hoc: at the estimates, in natural units,
  # inverted equilibrated. For "sandwich" (robust / WESML) standard errors,
  # V = A^{-1} B A^{-1} with bread A = weighted negated Hessian and meat B =
  # weight-squared OPG (the BHHH kernel with weights^2, its per-situation
  # score being weight-free). For "cluster", the meat is the outer product of
  # within-cluster sums of weighted scores, summed in C++ without the N x p
  # score matrix. After a polish, its last curvature stands in for the matrix
  # the variance would otherwise evaluate at the same point (curv, above). An
  # error here (an allocation that fails, a kernel's memory check) returns
  # the estimates without a variance, with a warning (.vcov_failed()).
  vcov_result <- tryCatch(
    .assemble_score_vcov(fit, type = .vcov_type(se_method),
                         what = "`cluster_col`",
                         bread = if (polish == "newton") curv,
                         bhhh = if (polish == "bhhh") curv),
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

#' Prepare inputs for multinomial logit estimation
#'
#' Prepares and validates inputs for multinomial logit estimation routine.
#'
#' @param data Data frame containing choice data.
#' @param id_col Name of the column identifying choice situations (individuals).
#' @param alt_col Name of the column identifying alternatives.
#' @param choice_col Name of the column indicating chosen alternative (1 = chosen, 0 = not chosen).
#' @param covariate_cols Vector of names of columns to be used as covariates.
#' @param weights Optional vector of weights for each choice situation. If `NULL`, equal weights are used. All weights must be finite and strictly positive.
#' @param weights_col Optional name of a column in `data` holding per-row
#'   weights. The column must be constant within each `id_col` (one weight per
#'   choice situation) and is collapsed accordingly. Mutually exclusive with
#'   `weights`. All weights must be finite and strictly positive.
#' @param outside_opt_label The label of the outside option or of the base
#'   alternative, given in the class of the alternative column. With
#'   `include_outside_option = TRUE` it labels the outside option, which the
#'   model adds: rows of the data that carry it are dropped, and it names the
#'   outside option's row of `alt_mapping`. Without the outside option it names
#'   the base alternative, coded first (with constants, its constant is
#'   normalized to 0); it must be one of the alternatives, and `NULL` (the
#'   default) makes the first alternative in sort order the base.
#' @param include_outside_option Logical indicating whether to include an outside option in the model.
#' @param cluster_col Optional name of a column in `data` holding cluster labels
#'   for cluster-robust standard errors (e.g. a person id when the same decision
#'   maker contributes several choice situations). Must be constant within each
#'   `id_col`. Collapsed to one label per choice situation and returned as
#'   `cluster`; used by `se_method = "cluster"` and `vcov(fit, type = "cluster")`.
#' @returns A list containing:
#'   \itemize{
#'     \item `X`: Design matrix (sum(M) x K, double).
#'     \item `alt_idx`: Integer vector of alternative indices.
#'     \item `choice_idx`: Integer vector of chosen alternative indices.
#'     \item `M`: Integer vector with number of alternatives per choice situation.
#'     \item `N`: Number of choice situations.
#'     \item `weights`: Vector of weights.
#'     \item `cluster`: Vector of cluster labels (or `NULL`).
#'     \item `situation_ids`: Choice-situation ids in prepared (sorted) order.
#'     \item `include_outside_option`: Logical flag.
#'     \item `alt_mapping`: Data.table mapping alternatives to summary statistics.
#'     \item `dropped_cols`: Names of the columns dropped, if any: without an
#'       outside option those that vary within no choice situation (see
#'       below), then collinear ones.
#'   }
#' @section Covariates that vary within no choice situation:
#' A covariate with one value on all of a choice situation's alternatives, in
#' every situation (a decision maker's age, say, entered on its own), adds the
#' same amount to every alternative's utility within each situation. Without
#' an outside option it cancels from every utility difference, so the
#' likelihood does not depend on its coefficient, which is not identified.
#' So it does in the nested logit, whatever the nests: its choice
#' probabilities depend on a situation's utilities only through their
#' differences. The preparation drops such columns of `covariate_cols` with a
#' warning that names them (class `choicer_unidentified_covariates`) and stops
#' when no covariate remains, since these models need one.
#' `prepare_mnl_data()` and `prepare_nl_data()` list the columns dropped in
#' `dropped_cols`; a fit's coefficients name the columns kept. The check
#' compares each choice situation's alternatives on their own. The comparison
#' is exact and takes each column alone: a covariate whose values differ
#' across a situation's alternatives only by rounding is not found, and
#' leaves the information nearly singular. Nor is a combination of
#' columns that varies within no situation (`x` and `x + age` differ by
#' `age`), which leaves a combination of their coefficients unidentified.
#' Such a characteristic can still shift choices through its interaction with
#' an alternative's attribute or constant.
#'
#' These columns are dropped before collinear ones are looked for, so that a
#' column of no use to the likelihood cannot decide which column that check
#' drops. Take the time each alternative was shown, a time stamp seconds
#' apart within a choice situation, entered after the time the situation
#' began (one value per situation): at that scale the QR finds the two
#' collinear, and would drop the alternatives' times and keep the
#' situation's. The check for collinear columns reads the columns' levels, so
#' a set of columns that depends only within choice situations keeps all its
#' columns, and a combination of their coefficients stays unidentified: `x`
#' next to `x + age`, or a dummy for every alternative, whose sum is one in
#' every row.
#'
#' With an outside option such a covariate moves the inside alternatives
#' against the outside option and is kept, with a message (none where no
#' situation has two alternatives: there every covariate is such a
#' covariate). With constants (`use_asc = TRUE` in `run_mnlogit()` and
#' `run_nestlogit()`), only its variation between choice situations
#' identifies its coefficient: a covariate with one value over the whole
#' sample is then collinear with the constants. A column of zeros moves
#' nothing: next to other columns the check for collinear columns drops it,
#' and alone it stops the preparation, as when no covariate remains.
#'
#' A design built or edited by hand, or prepared by an earlier version, and
#' passed as `input_data` is not checked: prepare such data again with
#' `prepare_mnl_data()` or `prepare_nl_data()`. Without an outside option
#' such a column leaves the information singular in exact arithmetic, and
#' what the fit reports then turns on rounding, so its standard errors cannot
#' show that a coefficient is not identified. The information's inversion
#' can fail, leaving every standard error `NA`, as it always does for a
#' column of zeros. Or it can succeed, and give the column's coefficient an
#' estimate of no meaning with a standard error of any size: `NA`, huge, or
#' small enough to look precise (a time stamp in seconds can get one). Other
#' coefficients' standard errors can then be `NA` too.
#' @section Column names:
#' No column the model uses (the id, alternative, choice, covariate, weight,
#' cluster, nest or decision-maker column) may have a name starting with
#' `.choicer_`, which choicer reserves for its working columns, and the
#' alternative column may not be named `alt_int`, `N_OBS`, `N_CHOICES`,
#' `TAKE_RATE` or `MKT_SHARE`, the names of the other columns of
#' `alt_mapping`. Either is an error that names the column. Columns the model
#' does not use may have any name.
#' @section Missing and non-finite values:
#' A choice situation with a missing value (`NA` or `NaN`) in a covariate is
#' dropped, with a warning that counts the situations dropped, and so is one
#' with an infinite value (`Inf` or `-Inf`), with a warning that also names
#' the covariates that hold such values. A preparation that would drop every
#' choice situation stops instead. Infinite values usually come from a
#' transformation such as `log(0)`; dropping their situations selects the
#' sample on that covariate, so they are often better fixed before the data
#' are prepared. Prepared data passed to a fitting function as `input_data`
#' are not filtered again: such values in them are an error.
#' @examples
#' library(data.table)
#' set.seed(42)
#' N <- 50; J <- 3
#' dt <- data.table(id = rep(1:N, each = J), alt = rep(1:J, N))
#' dt[, `:=`(x1 = rnorm(.N), x2 = rnorm(.N))]
#' dt[, choice := 0L]
#' dt[, choice := sample(c(1L, rep(0L, J - 1))), by = id]
#' input <- prepare_mnl_data(dt, "id", "alt", "choice", c("x1", "x2"))
#' str(input$X)
#' input$alt_mapping
#' @export
prepare_mnl_data <- function(
    data,
    id_col,
    alt_col,
    choice_col,
    covariate_cols,
    weights = NULL,
    outside_opt_label = NULL,
    include_outside_option = FALSE,
    weights_col = NULL,
    cluster_col = NULL
) {
  ## Preliminary housekeeping --------------------------------------------------
  # Capture any choice-based-sampling provenance before column drops / coercion,
  # so it can be carried onto the returned object for the advanced pathway.
  cs_provenance <- attr(data, "choice_sampling")

  # Check if all relevant variables are available
  .need_covariates(covariate_cols)
  needed <- c(id_col, alt_col, choice_col, covariate_cols)
  if (!is.null(weights) && !is.null(weights_col)) {
    stop("Supply only one of `weights` or `weights_col`.")
  }
  if (!is.null(weights_col)) needed <- c(needed, weights_col)
  if (!is.null(cluster_col)) needed <- c(needed, cluster_col)
  # Names first: they need no data, and reading the data can stop for a
  # missing bit64.
  .check_col_names(needed, alt_col)
  # The covariates are read in place from `src` (the caller's data, never
  # modified, when possible); only the index columns are copied into `dt`,
  # and X is gathered by source row at the end.
  prep_src <- .prep_source(data, needed)
  src <- prep_src$src
  if (!all(needed %in% names(src)))
    stop("Missing columns: ",
         paste(setdiff(needed, names(src)), collapse = ", "))
  dt <- .copy_cols(src, c(id_col, alt_col, choice_col, weights_col,
                          cluster_col))
  dt[, .choicer_row := seq_len(.N)]
  .int64_cols_to_double(dt, weights_col)

  ## Remove outside-option rows when modelling it implicitly ------------------
  ## (row filters are computed outside dt[...], where a column named like a
  ## local variable would mask it)
  if (include_outside_option && !is.null(outside_opt_label)) {
    keep <- dt[[alt_col]] != outside_opt_label
    dt <- dt[keep]
    if (nrow(dt) == 0) {
      stop("No inside alternatives remain after removing outside option rows.")
    }
  }

  ## Drop ids with missing observations ----------------------------------------
  has_na <- .rows_with_na(src, prep_src$scan)
  ids_to_drop <- unique(dt[[id_col]][has_na[dt$.choicer_row]])
  if (length(ids_to_drop) > 0) {
    keep <- !(dt[[id_col]] %in% ids_to_drop)
    dt <- dt[keep]
    warning("Removed ", length(ids_to_drop),
            " choice situations containing missing values.")
  }
  if (nrow(dt) == 0) {
    stop("All choice situations removed due to missing values.")
  }

  ## Sanity checks -------------------------------------------------------------

  ## Covariates must be numeric
  if (!all(vapply(match(covariate_cols, names(src)),
                  function(j) is.numeric(.subset2(src, j)), NA)))
    stop("All covariates must be numeric.")

  ## Drop ids with non-finite covariate values (Inf, -Inf) too, which would
  ## otherwise stop the collinearity check's qr() or the final checks with an
  ## error that does not name the column
  not_finite <- .rows_not_finite(src, unique(match(covariate_cols, names(src))),
                                 dt$.choicer_row)
  ids_not_finite <- unique(dt[[id_col]][not_finite$rows])
  if (length(ids_not_finite) > 0) {
    keep <- !(dt[[id_col]] %in% ids_not_finite)
    dt <- dt[keep]
    .warn_not_finite(length(ids_not_finite), not_finite$cols)
  }
  rm(not_finite)
  if (nrow(dt) == 0) {
    stop("All choice situations removed due to non-finite covariate values.")
  }

  ## choice column must be 0/1 and exactly one '1' per choice situation
  if (!.is_zero_one(dt[[choice_col]]))
    stop("`", choice_col, "` must contain only 0 and 1.")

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
  data.table::setorderv(dt, c(id_col, ".choicer_alt_int"))

  ## index of each row within its choice set (computed outside dt[...], where
  ## a column named id_col would take the local's place)
  .choicer_idx <- data.table::rowidv(dt, cols = id_col)
  dt[, .choicer_idx_in_group := .choicer_idx]
  rm(.choicer_idx)

  ## Build objects -------------------------------------------------------------
  ## design matrix
  X <- .gather_matrix(src, covariate_cols, dt$.choicer_row)     # sum(M) x K
  # A repeated covariate stops here, where it always did.
  if (anyDuplicated(covariate_cols)) {
    stop("`covariate_cols` names a column more than once: ",
         paste(unique(covariate_cols[duplicated(covariate_cols)]),
               collapse = ", "), ".")
  }
  dt[, .choicer_row := NULL]
  .check_index_covariates(covariate_cols, c(id_col, alt_col, choice_col,
                                            weights_col, cluster_col))

  ## alternative ids used for delta coefficients
  alt_idx <- as.integer(dt$.choicer_alt_int)                    # length == sum(M)

  ## M[i] - # alternatives per choice situation
  M <- .n_rows_by(dt, id_col)                                   # length N

  ## Covariates that vary within no choice situation, then collinear ones -----
  ## A covariate with one value on all of a situation's alternatives, in every
  ## situation, moves every alternative's utility alike. Without an outside
  ## option it cancels from the choice probabilities, the nested logit's too
  ## (whatever the nests), so its coefficient is not identified; the
  ## information is singular in exact arithmetic, and what a fit reports then
  ## turns on rounding (every standard error NA, or the coefficient's of any
  ## size, even one that looks precise). Such columns are dropped with
  ## a warning; with an outside option they are kept, with a message
  ## (.check_within_variation()), as in prepare_mxl_data(). The design is
  ## read in prepared order, a situation at a time, after the index columns'
  ## check (an index column entered as a covariate is that check's error).
  ## Without an outside option this comes before the collinearity check, so
  ## that such a column, of no use to the likelihood, cannot decide which
  ## column that check drops (the time a situation began, a time stamp,
  ## next to the times its alternatives were shown, seconds apart: at their
  ## scale the QR finds the two collinear); with one it comes after, so that
  ## its message names no column the QR drops. The collinearity check reads
  ## the columns' levels either way.
  dropped_vars <- character()
  if (!include_outside_option) {
    keep <- .check_within_variation(list(covariate_cols = X), M,
                                    FALSE)$covariate_cols
    if (!all(keep)) {
      dropped_vars <- colnames(X)[!keep]
      X <- X[, keep, drop = FALSE]
    }
    rm(keep)
  }
  X_res <- check_collinearity(X)
  X <- X_res$mat
  dropped_vars <- c(dropped_vars, X_res$dropped)
  rm(X_res)
  if (include_outside_option) {
    ## A column of zeros enters no utility. Next to other columns the QR
    ## drops it (and without an outside option the check above does), but the
    ## QR never drops a lone column: that one is dropped here, so that the
    ## preparation stops below. Kept, it got the message that it moves the
    ## inside alternatives against the outside option, and the fit reported
    ## every standard error NA. min() and max() read X in place.
    if (ncol(X) == 1L && isTRUE(min(X) == 0) && isTRUE(max(X) == 0)) {
      X <- X[, 0L, drop = FALSE]
    }
    .check_within_variation(list(covariate_cols = X), M, TRUE)
  }
  if (ncol(X) == 0L) {
    stop("No covariate remains: the preparation dropped every column of ",
         "`covariate_cols` (collinear columns, a lone column of zeros, and ",
         "without an outside option those that vary within no choice ",
         "situation), and this model needs a covariate.", call. = FALSE)
  }

  ## N - number of individuals / choice situations
  ids <- dt[[id_col]][!duplicated(dt[[id_col]])]  # vector of ids in *current* order
  N   <- length(ids)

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

  if (is.null(weights)) weights <- rep(1, length(M))
  weights <- .int64_to_double(weights, "`weights`")

  ## Weights must be finite and strictly positive. Validated here so every
  ## resolution path (weights=, weights_col=, and the uniform default) is
  ## covered.
  .check_weights(weights)

  ## Alternatives summary ------------------------------------------------------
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
    all(is.finite(X))
  )

  ## return output -------------------------------------------------------------
  out <- structure(
    list(
      X           = X,
      alt_idx     = alt_idx,
      choice_idx  = as.integer(choice_idx),
      M           = M,
      N           = N,
      weights     = weights,
      cluster     = cluster,
      situation_ids = ids,
      include_outside_option = include_outside_option,
      alt_mapping = alt_mapping,
      dropped_cols = dropped_vars,
      data_spec = list(
        id_col = id_col,
        alt_col = alt_col,
        choice_col = choice_col,
        covariate_cols = covariate_cols,
        outside_opt_label = outside_opt_label
      )
    ),
    class = "choicer_data_mnl"
  )
  if (!is.null(cs_provenance)) {
    attr(out, "choice_sampling") <- cs_provenance
  }
  out
}
