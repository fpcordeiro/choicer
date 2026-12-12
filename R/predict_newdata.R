# Counterfactual prediction inputs
#
# Helpers that turn user-supplied `newdata` (a long-format data.frame or a
# pre-built "modified design matrix" list) into the kernel inputs used by the
# predict() methods. Stored coefficients and design matrices are natural-scale,
# so no scaling logic is needed here.

#' Validate prediction weights
#'
#' Returns a length-`N` numeric weight vector, defaulting to equal weights.
#'
#' @param weights Optional numeric vector (or NULL).
#' @param N Number of choice situations.
#' @returns Numeric vector of length `N`.
#' @noRd
.validate_pred_weights <- function(weights, N) {
  if (is.null(weights)) return(rep(1, N))
  weights <- .int64_to_double(weights, "'weights'")
  if (!is.numeric(weights) || length(weights) != N) {
    stop("'weights' must be a numeric vector with one entry per choice ",
         "situation (expected length ", N, ", got ", length(weights), ").")
  }
  if (any(!is.finite(weights))) {
    stop("'weights' must contain only finite values.")
  }
  as.numeric(weights)
}

#' Extract a numeric design matrix from a data.table
#'
#' Subsets `dt` to `cols` (in that order) and returns a double matrix, so the
#' column order always matches the fitted coefficient order.
#'
#' @param dt A data.table.
#' @param cols Character vector of column names.
#' @returns A numeric matrix with `length(cols)` columns.
#' @noRd
.newdata_matrix <- function(dt, cols) {
  if (length(cols) == 0) {
    return(matrix(numeric(0), nrow = nrow(dt), ncol = 0))
  }
  mat <- as.matrix(dt[, cols, with = FALSE])
  storage.mode(mat) <- "double"
  mat
}

#' Build prediction inputs from a newdata data.frame
#'
#' Converts long-format out-of-sample data into the kernel inputs
#' (`X`, `W`, `alt_idx`, `M`, `N`, `weights`) for counterfactual prediction.
#' Unlike `prepare_mnl_data()` / `prepare_nl_data()`, no choice column is
#' required, alternative codes come from the *fit-time* `alt_mapping` (so ASCs
#' stay aligned even when some alternatives are absent from `newdata`), and no
#' columns are dropped for collinearity. Per-id subsets of alternatives
#' (varying choice sets) are allowed.
#'
#' @param object A fitted `choicer_fit` object.
#' @param newdata A data.frame in the same long format used at fit time:
#'   one row per (id, alternative) pair with the fit-time id, alternative,
#'   and covariate columns. A choice column is not required.
#' @param weights Optional numeric vector with one weight per choice situation,
#'   in order of first appearance of each id in `newdata`. Defaults to 1.
#' @returns List with `X`, `W` (NULL unless MXL), `alt_idx` (1-based integer),
#'   `M` (alternatives per id), `N`, and `weights` (length `N`). Rows are
#'   ordered by id, then by fit-time alternative code (for a panel fit whose
#'   `person_col` is present in `newdata`, by decision maker first, as in the
#'   prepared estimation data); `weights` are realigned to that order.
#' @noRd
prepare_newdata <- function(object, newdata, weights = NULL) {
  spec <- object$data_spec
  if (is.null(spec) || is.null(spec$id_col) || is.null(spec$alt_col)) {
    stop("Cannot resolve newdata columns: the fitted object carries no ",
         "'data_spec' with id/alt column names. Use the list form of ",
         "'newdata' (X, alt_idx, M) instead.")
  }
  id_col <- spec$id_col
  alt_col <- spec$alt_col

  # Required covariates: X columns from the beta block of the coefficient
  # vector; W columns (MXL only) from the stored column-scale names.
  x_cols <- names(object$coefficients)[object$param_map$beta]
  w_cols <- if (identical(object$model, "mxl")) names(object$sW)

  dt <- data.table::as.data.table(newdata)

  # A panel fit orders its situations by decision maker, then id. Keep that
  # order when newdata carries the person column, so a round trip on the
  # estimation data reproduces the in-sample row order.
  person_col <- spec$person_col
  if (!is.null(person_col) && !person_col %in% names(dt)) {
    message("`newdata` has no '", person_col, "' column: rows are ordered by ",
            "id, not by decision maker first as in the fitted data. Include '",
            person_col, "' to reproduce the in-sample order.")
    person_col <- NULL
  }

  needed <- unique(c(id_col, alt_col, x_cols, w_cols, person_col))
  missing_cols <- setdiff(needed, names(dt))
  if (length(missing_cols) > 0) {
    stop("Missing columns in newdata: ",
         paste(missing_cols, collapse = ", "))
  }

  # Subset to used columns; this always copies, so the user's object is
  # never mutated by the reordering below.
  dt <- dt[, needed, with = FALSE]
  .load_bit64_for(dt)
  .int64_cols_to_double(dt, c(x_cols, w_cols))

  # Check the alternative column for NAs before the outside-option filter
  # below, which would otherwise silently drop NA rows.
  if (anyNA(dt[[alt_col]])) {
    stop("newdata contains missing values in column(s): ", alt_col)
  }

  # Remove outside-option rows when modelling the outside option implicitly
  # (mirrors prepare_mnl_data(); the outside option is handled in C++).
  # The rows are computed outside dt[...], where a covariate named `spec`
  # would mask the local; a lone symbol as `i` is evaluated in this frame.
  if (isTRUE(object$include_outside_option) &&
      !is.null(spec$outside_opt_label)) {
    inside <- dt[[alt_col]] != spec$outside_opt_label
    dt <- dt[inside]
    if (nrow(dt) == 0) {
      stop("No inside alternatives remain after removing outside option rows.")
    }
  }

  # No missing values allowed in any used column
  na_cols <- names(dt)[vapply(dt, anyNA, logical(1L))]
  if (length(na_cols) > 0) {
    stop("newdata contains missing values in column(s): ",
         paste(na_cols, collapse = ", "))
  }

  # Covariates must be numeric
  cov_cols <- unique(c(x_cols, w_cols))
  is_num <- vapply(dt[, cov_cols, with = FALSE], is.numeric, logical(1L))
  if (!all(is_num)) {
    stop("All covariates must be numeric. Non-numeric column(s): ",
         paste(cov_cols[!is_num], collapse = ", "))
  }

  # Map alternative labels through the fit-time mapping (authoritative for
  # ASC alignment); labels unseen at fit time are an error. An internal
  # column name avoids clobbering a covariate that happens to share it, and
  # set() adds codes computed here, not inside dt[...], where a covariate
  # named `am` or `pos` would mask the local. set() fills only a spare column
  # slot, which options(datatable.alloccol = 0) leaves none of.
  am <- object$alt_mapping
  pos <- match(dt[[alt_col]], am[[alt_col]])
  if (anyNA(pos)) {
    unseen <- unique(dt[[alt_col]][is.na(pos)])
    stop("newdata contains alternatives not seen at fit time: ",
         paste(unseen, collapse = ", "))
  }
  alt_int_col <- ".choicer_alt_int"
  if (alt_int_col %in% needed) {
    stop("newdata must not use the reserved column name '", alt_int_col, "'.")
  }
  data.table::setalloccol(dt, 1L)
  data.table::set(dt, j = alt_int_col, value = am$alt_int[pos])

  # No duplicate (id, alternative) pairs
  if (anyDuplicated(dt, by = c(id_col, alt_int_col)) > 0) {
    stop("newdata contains duplicated (", id_col, ", ", alt_col, ") pairs.")
  }

  # Each id must belong to one decision maker; otherwise the person sort
  # would split an id's rows and misalign the per-id counts M below.
  if (!is.null(person_col) &&
      any(.n_distinct_by(dt, person_col, id_col) != 1L)) {
    stop("newdata: each '", id_col, "' must belong to exactly one '",
         person_col, "' (ids identify choice situations uniquely, as at fit ",
         "time).")
  }

  # Order rows: ascending id, ascending alternative code within id
  # (same convention as the prepare_*_data() functions), by decision maker
  # first for a panel fit. Per-id weights are supplied in order of first
  # appearance, so realign them to the sorted ids.
  ids_appearance <- unique(dt[[id_col]])
  data.table::setorderv(dt, c(person_col, id_col, alt_int_col))
  ids_sorted <- unique(dt[[id_col]])

  X <- .newdata_matrix(dt, x_cols)
  W <- if (!is.null(w_cols)) .newdata_matrix(dt, w_cols)
  if (any(!is.finite(X)) || (!is.null(W) && any(!is.finite(W)))) {
    stop("newdata covariates must contain only finite values.")
  }
  alt_idx <- as.integer(dt[[alt_int_col]])
  # Counted on a private table of the ids: inside dt[...], `by = id_col`
  # would group by a covariate named `id_col`, and an id column named N
  # would shadow the count.
  M <- data.table::setDT(list(id = dt[[id_col]]))[, .N, by = "id"][[2L]]
  N <- length(M)

  w <- .validate_pred_weights(weights, N)
  if (!is.null(weights)) {
    w <- w[match(ids_sorted, ids_appearance)]
  }

  list(
    X = X,
    W = W,
    alt_idx = alt_idx,
    M = M,
    N = N,
    weights = w
  )
}

#' Validate a pre-built newdata list ("modified design matrix" path)
#'
#' Advanced pathway for policy simulation: the caller supplies kernel inputs
#' directly as `list(X, alt_idx, M, [W], [weights])` (e.g., `object$data` with
#' a perturbed `X`). Dimensions and column names are validated against the
#' fitted model; `alt_idx` must use the fit-time integer codes from
#' `object$alt_mapping`.
#'
#' @param object A fitted `choicer_fit` object.
#' @param newdata List with `X`, `alt_idx`, `M`, plus `W` for MXL and an
#'   optional `weights` element.
#' @param weights Optional numeric vector of length `length(M)`; takes
#'   precedence over `newdata$weights`.
#' @returns List with the same shape as `prepare_newdata()`.
#' @noRd
validate_newdata_list <- function(object, newdata, weights = NULL) {
  missing_fields <- setdiff(c("X", "alt_idx", "M"), names(newdata))
  if (length(missing_fields) > 0) {
    stop("newdata list is missing element(s): ",
         paste(missing_fields, collapse = ", "))
  }

  x_cols <- names(object$coefficients)[object$param_map$beta]
  X <- .int64_to_double(newdata$X, "newdata$X")
  if (!is.matrix(X) || !is.numeric(X)) {
    stop("newdata$X must be a numeric matrix.")
  }
  if (ncol(X) != length(x_cols)) {
    stop("newdata$X has ", ncol(X), " column(s); the fitted model expects ",
         length(x_cols), " (", paste(x_cols, collapse = ", "), ").")
  }
  if (!is.null(colnames(X)) && !identical(colnames(X), x_cols)) {
    stop("newdata$X column names must match the fitted covariates: ",
         paste(x_cols, collapse = ", "))
  }
  if (any(!is.finite(X))) {
    stop("newdata$X must contain only finite values.")
  }
  storage.mode(X) <- "double"

  M <- newdata$M
  if (!is.numeric(M) || anyNA(M) || any(M < 1) || any(M != round(M))) {
    stop("newdata$M must contain positive integers ",
         "(alternatives per choice situation).")
  }
  M <- as.integer(M)
  if (sum(M) != nrow(X)) {
    stop("sum(newdata$M) must equal nrow(newdata$X) (got ",
         sum(M), " vs ", nrow(X), ").")
  }
  N <- length(M)

  alt_idx <- newdata$alt_idx
  J <- max(object$alt_mapping$alt_int)
  if (!is.numeric(alt_idx) || length(alt_idx) != nrow(X)) {
    stop("newdata$alt_idx must have one entry per row of newdata$X.")
  }
  alt_idx <- as.integer(alt_idx)
  if (anyNA(alt_idx) || any(alt_idx < 1L) || any(alt_idx > J)) {
    stop("newdata$alt_idx must contain integers in 1..", J,
         " (fit-time alternative codes; see object$alt_mapping).")
  }
  if (anyDuplicated(cbind(rep(seq_len(N), M), alt_idx)) > 0) {
    stop("newdata$alt_idx must not repeat an alternative code within a ",
         "choice situation.")
  }

  W <- NULL
  if (identical(object$model, "mxl")) {
    w_cols <- names(object$sW)
    W <- .int64_to_double(newdata$W, "newdata$W")
    if (is.null(W)) {
      stop("newdata list must include 'W' (random-coefficient design matrix) ",
           "for mixed logit prediction.")
    }
    if (!is.matrix(W) || !is.numeric(W)) {
      stop("newdata$W must be a numeric matrix.")
    }
    if (ncol(W) != length(w_cols)) {
      stop("newdata$W has ", ncol(W), " column(s); the fitted model expects ",
           length(w_cols), " (", paste(w_cols, collapse = ", "), ").")
    }
    if (!is.null(colnames(W)) && !identical(colnames(W), w_cols)) {
      stop("newdata$W column names must match the fitted random-coefficient ",
           "variables: ", paste(w_cols, collapse = ", "))
    }
    if (nrow(W) != nrow(X)) {
      stop("newdata$W must have the same number of rows as newdata$X.")
    }
    if (any(!is.finite(W))) {
      stop("newdata$W must contain only finite values.")
    }
    storage.mode(W) <- "double"
  }

  list(
    X = X,
    W = W,
    alt_idx = alt_idx,
    M = M,
    N = N,
    weights = .validate_pred_weights(weights %||% newdata$weights, N)
  )
}

#' Predicted shares, one per alternative of the fit
#'
#' The share kernels number the inside alternatives up to the largest code
#' in their data (the mixed logit's with constants, up to the constants'
#' count), so data that lack the last-coded alternatives, as in an exit
#' counterfactual, gave fewer shares than the fit has alternatives, and a
#' comparison with the baseline's shares by position was misaligned. Zero
#' shares are appended up to one per row of `alt_mapping`, whose order the
#' kernels follow (the outside option's first when there is one). Prediction
#' data cannot hold codes beyond the fit's (both `newdata` paths check them),
#' so nothing is cut.
#'
#' @param shares The share kernel's one-column matrix.
#' @param object The fitted `choicer_fit` object.
#' @returns `shares`, with zero rows appended up to `nrow(object$alt_mapping)`.
#' @noRd
.pad_shares <- function(shares, object) {
  n_absent <- NROW(object$alt_mapping) - NROW(shares)
  if (n_absent <= 0L) return(shares)
  matrix(c(shares, numeric(n_absent)), ncol = 1L)
}

#' Dispatch newdata to the data.frame or list pathway
#'
#' @param object A fitted `choicer_fit` object.
#' @param newdata A data.frame (long format) or list (`X`, `alt_idx`, `M`, ...).
#' @param weights Optional numeric vector of prediction weights.
#' @param aliases Whether to warn where the data break the dependences that
#'   the fit pinned (`.warn_newdata_aliases()`); the welfare functions warn
#'   from their own pass over the data (`.warn_welfare_levels()`).
#' @returns List with `X`, `W`, `alt_idx`, `M`, `N`, `weights`.
#' @noRd
resolve_predict_newdata <- function(object, newdata, weights = NULL, aliases = TRUE) {
  d <- if (is.data.frame(newdata)) {
    prepare_newdata(object, newdata, weights = weights)
  } else if (is.list(newdata)) {
    validate_newdata_list(object, newdata, weights = weights)
  } else {
    stop("'newdata' must be a data.frame in long format or a list with ",
         "X, alt_idx, and M.")
  }
  if (aliases) .warn_newdata_aliases(object, d)
  d
}
