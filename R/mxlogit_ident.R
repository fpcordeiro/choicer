# --- The mixed logit's identification, from its design and its arguments -------
#
# What a mixed logit estimates depends on the law of its utility differences
# within each likelihood unit (a choice situation, or a decision maker's
# situations with person_col): its location, linear in the fixed coefficients
# beta, the constants delta and the random coefficients' means E c, and its
# spread, the covariance of c on the unit's own differences. With an outside
# option, whose utility is zero, the inside alternatives' levels are those
# differences. Every design summary here is formed by row chunks cut at
# situation boundaries, with the columns scaled by powers of two so that
# |x| <= 1 (exact, and differencing cannot overflow), and no per-row index.
# Within a situation, each row is taken less the situation's first row: that
# spans what centering spans, and a column that takes one value in the
# situation gives exact zeros there, where centering leaves rounding that a
# unit's relative rank would count as variation.

#' Powers of two at or above magnitudes
#'
#' @param x Nonnegative numbers.
#' @returns `2^e` with `x <= 2^e` (`e` at most 1023, so that the result is
#'   finite: a value above 2^1023 is then scaled to at most 2), 0 where `x` is
#'   0.
#' @noRd
.pow2_ceiling <- function(x) {
  out <- 2^pmin(ceiling(log2(x)), 1023)
  out[!(x > 0)] <- 0
  out
}

#' The rows per chunk of a pass over a design
#'
#' About 2^20 elements a chunk, as `.qr_rank_pivot()` takes them.
#' @param p The chunk's columns.
#' @returns A whole number of rows (situations or units are added whole).
#' @noRd
.chunk_rows <- function(p) max(p, floor(2^20 / max(p, 1)))

#' Paced minor collections for a loop over row chunks
#'
#' A chunk's temporaries (about ten chunk-sized matrices) are garbage once it
#' is done, and R frees them only when its collection trigger fires, whose
#' slack grows with the heap: at 2e7 rows of 50 alternatives the check's
#' garbage raised the fit's peak by 0.4 GB. From `from` rows on, the returned
#' function, called after each chunk, makes a minor collection when the work
#' since the last one took `ratio` times the fastest one so far (1 ms before
#' the first). A loop drops its references to the chunk's matrices before
#' calling it: a matrix a collection finds referenced survives it into an
#' older generation, which minor collections do not reach, so the garbage
#' would grow again by a chunk or two each time. A collection's fixed cost (it
#' sweeps R's string cache: 1 ms in a session of few strings, 0.35 s with
#' 10^7 distinct strings resident) is then about 1/`ratio` of the loop's time
#' at most, beyond the first; the freeing it also does is paid whenever the
#' garbage is collected. (`.column_scales()` collects after every column
#' instead: a one-shot loop of few columns.)
#' @param rows The design's rows.
#' @param from Rows from which to collect.
#' @param ratio The least ratio of work to a collection's fixed cost.
#' @returns A function of no arguments.
#' @noRd
.gc_pacer <- function(rows, from = 2^22, ratio = 20) {
  if (rows < from) return(function() invisible(NULL))
  t_last <- proc.time()[[3L]]
  fixed <- NA_real_
  function() {
    t <- proc.time()[[3L]]
    if (t - t_last >= ratio * (if (is.na(fixed)) 1e-3 else fixed)) {
      gc(verbose = FALSE, full = FALSE)
      t_last <<- proc.time()[[3L]]
      fixed <<- min(fixed, t_last - t, na.rm = TRUE)
    }
    invisible(NULL)
  }
}

#' The largest magnitude of each column, by row chunks
#'
#' @param mat A numeric matrix.
#' @returns One number per column.
#' @noRd
.col_absmax <- function(mat) {
  n <- nrow(mat)
  p <- ncol(mat)
  out <- numeric(p)
  if (!n || !p) return(out)
  rows <- .chunk_rows(p)
  collect <- .gc_pacer(n)
  for (s in seq(1, n, by = rows)) {
    out <- pmax(out, apply(abs(mat[s:min(n, s + rows - 1), , drop = FALSE]), 2L, max))
    collect()
  }
  out
}

#' The levels QR's keep decisions on columns centered on their means
#'
#' `remove_nullspace_cols()`'s rule (LINPACK's limited pivoting at `tol`) on
#' the columns centered on their sample means, after scaling each by a power
#' of two (exact, so the decisions do not change, and the centering cannot
#' overflow). A design of a million elements or more is factored by row
#' chunks: each chunk's centered R factor is merged with the running one and
#' the pooled scatter's mean correction, sqrt(n_A n_B / (n_A + n_B)) (m_A -
#' m_B), so that the final R carries the centered columns' Gram matrix, as
#' `.qr_rank_pivot()` carries the levels'.
#'
#' @param mat A numeric matrix of two or more columns.
#' @param tol Tolerance for rank determination, as in `qr()`.
#' @returns Logical, `TRUE` for the columns kept.
#' @noRd
.centered_keep <- function(mat, tol = 1e-7) {
  n <- nrow(mat)
  p <- ncol(mat)
  s <- .pow2_ceiling(.col_absmax(mat))
  s[s == 0] <- 1
  q <- if (as.numeric(n) * p < 1e6) {
    z <- mat / rep(s, each = n)
    qr(z - rep(colMeans(z), each = n), tol = tol)
  } else {
    rows <- .chunk_rows(p)
    R <- NULL
    n_a <- 0
    m_a <- numeric(p)
    collect <- .gc_pacer(n)
    for (r0 in seq(1, n, by = rows)) {
      z <- mat[r0:min(n, r0 + rows - 1), , drop = FALSE]
      n_b <- nrow(z)
      z <- z / rep(s, each = n_b)
      m_b <- colMeans(z)
      z <- z - rep(m_b, each = n_b)
      extra <- if (n_a > 0) sqrt(n_a * n_b / (n_a + n_b)) * (m_a - m_b)
      qz <- qr(rbind(R, z, extra), LAPACK = TRUE)
      R <- qr.R(qz)[, order(qz$pivot), drop = FALSE]
      m_a <- (n_a * m_a + n_b * m_b) / (n_a + n_b)
      n_a <- n_a + n_b
      rm(z, qz)
      collect()
    }
    qr(R, tol = tol)
  }
  keep <- rep(TRUE, p)
  if (q$rank < p) keep[q$pivot[(q$rank + 1L):p]] <- FALSE
  keep
}

#' The preparation's collinearity check, with its keep-backs
#'
#' The levels QR of `check_collinearity()` (`remove_nullspace_cols()`),
#' then rule (a): without an outside option, a common origin cancels from
#' every utility difference, so a column the levels QR dropped is kept back
#' when the QR on the columns centered on their sample means keeps it (time
#' stamps that differ by seconds look collinear at their levels). It never
#' drops a column the levels QR keeps: a dependence within choice situations
#' alone is decided when the model is fitted, which knows `rc_dist` and the
#' bounds. With an outside option the levels decide.
#'
#' @param mat The design matrix.
#' @param outside Whether the model has an outside option.
#' @returns List: `kept` (positions the levels QR keeps, in order), `back`
#'   (positions it drops that rule (a) keeps back) and `gone` (the others it
#'   drops).
#' @noRd
.collinear_keep <- function(mat, outside) {
  p <- if (is.null(mat)) 0L else ncol(mat)
  if (p <= 1L) {
    return(list(kept = seq_len(p), back = integer(), gone = integer()))
  }
  q <- if (as.numeric(nrow(mat)) * p < 1e6) {
    qr(mat, tol = 1e-7)
  } else {
    .qr_rank_pivot(mat, 1e-7)
  }
  if (q$rank == p) {
    return(list(kept = seq_len(p), back = integer(), gone = integer()))
  }
  bad <- q$pivot[(q$rank + 1L):p]
  kept <- setdiff(seq_len(p), bad)
  bad <- sort(bad)
  back <- integer()
  if (!outside) back <- bad[.centered_keep(mat)[bad]]
  list(kept = kept, back = back, gone = setdiff(bad, back))
}

#' The columns a preparation keeps, in their order
#'
#' `X`'s in their own order, so that the fit's parameters follow
#' `covariate_cols`; `W`'s kept-back columns after the others (`at_end`), so
#' that the other random coefficients keep their dimensions of the Halton
#' sequence. The matrix itself where nothing changes, and otherwise subset as
#' `remove_nullspace_cols()` subsets it.
#'
#' @param mat The design matrix.
#' @param res `.collinear_keep()`'s list.
#' @param at_end Whether the kept-back columns go after the others.
#' @returns The matrix.
#' @noRd
.keep_columns <- function(mat, res, at_end = FALSE) {
  cols <- c(res$kept, res$back)
  if (!at_end) cols <- sort(cols)
  if (identical(as.integer(cols), seq_len(ncol(mat)))) return(mat)
  mat[, cols, drop = FALSE]
}

#' The within summary of a design: its R factor, by row chunks
#'
#' The R factor of the columns `[X A W]` (`A` the indicators of the
#' alternatives in `asc_codes`, one column each, never formed beyond a chunk),
#' each scaled by a power of two at or above its largest magnitude, then
#' taken less its choice situation's first row (not with an outside option,
#' where the inside rows' levels are the utility differences): the rows span
#' the centered rows' space, and a column that takes one value in a situation
#' is exactly zero there. Chunks are cut at situation boundaries. A chunk that
#' raises a column's scale rescales the running R's column by the ratio, a
#' power of two (exact). The R factor carries the Gram matrix of the scaled,
#' differenced columns; their norms are its columns' (`cn`), and divided by
#' them the columns have unit norm.
#'
#' @param X,W The design matrices (`W` may have no columns).
#' @param alt_idx,M The preparation's alternative codes and situation sizes.
#' @param outside Whether the model has an outside option.
#' @param asc_codes The alternatives' codes of the constants' columns.
#' @param n_alt The number of inside alternatives (codes 1 to `n_alt`).
#' @param rows Target rows per chunk.
#' @returns List: `R` (the R factor with unit-norm columns), `s1` (each
#'   column's power of two), `cn` (its norm after scaling and differencing, 1
#'   where 0), `zero` (`TRUE` where that norm is 0), `allzero` (`TRUE` for a
#'   column of zeros), `scale` (`s1 * cn`: a
#'   natural coefficient times it is the unit-norm column's coefficient) and
#'   `cols` (the blocks' positions: `x`, `a`, `w`).
#' @noRd
.mxl_within_summary <- function(X, W, alt_idx, M, outside, asc_codes = integer(),
                                n_alt = max(c(0L, asc_codes)), rows = NULL) {
  K_x <- ncol(X)
  K_w <- ncol(W)
  n_a <- length(asc_codes)
  p <- K_x + n_a + K_w
  col_of <- integer(max(c(n_alt, asc_codes, 0L)))
  col_of[asc_codes] <- seq_len(n_a)
  if (is.null(rows)) rows <- .chunk_rows(p)
  N <- length(M)
  mean_m <- if (N) sum(as.numeric(M)) / N else 1
  per <- max(1L, floor(rows / max(mean_m, 1)))
  s <- numeric(p)
  R <- NULL
  r_end <- 0
  collect <- .gc_pacer(nrow(X))
  for (g0 in seq(1, N, by = per)) {
    if (!N) break
    g1 <- min(N, g0 + per - 1)
    Mc <- M[g0:g1]
    nr <- sum(Mc)
    r <- (r_end + 1):(r_end + nr)
    r_end <- r_end + nr
    A <- matrix(0, nr, n_a)
    if (n_a) {
      k <- col_of[alt_idx[r]]
      hit <- which(k > 0L)
      A[cbind(hit, k[hit])] <- 1
    }
    Z <- cbind(X[r, , drop = FALSE], A, W[r, , drop = FALSE])
    rm(A)
    s_new <- pmax(s, .pow2_ceiling(apply(abs(Z), 2L, max)))
    if (!is.null(R)) R <- R * rep(ifelse(s > 0, s / s_new, 1), each = nrow(R))
    s <- s_new
    d <- s
    d[d == 0] <- 1
    Z <- Z / rep(d, each = nr)
    if (!outside) Z <- Z - Z[rep.int(cumsum(Mc) - Mc + 1L, Mc), , drop = FALSE]
    q <- qr(rbind(R, Z), LAPACK = TRUE)
    R <- qr.R(q)[, order(q$pivot), drop = FALSE]
    rm(Z, q)
    collect()
  }
  if (is.null(R)) R <- matrix(0, 0L, p)
  allzero <- s == 0
  s[allzero] <- 1
  cn <- sqrt(colSums(R^2))
  zero <- !(cn > 0)
  cn[zero] <- 1
  list(R = R / rep(cn, each = nrow(R)), s1 = s, cn = cn, zero = zero,
       allzero = allzero, scale = s * cn,
       cols = list(x = seq_len(K_x), a = K_x + seq_len(n_a),
                   w = K_x + n_a + seq_len(K_w)))
}

#' An orthonormal basis of the row space of some of a summary's columns
#'
#' @param R The summary's R factor (unit-norm columns).
#' @param cols The columns.
#' @param tol Relative tolerance on the singular values.
#' @returns A `length(cols)`-row matrix.
#' @noRd
.mxl_rowspace <- function(R, cols, tol = 1e-7) {
  Rc <- R[, cols, drop = FALSE]
  if (!length(cols) || !nrow(Rc)) return(matrix(0, length(cols), 0L))
  sv <- svd(Rc, nu = 0L)
  if (!length(sv$d) || !(max(sv$d) > 0)) return(matrix(0, length(cols), 0L))
  sv$v[, sv$d > tol * max(sv$d), drop = FALSE]
}

#' The symmetric forms of a basis's columns
#'
#' @param Q A K-row matrix.
#' @returns The K^2-row matrix of vec(sym(q_i q_j')), i >= j.
#' @noRd
.mxl_forms <- function(Q) {
  K <- nrow(Q)
  r <- ncol(Q)
  pi_ <- rep(seq_len(r), seq_len(r))
  pj_ <- sequence(seq_len(r))
  a_ <- rep(seq_len(K), times = K)
  b_ <- rep(seq_len(K), each = K)
  (Q[a_, pi_, drop = FALSE] * Q[b_, pj_, drop = FALSE] +
     Q[a_, pj_, drop = FALSE] * Q[b_, pi_, drop = FALSE]) / 2
}

#' An orthonormal basis of the forms a row space allows
#'
#' Every unit's within row space lies in the pooled one, so its forms lie in
#' this span: no walk can find more.
#' @param Q An orthonormal basis of the pooled within row space.
#' @returns A K^2-row matrix with orthonormal columns.
#' @noRd
.mxl_forms_ceiling <- function(Q) {
  if (!ncol(Q)) return(matrix(0, nrow(Q)^2, 0L))
  qr.Q(qr(.mxl_forms(Q)))
}

#' The spread forms that the likelihood units reveal
#'
#' A unit's likelihood depends on the random coefficients' covariance only
#' through a' Cov(c) b for a and b in the row space of its own within design
#' of `W` (the scaled, differenced and normalized rows of
#' `.mxl_within_summary()`; with a panel, all of a decision maker's
#' situations). The revealed space is the span over units of those forms,
#' sym(a b'): units are walked in order, by chunks cut at unit boundaries, and
#' each one's forms (from an SVD of its rows, rank at `tol` of its largest
#' singular value) that the running basis does not already span (by more
#' than 1e-9, after two projections) are appended to it. The differencing
#' makes a unit whose columns each take one value in each of its situations
#' exactly zero, so that its rank is 0, not the rank of its rounding. A unit
#' whose design is one row (one row with an outside option, one situation of
#' two rows without one, its second row less its first) has the one form
#' q q', q that row normalized: runs of
#' such units are tested together, with the same projections and threshold,
#' and the first that adds a form is added as the others are. The walk stops
#' at `target` forms (r(r + 1)/2 for W's within rank r: no unit can add
#' more), or when `done()` says that no later unit can change what the
#' caller needs.
#'
#' @param W The random coefficients' design.
#' @param M,Ti Situation sizes, and situations per decision maker (NULL: a
#'   unit is a situation).
#' @param outside Whether the model has an outside option.
#' @param s1,cn W's columns' powers of two and norms from the summary.
#' @param target The forms at which no unit can add more.
#' @param done NULL, or a function of the basis, `TRUE` to stop.
#' @param tol Relative tolerance of a unit's rank.
#' @returns The basis, a `K_w^2`-row matrix of vec coordinates, with
#'   attributes `units_read` and `units`.
#' @noRd
.mxl_unit_forms <- function(W, M, Ti, outside, s1, cn, target, done = NULL,
                            tol = 1e-7) {
  K <- ncol(W)
  a_ <- rep(seq_len(K), times = K)
  b_ <- rep(seq_len(K), each = K)
  Bf <- matrix(0, K * K, 0L)
  N <- length(M)
  n_units <- if (is.null(Ti)) N else length(Ti)
  # project twice off the basis; append the QR's columns above 1e-9
  add <- function(F) {
    for (pass in 1:2) if (ncol(Bf)) F <- F - Bf %*% crossprod(Bf, F)
    q <- qr(F, LAPACK = TRUE)
    m <- sum(abs(diag(qr.R(q))) > 1e-9)
    if (!m) return(NULL)
    Qn <- qr.Q(q)[, seq_len(m), drop = FALSE]
    if (ncol(Bf)) Qn <- qr.Q(qr(Qn - Bf %*% crossprod(Bf, Qn)))
    Bf <<- cbind(Bf, Qn)
    Qn
  }
  finished <- function() ncol(Bf) >= target || (!is.null(done) && done(Bf))
  per <- max(1L, floor(.chunk_rows(K) / max(sum(as.numeric(M)) / max(N, 1), 1)))
  if (!is.null(Ti)) per <- max(1L, floor(per / max(N / max(n_units, 1), 1)))
  block <- max(1L, floor(2^20 / max(K * K, 1)))
  s1d <- s1
  s1d[s1d == 0] <- 1
  used <- 0L
  r_end <- 0
  s_end <- 0L
  stop_walk <- target == 0
  u0 <- 1L
  collect <- .gc_pacer(nrow(W))
  while (!stop_walk && u0 <= n_units) {
    u1 <- min(n_units, u0 + per - 1L)
    if (is.null(Ti)) {
      g0 <- u0
      g1 <- u1
      per_unit <- NULL
    } else {
      Tc <- Ti[u0:u1]
      g0 <- s_end + 1L
      g1 <- s_end + sum(Tc)
      per_unit <- Tc
    }
    s_end <- g1
    Mc <- M[g0:g1]
    nr <- sum(Mc)
    Wc <- W[(r_end + 1):(r_end + nr), , drop = FALSE]
    r_end <- r_end + nr
    Wc <- Wc / rep(s1d, each = nr)
    if (!outside) Wc <- Wc - Wc[rep.int(cumsum(Mc) - Mc + 1L, Mc), , drop = FALSE]
    Wc <- Wc / rep(cn, each = nr)
    unit_rows <- if (is.null(per_unit)) Mc else
      as.vector(rowsum(Mc, rep.int(seq_along(per_unit), per_unit), reorder = FALSE))
    ends <- cumsum(unit_rows)
    starts <- ends - unit_rows + 1L
    single <- if (outside) unit_rows == 1L else
      unit_rows == 2L & (if (is.null(per_unit)) TRUE else per_unit == 1L)
    n_c <- length(unit_rows)
    i <- 1L
    while (i <= n_c) {
      if (!single[i]) {
        used <- u0 - 1L + i
        sv <- svd(Wc[starts[i]:ends[i], , drop = FALSE], nu = 0L, nv = K)
        if (length(sv$d) && max(sv$d) > 0) {
          r <- sum(sv$d > tol * max(sv$d))
          if (!is.null(add(.mxl_forms(sv$v[, seq_len(r), drop = FALSE]))) && finished()) {
            stop_walk <- TRUE
            break
          }
        }
        i <- i + 1L
        next
      }
      j <- i
      while (j < n_c && j - i + 1L < block && single[j + 1L]) j <- j + 1L
      used <- u0 - 1L + j
      # each unit's one row: its last (the first is zero without an outside
      # option, and the only one with)
      X1 <- Wc[ends[i:j], , drop = FALSE]
      nrm <- sqrt(rowSums(X1^2))
      live <- which(nrm > 0)
      if (length(live)) {
        X1 <- X1[live, , drop = FALSE] / nrm[live]
        Fraw <- t(X1[, a_, drop = FALSE] * X1[, b_, drop = FALSE])
        Fp <- Fraw
        for (pass in 1:2) if (ncol(Bf)) Fp <- Fp - Bf %*% crossprod(Bf, Fp)
        k0 <- 0L
        repeat {
          res <- sqrt(colSums(Fp^2))
          k <- which(res > 1e-9 & seq_along(res) > k0)[1L]
          if (is.na(k)) break
          k0 <- k
          Qn <- add(Fraw[, k, drop = FALSE])
          if (is.null(Qn)) next
          if (finished()) {
            used <- u0 - 1L + i - 1L + live[k]
            stop_walk <- TRUE
            break
          }
          for (pass in 1:2) Fp <- Fp - Qn %*% crossprod(Qn, Fp)
        }
        if (stop_walk) break
      }
      i <- j + 1L
    }
    u0 <- u1 + 1L
    Wc <- X1 <- Fraw <- Fp <- NULL
    collect()
  }
  attr(Bf, "units_read") <- used
  attr(Bf, "units") <- n_units
  Bf
}

#' Rule (b): do the units identify every diagonal spread?
#'
#' Under a diagonal factor, the levels QR's drops of `W` come back, all
#' together, when the units' spread forms over all of `W`'s columns identify
#' every diagonal spread. Where they do not, the drops stay; they restrict the
#' model when the forms identify more of the columns' diagonal spreads than of
#' the kept columns' alone (a covariance of the kept columns' coefficients that
#' the dropped columns' spreads would carry, which the drop sets to 0). The
#' walk stops once both counts reach what the pooled within row space allows.
#'
#' @param W The random coefficients' design before the levels QR's drops.
#' @param M,Ti,outside As for `.mxl_unit_forms()`.
#' @param kept The columns kept.
#' @returns List: `identified` and `restricts`.
#' @noRd
.mxl_diag_spreads <- function(W, M, Ti, outside, kept) {
  K <- ncol(W)
  summ <- .mxl_within_summary(W[, 0L, drop = FALSE], W, integer(), M, outside)
  Qw <- .mxl_rowspace(summ$R, seq_len(K))
  r <- ncol(Qw)
  e_pos <- (seq_len(K) - 1L) * K + seq_len(K)
  rank_of <- function(B, cols) {
    if (!ncol(B) || !length(cols)) return(0L)
    qr(t(B[e_pos[cols], , drop = FALSE]))$rank
  }
  # the most any walk can reach: the forms of the pooled within row space
  B_max <- .mxl_forms_ceiling(Qw)
  ceil_all <- rank_of(B_max, seq_len(K))
  ceil_kept <- rank_of(B_max, kept)
  Bf <- .mxl_unit_forms(W, M, Ti, outside, summ$s1, summ$cn, r * (r + 1L) / 2L,
                        done = function(B) {
                          ra <- rank_of(B, seq_len(K))
                          ra == K || (ra >= ceil_all && rank_of(B, kept) >= ceil_kept)
                        })
  all_k <- rank_of(Bf, seq_len(K))
  list(identified = all_k == K, restricts = all_k > rank_of(Bf, kept))
}

# --- The check before the draws -----------------------------------------------

#' A deterministic generic point's coordinates
#'
#' Golden-ratio fractions through `qnorm()`, offset per block: values of
#' order one, never touching the user's random-number stream.
#' @noRd
.mxl_det <- function(n, off) {
  if (!n) return(numeric())
  stats::qnorm(((seq_len(n) + off) * 0.6180339887498949) %% 1 * 0.96 + 0.02)
}

#' The Cholesky factor from its parameters (log diagonal)
#' @noRd
.mxl_chol <- function(Lp, K_w, rcc) {
  L <- matrix(0, K_w, K_w)
  if (rcc) {
    L[cbind(rep(seq_len(K_w), seq_len(K_w)), sequence(seq_len(K_w)))] <- Lp
    diag(L) <- exp(diag(L))
  } else if (K_w) {
    diag(L) <- exp(Lp)
  }
  L
}

#' The two moments of the utility differences at the parameters
#'
#' Location: the within row space's coordinates of (beta, delta, E c) in the
#' summary's unit-norm columns (linear, so pooling the units is exact).
#' Spread: the revealed forms' coordinates of the covariance of c in the same
#' units (for a log-normal coefficient its own mean and covariance, so the two
#' moments are not its law).
#'
#' @param theta The parameters.
#' @param sp The specification (`.mxl_identification()`).
#' @param g The scales: `scaleZ`, `scaleW`, `asc`.
#' @returns List: `loc` (the coefficients on the unit-norm columns, which
#'   `BZ` projects on the within row space) and `spread` (vec of the
#'   covariance in the same units, which the revealed forms project).
#' @noRd
.mxl_moments <- function(theta, sp, g) {
  K_w <- sp$K_w
  mu <- if (sp$rc_mean) theta[sp$idx$mu] else rep(0, K_w)
  Sig <- tcrossprod(.mxl_chol(theta[sp$idx$L], K_w, sp$rcc))
  logn <- sp$rc_dist == 1L
  s2 <- diag(Sig)
  Ec <- ifelse(logn, (if (sp$rc_mean) exp(mu) else 0) + exp(s2 / 2), mu)
  V <- Sig
  if (any(logn)) {
    E <- exp(s2 / 2)
    both <- outer(logn, logn, "&")
    V[both] <- (tcrossprod(E) * (exp(Sig) - 1))[both]
    col_l <- outer(!logn, logn, "&")
    V[col_l] <- (Sig * rep(E, each = K_w))[col_l]
    row_l <- outer(logn, !logn, "&")
    V[row_l] <- (Sig * E)[row_l]
  }
  list(loc = c(theta[sp$idx$beta], if (g$asc) theta[sp$idx$asc], Ec) * g$scaleZ,
       spread = as.vector(V * tcrossprod(g$scaleW)))
}

#' A generic point and each parameter's step, in its own units
#'
#' Coefficients of order one on the summary's unit-norm columns; a normal
#' coefficient's Cholesky row in its column's units, a log-normal one's
#' unitless. Pinned parameters at their pins.
#' @noRd
.mxl_generic_point <- function(sp, sX, sA, sW) {
  th <- numeric(length(sp$names))
  logn <- sp$rc_dist == 1L
  th[sp$idx$beta] <- .mxl_det(sp$K_x, 0L) / sX
  th[sp$idx$asc] <- .mxl_det(sp$n_asc, 101L) / sA
  if (sp$rc_mean) {
    th[sp$idx$mu] <- ifelse(logn, -1 + 0.3 * .mxl_det(sp$K_w, 211L),
                            .mxl_det(sp$K_w, 211L) / sW)
  }
  rs <- ifelse(logn, 1, sW)
  step <- rep(1, length(th))
  step[sp$idx$beta] <- 1 / sX
  step[sp$idx$asc] <- 1 / sA
  if (sp$rc_mean) step[sp$idx$mu] <- ifelse(logn, 1, 1 / sW)
  k <- 0L
  off <- 307L
  for (i in seq_len(sp$K_w)) for (j in seq_len(i)) {
    if (!sp$rcc && i != j) next
    k <- k + 1L
    off <- off + 1L
    if (i == j) {
      th[sp$idx$L[k]] <- 0.3 * (.mxl_det(1L, off) / 2.5) - log(rs[i]) -
        if (logn[i]) 0.7 else 0
    } else {
      th[sp$idx$L[k]] <- 0.4 * .mxl_det(1L, off) / rs[i]
      step[sp$idx$L[k]] <- 1 / rs[i]
    }
  }
  th[sp$pinned] <- sp$pin[sp$pinned]
  list(theta = th, step = step)
}

#' The order in which parameters are pinned to remove flat directions
#'
#' A random coefficient's mean, then a fixed coefficient, then the Cholesky
#' factor, then the constants; later before earlier within each block.
#' @param param_map The fit's parameter map.
#' @returns Positions in theta.
#' @noRd
.mxl_pivot_priority <- function(param_map) {
  c(rev(param_map$mu), rev(param_map$beta), rev(param_map$sigma),
    rev(param_map$asc))
}

#' One normalization per flat direction
#'
#' Pivots, in `pri`'s order, such that the null basis restricted to them is
#' nonsingular: pinning them removes every flat direction. Each direction is
#' then the null basis's combination with 1 at its own pivot and 0 at the
#' others'; its support is where it is above 1e-6 of its largest entry.
#'
#' @param null The null basis (rows: the candidate parameters).
#' @param pri The rows in priority order.
#' @returns List of directions: `pivot` (a row), `support` (rows) and `v`
#'   (the combination).
#' @noRd
.mxl_flat_directions <- function(null, pri) {
  d <- ncol(null)
  if (!d) return(list())
  piv <- integer()
  for (i in pri) {
    cand <- c(piv, i)
    # an SVD rank: qr() calls an all-zero row rank one
    sv <- svd(null[cand, , drop = FALSE], nu = 0L, nv = 0L)$d
    if (sum(sv > 1e-8) == length(cand)) piv <- cand
    if (length(piv) == d) break
  }
  if (length(piv) < d) return(list())
  red <- null %*% solve(null[piv, , drop = FALSE])
  lapply(seq_len(d), function(k) {
    v <- red[, k]
    list(pivot = piv[k], support = which(abs(v) > 1e-6 * max(abs(v))), v = v)
  })
}

#' The fit's specification for the check
#' @noRd
.mxl_ident_spec <- function(d, rc_dist, rc_mean, use_asc, lower, upper,
                            param_names, param_map) {
  K_w <- ncol(d$W)
  pinned <- is.finite(lower) & lower == upper
  list(K_x = ncol(d$X), K_w = K_w, n_asc = length(param_map$asc),
       rcc = isTRUE(d$rc_correlation), rc_mean = rc_mean, use_asc = use_asc,
       rc_dist = as.integer(rc_dist[seq_len(K_w)]), names = param_names,
       x_names = colnames(d$X) %||% param_names[param_map$beta],
       w_names = colnames(d$W) %||% paste0("w", seq_len(K_w)),
       idx = list(beta = param_map$beta, mu = param_map$mu, L = param_map$sigma,
                  asc = param_map$asc),
       pinned = pinned, pin = ifelse(pinned, lower, NA_real_),
       lower = lower, upper = upper,
       outside = isTRUE(d$include_outside_option))
}

#' The order in which to pick pivots, given the bounds
#'
#' `.mxl_pivot_priority()`'s order, with the parameters whose bounds are
#' finite and contain 0 first and those whose bounds exclude 0 last: pinning
#' a flat direction's pivot at 0 leaves the maximum unchanged only when 0 is
#' within its bounds and the direction's other parameters are unbounded
#' (`.mxl_ident_respond()` checks that), so a bounded parameter is the one to
#' pin. Unbounded parameters (the default) keep their order.
#' @param cand Candidate positions, in `.mxl_pivot_priority()`'s order.
#' @param sp The specification.
#' @returns `cand`, reordered.
#' @noRd
.mxl_bounds_order <- function(cand, sp) {
  has0 <- sp$lower[cand] <= 0 & sp$upper[cand] >= 0
  unb <- !is.finite(sp$lower[cand]) & !is.finite(sp$upper[cand])
  c(cand[has0 & !unb], cand[has0 & unb], cand[!has0])
}

#' Whether each column takes one value per alternative
#'
#' One pass, by row chunks: each chunk records the value of an alternative
#' it meets first, then tests its rows against their alternatives' values.
#' Such a column is, within every choice situation (and in level, with an
#' outside option), a combination of the alternatives' indicators: the
#' constants absorb it. Only a chunk's rows of the columns are copied.
#'
#' @param mat A design matrix.
#' @param cols The columns to test.
#' @param alt_idx The rows' alternative codes (1 to `n_alt`).
#' @param n_alt The number of inside alternatives.
#' @param rows Rows per chunk (NULL: `.chunk_rows()`).
#' @returns Logical, one per column of `cols`.
#' @noRd
.one_value_per_alt <- function(mat, cols, alt_idx, n_alt, rows = NULL) {
  p <- length(cols)
  n <- nrow(mat)
  if (!p || !n) return(logical(p))
  q <- matrix(NA_real_, n_alt, p)
  seen <- logical(n_alt)
  one <- rep(TRUE, p)
  if (is.null(rows)) rows <- .chunk_rows(p)
  collect <- .gc_pacer(n)
  for (s in seq(1, n, by = rows)) {
    r <- s:min(n, s + rows - 1)
    a <- alt_idx[r]
    m <- mat[r, cols, drop = FALSE]
    new <- which(!seen[a] & !duplicated(a))
    if (length(new)) {
      q[a[new], ] <- m[new, , drop = FALSE]
      seen[a[new]] <- TRUE
    }
    one <- one & colSums(m != q[a, , drop = FALSE]) == 0
    if (!any(one)) break
    rm(m)
    collect()
  }
  unname(one)
}

#' Whether a mixed logit's free parameters have a flat direction
#'
#' Before the draws (`run_mxlogit()`): the Jacobian of the utility
#' differences' two moments (`.mxl_moments()`) in the free parameters (those
#' not pinned by `lower == upper`), at a deterministic generic point, by
#' central differences; its rank by an SVD of its unit-norm columns at
#' `1e-6`; one normalization per direction of its null space
#' (`.mxl_flat_directions()`). The walk over the units
#' (`.mxl_unit_forms()`) stops once that rank reaches the rank that the
#' forms of the pooled within row space would give, which no later unit can
#' exceed, so an identified model reads only the units that identify it. For
#' normal coefficients the two moments are each unit's law, so a flat
#' direction is exact flatness of the likelihood. A direction whose change of
#' Sigma has an entry on a pair of coefficients, one of them log-normal, that
#' some unit involves together is undetermined instead: that law is not its
#' two moments, and its shape can identify what they do not (the mean of the
#' shifted log-normal is a pure location shift). The pivots are picked in
#' `.mxl_pivot_priority()`'s order, a bounded parameter first
#' (`.mxl_bounds_order()`). Where a column's scale makes the moments at the
#' generic point overflow (beyond about 1e+-150), the check is skipped.
#' Above `max_asc` constants, the constants are left out of
#' the joint summary, and two structural tests stand in for them: the groups
#' of alternatives that share choice situations, directly or through others
#' (`blp_check_targets()`'s components), and the columns that take one value
#' per alternative.
#'
#' @param d The prepared `input_data`.
#' @param rc_dist,rc_mean,use_asc The fit's arguments (`rc_dist` resolved).
#' @param lower,upper The normalized bounds.
#' @param param_names,param_map The fit's names and map.
#' @param max_asc The most constants in the joint summary.
#' @param tol Relative tolerance on the design's singular values.
#' @returns List: `directions` (each with `pivot`, `support`, `block`
#'   (`"location"`, `"spread"` or `"location + spread"`), `shape` (rests on
#'   a log-normal coefficient's shape, as above), `zero` (a lone column of
#'   zeros, with an outside option) and, for a direction that moves the
#'   Cholesky factor, `dsigma`, Sigma's change in the units of
#'   `sigma_scale`), `sp`, `sigma_scale` (Sigma's rows' units: a natural
#'   change is `dsigma / tcrossprod(sigma_scale)`), `wcols_drop` (W's columns
#'   that depend on others within situations) and `structural` (directions
#'   from the tests above the cap); or, where the check is skipped, `skipped`
#'   (`TRUE`) and `extreme` (the columns whose scale is beyond 1e+-150).
#' @noRd
.mxl_identification <- function(d, rc_dist, rc_mean, use_asc, lower, upper,
                                 param_names, param_map, max_asc = 64L,
                                 tol = 1e-7) {
  sp <- .mxl_ident_spec(d, rc_dist, rc_mean, use_asc, lower, upper,
                        param_names, param_map)
  n_alt <- nrow(d$alt_mapping) - sp$outside
  joint_asc <- sp$n_asc > 0L && sp$n_asc <= max_asc
  # the kernels' constants: alternative k's is k's with an outside option,
  # k - 1's without (alternative 1 is the reference)
  asc_codes <- if (sp$outside) seq_len(sp$n_asc) else seq_len(sp$n_asc) + 1L
  summ <- .mxl_within_summary(d$X, d$W, d$alt_idx, d$M, sp$outside,
                              if (joint_asc) asc_codes, n_alt)
  wc <- summ$cols$w
  BZ <- .mxl_rowspace(summ$R, seq_len(ncol(summ$R)), tol)
  Qw <- .mxl_rowspace(summ$R, wc, tol)
  r_w <- ncol(Qw)
  g <- list(scaleZ = summ$scale, scaleW = summ$scale[wc], asc = joint_asc)
  gp <- .mxl_generic_point(sp, summ$scale[summ$cols$x],
                           if (joint_asc) summ$scale[summ$cols$a] else rep(1, sp$n_asc),
                           summ$scale[wc])
  free <- which(!sp$pinned)
  if (!joint_asc) free <- setdiff(free, sp$idx$asc)
  # the moments' derivatives along each free parameter's step, before the
  # projections: the Jacobian is BZ' dloc over BF' dspread for a basis BF
  m0 <- .mxl_moments(gp$theta, sp, g)
  dloc <- matrix(0, length(m0$loc), length(free))
  dspread <- matrix(0, length(m0$spread), length(free))
  for (c in seq_along(free)) {
    k <- free[c]
    h <- 1e-6 * gp$step[k]
    tp <- gp$theta
    tm <- gp$theta
    tp[k] <- tp[k] + h
    tm[k] <- tm[k] - h
    mp <- .mxl_moments(tp, sp, g)
    mm <- .mxl_moments(tm, sp, g)
    dloc[, c] <- (mp$loc - mm$loc) / (2 * h) * gp$step[k]
    dspread[, c] <- (mp$spread - mm$spread) / (2 * h) * gp$step[k]
  }
  # Beyond about 1e+-150, a column's scale makes the moments at the generic
  # point overflow: the check is skipped, with a message naming the columns
  # (.mxl_ident_respond())
  if (!all(is.finite(c(summ$scale, gp$theta, gp$step, dloc, dspread)))) {
    lsc <- abs(log10(summ$scale))
    zname <- c(sp$x_names, if (joint_asc) param_names[sp$idx$asc], sp$w_names)
    return(list(directions = list(), structural = list(), sp = sp,
                skipped = TRUE, extreme = zname[!is.finite(lsc) | lsc > 150]))
  }
  jacobian <- function(B) {
    Jac <- rbind(crossprod(BZ, dloc), crossprod(B, dspread))
    cn <- sqrt(colSums(Jac^2))
    cn <- ifelse(cn > 1e-10 * max(c(cn, 1)), cn, 1)
    list(Jn = Jac / rep(cn, each = nrow(Jac)), cn = cn)
  }
  jac_rank <- function(B) {
    Jn <- jacobian(B)$Jn
    if (!length(free) || !nrow(Jn)) return(0L)
    sv <- svd(Jn, nu = 0L, nv = 0L)$d
    if (max(sv) > 0) sum(sv > 1e-6 * max(sv)) else 0L
  }
  # the walk stops once the Jacobian's rank reaches what the forms of the
  # pooled within row space give: no later unit can shrink its null space
  r_max <- jac_rank(.mxl_forms_ceiling(Qw))
  BF <- .mxl_unit_forms(d$W, d$M, d$Ti, sp$outside, summ$s1[wc], summ$cn[wc],
                        r_w * (r_w + 1L) / 2L,
                        done = function(B) jac_rank(B) >= r_max, tol = tol)
  jb <- jacobian(BF)
  Jn <- jb$Jn
  cn <- jb$cn
  null <- if (!length(free)) {
    matrix(0, 0L, 0L)
  } else if (!nrow(Jn)) {
    diag(length(free))
  } else {
    sv <- svd(Jn, nu = 0L, nv = ncol(Jn))
    rank <- if (max(sv$d) > 0) sum(sv$d > 1e-6 * max(sv$d)) else 0L
    if (rank < length(free)) {
      sv$v[, seq.int(rank + 1L, length(free)), drop = FALSE]
    } else {
      matrix(0, length(free), 0L)
    }
  }
  pri <- match(.mxl_bounds_order(intersect(.mxl_pivot_priority(param_map), free), sp),
               free)
  dirs <- .mxl_flat_directions(null, pri)
  # A direction rests on a log-normal coefficient's shape only when Sigma's
  # change along it has an entry on a pair of coefficients, one of them
  # log-normal, that some unit's utility differences involve together (the
  # revealed forms' entries; with the pooled forms' too where the walk
  # stopped before the last unit, so that no such pair is missed). Elsewhere
  # the likelihood is flat whatever the law. Sigma's change is in comparable
  # units: a normal coefficient's rows in its unit-norm column's, a
  # log-normal one's unitless, as at the generic point.
  logn <- sp$rc_dist == 1L
  sig_scale <- ifelse(logn, 1, g$scaleW)
  lpair <- outer(logn, logn, "|")
  BT <- if (isTRUE(attr(BF, "units_read") < attr(BF, "units"))) {
    cbind(BF, .mxl_forms_ceiling(Qw))
  } else {
    BF
  }
  together <- matrix(rowSums(BT^2) > 1e-20, sp$K_w, sp$K_w)
  rm(BT)
  # a parameter's design column (NA for the Cholesky factor's off-diagonal),
  # and the columns' names
  zname <- c(sp$x_names, if (joint_asc) param_names[sp$idx$asc], sp$w_names)
  zcol <- rep(NA_integer_, length(param_names))
  zcol[sp$idx$beta] <- summ$cols$x
  if (joint_asc) zcol[sp$idx$asc] <- summ$cols$a
  if (sp$rc_mean) zcol[sp$idx$mu] <- wc
  diag_L <- .mxl_diag_idx(param_map, sp$K_w, sp$rcc)
  zcol[diag_L] <- wc
  dirs <- lapply(dirs, function(dr) {
    pos <- free[dr$support]
    in_L <- pos %in% sp$idx$L
    dr$pivot <- free[dr$pivot]
    dr$support <- pos
    dr$block <- if (all(in_L)) "spread" else if (any(in_L)) "location + spread" else "location"
    dr$shape <- FALSE
    # a lone column of zeros, with an outside option (without one, such a
    # column is constant within situations, and a location dependence)
    dr$zero <- sp$outside && length(pos) == 1L && !is.na(zcol[pos]) &&
      summ$allzero[zcol[pos]]
    if (dr$zero) dr$column <- zname[zcol[pos]]
    if (any(in_L)) {
      # the direction in the parameters' own units: Jn's column c is the
      # derivative along step_k, over cn_c
      v <- numeric(length(param_names))
      v[free] <- dr$v * gp$step[free] / cn
      h <- 1e-6
      Sp <- tcrossprod(.mxl_chol((gp$theta + h * v)[sp$idx$L], sp$K_w, sp$rcc))
      Sm <- tcrossprod(.mxl_chol((gp$theta - h * v)[sp$idx$L], sp$K_w, sp$rcc))
      # Sigma's change along it, in comparable units
      ds <- (Sp - Sm) / (2 * h) * tcrossprod(sig_scale)
      if (all(is.finite(ds))) {
        dr$dsigma <- ds
        dr$shape <- any(abs(ds) > 1e-6 * max(abs(ds)) & lpair & together)
      }
    }
    dr$v <- NULL
    dr
  })
  # W's columns that depend on the others within situations (LINPACK's
  # choice on the unit-norm columns: later columns first)
  wq <- if (nrow(summ$R)) qr(summ$R[, wc, drop = FALSE], tol = tol) else NULL
  wcols_drop <- if (!is.null(wq) && wq$rank < sp$K_w) {
    sort(wq$pivot[(wq$rank + 1L):sp$K_w])
  } else if (is.null(wq)) {
    seq_len(sp$K_w)
  } else {
    integer()
  }
  structural <- list()
  if (sp$n_asc > 0L && !joint_asc) {
    structural <- .mxl_ident_structural(d, sp, n_alt, asc_codes, setdiff(
      which(!sp$pinned), c(unlist(lapply(dirs, `[[`, "pivot")), sp$idx$asc)))
  }
  list(directions = dirs, structural = structural, sp = sp,
       sigma_scale = sig_scale, wcols_drop = wcols_drop,
       units_read = attr(BF, "units_read"), units = attr(BF, "units"))
}

#' The structural tests above the cap on the constants
#'
#' Without an outside option, the alternatives' groups that never share a
#' choice situation with the reference's, directly or through others: each
#' group's constants have no common level with the rest, so one of them (the
#' latest alternative's) is pinned unless one already is. Then each fixed
#' coefficient's column, and with `rc_mean` each random coefficient's, that
#' takes one value per alternative: the constants absorb it (when none of
#' them is pinned by the bounds).
#'
#' @param d The prepared `input_data`.
#' @param sp The specification.
#' @param n_alt The number of inside alternatives.
#' @param asc_codes The constants' alternatives.
#' @param free_cols The free parameters still to test.
#' @returns Directions, as `.mxl_identification()` returns them.
#' @noRd
.mxl_ident_structural <- function(d, sp, n_alt, asc_codes, free_cols) {
  out <- list()
  if (!sp$outside) {
    mk <- blp_check_targets(d$alt_idx, d$M, as.numeric(d$weights), n_alt, FALSE)$market
    ref_mk <- mk[1L]  # the reference, alternative 1
    for (m in setdiff(unique(mk[!is.na(mk)]), ref_mk)) {
      alts <- which(mk == m)
      par <- sp$idx$asc[match(alts, asc_codes)]
      alts <- alts[!is.na(par)]
      par <- par[!is.na(par)]
      if (!length(par) || any(sp$pinned[par])) next
      # the latest alternative's constant, a bounded one first
      # (.mxl_bounds_order())
      piv <- .mxl_bounds_order(par[order(alts, decreasing = TRUE)], sp)[1L]
      out[[length(out) + 1L]] <- list(pivot = piv, support = par,
                                      block = "location", shape = FALSE,
                                      zero = FALSE, kind = "markets")
    }
  }
  if (!any(sp$pinned[sp$idx$asc])) {
    cand_x <- intersect(sp$idx$beta, free_cols)
    cand_w <- if (sp$rc_mean) intersect(sp$idx$mu, free_cols) else integer()
    one_x <- .one_value_per_alt(d$X, match(cand_x, sp$idx$beta), d$alt_idx, n_alt)
    one_w <- .one_value_per_alt(d$W, match(cand_w, sp$idx$mu), d$alt_idx, n_alt)
    for (k in c(cand_w[one_w], cand_x[one_x])) {
      out[[length(out) + 1L]] <- list(pivot = k, support = c(k, sp$idx$asc),
                                      block = "location", shape = FALSE,
                                      zero = FALSE, kind = "constants")
    }
  }
  out
}

#' Names, shortened for a message
#' @noRd
.ident_names <- function(x, n = 5L) {
  shown <- paste(utils::head(x, n), collapse = ", ")
  if (length(x) > n) shown <- paste0(shown, " and ", length(x) - n, " more")
  shown
}

#' A covariance combination, written out
#'
#' A spread direction's change of Sigma in the columns' own units: Sigma_ij
#' (i >= j) moves by dsigma_ij / (s_i s_j), scaled so that the largest move
#' is 1. The likelihood is flat along it, and as a combination of Sigma's
#' entries no unit reveals it: a revealed combination r has r . d = 0 along
#' every flat direction d, and this one has d . d > 0. Entries below 1e-6 of
#' the largest are left out, judged in comparable units (`dsigma`'s), where
#' rounding is even across columns. The ratios are taken in logs, so that no
#' product of scales overflows.
#' @param dsigma The direction's change of Sigma, in comparable units.
#' @param sigma_scale Sigma's rows' units s: the natural change is
#'   `dsigma_ij / (s_i s_j)` (`.mxl_identification()`'s `sigma_scale`).
#' @noRd
.ident_sigma_text <- function(dsigma, sigma_scale) {
  K <- nrow(dsigma)
  i <- rep(seq_len(K), seq_len(K))
  j <- sequence(seq_len(K))
  du <- dsigma[cbind(i, j)]
  keep <- abs(du) > 1e-6 * max(abs(du))
  if (!any(keep)) return("a covariance")
  i <- i[keep]
  j <- j[keep]
  du <- du[keep]
  lc <- log(abs(du)) - log(sigma_scale[i]) - log(sigma_scale[j])
  cf <- sign(du) * exp(lc - max(lc))
  lab <- sprintf("Sigma_%d%d", i, j)
  if (cf[1L] < 0) cf <- -cf
  mag <- ifelse(abs(abs(cf) - 1) < 1e-3, "",
                paste0(formatC(abs(cf), digits = 2L, format = "g"), " "))
  terms <- paste0(mag, lab)
  sgn <- ifelse(cf < 0, " - ", " + ")
  paste0(terms[1L], paste0(sgn[-1L], terms[-1L], collapse = ""))
}

#' What the check finds, and the fit's response
#'
#' A location dependence: `"warn"` pins its pivot at 0 (aliased, as `lm()`
#' reports a collinear column) with one warning for all of them, `"stop"`
#' stops. The pin leaves the maximum unchanged only when 0 is within the
#' pivot's bounds and the direction's other parameters, which absorb it, are
#' unbounded; where the bounds rule that out, the fit stops, saying how to
#' pin one parameter by hand. A lone column of zeros stops, whatever its
#' distribution; so does a spread dependence: no normalization of a spread
#' is neutral. A direction that rests on a log-normal coefficient's shape
#' passes, with a message. Where the check was skipped (extreme scales), a
#' message says so. All warnings and errors have class
#' `choicer_unidentified_specification`.
#'
#' @param chk `.mxl_identification()`'s list.
#' @param action `"warn"` or `"stop"`.
#' @param concentrate `concentrate_out_asc`.
#' @param units What the likelihood units are, for the messages.
#' @returns List: `pins` (positions to pin at 0) and `record` (NULL, or the
#'   fit's `identification` record).
#' @noRd
.mxl_ident_respond <- function(chk, action, concentrate, units) {
  if (isTRUE(chk$skipped)) {
    ext <- chk$extreme
    message("The identification check is skipped: at ",
            if (length(ext)) paste0("the scale of ", .ident_names(ext)) else "this design's scales",
            " its moments overflow. Rescale ",
            if (length(ext) > 1L) "those columns" else if (length(ext)) "it" else "the columns",
            " (to magnitudes between about 1e-150 and 1e150) to have the model checked.")
    return(list(pins = integer(), record = NULL))
  }
  sp <- chk$sp
  nm <- sp$names
  dirs <- c(chk$directions, chk$structural)
  if (!length(dirs)) return(list(pins = integer(), record = NULL))
  # a lone column of zeros first: whatever its distribution, it enters no
  # utility
  zero <- Filter(function(x) x$zero, dirs)
  rest <- Filter(function(x) !x$zero, dirs)
  shape <- Filter(function(x) x$shape, rest)
  flat <- Filter(function(x) !x$shape, rest)
  spread <- Filter(function(x) x$block != "location", flat)
  loc <- Filter(function(x) x$block == "location", flat)
  asc_pivot <- Filter(function(x) x$pivot %in% sp$idx$asc, loc)
  conc <- !identical(concentrate, "none") && length(asc_pivot)
  # A pin at 0 leaves the maximum unchanged when 0 is within its pivot's
  # bounds and the direction's other parameters, which absorb it, are
  # unbounded (the constants are, when concentrate_out_asc solves them).
  # Other pivots are excluded: each is pinned at 0 in its own right.
  bounded <- is.finite(sp$lower) | is.finite(sp$upper)
  if (!identical(concentrate, "none")) bounded[sp$idx$asc] <- FALSE
  piv_all <- vapply(loc, function(x) as.integer(x$pivot), 1L)
  absorbers_bounded <- function(x) {
    a <- setdiff(x$support, piv_all)
    a[bounded[a]]
  }
  held <- Filter(function(x) {
    !(sp$lower[x$pivot] <= 0 && sp$upper[x$pivot] >= 0) ||
      length(absorbers_bounded(x)) > 0L
  }, loc)
  stops <- character()
  if (length(zero)) {
    zc <- vapply(zero, function(x) x$column, "")
    zp <- nm[vapply(zero, function(x) as.integer(x$pivot), 1L)]
    for (col in unique(zc)) {
      par <- zp[zc == col]
      stops <- c(stops, paste0(
        col, " is zero in every row: it enters no utility, so ",
        .ident_names(par), if (length(par) > 1L) " are" else " is",
        " not identified. Leave it out."))
    }
  }
  if (length(spread)) {
    wn <- sp$w_names
    n_dir <- length(spread)
    combos <- if (n_dir <= 2L) {
      unique(vapply(spread, function(x) {
        if (is.null(x$dsigma)) .ident_names(nm[x$support]) else
          .ident_sigma_text(x$dsigma, chk$sigma_scale)
      }, ""))
    }
    fixes <- character()
    if (length(chk$wcols_drop)) {
      fixes <- c(fixes, paste0(
        "leave ", .ident_names(wn[chk$wcols_drop]), " out of `random_var_cols`",
        if (sp$rcc && all(sp$rc_dist == 0L)) " (a normalization under a full factor)"))
    }
    if (sp$rcc) {
      fixes <- c(fixes, paste0("use a diagonal factor (rc_correlation = FALSE)"))
    }
    fixes <- c(fixes, paste0(
      "pin ", if (sp$rcc) "an off-diagonal entry of the Cholesky factor, or a spread, " else "a spread ",
      "with `lower` and `upper`"))
    wd <- chk$wcols_drop
    stops <- c(stops, paste0(
      "The random coefficients' covariance is not identified: ",
      if (length(wd)) {
        paste0("within every choice situation ", .ident_names(wn[wd]),
               if (length(wd) > 1L) " are combinations" else " is a combination",
               " of the other columns of W, so ")
      },
      "no ", units, " reveals ",
      if (is.null(combos)) {
        paste0(n_dir, " combinations of its entries")
      } else {
        paste0(paste(combos, collapse = "; "), " (Sigma_<i><j> numbers the ",
               "columns of W: ", paste0(seq_along(wn), " = ", wn, collapse = ", "),
               ")")
      },
      ", and the likelihood is flat along ",
      if (n_dir > 1L) "them" else "it", "; no normalization of a spread is ",
      "neutral. Fix: ", paste(fixes, collapse = "; or "), "."))
  }
  if (length(loc) && (identical(action, "stop") || conc)) {
    stops <- c(stops, vapply(loc, .ident_location_text, "", sp = sp, pin = FALSE))
    if (conc) {
      stops <- c(stops, paste0(
        "With concentrate_out_asc = \"", concentrate, "\" the constants are ",
        "solved, not bounded, so ",
        .ident_names(nm[vapply(asc_pivot, function(x) as.integer(x$pivot), 1L)]),
        " cannot be pinned: fit without concentrate_out_asc."))
    }
  } else if (length(held)) {
    stops <- c(stops, vapply(held, function(x) {
      paste(.ident_location_text(x, sp, pin = FALSE),
            .ident_held_text(x, sp, absorbers_bounded(x)))
    }, ""))
  }
  if (length(stops)) {
    pinnable <- length(loc) && !identical(action, "stop") && !conc
    stop(errorCondition(paste0(
      "The model is not identified, so it is not fitted. ",
      paste(stops, collapse = " "),
      if (pinnable && !length(held)) {
        " (Location dependences alone would be pinned at 0 with a warning.)"
      } else if (pinnable && length(loc) > length(held)) {
        " (The other location dependences would be pinned at 0 with a warning.)"
      }, " See `identification` in ?run_mxlogit."),
      class = "choicer_unidentified_specification", call = NULL))
  }
  pins <- vapply(loc, function(x) as.integer(x$pivot), 1L)
  if (length(loc)) {
    .warn_now(warningCondition(paste0(
      paste(vapply(loc, .ident_location_text, "", sp = sp, pin = TRUE),
            collapse = " "),
      " A pinned parameter has no standard error (NA), as lm() reports an ",
      "aliased coefficient; identification = \"stop\" makes this an error."),
      class = "choicer_unidentified_specification"))
  }
  if (length(shape)) {
    sup <- unique(unlist(lapply(shape, `[[`, "support")))
    message("The utility differences' two moments do not determine ",
            .ident_names(nm[sup], 8L), ": they rest on the log-normal ",
            "distribution's shape, which the likelihood uses. Their standard ",
            "errors say how well it determines them.")
  }
  record <- list(
    pinned = stats::setNames(pins, nm[pins]),
    undetermined = if (length(shape)) nm[unique(unlist(lapply(shape, `[[`, "support")))]
  )
  list(pins = pins, record = record)
}

#' Why a location dependence's pin at 0 would move the maximum, in words
#'
#' @param x The direction.
#' @param sp The specification.
#' @param b The parameters that would absorb the pin and are bounded.
#' @returns Two sentences.
#' @noRd
.ident_held_text <- function(x, sp, b) {
  nm <- sp$names
  why <- if (!(sp$lower[x$pivot] <= 0 && sp$upper[x$pivot] >= 0)) {
    paste0("0 is outside ", nm[x$pivot], "'s bounds, so it cannot be pinned there")
  } else {
    paste0("A pin of ", nm[x$pivot], " at 0 could move the fit's maximum: ",
           .ident_names(nm[b]), if (length(b) > 1L) " are" else " is",
           " bounded, so ", if (length(b) > 1L) "they" else "it",
           " cannot absorb the pin")
  }
  who <- if (length(x$support) > 1L) paste0("one of ", .ident_names(nm[x$support])) else "it"
  paste0(why, ". Pin ", who, " yourself (`lower` and `upper` at one value ",
         "its bounds allow), or drop the bounds.")
}

#' A location dependence, in words
#'
#' @param x The direction.
#' @param sp The specification.
#' @param pin Whether the fit pins its pivot (a warning) or stops.
#' @returns One or two sentences.
#' @noRd
.ident_location_text <- function(x, sp, pin) {
  nm <- sp$names
  p <- nm[x$pivot]
  others <- setdiff(x$support, x$pivot)
  asc <- intersect(others, sp$idx$asc)
  rest <- setdiff(others, sp$idx$asc)
  k <- match(x$pivot, sp$idx$mu)
  logn <- !is.na(k) && sp$rc_dist[k] == 1L
  head <- paste0(
    p, " is not identified",
    if (pin) {
      paste0(", so it is pinned at 0",
             if (logn) paste0(" (its log-normal coefficient's shift exp(", p, ") at 1)"))
    }, ": ")
  if (x$pivot %in% sp$idx$asc) {
    return(paste0(
      head, "the alternative", if (length(others)) "s", " of ",
      .ident_names(nm[x$support]), if (length(others)) " share" else " shares",
      " no choice situation with the others, directly or through others, so ",
      if (length(others)) "their constants have" else "its constant has",
      " no common level with the rest's",
      if (pin && length(others)) {
        paste0("; with ", p, " at 0, ", .ident_names(nm[others]),
               if (length(others) > 1L) " are" else " is",
               " measured from its alternative")
      }, "."))
  }
  if (!length(others)) {
    return(paste0(
      head, "its column takes one value within every choice situation, so it ",
      "cancels from every utility difference."))
  }
  if (!length(rest)) {
    return(paste0(
      head, "its column takes one value per alternative, so the constants ",
      "absorb its mean effect. That effect is recovered by projecting the ",
      "estimated constants on the column (with instruments if it is ",
      "endogenous; see vignette(\"mxl\")); use_asc = FALSE would identify it ",
      "only by assuming the constants zero, a restriction to test, not a fix."))
  }
  many <- length(rest) + (length(asc) > 0L) > 1L
  paste0(
    head, if (sp$outside) "in every row" else "within every choice situation",
    " its column is a combination of the column", if (many) "s", " of ",
    .ident_names(nm[rest]), if (length(asc)) " and of the constants", ", so ",
    if (many) "those coefficients absorb" else "that coefficient absorbs",
    if (logn && pin) " the rest of", " its effect.")
}

#' The `identification_control` settings
#'
#' `max_asc` (64, a whole number >= 0): the most constants the check's joint
#' summary includes; above it, the structural tests stand in for them, and a
#' singular information's flat directions are not named.
#' @param control A named list, or NULL.
#' @returns The complete settings.
#' @noRd
.identification_control <- function(control) {
  ctl <- list(max_asc = 64L)
  if (is.null(control)) return(ctl)
  if (!is.list(control)) {
    stop("`identification_control` must be a list.", call. = FALSE)
  }
  nms <- names(control)
  if (length(control) && (is.null(nms) || anyNA(nms) || !all(nzchar(nms)))) {
    stop("`identification_control` must be a named list.", call. = FALSE)
  }
  bad <- setdiff(nms, names(ctl))
  if (length(bad)) {
    stop("Unknown `identification_control` setting(s): ",
         paste(bad, collapse = ", "), ". Valid: ", paste(names(ctl), collapse = ", "),
         ".", call. = FALSE)
  }
  control <- control[!vapply(control, is.null, TRUE)]
  ctl[names(control)] <- control
  m <- ctl$max_asc
  if (!is.numeric(m) || length(m) != 1L || !is.finite(m) || m < 0 ||
      m != round(m) || m > .Machine$integer.max) {
    stop("`identification_control$max_asc` must be a whole number >= 0.",
         call. = FALSE)
  }
  ctl$max_asc <- as.integer(m)
  ctl
}

# --- Pins in the variance -------------------------------------------------------

#' The free parameters of a fit with pins
#'
#' A mixed logit fit records the parameters pinned by `lower == upper` (its
#' own or the identification check's) as `pinned`; its variance inverts the
#' free parameters' block only.
#' @param object A fit.
#' @returns The free parameters' positions, or NULL for a fit without pins.
#' @noRd
.free_params <- function(object) {
  p <- object[["pinned", exact = TRUE]]
  if (!length(p)) return(NULL)
  setdiff(seq_along(object$coefficients), p)
}

#' A free block's variance, as the whole parameter vector's
#'
#' @param res `invert_hessian()`'s or `.sandwich_combine()`'s list on the
#'   free block.
#' @param free The free parameters' positions.
#' @param p The number of parameters.
#' @returns The list, with `vcov` p x p (NA in the pinned rows and columns)
#'   and `se` (NA for the pinned).
#' @noRd
.embed_free <- function(res, free, p) {
  se <- rep(NA_real_, p)
  se[free] <- res$se
  V <- NULL
  if (!is.null(res$vcov)) {
    V <- matrix(NA_real_, p, p)
    V[free, free] <- res$vcov
  }
  res$vcov <- V
  res$se <- se
  res
}

#' A fit's variance with its pins as known constants
#'
#' The pinned rows and columns, NA in the public `vcov()`, are 0 here: the
#' delta method of `summary()` and `wtp()` reads a pin as a known value.
#' @param object A fit, with its variance.
#' @returns The variance, or NULL.
#' @noRd
.vcov_pins_known <- function(object) {
  V <- object$vcov
  p <- object[["pinned", exact = TRUE]]
  if (is.null(V) || !length(p)) return(V)
  V[p, ] <- 0
  V[, p] <- 0
  V
}

#' What naming a singular information's flat directions needs
#'
#' For a mixed logit with at most `max_asc` constants (its
#' `identification_control`, 64 by default): the parameters' names and the
#' order in which they are pinned (`.mxl_pivot_priority()`), restricted to
#' the free block.
#' @param object A fit.
#' @param free The free parameters' positions, or NULL.
#' @returns NULL, or a list: `names` and `pri`.
#' @noRd
.mxl_flat_info <- function(object, free = NULL) {
  if (!identical(object$model, "mxl")) return(NULL)
  max_asc <- object[["identification_control", exact = TRUE]]$max_asc %||% 64L
  if (length(object$param_map$asc) > max_asc) return(NULL)
  nm <- names(object$coefficients)
  keep <- free %||% seq_along(nm)
  pri <- intersect(.mxl_pivot_priority(object$param_map), keep)
  list(names = nm[keep], pri = match(pri, keep))
}

#' A singular information's flat directions, in words
#'
#' One normalization per eigenvector of the Jacobi-equilibrated information
#' whose eigenvalue is below 1e-10 of the largest in magnitude
#' (`.mxl_flat_directions()`), each listed with the parameters it moves.
#' @param A The information (the free block).
#' @param flat `.mxl_flat_info()`'s list.
#' @returns Text to append to the "likely singular" message, or "".
#' @noRd
.flat_directions_text <- function(A, flat) {
  if (is.null(flat) || !nrow(A) || !all(is.finite(A))) return("")
  D <- .jacobi_scale(A)
  As <- A * tcrossprod(D)
  ev <- tryCatch(eigen((As + t(As)) / 2, symmetric = TRUE), error = function(e) NULL)
  if (is.null(ev)) return("")
  small <- abs(ev$values) <= 1e-10 * max(abs(ev$values))
  if (!any(small)) return("")
  dirs <- .mxl_flat_directions(ev$vectors[, small, drop = FALSE], flat$pri)
  if (!length(dirs)) return("")
  txt <- vapply(dirs, function(x) {
    paste0(paste(flat$names[x$support], collapse = ", "), " (pin ",
           flat$names[x$pivot], ")")
  }, "")
  paste0(". Its flat directions, one per eigenvalue below 1e-10 of the ",
         "largest: ", paste(txt, collapse = "; "))
}
