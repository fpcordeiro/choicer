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

#' The levels QR of `check_collinearity()`
#'
#' `remove_nullspace_cols()`'s: `qr()`, or `.qr_rank_pivot()`'s passes over
#' row chunks from a million elements on.
#' @param mat A design matrix.
#' @returns A list with `rank` and `pivot`, the columns beyond the rank last.
#' @noRd
.levels_qr <- function(mat) {
  if (as.numeric(nrow(mat)) * ncol(mat) < 1e6) {
    qr(mat, tol = 1e-7)
  } else {
    .qr_rank_pivot(mat, 1e-7)
  }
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
  q <- .levels_qr(mat)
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
#' @param X,W The design matrices (`W` may have no columns, or a row per
#'   alternative instead of `X`'s rows, as the kernels take it).
#' @param alt_idx,M The preparation's alternative codes and situation sizes.
#' @param outside Whether the model has an outside option.
#' @param asc_codes The alternatives' codes of the constants' columns.
#' @param n_alt The number of inside alternatives (codes 1 to `n_alt`).
#' @param rows Target rows per chunk.
#' @returns List: `R` (the R factor with unit-norm columns), `s1` (each
#'   column's power of two), `cn` (its norm after scaling and differencing, 1
#'   where 0), `allzero` (`TRUE` for a column of zeros), `lscale` (the
#'   logarithm of `s1 * cn`, which can overflow: a natural coefficient times
#'   `s1 * cn` is the unit-norm column's) and `cols` (the blocks' positions:
#'   `x`, `a`, `w`).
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
  per <- max(1L, floor(rows * N / max(nrow(X), 1L)))
  by_alt <- nrow(W) != nrow(X)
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
    Z <- cbind(X[r, , drop = FALSE], A, W[if (by_alt) alt_idx[r] else r, , drop = FALSE])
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
  cn[!(cn > 0)] <- 1
  list(R = R / rep(cn, each = nrow(R)), s1 = s, cn = cn, allzero = allzero,
       lscale = log(s) + log(cn),
       cols = list(x = seq_len(K_x), a = K_x + seq_len(n_a),
                   w = K_x + n_a + seq_len(K_w)))
}

# --- Bases and null spaces ----------------------------------------------------
#
# One tolerance throughout, 1e-7, the levels QR's: what is left of a column, a
# row or a direction after the others counts only above 1e-7 of its own size.
# A direction found at that size is known to about 1e-9 (the rounding error
# over it), so what rounding leaves of later rows stays well below it.

#' The null space of a matrix's columns
#'
#' @param A A matrix whose columns have norms of at most about one.
#' @param tol Singular values at or below `tol` times the largest, or `tol`
#'   itself where the largest is below one, count as zero.
#' @returns A matrix of orthonormal columns, with a row per column of `A`.
#' @noRd
.null_space <- function(A, tol = 1e-7) {
  p <- ncol(A)
  if (!p || !nrow(A)) return(diag(p))
  sv <- svd(A, nu = 0L, nv = p)
  sv$v[, seq_len(p) > sum(sv$d > tol * max(sv$d, 1)), drop = FALSE]
}

#' An orthonormal basis of a matrix's column or row space
#'
#' @param A,tol As for `.null_space()`.
#' @param rows Whether of the row space.
#' @returns A matrix of orthonormal columns.
#' @noRd
.span_basis <- function(A, rows = FALSE, tol = 1e-7) {
  if (rows) A <- t(A)
  if (!ncol(A) || !nrow(A)) return(matrix(0, nrow(A), 0L))
  sv <- svd(A, nv = 0L)
  sv$u[, sv$d > tol * max(sv$d, 1), drop = FALSE]
}

#' Add rows to an orthonormal basis
#'
#' What the rows have outside the basis (after two projections) above `tol`,
#' the largest first (a pivoted QR).
#' @param B The basis, in columns.
#' @param rows A matrix with a row per vector to add, of norm about one at
#'   most.
#' @param tol The least norm, after the others, that counts.
#' @returns The basis with the new columns.
#' @noRd
.grow_basis <- function(B, rows, tol = 1e-7) {
  R <- t(rows)
  for (pass in 1:2) if (ncol(B)) R <- R - B %*% crossprod(B, R)
  R <- R[, colSums(R^2) > tol^2, drop = FALSE]
  if (!ncol(R)) return(B)
  q <- qr(R, LAPACK = TRUE)
  k <- sum(abs(diag(qr.R(q))) > tol)
  if (!k) return(B)
  Q <- qr.Q(q)[, seq_len(k), drop = FALSE]
  if (ncol(B)) Q <- qr.Q(qr(Q - B %*% crossprod(B, Q)))
  cbind(B, Q)
}

#' What an orthonormal basis leaves out
#'
#' @param B The basis, in columns.
#' @returns An orthonormal basis of its complement, in columns.
#' @noRd
.complement <- function(B) {
  p <- nrow(B)
  r <- ncol(B)
  if (!r) return(diag(p))
  qr.Q(qr(B), complete = TRUE)[, seq_len(p) > r, drop = FALSE]
}

#' Pivots of a subspace: one coordinate per dimension
#'
#' Coordinates on which the subspace's rows are independent: fixing them
#' leaves only its zero vector. Each is the first in `pri`'s order that keeps,
#' off the earlier ones, more than 1e-3 of what the largest does: one that the
#' directions barely move would normalize them badly.
#' @param null A matrix whose columns are a basis of the subspace.
#' @param pri The coordinates (rows) in order of preference.
#' @returns At most `ncol(null)` rows.
#' @noRd
.null_pivots <- function(null, pri) {
  piv <- integer()
  rest <- null[pri, , drop = FALSE]
  for (s in seq_len(ncol(null))) {
    len <- sqrt(rowSums(rest^2))
    if (!length(len) || !(max(len) > 1e-6)) break
    i <- which(len > 1e-3 * max(len))[1L]
    piv <- c(piv, pri[i])
    x <- rest[i, ] / len[i]
    rest <- rest - tcrossprod(drop(rest %*% x), x)
  }
  piv
}

#' One normalization per direction of a null space
#'
#' Each direction is the subspace's vector with 1 at its own pivot
#' (`.null_pivots()`) and 0 at the others'; its support is where it is above
#' 1e-6 of its largest entry.
#' @param null,pri As for `.null_pivots()`.
#' @returns List of directions: `pivot` (a row), `support` (rows) and `v`
#'   (the direction); empty where `pri` has too few pivots.
#' @noRd
.mxl_flat_directions <- function(null, pri) {
  d <- ncol(null)
  if (!d) return(list())
  piv <- .null_pivots(null, pri)
  if (length(piv) < d) return(list())
  V <- null %*% solve(null[piv, , drop = FALSE])
  lapply(seq_len(d), function(k) {
    v <- V[, k]
    list(pivot = piv[k], support = which(abs(v) > 1e-6 * max(abs(v))), v = v)
  })
}

# --- What the likelihood units reveal of the random coefficients' spread ------

#' Walk over the likelihood units' own differences of `W`
#'
#' Blocks of whole units (a choice situation, or with a panel all of a
#' decision maker's situations): their rows of `W` in `.mxl_within_summary()`'s
#' scales, less each situation's first row, which is zero and left out (with
#' an outside option, the levels). The first block has 64 units and each next
#' one eight times as many, up to about 2^18 elements (a block's temporaries
#' are many times its size): an identified model needs few.
#'
#' @param W The random coefficients' design.
#' @param M,Ti Situation sizes, and situations per decision maker (NULL: a
#'   unit is a situation).
#' @param outside Whether the model has an outside option.
#' @param s1,cn `W`'s columns' powers of two and norms from the summary.
#' @param f A function of a block's rows and of its units' numbers of rows
#'   (units without any included), `TRUE` to stop.
#' @param alt Where `W` has a row per alternative, the rows' alternatives.
#' @returns The number of units read.
#' @noRd
.walk_units <- function(W, M, Ti, outside, s1, cn, f, alt = NULL) {
  n_units <- if (is.null(Ti)) length(M) else length(Ti)
  n <- if (is.null(alt)) nrow(W) else length(alt)
  most <- max(1, floor(2^18 / max(n * ncol(W), 1) * n_units))
  per <- min(64, most)
  read <- 0
  s_end <- 0
  r_end <- 0
  collect <- .gc_pacer(n)
  while (read < n_units) {
    u <- seq.int(read + 1, min(n_units, read + per))
    read <- u[length(u)]
    Tc <- if (is.null(Ti)) rep.int(1L, length(u)) else Ti[u]
    Mc <- M[s_end + seq_len(sum(Tc))]
    s_end <- s_end + length(Mc)
    nr <- sum(Mc)
    r <- r_end + seq_len(nr)
    r_end <- r_end + nr
    Z <- W[if (is.null(alt)) r else alt[r], , drop = FALSE] / rep(s1, each = nr)
    size <- diff(c(0, cumsum(Mc)[cumsum(Tc)]))
    if (!outside) {
      first <- cumsum(Mc) - Mc + 1
      Z <- (Z - Z[rep.int(first, Mc), , drop = FALSE])[-first, , drop = FALSE]
      size <- size - Tc
    }
    Z <- Z / rep(cn, each = nrow(Z))
    done <- f(Z, size)
    Z <- NULL
    collect()
    if (done) break
    per <- min(8 * per, most)
  }
  as.integer(read)
}

#' Orthonormal bases of the units' row spaces, for units of one size
#'
#' Gram-Schmidt on all the units at once: at each step, each unit's row of
#' largest norm is its next vector, taken off its other rows. A unit stops
#' where that norm is at most `tol` times its first: rounding leaves about
#' 1e-16 of a row that depends on the others.
#' @param Z The units' rows, unit by unit.
#' @param m The number of rows per unit.
#' @param tol The relative tolerance of a unit's rank.
#' @returns List: `Q` (the vectors: per step, a row per unit, zero for those
#'   that stopped) and `rank` (per unit).
#' @noRd
.unit_bases <- function(Z, m, tol = 1e-7) {
  n <- nrow(Z) / m
  u <- rep(seq_len(n), each = m)
  steps <- min(m, ncol(Z))
  q <- list()
  rank <- integer(n)
  for (s in seq_len(steps)) {
    ss <- matrix(rowSums(Z^2), m)
    at <- max.col(t(ss), ties.method = "first") + m * (seq_len(n) - 1)
    len <- sqrt(ss[at])
    if (s == 1L) least <- tol * len
    live <- len > least
    if (!any(live)) break
    q[[s]] <- Z[at, , drop = FALSE] * ifelse(live, 1 / len, 0)
    rank <- rank + live
    if (s < steps) {
      qu <- q[[s]][u, , drop = FALSE]
      Z <- Z - rowSums(Z * qu) * qu
    }
  }
  list(Q = do.call(rbind, c(list(Z[0L, , drop = FALSE]), q)), rank = rank)
}

#' Add what units reveal of the spread to a basis
#'
#' A unit's likelihood depends on the random coefficients' covariance V only
#' through q_a' V q_b, for q_a and q_b in the row space of its own within
#' design of `W`: each pair of its basis's vectors is a row of derivatives in
#' the covariance's parameters (`rows_of`), unit by unit, about 2^18 elements
#' at a time.
#' @param B The basis to add to, a row per parameter.
#' @param Q The units' bases, as `.unit_bases()` stacks them.
#' @param n The number of units.
#' @param rows_of A function of two matrices, q_a and q_b by rows, returning
#'   a row per pair over the parameters.
#' @param target The rank at which to stop.
#' @returns The basis with the new columns.
#' @noRd
.add_forms <- function(B, Q, n, rows_of, target = nrow(B)) {
  r <- nrow(Q) / n
  a <- sequence(seq_len(r))
  b <- rep(seq_len(r), seq_len(r))
  total <- n * length(a)
  per <- max(64, floor(2^18 / nrow(B)))
  for (s in if (total) seq(0, total - 1, by = per)) {
    if (ncol(B) >= target) break
    t <- s:min(total - 1, s + per - 1)
    u <- t %/% length(a) + 1
    p <- t %% length(a) + 1
    B <- .grow_basis(B, rows_of(Q[(a[p] - 1) * n + u, , drop = FALSE],
                                Q[(b[p] - 1) * n + u, , drop = FALSE]))
  }
  B
}

#' The most that the units can reveal of the spread
#'
#' Every unit's row space lies in the pooled one, `Qw`'s: the rank of the
#' pooled basis's own pairs. Where that space is the whole one, these are the
#' covariance's every entry, and where these determine every parameter
#' (`whole`), no rank needs computing.
#' @param Qw An orthonormal basis of `W`'s pooled within row space, in
#'   columns.
#' @param rows_of,B,whole As for `.mxl_spread_walk()`.
#' @returns A rank, the number of parameters at most.
#' @noRd
.mxl_pooled_rank <- function(Qw, rows_of, B, whole) {
  if (whole && ncol(Qw) == nrow(Qw)) return(nrow(B))
  ncol(.add_forms(B, t(Qw), 1, rows_of))
}

#' What the units reveal of the random coefficients' covariance
#'
#' The span of every unit's rows (`.add_forms()`): never more columns than
#' the model has spread parameters, whatever the number of forms. The walk
#' stops at `target` rows, the most any unit could add up to.
#'
#' @param W,M,Ti,outside,s1,cn,alt As for `.walk_units()`.
#' @param rows_of As for `.add_forms()`.
#' @param B The basis to start from, a row per parameter.
#' @param target The rank at which no unit can add more
#'   (`.mxl_pooled_rank()`).
#' @param whole Whether the covariance's entries determine every parameter: a
#'   unit whose rows span the whole space then reveals them all.
#' @returns List: `B` (an orthonormal basis of the rows, in columns) and
#'   `read` (the units read).
#' @noRd
.mxl_spread_walk <- function(W, M, Ti, outside, s1, cn, rows_of, B, target, whole,
                             alt = NULL) {
  if (ncol(B) >= target) return(list(B = B, read = 0L))
  read <- .walk_units(W, M, Ti, outside, s1, cn, function(Z, size) {
    for (m in unique(size[size > 0])) {
      ub <- .unit_bases(.size_rows(Z, size, m), m)
      B <<- if (whole && any(ub$rank == ncol(Z))) {
        diag(nrow(B))
      } else {
        .add_forms(B, ub$Q, length(ub$rank), rows_of, target)
      }
      if (ncol(B) >= target) return(TRUE)
    }
    FALSE
  }, alt)
  list(B = B, read = read)
}

#' The rows of a block's units of one size
#' @param Z The block's rows.
#' @param size The units' numbers of rows.
#' @param m The size.
#' @noRd
.size_rows <- function(Z, size, m) {
  at <- cumsum(size)[size == m] - m
  Z[rep(at, each = m) + seq_len(m), , drop = FALSE]
}

#' What the units' laws take from Sigma next to a log-normal coefficient
#'
#' A unit's differences are D_n c_n + D_l c_l, with c_n the normal
#' coefficients and c_l the log-normal ones it involves (whose columns vary
#' within it, by more than `tol` of what its columns vary by). Their law
#' depends on Sigma through its entries on c_l, the covariances D_n Sigma_nl,
#' and the covariance of D_n c_n, which their two moments give. This is the
#' first two, over all the units, as linear functions of Sigma's entries.
#' @param W,M,Ti,outside,s1,cn,alt As for `.walk_units()`.
#' @param logn Which coefficients are log-normal.
#' @param tol The tolerance.
#' @returns A matrix with a column per entry of Sigma, in
#'   `.mxl_sigma_moves()`'s order.
#' @noRd
.mxl_lognormal_rows <- function(W, M, Ti, outside, s1, cn, logn, alt = NULL, tol = 1e-7) {
  K <- ncol(W)
  l <- which(logn)
  n <- which(!logn)
  both <- matrix(FALSE, length(l), length(l))
  spans <- rep(list(matrix(0, length(n), 0L)), length(l))
  .walk_units(W, M, Ti, outside, s1, cn, function(Z, size) {
    for (m in unique(size[size > 0])) {
      Zm <- .size_rows(Z, size, m)
      ss <- rowsum(Zm^2, rep(seq_len(nrow(Zm) / m), each = m), reorder = FALSE)
      on <- ss[, l, drop = FALSE] > tol^2 * rowSums(ss)
      both <<- both | crossprod(on + 0) > 0
      if (!length(n)) next
      Q <- .unit_bases(Zm[, n, drop = FALSE], m)$Q
      for (i in seq_along(l)) if (ncol(spans[[i]]) < length(n)) {
        spans[[i]] <<- .grow_basis(spans[[i]], Q[rep_len(on[, i], nrow(Q)), , drop = FALSE])
      }
    }
    all(both) && all(vapply(spans, ncol, 1L) == length(n))
  }, alt)
  # Sigma_ij (i >= j) is entry i (i - 1) / 2 + j
  at <- function(i, j) pmax(i, j) * (pmax(i, j) - 1) / 2 + pmin(i, j)
  pairs <- which(both & lower.tri(both, TRUE), arr.ind = TRUE)
  out <- matrix(0, nrow(pairs), K * (K + 1) / 2)
  out[cbind(seq_len(nrow(pairs)), at(l[pairs[, 1L]], l[pairs[, 2L]]))] <- 1
  for (i in seq_along(l)) {
    rows <- matrix(0, ncol(spans[[i]]), ncol(out))
    rows[, at(n, l[i])] <- t(spans[[i]])
    out <- rbind(out, rows)
  }
  out
}

# --- Rule (b): which of W's collinear columns a diagonal factor can spare ------

#' Whether a vector is a combination of others with nonnegative weights
#'
#' Nonnegative least squares by active sets (Lawson and Hanson 1974, ch. 23).
#' @param A The others, in columns of norm one.
#' @param b The vector, of norm one.
#' @param tol The largest distance that counts as zero.
#' @returns `TRUE` or `FALSE`.
#' @noRd
.in_cone <- function(A, b, tol = 1e-7) {
  p <- ncol(A)
  x <- numeric(p)
  on <- logical(p)
  for (it in seq_len(10L * p)) {
    r <- b - drop(A %*% x)
    if (sum(r^2) <= tol^2) return(TRUE)
    w <- drop(crossprod(A, r))
    w[on] <- 0
    if (!(max(w) > 1e-14)) return(FALSE)
    on[which.max(w)] <- TRUE
    repeat {
      z <- numeric(p)
      z[on] <- qr.coef(qr(A[, on, drop = FALSE]), b)
      z[is.na(z)] <- 0
      low <- on & z <= 0
      if (!any(low)) break
      # back to where the first weight reaches zero, which then leaves
      step <- min((x / (x - z))[low], 1, na.rm = TRUE)
      x <- x + step * (z - x)
      on <- on & x > 1e-15
      x[!on] <- 0
      if (!any(on)) break
    }
    if (any(on)) x <- z
  }
  sum((b - A %*% x)^2) <= tol^2
}

#' Rule (b): the columns of `W` to keep under a diagonal Cholesky factor
#'
#' Under a diagonal factor (and normal coefficients), each column of `W` adds
#' its variance, times its own pattern, to the moments that the units reveal:
#' column k's pattern is what `phi[, k]` holds. Variances are nonnegative, so
#' a drop leaves the model as it was when the dropped column's pattern is a
#' combination of the kept columns' with nonnegative weights, and restricts it
#' otherwise: with a random coefficient on w1 + w2 next to those on w1 and w2,
#' the third carries a covariance the other two cannot; with one on w1 - w2,
#' where half the units have w2 = 0 and the others w2 = w1, w2 and w1 - w2
#' carry between them all that w1 does, but not w1 and w2 what w1 - w2 does.
#'
#' So where the levels QR's drops restrict the model, its choice gives way:
#' from all the columns, one goes where the others make it redundant both in
#' its variance and in its level (the second is what the levels QR drops a
#' column for, and what keeps a dependence within situations alone for the
#' fit to decide). Where the units do not tell the variances of the patterns
#' that generate the others' apart, no set of columns with identified spreads
#' is the whole model, and the levels QR's drops stand, restricting it.
#'
#' @param W The random coefficients' design before the levels QR's drops.
#' @param M,Ti,outside As for `.walk_units()`.
#' @param kept,gone The columns that the levels QR and rule (a) keep, and
#'   those they drop.
#' @returns List: `back` (the dropped columns to keep), `out` (the kept ones
#'   to drop) and `restricts`.
#' @noRd
.mxl_diag_spreads <- function(W, M, Ti, outside, kept, gone) {
  none <- W[, 0L, drop = FALSE]
  summ <- .mxl_within_summary(none, W, integer(), M, outside)
  rows_of <- function(Qa, Qb) Qa * Qb
  B <- matrix(0, ncol(W), 0L)
  phi <- t(.mxl_spread_walk(W, M, Ti, outside, summ$s1, summ$cn, rows_of, B,
                            .mxl_pooled_rank(.span_basis(summ$R, rows = TRUE),
                                             rows_of, B, TRUE), TRUE)$B)
  len <- sqrt(colSums(phi^2))
  seen <- len > 1e-7
  phi <- phi / rep(ifelse(seen, len, 1), each = nrow(phi))
  spared <- function(k, by) !seen[k] || .in_cone(phi[, by[seen[by]], drop = FALSE], phi[, k])
  res <- list(back = integer(), out = integer(), restricts = FALSE)
  if (all(vapply(gone, spared, NA, by = kept))) return(res)
  # the levels QR's decisions, on the R factor of the levels
  levels <- if (outside) summ$R else .mxl_within_summary(none, W, integer(), M, TRUE)$R
  spanned <- function(k, by) {
    q <- qr(levels[, c(by, k), drop = FALSE], tol = 1e-7)
    k %in% c(by, k)[q$pivot[seq_along(q$pivot) > q$rank]]
  }
  few <- c(kept, gone)
  for (k in c(rev(gone), rev(kept))) {
    by <- setdiff(few, k)
    if (length(by) && spared(k, by) && spanned(k, by)) few <- by
  }
  # the patterns that generate every other's
  core <- few
  for (k in rev(few)) if (spared(k, setdiff(core, k))) core <- setdiff(core, k)
  if (ncol(.span_basis(phi[, core, drop = FALSE])) < length(core)) {
    res$restricts <- TRUE
    return(res)
  }
  res$back <- sort(intersect(gone, few))
  res$out <- sort(setdiff(kept, few))
  res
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

#' Whether the check can read a design's layout
#'
#' An `input_data` built or edited by hand can have a layout that the kernels
#' refuse at their first call, with an error that says why (situation sizes
#' that do not add up to the rows, an alternative's code out of range). The
#' check leaves those to them. `W` has `X`'s rows, or a row per alternative.
#' @param d The prepared `input_data`.
#' @param n_alt The number of inside alternatives.
#' @param n_asc The number of constants.
#' @returns `TRUE` or `FALSE`.
#' @noRd
.mxl_layout_ok <- function(d, n_alt, n_asc) {
  design <- function(x) is.matrix(x) && (is.numeric(x) || is.logical(x))
  # positive counts that add up (in double precision: sum(x, 0))
  splits <- function(x, total) {
    is.numeric(x) && length(x) > 0L && !anyNA(x) && min(x) >= 1 && sum(x, 0) == total
  }
  if (!design(d$X) || !design(d$W) || ncol(d$W) == 0L) return(FALSE)
  n <- nrow(d$X)
  a <- d$alt_idx
  if (!splits(d$M, n) || !(is.null(d$Ti) || splits(d$Ti, length(d$M))) ||
      !is.numeric(a) || length(a) != n || anyNA(a) || min(a) < 1) {
    return(FALSE)
  }
  (nrow(d$W) == n || nrow(d$W) >= max(a)) && (n_asc == 0L || max(a) <= n_alt)
}

#' The fit's specification for the check
#' @noRd
.mxl_ident_spec <- function(d, rc_dist, rc_mean, lower, upper, param_names,
                            param_map, solved = FALSE) {
  K_w <- ncol(d$W)
  pinned <- is.finite(lower) & lower == upper
  list(K_w = K_w, n_asc = length(param_map$asc),
       rcc = isTRUE(d$rc_correlation), rc_mean = rc_mean,
       # as the kernels read it: 1 is log-normal, anything else (NA) normal
       rc_dist = as.integer(as.integer(rc_dist) %in% 1L), names = param_names,
       x_names = colnames(d$X) %||% param_names[param_map$beta],
       w_names = colnames(d$W) %||% paste0("w", seq_len(K_w)),
       idx = list(beta = param_map$beta, mu = param_map$mu, L = param_map$sigma,
                  asc = param_map$asc),
       priority = .mxl_pivot_priority(param_map),
       pinned = pinned, pin = ifelse(pinned, lower, NA_real_),
       lower = lower, upper = upper,
       solved = if (solved) param_map$asc,
       outside = isTRUE(d$include_outside_option))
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

#' The random coefficients' covariance at a generic point, and its derivatives
#'
#' On the unit-norm columns of `.mxl_within_summary()`: a normal coefficient's
#' row of the Cholesky factor L is then in that column's units, a log-normal
#' one's has none. The rank of the derivatives at a generic point does not
#' depend on a column's units: they rescale a normal coefficient's row, and
#' multiply a log-normal one's moments as powers of exp(sigma^2 / 2) do. Free
#' entries are of order one, smaller off the diagonal in later rows, so that L
#' stays well conditioned with many columns.
#'
#' A pinned entry of a normal coefficient is at its own effect on utility: its
#' value times its column's root mean square over the rows (`lrms`), so that
#' the sample's size does not enter. One that is negligible next to effects of
#' order one counts as the zero that it amounts to. Above `cap`, all the
#' normal coefficients' pins are divided by the same number, a change of the
#' free entries' units alone, which the rank does not depend on; a divisor for
#' each row would change it, since columns that vary alike within situations
#' add their rows up. A log-normal coefficient's pins keep their ratios, their
#' norm at most one, beyond which its moments overflow.
#'
#' With Sigma = L L', E_k = exp(Sigma_kk / 2) for a log-normal coefficient and
#' 1 for a normal one, the coefficients' covariance V has entries
#' E_k E_b (exp(Sigma_kb) - 1) for two log-normal coefficients and
#' E_k E_b Sigma_kb otherwise. A free entry L_kj moves row and column k of V
#' only: dV = e_k h' + h e_k', h_b = G_kb L_bj + V_kb L_kj (the second term for
#' a log-normal k), with G_kb = E_k E_b, times exp(Sigma_kb) for two
#' log-normal ones; and the mean of a log-normal k by E_k L_kj. A diagonal
#' entry's parameter is its logarithm. Each parameter is scaled so that what
#' it moves, dV and the mean, has norm one.
#'
#' @param sp The specification.
#' @param lrms The logarithms of `W`'s columns' root mean squares.
#' @param left The columns left out of the model: their rows and columns of L
#'   are zero.
#' @param off The point: `.mxl_det()`'s offset.
#' @param cap The largest effect of a normal coefficient's pinned entry.
#' @returns List: `L`; for the free entries, `par` (positions in theta), `k`
#'   and `j`, `H` (h, a column each), `dmean` (the mean's derivative), `dl`
#'   (the entry's own); `rows_of()` for `.mxl_spread_walk()`, and `whole`
#'   (whether V determines every free entry: L's diagonal is free, and no
#'   pin but zeros below it, or the factor is diagonal).
#' @noRd
.mxl_spread_point <- function(sp, lrms, left = logical(sp$K_w), off = 307L, cap = 1e4) {
  K <- sp$K_w
  logn <- sp$rc_dist == 1L
  at <- .chol_entries(sp)
  k <- at$k
  j <- at$j
  on_diag <- k == j
  gone <- left[k] | left[j]
  z <- .mxl_det(length(k), off)
  l <- ifelse(gone, 0, ifelse(logn[k], 0.5, 1) *
                ifelse(on_diag, exp(0.12 * z), 0.5 * z / sqrt(pmax(k - 1, 1))))
  fixed <- at$pinned & !gone
  if (any(fixed)) {
    size <- .pin_sizes(sp, lrms)
    size[!fixed] <- -Inf
    top <- vapply(seq_len(K), function(i) max(size[k == i]), 0)
    over <- pmax(top + log(seq_len(K)) / 2, 0)
    over[!logn] <- max(top[!logn] - log(cap), 0)
    l[fixed] <- (ifelse(on_diag, 1, sign(at$pin)) * exp(size - over[k]))[fixed]
  }
  L <- matrix(0, K, K)
  L[cbind(k, j)] <- l
  Sig <- tcrossprod(L)
  E <- ifelse(logn, exp(diag(Sig) / 2), 1)
  both <- outer(logn, logn, "&")
  G <- tcrossprod(E) * ifelse(both, exp(Sig), 1)
  V <- tcrossprod(E) * ifelse(both, expm1(Sig), Sig)
  free <- which(!at$pinned & !gone)
  k <- k[free]
  j <- j[free]
  step <- ifelse(on_diag, l, 1)[free]
  own <- ifelse(logn[k], l[free], 0)
  H <- (G[, k, drop = FALSE] * L[, j, drop = FALSE] +
          V[, k, drop = FALSE] * rep(own, each = K)) * rep(step, each = K)
  dmean <- E[k] * own * step
  len <- sqrt(2 * colSums(H^2) + 2 * H[cbind(k, seq_along(k))]^2 + dmean^2)
  H <- H / rep(len, each = K)
  list(L = L, par = sp$idx$L[free], k = k, j = j, H = H, dmean = dmean / len,
       dl = step / len,
       rows_of = function(Qa, Qb) {
         Qa[, k, drop = FALSE] * (Qb %*% H) + Qb[, k, drop = FALSE] * (Qa %*% H)
       },
       whole = !sp$rcc || !any(fixed & (on_diag | l != 0)))
}

#' The Cholesky factor's entries: their rows, columns and pins
#'
#' @param sp The specification.
#' @returns List, along `sp$idx$L`: `k` and `j` (row and column), `pinned` and
#'   `pin` (the value, NA where free).
#' @noRd
.chol_entries <- function(sp) {
  K <- sp$K_w
  list(k = if (sp$rcc) rep(seq_len(K), seq_len(K)) else seq_len(K),
       j = if (sp$rcc) sequence(seq_len(K)) else seq_len(K),
       pinned = sp$pinned[sp$idx$L], pin = sp$pin[sp$idx$L])
}

#' The logarithms of the Cholesky factor's pinned entries' effects on utility
#'
#' @param sp The specification.
#' @param lrms The logarithms of `W`'s columns' root mean squares.
#' @returns Along `sp$idx$L`: log |L_kj|, plus `lrms` for a normal
#'   coefficient; NA where free.
#' @noRd
.pin_sizes <- function(sp, lrms) {
  at <- .chol_entries(sp)
  ifelse(at$k == at$j, at$pin, log(abs(at$pin))) +
    ifelse(sp$rc_dist == 1L, 0, lrms)[at$k]
}

#' Sigma's change along directions of the Cholesky factor
#'
#' @param N The directions, in columns over `pt`'s free entries.
#' @param pt `.mxl_spread_point()`'s list.
#' @returns A matrix with a column per direction: Sigma_11, Sigma_21,
#'   Sigma_22, Sigma_31, ..., on the unit-norm columns (a log-normal
#'   coefficient's as they are).
#' @noRd
.mxl_sigma_moves <- function(N, pt) {
  K <- nrow(pt$L)
  at <- cbind(rep(seq_len(K), seq_len(K)), sequence(seq_len(K)))
  out <- matrix(0, nrow(at), ncol(N))
  for (i in seq_len(ncol(N))) {
    dL <- matrix(0, K, K)
    dL[cbind(pt$k, pt$j)] <- pt$dl * N[, i]
    S <- tcrossprod(dL, pt$L)
    out[, i] <- (S + t(S))[at]
  }
  out
}

#' The pins of a location null space, and whether each leaves the maximum
#'
#' The location of the utility differences is linear in the parameters'
#' effects: a coefficient or a constant, and for a log-normal coefficient's
#' mean mu its shift exp(mu). Along a direction v of the null space, v_p = 1,
#' the parameters absorb any change of p's effect e_p, as far as their own
#' ranges allow: the bounds, and for exp(mu) the positive numbers. A pin at 0
#' sets e_p to c (0, or exp(0) = 1) and moves another parameter's effect by
#' (c - e_p) v_a. From any point that the bounds allow, the maximum's
#' included, that stays in range when a is unbounded, or when c is an end of
#' p's range, so that c - e_p has one sign, and a moves away from the end it
#' has. Every parameter of every direction must pass.
#'
#' The pivots come in this order: a parameter with a finite end of its range
#' that allows 0 (others must be able to absorb its pin, and an unbounded one
#' always can), an unbounded one, then those that cannot be pinned at 0, whose
#' bounds exclude it or that `concentrate_out_asc` solves; within each,
#' `.mxl_pivot_priority()`'s. Where one of those pins would restrict the fit,
#' other sets of pivots are tried, in that order, for one whose pins all pass:
#' among the directions that share a parameter, directly or through others,
#' and among their first parameters where these have more than 5000 sets.
#'
#' @param null The null space, in columns, over the parameters `cand`.
#' @param cand Positions in theta, ascending.
#' @param lscale The logarithms of the parameters' scales: a natural effect
#'   times its scale is `null`'s.
#' @param sp The specification.
#' @returns List of directions: `pivot`, `support` and `v` (the natural
#'   effects' moves along it, 1 at the pivot), `fixed` (whether the pivot
#'   cannot be pinned at 0) and `stuck` (the parameters that cannot absorb
#'   its pin).
#' @noRd
.mxl_location_pins <- function(null, cand, lscale, sp) {
  d <- ncol(null)
  if (!d) return(list())
  lo <- sp$lower[cand]
  up <- sp$upper[cand]
  low_end <- is.finite(lo) | cand %in% sp$idx$mu[sp$rc_dist == 1L]
  up_end <- is.finite(up)
  can0 <- lo <= 0 & up >= 0 & !cand %in% sp$solved
  pri <- order(!can0, !(low_end | up_end), match(cand, sp$priority))
  moves <- function(v) which(abs(v) > 1e-6 * max(abs(v)))
  stuck <- function(v, piv, k) {
    a <- setdiff(moves(v), piv)
    at_low <- lo[piv[k]] == 0
    at_up <- up[piv[k]] == 0
    rises <- !((at_low & v[a] > 0) | (at_up & v[a] < 0))
    falls <- !((at_low & v[a] < 0) | (at_up & v[a] > 0))
    a[(up_end[a] & rises) | (low_end[a] & falls)]
  }
  pins_at <- function(null, piv) {
    V <- null %*% solve(null[piv, , drop = FALSE])
    lapply(seq_along(piv), function(k) {
      list(piv = piv[k], v = V[, k], fixed = !can0[piv[k]], stuck = stuck(V[, k], piv, k))
    })
  }
  pass <- function(dirs) !any(vapply(dirs, function(x) x$fixed || length(x$stuck) > 0L, NA))
  # another set of pivots for some directions, or those they have
  search <- function(dirs) {
    if (pass(dirs)) return(dirs)
    own <- qr.Q(qr(vapply(dirs, `[[`, numeric(nrow(null)), "v")))
    k <- ncol(own)
    top <- sqrt(max(rowSums(own^2)))
    pool <- pri[can0[pri] & rowSums(own[pri, , drop = FALSE]^2) > 1e-12 * top^2]
    m <- length(pool)
    while (choose(m, k) > 5000) m <- m - 1L
    for (s in if (m >= k) utils::combn(m, k, simplify = FALSE)) {
      if (min(svd(own[pool[s], , drop = FALSE], 0L, 0L)$d) <= 1e-3 * top) next
      other <- pins_at(own, pool[s])
      if (pass(other)) return(other)
    }
    dirs
  }
  dirs <- pins_at(null, .null_pivots(null, pri))
  if (!pass(dirs)) {
    # directions that share no parameter are problems of their own
    on <- vapply(dirs, function(x) seq_along(cand) %in% moves(x$v), logical(length(cand)))
    link <- crossprod(matrix(on, ncol = d)) > 0
    block <- seq_len(d)
    for (i in seq_len(d)) block <- apply(link, 2L, function(l) min(block[l]))
    dirs <- unlist(lapply(split(dirs, block), search), recursive = FALSE, use.names = FALSE)
  }
  lapply(dirs, function(x) {
    on <- moves(x$v)
    list(pivot = as.integer(cand[x$piv]), support = cand[on],
         v = x$v[on] * exp(unname(lscale[x$piv] - lscale[on])), fixed = x$fixed,
         stuck = cand[x$stuck])
  })
}

#' What the constants absorb of other columns, above the cap
#'
#' Within choice situations, a combination of columns is one of the free
#' constants' indicators when it gives each alternative a level q_j, 0 where
#' the constant is fixed (the reference's included), such that z_r - z_f =
#' q_a - q_f in every row r, of alternative a, f being its situation's first
#' row (with an outside option z_r = q_a). Such a column need not take one
#' value per alternative: log(price / income) has the situation's income too.
#' Each column's levels are summed along rows that link the alternatives to
#' those whose level is fixed, directly or through others. What they leave of
#' all the rows is then zero for exactly the combinations that the constants
#' absorb, the null space of that remainder's R factor. By blocks of whole
#' situations, each up to eight times the one before: the levels are known
#' once every alternative is linked, and the remainder is read until it
#' leaves no combination, so that a model without one costs a few blocks.
#'
#' @param d The prepared `input_data`.
#' @param summ `.mxl_within_summary()`'s list, without constants.
#' @param zcol The columns, as columns of `summ`.
#' @param outside Whether the model has an outside option.
#' @param fixed Logical, along the inside alternatives: whether the level is
#'   fixed. Every alternative shares situations with one that is, directly or
#'   through others.
#' @param rows The first block's rows.
#' @returns List: `t` (the combinations, in columns, over the unit-norm
#'   columns) and `q` (the columns' levels, a row per inside alternative).
#' @noRd
.mxl_absorbed <- function(d, summ, zcol, outside, fixed, rows = 4096) {
  p <- length(zcol)
  n_alt <- length(fixed)
  if (!p) return(list(t = diag(0), q = matrix(0, n_alt, 0L)))
  n <- length(d$alt_idx)
  N <- length(d$M)
  in_x <- zcol %in% summ$cols$x
  put <- order(c(which(in_x), which(!in_x)))
  kx <- match(zcol[in_x], summ$cols$x)
  kw <- match(zcol[!in_x], summ$cols$w)
  by_alt <- nrow(d$W) != nrow(d$X)
  # `f` on each block's rows less their situation's first (none with an
  # outside option, the level of the row after the last alternative's), with
  # their alternatives and that first row's; `TRUE` to stop
  walk <- function(f) {
    most <- .chunk_rows(p)
    size <- min(rows, most)
    s_end <- 0
    r_end <- 0
    collect <- .gc_pacer(n)
    while (s_end < N) {
      Mc <- d$M[seq.int(s_end + 1, min(N, s_end + max(1, floor(size * N / n))))]
      s_end <- s_end + length(Mc)
      r <- r_end + seq_len(sum(Mc))
      r_end <- r_end + length(r)
      a <- d$alt_idx[r]
      b <- rep.int(n_alt + 1L, length(a))
      Z <- cbind(d$X[r, kx, drop = FALSE],
                 d$W[if (by_alt) a else r, kw, drop = FALSE])[, put, drop = FALSE] /
        rep(summ$s1[zcol], each = length(r))
      if (!outside) {
        first <- cumsum(Mc) - Mc + 1
        b <- a[rep.int(first, Mc)][-first]
        a <- a[-first]
        Z <- (Z - Z[rep.int(first, Mc), , drop = FALSE])[-first, , drop = FALSE]
      }
      done <- f(Z / rep(summ$cn[zcol], each = nrow(Z)), a, b)
      Z <- NULL
      collect()
      if (done) break
      size <- min(8 * size, most)
    }
  }
  q <- matrix(0, n_alt + 1L, p)
  known <- c(fixed, TRUE)
  wanted <- which(tabulate(d$alt_idx, n_alt) > 0L)
  hold <- matrix(0, 0L, p + 2L)  # rows not linked yet: their two alternatives, z
  walk(function(Z, a, b) {
    on <- !(known[a] & known[b])
    hold <<- rbind(hold, cbind(a[on], b[on], Z[on, , drop = FALSE]))
    repeat {
      from <- c(hold[, 2L], hold[, 1L])
      to <- c(hold[, 1L], hold[, 2L])
      e <- which(known[from] & !known[to])
      e <- e[!duplicated(to[e])]
      if (!length(e)) break
      up <- e <= nrow(hold)
      q[to[e], ] <<- q[from[e], , drop = FALSE] + ifelse(up, 1, -1) *
        hold[ifelse(up, e, e - nrow(hold)), -(1:2), drop = FALSE]
      known[to[e]] <<- TRUE
    }
    hold <<- hold[!known[hold[, 1L]], , drop = FALSE]
    hold <<- hold[!duplicated(hold[, 1L] * (n_alt + 2) + hold[, 2L]), , drop = FALSE]
    all(known[wanted])
  })
  hold <- NULL
  t <- diag(p)
  R <- NULL
  walk(function(Z, a, b) {
    if (!nrow(Z)) return(FALSE)
    f <- qr(rbind(R, Z - q[a, , drop = FALSE] + q[b, , drop = FALSE]), LAPACK = TRUE)
    R <<- qr.R(f)[, order(f$pivot), drop = FALSE]
    t <<- .null_space(R)
    !ncol(t)
  })
  list(t = t, q = q[seq_len(n_alt), , drop = FALSE])
}

#' The location null space above the cap
#'
#' With the constants out of the joint summary, the links between the
#' alternatives that share choice situations stand in for them. Without an
#' outside option, alternatives that share situations, directly or through
#' others (`blp_check_targets()`'s components), have one level in common:
#' where none of a group's constants is fixed (the reference, alternative 1,
#' is), that level is free and one constant is pinned. Then
#' `.mxl_absorbed()`'s combinations of the other parameters' columns, the
#' constants moving by minus their levels.
#'
#' @param d The prepared `input_data`.
#' @param sp The specification.
#' @param summ `.mxl_within_summary()`'s list, without constants.
#' @param n_alt The number of inside alternatives.
#' @param asc_codes The constants' alternatives.
#' @param par,zcol The location parameters, and their columns in `summ` (`par`
#'   is NA for a log-normal coefficient's mean that moves with its spread).
#' @returns List: `null` (over the parameters, then the free constants),
#'   `cand`, `lscale`, and `groups` (the directions of the groups' levels, as
#'   `.mxl_location_pins()` returns them).
#' @noRd
.mxl_constants_null <- function(d, sp, summ, n_alt, asc_codes, par, zcol) {
  asc <- rep(NA_integer_, n_alt)
  asc[asc_codes] <- sp$idx$asc
  free <- !is.na(asc) & !sp$pinned[asc]
  groups <- list()
  if (!sp$outside) {
    mk <- blp_check_targets(d$alt_idx, d$M, as.numeric(d$weights), n_alt, FALSE)$market
    for (g in split(seq_len(n_alt), mk)) if (all(free[g])) {
      groups <- c(groups, .mxl_location_pins(matrix(1, length(g), 1L), asc[g],
                                             numeric(length(g)), sp))
    }
    free[match(vapply(groups, `[[`, 1L, "pivot"), asc)] <- FALSE
  }
  # the rows per alternative: a constant's column has their square root as its
  # norm, up to the situations' first rows
  n_j <- pmax(tabulate(d$alt_idx, n_alt), 1L)[free]
  ab <- .mxl_absorbed(d, summ, zcol, sp$outside, !free)
  null <- rbind(ab$t, -ab$q[free, , drop = FALSE] %*% ab$t * sqrt(n_j))
  list(null = if (ncol(null)) qr.Q(qr(null)) else null, cand = c(par, asc[free]),
       lscale = c(summ$lscale[zcol], log(n_j) / 2), groups = groups)
}

#' What the two moments of the utility differences leave undetermined
#'
#' Before the draws (`run_mxlogit()`): which changes of the free parameters
#' (those not pinned by `lower == upper`) leave the location and the
#' covariance of every unit's utility differences as they are.
#'
#' **Location.** It is linear in the fixed coefficients, the random
#' coefficients' means (exp(mu), for a log-normal one) and the constants, so
#' pooling the units loses nothing: the null space of the design's unit-norm
#' columns (`.mxl_within_summary()`), with one pin per direction
#' (`.mxl_location_pins()`). Along such a direction the likelihood is exactly
#' flat, simulated or not, whatever the distributions. Above `max_asc`
#' constants, these are left out of the summary, and the links between
#' alternatives stand in for them (`.mxl_constants_null()`).
#'
#' **Spread.** What the units leave undetermined of the random coefficients'
#' covariance (`.mxl_spread_null()`).
#'
#' @param d The prepared `input_data`.
#' @param rc_dist,rc_mean The fit's arguments (`rc_dist` resolved).
#' @param lower,upper The normalized bounds.
#' @param param_names,param_map The fit's names and map.
#' @param max_asc The most constants in the joint summary.
#' @param solved Whether `concentrate_out_asc` solves the constants.
#' @returns List: `sp` (the specification), `zero` (the parameters of a
#'   column of zeros, with an outside option) and `zero_col` (its name, for
#'   each), `location` (the directions, as `.mxl_location_pins()` returns
#'   them), `.mxl_spread_null()`'s elements, `fixes` (`.mxl_spread_fixes()`'s,
#'   where a spread direction is flat), `sigma_lscale` (the logarithms of the
#'   scales of Sigma's rows: a natural change is the change over both) and
#'   `units`.
#' @noRd
.mxl_identification <- function(d, rc_dist, rc_mean, lower, upper, param_names,
                                param_map, max_asc = 64L, solved = FALSE) {
  sp <- .mxl_ident_spec(d, rc_dist, rc_mean, lower, upper, param_names, param_map, solved)
  n_alt <- nrow(d$alt_mapping) - sp$outside
  joint_asc <- sp$n_asc > 0L && sp$n_asc <= max_asc
  # the kernels' constants: alternative k's is k's with an outside option,
  # k - 1's without (alternative 1 is the reference)
  asc_codes <- if (sp$outside) seq_len(sp$n_asc) else seq_len(sp$n_asc) + 1L
  summ <- .mxl_within_summary(d$X, d$W, d$alt_idx, d$M, sp$outside,
                              if (joint_asc) asc_codes, n_alt)
  wc <- summ$cols$w
  # a column of zeros enters no utility (without an outside option it is one
  # more column that is constant within situations)
  empty <- sp$outside & summ$allzero

  # --- location
  zcol <- rep(NA_integer_, length(param_names))
  zcol[sp$idx$beta] <- summ$cols$x
  if (joint_asc) zcol[sp$idx$asc] <- summ$cols$a
  if (sp$rc_mean) zcol[sp$idx$mu] <- wc
  loc <- which(!is.na(zcol) & !sp$pinned)
  zero <- loc[empty[zcol[loc]]]
  loc <- setdiff(loc, zero)
  # the null space of location parameters' columns, each asked for once
  asked <- list()
  null_of <- function(par, z) {
    key <- paste(c("at", par, z), collapse = " ")
    if (is.null(asked[[key]])) {
      asked[[key]] <<- if (joint_asc || !sp$n_asc) {
        list(null = .null_space(summ$R[, z, drop = FALSE]), cand = par,
             lscale = summ$lscale[z], groups = list())
      } else {
        .mxl_constants_null(d, sp, summ, n_alt, asc_codes, par, z)
      }
    }
    asked[[key]]
  }
  at <- null_of(loc, zcol[loc])
  location <- c(.mxl_location_pins(at$null, at$cand, at$lscale, sp), at$groups)

  # --- spread
  logn <- sp$rc_dist == 1L
  law <- NULL
  alt <- if (nrow(d$W) != nrow(d$X)) d$alt_idx
  ctx <- list(d = d, alt = alt, summ = summ, loc = loc, zcol = zcol, null_of = null_of,
              lrms = summ$lscale[wc] - log(max(nrow(d$X), 1)) / 2,
              law = function() {
                if (is.null(law)) {
                  law <<- .mxl_lognormal_rows(d$W, d$M, d$Ti, sp$outside, summ$s1[wc],
                                              summ$cn[wc], logn, alt)
                }
                law
              })
  # a column of zeros is out of the model, with its coefficient's covariances
  left <- empty[wc]
  ch <- .chol_entries(sp)
  gone <- which((left[ch$k] | left[ch$j]) & !ch$pinned)
  spread <- .mxl_spread_null(ctx, sp, left)
  c(list(sp = sp, zero = c(zero, sp$idx$L[gone]),
         zero_col = c(c(sp$x_names, if (joint_asc) param_names[sp$idx$asc],
                        sp$w_names)[zcol[zero]],
                      sp$w_names[ifelse(left[ch$k], ch$k, ch$j)[gone]]),
         location = location, sigma_lscale = ifelse(logn, 0, summ$lscale[wc]),
         units = if (is.null(d$Ti)) length(d$M) else length(d$Ti)),
    spread, list(fixes = if (spread$n_spread) .mxl_spread_fixes(ctx, sp, left, spread)))
}

#' What the units leave undetermined of the random coefficients' spread
#'
#' The covariance's derivatives in the Cholesky factor's free entries at a
#' generic point (`.mxl_spread_point()`), on what the units reveal
#' (`.mxl_spread_walk()`), and, for log-normal coefficients, whose means
#' depend on their spreads, on what the location says beyond the free
#' location parameters. The walk stops once it reaches the rank that the
#' pooled design would give, which no later unit can exceed, so an identified
#' model reads only the units that identify it.
#'
#' For normal coefficients the two moments are each unit's law, so the
#' likelihood is flat along the null space. For log-normal ones they are not:
#' the likelihood is flat along the directions of the null space that move
#' nothing else of what the units' laws take from Sigma
#' (`.mxl_lognormal_rows()`), and the rest of the null space rests on the
#' log-normal's shape. The split is of the space, not of a basis of it, whose
#' vectors depend on the columns' order.
#'
#' A point's rank can fall short of the generic one, never exceed it: one that
#' lies, by accident, within the tolerance of a special value counts a
#' direction too many. So where one point leaves something undetermined a
#' second one is tried, with the pins at another ratio to the free entries,
#' and the one with fewer flat directions counts.
#'
#' Most flat directions change Sigma in a combination that no unit reveals.
#' Others leave Sigma as it is: with a diagonal entry of L pinned at a
#' negligible value, the entries below it trade off with the rest of their
#' rows.
#'
#' @param ctx List: `d` (the prepared `input_data`), `alt` (as for
#'   `.walk_units()`), `summ` (`.mxl_within_summary()`'s list), `loc` (the
#'   free location parameters),
#'   `zcol` (each parameter's column in `summ`), `null_of()` (their null
#'   space), `lrms` (as for `.mxl_spread_point()`) and `law()`
#'   (`.mxl_lognormal_rows()`'s matrix).
#' @param sp The specification.
#' @param left The columns of `W` that are out of the model.
#' @param points The most points to try.
#' @returns List: `n_spread` (the number of flat directions); `spread` (where
#'   one or two of them change Sigma, its change along each, in columns, as
#'   `.mxl_sigma_moves()` returns it) and `n_sigma` (the number of these);
#'   `loose` (the Cholesky parameters that the others move) and `off` (the
#'   columns of `W` whose pinned diagonal entries let them); `par` and `flat`
#'   (the free Cholesky parameters, and the flat directions over them);
#'   `shape` (the parameters that rest on a log-normal's shape); `wcols_drop`
#'   (`W`'s columns that depend on others within situations) and `units_read`.
#' @noRd
.mxl_spread_null <- function(ctx, sp, left, points = 2L) {
  d <- ctx$d
  summ <- ctx$summ
  wc <- summ$cols$w
  K <- sp$K_w
  logn <- sp$rc_dist == 1L
  loc <- setdiff(ctx$loc, sp$idx$mu[left])
  Rw <- summ$R[, wc, drop = FALSE]
  Qw <- .span_basis(Rw, rows = TRUE)
  find <- function(off, cap) {
    pt <- .mxl_spread_point(sp, ctx$lrms, left, off, cap)
    B <- matrix(0, length(pt$par), 0L)
    x <- list(pt = pt, null = B, read = 0L, m = unique(pt$k[pt$dmean != 0]))
    if (!nrow(B)) return(x)
    # the log-normal means that move with their spreads, each a location
    # effect on its column: the location reveals what the free location
    # parameters cannot absorb, which is orthogonal to the means' part of the
    # null space of them all
    if (length(x$m)) {
      own <- seq_along(x$m)
      x$with_m <- ctx$null_of(c(rep(NA_integer_, length(own)), loc),
                              c(wc[x$m], ctx$zcol[loc]))
      x$absorbed <- x$with_m$null[own, , drop = FALSE]
      on <- which(pt$dmean != 0)
      x$dm <- matrix(0, length(own), length(pt$par))
      x$dm[cbind(match(pt$k[on], x$m), on)] <- pt$dmean[on]
      B <- .grow_basis(B, crossprod(.complement(.span_basis(x$absorbed)), x$dm))
    }
    walk <- .mxl_spread_walk(d$W, d$M, d$Ti, sp$outside, summ$s1[wc], summ$cn[wc],
                             pt$rows_of, B,
                             .mxl_pooled_rank(Qw, pt$rows_of, B, pt$whole), pt$whole,
                             ctx$alt)
    x$null <- .complement(walk$B)
    x$read <- walk$read
    x$moved <- .mxl_sigma_moves(x$null, pt)
    # of the null space, what leaves the units' laws as they are
    x$flat <- if (ncol(x$null) && any(logn & !left)) {
      .null_space(ctx$law() %*% x$moved, 1e-6)
    } else {
      diag(ncol(x$null))
    }
    x
  }
  x <- find(307L, 1e4)
  read <- x$read
  if (ncol(x$null) && points > 1L) {
    y <- find(1009L, 1)
    read <- max(read, y$read)
    fewer <- c(ncol(y$flat) - ncol(x$flat), ncol(y$null) - ncol(x$null))
    if (fewer[1L] < 0L || (fewer[1L] == 0L && fewer[2L] < 0L)) x <- y
  }
  pt <- x$pt
  null <- x$null
  out <- list(n_spread = 0L, spread = NULL, n_sigma = 0L, loose = integer(),
              off = integer(), par = pt$par, flat = null, shape = integer(),
              wcols_drop = integer(), units_read = read)
  if (!ncol(null)) return(out)
  moves <- function(x) rowSums(x^2) > 1e-12
  if (!ncol(x$flat)) {
    # with the location parameters that make up for the means' moves
    out$shape <- pt$par[moves(null)]
    if (length(x$m) && ncol(x$absorbed)) {
      t <- qr.coef(qr(x$absorbed), x$dm %*% null)
      t[is.na(t)] <- 0
      own <- seq_along(x$m)
      out$shape <- c(out$shape, x$with_m$cand[-own][
        moves(x$with_m$null[-own, , drop = FALSE] %*% t)])
    }
    out$shape <- sort(out$shape)
    return(out)
  }
  null <- null %*% x$flat
  moved <- x$moved %*% x$flat
  out$flat <- null
  out$n_spread <- ncol(null)
  S <- .span_basis(moved, tol = 1e-6)
  out$n_sigma <- ncol(S)
  if (ncol(S)) {
    # one or two are written out: combinations of Sigma's entries, the later
    # entries first
    if (ncol(S) <= 2L) {
      out$spread <- matrix(unlist(lapply(.mxl_flat_directions(S, rev(seq_len(nrow(S)))),
                                         `[[`, "v")), nrow(S))
    }
    # the columns they move that depend on the others of those within
    # situations (LINPACK's choice on the unit-norm columns: later first)
    on <- moves(S)
    on <- sort(unique(c(rep(seq_len(K), seq_len(K))[on], sequence(seq_len(K))[on])))
    wq <- if (nrow(Rw)) qr(Rw[, on, drop = FALSE], tol = 1e-7) else list(rank = 0L, pivot = seq_along(on))
    out$wcols_drop <- sort(on[wq$pivot[seq_along(on) > wq$rank]])
  }
  still <- .null_space(moved, 1e-6)
  if (ncol(still)) {
    on <- moves(null %*% still)
    out$loose <- pt$par[on]
    off <- unique(pt$j[on & pt$k != pt$j])
    ch <- .chol_entries(sp)
    size <- .pin_sizes(sp, ctx$lrms)[match(off, ifelse(ch$k == ch$j, ch$k, NA))]
    out$off <- sort(off[which(size < log(1e-3) | size == min(size, Inf, na.rm = TRUE))])
  }
  out
}

#' The fixes of a covariance that is not identified
#'
#' Those of the usual changes that leave nothing undetermined, each tried:
#' `W`'s columns left out (those that depend on others within situations, and
#' those whose coefficient is pinned at a negligible spread), a diagonal
#' factor, and pins, as many as there are directions: entries of L below the
#' diagonal at 0, those below a negligible diagonal entry first, then spreads.
#'
#' @param ctx,sp,left As for `.mxl_spread_null()`.
#' @param x Its list, for this specification.
#' @param most The most pins to say.
#' @returns List, of those that identify the covariance: `leave` (columns of
#'   `W`), `diagonal` (`TRUE`) and `pins` (parameters).
#' @noRd
.mxl_spread_fixes <- function(ctx, sp, left, x, most = 10L) {
  ch <- .chol_entries(sp)
  ok <- function(sp, left) !.mxl_spread_null(ctx, sp, left, 1L)$n_spread
  fixes <- list()
  size <- .pin_sizes(sp, ctx$lrms)
  nil <- Filter(function(m) isTRUE(all(size[ch$k == m] < log(1e-3))), x$off)
  leave <- sort(union(x$wcols_drop, nil))
  if (length(leave) && ok(sp, replace(left, leave, TRUE))) fixes$leave <- leave
  if (sp$rcc) {
    one <- sp
    one$rcc <- FALSE
    one$idx$L <- sp$idx$L[ch$k == ch$j]
    if (ok(one, left)) fixes$diagonal <- TRUE
  }
  if (x$n_spread > most) return(fixes)
  at <- match(x$par, sp$idx$L)
  below <- ch$k[at] != ch$j[at]
  pri <- order(!below, !ch$j[at] %in% x$off, -seq_along(at))
  pins <- at[.null_pivots(x$flat, pri)]
  if (length(pins) == x$n_spread) {
    one <- sp
    one$pinned[sp$idx$L[pins]] <- TRUE
    # a spread at an effect of order one
    one$pin[sp$idx$L[pins]] <- ifelse(
      ch$k == ch$j, 0.1 - ifelse(sp$rc_dist == 1L, 0.5, ctx$lrms)[ch$k], 0)[pins]
    if (ok(one, left)) fixes$pins <- sort(sp$idx$L[pins])
  }
  fixes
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
#' (i >= j) moves by move_ij / (s_i s_j), scaled so that the largest move is
#' 1. The likelihood is flat along it, and as a combination of Sigma's
#' entries no unit reveals it: a revealed combination r has r . d = 0 along
#' every flat direction d, and this one has d . d > 0. Entries below 1e-6 of
#' the largest are left out, judged on the unit-norm columns, where rounding
#' is even. The ratios are taken in logarithms, so that no product of scales
#' overflows.
#' @param move The direction's change of Sigma_11, Sigma_21, Sigma_22, ...,
#'   on the unit-norm columns (`.mxl_sigma_moves()`).
#' @param lscale The logarithms of Sigma's rows' scales s.
#' @noRd
.ident_sigma_text <- function(move, lscale) {
  K <- length(lscale)
  keep <- abs(move) > 1e-6 * max(abs(move))
  i <- rep(seq_len(K), seq_len(K))[keep]
  j <- sequence(seq_len(K))[keep]
  lc <- log(abs(move[keep])) - lscale[i] - lscale[j]
  cf <- sign(move[keep]) * exp(lc - max(lc))
  if (cf[1L] < 0) cf <- -cf
  mag <- ifelse(abs(abs(cf) - 1) < 1e-3, "",
                paste0(formatC(abs(cf), digits = 2L, format = "g"), " "))
  terms <- paste0(mag, sprintf("Sigma_%d%d", i, j))
  sgn <- ifelse(cf < 0, " - ", " + ")
  paste0(terms[1L], paste0(sgn[-1L], terms[-1L], collapse = ""))
}

#' What the check finds, and the fit's response
#'
#' A location dependence: `"warn"` pins its pivot at 0 (aliased, as `lm()`
#' reports a collinear column) with one warning for all of them, `"stop"`
#' stops. Where a pin at 0 could move the maximum, because of the ranges of
#' the parameters' effects (`.mxl_location_pins()`), the fit stops, saying how
#' to pin one parameter by hand. A lone column of zeros stops, whatever its
#' distribution; so does a spread dependence: a normalization of the
#' covariance can restrict the model, and which one does is the caller's to
#' say. Parameters that rest on a log-normal coefficient's shape pass, with a
#' message. All warnings and errors have class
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
  sp <- chk$sp
  nm <- sp$names
  loc <- chk$location
  if (!length(loc) && !length(chk$zero) && !chk$n_spread && !length(chk$shape)) {
    return(list(pins = integer(), record = NULL))
  }
  pins <- vapply(loc, `[[`, 1L, "pivot")
  # a group of constants that concentrate_out_asc solves: none can be pinned
  conc <- any(pins %in% sp$solved)
  held <- Filter(function(x) x$fixed || length(x$stuck), loc)
  stops <- character()
  for (col in unique(chk$zero_col)) {
    par <- nm[chk$zero[chk$zero_col == col]]
    stops <- c(stops, paste0(
      col, " is zero in every row: it enters no utility, so ",
      .ident_names(par), if (length(par) > 1L) " are" else " is",
      " not identified. Leave it out."))
  }
  if (chk$n_spread) stops <- c(stops, .ident_spread_text(chk, units))
  if (length(loc) && (identical(action, "stop") || conc)) {
    stops <- c(stops, vapply(loc, .ident_location_text, "", sp = sp, pin = FALSE))
    if (conc) {
      stops <- c(stops, paste0(
        "With concentrate_out_asc = \"", concentrate, "\" the constants are ",
        "solved, not bounded, so ", .ident_names(nm[intersect(pins, sp$solved)]),
        " cannot be pinned: fit without concentrate_out_asc."))
    }
  } else if (length(held)) {
    stops <- c(stops, vapply(held, function(x) {
      paste(.ident_location_text(x, sp, pin = FALSE), .ident_held_text(x, sp))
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
  if (length(loc)) {
    .warn_now(warningCondition(paste0(
      paste(vapply(loc, .ident_location_text, "", sp = sp, pin = TRUE),
            collapse = " "),
      " A pinned parameter has no standard error (NA), as lm() reports an ",
      "aliased coefficient; identification = \"stop\" makes this an error."),
      class = "choicer_unidentified_specification"))
  }
  if (length(chk$shape)) {
    message("The utility differences' two moments do not determine ",
            .ident_names(nm[chk$shape], 8L), ": they rest on the log-normal ",
            "distribution's shape, which the likelihood uses. Their standard ",
            "errors say how well it determines them.")
  }
  record <- list(
    pinned = stats::setNames(pins, nm[pins]),
    undetermined = if (length(chk$shape)) nm[chk$shape]
  )
  if (length(loc)) {
    record$aliases <- stats::setNames(
      lapply(loc, function(x) stats::setNames(x$v, nm[x$support])), nm[pins])
  }
  list(pins = pins, record = record)
}

#' A spread dependence, in words
#'
#' @param chk `.mxl_identification()`'s list.
#' @param units What the likelihood units are.
#' @returns The dependence and its fixes.
#' @noRd
.ident_spread_text <- function(chk, units) {
  sp <- chk$sp
  nm <- sp$names
  wn <- sp$w_names
  wd <- chk$wcols_drop
  ch <- .chol_entries(sp)
  are <- function(x, plural, single) if (length(x) > 1L) plural else single
  sigma <- if (chk$n_sigma) {
    paste0(
      "The random coefficients' covariance is not identified: ",
      if (length(wd)) {
        paste0("within every choice situation ", .ident_names(wn[wd]),
               are(wd, " are combinations", " is a combination"),
               " of the other columns of W, so ")
      },
      "no ", units, " reveals ",
      if (is.null(chk$spread)) {
        paste0(chk$n_sigma, " combinations of its entries")
      } else {
        paste0(paste(apply(chk$spread, 2L, .ident_sigma_text, lscale = chk$sigma_lscale),
                     collapse = "; "),
               " (Sigma_<i><j> numbers the columns of W: ",
               paste0(seq_along(wn), " = ", wn, collapse = ", "), ")")
      },
      ", and along ", if (chk$n_sigma > 1L) "them" else "it",
      " the likelihood is flat, but for simulation error.")
  }
  loose <- if (length(chk$loose)) {
    off <- chk$off
    at <- match(off, ifelse(ch$k == ch$j, ch$k, NA))
    paste0(
      "With ", paste0(nm[sp$idx$L[at]], " pinned at ",
                      vapply(ch$pin[at], format, "", digits = 4L), collapse = " and "),
      ", the random coefficient", are(off, "s", ""), " on ", .ident_names(wn[off]),
      are(off, " have", " has"), " a negligible spread of ", are(off, "their", "its"),
      " own, so the likelihood does not tell ", .ident_names(nm[chk$loose]),
      " apart, but for simulation error.")
  }
  fx <- chk$fixes
  # leaving out a column that depends on the others is a normalization where
  # they carry any covariance
  free <- sp$rcc && all(sp$rc_dist == 0L) && !any(ch$pinned)
  below <- fx$pins[(ch$k != ch$j)[match(fx$pins, sp$idx$L)]]
  fixes <- c(
    if (length(fx$leave)) {
      paste0("leave ", .ident_names(wn[fx$leave]), " out of `random_var_cols`",
             if (free) {
               " (a normalization under a full factor)"
             } else if (any(fx$leave %in% chk$off)) {
               " (a column of `covariate_cols` keeps its mean effect)"
             })
    },
    if (isTRUE(fx$diagonal)) "use a diagonal factor (rc_correlation = FALSE)",
    if (length(fx$pins)) {
      spreads <- setdiff(fx$pins, below)
      paste0("pin ", paste(c(
        if (length(below)) paste(paste(nm[below], collapse = ", "), "at 0"),
        if (length(spreads)) {
          paste(paste(nm[spreads], collapse = ", "),
                are(spreads, "at values you choose", "at a value you choose"))
        }), collapse = " and "), " with `lower` and `upper`")
    })
  if (!length(fixes)) {
    fixes <- paste0("give the random coefficients fewer parameters, with fewer columns in ",
                    "`random_var_cols`", if (sp$rcc) ", a diagonal factor",
                    " or more entries of the Cholesky factor pinned")
  }
  paste0(
    paste(c(sigma, loose), collapse = " "),
    " A normalization of the spreads can restrict the model, so the fit leaves it to you. ",
    "Fix: ", paste(fixes, collapse = "; or "), ".")
}

#' Why a location dependence's pin at 0 could move the maximum, in words
#'
#' @param x The direction.
#' @param sp The specification.
#' @returns Two sentences, or three where a log-normal coefficient's shift is
#'   in the direction.
#' @noRd
.ident_held_text <- function(x, sp) {
  nm <- sp$names
  p <- nm[x$pivot]
  finite <- is.finite(sp$lower) | is.finite(sp$upper)
  are <- function(v, plural, single) if (length(v) > 1L) plural else single
  why <- if (x$fixed) {
    paste0("0 is outside ", p, "'s bounds, so it cannot be pinned there")
  } else {
    bounded <- x$stuck[finite[x$stuck]]
    shift <- setdiff(x$stuck, bounded)
    paste0("A pin of ", p, " at 0 could move the fit's maximum: ",
           paste(c(if (length(bounded)) {
             paste0(.ident_names(nm[bounded]), are(bounded, " are", " is"), " bounded")
           }, if (length(shift)) {
             paste0("the log-normal shift", are(shift, "s", ""), " ",
                    .ident_names(sprintf("exp(%s)", nm[shift])),
                    are(shift, " are", " is"), " positive")
           }), collapse = " and "),
           ", so ", are(x$stuck, "they", "it"), " cannot absorb the pin")
  }
  who <- setdiff(x$support, sp$solved)
  logn <- intersect(x$support, sp$idx$mu[sp$rc_dist == 1L])
  paste0(why, ". Pin ", if (length(who) > 1L) paste0("one of ", .ident_names(nm[who])) else "it",
         " yourself (`lower` and `upper` at one value its bounds allow)",
         if (any(finite[x$support])) ", or drop the bounds", ".",
         if (length(logn)) {
           paste0(" A large negative ", paste(nm[logn], collapse = " or "),
                  " makes its shift vanish.")
         })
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
  constant <- x$pivot %in% sp$idx$asc
  if (constant && !length(rest)) {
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
      head, "its column takes one value per alternative",
      if (!sp$outside) " (but for what a situation's alternatives have in common)",
      ", so the constants absorb its mean effect. That effect is recovered by projecting the ",
      "estimated constants on the column (with instruments if it is ",
      "endogenous; see vignette(\"mxl\")); use_asc = FALSE would identify it ",
      "only by assuming the constants zero, a restriction to test, not a fix."))
  }
  many <- length(rest) + (length(asc) > 0L) > 1L
  paste0(
    head, if (sp$outside) "in every row" else "within every choice situation",
    if (constant) " its alternative's indicator" else " its column",
    " is a combination of the column", if (many) "s", " of ",
    .ident_names(nm[rest]),
    if (length(asc)) paste0(" and of the ", if (constant) "other ", "constants"), ", so ",
    if (many) "those coefficients absorb" else "that coefficient absorbs",
    if (logn && pin) " the rest of", " its effect.")
}

#' The `identification_control` settings
#'
#' `max_asc` (64, a whole number >= 0): the most constants the check's joint
#' summary includes. Above it, `.mxl_constants_null()` finds what they absorb,
#' and a singular information's flat directions are not named.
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

#' Move a point to the check's pins along the flat directions
#'
#' Each pin's natural effect goes to its value (0, or exp(0) = 1 for a
#' log-normal coefficient's mean) and the parameters that absorb it move by
#' what the direction says, so that no utility difference changes. A shift
#' that would not be positive, which only a point outside the pin's own
#' bounds can ask for, stays where it is.
#' @param theta The point.
#' @param aliases `fit$identification$aliases`.
#' @param param_names The parameters' names.
#' @param shifts The positions of the log-normal coefficients' means.
#' @returns `theta` with the pins at 0; `theta` itself where they are.
#' @noRd
.mxl_to_pins <- function(theta, aliases, param_names, shifts) {
  pins <- match(names(aliases), param_names)
  if (isTRUE(all(theta[pins] == 0))) return(theta)
  from <- theta
  from[shifts] <- exp(theta[shifts])
  to <- from
  for (k in seq_along(pins)) {
    at <- match(names(aliases[[k]]), param_names)
    to[at] <- to[at] + ((pins[k] %in% shifts) - from[[pins[k]]]) * aliases[[k]]
  }
  on <- is.finite(to) & to != from & !(seq_along(to) %in% shifts & to <= 0)
  theta[on] <- ifelse(seq_along(to) %in% shifts, log(pmax(to, 0)), to)[on]
  theta[pins] <- 0
  theta
}

#' The flat directions that move a parameter of a fit with the check's pins
#'
#' `fit$identification$aliases`, one per pin: the changes of the natural
#' effects along which the likelihood is flat. A coefficient that one of them
#' moves has no value of its own, the pinned one or those that absorb it. A
#' direction of constants alone is not counted: its pin sets a group of
#' alternatives' level as the reference alternative's does the others', and
#' the group's constants are measured from it.
#' @param object A `choicer_mxl` fit.
#' @param idx The parameter's position.
#' @returns The directions, a list.
#' @noRd
.aliases_of <- function(object, idx) {
  nm <- names(object$coefficients)
  Filter(function(v) {
    nm[idx] %in% names(v) && !all(names(v) %in% nm[object$param_map$asc])
  }, object$identification$aliases)
}

#' That a coefficient has no value of its own, in words
#'
#' @param object,idx As for `.aliases_of()` (`idx` empty: no such parameter).
#' @returns NULL where no flat direction moves it, or a clause.
#' @noRd
.alias_text <- function(object, idx) {
  dirs <- if (length(idx)) .aliases_of(object, idx)
  if (!length(dirs)) return(NULL)
  name <- names(object$coefficients)[idx]
  with <- setdiff(unlist(lapply(dirs, names)), name)
  paste0(name, " is ",
         if (length(with)) {
           paste0("identified only jointly with ", .ident_names(with))
         } else {
           "not identified"
         },
         " (fit$identification$aliases; the fit pinned ",
         .ident_names(names(dirs)), " at 0)")
}

#' Warn where a coefficient has no value of its own
#'
#' @param object,idx As for `.alias_text()`.
#' @param what What was computed from it.
#' @returns NULL, invisibly.
#' @noRd
.warn_alias <- function(object, idx, what) {
  alias <- .alias_text(object, idx)
  if (!is.null(alias)) {
    warning(warningCondition(paste0(
      alias, ", so these ", what, " are those of one of many coefficients ",
      "that the likelihood cannot tell apart."),
      class = "choicer_unidentified_specification"))
  }
  invisible(NULL)
}

#' Warn where predictions on new data depend on the check's pins
#'
#' Along a flat direction the estimation data's utilities move by one amount
#' in each choice situation (by none, with an outside option), so no
#' probability there depends on the pin. New data need not keep the
#' dependence: a counterfactual that changes x and leaves x + age as it was,
#' or a characteristic whose mean effect is in the constants, or that puts
#' together alternatives that never shared a situation, predicts from one of
#' many coefficients that fit the estimation data alike.
#' @param object A fit.
#' @param d The new data, as `resolve_predict_newdata()` returns them.
#' @returns NULL, invisibly.
#' @noRd
.warn_newdata_aliases <- function(object, d) {
  dirs <- object$identification$aliases
  if (!length(dirs)) return(invisible(NULL))
  pm <- object$param_map
  within <- !object$include_outside_option
  first <- if (within) rep.int(cumsum(d$M) - d$M + 1L, d$M)
  broken <- vapply(dirs, function(v) {
    at <- match(names(v), names(object$coefficients))
    moves <- c(
      lapply(which(at %in% pm$beta), function(i) d$X[, match(at[i], pm$beta)] * v[[i]]),
      lapply(which(at %in% pm$mu), function(i) d$W[, match(at[i], pm$mu)] * v[[i]]))
    if (within) moves <- lapply(moves, function(z) z - z[first])
    # a constant is its alternative's; without an outside option alternative
    # 1 has none
    a <- at %in% pm$asc
    level <- numeric(length(pm$asc) + within)
    level[match(at[a], pm$asc) + within] <- v[a]
    consts <- if (any(a)) level[d$alt_idx] - (if (within) level[d$alt_idx[first]] else 0) else 0
    size <- max(abs(v[a]), vapply(moves, function(z) max(abs(z)), 0))
    isTRUE(max(abs(Reduce(`+`, moves, consts))) > 1e-5 * size)
  }, NA)
  if (any(broken)) {
    warning(warningCondition(paste0(
      "`newdata` breaks the dependence", if (sum(broken) > 1L) "s",
      " for which the fit pinned ", .ident_names(names(dirs)[broken]),
      " at 0 (fit$identification$aliases). The estimation data fit any other ",
      "value as well, but these predictions change with it."),
      class = "choicer_unidentified_specification"))
  }
  invisible(NULL)
}

#' Stop where a price's coefficient has no value of its own
#'
#' @param object A fit.
#' @param idx The price's position.
#' @param what The quantity in its units.
#' @returns NULL, invisibly.
#' @noRd
.need_price <- function(object, idx, what) {
  alias <- .alias_text(object, idx)
  if (!is.null(alias)) {
    constants <- names(object$coefficients)[object$param_map$asc]
    held <- any(unlist(lapply(.aliases_of(object, idx), names)) %in% constants)
    stop(alias, ", so ", what, " in its units is undefined. ", if (held) {
      paste0("Its effect is in the constants: a projection of them on the ",
             "column recovers it (vignette(\"mxl\")).")
    } else {
      "Leave the redundant column out of the model to define it."
    }, call. = FALSE)
  }
  invisible(NULL)
}

#' Say that the constants hold a pinned column's effect
#'
#' @param object A fit.
#' @returns NULL, invisibly.
#' @noRd
.note_constants <- function(object) {
  constants <- names(object$coefficients)[object$param_map$asc]
  held <- vapply(object$identification$aliases, function(v) {
    any(names(v) %in% constants) && !all(names(v) %in% constants)
  }, NA)
  if (any(held)) {
    pins <- names(object$identification$aliases)[held]
    message("The constants include the effect", if (length(pins) > 1L) "s", " of ",
            .ident_names(pins), ", which the fit pinned at 0 ",
            "(fit$identification$aliases).")
  }
  invisible(NULL)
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
