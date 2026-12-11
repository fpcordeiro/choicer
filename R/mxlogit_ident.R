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

#' The rounding that the check allows a dependence
#'
#' A design's values are known to about 2^-53 of themselves, so a column's
#' differences within situations are known to about 2^-52 of the values they
#' come from. 64 units of 2^-52 leave room for the few operations that compute
#' a column and for the check's own factorizations; `p` columns, or levels
#' summed along `depth` links between alternatives (`.mxl_levels()`), can
#' lose more.
#' @param p The columns.
#' @param depth The most links a level adds up.
#' @noRd
.ident_tau <- function(p = 0L, depth = 0L) .Machine$double.eps * max(64, p, 4 * depth)

#' Multiply by powers of two
#'
#' In two steps, so that a power beyond the doubles' range does not overflow
#' when the product is in it.
#' @param x Numbers.
#' @param e Whole numbers, the powers.
#' @noRd
.times_pow2 <- function(x, e) {
  h <- e %/% 2
  x * 2^h * 2^(e - h)
}

#' The within summary of a design: its R factor, by row chunks
#'
#' The R factor of the columns `[X W]`, each scaled by a power of two at or
#' above its largest magnitude, then taken less its choice situation's first
#' row (not with an outside option, where the inside rows' levels are the
#' utility differences): the rows span the centered rows' space, and a column
#' that takes one value in a situation is exactly zero there. Chunks are cut
#' at situation boundaries. A chunk that raises a column's scale rescales the
#' running R's column by the ratio, a power of two (exact). The R factor
#' carries the Gram matrix of the scaled, differenced columns; their norms
#' are its columns' (`cn`), and divided by them the columns have unit norm.
#'
#' A scaled value is known to about 2^-53 of itself, so a column's
#' differences are known to `.ident_tau()` times the norm `lev` of the values
#' they come from (each row's and its situation's first row's). A column whose
#' differences are within that takes one value within situations but for
#' rounding (`quiet`): its R column is zero.
#'
#' @param X,W The design matrices (`W` may have no columns, or a row per
#'   alternative instead of `X`'s rows, as the kernels take it).
#' @param alt_idx,M The preparation's alternative codes and situation sizes.
#' @param outside Whether the model has an outside option.
#' @param rows Target rows per chunk.
#' @param n_alt The number of inside alternatives, to count without an
#'   outside option the situations whose first row is each one's: an
#'   alternative's level enters the differences of its own rows that are not
#'   first, and of the other rows of the situations whose first row is its
#'   (`.mxl_location_space()`). 0 counts nothing.
#' @returns List: `R` (the R factor with unit-norm columns), `s1` (each
#'   column's power of two), `cn` (its norm after scaling and differencing, 1
#'   where it is zero or quiet), `lam` (`lev / cn`, 1 where the column is zero
#'   or quiet: the unit-norm column's own rounding is `.ident_tau()` times
#'   it), `allzero` (`TRUE` for a column of zeros), `quiet`, `div` (what a
#'   walk divides a scaled column by: `cn`, `Inf` where quiet), `lscale` (the
#'   logarithm of `s1 * cn`, which can overflow: a natural coefficient times
#'   `s1 * cn` is the unit-norm column's), `cols` (the blocks' positions:
#'   `x`, `w`) and, where counted, `first_alts`: along the alternatives, the
#'   situations whose first row is the alternative's (`first`) and their
#'   other rows (`rest`), as doubles (a count of rows can pass 2^31).
#' @noRd
.mxl_within_summary <- function(X, W, alt_idx, M, outside, rows = NULL, n_alt = 0L) {
  K_x <- ncol(X)
  K_w <- ncol(W)
  p <- K_x + K_w
  if (is.null(rows)) rows <- .chunk_rows(p)
  N <- length(M)
  per <- max(1L, floor(rows * N / max(nrow(X), 1L)))
  by_alt <- nrow(W) != nrow(X)
  s <- numeric(p)
  lev2 <- numeric(p)
  count <- n_alt > 0L && !outside
  fcount <- frest <- numeric(n_alt)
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
    Z <- cbind(X[r, , drop = FALSE], W[if (by_alt) alt_idx[r] else r, , drop = FALSE])
    s_new <- pmax(s, .pow2_ceiling(apply(abs(Z), 2L, max)))
    ratio <- ifelse(s > 0, s / s_new, 1)
    if (!is.null(R)) R <- R * rep(ratio, each = nrow(R))
    lev2 <- lev2 * ratio^2
    s <- s_new
    d <- s
    d[d == 0] <- 1
    Z <- Z / rep(d, each = nr)
    lev2 <- lev2 + colSums(Z^2)
    if (!outside) {
      # a difference's values: its row's and its situation's first row's
      first <- cumsum(Mc) - Mc + 1
      if (count) {
        fa <- alt_idx[r[first]]
        fcount <- fcount + tabulate(fa, n_alt)
        frest <- frest + tabulate(rep.int(fa, Mc - 1L), n_alt)
      }
      lev2 <- lev2 + colSums(Z[first, , drop = FALSE]^2 * (Mc - 2))
      Z <- Z - Z[rep.int(first, Mc), , drop = FALSE]
    }
    q <- qr(rbind(R, Z), LAPACK = TRUE)
    R <- qr.R(q)[, order(q$pivot), drop = FALSE]
    rm(Z, q)
    collect()
  }
  if (is.null(R)) R <- matrix(0, 0L, p)
  allzero <- s == 0
  s[allzero] <- 1
  cn <- sqrt(colSums(R^2))
  quiet <- !allzero & !(cn > .ident_tau() * sqrt(lev2))
  R[, quiet] <- 0
  cn[!(cn > 0) | quiet] <- 1
  list(R = R / rep(cn, each = nrow(R)), s1 = s, cn = cn,
       lam = ifelse(allzero | quiet, 1, sqrt(lev2) / cn), allzero = allzero,
       quiet = quiet, div = ifelse(quiet, Inf, cn), lscale = log(s) + log(cn),
       cols = list(x = seq_len(K_x), w = K_x + seq_len(K_w)),
       first_alts = if (count) list(first = fcount, rest = frest))
}

# --- Bases and null spaces ----------------------------------------------------
#
# Two tolerances. The check's verdicts, a location dependence or a unit's
# rank for the spread, count as exact only what rounding can account for
# (`.ident_tau()` times the magnitudes that the design's differences come
# from: `.ident_null()`, `.unit_bases()`). Elsewhere 1e-7, the levels QR's:
# the preparation's rules, the candidates for that test and the near
# dependences, between the two, which warn and stay free; and what is left of
# a column, a row or a direction after the others counts only above 1e-7 of
# its own size. A direction found at that size is known to about 1e-9 (the
# rounding error over it), so what rounding leaves of later rows stays well
# below it.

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

#' The directions that a factor leaves within rounding
#'
#' The directions u with ||R u|| <= tau ||lam * u||: R's columns' own rounding
#' is `tau * lam` (`.mxl_within_summary()`), so these are the dependences
#' that rounding can account for, the generalized singular vectors of the
#' pair (R, diag(lam)) at or below `tau`.
#' @param R A factor with a column per coordinate.
#' @param lam The columns' rounding weights.
#' @param tau The tolerance (`.ident_tau()`).
#' @returns An orthonormal basis, in columns.
#' @noRd
.ident_null <- function(R, lam, tau) {
  p <- ncol(R)
  if (!p) return(matrix(0, 0L, 0L))
  A <- R / rep(lam, each = nrow(R))
  if (!nrow(A)) A <- matrix(0, 1L, p)
  sv <- svd(A, nu = 0L, nv = p)
  d <- c(sv$d, numeric(p - length(sv$d)))
  U <- sv$v[, d <= tau, drop = FALSE] / lam
  if (ncol(U)) qr.Q(qr(U)) else U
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
#' @param f A function of a block's rows, of its units' numbers of rows
#'   (units without any included) and, with `mags`, of the magnitudes that
#'   the rows' entries are differences of (their rounding is
#'   `.Machine$double.eps` times these), `TRUE` to stop.
#' @param alt Where `W` has a row per alternative, the rows' alternatives.
#' @param mags Whether `f` takes the magnitudes: they cost a block's rows
#'   again, so a walk that does not read them does not form them.
#' @returns The number of units read.
#' @noRd
.walk_units <- function(W, M, Ti, outside, s1, cn, f, alt = NULL, mags = FALSE) {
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
      Zf <- Z[rep.int(first, Mc), , drop = FALSE]
      if (mags) lev <- (abs(Z) + abs(Zf))[-first, , drop = FALSE]
      Z <- (Z - Zf)[-first, , drop = FALSE]
      Zf <- NULL
      size <- size - Tc
    } else if (mags) {
      lev <- abs(Z)
    }
    Z <- Z / rep(cn, each = nrow(Z))
    done <- if (mags) f(Z, size, lev / rep(cn, each = nrow(lev))) else f(Z, size)
    Z <- lev <- NULL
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
#' where that norm is at most `tol` times its first, or, given the
#' magnitudes that its rows are differences of (`lev`), where it is within
#' what their rounding can leave (`.ident_tau()` times their norm): rounding
#' leaves about 1e-16 of a row that depends on the others.
#' @param Z The units' rows, unit by unit.
#' @param m The number of rows per unit.
#' @param tol The relative tolerance of a unit's rank.
#' @param lev NULL, or the magnitudes, as `.walk_units()` gives them.
#' @returns List: `Q` (the vectors: per step, a row per unit, zero for those
#'   that stopped) and `rank` (per unit).
#' @noRd
.unit_bases <- function(Z, m, tol = 1e-7, lev = NULL) {
  n <- nrow(Z) / m
  u <- rep(seq_len(n), each = m)
  steps <- min(m, ncol(Z))
  q <- list()
  rank <- integer(n)
  if (!is.null(lev)) {
    # each unit's m rows are consecutive: a column each
    floor <- .ident_tau(max(ncol(Z), m)) * sqrt(colSums(matrix(rowSums(lev^2), m)))
  }
  for (s in seq_len(steps)) {
    ss <- matrix(rowSums(Z^2), m)
    at <- max.col(t(ss), ties.method = "first") + m * (seq_len(n) - 1)
    len <- sqrt(ss[at])
    if (s == 1L) least <- if (is.null(lev)) tol * len else floor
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
#' @param exact Whether a unit's rank counts every direction beyond its
#'   rounding (the fit's check), or those beyond 1e-7 of its rows (the
#'   preparation's rule (b), as its levels QR).
#' @param span With `exact`, an orthonormal basis of the pooled rows' space
#'   but for rounding (`.mxl_w_within()`): the units are read within it, so
#'   that no unit reveals a direction that the pooled rows leave to rounding.
#' @returns List: `B` (an orthonormal basis of the rows, in columns) and
#'   `read` (the units read).
#' @noRd
.mxl_spread_walk <- function(W, M, Ti, outside, s1, cn, rows_of, B, target, whole,
                             alt = NULL, exact = FALSE, span = NULL) {
  if (ncol(B) >= target) return(list(B = B, read = 0L))
  P <- if (exact && !is.null(span) && ncol(span) < nrow(span)) tcrossprod(span)
  read <- .walk_units(W, M, Ti, outside, s1, cn, function(Z, size, lev = NULL) {
    if (!is.null(P)) Z <- Z %*% P
    for (m in unique(size[size > 0])) {
      ub <- .unit_bases(.size_rows(Z, size, m), m,
                        lev = if (exact) .size_rows(lev, size, m))
      B <<- if (whole && any(ub$rank == ncol(Z))) {
        diag(nrow(B))
      } else {
        .add_forms(B, ub$Q, length(ub$rank), rows_of, target)
      }
      if (ncol(B) >= target) return(TRUE)
    }
    FALSE
  }, alt, mags = exact)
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
#' within it by more than their rounding, `.unit_bases()`). Their law
#' depends on Sigma through its entries on c_l, the covariances D_n Sigma_nl,
#' and the covariance of D_n c_n, which their two moments give. This is the
#' first two, over all the units, as linear functions of Sigma's entries:
#' some of Sigma's entries, and some combinations of others. Each such
#' function reads a few entries, so the rows are never formed as a matrix
#' over all K (K + 1) / 2 entries (K^4 / 4 doubles at most): the function
#' returned picks the entries of the changes it is given.
#' @param W,M,Ti,outside,s1,cn,alt As for `.walk_units()`.
#' @param logn Which coefficients are log-normal.
#' @returns A function of a matrix of changes of Sigma, a row per entry in
#'   `.mxl_sigma_moves()`'s order, that returns the rows' changes along them:
#'   a row per function and a column per change.
#' @noRd
.mxl_lognormal_rows <- function(W, M, Ti, outside, s1, cn, logn, alt = NULL) {
  K <- ncol(W)
  l <- which(logn)
  n <- which(!logn)
  both <- matrix(FALSE, length(l), length(l))
  spans <- rep(list(matrix(0, length(n), 0L)), length(l))
  .walk_units(W, M, Ti, outside, s1, cn, function(Z, size, lev) {
    for (m in unique(size[size > 0])) {
      Zm <- .size_rows(Z, size, m)
      Lm <- .size_rows(lev, size, m)
      # each unit's m rows are consecutive: per unit, the sums down them
      per_unit <- function(A) matrix(colSums(matrix(A, m)), nrow(A) / m)
      on <- per_unit(Zm[, l, drop = FALSE]^2) >
        .ident_tau(max(K, m))^2 * per_unit(Lm[, l, drop = FALSE]^2)
      both <<- both | crossprod(on + 0) > 0
      if (!length(n)) next
      Q <- .unit_bases(Zm[, n, drop = FALSE], m, lev = Lm[, n, drop = FALSE])$Q
      for (i in seq_along(l)) if (ncol(spans[[i]]) < length(n)) {
        spans[[i]] <<- .grow_basis(spans[[i]], Q[rep_len(on[, i], nrow(Q)), , drop = FALSE])
      }
    }
    all(both) && all(vapply(spans, ncol, 1L) == length(n))
  }, alt, mags = TRUE)
  # Sigma_ij (i >= j) is entry i (i - 1) / 2 + j
  at <- function(i, j) pmax(i, j) * (pmax(i, j) - 1) / 2 + pmin(i, j)
  pairs <- which(both & lower.tri(both, TRUE), arr.ind = TRUE)
  pick <- at(l[pairs[, 1L]], l[pairs[, 2L]])
  cross <- lapply(l, function(k) at(n, k))
  function(moved) {
    stopifnot(nrow(moved) == K * (K + 1) / 2)
    do.call(rbind, c(list(moved[pick, , drop = FALSE]), lapply(seq_along(l), function(i) {
      crossprod(spans[[i]], moved[cross[[i]], , drop = FALSE])
    })))
  }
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
  phi <- t(.mxl_spread_walk(W, M, Ti, outside, summ$s1, summ$div, rows_of, B,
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
#' has. Every parameter that the direction moves must pass, however little it
#' moves it (`.ident_settle()`).
#'
#' The pivots come in this order: a parameter with a finite end of its range
#' that allows 0 (others must be able to absorb its pin, and an unbounded one
#' always can), an unbounded one, then those that cannot be pinned at 0, whose
#' bounds exclude it or that `concentrate_out_asc` solves; within each,
#' `.mxl_pivot_priority()`'s. A pivot moves the directions by more than 1e-3
#' of what the most moved parameter does, where one can: a smaller one
#' normalizes them badly. Where one of those pins would restrict the fit,
#' other sets of pivots are tried, in that order, for one whose pins all
#' pass: among the directions that share a parameter, directly or through
#' others, and among their first parameters where these have more than 5000
#' sets; then sets whose pivots move by down to 1e-12 of the most, each
#' pivot needed (`.ident_settle()`).
#'
#' @param sx `.mxl_location_space()`'s list.
#' @param sp The specification.
#' @returns List of directions, as `.mxl_alias()` returns them.
#' @noRd
.mxl_location_pins <- function(sx, sp) {
  null <- sx$null
  d <- ncol(null)
  if (!d) return(list())
  cand <- sx$cand
  lo <- sp$lower[cand]
  up <- sp$upper[cand]
  low_end <- is.finite(lo) | cand %in% sp$idx$mu[sp$rc_dist == 1L]
  up_end <- is.finite(up)
  can0 <- lo <= 0 & up >= 0 & !cand %in% sp$solved
  pri <- order(!can0, !(low_end | up_end), match(cand, sp$priority))
  stuck <- function(v, on, piv) {
    a <- setdiff(on, piv)
    at_low <- lo[piv] == 0
    at_up <- up[piv] == 0
    rises <- !((at_low & v[a] > 0) | (at_up & v[a] < 0))
    falls <- !((at_low & v[a] < 0) | (at_up & v[a] > 0))
    a[(up_end[a] & rises) | (low_end[a] & falls)]
  }
  # the directions of a core basis with these pivots
  pins_at <- function(core, piv) {
    D <- core %*% solve(sx$full(core)[piv, , drop = FALSE])
    lapply(seq_along(piv), function(k) {
      s <- .ident_settle(sx$ex, D[, k], piv[k], piv[-k])
      list(piv = piv[k], v = s$v, on = s$on, ok = s$ok, core = D[, k],
           fixed = !can0[piv[k]], stuck = stuck(s$v, s$on, piv[k]))
    })
  }
  pass <- function(dirs) !any(vapply(dirs, function(x) x$fixed || length(x$stuck) > 0L, NA))
  # another set of pivots for some directions, or those they have
  search <- function(dirs) {
    if (pass(dirs)) return(dirs)
    core <- vapply(dirs, `[[`, numeric(nrow(sx$core)), "core")
    own <- qr.Q(qr(sx$full(core)))
    k <- ncol(own)
    len <- sqrt(rowSums(own^2))
    top <- max(len)
    tried <- integer()
    for (round in 1:2) {
      least <- c(1e-6, 1e-12)[round]
      pool <- pri[can0[pri] & len[pri] > least * top]
      m <- length(pool)
      while (choose(m, k) > 5000) m <- m - 1L
      for (s in if (m >= k) utils::combn(m, k, simplify = FALSE)) {
        sv <- min(svd(own[pool[s], , drop = FALSE], 0L, 0L)$d)
        if (sv <= c(1e-3, 1e-12)[round] * top) next
        if (round == 2L && sv > 1e-3 * top && all(pool[s] %in% tried)) next
        other <- pins_at(core, pool[s])
        if (pass(other) && all(vapply(other, `[[`, NA, "ok"))) return(other)
      }
      tried <- pool[seq_len(m)]
    }
    dirs
  }
  dirs <- pins_at(sx$core, .null_pivots(null, pri))
  if (!pass(dirs)) {
    # directions that share no parameter are problems of their own
    on <- vapply(dirs, function(x) seq_along(cand) %in% x$on, logical(length(cand)))
    link <- crossprod(matrix(on, ncol = d)) > 0
    block <- seq_len(d)
    for (i in seq_len(d)) block <- apply(link, 2L, function(l) min(block[l]))
    dirs <- unlist(lapply(split(dirs, block), search), recursive = FALSE, use.names = FALSE)
  }
  lapply(dirs, .mxl_alias, sx = sx)
}

#' A flat direction's record: its moves, natural and scaled
#'
#' The natural move of a parameter's effect per unit of the pivot's is the
#' coordinates' ratio times the ratio of their scales, which extreme units
#' can take beyond the doubles' range: those moves are taken in logarithms,
#' and where the largest would overflow they are rescaled so that it is 1
#' (one that underflows is shown as 0). The scaled moves are of the effects
#' times 2^`unit` (a column's power of two; 1 for a constant), whose ratios
#' are of the columns' own norms: they keep every coordinate, and a start
#' moves along them (`.mxl_to_pins()`).
#' @param x A direction from `.mxl_location_pins()`'s search.
#' @param sx `.mxl_location_space()`'s list.
#' @returns List: `pivot`, `support` (positions in theta), `v` (the natural
#'   moves, 1 at the pivot unless rescaled), `w` (the scaled moves, 1 at the
#'   pivot), `unit`, `fixed` (whether the pivot cannot be pinned at 0),
#'   `stuck` (the parameters that cannot absorb its pin) and `tau` (the
#'   rounding that the dependence was allowed, `.ident_tau()`).
#' @noRd
.mxl_alias <- function(x, sx) {
  on <- x$on
  r <- x$v[on] / x$v[x$piv]
  lv <- log(abs(r)) + sx$lscale[x$piv] - sx$lscale[on]
  if (max(lv) > 700) lv <- lv - max(lv)
  own <- sx$lscale - sx$unit * log(2)
  list(pivot = as.integer(sx$cand[x$piv]), support = sx$cand[on], v = sign(r) * exp(lv),
       w = r * exp(own[x$piv] - own[on]), unit = sx$unit[on], fixed = x$fixed,
       stuck = sx$cand[x$stuck], tau = sx$ex$tau)
}

#' Walk over a design's location columns, by blocks of whole situations
#'
#' Each block's rows of the columns `zcol` of `.mxl_within_summary()`, in its
#' scales, less their situation's first row, which is zero and left out (with
#' an outside option, the levels themselves), on the unit-norm columns (a
#' quiet column's are zero); with each row's alternative and its situation's
#' first row's (with an outside option, the code after the last inside
#' alternative's, whose level is 0). A block has up to eight times the rows
#' of the one before. With `mags`, also each row's magnitudes of the values
#' that it comes from, on the same scale: |z_r| + |z_f| (with an outside
#' option |z_r|). A difference is often far smaller than its values
#' (timestamps, x and x + age at a level of 1e8), and the values' rounding
#' is relative to the values.
#' @param d The prepared `input_data`.
#' @param summ `.mxl_within_summary()`'s list.
#' @param zcol The columns.
#' @param outside Whether the model has an outside option.
#' @param n_alt The number of inside alternatives.
#' @returns A function of `f`, a function of a block's rows and their two
#'   alternatives (and with `mags` their magnitudes) that returns `TRUE` to
#'   stop, of `rows`, the first block's rows, and of `mags`.
#' @noRd
.mxl_row_walker <- function(d, summ, zcol, outside, n_alt) {
  p <- length(zcol)
  n <- length(d$alt_idx)
  N <- length(d$M)
  in_x <- zcol %in% summ$cols$x
  put <- order(c(which(in_x), which(!in_x)))
  kx <- match(zcol[in_x], summ$cols$x)
  kw <- match(zcol[!in_x], summ$cols$w)
  by_alt <- nrow(d$W) != nrow(d$X)
  function(f, rows = 4096, mags = FALSE) {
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
      G <- if (mags) abs(Z)
      if (!outside) {
        first <- cumsum(Mc) - Mc + 1
        b <- a[rep.int(first, Mc)][-first]
        a <- a[-first]
        Zf <- Z[rep.int(first, Mc), , drop = FALSE]
        if (mags) G <- (G + abs(Zf))[-first, , drop = FALSE]
        Z <- (Z - Zf)[-first, , drop = FALSE]
        Zf <- NULL
      }
      dv <- rep(summ$div[zcol], each = nrow(Z))
      done <- if (mags) f(Z / dv, a, b, G / dv) else f(Z / dv, a, b)
      Z <- G <- dv <- NULL
      collect()
      if (done) break
      size <- min(8 * size, most)
    }
  }
}

#' What the constants absorb of the columns: their levels by alternative
#'
#' Within choice situations, a combination of columns is one of the free
#' constants' indicators when it gives each alternative a level q_j, 0 where
#' the level is fixed, such that z_r - z_f = q_a - q_f in every row r, of
#' alternative a, f being its situation's first row (with an outside option
#' z_r = q_a). Such a column need not take one value per alternative:
#' log(price / income) has the situation's income too. Each column's levels
#' are summed along rows that link the alternatives to those whose level is
#' fixed, directly or through others; what they leave of the rows
#' (`.mxl_location_space()`) is then zero for exactly the combinations that
#' the constants absorb. Read until every alternative with rows is linked.
#' @param walk `.mxl_row_walker()`'s function.
#' @param p The number of columns.
#' @param known Logical, along the inside alternatives: whether the level is
#'   fixed (at 0). Every alternative with rows shares situations with one
#'   that is, directly or through others.
#' @param wanted The alternatives with rows.
#' @returns List, with a row per alternative and one for the outside option
#'   (0): `q` (the levels), `qa` (along the same links, the sums of the
#'   magnitudes of the values that the differences come from: the rounding of
#'   `q` is relative to these) and `depth` (the links each adds up).
#' @noRd
.mxl_levels <- function(walk, p, known, wanted) {
  n_alt <- length(known)
  q <- matrix(0, n_alt + 1L, p)
  qa <- q
  depth <- integer(n_alt + 1L)
  known <- c(known, TRUE)
  # rows not linked yet: their two alternatives, z and its values' magnitudes
  hold <- matrix(0, 0L, 2L * p + 2L)
  zc <- 2L + seq_len(p)
  walk(function(Z, a, b, G) {
    on <- !(known[a] & known[b])
    hold <<- rbind(hold, cbind(a[on], b[on], Z[on, , drop = FALSE], G[on, , drop = FALSE]))
    repeat {
      from <- c(hold[, 2L], hold[, 1L])
      to <- c(hold[, 1L], hold[, 2L])
      e <- which(known[from] & !known[to])
      e <- e[!duplicated(to[e])]
      if (!length(e)) break
      up <- e <= nrow(hold)
      k <- ifelse(up, e, e - nrow(hold))
      q[to[e], ] <<- q[from[e], , drop = FALSE] + ifelse(up, 1, -1) * hold[k, zc, drop = FALSE]
      qa[to[e], ] <<- qa[from[e], , drop = FALSE] + hold[k, p + zc, drop = FALSE]
      depth[to[e]] <<- depth[from[e]] + 1L
      known[to[e]] <<- TRUE
    }
    hold <<- hold[!known[hold[, 1L]] | !known[hold[, 2L]], , drop = FALSE]
    hold <<- hold[!duplicated(hold[, 1L] * (n_alt + 2) + hold[, 2L]), , drop = FALSE]
    all(known[wanted])
  }, mags = TRUE)
  list(q = q, qa = qa, depth = depth)
}

#' The location's exact dependences, and its near ones
#'
#' The location of the utility differences is linear in the parameters'
#' effects, so the directions that leave every unit's location as it is are
#' those of the design's columns, within situations, that the free constants
#' absorb: what is left of the rows once each column's levels by alternative
#' are taken off (`.mxl_levels()`; the columns themselves without free
#' constants) has those combinations in its null space. Without an outside
#' option, alternatives that share situations, directly or through others
#' (`blp_check_targets()`'s components; an alternative without rows on its
#' own), have one level in common: where none of a group's constants is
#' fixed (the reference, alternative 1, is), that level is free, and one of
#' its alternatives (its root, the last constant in `.mxl_pivot_priority()`'s
#' order) is the levels' origin. A group whose constants are all unbounded
#' and estimated has its root pinned now, which its others absorb from any
#' point; any other group's level joins the columns' combinations, so that
#' pins are chosen for them together (`.mxl_location_pins()`).
#'
#' A dependence counts as exact when rounding can account for it
#' (`.ident_null()`): what it leaves of the rows is within `.ident_tau()` of
#' the magnitudes of the values that the rows come from, and of those that
#' the levels add up (`.mxl_levels()`'s `qa`).
#' The R factor of many row chunks carries rounding of its own, growing with
#' the rows, so where it leaves a direction within 1e-7 of the columns' size
#' (a candidate), a second pass refines it: the R factor of the rows in the
#' rotated coordinates of its singular vectors, where Householder's rounding
#' is each column's own, so a candidate's is that of its own small size.
#' Rotated back, this is the factor (`R2`) that every decision reads.
#' A candidate that is not exact is a near dependence.
#'
#' @param d The prepared `input_data`.
#' @param sp The specification.
#' @param summ `.mxl_within_summary()`'s list.
#' @param n_alt The number of inside alternatives.
#' @param par,zcol The location parameters, and their columns in `summ` (`par`
#'   is NA for a log-normal coefficient's mean that moves with its spread).
#' @returns List: `core` (the exact directions, over the columns and then the
#'   joined groups' levels: columns), `full()` (a core matrix's moves of the
#'   parameters, the free constants after the columns' parameters), `null`
#'   (an orthonormal basis of the full moves), `cand` (the parameters: `par`,
#'   then the free constants), `lscale` and `unit` (their scales' logarithms
#'   and powers of two: a natural effect times exp(`lscale`) is the
#'   coordinates', times 2^`unit` the scaled one), `alone` (the pins of the
#'   groups settled now, as `.mxl_location_pins()` returns them) and `ex`
#'   (for `.ident_settle()`: `nt`, `R2`, `lam`, `tau`, `Q` and `QA` (the free
#'   constants' moves per unit move of the columns, and the magnitudes they
#'   come from), `G` (the joined groups' levels' moves) and `cand`).
#' @noRd
.mxl_location_space <- function(d, sp, summ, n_alt, par, zcol) {
  p <- length(zcol)
  walk <- .mxl_row_walker(d, summ, zcol, sp$outside, n_alt)
  asc <- rep(NA_integer_, n_alt)
  if (sp$n_asc) asc[if (sp$outside) seq_len(sp$n_asc) else seq_len(sp$n_asc) + 1L] <- sp$idx$asc
  free <- !is.na(asc) & !sp$pinned[asc]
  n_j <- tabulate(d$alt_idx, n_alt)
  roots <- integer()
  alone <- list()
  joined <- list()
  if (any(free)) {
    open <- free & is.infinite(sp$lower[asc]) & is.infinite(sp$upper[asc]) &
      !asc %in% sp$solved
    mk <- rep(NA_integer_, n_alt)
    if (!sp$outside) {
      w <- as.numeric(d$weights)
      if (length(w) != length(d$M)) w <- rep(1, length(d$M))
      mk <- blp_check_targets(d$alt_idx, d$M, w, n_alt, FALSE)$market
    }
    has <- n_j > 0L
    groups <- c(split(seq_len(n_alt)[has], mk[has]), as.list(which(!has)))
    for (g in groups) if (all(free[g])) {
      root <- g[which.min(match(asc[g], sp$priority))]
      roots <- c(roots, root)
      if (all(open[g])) {
        k <- length(g)
        alone <- c(alone, list(list(pivot = asc[root], support = asc[g], v = rep(1, k),
                                    w = rep(1, k), unit = integer(k), fixed = FALSE,
                                    stuck = integer(), tau = .ident_tau())))
      } else {
        joined <- c(joined, list(g))
      }
    }
  }
  known <- !free
  known[roots] <- TRUE
  consts <- any(!known)
  q <- matrix(0, n_alt + 1L, p)
  qa <- q
  depth <- 0L
  if (consts && p) {
    lv <- .mxl_levels(walk, p, known, which(n_j > 0L))
    q <- lv$q
    qa <- lv$qa
    depth <- max(lv$depth)
  }
  rest <- function(Z, a, b) Z - q[a, , drop = FALSE] + q[b, , drop = FALSE]
  # the R factor of what the levels leave, read until it leaves no candidate
  R <- summ$R[, zcol, drop = FALSE]
  if (consts && p) {
    R <- NULL
    walk(function(Z, a, b) {
      if (!nrow(Z)) return(FALSE)
      f <- qr(rbind(R, rest(Z, a, b)), LAPACK = TRUE)
      R <<- qr.R(f)[, order(f$pivot), drop = FALSE]
      !ncol(.null_space(R))
    })
    if (is.null(R)) R <- matrix(0, 0L, p)
  }
  lam <- summ$lam[zcol]
  if (consts && p) {
    # each row's difference has its two alternatives' levels too, whose
    # rounding is relative to the values that they add up (qa)
    cnt <- n_j
    if (!sp$outside) {
      fr <- summ$first_alts
      cnt <- cnt - fr$first + fr$rest
    }
    lam <- sqrt(lam^2 + colSums(qa[seq_len(n_alt), , drop = FALSE]^2 * cnt))
  }
  tau <- .ident_tau(p, depth)
  R2 <- R
  X <- matrix(0, p, 0L)
  if (p && ncol(.null_space(R))) {
    V <- if (nrow(R)) svd(R, nu = 0L, nv = p)$v else diag(p)
    M <- NULL
    walk(function(Z, a, b) {
      if (!nrow(Z)) return(FALSE)
      f <- qr(rbind(M, rest(Z, a, b) %*% V), LAPACK = TRUE)
      M <<- qr.R(f)[, order(f$pivot), drop = FALSE]
      FALSE
    })
    R2 <- if (is.null(M)) matrix(0, 0L, p) else M %*% t(V)
    X <- .ident_null(R2, lam, tau)
  }
  # the free constants that are not a settled group's root
  cf <- which(free & !seq_len(n_alt) %in% vapply(alone, function(x) match(x$pivot, asc), 1L))
  sqn <- sqrt(pmax(n_j[cf], 1))
  Q <- -q[cf, , drop = FALSE] * sqn
  QA <- qa[cf, , drop = FALSE] * sqn
  G <- matrix(0, length(cf), length(joined))
  for (g in seq_along(joined)) {
    at <- match(joined[[g]], cf)
    G[at, g] <- sqn[at]
  }
  ng <- length(joined)
  core <- rbind(cbind(X, matrix(0, p, ng)), cbind(matrix(0, ng, ncol(X)), diag(ng)))
  full <- function(C) {
    t <- C[seq_len(p), , drop = FALSE]
    rbind(t, Q %*% t + G %*% C[p + seq_len(ng), , drop = FALSE])
  }
  null <- full(core)
  if (ncol(null)) null <- qr.Q(qr(null))
  cand <- c(par, asc[cf])
  list(core = core, full = full, null = null, cand = cand,
       lscale = unname(c(summ$lscale[zcol], log(pmax(n_j[cf], 1)) / 2)),
       unit = unname(c(as.integer(round(log2(summ$s1[zcol]))), integer(length(cf)))),
       alone = alone,
       ex = list(nt = p, R2 = R2, lam = lam, tau = tau, Q = Q, QA = QA, G = G))
}

#' A flat direction's exact pattern of zeros
#'
#' A direction found in floating point has every coordinate nonzero, those
#' it does not move at rounding's size; a cutoff can drop a small coordinate
#' that it needs. So the columns' part is refitted on the coordinates above
#' 1e-3 of its largest, then 1e-6, 1e-9, 1e-12 and all: the first set whose
#' columns have an exact dependence (`.ident_null()`) of their own is its
#' support, and the direction is that dependence (the one nearest it), at
#' the anchor's value: the pivot, or for a constant's pivot the largest
#' column coordinate. The other pivots' coordinates stay 0. The constants
#' follow the columns' part, their moves within the rounding of the levels
#' being 0; a joined group's level coordinate below 1e-12 of the direction's
#' size is 0.
#'
#' A pivot is needed when the support's other columns have no exact
#' dependence of their own: otherwise its coordinate is rounding's.
#' @param ex `.mxl_location_space()`'s `ex`.
#' @param C The direction's core coordinates (columns, then joined groups).
#' @param piv,others The direction's pivot and the others', as rows of the
#'   parameters (`cand`).
#' @returns List: `v` (the direction's moves, over `cand`), `on` (its
#'   support), `ok` (whether the pivot is needed and the support found).
#' @noRd
.ident_settle <- function(ex, C, piv, others) {
  nt <- ex$nt
  t <- seq_len(nt)
  ut <- C[t]
  ug <- C[-t]
  size <- max(abs(C), 0)
  ug[abs(ug) <= 1e-12 * size] <- 0
  finish <- function(u, ok) {
    # the constants' moves that are within the rounding of the levels are 0
    qu <- drop(ex$Q %*% u)
    qu[abs(qu) <= ex$tau * drop(ex$QA %*% abs(u))] <- 0
    v <- c(u, qu + drop(ex$G %*% ug))
    v[others] <- 0
    list(v = v, on = which(v != 0), ok = ok)
  }
  top <- max(abs(ut), 0)
  if (!(top > 1e-9 * size)) return(finish(numeric(nt), TRUE))
  anchor <- if (piv <= nt) piv else which.max(abs(ut))
  can <- !t %in% others
  for (cut in c(1e-3, 1e-6, 1e-9, 1e-12, 0)) {
    on <- which((abs(ut) > cut * top | t == anchor) & can)
    nul <- .ident_null(ex$R2[, on, drop = FALSE], ex$lam[on], ex$tau)
    if (!ncol(nul)) next
    u_on <- drop(nul %*% crossprod(nul, ut[on]))
    k <- match(anchor, on)
    if (!(abs(u_on[k]) > 1e-3 * abs(ut[anchor]))) next
    u <- numeric(nt)
    u[on] <- u_on * (ut[anchor] / u_on[k])
    rest <- setdiff(on, piv)
    ok <- piv > nt || !length(rest) ||
      !ncol(.ident_null(ex$R2[, rest, drop = FALSE], ex$lam[rest], ex$tau))
    return(finish(u, ok))
  }
  finish(ut, FALSE)
}

#' What the two moments of the utility differences leave undetermined
#'
#' Before the draws (`run_mxlogit()`): which changes of the free parameters
#' (those not pinned by `lower == upper`) leave the location and the
#' covariance of every unit's utility differences as they are.
#'
#' **Location.** It is linear in the fixed coefficients, the random
#' coefficients' means (exp(mu), for a log-normal one) and the constants, so
#' pooling the units loses nothing: the design's columns' combinations that
#' the free constants absorb within situations (`.mxl_location_space()`),
#' with one pin per direction (`.mxl_location_pins()`). Along such a
#' direction the likelihood is exactly flat, simulated or not, whatever the
#' distributions. A dependence that rounding cannot account for is identified,
#' however weakly: it is a near dependence (`.mxl_near()`), left free.
#'
#' **Spread.** What the units leave undetermined of the random coefficients'
#' covariance (`.mxl_spread_null()`).
#'
#' @param d The prepared `input_data`.
#' @param rc_dist,rc_mean The fit's arguments (`rc_dist` resolved).
#' @param lower,upper The normalized bounds.
#' @param param_names,param_map The fit's names and map.
#' @param solved Whether `concentrate_out_asc` solves the constants.
#' @returns List: `sp` (the specification), `zero` (the parameters of a
#'   column of zeros, with an outside option) and `zero_col` (its name, for
#'   each), `location` (the directions, as `.mxl_location_pins()` returns
#'   them), `near` (`.mxl_near()`'s), `near_w` (`.mxl_spread_near()`'s),
#'   `.mxl_spread_null()`'s elements,
#'   `fixes` (`.mxl_spread_fixes()`'s, where a spread direction is flat),
#'   `sigma_lscale` (the logarithms of the scales of Sigma's rows: a natural
#'   change is the change over both) and `units`.
#' @noRd
.mxl_identification <- function(d, rc_dist, rc_mean, lower, upper, param_names,
                                param_map, solved = FALSE) {
  sp <- .mxl_ident_spec(d, rc_dist, rc_mean, lower, upper, param_names, param_map, solved)
  n_alt <- nrow(d$alt_mapping) - sp$outside
  summ <- .mxl_within_summary(d$X, d$W, d$alt_idx, d$M, sp$outside, n_alt = n_alt)
  wc <- summ$cols$w
  # a column of zeros enters no utility (without an outside option it is one
  # more column that is constant within situations)
  empty <- sp$outside & summ$allzero

  # --- location
  zcol <- rep(NA_integer_, length(param_names))
  zcol[sp$idx$beta] <- summ$cols$x
  if (sp$rc_mean) zcol[sp$idx$mu] <- wc
  loc <- which(!is.na(zcol) & !sp$pinned)
  zero <- loc[empty[zcol[loc]]]
  loc <- setdiff(loc, zero)
  # the location space of parameters' columns, each asked for once
  asked <- list()
  null_of <- function(par, z) {
    key <- paste(c("at", par, z), collapse = " ")
    if (is.null(asked[[key]])) {
      asked[[key]] <<- .mxl_location_space(d, sp, summ, n_alt, par, z)
    }
    asked[[key]]
  }
  at <- null_of(loc, zcol[loc])
  location <- c(.mxl_location_pins(at, sp), at$alone)
  near <- .mxl_near(at, location)
  # W's columns within situations, for the spread
  ww <- .mxl_w_within(d, summ, wc, sp$outside, n_alt)
  near_w <- .mxl_spread_near(ww, which(!empty[wc]))
  # one warning for columns whose coefficients' means it names
  if (!is.null(near_w) && !is.null(near) && length(sp$idx$mu) &&
      all(sp$idx$mu[near_w$cols] %in% near$par)) {
    near_w <- NULL
  }

  # --- spread
  logn <- sp$rc_dist == 1L
  law <- NULL
  alt <- if (nrow(d$W) != nrow(d$X)) d$alt_idx
  ctx <- list(d = d, alt = alt, summ = summ, ww = ww, loc = loc, zcol = zcol, null_of = null_of,
              lrms = summ$lscale[wc] - log(max(nrow(d$X), 1)) / 2,
              law = function(moved) {
                if (is.null(law)) {
                  law <<- .mxl_lognormal_rows(d$W, d$M, d$Ti, sp$outside, summ$s1[wc],
                                              summ$div[wc], logn, alt)
                }
                law(moved)
              })
  # a column of zeros is out of the model, with its coefficient's covariances
  left <- empty[wc]
  ch <- .chol_entries(sp)
  gone <- which((left[ch$k] | left[ch$j]) & !ch$pinned)
  spread <- .mxl_spread_null(ctx, sp, left)
  c(list(sp = sp, zero = c(zero, sp$idx$L[gone]),
         zero_col = c(c(sp$x_names, sp$w_names)[zcol[zero]],
                      sp$w_names[ifelse(left[ch$k], ch$k, ch$j)[gone]]),
         location = location, near = near, near_w = near_w,
         sigma_lscale = ifelse(logn, 0, summ$lscale[wc]),
         units = if (is.null(d$Ti)) length(d$M) else length(d$Ti)),
    spread, list(fixes = if (spread$n_spread) .mxl_spread_fixes(ctx, sp, left, spread)))
}

#' The location's near dependences, among the parameters left free
#'
#' A combination of the free parameters' columns that varies within
#' situations (or that the constants absorb) but for less than 1e-7 of the
#' columns' own variation, by more than rounding can account for: the
#' likelihood identifies it through that small variation alone. The pins'
#' columns are left out: what they leave is the fit's.
#' @param sx `.mxl_location_space()`'s list.
#' @param location The pins.
#' @returns NULL, or a list: `par` (the parameters that the near directions
#'   move), `constants` (whether they move constants too) and `size` (the
#'   least variation left, relative to the columns').
#' @noRd
.mxl_near <- function(sx, location) {
  ex <- sx$ex
  ft <- setdiff(seq_len(ex$nt), match(vapply(location, `[[`, 1L, "pivot"), sx$cand))
  if (!length(ft) || !nrow(ex$R2)) return(NULL)
  R <- ex$R2[, ft, drop = FALSE]
  sv <- svd(R, nu = 0L, nv = length(ft))
  dd <- c(sv$d, numeric(length(ft) - length(sv$d)))
  small <- dd <= 1e-7 * max(dd[1L], 1)
  if (!any(small)) return(NULL)
  E <- .ident_null(R, ex$lam[ft], ex$tau)
  k <- sum(small) - ncol(E)
  if (k < 1L) return(NULL)
  N7 <- sv$v[, small, drop = FALSE]
  B <- svd(N7 - E %*% crossprod(E, N7), nu = k, nv = 0L)$u
  len <- rowSums(B^2)
  moved <- ex$Q[, ft, drop = FALSE] %*% B
  list(par = sx$cand[ft][len > 1e-6 * max(len)],
       constants = length(moved) > 0L && max(abs(moved)) > 1e-3 * max(abs(B)),
       size = min(sqrt(colSums((R %*% B)^2))))
}

#' A near dependence, in words
#' @param near `.mxl_near()`'s list.
#' @param sp The specification.
#' @noRd
.ident_near_text <- function(near, sp) {
  nm <- sp$names[near$par]
  many <- length(nm) > 1L
  paste0(
    .ident_names(nm, 8L), if (many) " are" else " is", " nearly ",
    if (near$constants) {
      paste0("absorbed by the constants: ", if (sp$outside) "in every row" else
               "within every choice situation", " a combination of ",
             if (many) "their columns" else "its column",
             " takes one value per alternative but for ")
    } else {
      paste0(if (many) "collinear" else "constant", ": ",
             if (sp$outside) "in every row" else "within every choice situation",
             " a combination of ", if (many) "their columns" else "its column",
             " varies by only ")
    },
    formatC(near$size, digits = 2L, format = "g"),
    " of ", if (many) "their" else "its", " own variation, more than rounding ",
    "can account for, so the fit leaves ", if (many) "them" else "it", " free. ",
    "The likelihood determines ", if (many) "their coefficients" else "its coefficient",
    " through that small variation alone: expect large standard errors and a ",
    "slow fit, and check how the columns were built. See `identification` in ",
    "?run_mxlogit.")
}

#' The within factor of W's columns, for the spread
#'
#' The summary's factor on W's columns (`.mxl_within_summary()`), and where
#' it leaves a direction within 1e-7, a second pass over the rows, rotated
#' onto its singular vectors, whose factor has those small directions to the
#' columns' own accuracy (as `.mxl_location_space()` reads the location's);
#' the directions that rounding can account for (`.ident_null()`) are exact.
#' The constants play no part: they move the utilities' location, not the
#' random coefficients' spread.
#' @param d The prepared `input_data`.
#' @param summ `.mxl_within_summary()`'s list.
#' @param wc W's columns in it.
#' @param outside Whether the model has an outside option.
#' @param n_alt The number of inside alternatives.
#' @returns List: `R` (the factor, on unit-norm columns), `lam` (their
#'   rounding weights), `tau` and `exact` (an orthonormal basis of the exact
#'   directions, in columns).
#' @noRd
.mxl_w_within <- function(d, summ, wc, outside, n_alt) {
  p <- length(wc)
  R <- summ$R[, wc, drop = FALSE]
  if (p && ncol(.null_space(R))) {
    V <- if (nrow(R)) svd(R, nu = 0L, nv = p)$v else diag(p)
    M <- NULL
    .mxl_row_walker(d, summ, wc, outside, n_alt)(function(Z, a, b) {
      if (!nrow(Z)) return(FALSE)
      f <- qr(rbind(M, Z %*% V), LAPACK = TRUE)
      M <<- qr.R(f)[, order(f$pivot), drop = FALSE]
      FALSE
    })
    R <- if (is.null(M)) matrix(0, 0L, p) else M %*% t(V)
  }
  tau <- .ident_tau(p)
  list(R = R, lam = summ$lam[wc], tau = tau, exact = .ident_null(R, summ$lam[wc], tau))
}

#' The spread's near dependences
#'
#' Columns of W in the model whose combination varies within situations by
#' less than 1e-7 of their own variation, but by more than rounding can
#' account for (as `.mxl_near()` reads the location): the units reveal the
#' random coefficients' covariance along it through that small variation
#' alone.
#' @param ww `.mxl_w_within()`'s list.
#' @param on The columns in the model.
#' @returns NULL, or a list: `cols` (the columns of W that the directions
#'   involve) and `size` (the least variation left, relative to theirs).
#' @noRd
.mxl_spread_near <- function(ww, on) {
  if (length(on) < 2L || !nrow(ww$R)) return(NULL)
  R <- ww$R[, on, drop = FALSE]
  sv <- svd(R, nu = 0L, nv = length(on))
  dd <- c(sv$d, numeric(length(on) - length(sv$d)))
  small <- dd <= 1e-7 * max(dd[1L], 1)
  if (!any(small)) return(NULL)
  E <- .ident_null(R, ww$lam[on], ww$tau)
  k <- sum(small) - ncol(E)
  if (k < 1L) return(NULL)
  N7 <- sv$v[, small, drop = FALSE]
  B <- svd(N7 - E %*% crossprod(E, N7), nu = k, nv = 0L)$u
  len <- rowSums(B^2)
  list(cols = on[len > 1e-6 * max(len)], size = min(sqrt(colSums((R %*% B)^2))))
}

#' A near dependence of the spread, in words
#' @param near `.mxl_spread_near()`'s list.
#' @param sp The specification.
#' @noRd
.ident_spread_near_text <- function(near, sp) {
  paste0(
    "The random coefficients on ", .ident_names(sp$w_names[near$cols], 8L),
    " are nearly collinear: ",
    if (sp$outside) "in every row" else "within every choice situation",
    " a combination of their columns varies by only ",
    formatC(near$size, digits = 2L, format = "g"), " of their own variation, ",
    "more than rounding can account for, so the fit leaves their covariance ",
    "free. The likelihood determines it along that combination through that ",
    "small variation alone: expect large standard errors and a slow fit, and ",
    "check how the columns were built. See `identification` in ?run_mxlogit.")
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
#'   `.walk_units()`), `summ` (`.mxl_within_summary()`'s list), `ww`
#'   (`.mxl_w_within()`'s), `loc` (the
#'   free location parameters),
#'   `zcol` (each parameter's column in `summ`), `null_of()` (their null
#'   space), `lrms` (as for `.mxl_spread_point()`) and `law()` (the
#'   function `.mxl_lognormal_rows()` returns).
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
  # the pooled within row space, but for rounding (`.mxl_w_within()`)
  Qw <- .complement(ctx$ww$exact)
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
    walk <- .mxl_spread_walk(d$W, d$M, d$Ti, sp$outside, summ$s1[wc], summ$div[wc],
                             pt$rows_of, B,
                             .mxl_pooled_rank(Qw, pt$rows_of, B, pt$whole), pt$whole,
                             ctx$alt, exact = TRUE, span = Qw)
    x$null <- .complement(walk$B)
    x$read <- walk$read
    x$moved <- .mxl_sigma_moves(x$null, pt)
    # of the null space, what leaves the units' laws as they are
    x$flat <- if (ncol(x$null) && any(logn & !left)) {
      .null_space(ctx$law(x$moved), 1e-6)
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
  if (!is.null(chk$near)) {
    .warn_now(warningCondition(.ident_near_text(chk$near, sp),
                               class = "choicer_near_dependence"))
  }
  if (!is.null(chk$near_w)) {
    .warn_now(warningCondition(.ident_spread_near_text(chk$near_w, sp),
                               class = "choicer_near_dependence"))
  }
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
    unit <- unlist(lapply(loc, function(x) stats::setNames(x$unit, nm[x$support])))
    record$scaled <- list(
      unit = unit[!duplicated(names(unit))],
      aliases = stats::setNames(
        lapply(loc, function(x) stats::setNames(x$w, nm[x$support])), nm[pins]),
      tau = max(vapply(loc, `[[`, 0, "tau")))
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
      head, "its column takes one value within every choice situation, to within ",
      "the rounding of its values, so it cancels from every utility difference."))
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
#' `max_asc` (64, a whole number >= 0): the most constants for which a
#' singular information's message names its flat directions
#' (`.mxl_flat_info()`). The check itself reads the constants by alternative
#' (`.mxl_levels()`), whatever their number.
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
#' Each pin's effect goes to its value (0, or exp(0) = 1 for a log-normal
#' coefficient's mean) and the parameters that absorb it move by what the
#' direction says, so that no utility difference changes. The moves are taken
#' on the scaled effects (`fit$identification$scaled`: a coefficient times
#' 2^`unit`, a shift exp(mu) times 2^`unit`), whose ratios stay within the
#' doubles' range whatever the columns' units. A shift that would not be
#' positive, which only a point outside the pin's own bounds can ask for,
#' stays where it is, as does a parameter whose move leaves the doubles'
#' range.
#' @param theta The point.
#' @param scaled `fit$identification$scaled`.
#' @param param_names The parameters' names.
#' @param shifts The positions of the log-normal coefficients' means.
#' @returns `theta` with the pins at 0; `theta` itself where they are.
#' @noRd
.mxl_to_pins <- function(theta, scaled, param_names, shifts) {
  pins <- match(names(scaled$aliases), param_names)
  if (isTRUE(all(theta[pins] == 0))) return(theta)
  unit <- integer(length(theta))
  unit[match(names(scaled$unit), param_names)] <- scaled$unit
  shift <- seq_along(theta) %in% shifts
  from <- ifelse(shift, exp(theta + unit * log(2)), .times_pow2(theta, unit))
  to <- from
  for (k in seq_along(pins)) {
    at <- match(names(scaled$aliases[[k]]), param_names)
    p <- pins[k]
    goal <- if (shift[p]) .times_pow2(1, unit[p]) else 0
    to[at] <- to[at] + (goal - from[[p]]) * scaled$aliases[[k]]
  }
  back <- ifelse(shift, log(pmax(to, 0)) - unit * log(2), .times_pow2(to, -unit))
  on <- is.finite(to) & is.finite(back) & to != from & !(shift & to <= 0)
  theta[on] <- back[on]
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

#' Each pin's move of the utilities, row by row
#'
#' Along a pin's flat direction a row's utility moves by the scaled moves
#' (`fit$identification$scaled`) times its columns over 2^`unit`, plus its
#' alternative's constant's move: terms of the columns' own magnitudes,
#' whatever their units, which keep the part of a column that the direction
#' needs but moves by little.
#' @param object A fit.
#' @param d Data as `resolve_predict_newdata()` returns them, or the fit's
#'   own (whose `W` can have a row per alternative).
#' @returns A list over the pins: `move` (the rows'), `size` (the largest
#'   term) and `tol` (the most rounding leaves of a dependence, over `size`:
#'   the check's allowance per term, four times, at least 1e-12) and
#'   `columns` (whether the direction moves a column's coefficient).
#' @noRd
.alias_moves <- function(object, d) {
  sc <- object$identification$scaled
  pm <- object$param_map
  nm <- names(object$coefficients)
  per_alt <- !is.null(d$W) && nrow(d$W) != nrow(d$X)
  within <- !object$include_outside_option
  lapply(sc$aliases, function(w) {
    at <- match(names(w), nm)
    unit <- sc$unit[names(w)]
    col <- function(i) {
      if (at[i] %in% pm$beta) return(d$X[, match(at[i], pm$beta)])
      k <- match(at[i], pm$mu)
      if (per_alt) d$W[d$alt_idx, k] else d$W[, k]
    }
    terms <- lapply(which(at %in% c(pm$beta, pm$mu)), function(i) {
      w[[i]] * .times_pow2(col(i), -unit[[i]])
    })
    # a constant is its alternative's; without an outside option alternative
    # 1 has none
    a <- at %in% pm$asc
    move <- if (any(a)) {
      level <- numeric(length(pm$asc) + within)
      level[match(at[a], pm$asc) + within] <- w[a]
      level[d$alt_idx]
    } else {
      0
    }
    list(move = Reduce(`+`, terms, move),
         size = max(abs(w[a]), vapply(terms, function(z) max(abs(z)), 0)),
         tol = max(1e-12, 4 * (sc$tau %||% 1e-12) * length(w)),
         columns = length(terms) > 0L)
  })
}

#' How far new data break the dependences of the check's pins
#'
#' A pin's direction moves each row's utility (`.alias_moves()`); the data
#' keep the dependence where the moves are one amount within each situation
#' (none, with an outside option). The break is the largest move left, over
#' the largest of the direction's terms: 0 where the data keep the
#' dependence, at most the rounding that the check allowed it (`tol`) where
#' they keep it to within that. A finite difference breaks it by its step
#' over that largest term (x + 1e-6 for one alternative, x + age kept: 1e-6
#' over the largest |x + age|), and its change in the predictions is then
#' the pin's alone. Data stored with fewer digits than the estimation data
#' break it by their rounding, which can be more: no cutoff above rounding
#' tells the two apart.
#' @param object A fit.
#' @param d The data.
#' @param mv `.alias_moves()`'s list for them.
#' @returns A numeric vector, one per pin: the break.
#' @noRd
.alias_broken <- function(object, d, mv) {
  within <- !object$include_outside_option
  first <- if (within) rep.int(cumsum(as.numeric(d$M)) - d$M + 1, d$M)
  vapply(mv, function(x) {
    off <- if (within) x$move - x$move[first] else x$move
    b <- max(abs(off))
    if (isTRUE(b > 0)) b / x$size else 0
  }, 0)
}

#' Warn where predictions on new data depend on the check's pins
#'
#' Along a flat direction the estimation data's utilities move by one amount
#' in each choice situation (by none, with an outside option), so no
#' probability there depends on the pin. New data need not keep the
#' dependence: a counterfactual that changes x and leaves x + age as it was,
#' or a characteristic whose mean effect is in the constants, or that puts
#' together alternatives that never shared a situation, predicts from one of
#' many coefficients that fit the estimation data alike. The moves are taken
#' on the scaled effects (`.alias_moves()`), so a column that the dependence
#' needs counts however little it moves, and the tolerance is the rounding
#' that the check allowed the dependence.
#' @param object A fit.
#' @param d The new data, as `resolve_predict_newdata()` returns them.
#' @returns NULL, invisibly.
#' @noRd
.warn_newdata_aliases <- function(object, d) {
  if (!length(object$identification$scaled$aliases)) return(invisible(NULL))
  mv <- .alias_moves(object, d)
  brk <- .alias_broken(object, d, mv)
  broken <- brk > vapply(mv, `[[`, 0, "tol")
  if (any(broken)) {
    warning(warningCondition(paste0(
      "`newdata` breaks the dependence", if (sum(broken) > 1L) "s",
      " for which the fit pinned ", .ident_names(names(brk)[broken]),
      " at 0 (fit$identification$aliases), by up to ",
      format(signif(max(brk[broken]), 2)), " of the largest value that ",
      if (sum(broken) > 1L) "they combine" else "it combines",
      ". The estimation data fit any other value as well, but these ",
      "predictions change with it, in proportion to the break: data stored ",
      "with fewer digits than the estimation data break it by their rounding."),
      class = "choicer_unidentified_specification"))
  }
  invisible(NULL)
}

#' Warn where a welfare change on new data depends on the check's pins
#'
#' Without an outside option a pin's flat direction moves all of a choice
#' situation's utilities by one amount, its level, which the choices do not
#' determine: the situation's logsum moves with it, and a change between two
#' scenarios is determined only where the level is the same in both. New data
#' are compared with the estimation data situation by situation, in order,
#' where the fit keeps them and they have as many situations; otherwise a
#' direction that moves a column's coefficient and gives a situation a level
#' is enough for the warning. A direction of constants alone gives a group of
#' alternatives' situations their level, a normalization as the reference
#' alternative's is: compared, a situation's change is determined where its
#' group is the same. Directions that the new data break have their own
#' warning (`.warn_newdata_aliases()`).
#' @param object A fit.
#' @param d The new data, as `resolve_predict_newdata()` returns them.
#' @param what The quantity, for the warning.
#' @returns NULL, invisibly.
#' @noRd
.warn_welfare_levels <- function(object, d, what) {
  if (!length(object$identification$scaled$aliases) || object$include_outside_option) {
    return(invisible(NULL))
  }
  first <- cumsum(as.numeric(d$M)) - d$M + 1
  mv <- .alias_moves(object, d)
  keep <- .alias_broken(object, d, mv) <= vapply(mv, `[[`, 0, "tol")
  base <- object[["data"]]
  if (!is.null(base) && length(base$M) == length(d$M)) {
    old <- .alias_moves(object, base)
    at <- cumsum(as.numeric(base$M)) - base$M + 1
    moved <- keep & vapply(seq_along(mv), function(k) {
      isTRUE(max(abs(mv[[k]]$move[first] - old[[k]]$move[at])) >
               mv[[k]]$tol * max(mv[[k]]$size, old[[k]]$size))
    }, NA)
    if (any(moved)) {
      warning(warningCondition(paste0(
        "`newdata` changes, from the estimation data's, the amount that the ",
        "dependence", if (sum(moved) > 1L) "s", " for which the fit pinned ",
        .ident_names(names(mv)[moved]), " at 0 (fit$identification$aliases) ",
        "add", if (sum(moved) == 1L) "s", " to all of a choice situation's ",
        "utilities. The choices do not determine that amount, so the change in ",
        what, " from the estimation data depends on the pin: other values fit ",
        "them as well and give other changes."),
        class = "choicer_unidentified_specification"))
    }
  } else {
    level <- keep & vapply(mv, function(x) {
      x$columns && isTRUE(max(abs(x$move[first])) > x$tol * x$size)
    }, NA)
    if (any(level)) {
      warning(warningCondition(paste0(
        "The dependence", if (sum(level) > 1L) "s", " for which the fit pinned ",
        .ident_names(names(mv)[level]), " at 0 (fit$identification$aliases) ",
        "add", if (sum(level) == 1L) "s", " to all of a choice situation's ",
        "utilities an amount that the choices do not determine, and ",
        if (is.null(base)) {
          "the fit keeps no data (keep_data = FALSE)"
        } else {
          "`newdata` has another number of choice situations than the estimation data"
        }, " to compare `newdata`'s with: a change in ", what, " between ",
        "scenarios is determined only where that amount is the same in both."),
        class = "choicer_unidentified_specification"))
    }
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
