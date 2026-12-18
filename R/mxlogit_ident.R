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
#' they come from (each row's and its situation's first row's): that is the
#' rounding that a combination of columns is allowed (`.ident_null()`). A
#' column alone takes one value within situations (`quiet`) only where its
#' differences are all exactly zero, as the preparation reads it: one that
#' varies, however little next to its values, keeps that variation, and where
#' it varies by less than 2^-32 of its values (`lam` above 2^32), the
#' utilities that the kernels compute from its values carry rounding of more
#' than about 1e-6 of their differences, which the check reports
#' (`.mxl_identification()`'s `ill`).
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
#'   it), `allzero` (`TRUE` for a column of zeros), `quiet` (one value within
#'   every situation, exactly), `div` (what a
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
    if (outside) {
      lev2 <- lev2 + colSums(Z^2)
    } else {
      # a difference's values: its row's and its situation's first row's, so
      # each row once and a first row once per other row of its situation
      # (a lone row's, none): counted so, not added and then taken away,
      # which would leave a lone row's large value's rounding
      first <- cumsum(Mc) - Mc + 1
      if (count) {
        fa <- alt_idx[r[first]]
        fcount <- fcount + tabulate(fa, n_alt)
        frest <- frest + tabulate(rep.int(fa, Mc - 1L), n_alt)
      }
      times <- rep(1, nr)
      times[first] <- Mc - 1
      lev2 <- lev2 + colSums(Z^2 * times)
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
  quiet <- !allzero & !(cn > 0)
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
  .orth(sv$v[, d <= tau, drop = FALSE] / lam)
}

#' An orthonormal basis of a matrix's columns
#'
#' Householder's QR without LINPACK's rank cut: its default moves a column
#' whose norm after the others falls below 1e-7 of its own to the end, and
#' `qr.Q()` then applies only the reflections before it, so the last basis
#' vectors leave the columns' span. Columns of very different norms, as a
#' direction's on its columns' scales, trigger it with full rank. With
#' `tol = 0` no column moves; where the default keeps every column, the
#' result is the same, in the same order.
#' @param X A matrix of full column rank.
#' @returns An orthonormal basis of its columns, in columns, in their order.
#' @noRd
.orth <- function(X) if (ncol(X)) qr.Q(qr(X, tol = 0)) else X

#' Each situation's largest magnitudes
#'
#' A value's rounding is relative to the values that it was computed from,
#' which can be far larger than itself: `w - ((w + 1) - 1)` is 1e-17, not 0,
#' beside the 2 of another alternative in the same situation. So the
#' rounding that a row can carry is read off its situation's largest values,
#' column by column, the same whichever alternative comes first.
#' @param G Magnitudes of whole situations' rows, in order, a column each.
#' @param M The situations' numbers of rows (with an outside option, an
#'   `input_data` built by hand can have situations without rows: theirs are
#'   0).
#' @returns A matrix with a row per situation: its columns' largest
#'   magnitudes.
#' @noRd
.situation_max <- function(G, M) {
  m <- matrix(0, length(M), ncol(G))
  has <- M > 0L
  if (!any(has)) return(m)
  first <- cumsum(M) - M + 1
  m[has, ] <- G[first[has], , drop = FALSE]
  # the situations with more than j rows, longest first: each pass reads
  # only those, so the passes read each row once
  o <- order(M, decreasing = TRUE)
  over <- rev(cumsum(rev(tabulate(M))))
  for (j in seq_len(max(M) - 1L)) {
    s <- o[seq_len(over[j + 1L])]
    m[s, ] <- pmax(m[s, , drop = FALSE], G[first[s] + j, , drop = FALSE])
  }
  m
}

#' Each situation's row with the smallest terms
#'
#' A break of a dependence between two rows is measured against the
#' magnitudes of the terms that the two rows combine. Against its
#' situation's row with the smallest terms, the largest of a situation's
#' rows' breaks is at least half the largest of its pairs' (by the triangle
#' inequality), the same whichever alternative comes first, and no other
#' row's values, however large, can hide it: a start for the pairs' own
#' largest (`.pair_break()`). That row's move, whose rounding is the least,
#' is the situation's level.
#' @param mag The rows' magnitudes, of whole situations in order.
#' @param m The situations' numbers of rows.
#' @returns Each situation's row (a position in `mag`) whose magnitude is the
#'   smallest, the first of equals; its first row where all are NaN; NA where
#'   it has no rows.
#' @noRd
.situation_least <- function(mag, m) {
  m <- as.integer(m)
  o <- order(rep.int(seq_along(m), m), mag, method = "radix")
  at <- o[cumsum(m) - m + 1L]
  at[m == 0L] <- NA_integer_
  at
}

#' The largest break of a dependence between two rows of a situation
#'
#' The largest |a_i - a_j| / (g_i + g_j) over the pairs of rows of each
#' situation, by Dinkelbach's steps: a pair beats `lam` exactly where its
#' situation's largest a - lam g is above its smallest a + lam g, and the
#' best of those pairs is the next `lam`, until none beats it. A pair with
#' no magnitudes breaks it without bound where its moves differ.
#' @param a,g The rows' moves and magnitudes, of whole situations in order;
#'   a row with either not finite is left out.
#' @param m The situations' numbers of rows.
#' @param lam A break that the largest is taken from at least, as of
#'   earlier rows.
#' @returns The largest break, or `lam` where none is larger.
#' @noRd
.pair_break <- function(a, g, m, lam = 0) {
  m <- as.integer(m)
  has <- m > 0L
  if (!any(has) || is.infinite(lam)) return(lam)
  sid <- rep.int(seq_along(m), m)
  at <- (cumsum(m) - m + 1L)[has]
  ok <- is.finite(a) & is.finite(g)
  repeat {
    hi <- ifelse(ok, a - lam * g, -Inf)
    lo <- ifelse(ok, a + lam * g, Inf)
    i <- order(sid, -hi, method = "radix")[at]
    j <- order(sid, lo, method = "radix")[at]
    over <- hi[i] > lo[j]
    if (!any(over)) return(lam)
    i <- i[over]
    j <- j[over]
    den <- g[i] + g[j]
    r <- max(ifelse(den > 0, (a[i] - a[j]) / den, Inf))
    # a pair that beats `lam` only by rounding stops it
    if (!(r > lam)) return(lam)
    lam <- r
    if (is.infinite(lam)) return(lam)
  }
}

#' A second pass over the rows: the factors that decide what is exact
#'
#' The rows' R factor (`R`), rotated onto the pooled factor's right singular
#' vectors and back, as the first pass's candidates need
#' (`.mxl_location_space()`); and that of the rows each divided by the sum of
#' its magnitudes (its situation's largest values, `.mxl_row_walker()`), with
#' the norms of these magnitudes so divided: the directions that
#' `.ident_null()` finds on the pair are those whose residual is within the
#' rounding of each row's situation's values, in the mean of the rows'
#' squares, which no situation's magnitudes can set for another. A column's
#' weight is capped at half its own variation so divided (before the
#' constants' levels), over `tau`: a column alone is exact only where it
#' takes one value within every situation (its factor's column is then zero,
#' and its weight 1), as the preparation reads it, and a combination only
#' where it leaves less than half of what its columns vary.
#'
#' In this first pass a row's divisor has every column's magnitudes, so a
#' column that a direction does not involve can shrink the rows where the
#' direction breaks. The directions found are read again (`.ident_parts()`)
#' on the columns that they involve alone, each set of them that shares no
#' column and moves no free constant with the others on its own: what
#' decides that a direction is exact are the magnitudes of its own columns
#' and of those it shares columns or constants with.
#' @param walk `.mxl_row_walker()`'s function.
#' @param R The pooled factor, on unit-norm columns.
#' @param rest A function of a block's rows and their two alternatives: what
#'   the levels leave of them.
#' @param qa,q NULL, or the levels' magnitudes and the levels themselves
#'   (`.mxl_levels()`'s `qa` and `q`).
#' @param tau The tolerance (`.ident_tau()`).
#' @returns List: `R` (the first pass's), `parts` (`.ident_parts()`'s list)
#'   and `exact` (an orthonormal basis of the exact directions, in columns).
#' @noRd
.ident_refine <- function(walk, R, rest, qa, tau, q = NULL) {
  p <- ncol(R)
  first <- .ident_pass(walk, R, rest, qa, tau, list(seq_len(p)), TRUE)[[1L]]
  parts <- .ident_parts(walk, R, rest, qa, tau, .ident_null(first$Rw, first$lam, tau), first, q)
  X <- do.call(cbind, c(list(matrix(0, p, 0L)), lapply(parts, `[[`, "exact")))
  list(R = first$R, parts = parts, exact = .orth(X))
}

#' One pass of `.ident_refine()` over the rows, for sets of columns
#'
#' For each set, each row divided by the sum of the magnitudes of the set's
#' values alone, and its factor on the set's columns alone: a column left
#' out would take any weight where these columns are small, and its rounding
#' would reach theirs through the factor. The sets share the walk.
#' @param walk,R,rest,qa,tau As for `.ident_refine()`.
#' @param sets A list of sets of columns.
#' @param plain Whether to form the rows' unweighted factor too (`R`).
#' @param divs NULL, or a list over the sets: the columns among the set's
#'   whose magnitudes divide its rows (by default all of them), for a set
#'   read with another column's values but not its magnitudes
#'   (`.ident_regain()`).
#' @returns A list over the sets: `cols`, `R` (with `plain`), `Rw` and `lam`
#'   (over `cols`).
#' @noRd
.ident_pass <- function(walk, R, rest, qa, tau, sets, plain = FALSE, divs = NULL) {
  if (!length(sets)) return(list())
  st <- lapply(seq_along(sets), function(i) {
    cols <- sets[[i]]
    k <- length(cols)
    Rc <- R[, cols, drop = FALSE]
    list(cols = cols, div = if (!is.null(divs)) match(divs[[i]], cols),
         V = if (nrow(Rc)) svd(Rc, nu = 0L, nv = k)$v else diag(k),
         M = NULL, Mw = NULL, lw2 = numeric(k), v2 = numeric(k))
  })
  grow <- function(A, rows, V) {
    f <- qr(rbind(A, rows %*% V), LAPACK = TRUE)
    qr.R(f)[, order(f$pivot), drop = FALSE]
  }
  walk(function(Z, a, b, G) {
    if (!nrow(Z)) return(FALSE)
    Y <- rest(Z, a, b)
    H <- if (is.null(qa)) G else G + qa[a, , drop = FALSE] + qa[b, , drop = FALSE]
    for (i in seq_along(st)) {
      x <- st[[i]]
      Hc <- H[, x$cols, drop = FALSE]
      om <- rowSums(if (is.null(x$div)) Hc else Hc[, x$div, drop = FALSE])
      om[om > 0] <- 1 / om[om > 0]
      Yc <- Y[, x$cols, drop = FALSE]
      if (plain) x$M <- grow(x$M, Yc, x$V)
      x$Mw <- grow(x$Mw, Yc * om, x$V)
      x$lw2 <- x$lw2 + colSums((Hc * om)^2)
      x$v2 <- x$v2 + colSums((Z[, x$cols, drop = FALSE] * om)^2)
      st[[i]] <<- x
    }
    FALSE
  }, mags = TRUE)
  lapply(st, function(x) {
    k <- length(x$cols)
    back <- function(A) if (is.null(A)) matrix(0, 0L, k) else A %*% t(x$V)
    v <- sqrt(x$v2)
    list(cols = x$cols, R = if (plain) back(x$M), Rw = back(x$Mw),
         lam = ifelse(v > 0, pmin(sqrt(x$lw2), v / (2 * tau)), 1))
  })
}

#' The exact directions, read on their own columns
#'
#' The directions that a pass found exact (`X`), split into sets that share
#' no column and move no free constant in common (`.ident_components()`);
#' each set is read again on its columns alone (`.ident_check()`), keeping
#' the directions exact there that are within 30 degrees of the set's
#' (`.ident_near_span()`), until a set's directions involve all of the
#' pass's columns. The set's exact directions are found afresh, not among
#' the set's own: those carry the first pass's rounding in every coordinate,
#' which the set's pass can read as a break (an all-zero column's direction,
#' with 4e-15 of another column, is not exact where that column's values are
#' the divisor).
#'
#' A set whose directions involve all of its columns is read whole, but a
#' direction that leaves some of them out is exact only on its own: with
#' `D = C + A + age` exactly and `B = A` but in situations where `C` and `D`
#' are 1e15, `B - A` is exact beside `D - C - A` but not on `A` and `B`
#' alone. So where a set has more than one direction, each subspace that
#' leaves out one of its columns is read on the columns that it involves
#' (`.ident_check()`, all in one walk). Where one does not hold, the set
#' keeps the most exact of those that do (the smallest largest generalized
#' singular value on their own passes), read in turn the same way; if none
#' does, the largest of what they keep. A subspace that leaves out two
#' columns is read only on such a path.
#'
#' The sets of one depth share their walks.
#' @param walk,R,rest,qa,tau,q As for `.ident_refine()`.
#' @param X The exact directions, an orthonormal basis over every column.
#' @param rf The pass that found them.
#' @returns A list over the sets: `cols`, `Rw` and `lam` (their pass's) and
#'   `exact` (an orthonormal basis of their exact directions, over every
#'   column), in the order of a depth-first reading.
#' @noRd
.ident_parts <- function(walk, R, rest, qa, tau, X, rf, q = NULL) {
  if (!ncol(X)) return(list())
  p <- nrow(X)
  comps <- function(Xc, r) {
    .ident_components(Xc, r$Rw, r$lam, tau, q[, r$cols, drop = FALSE],
                      qa[, r$cols, drop = FALSE])
  }
  embed <- function(B, cols) {
    E <- matrix(0, p, ncol(B))
    E[cols, ] <- B
    E
  }
  # a set that took columns back is not split again: its pass reads their
  # coefficients as rounding, which would leave them out again
  item <- function(r, B, path, pool, fixed = FALSE) {
    list(X = embed(B, r$cols), rf = r, path = path, pool = pool, fixed = fixed)
  }
  back <- function(t) length(res[[t]]$pass$cols) > length(tests[[t]]$cols)
  items <- list(item(rf, X[rf$cols, , drop = FALSE], integer(), rf$cols))
  out <- list()
  while (length(items)) {
    tests <- list()
    whom <- list()
    for (a in seq_along(items)) {
      it <- items[[a]]
      if (!ncol(it$X)) next
      cm <- comps(it$X[it$rf$cols, , drop = FALSE], it$rf)
      if (it$fixed || length(cm) == 1L && length(cm[[1L]]$cols) == length(it$rf$cols)) {
        if (ncol(it$X) < 2L) {
          out <- c(out, list(list(cols = it$rf$cols, Rw = it$rf$Rw, lam = it$rf$lam,
                                  exact = it$X, path = it$path)))
          next
        }
        # each subspace that leaves out one column, on the columns it involves
        E <- it$X[it$rf$cols, , drop = FALSE]
        seen <- character()
        for (c in seq_len(nrow(E))) {
          N <- qr.Q(qr(t(E[c, , drop = FALSE]), tol = 0), complete = TRUE)[, -1L, drop = FALSE]
          sets <- comps(E %*% N, it$rf)
          cols <- lapply(sets, function(s) it$rf$cols[s$cols])
          key <- paste(vapply(cols, paste, "", collapse = ","), collapse = "|")
          if (key %in% seen) next
          seen <- c(seen, key)
          for (j in seq_along(sets)) {
            tests <- c(tests, list(list(cols = cols[[j]], basis = sets[[j]]$basis,
                                        pool = setdiff(it$pool, unlist(cols)))))
            whom <- c(whom, list(c(a, length(seen), j)))
          }
        }
      } else {
        cols <- lapply(cm, function(s) it$rf$cols[s$cols])
        for (j in seq_along(cm)) {
          tests <- c(tests, list(list(cols = cols[[j]], basis = cm[[j]]$basis,
                                      pool = setdiff(it$pool, unlist(cols)))))
          whom <- c(whom, list(c(a, 0L, j)))
        }
      }
    }
    if (!length(tests)) break
    res <- .ident_check(walk, R, rest, qa, tau, tests, q)
    who <- do.call(rbind, whom)
    nxt <- list()
    for (a in unique(who[, 1L])) {
      it <- items[[a]]
      mine <- which(who[, 1L] == a)
      if (all(who[mine, 2L] == 0L)) {
        # a split: each set on its own pass, with what it kept
        for (t in mine) {
          others <- unlist(lapply(tests[setdiff(mine, t)], `[[`, "cols"))
          nxt <- c(nxt, list(item(res[[t]]$pass, res[[t]]$found, c(it$path, who[t, 3L]),
                                  setdiff(it$pool, others), back(t))))
        }
        next
      }
      # a set read whole: does every subspace that leaves out a column hold?
      sub <- split(mine, who[mine, 2L])
      ok <- vapply(sub, function(ts) all(vapply(ts, function(t) {
        ncol(res[[t]]$found) == ncol(tests[[t]]$basis)
      }, NA)), NA)
      if (all(ok)) {
        out <- c(out, list(list(cols = it$rf$cols, Rw = it$rf$Rw, lam = it$rf$lam,
                                exact = it$X, path = it$path)))
        next
      }
      kept <- vapply(sub, function(ts) sum(vapply(ts, function(t) ncol(res[[t]]$found), 1L)), 1L)
      worst <- vapply(sub, function(ts) max(vapply(ts, function(t) .ident_gsv(res[[t]]), 1)), 1)
      pick <- if (any(ok)) which(ok)[which.min(worst[ok])] else {
        top <- which(kept == max(kept))
        top[which.min(worst[top])]
      }
      ts <- sub[[pick]]
      for (t in ts) {
        nxt <- c(nxt, list(item(res[[t]]$pass, res[[t]]$found, c(it$path, who[t, 3L]),
                                it$pool, back(t))))
      }
    }
    items <- nxt
  }
  if (!length(out)) return(list())
  # in the order of a depth-first reading: by path
  len <- max(lengths(lapply(out, `[[`, "path")), 1L)
  keys <- vapply(out, function(x) {
    paste(formatC(c(x$path, rep(0L, len - length(x$path))), width = 6L, flag = "0"), collapse = ".")
  }, "")
  lapply(out[order(keys)], function(x) x[c("cols", "Rw", "lam", "exact")])
}

#' Sets of directions read on their own columns
#'
#' Each set's pass (`.ident_pass()`, all in one walk) and its exact
#' directions there within 30 degrees of the set's (`.ident_near_span()`).
#' The pass that found them can have dropped a column that a direction
#' needs: where another column's values are far larger in the rows in which
#' that column varies, its share of the residual there is as small as
#' rounding's. A set that loses directions is read again with each column
#' of its pool (`.ident_regain()`), and takes back those whose directions
#' come back and need them.
#' @param walk,R,rest,qa,tau,q As for `.ident_refine()`.
#' @param tests A list of sets: `cols` (columns), `basis` (an orthonormal
#'   basis over `cols`) and `pool` (the columns that it may take back).
#' @returns A list over the sets: `pass` (their pass's list) and `found` (an
#'   orthonormal basis over `pass$cols`).
#' @noRd
.ident_check <- function(walk, R, rest, qa, tau, tests, q = NULL) {
  key <- vapply(tests, function(t) paste(t$cols, collapse = ","), "")
  u <- !duplicated(key)
  rs <- .ident_pass(walk, R, rest, qa, tau, lapply(tests[u], `[[`, "cols"))[match(key, key[u])]
  found <- lapply(seq_along(tests), function(t) {
    .ident_near_span(.ident_null(rs[[t]]$Rw, rs[[t]]$lam, tau), tests[[t]]$basis)
  })
  lost <- which(vapply(seq_along(tests), function(t) ncol(found[[t]]) < ncol(tests[[t]]$basis), NA))
  if (length(lost)) {
    back <- .ident_regain(walk, R, rest, qa, tau, tests, found, lost, q)
    for (t in lost) if (!is.null(back[[t]])) {
      rs[[t]] <- back[[t]]$pass
      found[[t]] <- back[[t]]$found
    }
  }
  lapply(seq_along(tests), function(t) list(pass = rs[[t]], found = found[[t]]))
}

#' Columns that a set's directions need back
#'
#' Each set that lost directions on its own columns (`lost`), read with the
#' values of one more column of its pool, and with those of the whole pool,
#' but its rows still divided by its own columns' magnitudes alone
#' (`.ident_pass()`'s `divs`, the trials in one walk): a column whose values
#' bring the directions back takes part in them, at a coefficient that the
#' pass which found them took for rounding (where that column's values dwarf
#' the set's). A column whose magnitudes only shrank the rows where the
#' directions break does not bring them back here. The set takes back the
#' columns that do so alone, or else those that the directions found with
#' the whole pool involve (`.ident_components()`), and is read again with
#' them as its own.
#' @param walk,R,rest,qa,tau,q As for `.ident_refine()`.
#' @param tests,found The sets (`.ident_check()`'s) and the directions found
#'   on their own columns.
#' @param lost The sets that lost directions.
#' @returns A list over the sets: NULL, or `pass` and `found` on the set's
#'   columns with those taken back.
#' @noRd
.ident_regain <- function(walk, R, rest, qa, tau, tests, found, lost, q = NULL) {
  out <- vector("list", length(tests))
  pad <- function(B, k) rbind(B, matrix(0, k - nrow(B), ncol(B)))
  tr <- list()
  for (t in lost) {
    pool <- setdiff(tests[[t]]$pool, tests[[t]]$cols)
    for (c in pool) tr <- c(tr, list(list(t = t, add = c, all = length(pool) == 1L)))
    if (length(pool) > 1L) tr <- c(tr, list(list(t = t, add = pool, all = TRUE)))
  }
  if (!length(tr)) return(out)
  rt <- .ident_pass(walk, R, rest, qa, tau, lapply(tr, function(x) c(tests[[x$t]]$cols, x$add)),
                    divs = lapply(tr, function(x) tests[[x$t]]$cols))
  alone <- lapply(seq_along(tests), function(t) integer())
  with_all <- alone
  for (i in seq_along(tr)) {
    t <- tr[[i]]$t
    r <- rt[[i]]
    Xt <- .ident_near_span(.ident_null(r$Rw, r$lam, tau), pad(tests[[t]]$basis, length(r$cols)))
    if (ncol(Xt) <= ncol(found[[t]])) next
    if (length(tr[[i]]$add) == 1L) alone[[t]] <- c(alone[[t]], tr[[i]]$add)
    if (tr[[i]]$all) {
      k0 <- length(tests[[t]]$cols)
      ct <- .ident_components(Xt, r$Rw, r$lam, tau, q[, r$cols, drop = FALSE],
                              qa[, r$cols, drop = FALSE])
      used <- setdiff(unlist(lapply(ct, `[[`, "cols")), seq_len(k0))
      with_all[[t]] <- r$cols[sort(used)]
    }
  }
  take <- lapply(seq_along(tests), function(t) {
    if (length(alone[[t]])) alone[[t]] else with_all[[t]]
  })
  go <- which(lengths(take) > 0L)
  rm <- .ident_pass(walk, R, rest, qa, tau, lapply(go, function(t) c(tests[[t]]$cols, take[[t]])))
  for (j in seq_along(go)) {
    t <- go[j]
    r <- rm[[j]]
    out[[t]] <- list(pass = r, found = .ident_near_span(.ident_null(r$Rw, r$lam, tau),
                                                        pad(tests[[t]]$basis, length(r$cols))))
  }
  out
}

#' How far from exact a set's directions are on its pass
#'
#' The directions are normalized by the triangle of `lam * F`'s QR, not by
#' `chol()` of its cross-product, which squares its condition: rounding
#' weights of many orders can leave the cross-product short of positive
#' definite in the doubles where `lam * F` has full rank. The two triangles
#' differ by the signs of their rows, which singular values ignore. A zero
#' on the triangle's diagonal (a direction that the weights take to 0) gives
#' Inf, as `backsolve()` stops there.
#' @param x `.ident_check()`'s list for a set.
#' @returns The largest generalized singular value of `x$found` on
#'   `x$pass` (`.ident_null()`'s measure), or Inf without directions, where
#'   the weighted directions are singular in the doubles, or where the
#'   normalization is not finite.
#' @noRd
.ident_gsv <- function(x) {
  F <- x$found
  if (!ncol(F)) return(Inf)
  r <- x$pass
  if (!nrow(r$Rw)) return(0)
  U <- qr.R(qr(r$lam * F, tol = 0))
  if (any(diag(U) == 0)) return(Inf)
  M <- r$Rw %*% F %*% backsolve(U, diag(ncol(F)))
  if (!all(is.finite(M))) return(Inf)
  max(svd(M, nu = 0L, nv = 0L)$d)
}

#' Sets of directions that share no column
#'
#' The directions' basis whose vectors are 1 at their own pivot and 0 at the
#' others' (pivoted QR of the basis's rows). A coordinate's share of a
#' vector's residual is at most its size times its column's norm in the
#' pass's factor; the coordinates whose shares add up to at most a quarter
#' of the rounding that the vector is allowed (`.ident_null()`), smallest
#' first, are taken as the arithmetic's and set to 0: a direction found in
#' floating point has every coordinate nonzero, but those that it does not
#' involve have shares of rounding's size, while a coordinate that its
#' exactness needs has a share of the allowance's. The vectors are grouped
#' where they share a column, or move a free constant in common beyond the
#' rounding of its levels: where that constant is pinned, the direction of
#' a pin of either moves the other's columns (`.ident_settle()` reads it on
#' its set).
#' @param X An orthonormal basis, in columns, over the pass's columns.
#' @param Rw,lam The pass's factor and rounding weights.
#' @param tau The tolerance (`.ident_tau()`).
#' @param q,qa NULL, or the constants' levels of the pass's columns and their
#'   magnitudes (`.mxl_levels()`), a row per alternative.
#' @returns A list over the sets: `cols` (the columns that they involve, as
#'   rows of `X`) and `basis` (their vectors, an orthonormal basis over
#'   `cols`).
#' @noRd
.ident_components <- function(X, Rw, lam, tau, q = NULL, qa = NULL) {
  k <- ncol(X)
  piv <- qr(t(X), LAPACK = TRUE)$pivot[seq_len(k)]
  D <- X %*% solve(X[piv, , drop = FALSE])
  D[piv, ] <- diag(k)
  cv <- sqrt(colSums(Rw^2))
  for (i in seq_len(k)) {
    sh <- abs(D[, i]) * cv
    sh[piv[i]] <- Inf
    o <- order(sh)
    D[o[cumsum(sh[o]) <= tau / 4 * sqrt(sum((lam * D[, i])^2))], i] <- 0
  }
  on <- D != 0
  if (!is.null(q)) on <- rbind(on, abs(q %*% D) > tau * (qa %*% abs(D)))
  grp <- seq_len(k)
  repeat {
    moved <- FALSE
    for (i in seq_len(k)) for (j in seq_len(k)) {
      if (grp[i] != grp[j] && any(on[, i] & on[, j])) {
        grp[grp == max(grp[i], grp[j])] <- min(grp[i], grp[j])
        moved <- TRUE
      }
    }
    if (!moved) break
  }
  lapply(split(seq_len(k), grp), function(v) {
    cols <- which(rowSums(on[seq_len(nrow(D)), v, drop = FALSE]) > 0)
    list(cols = cols, basis = .orth(D[cols, v, drop = FALSE]))
  })
}

#' The directions of a space within 30 degrees of another's
#'
#' @param E,B Orthonormal bases, in columns, over the same coordinates.
#' @returns An orthonormal basis of E's directions that make at most 30
#'   degrees with B's span (a cosine of at least sqrt(3)/2): the complement
#'   of `.ident_beyond()`'s.
#' @noRd
.ident_near_span <- function(E, B) {
  if (!ncol(E) || !ncol(B)) return(E[, 0L, drop = FALSE])
  s <- svd(crossprod(B, E), nu = 0L, nv = ncol(E))
  d <- c(s$d, numeric(ncol(E) - length(s$d)))
  E %*% s$v[, d >= sqrt(3) / 2, drop = FALSE]
}

#' The exact directions among some columns
#'
#' Each set of exact directions' pass (`.ident_parts()`) on its columns
#' among these: what is exact among them, read as the sets are.
#' @param parts `.ident_parts()`'s list.
#' @param on The columns.
#' @param tau The tolerance (`.ident_tau()`).
#' @returns An orthonormal basis, in columns, over `on`.
#' @noRd
.ident_exact_on <- function(parts, on, tau) {
  E <- lapply(parts, function(pt) {
    k <- which(pt$cols %in% on)
    if (!length(k)) return(NULL)
    N <- .ident_null(pt$Rw[, k, drop = FALSE], pt$lam[k], tau)
    B <- matrix(0, length(on), ncol(N))
    B[match(pt$cols[k], on), ] <- N
    B
  })
  do.call(cbind, c(list(matrix(0, length(on), 0L)), E))
}

#' The candidates' directions beyond the exact ones
#'
#' @param N An orthonormal basis of the candidates, in columns.
#' @param E One of the exact directions, which need not lie among them (a
#'   combination whose values dwarf its variation is exact without being a
#'   candidate).
#' @returns An orthonormal basis of the candidates' directions that make more
#'   than 30 degrees with the exact ones (a sine above 1/2).
#' @noRd
.ident_beyond <- function(N, E) {
  P <- N - E %*% crossprod(E, N)
  if (!ncol(P)) return(P)
  s <- svd(P, nu = ncol(P), nv = 0L)
  s$u[, s$d > 0.5, drop = FALSE]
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
  if (ncol(B)) Q <- .orth(Q - B %*% crossprod(B, Q))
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
  qr.Q(qr(B, tol = 0), complete = TRUE)[, seq_len(p) > r, drop = FALSE]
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
#'   (units without any included) and, with `mags`, of the rows' magnitudes,
#'   whose `.Machine$double.eps` times is their entries' rounding: each row's
#'   situation's largest values in each column (`.situation_max()`), twice
#'   those for a difference of two of them, `TRUE` to stop.
#' @param alt Where `W` has a row per alternative, the rows' alternatives.
#' @param mags Whether `f` takes the magnitudes: they cost a block's rows
#'   again, so a walk that does not read them does not form them.
#' @param centered NULL, or which columns' magnitudes are their differences'
#'   own, as of their values less each situation's first row's: the model,
#'   without an outside option, cannot tell a column from that
#'   (`.mxl_identification()`'s columns whose values dwarf their variation).
#' @returns The number of units read.
#' @noRd
.walk_units <- function(W, M, Ti, outside, s1, cn, f, alt = NULL, mags = FALSE,
                        centered = NULL) {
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
    sit <- if (mags) rep.int(seq_along(Mc), Mc)
    if (mags) lev <- .situation_max(abs(Z), Mc)[sit, , drop = FALSE]
    if (!outside) {
      first <- cumsum(Mc) - Mc + 1
      Zf <- Z[rep.int(first, Mc), , drop = FALSE]
      Z <- Z - Zf
      Zf <- NULL
      if (mags && any(centered)) {
        lev[, centered] <- .situation_max(abs(Z[, centered, drop = FALSE]), Mc)[sit, , drop = FALSE]
      }
      if (mags) lev <- 2 * lev[-first, , drop = FALSE]
      Z <- Z[-first, , drop = FALSE]
      size <- size - Tc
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
#' leaves about 1e-16 of a row that depends on the others. That allowance is
#' at most half the unit's first norm, so that a unit whose rows vary has a
#' rank of at least one, however little they vary next to their values, as
#' a column alone does (`.ident_refine()`).
#'
#' Given `lev`, each vector also carries the most that rounding can turn it
#' by (`e`, to first order) toward the space that the unit's rows leave out.
#' Its row's own error is its rounding, `.ident_tau()` times its magnitudes
#' column by column, off the unit's vectors so far (a column's share is its
#' distance from their span, so that the direction of a unit with one
#' column varying is exact), with the arithmetic's own rounding. The vector's
#' error adds what the earlier vectors' errors make of the row's
#' coefficients on them: it is the 1-norm of the vector's column in the
#' inverse of the triangle that the unit's rows make over their own errors,
#' as in `.grow_forms()`, where the coefficients combine with their signs;
#' summing the earlier errors times the coefficients' magnitudes instead
#' would compound with each vector, past 1 on units of a few dozen rows.
#' @param Z The units' rows, unit by unit.
#' @param m The number of rows per unit.
#' @param tol The relative tolerance of a unit's rank.
#' @param lev NULL, or the magnitudes, as `.walk_units()` gives them.
#' @returns List: `Q` (the vectors: per step, a row per unit, zero for those
#'   that stopped), `rank` (per unit) and, given `lev`, `e` (the vectors'
#'   errors, as `Q` stacks them, zero for those that stopped).
#' @noRd
.unit_bases <- function(Z, m, tol = 1e-7, lev = NULL) {
  n <- nrow(Z) / m
  u <- rep(seq_len(n), each = m)
  steps <- min(m, ncol(Z))
  q <- e <- list()
  rank <- integer(n)
  if (!is.null(lev)) {
    tau <- .ident_tau(max(ncol(Z), m))
    # each unit's m rows are consecutive: a column each
    floor <- tau * sqrt(colSums(matrix(rowSums(lev^2), m)))
    took <- matrix(0, n, ncol(Z))
    # each row's coefficients on the vectors so far, and per vector, its
    # column of the triangle's inverse, a row per unit
    cf <- matrix(0, nrow(Z), steps)
    inv <- list()
  }
  for (s in seq_len(steps)) {
    ss <- matrix(rowSums(Z^2), m)
    at <- max.col(t(ss), ties.method = "first") + m * (seq_len(n) - 1)
    len <- sqrt(ss[at])
    if (s == 1L) {
      least <- if (is.null(lev)) tol * len else pmin(floor, len / 2)
      first <- len
    }
    live <- len > least
    if (!any(live)) break
    q[[s]] <- Z[at, , drop = FALSE] * ifelse(live, 1 / len, 0)
    if (!is.null(lev)) {
      took <- took + q[[s]]^2
      own <- tau * (rowSums(lev[at, , drop = FALSE] * sqrt(pmax(1 - took, 0))) + first)
      # the inverse of the triangle so far, on the row's coefficients
      v <- matrix(0, n, s - 1L)
      for (j in seq_len(s - 1L)) {
        v[, seq_len(j)] <- v[, seq_len(j)] + inv[[j]] * cf[at, j]
      }
      e[[s]] <- ifelse(live, (rowSums(abs(v)) + own) / len, 0)
      inv[[s]] <- cbind(-v, own) * ifelse(live, 1 / len, 0)
    }
    rank <- rank + live
    if (s < steps) {
      qu <- q[[s]][u, , drop = FALSE]
      cs <- rowSums(Z * qu)
      if (!is.null(lev)) cf[, s] <- cs
      Z <- Z - cs * qu
    }
  }
  list(Q = do.call(rbind, c(list(Z[0L, , drop = FALSE]), q)), rank = rank,
       e = if (!is.null(lev)) as.numeric(unlist(e)))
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
#' @param target The rank at which to stop: the most that the units can
#'   reveal. With the rounding's test, the forms are still read while one of
#'   the basis's columns is weak (`.forms_state()`'s `best` below 1e-7), for
#'   the most each shows of it, but add no column.
#' @param e NULL, or the vectors' errors (`.unit_bases()`), for the
#'   rounding's test (`.grow_forms()`), with `hn` (the largest that
#'   `rows_of()` multiplies a vector's error by, over two) and `st` (its
#'   state).
#' @returns The basis with the new columns.
#' @noRd
.add_forms <- function(B, Q, n, rows_of, target = nrow(B), e = NULL, hn = 1, st = NULL) {
  r <- nrow(Q) / n
  a <- sequence(seq_len(r))
  b <- rep(seq_len(r), seq_len(r))
  total <- n * length(a)
  per <- max(64, floor(2^18 / nrow(B)))
  for (s in if (total) seq(0, total - 1, by = per)) {
    if (ncol(B) >= target && !.forms_weak(st)) break
    t <- s:min(total - 1, s + per - 1)
    u <- t %/% length(a) + 1
    p <- t %% length(a) + 1
    ia <- (a[p] - 1) * n + u
    ib <- (b[p] - 1) * n + u
    rows <- rows_of(Q[ia, , drop = FALSE], Q[ib, , drop = FALSE])
    B <- if (is.null(e)) {
      .grow_basis(B, rows)
    } else {
      .grow_forms(B, rows, 2 * hn * (e[ia] + e[ib] + e[ia] * e[ib]), st, target - ncol(B))
    }
  }
  B
}

#' Whether a basis has a column that no form has shown by 1e-7 of itself
#' @param st NULL, or `.forms_state()`'s state.
#' @noRd
.forms_weak <- function(st) !is.null(st) && any(st$best < 1e-7)

#' The state of the rounding's test of forms
#'
#' @param B The basis to start from, whose columns count as exact.
#' @returns An environment: `err` (each column's error, the most that
#'   rounding can turn it by toward the space that the basis leaves out; NA
#'   for the pooled bound's columns), `best` (the most of each column that a
#'   row has shown, relative to the row's norm; for the pooled bound's
#'   columns, at least that, `.forms_pool_grow()`; once that bound has put
#'   columns in, kept up only below 1e-7, the one level it is read at), `R`
#'   (the triangle of the rows that put the basis's last
#'   `ncol(R)` columns in, over their own errors, `.grow_forms()`; the
#'   columns before these are exact), `pool` (the pooled bound's sums,
#'   `.forms_pool_start()`; NULL once a unit has shown the whole space,
#'   `.mxl_spread_walk()`) and `tri_off` (whether that bound has put columns
#'   in, after which the triangle puts none).
#' @noRd
.forms_state <- function(B) {
  st <- new.env(parent = emptyenv())
  st$err <- numeric(ncol(B))
  st$best <- rep(1, ncol(B))
  st$R <- matrix(0, 0L, 0L)
  st$pool <- NULL
  st$tri_off <- FALSE
  .forms_pool_start(st, B)
  st
}

#' Start the pooled bound on the forms' rank
#'
#' Weyl's inequality: the forms over their errors, `Y`, are off by `F`, a row
#' per form of norm 1 at most, so the exact forms have at least as many
#' independent ones as `Y` has singular values above the spectral norm of
#' `F`, which the root of the sum of its rows' squared norms bounds. Unlike
#' the triangle (`.grow_forms()`), whose columns' errors grow with its size
#' (a square triangle of random rows has a smallest singular value of about
#' one over its size) and must have squares that sum below 1, this counts
#' every form: where the triangle stops, the forms, often several times as
#' many as the columns, can still determine every one with room to spare.
#' The sums run from the walk's first form, with the basis's columns to
#' start from, which count as exact, at `cap` times themselves. The bound is
#' tried only from the first row that the triangle holds back on its
#' columns' errors alone (`at` is infinite until then): where it holds none
#' back, the sums are never read. Any subset of the forms, and any weights,
#' bound their rank, so the triangle's rows count here too, or the forms
#' after its stop could not show more than its columns.
#' A form counts at most `cap` times its unit direction (its error, as
#' weighted, is then below 1): without that, the most precise forms' squares
#' would make the rounding of the sums, which grows with their trace, hide
#' what the others show; with it, that rounding is about a quarter of the
#' forms' number at most. `G`'s lower triangle holds the sums, added in
#' place (`.ident_add_outer()`): each copy of `G` takes `8 p^2` bytes.
#' @param st The state (`.forms_state()`), updated.
#' @param B The basis to start from, whose columns count as exact.
#' @returns `st`, invisibly, with `pool`: an environment of `G` (the sum of
#'   the forms' outer products, over their errors, on its lower triangle),
#'   `m` (the forms summed), `noise` (the sum of their errors' squares, as
#'   weighted, with the rounding of the weighting), `calls` and `rows` (the
#'   sums' number and largest size), `cap`, `at` (the number of forms at
#'   which to try the bound next) and `tried` (the number at which it was
#'   tried last).
#' @noRd
.forms_pool_start <- function(st, B) {
  p <- nrow(B)
  pl <- new.env(parent = emptyenv())
  pl$G <- matrix(0, p, p)
  pl$m <- 0
  pl$noise <- 0
  pl$calls <- 0L
  pl$rows <- 0L
  # as `.forms_pool_grow()` allows for rounding, with `.add_forms()`'s sums
  pl$cap <- 1 / (2 * sqrt((p^2 + max(64, 2^18 / p)) * .Machine$double.eps))
  if (ncol(B)) {
    # exact columns, at `cap`: no error but the weighting's rounding
    .ident_add_outer(pl$G, B * pl$cap)
    pl$noise <- ncol(B) * (.Machine$double.eps * pl$cap)^2
    pl$m <- ncol(B)
    pl$calls <- 1L
    pl$rows <- ncol(B)
  }
  pl$at <- Inf
  pl$tried <- 0
  st$pool <- pl
  invisible(st)
}

#' Add forms to the pooled bound's sums
#'
#' A form within its error of zero is left out: weighted, it adds at most 1
#' to any of `G`'s eigenvalues and at least 1 to `noise`, so it cannot
#' raise the count (the units' vectors whose pairs give exact zeros are such
#' forms). `m` counts the forms summed.
#' @param st The state (`.forms_state()`), with `pool`, updated.
#' @param R The forms, a column each.
#' @param nr Their norms.
#' @param err Their errors, the arithmetic's included (`.grow_forms()`).
#' @returns `st`, invisibly.
#' @noRd
.forms_pool_add <- function(st, R, nr, err) {
  pl <- st$pool
  on <- which(nr > err)
  if (length(on)) {
    den <- pmax(err[on], nr[on] / pl$cap)
    .ident_add_outer(pl$G, R[, on, drop = FALSE] / rep(den, each = nrow(R)))
    # the division's rounding moves a weighted form by less than eps * cap
    pl$noise <- pl$noise + sum((err[on] / den + .Machine$double.eps * pl$cap)^2)
    pl$m <- pl$m + length(on)
    pl$calls <- pl$calls + 1L
    pl$rows <- max(pl$rows, length(on))
  }
  invisible(st)
}

#' Add the directions that the pooled bound shows to a basis
#'
#' The forms over their errors have at least as many independent exact
#' counterparts as `G` has eigenvalues above `noise`, once rounding is
#' allowed for: of the sums, `G`'s entries by `rows + calls` times the
#' machine epsilon times the sums of their terms' magnitudes, whose matrix
#' `G`'s trace bounds in norm, and of the eigenvalues, a backward error of
#' `p^2` times the epsilon times `G`'s norm. Where that count exceeds the
#' basis's columns, the basis takes, orthogonal to them, the directions that
#' the forms show most, `G`'s leading eigenvectors there, and the triangle
#' puts no more columns in (its bounds would not cover these). For each new
#' column, `best` is the root of its share of `G`'s trace, which the most
#' that a form shows of it is at least (or that most over the current call's
#' forms, if more).
#' @param B The basis.
#' @param st The state (`.forms_state()`), with `pool`, updated.
#' @param target The most columns the basis can have.
#' @param R,nr NULL, or the current call's forms, a column each, and their
#'   norms.
#' @returns The basis, with the new columns.
#' @noRd
.forms_pool_grow <- function(B, st, target, R = NULL, nr = NULL) {
  pl <- st$pool
  pl$at <- 4 * pl$m
  pl$tried <- pl$m
  p <- nrow(pl$G)
  k <- ncol(B)
  eps <- .Machine$double.eps
  tr <- sum(diag(pl$G))
  thr <- pl$noise * (1 + (pl$rows + pl$calls + 2) * eps) + (p^2 + pl$rows + pl$calls) * eps * tr
  # `eigen()` reads the lower triangle, where the sums are
  lam <- eigen(pl$G, symmetric = TRUE, only.values = TRUE)$values
  r <- min(target, sum(lam > thr))
  if (r <= k) return(B)
  .ident_fill_upper(pl$G)
  Z <- if (k) qr.Q(qr(B, LAPACK = TRUE), complete = TRUE)[, seq_len(p) > k, drop = FALSE] else diag(p)
  ev <- eigen(crossprod(Z, pl$G %*% Z), symmetric = TRUE)
  N <- Z %*% ev$vectors[, seq_len(r - k), drop = FALSE]
  show <- sqrt(pmax(ev$values[seq_len(r - k)], 0) / tr)
  if (!is.null(R)) {
    now <- abs(crossprod(N, R)) / rep(pmax(nr, .Machine$double.xmin), each = r - k)
    show <- pmax(show, apply(now, 1L, max))
  }
  st$best <- c(st$best, show)
  st$err <- c(st$err, rep(NA_real_, r - k))
  st$tri_off <- TRUE
  cbind(B, N)
}

#' The pooled bound's last try, once the forms end
#'
#' Where the triangle has held a row back (`at` is finite) and forms have
#' come in since the bound was last tried.
#' @param B The basis.
#' @param st The state (`.forms_state()`), updated.
#' @param target The most columns the basis can have.
#' @returns The basis, with any new columns.
#' @noRd
.forms_pool_end <- function(B, st, target) {
  pl <- st$pool
  if (!is.null(pl) && is.finite(pl$at) && ncol(B) < target && pl$m > pl$tried) {
    B <- .forms_pool_grow(B, st, target)
  }
  B
}

#' Add rows to a basis, as far as rounding cannot account for them
#'
#' `.grow_basis()`, with a row's least norm off the basis set by its errors,
#' not by 1e-7: its own error (`err`, with what it can owe to the
#' arithmetic, `.ident_tau()` of its norm), and what the basis's columns'
#' errors make of its coefficients on them.
#'
#' Each row that put a column in is off by at most its own error, so the
#' rows, over their errors, are off by at most 1 each. The basis's columns
#' are these rows times the inverse of their triangle (a column per row: its
#' coefficients on the columns before its own, and its residual, over its
#' error), so a combination `c` of the columns is within the 1-norm of that
#' inverse times `c` of the space that the exact rows span. A column's error
#' is the 1-norm of its column of the inverse: its residual's error over the
#' residual, where that error is the row's own and the inverse on its
#' coefficients. There the earlier columns' errors combine with the
#' coefficients' signs; their sum, times the coefficients' magnitudes, would
#' compound with each column, past 1 at a few hundred.
#'
#' The triangle is on the columns as kept: made orthogonal to the basis
#' again, a new column turns its sign where its leading coordinate is zero
#' (`.orth()`), and its row of the triangle turns with it. A column's error
#' below 1 holds it to the row that put it in, not the columns together: so
#' the columns' errors' squares must sum below 1, and a unit combination of
#' them is then within the root of that sum of the exact rows' span, which
#' has as many dimensions as the columns.
#'
#' The rows whose residuals exceed their own errors go in by a pivoted QR on
#' their residuals over these bounds (with the columns' errors times the
#' coefficients' magnitudes), the most significant first, while the errors'
#' squares sum below 1: a column's error is 1 or more where its residual is
#' within it, so a small residual gives a direction known only to that
#' degree. Every row beyond its own error also goes into a bound that counts
#' them all, from the walk's first (`.forms_pool_start()`,
#' `.forms_pool_add()`). From the first row held back so, by the columns'
#' errors alone, that bound is tried: at once where the rows number twice
#' the most columns, else once they do, then as their number grows fourfold,
#' and once the forms end (`.forms_pool_end()`, in `.mxl_spread_walk()` and
#' `.mxl_pooled_rank()`); where it shows more directions, the basis takes
#' them, and the triangle stops. For each column the most that a row shows
#' of it, relative to the row's norm, is kept: where that stays below 1e-7,
#' the units reveal the direction only weakly.
#' @param B The basis, in columns.
#' @param rows A matrix with a row per vector to add.
#' @param err The rows' errors.
#' @param st The state (`.forms_state()`), updated.
#' @param room The most columns to add.
#' @returns The basis with the new columns.
#' @noRd
.grow_forms <- function(B, rows, err, st, room = Inf) {
  target <- ncol(B) + room
  R <- t(rows)
  nr <- sqrt(colSums(R^2))
  err <- err + .ident_tau(nrow(R)) * nr
  B <- .forms_triangle(B, R, nr, err, st, room)
  if (!is.null(st$pool)) {
    .forms_pool_add(st, R, nr, err)
    if (ncol(B) < target && st$pool$m >= st$pool$at) B <- .forms_pool_grow(B, st, target, R, nr)
  }
  B
}

#' The triangle's part of `.grow_forms()`
#' @param B,st,room As for `.grow_forms()`.
#' @param R The rows, a column each.
#' @param nr Their norms.
#' @param err Their errors, the arithmetic's included.
#' @returns The basis with the new columns.
#' @noRd
.forms_triangle <- function(B, R, nr, err, st, room) {
  if (st$tri_off) {
    # the pooled bound's columns have no error for the triangle to build on:
    # the rows only show how much they reveal of the columns still weak
    wk <- which(st$best < 1e-7)
    if (length(wk)) {
      show <- abs(crossprod(B[, wk, drop = FALSE], R)) /
        rep(pmax(nr, .Machine$double.xmin), each = length(wk))
      st$best[wk] <- pmax(st$best[wk], apply(show, 1L, max))
    }
    return(B)
  }
  C <- matrix(0, ncol(B), ncol(R))
  for (pass in 1:2) if (ncol(B)) {
    Cp <- crossprod(B, R)
    R <- R - B %*% Cp
    C <- C + Cp
  }
  w <- err
  if (ncol(B)) {
    show <- abs(C) / rep(pmax(nr, .Machine$double.xmin), each = nrow(C))
    st$best <- pmax(st$best, apply(show, 1L, max))
    w <- w + colSums(abs(C) * st$err)
  }
  keep <- sqrt(colSums(R^2)) > err & nr > 0
  if (!any(keep) || room < 1) return(B)
  R <- R[, keep, drop = FALSE]
  err <- err[keep]
  w <- w[keep]
  nr <- nr[keep]
  k1 <- ncol(st$R)
  q <- qr(R / rep(w, each = nrow(R)), LAPACK = TRUE)
  piv <- q$pivot[seq_len(min(c(dim(q$qr), room)))]
  nt <- length(piv)
  # the rows over their own errors: their coefficients on the new vectors,
  # each up to its residual; one within its own error cannot go in
  Rn <- qr.R(q)[seq_len(nt), seq_len(nt), drop = FALSE] * rep(w[piv] / err[piv], each = nt)
  nt <- match(FALSE, abs(diag(Rn)) > 1, nomatch = nt + 1L) - 1L
  if (!nt) return(B)
  piv <- piv[seq_len(nt)]
  Rn <- Rn[seq_len(nt), seq_len(nt), drop = FALSE]
  # the new columns of the triangle's inverse: Rn's own inverse, under the
  # old triangle's inverse on the rows' coefficients on the old columns
  Ni <- backsolve(Rn, diag(nt))
  d <- colSums(abs(Ni))
  if (k1) {
    top <- C[ncol(B) - k1 + seq_len(k1), keep, drop = FALSE][, piv, drop = FALSE] /
      rep(err[piv], each = k1)
    d <- d + colSums(abs(backsolve(st$R, top %*% Ni)))
  }
  # the columns' errors' squares, these with the triangle's before, sum
  # below 1: then every unit combination of the columns is within 1 of the
  # exact rows' span (one by one, each below 1, two rows 0.79 of their
  # errors from one exact row would count twice)
  k <- match(FALSE, !is.na(d) & sum(st$err^2) + cumsum(d^2) < 1, nomatch = nt + 1L) - 1L
  # a row whose residual exceeds its own error, held back by the columns'
  # errors alone: from here on the pooled bound is tried, on every form
  # since the walk's first
  if (k < nt && !is.null(st$pool) && is.infinite(st$pool$at)) {
    st$pool$at <- max(st$pool$m, 2 * min(ncol(B) + room, nrow(B)))
  }
  if (!k) return(B)
  Q <- qr.Q(q)[, seq_len(k), drop = FALSE]
  new <- Rn[seq_len(k), seq_len(k), drop = FALSE]
  if (ncol(B)) {
    # made orthogonal to the basis again, a vector turns its sign where
    # LAPACK's leading entry is zero or rounding, and so must its row of the
    # triangle: later rows' coordinates are on the basis as kept
    Q0 <- Q
    Q <- .orth(Q0 - B %*% crossprod(B, Q0))
    new <- new * ifelse(colSums(Q * Q0) < 0, -1, 1)
  }
  st$err <- c(st$err, d[seq_len(k)])
  st$R <- if (k1) {
    rbind(cbind(st$R, top[, seq_len(k), drop = FALSE]), cbind(matrix(0, k, k1), new))
  } else {
    new
  }
  st$best <- c(st$best, apply(abs(crossprod(Q, R)) / rep(nr, each = k), 1L, max))
  cbind(B, Q)
}

#' The most that the units can reveal of the spread
#'
#' Every unit's row space lies in the pooled one, `Qw`'s: the rank of the
#' pooled basis's own pairs. Where that space is the whole one, these are the
#' covariance's every entry, and where these determine every parameter
#' (`whole`), no rank needs computing.
#' With `exact`, the forms count down to rounding (`.grow_forms()`), with
#' the pooled bound's last try once they end (`.forms_pool_end()`): a rank
#' too high only makes the walk read every unit, one too low would stop it
#' before a unit that reveals a weak direction.
#' @param Qw An orthonormal basis of `W`'s pooled within row space, in
#'   columns.
#' @param rows_of,B,whole,exact,hn As for `.mxl_spread_walk()`.
#' @returns A rank, the number of parameters at most.
#' @noRd
.mxl_pooled_rank <- function(Qw, rows_of, B, whole, exact = FALSE, hn = 1) {
  if (whole && ncol(Qw) == nrow(Qw)) return(nrow(B))
  st <- if (exact) .forms_state(B)
  B <- .add_forms(B, t(Qw), 1, rows_of,
                  e = if (exact) rep(.ident_tau(nrow(Qw)), ncol(Qw)), hn = hn, st = st)
  ncol(if (exact) .forms_pool_end(B, st, nrow(B)) else B)
}

#' What the units reveal of the random coefficients' covariance
#'
#' The span of every unit's rows (`.add_forms()`): never more columns than
#' the model has spread parameters, whatever the number of forms. The walk
#' stops at `target` rows, the most any unit could add up to, and with
#' `exact` once no form has shown one of them by less than 1e-7 of itself
#' alone, so that the units that reveal a direction strongly count wherever
#' they are in the data. With `exact`, where the walk ends short of `target`
#' after the triangle has held rows back (`.grow_forms()`), the pooled bound,
#' whose sums run from the walk's first form, is tried once more
#' (`.forms_pool_end()`).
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
#'   preparation's rule (b), as its levels QR); with it, the units' forms
#'   count as far as their rounding cannot account for them (`.grow_forms()`),
#'   and a unit whose rows span the whole space reveals it all only where its
#'   vectors' errors are within 1e-9.
#' @param span With `exact`, an orthonormal basis of the pooled rows' space
#'   but for rounding (`.mxl_w_within()`): the units are read within it, so
#'   that no unit reveals a direction that the pooled rows leave to rounding.
#' @param hn With `exact`, the largest that `rows_of()` multiplies a vector's
#'   error by, over two: the spectral norm of the point's `H`.
#' @param centered As for `.walk_units()`.
#' @returns List: `B` (an orthonormal basis of the rows, in columns), `read`
#'   (the units read) and, with `exact`, `best` (for each column, the most
#'   that a row has shown of it, relative to the row's norm).
#' @noRd
.mxl_spread_walk <- function(W, M, Ti, outside, s1, cn, rows_of, B, target, whole,
                             alt = NULL, exact = FALSE, span = NULL, hn = 1,
                             centered = NULL) {
  # the target first (`.mxl_pooled_rank()`): its pooled sums, a square matrix
  # in the parameters, are no longer referenced when the walk makes its own
  # (R frees them at a collection of its choosing)
  force(target)
  if (ncol(B) >= target) return(list(B = B, read = 0L, best = if (exact) rep(1, ncol(B))))
  st <- if (exact) .forms_state(B)
  done <- function(read) list(B = B, read = read, best = if (exact) st$best)
  P <- if (exact && !is.null(span) && ncol(span) < nrow(span)) tcrossprod(span)
  read <- .walk_units(W, M, Ti, outside, s1, cn, function(Z, size, lev = NULL) {
    if (!is.null(P)) Z <- Z %*% P
    for (m in unique(size[size > 0])) {
      ub <- .unit_bases(.size_rows(Z, size, m), m,
                        lev = if (exact) .size_rows(lev, size, m))
      full <- ub$rank == ncol(Z)
      if (exact && any(full)) {
        full <- full & apply(matrix(ub$e, length(ub$rank)), 1L, max) * hn <= 1e-9
      }
      if (whole && any(full)) {
        B <<- diag(nrow(B))
        if (exact) {
          # the whole space, exactly: the walk ends here, with no use for
          # the pooled bound
          st$err <- numeric(nrow(B))
          st$best <- rep(1, nrow(B))
          st$R <- matrix(0, 0L, 0L)
          st$pool <- NULL
          st$tri_off <- FALSE
        }
      } else {
        B <<- .add_forms(B, ub$Q, length(ub$rank), rows_of, target, ub$e, hn, st)
      }
      if (ncol(B) >= target && !.forms_weak(st)) return(TRUE)
    }
    FALSE
  }, alt, mags = exact, centered = centered)
  if (exact) B <- .forms_pool_end(B, st, target)
  done(read)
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
#' within it: a column alone keeps any variation, `.unit_bases()`). Their law
#' depends on Sigma through its entries on c_l, the covariances D_n Sigma_nl,
#' and the covariance of D_n c_n, which their two moments give. This is the
#' first two, over all the units, as linear functions of Sigma's entries:
#' some of Sigma's entries, and some combinations of others. Each such
#' function reads a few entries, so the rows are never formed as a matrix
#' over all K (K + 1) / 2 entries (K^4 / 4 doubles at most): the function
#' returned picks the entries of the changes it is given.
#' @param W,M,Ti,outside,s1,cn,alt,centered As for `.walk_units()`.
#' @param logn Which coefficients are log-normal.
#' @returns A function of a matrix of changes of Sigma, a row per entry in
#'   `.mxl_sigma_moves()`'s order, that returns the rows' changes along them:
#'   a row per function and a column per change.
#' @noRd
.mxl_lognormal_rows <- function(W, M, Ti, outside, s1, cn, logn, alt = NULL,
                                centered = NULL) {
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
      on <- per_unit(Zm[, l, drop = FALSE]^2) > 0
      both <<- both | crossprod(on + 0) > 0
      if (!length(n)) next
      Q <- .unit_bases(Zm[, n, drop = FALSE], m, lev = Lm[, n, drop = FALSE])$Q
      for (i in seq_along(l)) if (ncol(spans[[i]]) < length(n)) {
        spans[[i]] <<- .grow_basis(spans[[i]], Q[rep_len(on[, i], nrow(Q)), , drop = FALSE])
      }
    }
    all(both) && all(vapply(spans, ncol, 1L) == length(n))
  }, alt, mags = TRUE, centered = centered)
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
#' the sample's size does not enter. One whose effect is below 1e-7 of
#' effects of order one is the zero that it amounts to, and the point puts it
#' at 0: the units' forms count down to rounding (`.grow_forms()`), so a pin
#' at a tiny value would otherwise let them tell apart what it multiplies,
#' through that tiny value alone. Above `cap`, all the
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
    l[fixed & size < log(1e-7)] <- 0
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
#' The pivots come in this order: among the parameters that can be pinned at
#' 0, the parameter of a column whose values dwarf its variation within
#' situations (`ill`), then one with a finite end of its range (others must
#' be able to absorb its pin, and an unbounded one always can), an unbounded
#' one, then those that cannot be pinned at 0, whose bounds exclude it or
#' that `concentrate_out_asc` solves; within each, `.mxl_pivot_priority()`'s.
#' The utilities that the kernels compute from such a column's values carry
#' rounding of `ill` times its effect (`lam` times the doubles' epsilon).
#' Pinned at 0, a fixed coefficient takes the column out of them, and a
#' random coefficient's mean takes out its own part: its spread's stays, as
#' in the unchecked fit, and a log-normal mean leaves the column at a shift
#' of 1, with the rounding, relative to its effect, that it had at exp(mu).
#' Absorbing another pin's effect, such a column's coefficient moves by that
#' effect times the ratio of the two columns' shares of the direction (on
#' columns of unit variation), which can grow it by the ratio of the
#' column's values to its variation, and so does that rounding: a pin is
#' `swamped` where this passes 2^-20 of the effect and twice the rounding
#' that the pivot's own column gave it (equal columns tie but for the
#' direction's own rounding, and the order decides). In q = s + 1e-15 (w -
#' x / 2), with s one value per situation, a pin of w's mean had q absorb it
#' with a coefficient of order 1e15, whose rounding the fit could not undo:
#' the maximum fell by 36 log-likelihood units. With x3 = x1 + x2 + 1e-5 z
#' and q = s + 1e-15 z, a pin of x1 needs q's coefficient at 2.6e13, where
#' the rounding is 3.4e-6 of the effect but which the fit does not reach
#' from its start: it fell 0.35 units short. A pivot moves the directions by
#' more than 1e-3 of what the most moved parameter does, where one can: a
#' smaller one normalizes them badly. Where one of those pins would restrict
#' the fit, or is swamped, other sets of pivots are tried, in that order, for
#' one whose pins all pass: among the directions that share a parameter,
#' directly or through others, and among their first parameters where these
#' have more than 5000 sets; then sets whose pivots move by down to 1e-12 of
#' the most, each pivot needed (`.ident_settle()`). Where none passes, the
#' first set is returned, and the fit stops (`.mxl_ident_respond()`). Its
#' message names the pins by hand that pass the same tests (at 0 where the
#' bounds allow it, elsewhere at a value they allow, which leaves the column
#' in the utilities, as a log-normal mean's pin leaves it at any value):
#' along the direction the pin moves, where with it the check's own pins of
#' the rest pass (among its first pivots and 64 other sets of them), and
#' elsewhere in every direction that moves it; and the columns of the
#' directions held whose rounding swamped a pin tried or would swamp one by
#' hand; and it says whether a set would pass with the bounds dropped, and
#' with those columns computed again, as the bounds are or with them
#' dropped. Where none would, it offers pins by hand for after the
#' computing, and names too every column whose rounding would then swamp
#' one of them, in any direction: no column counts as computed again that
#' the message does not name. A pivot that its own settled direction does
#' not move is passed over: the rounding of a column's values can give a
#' constant a row in the null space that the settled direction drops.
#'
#' The directions found are read again on the rows (`certify`,
#' `.ident_certify()`): one that a row breaks by more than its rounding is
#' settled again on the supports that it has not tried, from its pooled
#' coordinates and then from its settled direction, and the first that the
#' rows keep replaces it; otherwise it is no pin, and it is returned in the
#' attribute `rejected`: the likelihood identifies it, through variation
#' that the pooled search took for rounding (`.mxl_near()` reports it where
#' that variation is small). Where the rows keep a direction only with its
#' coefficients refitted or with other constants' moves than its own, it
#' takes those. Where these move another pin's pivot, a constant (the rows'
#' reading leaves every level free, so its refit can trade the direction
#' for another dependence's combination with it, or move a level by its
#' rounding), it is read again with the other pins' constants held at no
#' move (`hold_line()`; a joined group's held constants at the group's
#' level, which is free, `.ident_certify()`): as it is, then what the other
#' pins leave of the line that the rows keep, as it is and settled on its
#' supports, then its core's other supports, and then that line with its
#' coordinates below the settle's cutoffs dropped. Where the rows keep one,
#' that is the direction pinned; where they keep none, it was the other
#' pins' dependences again but for variation that the pooled search took
#' for rounding, which identifies what is left: no pin, and returned in
#' `rejected`. A line past the doubles' range is held. A direction that the
#' rows keep is pinned or held: its pin stands at its pivot where the tests
#' pass there and, where the rows' reading moved another pin's pivot or
#' the tests read it otherwise, where it moves the direction by more than
#' 1e-3 of what it moves the most, each move times its column's norm
#' (`big()`, as the search's first sets of pivots do); else at the first
#' other of its parameters, in the pivots' order, that passes both and that
#' no other direction moves; else it is held, with what the fit's stop
#' offers, as for a block of its own (`remedies()`; `small` where only the
#' size held it). Where any that the rows keep is held, by these tests or
#' by the search's on the pooled factor, its pivots as they stand with its
#' rounding dropped (a column that it moves only by that rounding can be
#' bounded, and its sign push the pin past the bound) and then other pivots
#' for all of them are tried on the rows' own directions (`repivot()`), and
#' the first set whose pins pass and whose directions the rows keep, each
#' with the others' constants held, replaces them.
#'
#' @param sx `.mxl_location_space()`'s list.
#' @param sp The specification.
#' @param ill By position in theta, the rounding of the utilities of each
#'   parameter's column relative to its effect (`lam` times the doubles'
#'   epsilon) where the column varies within situations by less than 2^-32
#'   of its values, and 0 elsewhere.
#' @param certify NULL, or a function of a list of directions (as
#'   `.mxl_alias()` returns them) and, for each, of the inside alternatives
#'   whose constants it holds (`hold`), as `.ident_certify()`: whether the
#'   rows keep each, and the constants' moves with which they do.
#' @returns List of directions, as `.mxl_alias()` returns them, with `swamped`
#'   (positions in theta: the parameters whose columns' rounding would swamp
#'   its pin), `ill` (those of its parameters whose columns' values dwarf
#'   their variation) and, where no set passes, `rough` (the parameters whose
#'   columns its paragraph says to compute again: those of its own that are,
#'   and, for a direction held where pins by hand are offered for after the
#'   computing, or that has no column of its own to compute again and no pin
#'   by hand as the columns are, those whose columns' rounding would swamp one
#'   of its `who`), `free` (whether a set would pass with the bounds dropped),
#'   `who` (the parameters that can be pinned by hand: all but those that
#'   `concentrate_out_asc` solves), `hand` (those of them whose pin by hand
#'   passes: along the direction it moves, where with it the check's own pins
#'   of the rest of the block pass (among its first pivots and 64 other sets
#'   of them), and elsewhere in every direction of the block that moves it;
#'   but those of the columns first named), `hand_sw` (`par`, those whose pin
#'   by hand does not, and `by`, for each, the parameters whose columns'
#'   rounding would swamp it, in those directions), `again` and `again_free`
#'   (whether, with the block's columns to compute again computed again, a set
#'   would pass, as the bounds are and with them dropped, on directions that
#'   do not move a pin's pivot by less than the stored rounding of such a
#'   column); these are empty or `FALSE` elsewhere; and `small` and `top`
#'   (for a direction held only because its pivot's move is below 1e-3 of the
#'   largest, the ratio of the two, each times its column's norm, and the
#'   largest's position in theta; 0 and empty elsewhere). With `certify`,
#'   the attribute `rejected`: the directions that the rows break, each a
#'   list of `v` (over `cand`) and `on`.
#' @noRd
.mxl_location_pins <- function(sx, sp, ill = numeric(), certify = NULL) {
  null <- sx$null
  d <- ncol(null)
  if (!d) return(list())
  cand <- sx$cand
  n <- length(cand)
  logn <- cand %in% sp$idx$mu[sp$rc_dist == 1L]
  rr <- if (length(ill)) ill[cand] else numeric(n)
  rr[is.na(rr)] <- 0
  # pinned at 0, a log-normal mean leaves its column in at a shift of 1
  gone <- !logn
  # the pivots' order and the pins' tests under the bounds lo and up, with r
  # the rounding of the parameters' columns
  rules <- function(lo, up, r = rr) {
    low_end <- is.finite(lo) | logn
    up_end <- is.finite(up)
    can0 <- lo <= 0 & up >= 0 & !cand %in% sp$solved
    # columns taken as computed again: rounding `r` below the stored `rr`
    redo <- r < rr
    # the parameters of such columns whose share of the pin would carry more
    # rounding than 2^-20 of it, and than twice what the pivot's own column
    # gave it (equal columns tie but for the direction's own rounding); and
    # a log-normal pivot whose own column keeps more than 2^-20 at the pin.
    # The stored columns give the directions only up to their rounding, so
    # where a column is taken as computed again, a pin whose direction moves
    # its pivot by less than that column's stored rounding of its share
    # (its own column's included) may hold on a direction that the stored
    # columns owe to rounding, and is not counted on either. A direction
    # that does not move its pivot (first()'s last resort) gets NA here, so
    # that it is held
    swamped <- function(v, on, piv) {
      a <- setdiff(on, piv)
      c(if ((!gone[piv] && r[piv] > 2^-20) || (redo[piv] && rr[piv] > 1)) piv,
        a[r[a] * abs(v[a] / v[piv]) > max(2^-20, 2 * r[piv]) |
            (redo[a] & rr[a] * abs(v[a] / v[piv]) > 1)])
    }
    stuck <- function(v, on, piv) {
      a <- setdiff(on, piv)
      at_low <- lo[piv] == 0
      at_up <- up[piv] == 0
      rises <- !((at_low & v[a] > 0) | (at_up & v[a] < 0))
      falls <- !((at_low & v[a] < 0) | (at_up & v[a] > 0))
      a[(up_end[a] & rises) | (low_end[a] & falls)]
    }
    # the directions of a core basis with these pivots; one whose settled
    # direction does not move its pivot is not `ok`, nor one whose pivot the
    # settle does not need (`spare`). NULL where the doubles cannot solve for
    # them (solve()'s own test): a core of directions normalized at their
    # pivots can be conditioned far worse than its span. `hold`: whether a
    # dependence that the other directions span leaves the pivot needed (the
    # settle's `hold`)
    pins_at <- function(core, piv, hold = FALSE) {
      M <- sx$full(core)[piv, , drop = FALSE]
      if (length(piv) && !(rcond(M) >= .Machine$double.eps)) return(NULL)
      D <- core %*% solve(M)
      Df <- if (hold) sx$full(D)
      lapply(seq_along(piv), function(k) {
        s <- .ident_settle(sx$ex, D[, k], piv[k], piv[-k],
                           hold = if (hold) Df[, -k, drop = FALSE])
        list(piv = piv[k], v = s$v, on = s$on, ok = s$ok && isTRUE(s$v[piv[k]] != 0),
             spare = s$spare, core = D[, k], fixed = !can0[piv[k]],
             stuck = stuck(s$v, s$on, piv[k]), swamped = swamped(s$v, s$on, piv[k]))
      })
    }
    list(can0 = can0, pins_at = pins_at, stuck = stuck, swamped = swamped,
         pri = order(!can0, !(r > 0 & gone), !(low_end | up_end), match(cand, sp$priority)))
  }
  # directions `ds` over the parameters, each 1 at its own pivot and 0 at
  # the others' (the settle's `hold`): NULL where the doubles cannot solve
  # for them, and the settle then holds no dependence
  span_of <- function(ds) {
    V <- matrix(vapply(ds, `[[`, numeric(n), "v"), n)
    if (!ncol(V)) return(V)
    B <- V[vapply(ds, `[[`, 0L, "piv"), , drop = FALSE]
    if (!all(is.finite(V)) || !(rcond(B) >= .Machine$double.eps)) return(NULL)
    V %*% solve(B)
  }
  # the parameters of a direction that can be pinned by hand: all but those
  # that concentrate_out_asc solves
  pinnable <- function(x) {
    v <- x$v
    x$on[!cand[x$on] %in% sp$solved & is.finite(v[x$on]) & v[x$on] != 0]
  }
  # a pin by hand of `q` alone, as the check would take it: with q fixed,
  # a set of the check's own pins (rules `R`) of the rest of the block's
  # subspace `s`, and q's direction that keeps them. NULL where none passes
  # (as where pins of several dependences combine), or none of the first
  # pivots and 64 other sets of them (the search's sets that pass come
  # early, the sets that fail are many where blocks are large)
  one_pin <- function(s, q, R) {
    k <- ncol(s$own)
    rest <- integer()
    if (k > 1L) {
      turn <- svd(sx$full(s$core)[q, , drop = FALSE], nu = 0L, nv = k)$v[, -1L, drop = FALSE]
      core <- s$core %*% turn
      basis <- .orth(sx$full(core))
      if (length(.null_pivots(basis, R$pri)) < k - 1L) return(NULL)
      f <- first(R, basis, core)
      if (is.null(f)) return(NULL)
      t <- search(f, R, 64L)
      if (!is.null(t$core)) return(NULL)
      rest <- vapply(t$dirs, `[[`, 0L, "piv")
    }
    # as search() takes a set of pivots
    piv <- c(q, rest)
    len <- sqrt(rowSums(s$own^2))
    if (!(min(svd(s$own[piv, , drop = FALSE], 0L, 0L)$d) > 1e-12 * max(len))) return(NULL)
    x <- R$pins_at(s$core, piv)
    if (!is.null(x) && x[[1L]]$ok) x[[1L]]
  }
  # pins by hand of parameters `p` of a block's subspace `s` (`who`, each
  # direction's pinnable parameters): at 0 where the bounds allow it,
  # elsewhere at a value they allow, which leaves the parameter's column in
  # the utilities, as a log-normal mean's pin does at any value. Each is
  # swamped as the check's own pins are: by the rounding of the columns
  # that absorb it, and by its own column's where that stays (r, the
  # columns' rounding). With rules `R`, a pin of `exact` (those that a
  # direction held offers) that alone leaves the rest passing is tested
  # along the direction it moves (`one_pin()`); others in every direction
  # that moves them. For each pin, the parameters whose columns' rounding
  # would swamp it
  by_hand <- function(s, who, p, can0, r = rr, R = NULL, exact = integer()) {
    dirs <- s$dirs
    stays <- !can0 | logn
    swamps <- function(v, on, q) {
      a <- setdiff(on, q)
      c(if (stays[q] && r[q] > 2^-20) q,
        a[which(r[a] * abs(v[a] / v[q]) > max(2^-20, 2 * r[q]))])
    }
    lapply(p, function(q) {
      x <- if (!is.null(R) && q %in% exact) one_pin(s, q, R)
      as.integer(unique(if (!is.null(x)) swamps(x$v, x$on, q) else {
        unlist(lapply(seq_along(dirs), function(k) {
          if (q %in% who[[k]]) swamps(dirs[[k]]$v, dirs[[k]]$on, q)
        }))
      }))
    })
  }
  # a pin that its bounds hold, that such a column's rounding would swamp,
  # or whose pivot the direction barely moves (`small`, `pin_line()`)
  held <- function(x) {
    x$fixed || length(x$stuck) > 0L || length(x$swamped) > 0L || isTRUE(x$small > 0)
  }
  # whether `v` moves its parameter `p` by more than 1e-3 of what it moves
  # the most, as the search's first sets of pivots do: a pin of a parameter
  # that the direction barely moves sets those that absorb it at scales
  # that the fit does not reach from its start
  big <- function(v, p) isTRUE(abs(v[p]) > 1e-3 * max(abs(v)))
  # a direction's columns' coefficients as the rows refitted them, and its
  # constants at the levels that the rows keep, where those that it proposed
  # are not (`.ident_certify()`'s `slopes`, scaled moves along its support,
  # and `const`, along the inside alternatives), put back on its coordinates
  # as `.mxl_alias()` reads them; NULL where a move is not finite
  refit <- function(x, cs, ws) {
    v <- x$v
    if (!is.null(ws)) {
      at <- !is.na(ws)
      v[x$on[at]] <- x$v[x$piv] * ws[at] * (sx$cn[x$on[at]] / sx$cn[x$piv])
    }
    j <- which(seq_len(n) > sx$ex$nt)
    if (!is.null(cs) && length(j)) {
      v[j] <- x$v[x$piv] * cs[match(cand[j], sx$asc)] * (sx$cn[j] / sx$cn[x$piv])
    }
    if (all(is.finite(v))) v
  }
  # a settled direction's core coordinates: its columns' moves, and its
  # core's joined groups' levels (as `.ident_settle()` took them)
  own <- function(x) {
    g <- seq_along(x$core) > sx$ex$nt
    c(x$v[seq_len(sx$ex$nt)], x$core[g])
  }
  # Where the rows keep `x` only along a line (`v`, refitted) that moves
  # other pins' pivots (constants, as no column outside a direction's
  # support is refitted: the rows' reading leaves every level free, so a
  # refit can trade the direction for its combination with another
  # dependence, or move a level by its rounding), `x` read again with those
  # pins' constants held at no move (inside alternatives `a`): where the
  # rows keep it so, its line, refitted. Else what the other pins (`ds`,
  # with pivots `others`) leave of `v`, `v` less each one's direction times
  # `v`'s move of its pivot: with the elimination's rounding dropped (a
  # coordinate within 1e-12 of the moves that it summed), then as it is,
  # then settled on its supports, then the supports of `x`'s core that it
  # has not tried, as the pivots stand, and then with its coordinates below
  # the settle's cutoffs dropped, where the pooled factor finds no exact
  # dependence on a support (the elimination, and the factor's rounding,
  # leave rounding on columns outside the dependence, which the rows break
  # where no other term is, and a refit leaves it at its own rounding, not
  # at 0); the first that the rows keep so replaces it (`fresh`). `past`
  # where the line is past the doubles' range; NULL `v` where none is kept,
  # with whether a reading had no verdict (`undecided`): what the other pins
  # leave of the dependence is identified, by variation that the pooled
  # search took for rounding
  hold_line <- function(x, v, a, ds) {
    one <- function(y) {
      cs <- certify(list(.mxl_alias(y, sx)), list(a))
      if (!isTRUE(cs$keep)) return(list(undecided = isTRUE(cs$undecided)))
      v <- refit(y, cs$const[[1L]], cs$slopes[[1L]])
      list(v = v, past = is.null(v))
    }
    r <- one(x)
    if (!is.null(r$v) || isTRUE(r$past)) return(c(r, list(x = x, fresh = FALSE)))
    und <- isTRUE(r$undecided)
    if (is.null(x$core)) return(list(undecided = und))
    others <- vapply(ds, `[[`, 0L, "piv")
    got <- NULL
    accept <- function(s) {
      if (!(s$ok && isTRUE(s$v[x$piv] != 0))) return(FALSE)
      got <<- one(c(s, list(piv = x$piv, fixed = x$fixed)))
      und <<- und || isTRUE(got$undecided)
      !is.null(got$v) || isTRUE(got$past)
    }
    nt <- sx$ex$nt
    t <- seq_len(nt)
    g <- seq_along(x$core) > nt
    e <- v
    ug <- x$core[g]
    # what the elimination summed, per coordinate
    mag <- abs(v)
    for (d in ds) {
      cj <- e[d$piv] / d$v[d$piv]
      if (!isTRUE(is.finite(cj) && cj != 0)) next
      e <- e - cj * d$v
      mag <- mag + abs(cj * d$v)
      if (!is.null(d$core)) ug <- ug - cj * d$core[g]
    }
    e[others] <- 0
    fin <- all(is.finite(e)) && all(is.finite(ug))
    # a line read as it stands: the first that the rows keep replaces `x`
    lines <- list()
    read <- function(f) {
      if (!isTRUE(f[x$piv] != 0) || any(vapply(lines, identical, NA, f))) return(NULL)
      lines <<- c(lines, list(f))
      on <- which(f != 0)
      y <- list(v = f, on = on, piv = x$piv, core = x$core, fixed = x$fixed,
                stuck = R0$stuck(f, on, x$piv), swamped = R0$swamped(f, on, x$piv))
      got <<- one(y)
      und <<- und || isTRUE(got$undecided)
      if (!is.null(got$v) || isTRUE(got$past)) c(got, list(x = y, fresh = TRUE))
    }
    s <- NULL
    H <- span_of(ds)
    if (fin) {
      for (f in list(replace(e, abs(e) <= 1e-12 * mag, 0), e)) {
        r <- read(f)
        if (!is.null(r)) return(r)
      }
      s <- .ident_settle(sx$ex, c(e[t], ug), x$piv, others, accept = accept, hold = H)
    }
    if (is.null(s)) {
      s <- .ident_settle(sx$ex, x$core, x$piv, others, skip = x$on[x$on <= nt],
                         accept = accept, hold = H)
    }
    if (is.null(s) && fin) {
      # its coordinates below the settle's cutoffs dropped, where no support
      # has an exact dependence in the pooled factor (whose rounding grows
      # with the largest column of the support's part): the rows decide
      for (cut in c(1e-3, 1e-6, 1e-9, 1e-12)) {
        r <- read(replace(e, abs(e) <= cut * max(abs(e)), 0))
        if (!is.null(r)) return(r)
      }
    }
    if (is.null(s)) return(list(undecided = und))
    y <- c(s, list(piv = x$piv, core = x$core, fixed = x$fixed,
                   stuck = R0$stuck(s$v, s$on, x$piv), swamped = R0$swamped(s$v, s$on, x$piv)))
    c(got, list(x = y, fresh = TRUE))
  }
  # what the fit's stop offers for a direction held after the rows' reading
  # (`y`), as the search does for a block of its own: the pins by hand that
  # pass as its columns are, those of its columns whose rounding swamped its
  # pin or would swamp one by hand (computed again until none would), and
  # whether a pin of one of its parameters would pass with the bounds
  # dropped, and with those columns computed again, as the bounds are or
  # with them dropped; no pin is offered of a parameter that it barely
  # moves (`big()`)
  remedies <- function(y) {
    s1 <- list(dirs = list(y))
    ps <- pinnable(y)
    who <- list(ps)
    mine <- y$on
    by0 <- by_hand(s1, who, ps, R0$can0, rr)
    ok0 <- !lengths(by0) & vapply(ps, function(p) big(y$v, p), NA)
    rough0 <- intersect(unique(c(y$swamped[!is.na(y$swamped)], unlist(by0))), mine)
    bounded <- any(is.finite(sp$lower[cand][mine]) | is.finite(sp$upper[cand][mine]))
    open <- rep(-Inf, n)
    shut <- rep(Inf, n)
    one <- function(Q) any(vapply(ps, function(p) {
      w <- if (y$v[p] < 0) -y$v else y$v
      Q$can0[p] && !length(Q$stuck(w, mine, p)) && !length(Q$swamped(w, mine, p)) && big(w, p)
    }, NA))
    rough <- rough0
    r1 <- rr
    again <- FALSE
    while (length(rough)) {
      r1 <- replace(rr, rough, 0)
      again <- one(rules(sp$lower[cand], sp$upper[cand], r1))
      if (again) break
      more <- setdiff(intersect(unlist(by_hand(s1, who, ps, R0$can0, r1)), mine), rough)
      if (!length(more)) break
      rough <- c(rough, more)
    }
    c(y, list(rough = rough, free = bounded && one(rules(open, shut)), who = ps,
              hand = setdiff(ps[ok0], rough0),
              hand_sw = list(par = ps[!ok0], by = by0[!ok0]), again = again,
              again_free = length(rough) > 0L &&
                (again || (bounded && one(rules(open, shut, r1))))))
  }
  # Whether a pivot given to a direction that the rows keep (those of `ds`
  # at `at`, with all at pivots `P`) is one whose column has rounding of its
  # own past 2^-20 (`rr`; the swamp test's floor) and that the search's
  # reading of `ds` at `P` (`pins_at()` on their pooled cores) takes for
  # rounding (`spare`): the other columns of its direction's support have an
  # exact dependence of their own, which its pin would leave free. One that
  # the other directions span (`hold`) their pins hold: with `x2` a
  # combination of the constants, pinned at `ASC_2`, it is `x2`'s own, and
  # leaves the pivot needed. The rows read such a column's share of their
  # line only up to its rounding, so the pooled reading stands; an exact
  # column's share they read as it is. TRUE too where there is no such
  # reading (a direction without a pooled core, or a core that the doubles
  # cannot solve for at `P`): nothing shows the pivot needed
  spare_at <- function(ds, P, at) {
    at <- at[rr[P[at]] > 2^-20]
    if (!length(at)) return(FALSE)
    if (any(vapply(ds, function(d) is.null(d$core), NA))) return(TRUE)
    core <- matrix(vapply(ds, `[[`, numeric(nrow(sx$core)), "core"), nrow(sx$core))
    z <- R0$pins_at(core, P, hold = TRUE)
    is.null(z) || any(vapply(z[at], `[[`, NA, "spare"))
  }
  # The pin of a direction that the rows keep, along `v` (over `cand`) in
  # place of `x`'s. At `x`'s pivot where its tests read there as they do for
  # `x` and the reading moved no other pin's pivot (`same`): as the search
  # left it where it is the search's own direction (`chosen`), and where the
  # tests pass otherwise. Else at `x`'s pivot where they pass there and it
  # moves the direction by more than 1e-3 of what it moves the most
  # (`big()`). Else at the first other of `v`'s parameters, in the pivots'
  # order, that passes both, that no other direction moves (`busy`: the
  # others' normalization stands, and `v` moves no other pin's pivot) and
  # that, with the others at their pivots (`ds`), is not a rough column that
  # the search's reading takes for rounding (`spare_at()`). Else held, at
  # `x`'s pivot with what the stop offers (`remedies()`; `small`, its
  # pivot's share of the most moved one, `top`, where only that held it),
  # or, where `v` does not move that pivot, as `x` itself, held as a
  # direction that does not move its pivot is
  pin_line <- function(x, v, busy, chosen, legacy = TRUE, ds = list()) {
    p0 <- x$piv
    y <- NULL
    if (isTRUE(v[p0] != 0)) {
      if (sign(v[p0]) != sign(x$v[p0])) v <- -v
      on <- which(v != 0)
      st <- R0$stuck(v, on, p0)
      sw <- R0$swamped(v, on, p0)
      same <- legacy && identical(st, R0$stuck(x$v, x$on, p0)) &&
        identical(sw, R0$swamped(x$v, x$on, p0))
      if (same && chosen) {
        x$v <- v
        x$on <- on
        return(x)
      }
      y <- list(v = v, on = on, piv = p0, core = x$core, fixed = x$fixed, stuck = st, swamped = sw)
      if (!held(y) && (same || big(v, p0))) return(y)
    }
    for (p in R0$pri) {
      if (p == p0 || !isTRUE(v[p] != 0) || !R0$can0[p] || p %in% busy || !big(v, p)) next
      w <- if (v[p] < 0) -v else v
      on <- which(w != 0)
      y1 <- list(v = w, on = on, piv = p, core = x$core, fixed = FALSE,
                 stuck = R0$stuck(w, on, p), swamped = R0$swamped(w, on, p))
      if (!held(y1) && !spare_at(c(list(x), ds), c(p, vapply(ds, `[[`, 0L, "piv")), 1L)) {
        return(y1)
      }
    }
    if (!is.null(y)) {
      if (!held(y)) {
        y$top <- which.max(abs(y$v))
        y$small <- abs(y$v[p0]) / abs(y$v[y$top])
      }
      return(remedies(y))
    }
    x$swamped <- c(x$swamped, NA_integer_)
    x
  }
  # Where a direction that the rows keep is held, other pivots for all the
  # kept directions (`ds`), whose span the rows keep. Over their pivots they
  # are the identity (`U`: each at 1 at its own pivot and 0 at the others',
  # moves below 1e-12 of its largest dropped as its rounding); a set moves
  # one direction's pivot, or two's, to parameters that they move (`Q`),
  # and its directions are the combinations that move one pivot each: those
  # moved, and every other that moves a parameter in `Q`, change; the
  # others stay as they are. A set is tried only where every held direction
  # changes, and a set of two only where the two are held or move a
  # parameter in common (else it is two sets of one): one pivot first, the
  # held directions' first, then two, in the pivots' order, at most `most`
  # sets, after the pivots as they stand (the held directions changed only
  # by their rounding's being dropped). A set that moves a pivot to a rough
  # column that the search's reading takes for rounding (`spare_at()`) is not
  # tried. The first at which every changed pin passes (`held()`, with
  # `big()`) and the rows keep each direction with the others' constants
  # held, its refit passing too, replaces them; NULL where none does
  repivot <- function(ds, most = 64L) {
    K <- length(ds)
    V <- matrix(vapply(ds, `[[`, numeric(n), "v"), n)
    P0 <- vapply(ds, `[[`, 0L, "piv")
    B <- V[P0, , drop = FALSE]
    if (!(rcond(B) >= .Machine$double.eps)) return(NULL)
    U <- V %*% solve(B)
    U[abs(U) <= 1e-12 * rep(apply(abs(U), 2L, max), each = n)] <- 0
    U[P0, ] <- diag(K)
    nz <- U != 0
    can <- R0$pri[R0$pri %in% which(rowSums(nz) > 0) & !R0$pri %in% P0]
    hj <- which(vapply(ds, held, NA))
    asc_of <- match(cand, sx$asc)
    # a set's direction, its rounding dropped (`cut`); a refitted one is the
    # rows' as it is. `size`: whether its pivot must pass `big()` (a
    # direction that the set leaves as it is passes as it did)
    pin <- function(v, p, P, size, cut = TRUE) {
      if (cut) v[abs(v) <= 1e-12 * max(abs(v))] <- 0
      v[setdiff(P, p)] <- 0
      on <- which(v != 0)
      y <- list(v = v, on = on, piv = p, fixed = FALSE, stuck = R0$stuck(v, on, p),
                swamped = R0$swamped(v, on, p))
      if (R0$can0[p] && !held(y) && (!size || big(v, p))) y
    }
    # the directions `J` at pivots `Q`; with none, the held directions at
    # their own pivots, their rounding dropped
    one <- function(J, Q) {
      P <- replace(P0, J, Q)
      if (length(J) && spare_at(ds, P, J)) return(NULL)
      D <- U
      ch <- seq_len(K) %in% hj
      if (length(J)) {
        D[, J] <- U[, J, drop = FALSE] %*% solve(U[Q, J, drop = FALSE])
        ks <- setdiff(which(colSums(nz[Q, , drop = FALSE]) > 0L), J)
        if (length(ks)) {
          D[, ks] <- U[, ks, drop = FALSE] - D[, J, drop = FALSE] %*% U[Q, ks, drop = FALSE]
        }
        ch <- seq_len(K) %in% c(J, ks)
      }
      ys <- ds
      for (k in c(hj, setdiff(which(ch), hj))) {
        y <- pin(D[, k], P[k], P, TRUE)
        if (is.null(y)) return(NULL)
        ys[[k]] <- y
      }
      hold <- lapply(seq_len(K), function(k) {
        a <- asc_of[P[-k]]
        a[!is.na(a)]
      })
      cs <- certify(lapply(ys, function(y) .mxl_alias(y, sx)), hold)
      if (!all(cs$keep)) return(NULL)
      ys <- lapply(seq_len(K), function(k) {
        v <- refit(ys[[k]], cs$const[[k]], cs$slopes[[k]])
        if (!is.null(v)) pin(v, P[k], P, ch[k], cut = FALSE)
      })
      if (!any(vapply(ys, is.null, NA))) ys
    }
    # first the pivots as they stand: a bounded parameter that a direction
    # moves only by its rounding (the pooled factor's, or a refit's, which
    # gives a column outside the dependence a move at its own rounding, not
    # 0) holds no pin, but its sign can make it one that the pin would push
    # past its bound
    ys <- one(integer(), integer())
    if (!is.null(ys)) return(ys)
    tried <- 0L
    for (j in c(hj, setdiff(seq_len(K), hj))) {
      rest <- setdiff(hj, j)
      ps <- can[nz[can, j]]
      if (length(rest)) ps <- ps[rowSums(!nz[ps, rest, drop = FALSE]) == 0L]
      for (p in ps) {
        if (tried >= most) return(NULL)
        tried <- tried + 1L
        ys <- one(j, p)
        if (!is.null(ys)) return(ys)
      }
    }
    for (j in hj) for (i in setdiff(seq_len(K), j)) {
      if (if (i %in% hj) i < j else !any(nz[, i] & nz[, j])) next
      rest <- setdiff(hj, c(j, i))
      ps <- can[nz[can, j] | nz[can, i]]
      for (p in ps) for (q in setdiff(ps, p)) {
        if (length(rest) && !all(nz[p, rest] | nz[q, rest])) next
        if (!(rcond(U[c(p, q), c(j, i)]) >= .Machine$double.eps)) next
        if (tried >= most) return(NULL)
        tried <- tried + 1L
        ys <- one(c(j, i), c(p, q))
        if (!is.null(ys)) return(ys)
      }
    }
    NULL
  }
  pass <- function(dirs) !any(vapply(dirs, held, NA))
  # the first pivots of a subspace (`basis` over `cand`, `core` in core
  # coordinates), past any that its settled direction does not move: the
  # rounding of a column's values can give a constant a row in the basis.
  # NULL where `pins_at()` cannot solve for the first; where it cannot for
  # those past them, the set before, as where too few are left
  first <- function(R, basis, core) {
    pri <- R$pri
    dirs <- R$pins_at(core, .null_pivots(basis, pri))
    repeat {
      if (is.null(dirs)) return(NULL)
      out <- !vapply(dirs, function(x) isTRUE(x$v[x$piv] != 0), NA)
      if (!any(out)) return(dirs)
      pri <- setdiff(pri, vapply(dirs[out], `[[`, 0L, "piv"))
      piv <- .null_pivots(basis, pri)
      if (length(piv) < ncol(basis)) return(dirs)
      nxt <- R$pins_at(core, piv)
      if (is.null(nxt)) return(dirs)
      dirs <- nxt
    }
  }
  # another set of pivots for some directions, or those they have, with the
  # parameters whose columns' rounding swamped a pin tried; at most `most`
  # sets are tried (`one_pin()`'s budget)
  search <- function(dirs, R, most = Inf) {
    if (pass(dirs)) return(list(dirs = dirs))
    rough <- unlist(lapply(dirs, `[[`, "swamped"))
    # a matrix, a column per direction, also where the core has one row
    core <- matrix(vapply(dirs, `[[`, numeric(nrow(sx$core)), "core"), nrow(sx$core))
    own <- .orth(sx$full(core))
    k <- ncol(own)
    len <- sqrt(rowSums(own^2))
    top <- max(len)
    tried <- integer()
    left <- most
    for (round in 1:2) {
      least <- c(1e-6, 1e-12)[round]
      pool <- R$pri[R$can0[R$pri] & len[R$pri] > least * top]
      m <- length(pool)
      while (choose(m, k) > 5000) m <- m - 1L
      for (s in if (m >= k) utils::combn(m, k, simplify = FALSE)) {
        sv <- min(svd(own[pool[s], , drop = FALSE], 0L, 0L)$d)
        if (sv <= c(1e-3, 1e-12)[round] * top) next
        if (round == 2L && sv > 1e-3 * top && all(pool[s] %in% tried)) next
        if (!left) break
        left <- left - 1
        other <- R$pins_at(core, pool[s])
        if (is.null(other) || !all(vapply(other, `[[`, NA, "ok"))) next
        if (pass(other)) return(list(dirs = other))
        rough <- c(rough, unlist(lapply(other, `[[`, "swamped")))
      }
      tried <- pool[seq_len(m)]
      if (!left) break
    }
    list(dirs = dirs, rough = unique(rough), core = core, own = own, on = len > 1e-12 * top)
  }
  R <- rules(sp$lower[cand], sp$upper[cand])
  dirs <- first(R, null, sx$core)
  # the null space's own pivots, on its own core: they keep within 1e-3 of
  # the largest row at each step (`.null_pivots()`), and no design has yet
  # given a system that the doubles cannot solve
  stopifnot("the doubles cannot solve for the null space's own pivots" = !is.null(dirs))
  if (!pass(dirs)) {
    # directions that share no parameter are problems of their own
    on <- vapply(dirs, function(x) seq_len(n) %in% x$on, logical(n))
    link <- crossprod(matrix(on, ncol = d)) > 0
    block <- seq_len(d)
    for (i in seq_len(d)) block <- apply(link, 2L, function(l) min(block[l]))
    open <- rep(-Inf, n)
    shut <- rep(Inf, n)
    R0 <- NULL
    # whether a set of pins of the block's subspace passes these rules
    passes <- function(Q, s) {
      f <- first(Q, s$own, s$core)
      !is.null(f) && is.null(search(f, Q)$core)
    }
    dirs <- unlist(lapply(split(dirs, block), function(b) {
      s <- search(b, R)
      if (is.null(s$core)) return(s$dirs)
      # whether one would pass with the bounds dropped
      bounded <- any(is.finite(sp$lower[cand][s$on]) | is.finite(sp$upper[cand][s$on]))
      free <- bounded && {
        if (is.null(R0)) R0 <<- rules(open, shut)
        passes(R0, s)
      }
      # The columns to compute again (`rough`): those of the directions held
      # whose rounding swamped a pin tried or would swamp a pin by hand
      # (`by_hand()`, as the columns are: a pin that alone leaves the rest
      # passing along its own direction, others in any direction that moves
      # them); and whether, with those computed again, one would pass, as
      # the bounds are or with them dropped. Where none would, a direction
      # held with columns to compute again, or with no pin by hand that
      # passes as the columns are, offers its pins by hand (`who`) for after
      # the computing: a column whose rounding would then swamp one of them,
      # in any direction that moves it, is computed again too (one that tied
      # with the pin's own, twice its rounding, among them), until none
      # would. Every column computed again is named: a paragraph names its
      # direction's own, and, where it offers pins by hand for after the
      # computing, those whose rounding would swamp one at a rounding tried
      # (`seen`), as does one with no column of its own to compute again and
      # no pin by hand that passes as the columns are. The pins by hand
      # offered as the columns are stay those that pass as they are, but of
      # the columns first named (`rough0`)
      kept <- vapply(s$dirs, held, NA)
      mine <- unique(unlist(lapply(s$dirs[kept], `[[`, "on")))
      who <- lapply(s$dirs, pinnable)
      ps <- unique(unlist(who))
      by0 <- by1 <- seen <- by_hand(s, who, ps, R$can0, rr, R, unlist(who[kept]))
      ok0 <- !lengths(by0)
      rough <- rough0 <- intersect(unique(c(s$rough[!is.na(s$rough)], unlist(by0))), mine)
      needs <- function() kept & vapply(seq_along(who), function(k) {
        any(s$dirs[[k]]$on %in% rough) || !length(setdiff(who[[k]][ok0[match(who[[k]], ps)]], rough0))
      }, NA)
      r1 <- rr
      pins <- again <- again_free <- FALSE
      repeat {
        if (length(rough)) {
          r1 <- replace(rr, rough, 0)
          again <- passes(rules(sp$lower[cand], sp$upper[cand], r1), s)
          if (again) break
          by1 <- by_hand(s, who, ps, R$can0, r1)
          seen <- Map(union, seen, by1)
        }
        # the directions held's own first; once none is left, those that
        # would swamp a pin offered for after the computing
        more <- setdiff(intersect(unlist(by1), mine), rough)
        if (!length(more)) pins <- TRUE
        if (pins) more <- union(more, setdiff(unlist(by1[ps %in% unlist(who[needs()])]), rough))
        if (!length(more)) break
        rough <- c(rough, more)
      }
      if (length(rough)) again_free <- again || (bounded && passes(rules(open, shut, r1), s))
      need <- needs()
      # in the parameters' order
      Map(function(x, w, k) {
        at <- match(w, ps)
        hand <- setdiff(w[ok0[at]], rough0)
        named <- x$on[x$on %in% rough]
        # one with no column of its own to compute again and no pin by hand
        # as the columns are names those that refused its pins, as one that
        # offers pins for after the computing does
        if (k && (pins || !length(named) && !length(hand))) {
          named <- sort(union(named, intersect(unlist(seen[at]), rough)))
        }
        c(x, list(rough = named, free = free, who = w, hand = hand,
                  hand_sw = list(par = w[!ok0[at]], by = by0[at][!ok0[at]]),
                  again = again, again_free = again_free))
      }, s$dirs, who, need)
    }), recursive = FALSE, use.names = FALSE)
  }
  # the rows' own reading of each direction: one that they break is settled
  # again on the supports it has not tried, as the pivots stand, and the
  # first that they keep replaces it; otherwise it is no pin (undecided
  # where the rows' reading had no verdict)
  rejected <- list()
  if (!is.null(certify) && length(dirs)) {
    cert <- certify(lapply(dirs, function(x) .mxl_alias(x, sx)))
    keep <- cert$keep
    undecided <- cert$undecided
    const <- cert$const
    slopes <- cert$slopes
    R0 <- rules(sp$lower[cand], sp$upper[cand])
    # the directions that a support the rows keep replaced: neither their
    # pins nor what a stop offers are the search's
    fresh <- logical(length(dirs))
    if (!all(keep)) {
      piv <- vapply(dirs, `[[`, 0L, "piv")
      for (k in which(!keep)) {
        x <- dirs[[k]]
        y <- NULL
        got <- NULL
        if (!is.null(x$core)) {
          accept <- function(s) {
            if (!(s$ok && isTRUE(s$v[x$piv] != 0))) return(FALSE)
            cs <- certify(list(.mxl_alias(c(s, list(piv = x$piv, fixed = x$fixed)), sx)))
            got <<- list(const = cs$const[[1L]], slopes = cs$slopes[[1L]])
            undecided[k] <<- undecided[k] || isTRUE(cs$undecided)
            isTRUE(cs$keep)
          }
          # from its pooled coordinates, and then from its settled direction,
          # whose rounding on columns that it does not need can be past the
          # cutoffs of the pooled coordinates but not of its own
          H <- span_of(dirs[-k])
          s <- .ident_settle(sx$ex, x$core, x$piv, piv[-k],
                             skip = x$on[x$on <= sx$ex$nt], accept = accept, hold = H)
          if (is.null(s)) {
            s <- .ident_settle(sx$ex, own(x), x$piv, piv[-k],
                               skip = x$on[x$on <= sx$ex$nt], accept = accept, hold = H)
          }
          if (!is.null(s)) {
            y <- c(s, list(piv = x$piv, core = x$core, fixed = x$fixed,
                           stuck = R0$stuck(s$v, s$on, x$piv),
                           swamped = R0$swamped(s$v, s$on, x$piv)))
          }
        }
        if (is.null(y)) {
          keep[k] <- FALSE
          rejected <- c(rejected, list(list(v = x$v, on = x$on, undecided = undecided[k])))
        } else {
          keep[k] <- TRUE
          fresh[k] <- TRUE
          dirs[[k]] <- y
          const[k] <- list(got$const)
          slopes[k] <- list(got$slopes)
        }
      }
    }
    # Each that the rows keep, in order, along the line that they keep
    # (`refit()`), against the pivots of the others (`others`) and the
    # parameters that they move (`busy`), as they stand: where that line
    # moves another's pivot, along the one that they keep with the others'
    # constants held (`hold_line()`), and where there is none, it is no pin;
    # otherwise it is pinned or held (`pin_line()`)
    piv <- vapply(dirs, `[[`, 0L, "piv")
    alone <- match(unlist(lapply(sx$alone, `[[`, "support")), cand)
    for (k in which(keep)) {
      refitted <- !is.null(const[[k]]) || !is.null(slopes[[k]])
      if (!refitted && !fresh[k]) next
      x <- dirs[[k]]
      rest <- keep & seq_along(dirs) != k
      others <- piv[rest]
      v <- if (refitted) refit(x, const[[k]], slopes[[k]]) else x$v
      legacy <- TRUE
      if (!is.null(v) && any(v[others] != x$v[others])) {
        legacy <- FALSE
        a <- match(cand[others], sx$asc)
        h <- hold_line(x, v, a[!is.na(a)], dirs[rest])
        if (is.null(h$v) && !isTRUE(h$past)) {
          keep[k] <- FALSE
          rejected <- c(rejected, list(list(v = x$v, on = x$on, undecided = h$undecided)))
          next
        }
        x <- h$x
        fresh[k] <- fresh[k] || h$fresh
        v <- h$v
      }
      if (is.null(v)) {
        # moves past the doubles' range: held, as a direction that does not
        # move its pivot is
        x$swamped <- c(x$swamped, NA_integer_)
        dirs[[k]] <- x
        next
      }
      busy <- unique(c(unlist(lapply(dirs[rest], `[[`, "on")), alone[!is.na(alone)]))
      dirs[[k]] <- pin_line(x, v, busy, !fresh[k], legacy, dirs[rest])
      piv[k] <- dirs[[k]]$piv
    }
    dirs <- dirs[keep]
    # where one is held, by the search's rules on the pooled factor or by
    # those of the line that the rows keep, other pivots for all, on the
    # rows' own directions
    if (any(vapply(dirs, held, NA))) {
      ys <- repivot(dirs)
      if (!is.null(ys)) dirs <- ys
    }
  }
  # with the parameters whose columns' rounding would swamp each pin, those
  # of its columns whose values dwarf their variation (`ill`) and, for a
  # stop, what its message says (`.ident_held_text()`)
  out <- lapply(dirs, function(x) {
    c(.mxl_alias(x, sx), list(
      swamped = cand[x$swamped], ill = cand[x$on[rr[x$on] > 0]], rough = cand[x$rough],
      free = isTRUE(x$free), who = cand[x$who], hand = cand[x$hand],
      hand_sw = list(par = cand[x$hand_sw$par], by = lapply(x$hand_sw$by, function(b) cand[b])),
      again = isTRUE(x$again), again_free = isTRUE(x$again_free),
      small = x$small %||% 0, top = cand[x$top]))
  })
  if (length(rejected)) attr(out, "rejected") <- rejected
  out
}

#' A flat direction's record: its moves, natural and scaled
#'
#' The natural move of a parameter's effect per unit of the pivot's is the
#' coordinates' ratio times the ratio of their scales, which extreme units
#' can take beyond the doubles' range: those moves are taken in logarithms,
#' and where the largest would overflow they are rescaled so that it is 1
#' (one that underflows is shown as 0). The scaled moves are of the effects
#' times 2^`unit` (a column's power of two; 1 for a constant), whose ratios
#' are of the columns' own norms (`cn`), to the doubles' rounding: they keep
#' every coordinate, and a start moves along them (`.mxl_to_pins()`).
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
  # the scaled moves from the norms themselves: exp(lscale - unit log 2)
  # would lose |lscale| units of rounding, hundreds where a column's units
  # are 1e-160
  cn <- sx$cn %||% exp(sx$lscale - sx$unit * log(2))
  list(pivot = as.integer(sx$cand[x$piv]), support = sx$cand[on], v = sign(r) * exp(lv),
       w = r * (cn[x$piv] / cn[on]), unit = sx$unit[on], fixed = x$fixed,
       stuck = sx$cand[x$stuck], tau = sx$ex$tau)
}

#' Whether the estimation data keep each pin's dependence, row by row
#'
#' The search for exact dependences (`.mxl_location_space()`) weighs what a
#' direction leaves of a row against magnitudes that are not the
#' direction's own: a row's divisor sums every column's magnitudes before
#' the direction's coefficients are known, a row's magnitudes are its
#' situation's largest values whichever alternative has them, and a level's
#' rounding is that of the rows that first link its alternative, over root
#' mean squares of the rows. So one large common level in a column, one
#' situation's large values or one alternative's can pass a dependence that
#' other rows break, and give a dependence that they keep its first link's
#' rounding in its constants. Before a pin is taken, its settled direction
#' (`.mxl_alias()`'s scaled moves of the columns, after the pivot is chosen)
#' is read again on the rows (`.ident_certify_pass()`): each row's
#' combination, less that of its situation's row with the smallest terms
#' (with an outside option, alone) and less the difference of the two rows'
#' alternatives' levels, within `.ident_tau()` (of the direction's
#' parameters, not of the links between alternatives, which the free levels
#' make moot) of the two rows' terms' magnitudes, each term the coefficient
#' times its column. The levels of the alternatives whose constants are free
#' are left free, so that their rounding is not the first link's: each pair
#' of alternatives keeps the intersection of its rows' intervals, and some
#' levels must satisfy them all. The constants' own moves are left out of
#' the magnitudes, which would otherwise depend on which alternative is the
#' reference.
#'
#' The direction's coefficients come from the pooled factor, to the
#' rounding of the largest: one far smaller than the others can be off by
#' more than its own terms' rounding, and where the rows break the
#' direction, its coefficients are refitted on them, the pivot's (or for a
#' constant's pivot the largest column's) kept, each row weighted by its own
#' allowance, so that rows whose terms are far smaller than others' are
#' fitted as closely, relative to their terms. Where the direction's own
#' constants are not levels that the rows keep, levels that are replace
#' them: each at the middle of what the rows leave it, or at no move where
#' the rows leave that to all such constants at once. A direction with more
#' than 2^20 pairs of alternatives' levels, or whose levels' searches do not
#' settle within 2e8 steps, is not kept, and is marked undecided.
#'
#' With `hold`, a direction's reading holds the constants of some inside
#' alternatives at no move (other pins' pivots, `.mxl_location_pins()`): their
#' levels are fixed where the direction leaves them, as a fixed constant's
#' are, and the rows must keep the direction so. In a joined group whose
#' root is not held, a held constant's level is the group's, which the
#' root's move sets and which is free: the group's held alternatives share
#' one level, which the rows set, and its constants move together (the
#' root's too) so that the held ones do not. A group whose root is pinned
#' at once (`sx$alone`: none of its constants bounded) has no free level:
#' its root's constant is no coordinate of the directions, so they cannot
#' move it.
#' @param d The prepared `input_data`.
#' @param sp The specification.
#' @param summ `.mxl_within_summary()`'s list.
#' @param zcol Each parameter's column in `summ`.
#' @param dirs Directions, as `.mxl_alias()` returns them.
#' @param sx `.mxl_location_space()`'s list (`known`, `asc`, `root`).
#' @param hold NULL, or a list with an element per direction: the inside
#'   alternatives whose constants it holds.
#' @returns List: `keep` (logical, per direction: whether the rows keep it;
#'   `TRUE` for a direction of constants alone, which moves a group's rows
#'   together), `undecided` (logical, per direction: not kept, past the
#'   pairs or the steps above), `const` (per direction, NULL where its
#'   constants stand, or the scaled moves of the constants that the rows
#'   keep, along the inside alternatives) and `slopes` (per direction, NULL
#'   where its columns' coefficients stand, or along its support their
#'   refitted scaled moves where they moved, NA elsewhere).
#' @noRd
.ident_certify <- function(d, sp, summ, zcol, dirs, sx, hold = NULL) {
  K <- length(dirs)
  keep <- rep(TRUE, K)
  undecided <- logical(K)
  const <- slopes <- vector("list", K)
  known <- sx$known
  free <- which(!known)
  # the roots of the groups pinned at once
  at_once <- vapply(sx$alone, function(z) match(z$pivot, sx$asc), 1L)
  # the kernel's nodes, from 0 (the fixed levels'); a node's row is one more
  node <- integer(length(known))
  node[free] <- seq_along(free)
  n_nodes <- 1L + length(free)
  # a direction's constants' scaled moves, along the inside alternatives,
  # and those of the roots that move their groups' levels
  constants <- function(x) {
    cs <- numeric(length(known))
    at <- match(sx$asc, x$support)
    cs[!is.na(at)] <- x$w[at[!is.na(at)]]
    cr <- numeric(length(known))
    r <- sx$root > 0L
    cr[r] <- cs[sx$root[r]]
    list(cs = cs, cr = cr)
  }
  dir <- src <- col <- unit <- fix <- integer()
  coef <- tol <- numeric()
  read <- integer()
  ons <- nodes <- ties <- list()
  prop <- zero <- matrix(0, n_nodes, 0L)
  held <- matrix(FALSE, n_nodes, 0L)
  for (k in seq_len(K)) {
    x <- dirs[[k]]
    j <- x$support
    on <- which(j %in% c(sp$idx$beta, sp$idx$mu))
    if (!length(on)) next
    z <- zcol[j[on]]
    inx <- z %in% summ$cols$x
    kc <- ifelse(inx, match(z, summ$cols$x), match(z, summ$cols$w))
    read <- c(read, k)
    ons <- c(ons, list(on))
    dir <- c(dir, rep.int(length(read) - 1L, length(on)))
    src <- c(src, as.integer(!inx))
    col <- c(col, as.integer(kc) - 1L)
    coef <- c(coef, x$w[on])
    unit <- c(unit, as.integer(x$unit[on]))
    tol <- c(tol, .ident_tau(length(j)))
    # a refit keeps the pivot's coefficient, or for a constant's pivot the
    # largest column's
    fp <- match(x$pivot, j[on])
    fix <- c(fix, if (is.na(fp)) which.max(abs(x$w[on])) - 1L else fp - 1L)
    # the free alternatives whose constants it holds: each at its level where
    # the direction leaves it, but those of a joined group whose root is not
    # held at the group's level, which the root's move sets and which is
    # free (the direction's own move of it is the pooled factor's, to its
    # rounding, which the rows can resolve far more finely): they share a
    # node, its level free. A group pinned at once has no such level
    cc <- constants(x)
    nk <- node
    hk <- logical(n_nodes)
    a <- hold[[k]]
    a <- a[!is.na(a)]
    af <- a[!known[a]]
    rt <- sx$root[af]
    tie <- rt > 0L & !rt %in% a & !rt %in% at_once
    tk <- lapply(unique(rt[tie]), function(r) af[tie & rt == r])
    for (m in tk) nk[m] <- min(node[m])
    hk[nk[af[!tie]] + 1L] <- TRUE
    nodes <- c(nodes, list(nk))
    ties <- c(ties, list(tk))
    held <- cbind(held, hk)
    # its levels (`.ident_certify_pass()`'s, the constants' moves' negatives
    # within each group; a tied node's where its constants do not move), and
    # those at which no constant moves
    pk <- zk <- numeric(n_nodes)
    pk[nk[free] + 1L] <- cc$cr[free] - cc$cs[free]
    zk[nk[free] + 1L] <- cc$cr[free]
    tf <- unlist(tk)
    pk[nk[tf] + 1L] <- cc$cr[tf]
    prop <- cbind(prop, pk)
    zero <- cbind(zero, zk)
  }
  if (!length(read)) return(list(keep = keep, undecided = undecided, const = const, slopes = slopes))
  W <- d$W
  if (is.null(W)) W <- matrix(0, nrow(d$X), 0L)
  # one pass per set of nodes (directions that tie no held constants share one)
  sets <- unique(nodes)
  status <- rep(NA_integer_, length(read))
  level <- matrix(NA_real_, n_nodes, length(read))
  coefs <- coef
  for (nk in sets) {
    i <- which(vapply(nodes, identical, NA, nk))
    tm <- dir %in% (i - 1L)
    res <- .ident_certify_pass(d$X, W, nrow(W) != nrow(d$X), d$alt_idx, d$M,
                               match(dir[tm], i - 1L) - 1L, src[tm], col[tm], coef[tm],
                               unit[tm], fix[i], nk, n_nodes, sp$outside, tol[i],
                               prop[, i, drop = FALSE], zero[, i, drop = FALSE],
                               held[, i, drop = FALSE], 2e8, 2^20)
    status[i] <- res$status
    level[, i] <- res$level
    coefs[tm] <- res$coef
  }
  keep[read] <- !is.na(status) & status == 1L
  undecided[read] <- is.na(status)
  for (i in seq_along(read)) {
    k <- read[i]
    if (!keep[k]) next
    x <- dirs[[k]]
    on <- ons[[i]]
    w <- coefs[dir == i - 1L]
    ch <- w != x$w[on]
    if (any(ch)) slopes[[k]] <- replace(rep(NA_real_, length(x$w)), on[ch], w[ch])
    L <- level[, i]
    if (all(is.na(L))) next
    # its constants from the levels that the rows keep (with the refitted
    # coefficients): those of the constants of free alternatives that a row
    # links to their group's level; a tied group's all moved by what keeps
    # its held constants at no move (its root's too)
    nk <- nodes[[i]]
    cc <- constants(x)
    cs <- cc$cs
    at <- free[!is.na(L[nk[free] + 1L])]
    cs[at] <- cc$cr[at] - L[nk[at] + 1L]
    for (m in ties[[i]]) {
      if (is.na(L[nk[m[1L]] + 1L])) next
      g <- which(sx$root == sx$root[m[1L]])
      cs[g] <- cs[g] - cs[m[1L]]
    }
    const[[k]] <- cs
  }
  list(keep = keep, undecided = undecided, const = const, slopes = slopes)
}

#' Walk over a design's location columns, by blocks of whole situations
#'
#' Each block's rows of the columns `zcol` of `.mxl_within_summary()`, in its
#' scales, less their situation's first row, which is zero and left out (with
#' an outside option, the levels themselves), on the unit-norm columns (a
#' quiet column's are zero); with each row's alternative and its situation's
#' first row's (with an outside option, the code after the last inside
#' alternative's, whose level is 0). A block has up to eight times the rows
#' of the one before. With `mags`, also each row's magnitudes, on the same
#' scale: its situation's largest values in each column (`.situation_max()`),
#' twice those for a difference of two of them (without an outside option).
#' A difference is often far smaller than its values (timestamps, x and x +
#' age at a level of 1e8), and the values' rounding is relative to the
#' values they were computed from.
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
      G <- if (mags) .situation_max(abs(Z), Mc)[rep.int(seq_along(Mc), Mc), , drop = FALSE]
      if (!outside) {
        first <- cumsum(Mc) - Mc + 1
        b <- a[rep.int(first, Mc)][-first]
        a <- a[-first]
        Zf <- Z[rep.int(first, Mc), , drop = FALSE]
        if (mags) G <- 2 * G[-first, , drop = FALSE]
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
#' A dependence counts as exact when rounding can account for it, row by row
#' (`.ident_refine()`): what it leaves of each row is weighed against the
#' magnitudes of the values that the row comes from in its own columns (and
#' those of the exact dependences that share columns with it), and of those
#' that the levels add up (`.mxl_levels()`'s `qa`), so that no situation's
#' magnitudes set another's rounding, nor another column's; and no column's
#' allowance passes half of its own variation, so that a column that varies
#' within situations keeps that variation, however small next to its values.
#' The pooled factor, of many row chunks, carries rounding of its own,
#' growing with the rows, so where it leaves a direction within 1e-7 of the
#' columns' size (a candidate), or within 1e-7 of the magnitudes of their
#' values, the second pass reads the rows in the rotated coordinates of its
#' singular vectors, where Householder's rounding is each column's own, so a
#' candidate's is that of its own small size. A candidate that is not exact
#' is a near dependence.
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
#'   coordinates', times 2^`unit` the scaled one), `cn` (the coordinates'
#'   scale over the scaled one, `exp(lscale) / 2^unit`, as a double: the
#'   column's norm after its power of two, the square root of a constant's
#'   rows), `alone` (the pins of the groups settled now, as
#'   `.mxl_location_pins()` returns them), `known` (along the inside
#'   alternatives, whether the level is fixed: a fixed constant's, or its
#'   group's root's, whose group's level is moved as a whole), `asc` and
#'   `root` (along the inside alternatives, the constant, a position in
#'   theta, NA for none; and the alternative whose constant moves its group's
#'   level, 0 where a fixed constant sets it) and `ex`
#'   (for `.ident_settle()`: `nt`, `parts` (`.ident_parts()`'s list: the
#'   factors and the columns' rounding weights that decide what is exact),
#'   `R1` (the refined pooled factor, for the near dependences), `tau`, `Q`
#'   and `QA` (the free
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
  root_of <- integer(n_alt)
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
      root_of[g] <- root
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
  rf <- list(R = R, parts = list())
  X <- matrix(0, p, 0L)
  if (p && (ncol(.null_space(R)) || ncol(.ident_null(R, lam, 1e-7)))) {
    rf <- .ident_refine(walk, R, rest, qa, tau, q)
    X <- rf$exact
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
  null <- .orth(null)
  cand <- c(par, asc[cf])
  list(core = core, full = full, null = null, cand = cand,
       lscale = unname(c(summ$lscale[zcol], log(pmax(n_j[cf], 1)) / 2)),
       unit = unname(c(as.integer(round(log2(summ$s1[zcol]))), integer(length(cf)))),
       cn = unname(c(summ$cn[zcol], sqrt(pmax(n_j[cf], 1)))), alone = alone, known = known,
       asc = asc, root = root_of,
       ex = list(nt = p, parts = rf$parts, R1 = rf$R, tau = tau, Q = Q, QA = QA, G = G))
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
#'
#' A support whose direction moves a constant that is another pivot (with
#' the joined groups' levels, as `finish()` adds them), by more than the
#' levels' rounding, holds another dependence than the direction, which its
#' normalization keeps from moving that constant: with
#' `xa` a combination of `x` and the constants and `z` of the constants, `z`'s
#' direction normalized against `ASC_2`, the pin of `xa`'s, needs `x` and
#' `xa`, and a cutoff that drops `x` leaves `z`'s dependence alone. As
#' `finish()` would set that move to 0, and leave a direction that the rows
#' do not keep, the next cutoff is tried. (The parts share no free constant,
#' so the direction is within the anchor's part.)
#'
#' With `accept`, a support is the first whose direction it accepts too, of
#' those not tried (`skip`): the rows' own reading (`.ident_certify()`) can
#' refuse a dependence that leaves out a column whose coefficient is below
#' 1e-12 of the others' but its terms above some rows' rounding. As the rows
#' read the direction with its coefficients refitted, a move of such a
#' constant within the rounding of the direction itself (1e-12 of the moves
#' that it sums, as a null vector of the support's columns carries the
#' rounding of the largest column in their factor) passes too.
#'
#' The pivot, a column, is needed where the support's other columns have no
#' exact dependence of their own that is free. With `hold` (the other
#' directions), one that they span is not free: it is theirs, and their pins
#' hold it (with `z1` and `z2` both alternatives' indicators, `z1`'s
#' direction normalized against the pin of `z2`'s at `ASC_2` needs `z2`,
#' whose own dependence is `z2`'s direction). Moving a constant that another
#' pin holds is not enough: with `z` the indicator of alternative 3, pinned
#' at `ASC_3`, a dependence of `x2` on that indicator moves `ASC_3`, and
#' with `z` standing in for `ASC_3` it moves no pin at all.
#' @param ex `.mxl_location_space()`'s `ex`.
#' @param C The direction's core coordinates (columns, then joined groups).
#' @param piv,others The direction's pivot and the others', as rows of the
#'   parameters (`cand`).
#' @param accept NULL, or a function of a settled direction: whether to
#'   take it.
#' @param skip A support not to try again.
#' @param hold NULL, or the other directions over the parameters (as
#'   `full()` gives them), one column for each of `others`, each 1 at its
#'   own pivot and 0 at the others': the exact dependences of the support's
#'   other columns that they span are not free. NULL: none is held.
#' @returns List: `v` (the direction's moves, over `cand`), `on` (its
#'   support), `ok` (whether the pivot is needed and the support found),
#'   `spare` (whether the support was found and the pivot, a column, is not
#'   needed: its coordinate is rounding's, and a pin of it would leave the
#'   other columns' dependence free); with `accept`, NULL where no support
#'   passes.
#' @noRd
.ident_settle <- function(ex, C, piv, others, accept = NULL, skip = NULL,
                          hold = NULL) {
  nt <- ex$nt
  t <- seq_len(nt)
  ut <- C[t]
  # the other pivots' columns, which a direction normalized against them
  # moves by that normalization's rounding only (`finish()` sets those moves
  # to 0): neither its largest move nor a constant's anchor
  ut[others[others <= nt]] <- 0
  # the joined groups' levels (C[-t] would drop them all where nt is 0)
  ug <- C[seq_along(C) > nt]
  size <- max(abs(C), 0)
  ug[abs(ug) <= 1e-12 * size] <- 0
  finish <- function(u, ok, spare = FALSE) {
    # the constants' moves that are within the rounding of the levels are 0
    qu <- drop(ex$Q %*% u)
    qu[abs(qu) <= ex$tau * drop(ex$QA %*% abs(u))] <- 0
    v <- c(u, qu + drop(ex$G %*% ug))
    v[others] <- 0
    list(v = v, on = which(v != 0), ok = ok, spare = spare)
  }
  # with `accept`, NULL where it refuses
  done <- function(out) if (is.null(accept) || accept(out)) out
  top <- max(abs(ut), 0)
  if (!(top > 1e-9 * size)) return(done(finish(numeric(nt), TRUE)))
  anchor <- if (piv <= nt) piv else which.max(abs(ut))
  # the set of exact directions that holds it (`.ident_parts()`), on whose
  # columns' pass its support is read
  pt <- Find(function(x) anchor %in% x$cols, ex$parts)
  if (is.null(pt)) return(done(finish(ut, FALSE)))
  at <- function(on) match(on, pt$cols)
  can <- !t %in% others & t %in% pt$cols
  # the pivots of others that are constants, as rows of the constants' moves
  oc <- others[others > nt] - nt
  # whether `u` moves such a constant, with the joined groups' levels as
  # `finish()` adds them, by more than the levels' rounding: `finish()`
  # would zero that move, and leave a direction that the rows do not keep.
  # Where the rows read what it returns (`accept`), a move within the
  # rounding of `u` itself passes too, 1e-12 of the moves that it sums: a
  # null vector of the support's columns, it carries the rounding of the
  # largest column in their factor (as the cutoffs take 1e-12 of a
  # direction's largest coordinate for its rounding), and the rows' reading
  # with the other pins' constants held settles that move
  moves <- function(u, g = ug) {
    if (!length(oc)) return(FALSE)
    qu <- drop(ex$Q %*% u) + drop(ex$G %*% g)
    lim <- (ex$tau * (drop(ex$QA %*% abs(u)) + drop(abs(ex$G) %*% abs(g))))[oc]
    if (!is.null(accept)) {
      lim <- lim + 1e-12 * max(abs(u)) * rowSums(abs(ex$Q[oc, u != 0, drop = FALSE]))
    }
    any(abs(qu[oc]) > lim)
  }
  # whether columns `r` have an exact dependence of their own that is free:
  # with `hold`, one that the other directions do not span. Each null
  # vector, less the other directions times its moves of their pivots,
  # leaves nothing on the columns where they span it, but for the rounding
  # of what that sums (a dependence that moves no constant that is another
  # pivot is never spanned: the other pivots that are columns it does not
  # move)
  free <- function(r) {
    nul <- .ident_null(pt$Rw[, at(r), drop = FALSE], pt$lam[at(r)], ex$tau)
    if (!ncol(nul)) return(FALSE)
    if (is.null(hold) || !length(oc)) return(TRUE)
    H <- hold[t, , drop = FALSE]
    for (j in seq_len(ncol(nul))) {
      u <- numeric(nt)
      u[r] <- nul[, j]
      f <- c(u, drop(ex$Q %*% u))[others]
      left <- u - drop(H %*% f)
      if (!(max(abs(left)) <= 1e-6 * max(abs(u) + drop(abs(H) %*% abs(f))))) return(TRUE)
    }
    FALSE
  }
  tried <- list(skip)
  for (cut in c(1e-3, 1e-6, 1e-9, 1e-12, 0)) {
    on <- which((abs(ut) > cut * top | t == anchor) & can)
    if (!is.null(accept)) {
      if (any(vapply(tried, identical, NA, on))) next
      tried <- c(tried, list(on))
    }
    nul <- .ident_null(pt$Rw[, at(on), drop = FALSE], pt$lam[at(on)], ex$tau)
    if (!ncol(nul)) next
    u_on <- drop(nul %*% crossprod(nul, ut[on]))
    k <- match(anchor, on)
    if (!(abs(u_on[k]) > 1e-3 * abs(ut[anchor]))) next
    u <- numeric(nt)
    u[on] <- u_on * (ut[anchor] / u_on[k])
    rest <- setdiff(on, piv)
    spare <- piv <= nt && length(rest) > 0L && free(rest)
    ok <- piv > nt || !spare
    # a support whose dependence moves such a constant holds another
    # dependence, not this direction (which its normalization keeps from
    # moving the constant): a cutoff dropped a coordinate that it needs
    if (moves(u)) next
    out <- done(finish(u, ok, spare))
    if (!is.null(out)) return(out)
  }
  if (is.null(accept)) finish(ut, FALSE)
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
#'   `ill` (NULL, or, named by column, the variation within situations of
#'   the columns that vary by less than 2^-32 of their values, relative to
#'   these: `.mxl_within_summary()`), `ill_dep` (named by column, how such
#'   columns enter a dependence through their rounding: `"comb"`, `"alt"`
#'   or `"lone"`),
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
  # the columns whose values dwarf their variation within situations: the
  # kernels' utilities carry their values' rounding
  ill <- which(!summ$allzero & !summ$quiet & summ$lam > 2^32)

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
  # the rounding of an ill column's utilities, relative to its effect
  rough <- numeric(length(param_names))
  on_ill <- loc[zcol[loc] %in% ill]
  rough[on_ill] <- summ$lam[zcol[on_ill]] * .Machine$double.eps
  # a pin stands only where the rows keep its dependence, each within the
  # rounding of its own terms (`.ident_certify()`); with `hold`, each
  # direction's reading holds those inside alternatives' constants at no move
  certify <- function(dirs, hold = NULL) .ident_certify(d, sp, summ, zcol, dirs, at, hold)
  pins <- .mxl_location_pins(at, sp, rough, certify)
  location <- c(pins, at$alone)
  near <- .mxl_near(at, location, attr(pins, "rejected"))
  # a fixed coefficient that a pin takes out of the model enters no utility,
  # so its column's rounding there is moot; where the pin is held, the fit
  # stops (`.mxl_ident_respond()`), and the column stays in the pins that it
  # offers instead
  taken <- Filter(function(x) {
    !x$fixed && !length(x$stuck) && !length(x$swamped) && !isTRUE(x$small > 0)
  }, location)
  ill <- setdiff(ill, zcol[intersect(vapply(taken, `[[`, 1L, "pivot"), sp$idx$beta)])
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
  # W's columns whose values dwarf their variation: the units read their
  # differences alone, as of the centered columns, which the model cannot
  # tell from them (the warning says what their rounding does to the fit)
  centered <- wc %in% which(!summ$allzero & !summ$quiet & summ$lam > 2^32)
  ctx <- list(d = d, alt = alt, summ = summ, ww = ww, loc = loc, zcol = zcol, null_of = null_of,
              lrms = summ$lscale[wc] - log(max(nrow(d$X), 1)) / 2, centered = centered,
              law = function(moved) {
                if (is.null(law)) {
                  law <<- .mxl_lognormal_rows(d$W, d$M, d$Ti, sp$outside, summ$s1[wc],
                                              summ$div[wc], logn, alt, centered)
                }
                law(moved)
              })
  # a column of zeros is out of the model, with its coefficient's covariances
  left <- empty[wc]
  ch <- .chol_entries(sp)
  gone <- which((left[ch$k] | left[ch$j]) & !ch$pinned)
  spread <- .mxl_spread_null(ctx, sp, left)
  # how each such column enters a dependence that the fit reports through
  # its rounding (`.ident_ill_text()`): in the location, with other columns
  # ("comb"), with the constants alone ("alt") or alone ("lone"); or within
  # situations among W's columns (`ww$exact`), where the spread's flat
  # directions move its entries of Sigma or its spread rests on a
  # log-normal's shape (with others, or alone)
  dep <- character()
  for (x in location) for (i in x$ill) {
    others <- setdiff(x$support, i)
    kind <- if (length(setdiff(others, sp$idx$asc))) "comb" else if (length(others)) "alt" else "lone"
    cn <- .ident_cols(i, sp)
    if (is.na(dep[cn]) || kind == "comb") dep[cn] <- kind
  }
  if (ncol(ww$exact)) {
    len <- rowSums(ww$exact^2)
    at_l <- match(spread$shape, sp$idx$L)
    at_l <- at_l[!is.na(at_l)]
    moved <- c(spread$sigma_cols, ch$k[at_l], ch$j[at_l])
    for (k in intersect(which(wc %in% ill & len > 1e-6 * max(len)), moved)) {
      cn <- sp$w_names[k]
      kind <- if (len[k] > 1 - 1e-6) "lone" else "comb"
      if (is.na(dep[cn]) || kind == "comb") dep[cn] <- kind
    }
  }
  c(list(sp = sp, zero = c(zero, sp$idx$L[gone]),
         zero_col = c(c(sp$x_names, sp$w_names)[zcol[zero]],
                      sp$w_names[ifelse(left[ch$k], ch$k, ch$j)[gone]]),
         location = location, near = near, near_w = near_w,
         ill = if (length(ill)) {
           stats::setNames(1 / summ$lam[ill], c(sp$x_names, sp$w_names)[ill])
         },
         ill_dep = dep,
         sigma_lscale = ifelse(logn, 0, summ$lscale[wc]),
         units = if (is.null(d$Ti)) length(d$M) else length(d$Ti)),
    spread, list(fixes = if (spread$n_spread) .mxl_spread_fixes(ctx, sp, left, spread)))
}

#' The location's near dependences, among the parameters left free
#'
#' A combination of the free parameters' columns that varies within
#' situations (or that the constants absorb) but for less than 1e-7 of the
#' columns' own variation (on the pooled factor), by more than rounding can
#' account for (`.mxl_location_space()`): the likelihood identifies it through
#' that small variation alone. The pins' columns are left out: what they
#' leave is the fit's. A direction that the pooled search takes for exact but
#' that the rows break, each by more than the rounding of its own terms
#' (`.ident_certify()`), is one too where its variation is that small.
#' @param sx `.mxl_location_space()`'s list.
#' @param location The pins.
#' @param rejected The directions that the rows break (`.mxl_location_pins()`'s
#'   attribute), each with `v` over `sx$cand`.
#' @returns NULL, or a list: `par` (the parameters that the near directions
#'   move), `constants` (whether they move constants too), `size` (the
#'   least variation left, relative to the columns') and `undecided`
#'   (whether one is a direction that the rows' reading could not decide).
#' @noRd
.mxl_near <- function(sx, location, rejected = list()) {
  ex <- sx$ex
  ft <- setdiff(seq_len(ex$nt), match(vapply(location, `[[`, 1L, "pivot"), sx$cand))
  if (!length(ft) || !nrow(ex$R1)) return(NULL)
  R <- ex$R1[, ft, drop = FALSE]
  sv <- svd(R, nu = 0L, nv = length(ft))
  dd <- c(sv$d, numeric(length(ft) - length(sv$d)))
  cut <- 1e-7 * max(dd[1L], 1)
  small <- dd <= cut
  B <- .ident_beyond(sv$v[, small, drop = FALSE], .ident_exact_on(ex$parts, ft, ex$tau))
  # the directions that the rows break (`.mxl_location_pins()`), though the
  # pooled search took them for exact: those whose variation is small; and
  # those that the rows' reading could not decide
  undecided <- FALSE
  for (x in rejected) {
    u <- x$v[ft]
    nu <- sqrt(sum(u^2))
    if (nu > 0 && sqrt(sum((R %*% u)^2)) <= cut * nu) {
      B <- cbind(B, u / nu)
      undecided <- undecided || isTRUE(x$undecided)
    }
  }
  if (!ncol(B)) return(NULL)
  len <- rowSums(B^2)
  moved <- ex$Q[, ft, drop = FALSE] %*% B
  list(par = sx$cand[ft][len > 1e-6 * max(len)],
       constants = length(moved) > 0L && max(abs(moved)) > 1e-3 * max(abs(B)),
       size = min(sqrt(colSums((R %*% B)^2))), undecided = undecided)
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
    # a size below the doubles' resolution of the pooled norms, as where a
    # large level elsewhere dwarfs the rows that break a dependence
    if (near$size >= 1e-16) formatC(near$size, digits = 2L, format = "g") else "less than 1e-15",
    " of ", if (many) "their" else "its", " own variation",
    if (isTRUE(near$undecided)) {
      paste0(", which the check could not trace to rounding or not row by row ",
             "within its limits (2^20 pairs of alternatives, 2e8 steps), so the fit ",
             "leaves ", if (many) "them" else "it", " free. If rounding accounts for ",
             "it, ", if (many) "their coefficients are" else "its coefficient is",
             " not identified: pin ", if (many) "one" else "it", " by hand (`lower` ",
             "equal to `upper`). See `identification` in ?run_mxlogit.")
    } else {
      # other columns can account for that variation where their part in it is
      # below the pooled rows' rounding (a limit of the check: the information
      # matrix is then singular)
      paste0(", more than rounding can account for, so the fit leaves ",
             if (many) "them" else "it", " free. Unless other columns account for ",
             "that small variation, the likelihood determines ",
             if (many) "their coefficients" else "its coefficient",
             " through it alone: expect large standard errors and a ",
             "slow fit, and check how the columns were built. See `identification` in ",
             "?run_mxlogit.")
    })
}

#' The within factor of W's columns, for the spread
#'
#' The summary's factor on W's columns (`.mxl_within_summary()`), and where
#' it leaves a direction within 1e-7 of the columns' size or of their values',
#' a second pass over the rows (`.ident_refine()`), rotated onto its singular
#' vectors, whose factors have those small directions to the columns' own
#' accuracy (as `.mxl_location_space()` reads the location's); the directions
#' that rounding can account for, row by row, are exact. The constants play
#' no part: they move the utilities' location, not the random coefficients'
#' spread.
#' @param d The prepared `input_data`.
#' @param summ `.mxl_within_summary()`'s list.
#' @param wc W's columns in it.
#' @param outside Whether the model has an outside option.
#' @param n_alt The number of inside alternatives.
#' @returns List: `R` (the pooled factor, on unit-norm columns, or with the
#'   rows read again the first pass's factor: `.ident_refine()`'s), `parts`
#'   (`.ident_parts()`'s list), `tau` and `exact` (an orthonormal basis of the
#'   exact directions, in columns).
#' @noRd
.mxl_w_within <- function(d, summ, wc, outside, n_alt) {
  p <- length(wc)
  R <- summ$R[, wc, drop = FALSE]
  lam <- summ$lam[wc]
  tau <- .ident_tau(p)
  rf <- list(R = R, parts = list())
  exact <- matrix(0, p, 0L)
  if (p && (ncol(.null_space(R)) || ncol(.ident_null(R, lam, 1e-7)))) {
    rf <- .ident_refine(.mxl_row_walker(d, summ, wc, outside, n_alt), R,
                        function(Z, a, b) Z, NULL, tau)
    exact <- rf$exact
  }
  list(R = rf$R, parts = rf$parts, tau = tau, exact = exact)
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
  B <- .ident_beyond(sv$v[, small, drop = FALSE], .ident_exact_on(ww$parts, on, ww$tau))
  if (!ncol(B)) return(NULL)
  len <- rowSums(B^2)
  list(cols = on[len > 1e-6 * max(len)], size = min(sqrt(colSums((R %*% B)^2))))
}

#' Columns whose values dwarf their variation within situations, in words
#'
#' The kernels compute each row's utility from the values, so a difference
#' between two rows carries the rounding of the values, about 2^-53 of
#' them, which the column's variation within situations, `ratio` of its
#' values (root mean squares), divides into. Where that rounding is as large
#' as the variation, the variation can itself be rounding (a variable that
#' is constant within situations, computed through others), which no value
#' subtracted per situation removes: the text says so, for those columns.
#' A column that enters a dependence that the fit reports through that
#' rounding (`dep`) varies, but for it, as a combination of other columns,
#' as the constants do, or not at all: subtracting a value per situation
#' could keep the rounding as variation that the check takes for the
#' column's own, so the text says to leave it out or to compute it again
#' (`.ident_rough_remedy()`).
#' @param ill `.mxl_identification()`'s `ill`.
#' @param dep Its `ill_dep`.
#' @param sp The specification.
#' @noRd
.ident_ill_text <- function(ill, dep = character(), sp = NULL) {
  # a column in both X and W (a random coefficient's, without `rc_mean`) is
  # named once
  nm <- unique(names(ill))
  many <- length(nm) > 1L
  r <- min(ill)
  dep <- dep[intersect(names(ill), names(dep))]
  apart <- setdiff(names(ill), names(dep))
  rough <- setdiff(names(ill)[.Machine$double.eps / ill >= 1], names(dep))
  some <- length(rough) > 1L
  how <- function(kind, one, more) {
    cols <- names(dep)[dep == kind]
    if (length(cols)) paste(.ident_names(cols, 8L), if (length(cols) > 1L) more else one)
  }
  ways <- c(how("comb", "varies as a combination of other columns",
                "vary as a combination of other columns"),
            how("alt", "varies only as the constants do", "vary only as the constants do"),
            how("lone", "takes one value", "take one value"))
  paste0(
    .ident_names(nm, 8L), if (many) " vary" else " varies",
    " within choice situations by ", if (many) "as little as " else "only ",
    formatC(r, digits = 2L, format = "g"), " of ", if (many) "their" else "its",
    " values (root mean squares over the rows). The fit computes each utility from ",
    "the values, so the utility differences carry rounding errors of about ",
    formatC(.Machine$double.eps / r, digits = 2L, format = "g"), " times what ",
    if (many) "these columns add" else "the column adds", " to them, in root mean ",
    "square.",
    if (length(apart)) paste0(
      " Subtracting from ", if (!length(dep)) {
        if (many) "each column" else "it"
      } else if (length(apart) > 1L) {
        paste("each of", .ident_names(apart, 8L))
      } else apart,
      " any one value per choice situation ",
      "(its mean there, say) leaves the model as it is and removes them."),
    if (length(dep)) paste0(
      " Within situations, ", .ident_and(ways), if (length(ways) > 1L) ",",
      " but for this rounding, ", if (length(ways) > 1L) "dependences" else "a dependence",
      " that the fit reports. ", .ident_rough_remedy(names(dep), sp)),
    if (length(rough)) paste0(
      " Where the variation of ", .ident_names(rough, 8L), " within situations ",
      "is itself rounding, as that of a variable that is constant within ",
      "situations but computed through others can be, ", if (some) "they have" else "it has",
      " none to estimate ", if (some) "coefficients" else "a coefficient", " from, ",
      "and subtracting a value per situation does not change that: leave ",
      if (some) "them" else "it", " out."),
    " See `identification` in ?run_mxlogit.")
}

#' A weakly revealed direction of the spread, in words
#' @param weak `.mxl_spread_weak()`'s list.
#' @param chk `.mxl_identification()`'s list.
#' @param units What the likelihood units are.
#' @noRd
.ident_spread_weak_text <- function(weak, chk, units) {
  sp <- chk$sp
  wn <- sp$w_names
  many <- weak$n > 1L
  what <- if (!weak$n) {
    paste0("the random coefficients' spread along ", .ident_names(sp$names[weak$par], 8L))
  } else if (is.null(weak$spread)) {
    paste0(weak$n, " combinations of the random coefficients' covariance")
  } else {
    paste0(paste(apply(weak$spread, 2L, .ident_sigma_text, lscale = chk$sigma_lscale),
                 collapse = "; "),
           " (Sigma_<i><j> numbers the columns of W: ",
           paste0(seq_along(wn), " = ", wn, collapse = ", "), ")")
  }
  paste0(
    "The ", units, "s reveal ", what, " only through forms of their differences ",
    "of W that weigh ", if (many) "them" else "it", " by ",
    formatC(weak$size, digits = 2L, format = "g"), " of what they weigh the rest: ",
    "more than rounding can account for, so the fit leaves ", if (many) "them" else "it",
    " free, but the likelihood determines ", if (many) "them" else "it",
    " through that small weight alone. Expect large standard errors and a slow fit. ",
    "See `identification` in ?run_mxlogit.")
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
#'   (`W`'s columns that depend on others within situations), `sigma_cols`
#'   (those whose entries of Sigma the flat directions move) and
#'   `units_read`.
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
    hn <- if (length(pt$H)) svd(pt$H, nu = 0L, nv = 0L)$d[1L] else 1
    walk <- .mxl_spread_walk(d$W, d$M, d$Ti, sp$outside, summ$s1[wc], summ$div[wc],
                             pt$rows_of, B,
                             .mxl_pooled_rank(Qw, pt$rows_of, B, pt$whole, TRUE, hn),
                             pt$whole, ctx$alt, exact = TRUE, span = Qw, hn = hn,
                             centered = ctx$centered)
    x$null <- .complement(walk$B)
    x$read <- walk$read
    # the directions that no unit shows by more than 1e-7 of its forms
    weak <- walk$best < 1e-7
    if (any(weak)) {
      x$weak <- list(dir = walk$B[, weak, drop = FALSE], size = min(walk$best[weak]))
    }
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
              wcols_drop = integer(), sigma_cols = integer(), units_read = read,
              weak = .mxl_spread_weak(x$weak, pt))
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
    out$sigma_cols <- on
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

#' The spread's weakly revealed directions, for the warning
#'
#' Their changes of Sigma (`.mxl_sigma_moves()`): as combinations of Sigma's
#' entries, only the units' weak forms reveal them, and only by `size` of
#' those forms. One or two are written out, as `.mxl_spread_null()` writes
#' the flat ones; directions that leave Sigma as it is are named by their
#' parameters.
#' @param weak NULL, or the walk's: `dir` (the directions, in the point's
#'   free entries) and `size`.
#' @param pt The point (`.mxl_spread_point()`).
#' @returns NULL, or a list: `spread` (NULL, or the combinations, a column
#'   each), `n` (their number), `par` (the parameters that the directions
#'   move) and `size`.
#' @noRd
.mxl_spread_weak <- function(weak, pt) {
  if (is.null(weak)) return(NULL)
  S <- .span_basis(.mxl_sigma_moves(weak$dir, pt), tol = 1e-6)
  len <- rowSums(weak$dir^2)
  list(spread = if (ncol(S) && ncol(S) <= 2L) {
         matrix(unlist(lapply(.mxl_flat_directions(S, rev(seq_len(nrow(S)))), `[[`, "v")),
                nrow(S))
       },
       n = ncol(S), par = pt$par[len > 1e-6 * max(len)], size = weak$size)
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
  # two significant digits, unpadded (formatC() pads "1" to "  1"); a
  # coefficient that shows as 1 is left out
  shown <- sprintf("%.2g", abs(cf))
  mag <- ifelse(shown == "1", "", paste0(shown, " "))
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
  if (length(chk$ill)) {
    .warn_now(warningCondition(.ident_ill_text(chk$ill, chk$ill_dep, sp),
                               class = "choicer_near_dependence"))
  }
  if (!is.null(chk$weak)) {
    .warn_now(warningCondition(.ident_spread_weak_text(chk$weak, chk, units),
                               class = "choicer_near_dependence"))
  }
  if (!length(loc) && !length(chk$zero) && !chk$n_spread && !length(chk$shape)) {
    return(list(pins = integer(), record = NULL))
  }
  pins <- vapply(loc, `[[`, 1L, "pivot")
  # a group of constants that concentrate_out_asc solves: none can be pinned
  conc <- any(pins %in% sp$solved)
  held <- Filter(function(x) {
    x$fixed || length(x$stuck) || length(x$swamped) || isTRUE(x$small > 0)
  }, loc)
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
      " by more than the rounding of their differences of W can account for, and along ",
      if (chk$n_sigma > 1L) "them" else "it",
      " the likelihood is flat, but for that rounding and simulation error.")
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

#' The columns of fixed coefficients and random coefficients' means
#' @param i Positions in theta.
#' @param sp The specification.
#' @noRd
.ident_cols <- function(i, sp) {
  unique(ifelse(i %in% sp$idx$beta, sp$x_names[match(i, sp$idx$beta)],
                sp$w_names[match(i, sp$idx$mu)]))
}

#' What to do with columns whose values dwarf their variation, in a dependence
#'
#' Their variation within situations is, but for their values' rounding, a
#' combination of other columns' (or of none). Subtracting a value per
#' situation from the stored values can keep the rounding, as variation that
#' no longer looks like rounding: the check would find no dependence, and
#' the fit would identify the direction from the rounding. Left out, a
#' column of W takes its random coefficient's spread with it, and all of W
#' every random coefficient, which leaves a multinomial logit.
#' @param cols The columns' names.
#' @param sp The specification, or NULL.
#' @param then What leaving them out or computing them again can still need,
#'   after "and then, where the fit still stops,": left out, they can leave a
#'   dependence that their rounding did not cause; computed again, a column
#'   can also differ from what its stored values show by their rounding, or
#'   be a combination of others at its levels, which `prepare_mxl_data()`
#'   drops.
#' @param also Other ways: between the two, or after both where `then` is
#'   given.
#' @returns Two sentences.
#' @noRd
.ident_rough_remedy <- function(cols, sp = NULL, then = NULL, also = NULL) {
  many <- length(cols) > 1L
  w <- intersect(cols, sp$w_names)
  spread <- if (length(w) && all(sp$w_names %in% w)) {
    # with no random coefficient left, the model is a multinomial logit
    paste0(" (which leaves no random coefficient: what remains is a multinomial logit, ",
           "which run_mnlogit() fits)")
  } else if (length(w)) {
    paste0(" (which drops ", if (length(w) < length(cols)) {
      paste0("the spread", if (length(w) > 1L) "s", " of the random coefficient",
             if (length(w) > 1L) "s", " on ", .ident_names(w))
    } else if (many) "their random coefficients' spreads" else "its random coefficient's spread",
    " too)")
  }
  leave <- paste0("leave ", .ident_names(cols), " out", spread)
  redo <- paste0("compute ", if (many) "them" else "it", " again from ", if (many) "their" else "its",
                 " sources without the large part that ", if (many) "their" else "its",
                 " values share within each choice situation")
  # what either can still need follows both, and the other ways come after
  ways <- if (length(then)) {
    paste0(leave, ", or ", redo, ", and then, where the fit still stops, ", then,
           if (length(also)) paste0("; or ", .ident_or(also)))
  } else .ident_or(c(leave, also, redo))
  paste0(toupper(substr(ways, 1L, 1L)), substring(ways, 2L),
         ". Subtracting that part from the stored values instead can keep their rounding, ",
         "which the fit would then take for variation.")
}

#' Alternatives, or items, in a sentence
#' @noRd
.ident_or <- function(x) {
  if (length(x) < 2L) return(x)
  paste0(paste(x[-length(x)], collapse = ", "), ", or ", x[length(x)])
}

#' Items, in a sentence
#' @noRd
.ident_and <- function(x) {
  if (length(x) < 2L) return(x)
  paste0(paste(x[-length(x)], collapse = ", "), ", and ", x[length(x)])
}

#' Why a location dependence's pin at 0 could move the maximum, in words
#'
#' Where a column's rounding swamped a pin tried, or would swamp one by
#' hand (`x$rough`), the remedy is to leave that column out or to compute it
#' again without the large part that its values share within situations
#' (`.ident_rough_remedy()`), and then, where that leaves no set of pins
#' that passes (`x$again`), to pin one parameter by hand or, where it would
#' pass so (`x$again_free`), to drop the bounds. Those pins by hand
#' (`x$who`) pass the check's tests once the columns named are computed
#' again (`.mxl_location_pins()` names every column whose rounding would
#' still swamp one, in any dependence that moves it); a log-normal mean
#' among them comes with how to take its shift to 0. The pin is needed only
#' where the fit still stops: the stored values give the dependences only up
#' to their rounding, and a column computed again can be a combination of
#' the others at its levels too, which `prepare_mxl_data()` drops. The pins
#' by hand that pass the check's tests as the columns are
#' come with it (`x$hand`); elsewhere they are the remedy. Either adds that
#' dropping the bounds would do, where with them dropped a set of pins
#' passes (`x$free`). The text names the pins by hand that such a column's
#' rounding would swamp, where it has not named that column ("some of" the
#' columns, where the pins would leave different ones).
#'
#' Where the pin is held because its pivot barely moves the dependence
#' (`x$small`, its share of what `x$top` moves, `.mxl_location_pins()`), the
#' pin would put the coefficients that absorb it at scales that the fit does
#' not reach from its start; no pin by hand is offered of a parameter that
#' the dependence moves as little.
#'
#' @param x The direction.
#' @param sp The specification.
#' @returns One to five sentences.
#' @noRd
.ident_held_text <- function(x, sp) {
  nm <- sp$names
  p <- nm[x$pivot]
  finite <- is.finite(sp$lower) | is.finite(sp$upper)
  are <- function(v, plural, single) if (length(v) > 1L) plural else single
  col <- function(i) .ident_cols(i, sp)
  why <- if (x$fixed) {
    paste0("0 is outside ", p, "'s bounds, so it cannot be pinned there")
  } else if (length(x$stuck)) {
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
  # a direction that does not move its pivot is held with NA among these
  # (`.mxl_location_pins()`), which names no column
  swamped <- x$swamped[!is.na(x$swamped)]
  self <- x$pivot %in% swamped
  sw <- setdiff(swamped, x$pivot)
  if ((self || length(sw)) && !x$fixed) {
    cs <- col(sw)
    why <- paste0(
      if (is.null(why)) paste0("A pin of ", p, " at 0 would ") else paste0(why, ", and the pin would "),
      paste(c(if (self) {
        paste0("leave ", col(x$pivot), " in the utilities (its log-normal coefficient's shift ",
               "at 1), and ", col(x$pivot), "'s values dwarf its variation within choice ",
               "situations, so their rounding can swamp its effect")
      }, if (length(sw)) {
        paste0("move its effect onto the coefficient",
               are(cs, "s", ""), " of ", .ident_names(cs), ", whose values dwarf ",
               are(cs, "their", "its"), " variation within choice situations, at a scale ",
               "where their rounding can swamp it")
      }), collapse = "; it would also "))
  }
  if (is.null(why) && isTRUE(x$small > 0)) {
    why <- paste0("A pin of ", p, " at 0 would put the coefficients that absorb it at scales ",
                  "that the fit does not reach from its start: ", p, " moves by only ",
                  sprintf("%.2g", x$small), " of what ", nm[x$top], " moves in this ",
                  "dependence (each times its column's norm), and none that it moves more ",
                  "can be pinned instead")
  }
  if (is.null(why)) {
    why <- paste0(p, "'s part in this dependence is within the rounding of the columns' ",
                  "values, so a pin of it at 0 cannot hold the dependence")
  }
  # the pins by hand that such a column's rounding would swamp, where the
  # text has not named the column; a lone pin whose own column stays (its
  # bounds exclude 0) leaves "its own column" where that has its name, and
  # pins that would leave different columns leave "some of" them
  told <- if (!x$fixed) c(sw, if (self) x$pivot)
  by <- sort(setdiff(unique(unlist(x$hand_sw$by)), told))
  if (length(by)) {
    hit <- vapply(x$hand_sw$by, function(b) any(b %in% by), NA)
    bad <- x$hand_sw$par[hit]
    some <- !all(vapply(x$hand_sw$by[hit], function(b) all(by %in% b), NA))
    cb <- col(by)
    own <- length(bad) == 1L && bad %in% by && identical(col(bad), nm[bad])
    oth <- setdiff(by, if (own) bad)
    why <- paste0(why, "; pinned by hand, ", if (length(bad) > 1L) "each of ",
                  .ident_names(nm[bad]), " would leave ", if (some) "some of ",
                  paste(c(if (own) "its own column", if (length(oth)) .ident_names(col(oth))),
                        collapse = " and "),
                  " in the utilities, whose values dwarf ", are(cb, "their", "its"),
                  " variation within choice situations, at a scale where their rounding ",
                  "can swamp the pin")
  }
  # a log-normal mean pinned far below 0 takes its coefficient's shift to 0
  pin <- function(who, it = TRUE) {
    logn <- intersect(who, sp$idx$mu[sp$rc_dist == 1L])
    paste0("pin ", if (length(who) > 1L) {
      paste0("one of ", .ident_names(nm[who]))
    } else if (it && length(who) == 1L && who == x$pivot) "it" else nm[who],
    " yourself (`lower` and `upper` at one value its bounds allow",
    if (length(logn)) {
      paste0("; a large negative ", paste(nm[logn], collapse = " or "), " makes its shift vanish")
    }, ")")
  }
  if (length(x$rough)) {
    then <- if (!x$again) {
      paste0(pin(x$who, FALSE), if (x$again_free && !x$free) " or drop the bounds")
    }
    also <- c(if (x$free) "drop the bounds", if (length(x$hand)) pin(x$hand, FALSE))
    return(paste0(why, ". ", .ident_rough_remedy(col(x$rough), sp, then, also)))
  }
  # with no pin by hand to offer, only dropping the bounds is left to say
  if (!length(x$hand)) return(paste0(why, if (x$free) ". Drop the bounds", "."))
  s <- paste0(pin(x$hand), if (x$free) ", or drop the bounds", ".")
  paste0(why, ". ", toupper(substr(s, 1L, 1L)), substring(s, 2L))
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

#' Each pin's moves of the utilities, summarized block by block
#'
#' Along a pin's flat direction a row's utility moves by the scaled moves
#' (`fit$identification$scaled`) times its columns over 2^`unit`, plus its
#' alternative's constant's move: terms of the columns' own magnitudes,
#' whatever their units, which keep the part of a column that the direction
#' needs but moves by little. The data are read in blocks of whole choice
#' situations, of about `block` rows, and only summaries are kept, one set
#' per pin. Two rows of a situation break the dependence by the difference
#' of their moves, measured against the two rows' terms' magnitudes (with an
#' outside option, a row by its move, against its own terms), of which
#' rounding leaves a few ulps: each break is measured against the values
#' that it combines, which no other row's magnitudes can hide, of its own
#' situation or of another, whichever alternative comes first, and the
#' largest over the pairs is found exactly (`.pair_break()`). The constants'
#' moves are not in the magnitudes, which would otherwise depend on which
#' alternative is the reference: they have an allowance of 16 ulps of their
#' own. Without an outside option a situation's level is the move of its row
#' with the smallest terms (`.situation_least()`), measured against its own
#' terms, whose rounding the level carries.
#' @param object A fit.
#' @param d Data as `resolve_predict_newdata()` returns them, or the fit's
#'   own (whose `W` can have a row per alternative).
#' @param weights `d`'s weights, one per choice situation, for its levels;
#'   NULL for none (and no levels).
#' @param base Data with as many situations as `d`, whose levels are
#'   compared with `d`'s situation by situation; NULL for none.
#' @param base_weights `base`'s weights.
#' @param block The rows a block holds, about (a situation is never split).
#' @returns A list over the pins: `brk` (`d`'s largest break), `tol` (the
#'   most rounding leaves of a dependence on a pair of rows, relative to the
#'   two rows' terms: four times the check's allowance, twice what a pair of
#'   the estimation data's rows can show) and `columns` (whether the
#'   direction moves a column's coefficient); with weights, `level`, a list
#'   of `nonzero` (whether a situation's level is more than `tol` of its
#'   row's magnitudes), `mean` (the levels' weighted mean), `scale` (the
#'   magnitudes', the weights taken as their absolute values) and `n` (the
#'   situations); with `base`, `base` (`base`'s `level` list) and `moved`
#'   (whether a situation's levels in `d` and `base` differ by more than
#'   `tol` of the two rows' magnitudes).
#' @noRd
.alias_pass <- function(object, d, weights = NULL, base = NULL, base_weights = NULL,
                        block = 65536) {
  sc <- object$identification$scaled
  pm <- object$param_map
  nm <- names(object$coefficients)
  within <- !object$include_outside_option
  pins <- lapply(sc$aliases, function(w) {
    at <- match(names(w), nm)
    a <- at %in% pm$asc
    i <- which(at %in% c(pm$beta, pm$mu))
    # a constant is its alternative's; without an outside option alternative
    # 1 has none
    level <- if (any(a)) {
      lv <- numeric(length(pm$asc) + within)
      lv[match(at[a], pm$asc) + within] <- w[a]
      lv
    }
    # the check took each pin where every row kept it within its allowance
    # tau of the row's and its reference's terms, so a pair of the
    # estimation data's rows breaks it by up to 2 tau of theirs: four times
    # tau, whatever the number of terms, and no cutoff of its own, which a
    # level common to a pair's rows (a timestamp in milliseconds) would
    # pass a break of order 1 through
    list(at = at[i], w = unname(w[i]), unit = unname(sc$unit[names(w)[i]]), level = level,
         tol = 4 * (sc$tau %||% .ident_tau()))
  })
  K <- length(pins)
  # one pin's moves of a block's rows (alternatives `alt`), and the
  # magnitudes of their terms: the constants' moves are left out of these,
  # where they would depend on which alternative is the reference (as in
  # `.ident_certify()`), and have an allowance of 16 ulps of their own for
  # their rounding, in units of `tol`
  moves <- function(dd, p, rows, alt) {
    per_alt <- !is.null(dd$W) && nrow(dd$W) != nrow(dd$X)
    move <- if (!is.null(p$level)) p$level[alt]
    lmag <- if (!is.null(p$level)) abs(move) else 0
    mag <- 0
    for (i in seq_along(p$at)) {
      col <- if (p$at[i] %in% pm$beta) {
        dd$X[rows, match(p$at[i], pm$beta)]
      } else if (per_alt) {
        dd$W[alt, match(p$at[i], pm$mu)]
      } else {
        dd$W[rows, match(p$at[i], pm$mu)]
      }
      z <- p$w[i] * .times_pow2(col, -p$unit[i])
      move <- if (is.null(move)) z else move + z
      mag <- mag + abs(z)
    }
    list(move = move, mag = mag + lmag * (16 * .Machine$double.eps / p$tol))
  }
  levels <- within && !is.null(weights)
  aligned <- levels && !is.null(base)
  N <- length(d$M)
  J1 <- length(pm$asc) + within
  any_const <- any(vapply(pins, function(p) !length(p$at), NA))
  brk <- numeric(K)
  acc <- function() list(nonzero = logical(K), lsum = numeric(K), ssum = numeric(K), wsum = 0)
  A <- acc()
  B <- acc()
  moved <- logical(K)
  # a block's levels and their rows' magnitudes, accumulated
  add <- function(S, lv, mg, wt, tol, k) {
    S$nonzero[k] <- S$nonzero[k] || any(abs(lv) > tol * mg, na.rm = TRUE)
    S$lsum[k] <- S$lsum[k] + sum(wt * lv)
    S$ssum[k] <- S$ssum[k] + sum(abs(wt) * mg)
    S
  }
  # blocks of whole situations, of at most `block` rows of each data (one
  # situation where it alone has more): no vector as long as the data
  from <- 1
  row0 <- 0
  row0_b <- 0
  while (from <= N) {
    s <- from:min(N, from + block - 1)
    cm <- cumsum(as.numeric(d$M[s]))
    fits <- cm <= block
    if (aligned) {
      cmb <- cumsum(as.numeric(base$M[s]))
      fits <- fits & cmb <= block
    }
    n <- max(1L, sum(fits))
    s <- s[seq_len(n)]
    m <- diff(c(0, cm[seq_len(n)]))
    rows <- row0 + seq_len(cm[n])
    st <- as.integer(cumsum(m) - m + 1)
    row0 <- row0 + cm[n]
    if (aligned) {
      mb <- diff(c(0, cmb[seq_len(n)]))
      rows_b <- row0_b + seq_len(cmb[n])
      st_b <- as.integer(cumsum(mb) - mb + 1)
      row0_b <- row0_b + cmb[n]
    }
    alt <- d$alt_idx[rows]
    if (within) f <- rep.int(st, m)
    if (aligned) alt_b <- base$alt_idx[rows_b]
    if (any_const) {
      # a direction of constants alone moves a row by its alternative's
      # constant: the block's pairs of a row's alternative and its
      # situation's first row's (its alternatives, with an outside option)
      # are all it needs, and the situations' first rows' alternatives
      u <- unique(if (within) alt + J1 * (alt[f] - 1) else alt)
      ua <- (u - 1) %% J1 + 1
      ub <- (u - 1) %/% J1 + 1
      af <- alt[st]
      if (aligned) bf <- alt_b[st_b]
    }
    for (k in seq_len(K)) {
      p <- pins[[k]]
      if (!length(p$at)) {
        lvl <- p$level
        # NaN, 0 / 0, where no constant moves the rows
        r <- if (within) {
          abs(lvl[ua] - lvl[ub]) / (abs(lvl[ua]) + abs(lvl[ub]))
        } else {
          abs(lvl[ua]) / abs(lvl[ua])
        }
        brk[k] <- max(brk[k], r, na.rm = TRUE)
        if (levels) {
          lv <- lvl[af]
          mg <- abs(lv)
          A <- add(A, lv, mg, weights[s], p$tol, k)
          if (aligned) {
            lb <- lvl[bf]
            gb <- abs(lb)
            B <- add(B, lb, gb, base_weights[s], p$tol, k)
            moved[k] <- moved[k] || any(abs(lv - lb) > p$tol * (mg + gb), na.rm = TRUE)
          }
        }
        next
      }
      mv <- moves(d, p, rows, alt)
      a <- mv$move
      g <- mv$mag
      # each pair of a situation's rows, on the two rows' terms, from each
      # row against the situation's row with the smallest terms (with an
      # outside option, a row alone, on its own); NaN, 0 / 0, where no term
      # moves them
      if (within) {
        lo <- .situation_least(g, m)
        ref <- rep.int(lo, m)
        r <- abs(a - a[ref]) / (g + g[ref])
        brk[k] <- .pair_break(a, g, m, max(brk[k], r, na.rm = TRUE))
      } else {
        r <- abs(a) / g
        brk[k] <- max(brk[k], r, na.rm = TRUE)
      }
      if (levels) {
        # a situation's level is that row's move, on its own terms
        lv <- a[lo]
        mg <- g[lo]
        A <- add(A, lv, mg, weights[s], p$tol, k)
        if (aligned) {
          mvb <- moves(base, p, rows_b, alt_b)
          lob <- .situation_least(mvb$mag, mb)
          lb <- mvb$move[lob]
          gb <- mvb$mag[lob]
          B <- add(B, lb, gb, base_weights[s], p$tol, k)
          moved[k] <- moved[k] || any(abs(lv - lb) > p$tol * (mg + gb), na.rm = TRUE)
        }
      }
    }
    if (levels) A$wsum <- A$wsum + sum(weights[s])
    if (aligned) B$wsum <- B$wsum + sum(base_weights[s])
    from <- from + n
  }
  summary_of <- function(S, k, n) {
    list(nonzero = S$nonzero[k], mean = S$lsum[k] / S$wsum, scale = S$ssum[k] / abs(S$wsum),
         n = n)
  }
  out <- lapply(seq_len(K), function(k) {
    x <- list(brk = brk[k], tol = pins[[k]]$tol, columns = length(pins[[k]]$at) > 0L)
    if (levels) x$level <- summary_of(A, k, N)
    if (aligned) {
      x$base <- summary_of(B, k, N)
      x$moved <- moved[k]
    }
    x
  })
  stats::setNames(out, names(sc$aliases))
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
#' on the scaled effects, so a column that the dependence needs counts
#' however little it moves, and each row's break against the values that it
#' combines in the two rows compared (`.alias_pass()`); the tolerance is four
#' times the check's allowance, twice what the estimation data's pairs of
#' rows can show, with no cutoff of its own. A finite difference breaks
#' it by its step over the values it combines in the rows compared (x + 1e-6
#' for one alternative, x + age kept: 1e-6 over those rows' |x| + |x + age|), and
#' its change in the predictions is then the pin's alone. Data stored with
#' fewer digits than the estimation data break it by their rounding, which
#' can be more: no cutoff above rounding tells the two apart.
#' @param object A fit.
#' @param d The new data, as `resolve_predict_newdata()` returns them.
#' @param pass NULL, or `.alias_pass()`'s list on them, where the caller
#'   has read them already.
#' @returns NULL, invisibly.
#' @noRd
.warn_newdata_aliases <- function(object, d, pass = NULL) {
  if (!length(object$identification$scaled$aliases)) return(invisible(NULL))
  if (is.null(pass)) pass <- .alias_pass(object, d)
  brk <- vapply(pass, `[[`, 0, "brk")
  broken <- brk > vapply(pass, `[[`, 0, "tol")
  if (any(broken)) {
    warning(warningCondition(paste0(
      "`newdata` breaks the dependence", if (sum(broken) > 1L) "s",
      " for which the fit pinned ", .ident_names(names(brk)[broken]),
      " at 0 (fit$identification$aliases), by up to ",
      format(signif(max(brk[broken]), 2)), " of the values that ",
      if (sum(broken) > 1L) "they combine" else "it combines",
      if (object$include_outside_option) " in a row" else " in two rows of a choice situation",
      ". The estimation data fit any other value as ",
      "well, but these predictions change with it, in proportion to the ",
      "break: data stored with fewer digits than the estimation data break ",
      "it by their rounding."),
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
#' direction that moves a column's coefficient and gives a situation of
#' either data a level is enough for the warning. A direction of constants
#' alone gives a group of alternatives' situations their level, a
#' normalization as the reference alternative's is: compared, a situation's
#' change is determined where its group is the same. A change in the
#' weighted mean (`mean`, for the mean consumer surplus) is determined only
#' where the levels' weighted means are the same in both data, each with
#' its own weights (the estimation data's are the fit's): weights alone can
#' move it, and so can another mix of groups. Their difference is measured
#' against the weighted means of the levels' magnitudes, with an allowance
#' for the sums' rounding. Directions that the new data break have their own
#' warning (`.warn_newdata_aliases()`), given first, from the same pass over
#' the data, which are read block by block (`.alias_pass()`).
#' @param object A fit.
#' @param d The new data, as `resolve_predict_newdata()` returns them.
#' @param what The quantity, for the warning.
#' @param mean Whether the weighted mean is compared as well.
#' @returns NULL, invisibly.
#' @noRd
.warn_welfare_levels <- function(object, d, what, mean = FALSE) {
  if (!length(object$identification$scaled$aliases)) return(invisible(NULL))
  if (object$include_outside_option) return(.warn_newdata_aliases(object, d))
  base <- object[["data"]]
  same <- !is.null(base) && length(base$M) == length(d$M)
  wd <- d$weights %||% rep(1, length(d$M))
  wb <- if (!is.null(base)) base$weights %||% rep(1, length(base$M))
  pass <- .alias_pass(object, d, weights = wd, base = if (same) base, base_weights = wb)
  .warn_newdata_aliases(object, d, pass)
  if (!is.null(base) && !same) {
    old <- .alias_pass(object, base, weights = wb)
    for (k in seq_along(pass)) pass[[k]]$base <- old[[k]]$level
    rm(old)
  }
  keep <- vapply(pass, function(x) x$brk <= x$tol, NA)
  nm <- names(pass)
  if (same) {
    warned <- keep & vapply(pass, `[[`, NA, "moved")
    if (any(warned)) {
      warning(warningCondition(paste0(
        "`newdata` changes, from the estimation data's, the amount that the ",
        "dependence", if (sum(warned) > 1L) "s", " for which the fit pinned ",
        .ident_names(nm[warned]), " at 0 (fit$identification$aliases) ",
        "add", if (sum(warned) == 1L) "s", " to all of a choice situation's ",
        "utilities. The choices do not determine that amount, so the change in ",
        what, " from the estimation data depends on the pin: other values fit ",
        "them as well and give other changes."),
        class = "choicer_unidentified_specification"))
    }
  } else {
    warned <- keep & vapply(pass, function(x) {
      x$columns && (x$level$nonzero || isTRUE(x$base$nonzero))
    }, NA)
    if (any(warned)) {
      warning(warningCondition(paste0(
        "The dependence", if (sum(warned) > 1L) "s", " for which the fit pinned ",
        .ident_names(nm[warned]), " at 0 (fit$identification$aliases) ",
        "add", if (sum(warned) == 1L) "s", " to all of a choice situation's ",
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
  if (mean && !is.null(base)) {
    shifted <- keep & !warned & vapply(pass, function(x) {
      a <- x$level
      b <- x$base
      isTRUE(abs(a$mean - b$mean) >
               (x$tol + (a$n + b$n) * .Machine$double.eps) * (a$scale + b$scale))
    }, NA)
    if (any(shifted)) {
      warning(warningCondition(paste0(
        "The weighted mean of the amount that the dependence",
        if (sum(shifted) > 1L) "s", " for which the fit pinned ",
        .ident_names(nm[shifted]), " at 0 (fit$identification$aliases) ",
        "add", if (sum(shifted) == 1L) "s", " to all of a choice situation's ",
        "utilities differs between `newdata`, with its weights, and the ",
        "estimation data. The choices do not determine that amount, so the change in ",
        "the mean ", what, " (mean_cs) from the estimation data depends on the ",
        "pin: other values fit them as well and give other changes."),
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
