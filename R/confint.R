#' Confidence intervals for a coefficient or a linear combination across windows
#'
#' Compute two-sided pointwise intervals or one simultaneous band for a
#' fixed linear combination of coefficients across selected windows.
#'
#' @param object A fit from \code{\link{roll_regres}} or
#' \code{\link{roll_regres.fit}}.
#' @param parm One coefficient name or column number. Omit this argument
#' when you supply \code{contrast}.
#' @param level Confidence level between zero and one.
#' @param ... Reserved for future use.
#' @param contrast A nonzero numeric vector. Name the entries to select
#' coefficients and give the others weight zero. An unnamed vector must
#' contain one weight per coefficient in design order, including the intercept.
#' @param simultaneous If \code{TRUE}, cover the chosen quantity at all
#' selected endpoints together. The default gives pointwise intervals.
#' @inheritParams joint_vcov
#' @param sigma Known common error standard deviation. By default, use
#' the residual standard deviation of each window. For this default,
#' fit with \code{do_compute = "sigmas"}.
#' @param nsim Number of simulated error series for a simultaneous band.
#' The default of 49,999 gives a Monte Carlo standard deviation of about
#' 0.10 percentage points in coverage at the 95\% level. Increasing
#' \code{nsim} reduces simulation variability and increases runtime.
#' Set the random seed before the call for reproducible results.
#'
#' @details Assume independent Gaussian errors conditional on the design.
#' Positive weights are precision weights. Each window must have full rank.
#' The default scale estimate requires a correctly specified linear mean
#' and positive residual degrees of freedom in each window.
#'
#' A pointwise interval uses a Student quantile or a normal quantile for
#' known \code{sigma}. A simultaneous band uses the maximum absolute
#' standardized error over the selected endpoints. Each simulated series
#' uses the same errors in overlapping windows. With estimated scales,
#' each simulated fit also supplies its own residual standard deviation.
#' The critical value is order statistic
#' \code{ceiling((nsim + 1) * level)} of the simulated maxima.
#' This gives at least the requested coverage over repeated data and
#' calibration draws under the model, up to numerical error.
#' A single endpoint always uses the pointwise quantile.
#'
#' Select the contrast and endpoints before inspecting the responses.
#' Each call covers one contrast. Separate calls do not provide simultaneous
#' coverage across contrasts. See the Comparisons vignette for an example.
#'
#' @return A matrix with columns \code{lower} and \code{upper} and one row
#' per selected endpoint, named with its ID. The \code{critical} attribute
#' gives the multiplier for each row.
#' @examples
#' fit <- roll_regres(formula = mpg ~ wt + hp, data = mtcars, width = 16L,
#'                    do_compute = "sigmas")
#' confint(object = fit, parm = "wt")
#' set.seed(seed = 42)
#' confint(object = fit, contrast = c(wt = 1, hp = 10),
#'         simultaneous = TRUE)
#' @importFrom stats confint
#' @export
confint.roll_regres <- function(object, parm, level = 0.95, ..., contrast = NULL,
                                simultaneous = FALSE, windows = NULL,
                                sigma = NULL, nsim = 49999L) {
  if (...length()) stop("Unused arguments in confint().")
  checkmate::assert_number(x = level, finite = TRUE)
  if (level <= 0 || level >= 1) stop("Supply a level strictly between 0 and 1.")
  checkmate::assert_flag(x = simultaneous)
  design <- .joint_design(object = object, windows = windows)
  if (missing(parm) == is.null(contrast))
    stop("Supply either one coefficient in parm or one contrast.")
  a <- .contrast_weights(x = design$x, parm = parm, contrast = contrast)
  estimates <- drop(x = object$coefs[design$ends, , drop = FALSE] %*% a)
  estimated <- is.null(sigma)
  if (estimated) {
    if (is.null(object$sigmas))
      stop('Fit with do_compute = "sigmas" or supply a known sigma.')
    sigma <- object$sigmas[design$ends]
    if (any(!is.finite(x = sigma) | sigma <= 0))
      stop("Each selected fit needs a positive, finite residual standard deviation.")
  } else {
    checkmate::assert_number(x = sigma, lower = 0, finite = TRUE)
    if (sigma == 0) stop("Supply a positive sigma.")
  }

  m <- length(x = design$ends)
  simulate <- simultaneous && m > 1L
  if (simulate) {
    assert_int(x = nsim, lower = 1L)
    k <- ceiling(x = (nsim + 1) * level)
    if (k > nsim) stop("Increase nsim for this confidence level.")
    maxima <- numeric(length = nsim)
  }

  se <- df <- numeric(length = m)
  # Bound the size of the simulated error matrix. Use the same column
  # of errors in all windows, including windows that share only one row.
  remaining <- if (simulate) nsim else 0L
  n <- nrow(x = design$x)
  repeat {
    if (simulate) {
      size <- min(remaining, max(1L, 1e6 %/% n))
      z <- matrix(data = stats::rnorm(n = n * size), nrow = n)
      worst <- numeric(length = size)
    }
    for (i in seq_len(length.out = m)) {
      rows <- design$starts[i]:design$ends[i]
      rows <- rows[design$positive[rows]]
      fit <- qr(x = design$x[rows, , drop = FALSE])
      p <- length(x = a)
      if (fit$rank != p) stop("The selected design is numerically singular.")
      # a' beta has standard deviation sigma * ||R^{-T} a||.
      u <- backsolve(r = fit$qr, x = a[fit$pivot], k = p, transpose = TRUE)
      scale <- max(abs(x = u))
      se[i] <- scale * sqrt(x = sum((u / scale)^2))
      if (!is.finite(x = se[i]) || se[i] <= 0)
        stop("Cannot compute the standard error. Rescale the contrast or design.")
      df[i] <- length(x = rows) - p
      if (simulate) {
        qty <- qr.qty(qr = fit, y = z[rows, , drop = FALSE])
        score <- abs(x = drop(x = crossprod(x = u / se[i],
                                            y = qty[1:p, , drop = FALSE])))
        if (estimated) {
          residual <- qty[(p + 1L):length(x = rows), , drop = FALSE]
          score <- score / sqrt(x = colSums(x = residual^2) / df[i])
        }
        worst <- pmax(worst, score)
      }
    }
    if (!simulate) break
    maxima[nsim - remaining + seq_len(length.out = size)] <- worst
    remaining <- remaining - size
    if (!remaining) break
  }
  critical <- if (simulate) {
    rep.int(x = sort.int(x = maxima, partial = k)[k], times = m)
  } else if (estimated) {
    stats::qt(p = (1 - level) / 2, df = df, lower.tail = FALSE)
  } else rep.int(x = stats::qnorm(p = (1 - level) / 2, lower.tail = FALSE), times = m)
  half <- critical * se * sigma
  out <- cbind(lower = estimates - half, upper = estimates + half)
  rownames(out) <- design$windows
  attr(out, "critical") <- critical
  out
}

.contrast_weights <- function(x, parm, contrast) {
  p <- ncol(x = x)
  a <- numeric(length = p)
  columns <- function(requested) {
    labels <- colnames(x = x)
    idx <- match(x = requested, table = labels)
    if (anyNA(x = requested) || any(!nzchar(x = requested)) || anyNA(x = idx))
      stop("Unknown coefficient name.")
    if (anyDuplicated(x = idx)) stop("Supply distinct coefficient names.")
    if (any(requested %in% labels[duplicated(x = labels)]))
      stop("Ambiguous coefficient name. Use a column number or an unnamed contrast.")
    idx
  }
  if (is.null(contrast)) {
    if (is.character(x = parm)) {
      checkmate::assert_string(x = parm)
      parm <- columns(requested = parm)
    }
    assert_int(x = parm, lower = 1L, upper = p)
    a[parm] <- 1
  } else {
    checkmate::assert_numeric(x = contrast, finite = TRUE, any.missing = FALSE)
    if (!is.null(dim(x = contrast)) || !any(contrast != 0))
      stop("Supply one nonzero contrast vector.")
    if (is.null(names(x = contrast))) {
      if (length(x = contrast) != p) stop("Supply one weight per coefficient.")
      a <- contrast
    } else {
      a[columns(requested = names(x = contrast))] <- contrast
    }
  }
  a
}
