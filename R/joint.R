#' Joint coefficient covariance across windows
#'
#' Compute covariance blocks for all coefficients in selected full-rank
#' windows of a \code{\link{roll_regres}} fit.
#'
#' @param object For \code{joint_vcov()}, a fit from \code{\link{roll_regres}}
#' or \code{\link{roll_regres.fit}}. For \code{joint_block()}, the result of
#' \code{joint_vcov()}.
#' @param sigma Common error standard deviation. Supply 1 for unscaled blocks.
#' @param windows Optional increasing vector of endpoint IDs. Use group IDs
#' for grouped fits and row numbers otherwise. The default includes all
#' full-rank fits and warns if it omits rank-deficient fits.
#' @param i,j Endpoint IDs for the rows and columns of a block.
#'
#' @details Assume independent errors conditional on the design. With
#' precision weights, the variance of observation \eqn{k} is
#' \eqn{\sigma^2/w_k} for positive weights. Zero-weight rows contribute
#' no information. Use the same scale for all windows. In contrast,
#' \code{\link[stats]{vcov}} uses each window's residual variance.
#'
#' Disjoint windows have zero covariance. For expanding windows, the block
#' equals the covariance of the later fit. The joint matrix can be singular
#' even if every fit has full rank. Rounding can cause small negative
#' eigenvalues. Subtraction of nearly equal blocks can lose precision.
#'
#' @return \code{joint_vcov()} returns a list with endpoint IDs
#' \code{windows}, a list of arrays \code{blocks}, the first stored index
#' \code{first} per endpoint, and the flag \code{rolling}. For rolling fits,
#' slice \code{k} of array \code{s} is the covariance of the coefficients at
#' index \code{first[s] + k - 1} with those at index \code{s}. Expanding
#' fits store just the diagonal blocks. Use \code{windows} to limit memory.
#' Each stored block uses eight bytes per coefficient pair, plus overhead.
#'
#' \code{joint_block()} returns a square matrix with one row and column
#' per coefficient. It handles transposition and omitted zero blocks.
#' @examples
#' fit <- roll_regres(formula = mpg ~ wt, data = mtcars, width = 8L)
#' v <- joint_vcov(object = fit, sigma = 1)
#' joint_block(object = v, i = 8, j = 10)
#' @export
joint_vcov <- function(object, sigma, windows = NULL) {
  meta <- attr(x = object, which = "windows", exact = TRUE)
  info <- attr(x = object, which = "prediction", exact = TRUE)
  if (!inherits(x = object, what = "roll_regres") || is.null(meta))
    stop("Supply a roll_regres fit with window information. Refit older models.")
  checkmate::assert_number(x = sigma, finite = TRUE, lower = 0)
  p <- ncol(x = info$x)
  if (!p) stop("The model has no coefficients.")
  full <- rowSums(x = is.na(x = object$coefs[info$ends, , drop = FALSE])) == 0L
  if (is.null(windows)) {
    if (any(!full)) warning("Omitting rank-deficient windows.")
    windows <- info$ids[full]
    if (!length(x = windows)) stop("No full-rank windows.")
  } else {
    checkmate::assert_integerish(x = windows, sorted = TRUE, unique = TRUE,
                                 min.len = 1L, any.missing = FALSE)
    if (!all(windows %in% info$ids[full]))
      stop("Select only fitted, full-rank endpoint IDs.")
  }
  ends <- info$ends[match(x = windows, table = info$ids)]
  if (meta$rolling) {
    starts <- findInterval(x = as.double(x = windows) - meta$width,
                           vec = meta$groups) + 1L
    first <- findInterval(x = starts - 1L, vec = ends) + 1L
  } else {
    starts <- rep.int(x = 1L, times = length(x = ends))
    first <- seq_along(along.with = ends)
  }
  x <- info$x
  if (!is.null(meta$weights)) x <- x * sqrt(x = meta$weights)
  blocks <- joint_cpp(x = x, starts = starts, ends = ends, rolling = meta$rolling,
                      sigma = sigma)
  structure(.Data = list(windows = windows, blocks = blocks, first = first,
                         rolling = meta$rolling, coefficients = colnames(x = x)),
            class = "roll_joint")
}

#' @rdname joint_vcov
#' @export
joint_block <- function(object, i, j) {
  if (!inherits(x = object, what = "roll_joint"))
    stop("Supply the result of joint_vcov().")
  assert_int(x = i)
  assert_int(x = j)
  idx <- match(x = c(i, j), table = object$windows)
  if (anyNA(x = idx)) stop("Select endpoint IDs in the joint covariance.")
  s <- max(idx)
  k <- if (object$rolling) min(idx) - object$first[s] + 1L else 1L
  a <- object$blocks[[s]]
  p <- dim(x = a)[1L]
  out <- matrix(data = if (k > 0) a[, , k] else 0, nrow = p, ncol = p,
                dimnames = if (!is.null(object$coefficients))
                  list(object$coefficients, object$coefficients))
  if (i > j) t(x = out) else out
}
