#' @title Fitting Rolling and Expanding Linear Models
#' @description Fit a linear model like \code{\link[stats]{lm}} over a rolling
#' or expanding window. See Details for differences from \code{lm}.
#'
#' @param formula a model formula as in \code{\link[stats]{lm}}.
#' @param data an optional data frame containing the model variables.
#' @param contrasts an optional list for the \code{contrasts.arg} argument of
#' \code{\link[stats]{model.matrix}}.
#' @param width integer window width in rows, or in group units with \code{grp}.
#' For expanding fits, this sets the initial window width.
#' @param do_compute character vector of optional outputs. See Details in
#' \code{\link{roll_regres}}.
#' @param grp an optional integer vector with one group ID per input row.
#' Order the rows by group ID, from smallest to largest, and repeat the ID
#' for each row in the group. For example, \code{c(1L, 1L, 3L)} groups the
#' first two rows together and places the third row in group 3.
#' Rows with the same ID enter and leave the window together.
#' @param do_downdates logical. Use \code{TRUE} for a rolling window or
#' \code{FALSE} to expand the window from the start of the data.
#' @param min_obs minimum number of rows in a rolling window. The default
#' is twice the number of design matrix columns.
#' @param offset an optional numeric vector with one fixed offset per row.
#' The formula interface adds this vector to any offsets in the formula.
#' @param weights an optional numeric vector with one finite, nonnegative
#' weight per observation. The formula interface evaluates it in \code{data},
#' as in \code{\link[stats]{lm}}.
#'
#' @details
#' \code{do_compute} can include any of the following values.
#' \describe{
#'   \item{\code{"sigmas"}}{Residual standard deviations.}
#'   \item{\code{"r.squareds"}}{\eqn{R^2} values.}
#'   \item{\code{"1_step_forecasts"}}{Out-of-sample forecasts for the next period.}
#'   \item{\code{"rank"}}{Rank of the fitted design in each window.}
#'   \item{\code{"df.residual"}}{Number of positive-weight rows minus the fitted rank.}
#'   \item{\code{"vcov"}}{Coefficient covariance matrices.}
#' }
#'
#' The formula interface builds the design matrix once. All windows use the
#' same factor contrasts and formula transformations. Missing model values
#' cause an error.
#'
#' Each coefficient row corresponds to the window ending at that row or
#' group. All rows in a group share the same fit. A forecast uses the
#' preceding observed row's or group's fit, including across gaps in group
#' IDs. Rows without a fit have missing coefficients.
#' If no rolling window meets \code{min_obs}, the fitter warns and returns
#' \code{NULL}.
#'
#' Zero-weight rows keep their window positions and count toward \code{min_obs}.
#' If all weights in a window are zero, forecasts from that window are missing
#' for models with coefficients.
#'
#' Forecasts omit aliased coefficients and can
#' return a value for a new row whose prediction is not estimable.
#'
#' See \code{vignette("Comparisons", package = "rollRegres")} for further
#' examples.
#'
#' @return
#' An object of class \code{roll_regres}. This is a list with a coefficient
#' matrix in \code{coefs} and fields for the optional outputs.
#' \code{coef()} returns the coefficient matrix.
#' When \code{do_compute} includes \code{"vcov"}, \code{vcov()} returns the
#' \code{vcov} field, an array with dimensions \code{p * p * n}.
#' Here, \code{p} is the number of coefficients and \code{n} is the number of
#' input rows. Slice \code{[, , i]} corresponds to coefficient row \code{i}.
#' With \code{se = TRUE}, \code{vcov()} returns an \code{n * p} matrix of
#' standard errors with the same dimnames as the coefficient matrix.
#' \code{vcov()} requires a fit computed with \code{do_compute = "vcov"}.
#' Covariance entries are \code{NA} for rows without a fit or for aliased
#' coefficients. With zero residual degrees of freedom, the covariance of
#' estimable coefficients is undefined (\code{NaN}).
#'
#' @seealso \code{\link{roll_regres.fit}} for method that avoids the call to
#' e.g., \code{\link[stats]{model.frame}}.
#'
#' @importFrom stats terms model.matrix model.response
#'
#' @examples
#' # simulate data
#' set.seed(29132867)
#' n <- 50
#' p <- 2
#' X <- cbind(1, matrix(rnorm(p * n), ncol = p))
#' y <- drop(X %*% c(1, -1, 1)) + rnorm(n)
#' df <- data.frame(y, X[, -1])
#'
#' # compute coefficients
#' out <- roll_regres(formula = y ~ X1 + X2, data = df, width = 45L)
#' tail(x = coef(object = out))
#'
#' # compute more output
#' out <- roll_regres(
#'  y ~ X1 + X2, df, width = 45L,
#'  do_compute = c("sigmas", "r.squareds", "1_step_forecasts"))
#' lapply(out, tail)
#'
#' # compute coefficient covariance and standard errors with weights
#' df$w <- seq_len(length.out = n)
#' out <- roll_regres(formula = y ~ X1 + X2, data = df, width = 45L,
#'                    weights = w, do_compute = "vcov")
#' vcov(object = out)[, , n]
#' tail(x = vcov(object = out, se = TRUE))
#'
#' @importFrom stats model.frame model.offset model.weights na.fail
#' @export
roll_regres <- function(
  formula, data, width, contrasts = NULL, do_compute = character(),
  grp = NULL, do_downdates = TRUE, min_obs = NULL, weights = NULL, offset = NULL){
  # get model matrix and response
  mf <- match.call(expand.dots = FALSE)
  offset_call <- mf$offset
  m <- match(x = c("formula", "data", "weights", "offset"), table = names(x = mf),
             nomatch = 0L)
  mf <- mf[c(1L, m)]
  mf$drop.unused.levels <- TRUE
  mf$na.action <- quote(na.fail)
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())
  tt <- terms(mf)
  x <- model.matrix(tt, mf, contrasts = contrasts)
  y <- model.response(mf)
  w <- model.weights(x = mf)
  offset <- model.offset(x = mf)

  # find results
  out <- .roll_regres_fit(
    x = x, y = y, width = width, do_compute = do_compute, grp = grp,
    do_downdates = do_downdates, min_obs = min_obs, weights = w, offset = offset)
  if(!is.null(out)){
    attr(out, "terms") <- attr(x, "contrasts")
    attr(out, "formula_info") <- list(terms = tt, xlevels = stats::.getXlevels(Terms = tt, m = mf),
                                     offset_call = offset_call)
  }
  out
}

#' @title Fitter Function for Rolling and Expanding Linear Models
#' @description Fit the windows described in \code{\link{roll_regres}}
#' using a supplied design matrix and response.
#'
#' @inheritParams roll_regres
#' @param x design matrix of dimension \code{n * p}.
#' @param y numeric vector of observations of length \code{n}.
#'
#' @details
#' For a design from \code{\link[stats]{model.matrix}}, the formula determines
#' whether \eqn{R^2} is centered. For a plain matrix, put a column of ones
#' first for a model with an intercept. Otherwise, \eqn{R^2} is uncentered.
#'
#' See \code{\link{roll_regres}} for window alignment and optional outputs.
#'
#' @return
#' Same as \code{\link{roll_regres}}.
#'
#' @examples
#' # simulate data
#' set.seed(9623556)
#' n <- 50
#' p <- 2
#' X <- cbind(1, matrix(rnorm(p * n), ncol = p))
#' y <- drop(X %*% c(1, -1, 1)) + rnorm(n)
#'
#' # compute coefs
#' out <- roll_regres.fit(x = X, y = y, width = 45L)
#' tail(out$coefs)
#'
#' @seealso \code{\link{roll_regres}} for method similar to \code{\link[stats]{lm}}.
#'
#' @importFrom checkmate assert_int assert_matrix assert_numeric
#' @importFrom checkmate assert_character assert_integer
#' @export
roll_regres.fit <- function(
  x, y, width, do_compute = character(), grp = NULL, do_downdates = TRUE,
  min_obs = NULL, weights = NULL, offset = NULL){
  .roll_regres_fit(x = x, y = y, width = width, do_compute = do_compute, grp = grp,
                   do_downdates = do_downdates, min_obs = min_obs, weights = weights,
                   offset = offset)
}

.roll_regres_fit <- function(x, y, width, do_compute, grp, do_downdates,
                            min_obs, weights, offset){
  #####
  # checks
  assert_matrix(x, any.missing = FALSE)
  assert_numeric(y, finite = TRUE, any.missing = FALSE, len = nrow(x))
  if(!is.null(offset)){
    assert_numeric(x = offset, finite = TRUE, any.missing = FALSE, len = nrow(x))
    if(!is.null(dim(offset))) stop("Supply a vector for offset.", call. = FALSE)
  }
  weighted <- !is.null(weights)
  if(weighted){
    if(!is.null(dim(x = weights)))
      stop("Supply 'weights' as a numeric vector.", call. = FALSE)
    assert_numeric(x = weights, lower = 0, finite = TRUE, any.missing = FALSE,
                   len = nrow(x = x))
  }
  assign <- attr(x = x, which = "assign", exact = TRUE)
  intercept <- ncol(x = x) > 0L &&
      if(is.null(assign)) all(x[, 1L] == 1) else assign[1L] == 0L
  if(!is.null(grp))
    assert_int(width, upper = nrow(x)) else
      assert_int(x = width, lower = 1L,
                 upper = nrow(x = x))
  assert_character(do_compute, any.missing = FALSE)
  if(!all(do_compute %in% c("sigmas", "r.squareds", "1_step_forecasts", "vcov", "rank", "df.residual")))
    stop(sQuote(do_compute), " contains elements which are not implemented")

  if(is.null(grp)){
    use_grp <- FALSE
    grp <- 1:nrow(x)

  } else {
    assert_integer(grp, null.ok = FALSE, sorted = TRUE, len = nrow(x))
    if(any(diff(grp) < 0))
      stop(sQuote("grp"), " is not increasing. Data needs to be sorted")
    use_grp <- TRUE

  }

  if(is.null(min_obs)){
    min_obs <- ncol(x) * 2L

  } else {
    assert_int(min_obs, na.ok = FALSE, lower = 1L)

  }

  #####
  # build up call
  do_compute_sigmas   <- "sigmas"           %in% do_compute
  do_compute_R_sqs    <- "r.squareds"       %in% do_compute
  do_1_step_forecasts <- "1_step_forecasts" %in% do_compute
  cl <- list(
    quote(.roll_regres.fit), width = quote(width), grp = quote(grp),
    use_grp = use_grp, do_downdates = do_downdates,
    do_compute_sigmas   = do_compute_sigmas,
    do_compute_R_sqs    = do_compute_R_sqs,
    do_1_step_forecasts = do_1_step_forecasts,
    do_compute_vcov     = "vcov" %in% do_compute,
    weights = quote(weights), intercept = intercept, offset = quote(offset))
  cl <- as.call(cl)

  #####
  # compute and return
  finish <- function(out) {
    .finish_fit(out = out, x = x, grp = grp, offset = offset, do_compute = do_compute,
                width = width, do_downdates = do_downdates, weights = weights)
  }
  if(!do_downdates){
    cl[c("y", "x")] <- list(quote(y), quote(x))
    return(finish(out = eval(expr = cl, envir = environment())))
  }

  # find chunks
  chunks <- .find_chunks(grp, width, min_obs)
  if(length(chunks$grp_idx_start) == 0L){
    warning("No windows with a sufficient number of observations. Returning ",
            sQuote("NULL"))
    return(NULL)
  }

  if(length(chunks$grp_idx_start) == 1L && chunks$grp_idx_start == 1L &&
     chunks$grp_idx_stop == nrow(x)){
    # pass through data from start to end
    cl[c("y", "x")] <- list(quote(y), quote(x))
    return(finish(out = eval(expr = cl, envir = environment())))
  }

  # Include the next observed group for prediction after the last fit.
  forecast_stops <- chunks$grp_idx_stop
  if(do_1_step_forecasts){
    ends <- which(x = c(diff(x = grp) != 0L, TRUE))
    groups <- match(x = forecast_stops, table = ends)
    forecast_stops <- ends[pmin(groups + 1L, length(x = ends))]
  }

  # compute for each chunk
  use_min_obs <- logical(length(chunks$grp_idx_start))
  # we may have to also set the first index to false in the following case.
  # `grp` has values 1 3 4 and width is 2. The first group should be 3 4
  # with start index to and end index 4. The first window though only has
  # length 4 - 3 + 1 = 2 but we have seen a 1 before and 4 - 1 >= the `width`
  if(length(use_min_obs) > 1L)
    use_min_obs[-1] <- TRUE
  use_min_obs[1] <- grp[chunks$has_value_start[1]] - grp[1L] >= width
  out <- mapply(function(grp_idx_start, grp_idx_stop, has_value_start,
                         use_min_obs, forecast_stop){
    # compute
    idx <- grp_idx_start:forecast_stop
    cl[c("y", "x", "grp", "min_obs", "use_min_obs")] <- list(
      quote(y[idx]), quote(x[idx, , drop = FALSE]), quote(grp[idx]),
      min_obs, use_min_obs)
    cl[c("weights", "offset")] <- list(quote(weights[idx]), quote(offset[idx]))
    cl$fit_rows <- grp_idx_stop - grp_idx_start + 1L
    o <- eval(cl, environment())

    # Keep the rows by position. A fit can have aliased coefficients.
    idx_out <- has_value_start:grp_idx_stop
    keep <- idx_out - grp_idx_start + 1L
    forecast_idx <- integer()
    if(do_1_step_forecasts){
      # The first fitted group supplies forecasts for the following group.
      forecast_idx <- idx[grp[idx] > grp[has_value_start]]
      o$one_step_forecasts <- o$one_step_forecasts[forecast_idx - grp_idx_start + 1L]
    }
    o$coefs <- o$coefs[keep, , drop = FALSE]
    if(!is.null(o$vcov))
      o$vcov <- o$vcov[, , keep, drop = FALSE]
    other <- !names(x = o) %in% c("coefs", "vcov", "one_step_forecasts")
    o[other] <- lapply(o[other], "[", keep)

    # return with the index to insert at
    list(out = o, idx = idx_out, forecast_idx = forecast_idx)
  }, grp_idx_stop = chunks$grp_idx_stop, grp_idx_start = chunks$grp_idx_start,
  has_value_start = chunks$has_value_start, use_min_obs = use_min_obs,
  forecast_stop = forecast_stops,
  SIMPLIFY = FALSE)

  # insert values
  n <- nrow(x)
  res <- lapply(out[[1]]$out, function(x){
    if(is.matrix(x)){
      return(matrix(NA_real_, n, ncol(x)))
    } else if(is.array(x)){
      return(array(data = NA_real_, dim = c(dim(x = x)[1:2], n)))
    } else if(is.vector(x) && is.integer(x)){
      return(rep(NA_integer_, n))
    } else if(is.vector(x) && is.numeric(x)){
      return(rep(NA_real_, n))
    } else if(is.null(x))
      return(NULL)

    stop("Invalid type")
  })

  scalar_outputs <- setdiff(x = names(x = res), y = c("coefs", "vcov", "one_step_forecasts"))
  for(z in out){
    if(do_1_step_forecasts)
      res$one_step_forecasts[z$forecast_idx] <- z$out$one_step_forecasts
    res$coefs[z$idx, ] <- z$out$coefs
    if(!is.null(res$vcov))
      res$vcov[, , z$idx] <- z$out$vcov

    for(i in scalar_outputs){
      if(is.null(z$out[[i]]))
        next
      res[[i]][z$idx] <- z$out[[i]]
    }
  }

  finish(out = res)
}

.roll_regres.fit <- function(
  y, x, width, do_compute_sigmas, do_compute_R_sqs, do_1_step_forecasts, grp,
  use_grp, do_downdates, do_compute_vcov, weights, intercept, offset,
  min_obs = 0L, use_min_obs = FALSE, fit_rows = nrow(x = x)){
  roll_cpp(
    Y = y, X = x, window = width, do_compute_R_sqs = do_compute_R_sqs,
    do_compute_sigmas = do_compute_sigmas,
    do_1_step_forecasts = do_1_step_forecasts, grp = grp, use_grp = use_grp,
    do_downdates = do_downdates, min_obs = min_obs, use_min_obs = use_min_obs,
    do_compute_vcov = do_compute_vcov, weights = weights, intercept = intercept,
    offset = offset, fit_rows = fit_rows)
}

.finish_fit <- function(out, x, grp, offset, do_compute, width, do_downdates, weights){
  .dimnames <- dimnames(x)
  ends <- which(!duplicated(x = grp, fromLast = TRUE) & !is.na(x = out$rank))
  if(!is.null(weights) && all(weights == 1)) weights <- NULL
  attr(out, "windows") <- list(width = width, rolling = do_downdates,
                               groups = grp, weights = weights,
                               full = out$rank[ends] == ncol(x = x))
  attr(out, "prediction") <- list(x = x, offset = offset, ends = ends, ids = grp[ends],
                                  available = ncol(x) == 0L | out$rank[ends] + out$df.residual[ends] > 0L)
  for(field in c("rank", "df.residual")){
    if(field %in% do_compute)
      names(out[[field]]) <- rownames(x)
    else
      out[[field]] <- NULL
  }
  if(!is.null(offset) && !is.null(out$one_step_forecasts))
    out$one_step_forecasts <- out$one_step_forecasts + offset
  dimnames(out$coefs) <- .dimnames
  if(!is.null(out$r.squareds))
    names(out$r.squareds) <- .dimnames[[1]]

  if(!is.null(out$sigmas))
    names(out$sigmas) <- .dimnames[[1]]

  if(!is.null(out$one_step_forecasts))
    names(out$one_step_forecasts) <- .dimnames[[1]]

  if(!is.null(out$vcov))
    dimnames(out$vcov) <- .dimnames[c(2L, 2L, 1L)]

  class(out) <- c("roll_regres", "list")
  out
}

#' @rdname roll_regres
#' @param object a fit from \code{roll_regres()} or \code{roll_regres.fit()}.
#' @param ... additional arguments. These methods ignore them.
#' @importFrom stats coef
#' @export
coef.roll_regres <- function(object, ...) {
  object$coefs
}

#' @rdname roll_regres
#' @param se logical. If \code{TRUE}, return standard errors.
#' @importFrom stats vcov
#' @export
vcov.roll_regres <- function(object, se = FALSE, ...) {
  covariance <- object$vcov
  if(is.null(covariance))
    stop('Fit the model with do_compute = "vcov" to compute covariance.', call. = FALSE)
  if(!se)
    return(covariance)

  standard_errors <- vapply(
    X = seq_len(length.out = ncol(x = object$coefs)),
    FUN = function(j) sqrt(x = covariance[j, j, ]),
    FUN.VALUE = numeric(length = nrow(x = object$coefs)))
  structure(.Data = standard_errors, dim = dim(x = object$coefs),
            dimnames = dimnames(x = object$coefs))
}
