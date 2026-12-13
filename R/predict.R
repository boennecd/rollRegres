#' Predict with rolling and expanding linear models
#'
#' @param object A fit from \code{\link{roll_regres}} or \code{\link{roll_regres.fit}}.
#' @param newdata For a formula fit, a data frame of predictors. For a matrix fit,
#' supply a numeric design matrix with the original columns in the original order.
#' Omit this argument to use the original design and offsets.
#' @param window An optional vector with one endpoint ID per prediction row.
#' Use group IDs for grouped fits and input row numbers for ungrouped fits.
#' Missing IDs and IDs without a fitted window give missing predictions.
#' @param offset Optional values for the separate fitting argument \code{offset}
#' on new rows. Formula offsets still apply. By default, formula fits evaluate
#' the original offset expression in \code{newdata}. For a matrix fit with an
#' offset, supply the offsets for the new rows.
#' @param ... Additional arguments for the generic.
#' @return A numeric matrix with one row per prediction row and one column per
#' fitted endpoint. With \code{window}, the result is a numeric vector.
#' @details Prediction uses the original contrasts and formula transformations.
#' Each fit omits aliased coefficients. It can give a value for a row whose
#' prediction is not estimable. A window with all weights zero gives missing
#' predictions for models with coefficients.
#' @examples
#' fit <- roll_regres(formula = mpg ~ wt, data = mtcars, width = 8L)
#' # Show the dimensions for all original rows and all fitted windows.
#' dim(x = predict(object = fit))
#' # Show the first three windows for two new rows.
#' predict(object = fit, newdata = mtcars[1:2, ])[, 1:3]
#' # Select one window for each of the two rows.
#' predict(object = fit, newdata = mtcars[1:2, ], window = c(8L, 10L))
#' @importFrom stats predict
#' @export
predict.roll_regres <- function(object, newdata, window = NULL, offset = NULL, ...){
  state <- attr(x = object, which = "prediction", exact = TRUE)
  if(is.null(state))
    stop("Refit the model to store its prediction data.", call. = FALSE)
  info <- attr(x = object, which = "formula_info", exact = TRUE)
  if(missing(newdata) || is.null(newdata)){
    if(!is.null(offset)) stop("Supply newdata to change the offset.", call. = FALSE)
    x <- state$x
    offset <- state$offset
  } else {
    formula_offset <- NULL
    if(is.null(info)){
      x <- newdata
      if(!is.matrix(x) || !is.numeric(x) || ncol(x) != ncol(state$x) ||
         (!is.null(colnames(x)) && !is.null(colnames(state$x)) &&
          !identical(colnames(x), colnames(state$x))))
        stop("Supply a design matrix with the original columns in order.", call. = FALSE)
      if(!is.null(state$offset) && is.null(offset))
        stop("Supply an offset for each new row.", call. = FALSE)
    } else {
      tt <- stats::delete.response(termobj = info$terms)
      mf <- model.frame(formula = tt, data = newdata, xlev = info$xlevels,
                        na.action = stats::na.pass)
      classes <- attr(x = tt, which = "dataClasses")
      if(!is.null(classes)) stats::.checkMFClasses(cl = classes, m = mf)
      x <- model.matrix(object = tt, data = mf, contrasts.arg = attr(state$x, "contrasts"))
      formula_offset <- model.offset(x = mf)
      if(is.null(offset) && !is.null(info$offset_call))
        offset <- eval(expr = info$offset_call, envir = newdata, enclos = environment(tt))
    }
    if(!is.null(offset) && (!is.numeric(offset) || !is.null(dim(offset)) ||
                            length(offset) != nrow(x)))
      stop("Supply one numeric offset per prediction row.", call. = FALSE)
    if(!is.null(formula_offset))
      offset <- if(is.null(offset)) formula_offset else offset + formula_offset
  }

  beta <- object$coefs[state$ends, , drop = FALSE]
  if(is.null(window)){
    if(anyNA(beta) && any(!is.finite(x))){
      # Exclude aliased columns even if their new predictor values are missing.
      ans <- matrix(NA_real_, nrow(x), nrow(beta))
      for(j in which(state$available)){
        keep <- !is.na(beta[j, ])
        ans[, j] <- x[, keep, drop = FALSE] %*% beta[j, keep]
      }
    } else {
      beta[is.na(beta)] <- 0
      ans <- tcrossprod(x, beta)
      ans[, !state$available] <- NA_real_
    }
    dimnames(ans) <- list(rownames(x), as.character(state$ids))
  } else {
    if(!is.atomic(window) || !is.null(dim(window)) || length(window) != nrow(x))
      stop("Supply one window ID per prediction row.", call. = FALSE)
    selected <- match(x = window, table = state$ids)
    coefficients <- beta[selected, , drop = FALSE]
    contributions <- x * coefficients
    contributions[is.na(coefficients)] <- 0
    ans <- rowSums(x = contributions)
    ans[is.na(selected) | !state$available[selected]] <- NA_real_
    names(ans) <- rownames(x)
  }
  if(is.null(offset)) ans else ans + as.numeric(offset)
}
