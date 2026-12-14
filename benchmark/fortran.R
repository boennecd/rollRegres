# From the root of a full Git checkout of PR #25, run
# Rscript --vanilla benchmark/fortran.R
# Requires Git, R's Fortran build tools and the microbenchmark package.
# Use one BLAS thread. For whole-package timings see benchmark/rolling.R.
if (!requireNamespace(package = "microbenchmark", quietly = TRUE))
  stop('Install microbenchmark with install.packages(pkgs = "microbenchmark").')

# Compile both versions together with the same flags and BLAS. Only rename
# the original entry points. Keep all generated sources and objects temporary.
build <- function() {
  base <- "6925e3426688aa7ceb0b12e14ccdef5d4df90c0a" # PR #24
  tmp <- tempfile(pattern = "rollRegres-")
  dir.create(path = tmp)
  for (routine in c("dchud", "dchdd")) {
    path <- paste0("src/", routine, ".f")
    if (!file.exists(path)) stop("Run from the rollRegres package root.")
    old <- system2(command = "git", args = c("show", paste0(base, ":", path)),
                   stdout = TRUE)
    if (!is.null(attr(x = old, which = "status")))
      stop("Cannot read PR #24. Use a full Git checkout with commit ", base)
    new <- readLines(con = path)
    if (identical(x = old, y = new)) stop(path, " is unchanged from PR #24.")
    old[1L] <- sub(pattern = routine, replacement = paste0("old", routine),
                   x = old[1L], fixed = TRUE)
    writeLines(text = c(old, new), con = file.path(tmp, basename(path = path)))
  }
  root <- setwd(dir = tmp)
  on.exit(expr = setwd(dir = root))
  writeLines(text = "PKG_LIBS = $(BLAS_LIBS) $(FLIBS)", con = "Makevars")
  # Keep the R call outside the loop. Each move adds a row, then removes one.
  writeLines(text = "
subroutine rollqr(blocked,p,width,moves,x,y,r,z,rho,info)
  implicit none
  integer blocked,p,width,moves,info,i
  double precision x(p,*),y(*),r(p,p),z(p),rho(1),c(p),s(p)
  info = 0
  do i = 1,moves
    if (blocked == 1) then
      call dchud(r,p,p,x(1,width+i),z,p,1,y(width+i),rho,c,s)
      call dchdd(r,p,p,x(1,i),z,p,1,y(i),rho,c,s,info)
    else
      call olddchud(r,p,p,x(1,width+i),z,p,1,y(width+i),rho,c,s)
      call olddchdd(r,p,p,x(1,i),z,p,1,y(i),rho,c,s,info)
    end if
    if (info /= 0) return
  end do
end subroutine rollqr", con = "rollqr.f90")
  status <- system2(command = file.path(R.home(component = "bin"), "R"),
                    args = c("CMD", "SHLIB", "rollqr.f90", "dchud.f", "dchdd.f"))
  if (status != 0L) stop("R CMD SHLIB failed. Check the Fortran toolchain.")
  dyn.load(x = paste0("rollqr", .Platform$dynlib.ext))
}

dll <- build()
width <- 256L
updates <- 5000L
n <- width + updates
set.seed(seed = 471)
x <- matrix(data = rnorm(n = n * 100L), nrow = n)
x[, 1L] <- 1
y <- rnorm(n = n)

compare <- function(p, weighted) {
  design <- x[, seq_len(length.out = p), drop = FALSE]
  weights <- if (weighted) c(0.25, 0.5, 1, 2, 4) else 1
  w <- rep(x = weights, length.out = n)
  xt <- t(x = design * sqrt(x = w))
  yt <- y * sqrt(x = w)
  first <- seq_len(length.out = width)
  qr0 <- qr(x = t(x = xt[, first, drop = FALSE]))
  qty <- qr.qty(qr = qr0, y = yt[first])
  r <- qr.R(qr = qr0)
  cols <- seq_len(length.out = p)
  z <- qty[cols]
  rho <- sqrt(x = sum(qty[-cols]^2))

  run <- function(blocked, moves) {
    ans <- .Fortran("rollqr", as.integer(x = blocked), p, width, moves,
                    xt, yt, r = r, z = z, rho = rho, info = 0L,
                    PACKAGE = dll[["name"]])
    if (ans$info != 0L) stop("Downdate failed with info = ", ans$info)
    ans[c("r", "z", "rho")]
  }

  # Check the initial QR, all weight alignments, the midpoint and the end.
  # Allow roundoff across compilers on this well-conditioned, unit-scale data.
  state_error <- fit_error <- 0
  for (k in c(0:4, updates %/% 2L, updates)) {
    rows <- first + k
    ref <- if (weighted) {
      stats::lm.wfit(x = design[rows, ], y = y[rows], w = w[rows])
    } else {
      stats::lm.fit(x = design[rows, ], y = y[rows])
    }
    stopifnot(ref$rank == p)
    old <- run(blocked = FALSE, moves = k)
    new <- run(blocked = TRUE, moves = k)
    state_error <- max(state_error, abs(x = unlist(x = new) - unlist(x = old)))
    norm <- sqrt(x = sum(w[rows] * ref$residuals^2))
    for (out in list(old, new)) {
      beta <- backsolve(r = out$r, x = out$z)
      fit_error <- max(fit_error, abs(x = beta - ref$coefficients),
                       abs(x = out$rho - norm))
    }
    error <- max(state_error, fit_error)
    if (!is.finite(x = error) || error > 1e-10)
      stop("QR mismatch at p = ", p, ", weighted = ", weighted, ", moves = ", k,
           ", state error = ", state_error, ", fit error = ", fit_error)
  }

  times <- microbenchmark::microbenchmark(
    original = run(blocked = FALSE, moves = updates),
    blocked = run(blocked = TRUE, moves = updates),
    times = 10L, control = list(order = "inorder"))
  ms <- tapply(X = times$time / 1e6, INDEX = times$expr, FUN = median)
  data.frame(columns = p, weighted = weighted, max_state_diff = state_error,
             max_fit_error = fit_error, original_ms = ms[["original"]],
             blocked_ms = ms[["blocked"]],
             speedup = ms[["original"]] / ms[["blocked"]])
}

cat("Each timed call runs", updates, "updates and", updates, "downdates.\n")
cat("Median milliseconds over 10 calls. Speedup > 1 favors blocking.\n")
results <- list()
for (p in c(4L, 7L, 8L, 9L, 16L, 20L, 100L))
  for (weighted in c(FALSE, TRUE))
    results[[length(x = results) + 1L]] <- compare(p = p, weighted = weighted)
print(x = do.call(what = rbind, args = results), digits = 4, row.names = FALSE)
print(x = sessionInfo())
