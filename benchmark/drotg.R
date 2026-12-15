# Run from a full rollRegres checkout with the package dependencies,
# microbenchmark and the R package build tools installed.
# Rscript --vanilla benchmark/drotg.R
# Add --as-pr to keep the six-column cutoff, or --small to omit 100 columns.
# Use --revised for the updated PR including the small-residual fix.
# Add --diagnose to repeat the expanding covariance case with stage timings.
# Builds use temporary directories. The current checkout is never modified.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(all(args %in% c("--as-pr", "--small", "--revised", "--diagnose")),
          !all(c("--as-pr", "--revised") %in% args))
if (!requireNamespace(package = "microbenchmark", quietly = TRUE))
  stop("Install microbenchmark before running this script.")
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           MKL_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1, BLIS_NUM_THREADS = 1)

build <- function(sha, remove_cutoff) {
  cat("Building", sha, "\n")
  archive <- tempfile(fileext = ".tar")
  src <- tempfile(pattern = "rollRegres-")
  lib <- tempfile(pattern = "library-")
  dir.create(path = src)
  dir.create(path = lib)
  status <- system2(command = "git", args = c("archive", "--format=tar",
                    "-o", shQuote(string = archive), sha))
  if (status != 0L)
    stop("Missing benchmark revision. Run git fetch origin try-inline-givens in a full checkout.")
  utils::untar(tarfile = archive, exdir = src)
  if (remove_cutoff) {
    # Change only the width selection. Keep the numerical guard inside givens().
    header <- file.path(src, "src", "qr_updates.h")
    lines <- readLines(con = header)
    at <- which(x = lines == "    if(p <= 6)")
    stopifnot(length(x = at) == 1L,
              lines[at + 1L] == "      givens(row[i], work[i], c[i], s[i]);",
              lines[at + 2L] == "    else",
              lines[at + 3L] == "      F77_CALL(drotg)(row + i, work + i, c + i, s + i);")
    lines[at] <- "    givens(row[i], work[i], c[i], s[i]);"
    writeLines(text = lines[-(at + 1:3)], con = header)
  }
  status <- system2(command = file.path(R.home(component = "bin"), "R"),
                    args = c("CMD", "INSTALL", "--preclean", "-l",
                             shQuote(string = lib), shQuote(string = src)))
  if (status != 0L) stop("Installation failed for ", sha)
  lib
}

# One process per installation. Only one process times a fit at a time.
setup <- function(path) {
  library(package = rollRegres, lib.loc = path)
  set.seed(seed = 471)
  n <- 5256L
  x <- matrix(data = rnorm(n = n * 100L), nrow = n)
  x[, 1L] <- 1
  colnames(x) <- paste0("x", 1:100)
  y <- rnorm(n = n)
  weights <- rep(x = c(0.25, 0.5, 1, 2, 4), length.out = n)
  assign(x = "inputs", value = list(x = x, y = y, weights = weights), envir = .GlobalEnv)
  find.package(package = "rollRegres")
}

prepare <- function(p, rolling, weighted, full) {
  x <- inputs$x[, seq_len(length.out = p), drop = FALSE]
  y <- inputs$y
  w <- if (weighted) inputs$weights
  outputs <- if (full) c("sigmas", "r.squareds", "1_step_forecasts",
                          "vcov", "rank", "df.residual") else character()
  run <- function() roll_regres.fit(x = x, y = y, width = 256L, weights = w,
                                    do_downdates = rolling, do_compute = outputs)
  fit <- run()
  for (end in c(256L, 257L, 2756L, 5256L)) {
    rows <- if (rolling) (end - 255L):end else seq_len(length.out = end)
    ref <- if (weighted) {
      stats::lm.wfit(x = x[rows, ], y = y[rows], w = w[rows])
    } else {
      stats::lm.fit(x = x[rows, ], y = y[rows])
    }
    stopifnot(ref$rank == p, max(abs(x = fit$coefs[end, ] - ref$coefficients)) < 1e-10)
    if (full) {
      ww <- if (weighted) w[rows] else rep(x = 1, times = length(x = rows))
      rss <- sum(ww * ref$residuals^2)
      variance <- rss / ref$df.residual
      covariance <- chol2inv(x = ref$qr$qr, size = p) * variance
      centered <- y[rows] - weighted.mean(x = y[rows], w = ww)
      stopifnot(fit$rank[end] == p, fit$df.residual[end] == ref$df.residual,
                abs(x = fit$sigmas[end] - sqrt(x = variance)) < 1e-10,
                abs(x = fit$r.squareds[end] - (1 - rss / sum(ww * centered^2))) < 1e-10,
                max(abs(x = fit$vcov[, , end] - covariance)) < 1e-10)
      if (end < length(x = y))
        stopifnot(abs(x = fit$one_step_forecasts[end + 1L] -
                        sum(x[end + 1L, ] * ref$coefficients)) < 1e-10)
    }
  }
  rm(fit, ref)
  assign(x = "run_fit", value = run, envir = .GlobalEnv)
  invisible(NULL)
}

time_batch <- function(batch) {
  if (batch == 1L) gc()
  start <- microbenchmark::get_nanotime()
  for (i in seq_len(length.out = batch)) run_fit()
  (microbenchmark::get_nanotime() - start) / (1e6 * batch)
}

compare <- function() {
  keep_cutoff <- "--as-pr" %in% args
  revised <- "--revised" %in% args
  candidate <- if (revised) "662a35ef0a6cce6d861a8b2424adc331fe01babf" else
    "9428ce1923cbac6505cfcc0a692abbf0f16b9d89"
  paths <- c(build(sha = "547da3057cb095f389b374f61b84f704e5d11b61", remove_cutoff = FALSE),
             build(sha = candidate, remove_cutoff = !keep_cutoff && !revised))
  measure_grid(paths = paths, keep_cutoff = keep_cutoff)
  if ("--diagnose" %in% args)
    for (reverse in c(FALSE, TRUE)) diagnose(paths = paths, reverse = reverse)
}

measure_grid <- function(paths, keep_cutoff) {
  workers <- parallel::makePSOCKcluster(names = 2L, rscript_args = "--vanilla")
  on.exit(expr = parallel::stopCluster(cl = workers))
  for (j in 1:2)
    print(x = parallel::clusterCall(cl = workers[j], fun = setup, path = paths[j]))
  cat("Baseline uses BLAS. Candidate uses guarded inline rotations",
      if (keep_cutoff) "through six columns.\n" else "at all widths.\n")
  cat("5,000 updates with 5,000 rolling or zero expanding downdates.\n")
  cat("Paired BLAS/candidate speedups above 1 favor the candidate.\n")
  cat("p window weights output pairs BLAS_ms candidate_ms p25 median p75 wins\n")
  sizes <- c(4L, 6L, 7L, 8L, 12L, 20L, if (!("--small" %in% args)) 100L)
  for (p in sizes) for (rolling in c(TRUE, FALSE)) for (weighted in c(FALSE, TRUE))
    for (full in c(FALSE, TRUE)) {
      for (j in 1:2)
        parallel::clusterCall(cl = workers[j], fun = prepare, p = p,
                              rolling = rolling, weighted = weighted, full = full)
      pairs <- if (p == 100L) 6L else 12L
      batch <- if (p == 100L) 1L else if (p >= 12L) 3L else 8L
      times <- matrix(data = NA_real_, nrow = pairs, ncol = 2L)
      for (i in seq_len(length.out = pairs))
        for (j in if (i %% 2L) 1:2 else 2:1)
          times[i, j] <- parallel::clusterCall(cl = workers[j], fun = time_batch,
                                             batch = batch)[[1L]]
      ratios <- times[, 1L] / times[, 2L]
      cat(p, if (rolling) "rolling" else "expanding", weighted,
          if (full) "all" else "coefficients", pairs,
          round(x = c(median(x = times[, 1L]), median(x = times[, 2L]),
                      quantile(x = ratios, probs = c(0.25, 0.5, 0.75))), digits = 4L),
          sum(ratios > 1), "\n")
    }
}

# Measure native computation and R output assembly separately for the 100-column case.
stages <- function(weighted, profile = FALSE) {
  x <- inputs$x
  y <- inputs$y
  w <- if (weighted) inputs$weights
  grp <- seq_len(length.out = nrow(x = x))
  outputs <- c("sigmas", "r.squareds", "1_step_forecasts", "rank", "df.residual")
  gc()
  t0 <- microbenchmark::get_nanotime()
  plain <- roll_regres.fit(x = x, y = y, width = 256L, weights = w, do_downdates = FALSE,
                           do_compute = outputs)
  t1 <- microbenchmark::get_nanotime()
  gc()
  if (profile && capabilities(what = "profmem")) {
    log <- tempfile()
    Rprofmem(filename = log, threshold = 4e8)
    on.exit(expr = Rprofmem(filename = NULL))
  }
  t2 <- microbenchmark::get_nanotime()
  raw <- rollRegres:::.roll_regres.fit(
    y = y, x = x, width = 256L, grp = grp, use_grp = FALSE, do_downdates = FALSE,
    do_compute_sigmas = TRUE, do_compute_R_sqs = TRUE, do_1_step_forecasts = TRUE,
    do_compute_vcov = TRUE, weights = w, intercept = TRUE, offset = NULL)
  t3 <- microbenchmark::get_nanotime()
  full <- rollRegres:::.finish_fit(out = raw, x = x, grp = grp, offset = NULL,
                                   do_compute = c(outputs, "vcov"))
  t4 <- microbenchmark::get_nanotime()
  if (profile && capabilities(what = "profmem")) {
    Rprofmem(filename = NULL)
    on.exit(expr = NULL)
    return(grep(pattern = "^[0-9]+ ", x = readLines(con = log), value = TRUE))
  }
  stopifnot(identical(x = plain$coefs, y = full$coefs))
  c(no_vcov = t1 - t0, native_with_vcov = t3 - t2,
    finish = t4 - t3, combined = t4 - t2) / 1e6
}

diagnose <- function(paths, reverse) {
  workers <- parallel::makePSOCKcluster(names = 2L, rscript_args = "--vanilla")
  on.exit(expr = parallel::stopCluster(cl = workers))
  if (reverse) workers <- workers[2:1]
  for (j in 1:2) {
    parallel::clusterCall(cl = workers[j], fun = setup, path = paths[j])
    print(x = parallel::clusterCall(cl = workers[j], fun = stages,
                                    weighted = FALSE, profile = TRUE))
  }
  for (weighted in c(FALSE, TRUE)) {
    times <- array(data = NA_real_, dim = c(6L, 4L, 2L))
    for (i in 1:6) {
      for (j in if ((i + reverse) %% 2L) 1:2 else 2:1)
        times[i, , j] <- parallel::clusterCall(cl = workers[j], fun = stages,
                                               weighted = weighted)[[1L]]
    }
    for (k in 1:4) {
      ratios <- times[, k, 1L] / times[, k, 2L]
      cat("stage", reverse, weighted, c("no_vcov", "native", "finish", "combined")[k],
          median(x = times[, k, 1L]), median(x = times[, k, 2L]),
          quantile(x = ratios, probs = c(0.25, 0.5, 0.75)), sum(ratios > 1), "\n")
    }
  }
}

compare()
print(x = sessionInfo())
