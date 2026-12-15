# The workflow prepends install_revision() from benchmark/compare.R.
paths <- if (nzchar(x = Sys.getenv(x = "ROT_LIB"))) {
  file.path(Sys.getenv(x = "ROT_LIB"), c(".", "direct"))
} else {
  c(install_revision(sha = "547da3057cb095f389b374f61b84f704e5d11b61"),
    install_revision(sha = "8f0ee764471a73ab3d8d20ffa2c25b8ecdc8c3ed"))
}
setup <- function(path) {
  library(package = rollRegres, lib.loc = path)
  force(microbenchmark::get_nanotime())
  set.seed(seed = 471)
  x <- matrix(data = rnorm(n = 5256L * 100L), nrow = 5256L)
  x[, 1L] <- 1
  colnames(x) <- paste0("x", seq_len(length.out = ncol(x = x)))
  assign(x = "x", value = x, envir = .GlobalEnv)
  assign(x = "y", value = rnorm(n = 5256L), envir = .GlobalEnv)
  find.package(package = "rollRegres")
}
timing <- function(p, downdates, weighted, full) {
  weights <- if (weighted) rep(x = c(0.25, 0.5, 1, 2, 4), length.out = 5256L)
  outputs <- if (full) c("sigmas", "r.squareds", "1_step_forecasts", "vcov", "rank", "df.residual") else character()
  design <- x[, seq_len(length.out = p), drop = FALSE]
  run <- function() roll_regres.fit(x = design, y = y, width = 256L, weights = weights,
                                    do_downdates = downdates, do_compute = outputs)
  invisible(run())
  start <- microbenchmark::get_nanotime()
  for (i in seq_len(length.out = 14L)) run()
  (microbenchmark::get_nanotime() - start) / 14e6
}
measure <- function() {
  workers <- parallel::makePSOCKcluster(names = 2L)
  on.exit(expr = parallel::stopCluster(cl = workers))
  for (j in 1:2)
    print(x = parallel::clusterCall(cl = workers[j], fun = setup, path = paths[j]))
  set.seed(seed = 137)
  for (p in c(4L, 7L, 2L, 6L)) for (downdates in c(TRUE,FALSE))
    for (weighted in c(FALSE,TRUE)) for (full in c(FALSE,TRUE)) {
      if (p != 4L && (weighted || full)) next
      times <- matrix(data = NA_real_, nrow = 24L, ncol = 2L)
      for (i in 1:24)
        for (j in if (i %% 2L) 1:2 else 2:1)
          times[i, j] <- parallel::clusterCall(cl = workers[j], fun = timing, p = p,
            downdates = downdates, weighted = weighted, full = full)[[1L]]
      ratios <- times[, 1L] / times[, 2L]
      cat("paired", p, downdates, weighted, full,
          median(x = times[, 1L]), median(x = times[, 2L]),
          quantile(x = ratios, probs = c(0.25,0.5,0.75)), sum(ratios > 1), "\n")
    }
}
measure()
