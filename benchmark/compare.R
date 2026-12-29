# From a full checkout, run Rscript --vanilla benchmark/compare.R
# Default: 48 cases against the revision before offset optimization.
# Expanding offset fits on that revision can take several minutes each.
# Set ROLLREGRES_BASE to compare with another local Git revision.
# For timestamps, run ROLLREGRES_BASE=origin/master Rscript --vanilla benchmark/compare.R --trend
# Add --small to test 1 through 8, 12 and 16 columns. Requires Git, R's
# package build tools, the package dependencies and microbenchmark.
# Add --drotg to compare HEAD with the BLAS version of #26.
# Both builds use the active compiler flags. Only committed changes are timed.
flags <- commandArgs(trailingOnly = TRUE)
stopifnot(all(flags %in% c("--small", "--drotg", "--trend")),
          !("--trend" %in% flags && "--small" %in% flags))
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           MKL_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1, BLIS_NUM_THREADS = 1)
base <- Sys.getenv(x = "ROLLREGRES_BASE",
                   unset = "c546ece0895fa3336c9480ce90be3a0a430f4502") # PR #17
if ("--drotg" %in% flags)
  base <- "547da3057cb095f389b374f61b84f704e5d11b61" # PR #26 with BLAS DROTG
head_sha <- system2(command = "git", args = c("rev-parse", "HEAD"), stdout = TRUE)
bin <- R.home(component = "bin")

install_revision <- function(sha) {
  cat("Building", sha, "\n")
  archive <- tempfile(fileext = ".tar")
  source_dir <- tempfile(pattern = "rollRegres-")
  lib <- tempfile(pattern = "library-")
  dir.create(path = source_dir)
  dir.create(path = lib)
  status <- system2(command = "git", args = c("archive", "--format=tar",
                    "-o", shQuote(string = archive), shQuote(string = sha)))
  if (status != 0L) stop("Cannot archive ", sha, ". Use a full checkout.")
  utils::untar(tarfile = archive, exdir = source_dir)
  status <- system2(command = file.path(bin, "R"),
                    args = c("CMD", "INSTALL", "--preclean", "-l",
                             shQuote(string = lib), shQuote(string = source_dir)))
  if (status != 0L) stop("Installation failed for ", sha)
  lib
}

measure_revision <- function(lib, case_flags) {
  result <- tempfile(fileext = ".rds")
  status <- system2(command = file.path(bin, "Rscript"),
                    args = c("--vanilla", "benchmark/rolling.R", "--compare",
                             shQuote(string = lib), shQuote(string = result),
                             flags, case_flags))
  if (status != 0L) stop("Benchmark failed in ", lib)
  readRDS(file = result)
}

original <- install_revision(sha = base)
candidate <- install_revision(sha = head_sha)
if ("--trend" %in% flags)
  cat("Minute timestamps. Errors use local-minute references and scale large coefficient and covariance entries by their magnitude.\n")
cat("After the initial window, 5,000 rows enter each fit.\n")
cat("5,000 rows leave rolling windows. None leave expanding windows.\n")
cat("Median milliseconds per fit. Speedup > 1 favors the candidate.\n")
cat("Calls over 5 seconds are timed once. The n columns give call counts.\n")
cases <- list(character(), "--weighted", "--expanding", c("--expanding", "--weighted"))
for (case_flags in c(cases, lapply(X = cases, FUN = c, "--offset"))) {
  cat("Running", case_flags, "\n")
  before <- measure_revision(lib = original, case_flags = case_flags)
  after <- measure_revision(lib = candidate, case_flags = case_flags)
  keys <- c("columns", "width", "output", "downdates", "weighted", "offset")
  stopifnot(identical(x = before[keys], y = after[keys]))
  print(x = data.frame(before[keys], base_n = before$calls, candidate_n = after$calls,
                       base_ms = before$median_ms,
                       candidate_ms = after$median_ms,
                       speedup = before$median_ms / after$median_ms,
                       base_error = before$max_error, candidate_error = after$max_error),
        digits = 4, row.names = FALSE)
}
print(x = sessionInfo())
