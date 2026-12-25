# From a full checkout, run Rscript --vanilla benchmark/compare.R
# Add --small to test 1 through 8, 12 and 16 columns. Requires Git, R's
# package build tools, the package dependencies and microbenchmark.
# Add --drotg to compare HEAD with the BLAS version of #26.
# Add --joint to compare the original outputs with PR #28.
# Both builds use the active compiler flags. Only committed changes are timed.
flags <- commandArgs(trailingOnly = TRUE)
stopifnot(all(flags %in% c("--small", "--drotg", "--joint")))
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           MKL_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1, BLIS_NUM_THREADS = 1)
base <- "6925e3426688aa7ceb0b12e14ccdef5d4df90c0a" # PR #24
if ("--drotg" %in% flags)
  base <- "547da3057cb095f389b374f61b84f704e5d11b61" # PR #26 with BLAS DROTG
if ("--joint" %in% flags) {
  base <- "1aa52223fbbfa2f7f4eb90ad9203b7de693e089d" # PR #28
  flags <- setdiff(x = flags, y = "--joint")
}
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
                    "-o", shQuote(string = archive), sha))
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
cat("Each fit starts with 256 rows and runs 5,000 updates.\n")
cat("Rolling fits run 5,000 downdates. Expanding fits run none.\n")
cat("Median milliseconds per fit. Speedup > 1 favors the candidate.\n")
for (case_flags in list(character(), "--weighted", "--expanding",
                        c("--expanding", "--weighted"))) {
  before <- measure_revision(lib = original, case_flags = case_flags)
  after <- measure_revision(lib = candidate, case_flags = case_flags)
  keys <- c("columns", "output", "downdates", "weighted")
  stopifnot(identical(x = before[keys], y = after[keys]))
  print(x = data.frame(before[keys], base_ms = before$median_ms,
                       candidate_ms = after$median_ms,
                       speedup = before$median_ms / after$median_ms),
        digits = 4, row.names = FALSE)
}
print(x = sessionInfo())
