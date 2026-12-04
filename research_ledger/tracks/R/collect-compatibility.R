#!/usr/bin/env Rscript
# Development evidence collector, not an installation hook.
# Run once per authorized candidate/reference in a separate R process.
# Usage: Rscript --vanilla collect-compatibility.R SOURCE LIB OUT ROLE SHA
# For upstream use the candidate's matrix by setting R10_MATRIX to its TSV path.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) stop("SOURCE LIB OUT ROLE SHA required")
src <- normalizePath(args[1], mustWork = TRUE)
lib <- normalizePath(args[2], mustWork = TRUE)
out <- file.path(normalizePath(dirname(args[3]), mustWork = TRUE), basename(args[3]))
role <- match.arg(args[4], c("upstream", "candidate"))
pin <- args[5]
if (!grepl("^[0-9a-f]{40}$", pin)) stop("Exact source SHA required")
if (file.exists(out)) stop("Output must not already exist")
if (startsWith(paste0(out, "/"), paste0(src, "/"))) stop("Output must be outside source")
dir.create(out, recursive = TRUE)
if (!dir.exists(out)) stop("Cannot create output directory")
writeLines("INCOMPLETE", file.path(out, "status.txt"))
run_git <- function(...) {
  ans <- system2("git", c("-C", shQuote(src), ...), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(ans, "status"))) stop(paste(ans, collapse = "\n"))
  ans
}
if (!identical(run_git("rev-parse", "HEAD"), pin)) stop("Source identity mismatch")
if (length(run_git("status", "--porcelain", "--untracked-files=all"))) stop("Dirty source")
.libPaths(c(lib, .libPaths()))
if ("INLAvaan" %in% loadedNamespaces()) stop("Use a fresh R process")
ns <- loadNamespace("INLAvaan", lib.loc = lib)
pkgpath <- normalizePath(getNamespaceInfo(ns, "path"), mustWork = TRUE)
if (!identical(pkgpath, normalizePath(file.path(lib, "INLAvaan")))) stop("Wrong installed package")
source_lock <- file.path(src, "inst", "inlavanilla.lock")
installed_lock <- file.path(pkgpath, "inlavanilla.lock")
if (!identical(readLines(source_lock), readLines(installed_lock))) stop("Engine lock mismatch")
# A matching lock is not proof of installation provenance; retain the exact
# clean R CMD INSTALL/build receipts alongside these outputs.
writeLines(c(paste("source", pin), paste("role", role), paste("installed", pkgpath),
             paste("source_lock_md5", tools::md5sum(source_lock))), file.path(out, "identity.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
matrix_path <- Sys.getenv("R10_MATRIX", file.path(src, "research_ledger", "tracks", "R", "compatibility-matrix.tsv"))
mat <- read.delim(matrix_path, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(mat$file), all(mat$scope %in% c("shared", "candidate-new")))
if (role == "upstream") mat <- mat[mat$scope == "shared", , drop = FALSE]
test_dir <- file.path(src, "tests", "testthat")
actual <- list.files(test_dir, pattern = "^test-.*\\.R$")
if (!setequal(mat$file, actual)) stop("Missing or unmapped test file: ", paste(setdiff(union(mat$file, actual), intersect(mat$file, actual)), collapse = ", "))
options(inlavaan.native_curvature = FALSE, inlavaan.native_taylor = FALSE, inlavaan.native_path = FALSE)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
# Keep normal warnings, conditions, skips and the individual test results.
# No automatic snapshot acceptance; run on the pinned source.
res <- testthat::test_dir(test_dir, package = "INLAvaan", load_package = "installed",
                          reporter = "summary", stop_on_failure = FALSE,
                          stop_on_warning = FALSE)
saveRDS(res, file.path(out, "testthat-results.rds"))
d <- as.data.frame(res)
needed <- c("file", "test", "failed", "error", "warning", "skipped", "passed")
if (!all(needed %in% names(d))) stop("Unknown testthat result schema")
d$file <- basename(d$file)
if (any(!d$file %in% mat$file)) stop("Unmapped runtime file")
write.table(d[, needed], file.path(out, "test-cases.tsv"), sep = "\t", row.names = FALSE, quote = TRUE)
for (nm in needed[-c(1L,2L)]) if (anyNA(d[[nm]])) stop("Missing count: ", nm)
summarize_file <- function(f) {
  z <- d[d$file == f, , drop = FALSE]
  c(cases = nrow(z), passed = sum(z$passed), failures = sum(z$failed),
    errors = sum(z$error), warnings = sum(z$warning), skipped = sum(z$skipped))
}
counts <- as.data.frame(t(vapply(mat$file, summarize_file, numeric(6))))
mat <- cbind(mat, counts)
mat$status <- with(mat, ifelse(failures + errors > 0, "FAIL",
                        ifelse(cases == 0 | passed == 0, "NO_PASS_EVIDENCE",
                        ifelse(skipped + warnings > 0, "REVIEW_SKIPS_WARNINGS", "TESTS_PASS"))))
write.table(mat, file.path(out, "coverage.tsv"), sep = "\t", row.names = FALSE, quote = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out, "session-final.txt"))
# Tests pass only within their own scope. Never infer complete U parity.
bad <- with(mat, any(cases == 0 | passed == 0 | failures + errors > 0))
writeLines(if (bad) "REVIEW" else "EXECUTED_SCOPED_REVIEW", file.path(out, "status.txt"))
quit(status = if (bad) 1L else 0L)
