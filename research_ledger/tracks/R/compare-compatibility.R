#!/usr/bin/env Rscript
# Compare actual coverage reports from separately executed pinned libraries.
# This is an evidence reconciliation aid, not a numerical equivalence test.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("UPSTREAM_OUT CANDIDATE_OUT NEW_COMPARISON_DIR required")
if (file.exists(args[3])) stop("Comparison directory must be fresh")
dir.create(args[3], recursive = TRUE)
out <- args[3]
writeLines("INCOMPLETE", file.path(out, "status.txt"))
read_run <- function(path, role) {
  status <- readLines(file.path(path, "status.txt"))
  if (!status %in% c("EXECUTED_SCOPED_REVIEW", "REVIEW")) stop("Incomplete run")
  id <- readLines(file.path(path, "identity.txt"))
  if (!paste("role", role) %in% id) stop("Wrong role")
  cases <- read.delim(file.path(path, "test-cases.tsv"), stringsAsFactors = FALSE)
  cover <- read.delim(file.path(path, "coverage.tsv"), stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(cover$file), all(cases$file %in% cover$file))
  list(cases = cases, cover = cover, id = id)
}
u <- read_run(args[1], "upstream")
c <- read_run(args[2], "candidate")
shared <- c$cover$file[c$cover$scope == "shared"]
if (!setequal(u$cover$file, shared)) stop("Shared inventory mismatch")
fields <- c("file", "cases", "passed", "failures", "errors", "warnings", "skipped", "status")
d <- merge(u$cover[, fields], c$cover[c$cover$file %in% shared, fields],
           by = "file", suffixes = c(".upstream", ".candidate"), all = TRUE)
counts <- c("cases", "passed", "failures", "errors", "warnings", "skipped")
d$identical_counts <- Reduce("&", lapply(counts, function(f) d[[paste0(f, ".upstream")]] == d[[paste0(f, ".candidate")]]))
write.table(d, file.path(out, "shared-files.tsv"), sep = "\t", row.names = FALSE)
# Group repeated test descriptions by their multiplicity and recorded outcomes,
# rather than treating a repeated description as a unique identifier.
cases <- function(z) {
  z <- z[z$file %in% shared, , drop = FALSE]
  vals <- c("failed", "error", "warning", "skipped", "passed")
  counts <- cbind(data.frame(cases = rep.int(1L, nrow(z))), z[, vals, drop = FALSE])
  aggregate(counts, by = list(file = z$file, test = z$test), FUN = sum)
}
a <- cases(u$cases); b <- cases(c$cases)
j <- merge(a, b, by = c("file", "test"), suffixes = c(".upstream", ".candidate"), all = TRUE)
write.table(j, file.path(out, "shared-cases.tsv"), sep = "\t", row.names = FALSE)
new <- c$cover[c$cover$scope == "candidate-new", , drop = FALSE]
write.table(new, file.path(out, "candidate-new.tsv"), sep = "\t", row.names = FALSE)
writeLines(c(u$id, "", c$id), file.path(out, "identities.txt"))
# Equal counts do not imply equal posterior targets, scientific warnings,
# or runtime behavior. Explicitly retain all nonpasses.
writeLines("REVIEW_REQUIRED", file.path(out, "status.txt"))
