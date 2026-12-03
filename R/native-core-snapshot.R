#' @useDynLib INLAvaan, .registration=TRUE
#' @noRd
# Development-only explicit probe. No changes to upstream fitting or refusal.
ivc_snapshot_score <- function(B, threshold, patterns, counts, nodes, weights) {
  .Call(ivc_snapshot_probe, B, threshold, patterns, counts, nodes, weights)
}
