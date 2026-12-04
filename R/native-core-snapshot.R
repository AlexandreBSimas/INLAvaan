#' @useDynLib INLAvaan, .registration=TRUE
#' @noRd
# Development-only explicit probe. No changes to upstream fitting or refusal.
ivc_snapshot_score <- function(B, threshold, patterns, counts, nodes, weights) {
  .Call(ivc_snapshot_probe, B, threshold, patterns, counts, nodes, weights)
}

# Development-only saturated-means curvature component.
ivc_snapshot_inverse <- function(A) {
  storage.mode(A) <- "double"
  .Call(ivc_snapshot_spd, A)
}

ivc_snapshot_taylor_terms <- function(l, s, H, A) {
  storage.mode(s) <- storage.mode(H) <- storage.mode(A) <- "double"
  .Call(ivc_snapshot_taylor, as.numeric(l), s, H, A)
}
