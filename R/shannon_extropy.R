#' Shannon Extropy
#'
#' Computes the Shannon extropy for a discrete probability distribution.
#'
#' @param p A numeric vector of probabilities \eqn{(p_1, \ldots, p_n)}, where
#'   each element must lie in \eqn{[0, 1]} and the elements must sum to 1.
#'   The vector must contain at least 2 elements and must not contain \code{NA}
#'   or \code{NaN} values.
#'
#' @return A single non-negative numeric value giving the Shannon extropy
#'   (in nats).
#'
#' @details
#' Shannon extropy is defined as:
#' \deqn{
#'   J(\mathbf{p}) = -\sum_{i=1}^n (1 - p_i) \log(1 - p_i)
#' }
#' Terms where \eqn{p_i = 1} are treated as contributing zero (using the
#' convention \eqn{0 \log 0 = 0}).
#'
#' This function is an alias for [extropy()]; both compute the same quantity.
#' It is retained for naming consistency with [shannon_entropy()].
#'
#' @examples
#' p <- c(0.2, 0.5, 0.3)
#' shannon_extropy(p)
#'
#' # Identical to extropy()
#' extropy(p)
#'
#' # Uniform distribution
#' shannon_extropy(rep(1/3, 3))
#'
#' @seealso [extropy()], [shannon_entropy()], [renyi_extropy()]
#' @export
shannon_extropy <- function(p) {
  if (!is.numeric(p)) {
    stop("'p' must be a numeric vector.")
  }
  if (length(p) < 2L) {
    stop("'p' must have at least 2 elements.")
  }
  if (anyNA(p)) {
    stop("'p' must not contain NA or NaN values.")
  }
  if (any(p < 0) || any(p > 1)) {
    stop("All elements of 'p' must be in [0, 1].")
  }
  if (abs(sum(p) - 1) > 1e-8) {
    stop("Elements of 'p' must sum to 1 (tolerance 1e-8).")
  }

  comp_pos <- (1 - p)[(1 - p) > 0]
  -sum(comp_pos * log(comp_pos))
}
