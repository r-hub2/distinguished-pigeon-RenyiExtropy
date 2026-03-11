#' Classical Extropy
#'
#' Computes the classical extropy for a discrete probability distribution.
#'
#' @param p A numeric vector of probabilities \eqn{(p_1, \ldots, p_n)}, where
#'   each element must lie in \eqn{[0, 1]} and the elements must sum to 1.
#'   The vector must contain at least 2 elements and must not contain \code{NA}
#'   or \code{NaN} values.
#'
#' @return A single non-negative numeric value giving the classical extropy
#'   (in nats).
#'
#' @details
#' The classical extropy is defined as:
#' \deqn{
#'   J(\mathbf{p}) = -\sum_{i=1}^n (1 - p_i) \log(1 - p_i)
#' }
#' Terms where \eqn{1 - p_i = 0} (i.e., \eqn{p_i = 1}) are omitted to avoid
#' \eqn{\log 0}. Extropy is the dual complement of entropy and measures
#' information in terms of the complementary probabilities.
#'
#' @examples
#' # Three-outcome distribution
#' p <- c(0.2, 0.5, 0.3)
#' extropy(p)
#'
#' # Uniform distribution
#' extropy(rep(0.25, 4))
#'
#' # Binary distribution
#' extropy(c(0.7, 0.3))
#'
#' @seealso [shannon_entropy()], [renyi_extropy()], [shannon_extropy()]
#' @export
extropy <- function(p) {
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

  comp <- 1 - p
  comp_pos <- comp[comp > 0]   # 0 * log(0) = 0 by convention
  -sum(comp_pos * log(comp_pos))
}
