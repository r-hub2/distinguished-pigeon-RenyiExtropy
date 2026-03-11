#' Shannon Entropy
#'
#' Computes the Shannon entropy for a discrete probability distribution.
#'
#' @param p A numeric vector of probabilities \eqn{(p_1, \ldots, p_n)}, where
#'   each element must lie in \eqn{[0, 1]} and the elements must sum to 1.
#'   The vector must contain at least 2 elements and must not contain \code{NA}
#'   or \code{NaN} values.
#'
#' @return A single non-negative numeric value giving the Shannon entropy
#'   measured in nats (natural-logarithm base).
#'
#' @details
#' The Shannon entropy is defined as:
#' \deqn{
#'   H(\mathbf{p}) = - \sum_{i=1}^n p_i \log(p_i)
#' }
#' with the convention that \eqn{0 \log 0 = 0} (terms where \eqn{p_i = 0}
#' contribute zero). The logarithm used is the natural logarithm, so the result
#' is in nats.
#'
#' Shannon entropy is the limiting case of the Renyi entropy as \eqn{q \to 1}
#' and equals zero if and only if the distribution is degenerate. It is
#' maximised by the uniform distribution, where \eqn{H = \log n}.
#'
#' @examples
#' # Three-outcome distribution
#' p <- c(0.2, 0.5, 0.3)
#' shannon_entropy(p)
#'
#' # Uniform distribution -- maximum entropy equals log(n)
#' shannon_entropy(rep(0.25, 4))
#'
#' # Degenerate distribution -- entropy equals 0
#' shannon_entropy(c(1, 0, 0))
#'
#' @seealso [renyi_entropy()], [tsallis_entropy()], [extropy()],
#'   [normalized_entropy()]
#' @export
shannon_entropy <- function(p) {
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

  p_pos <- p[p > 0]   # 0 * log(0) = 0 by convention
  -sum(p_pos * log(p_pos))
}
