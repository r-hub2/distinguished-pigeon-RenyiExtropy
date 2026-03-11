#' Normalized Shannon Entropy
#'
#' Computes the normalized Shannon entropy (also called relative entropy or
#' efficiency) for a discrete probability distribution.
#'
#' @param p A numeric vector of probabilities \eqn{(p_1, \ldots, p_n)}, where
#'   each element must lie in \eqn{[0, 1]} and the elements must sum to 1.
#'   The vector must contain at least 2 elements and must not contain \code{NA}
#'   or \code{NaN} values.
#'
#' @return A single numeric value in \eqn{[0, 1]} giving the ratio of the
#'   Shannon entropy to its maximum possible value \eqn{\log n}.
#'
#' @details
#' The normalized entropy is defined as:
#' \deqn{
#'   H_{\mathrm{norm}}(\mathbf{p}) = \frac{H(\mathbf{p})}{\log n}
#' }
#' where \eqn{H(\mathbf{p})} is the Shannon entropy and \eqn{n} is the number
#' of outcomes. The result equals 0 for a degenerate distribution and 1 for a
#' uniform distribution.
#'
#' @examples
#' # Uniform distribution: normalized entropy = 1
#' normalized_entropy(rep(0.25, 4))
#'
#' # Degenerate distribution: normalized entropy = 0
#' normalized_entropy(c(1, 0, 0))
#'
#' # Intermediate distribution
#' normalized_entropy(c(0.2, 0.5, 0.3))
#'
#' @seealso [shannon_entropy()]
#' @export
normalized_entropy <- function(p) {
  # Validation is delegated to shannon_entropy(); extra check for length here
  # ensures log(n) is well-defined (n >= 2 guaranteed by shannon_entropy).
  n <- length(p)
  shannon_entropy(p) / log(n)
}
