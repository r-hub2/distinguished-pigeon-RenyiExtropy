#' Tsallis Entropy
#'
#' Computes the Tsallis entropy for a discrete probability distribution and
#' order parameter \eqn{q}.
#'
#' @param p A numeric vector of probabilities \eqn{(p_1, \ldots, p_n)}, where
#'   each element must lie in \eqn{[0, 1]} and the elements must sum to 1.
#'   The vector must contain at least 2 elements and must not contain \code{NA}
#'   or \code{NaN} values.
#' @param q A single positive numeric value giving the Tsallis order parameter.
#'   Must satisfy \eqn{q > 0}. When \eqn{|q - 1| < 10^{-8}}, the Shannon
#'   entropy is returned.
#'
#' @return A single non-negative numeric value giving the Tsallis entropy.
#'
#' @details
#' The Tsallis entropy of order \eqn{q} is defined as:
#' \deqn{
#'   S_q(\mathbf{p}) = \frac{1 - \sum_{i=1}^n p_i^q}{q - 1}
#' }
#' For \eqn{q \to 1}, this reduces to the Shannon entropy:
#' \deqn{
#'   H(\mathbf{p}) = -\sum_{i=1}^n p_i \log p_i
#' }
#' The Tsallis entropy is non-extensive and is widely used in non-equilibrium
#' statistical mechanics and complex systems.
#'
#' @examples
#' p <- c(0.2, 0.5, 0.3)
#'
#' # Tsallis entropy for q = 2
#' tsallis_entropy(p, 2)
#'
#' # Tsallis entropy for q = 0.5
#' tsallis_entropy(p, 0.5)
#'
#' # As q -> 1, converges to Shannon entropy
#' tsallis_entropy(p, 1 + 1e-9)
#' shannon_entropy(p)
#'
#' @seealso [shannon_entropy()], [renyi_entropy()]
#' @export
tsallis_entropy <- function(p, q) {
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
  if (length(q) == 1L && is.na(q)) {
    stop("'q' must not be NA or NaN.")
  }
  if (!is.numeric(q) || length(q) != 1L) {
    stop("'q' must be a single numeric value.")
  }
  if (q <= 0) {
    stop("'q' must be strictly positive.")
  }

  if (abs(q - 1) < 1e-8) {
    return(shannon_entropy(p))
  }

  (1 - sum(p^q)) / (q - 1)
}
