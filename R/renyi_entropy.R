#' Renyi Entropy
#'
#' Computes the Renyi entropy for a discrete probability distribution and
#' order parameter \eqn{q}.
#'
#' @param p A numeric vector of probabilities \eqn{(p_1, \ldots, p_n)}, where
#'   each element must lie in \eqn{[0, 1]} and the elements must sum to 1.
#'   The vector must contain at least 2 elements and must not contain \code{NA}
#'   or \code{NaN} values.
#' @param q A single positive numeric value giving the Renyi order parameter.
#'   Must satisfy \eqn{q > 0}. When \eqn{q} is numerically close to 1 (within
#'   \eqn{10^{-8}}), the Shannon entropy is returned instead.
#'
#' @return A single numeric value giving the Renyi entropy (in nats).
#'
#' @details
#' The Renyi entropy of order \eqn{q} is defined as:
#' \deqn{
#'   H_q(\mathbf{p}) = \frac{1}{1 - q} \log\!\left( \sum_{i=1}^n p_i^q \right)
#' }
#' For \eqn{q \to 1}, this reduces to the Shannon entropy:
#' \deqn{
#'   H(\mathbf{p}) = -\sum_{i=1}^n p_i \log p_i
#' }
#' The function detects when \eqn{|q - 1| < 10^{-8}} and returns the Shannon
#' entropy in that case to avoid numerical issues near the singularity.
#'
#' Special cases: \eqn{H_0} is the log of the support size (Hartley entropy),
#' \eqn{H_2} is the collision entropy, and \eqn{H_\infty} is the min-entropy.
#'
#' @examples
#' p <- c(0.2, 0.5, 0.3)
#'
#' # Renyi entropy for q = 2 (collision entropy)
#' renyi_entropy(p, 2)
#'
#' # Renyi entropy for q = 0.5
#' renyi_entropy(p, 0.5)
#'
#' # q near 1 returns Shannon entropy
#' renyi_entropy(p, 1 + 1e-9)
#'
#' # Explicit Shannon entropy for comparison
#' shannon_entropy(p)
#'
#' @seealso [shannon_entropy()], [tsallis_entropy()], [renyi_extropy()]
#' @export
renyi_entropy <- function(p, q) {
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
    # Limiting case: Shannon entropy
    p_pos <- p[p > 0]
    return(-sum(p_pos * log(p_pos)))
  }

  (1 / (1 - q)) * log(sum(p^q))
}
