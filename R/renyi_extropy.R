#' Renyi Extropy
#'
#' Computes the Renyi extropy for a discrete probability distribution and
#' Renyi order parameter \eqn{q}.
#'
#' @param p A numeric vector of probabilities \eqn{(p_1, \ldots, p_n)}, where
#'   each element must lie in \eqn{[0, 1]} and the elements must sum to 1.
#'   The vector must contain at least 2 elements and must not contain \code{NA}
#'   or \code{NaN} values.
#' @param q A single positive numeric value giving the Renyi order parameter.
#'   Must satisfy \eqn{q > 0}. When \eqn{|q - 1| < 10^{-8}}, the classical
#'   extropy (Shannon extropy) is returned instead.
#'
#' @return A single numeric value giving the Renyi extropy (in nats).
#'
#' @details
#' The Renyi extropy of order \eqn{q} is defined as:
#' \deqn{
#'   J_q(\mathbf{p}) = \frac{-(n-1)\log(n-1) + (n-1)
#'   \log\!\left(\sum_{i=1}^n (1 - p_i)^q \right)}{1 - q}
#' }
#' where \eqn{n} is the number of outcomes.
#'
#' For \eqn{q \to 1}, the formula reduces to the classical (Shannon) extropy:
#' \deqn{
#'   J(\mathbf{p}) = -\sum_{i=1}^n (1 - p_i) \log(1 - p_i)
#' }
#' For \eqn{n = 2}, the Renyi extropy coincides with the Renyi entropy.
#'
#' @examples
#' p <- c(0.2, 0.5, 0.3)
#'
#' # Renyi extropy for q = 2
#' renyi_extropy(p, 2)
#'
#' # For q near 1, returns classical extropy
#' renyi_extropy(p, 1 + 1e-9)
#'
#' # Compare with extropy() at the limiting case
#' extropy(p)
#'
#' # Binary distribution (n = 2): Renyi extropy equals Renyi entropy
#' renyi_extropy(c(0.4, 0.6), 2)
#' renyi_entropy(c(0.4, 0.6), 2)
#'
#' @seealso [extropy()], [renyi_entropy()], [conditional_renyi_extropy()],
#'   [max_renyi_extropy()]
#' @export
renyi_extropy <- function(p, q) {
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

  n <- length(p)

  if (abs(q - 1) < 1e-8) {
    # Limiting case: classical (Shannon) extropy
    comp_pos <- (1 - p)[(1 - p) > 0]
    return(-sum(comp_pos * log(comp_pos)))
  }

  (-(n - 1) * log(n - 1) + (n - 1) * log(sum((1 - p)^q))) / (1 - q)
}
