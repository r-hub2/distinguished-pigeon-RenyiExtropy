#' Jensen-Shannon Divergence
#'
#' Computes the Jensen-Shannon (JS) divergence between two probability
#' distributions.
#'
#' @param p A numeric vector of probabilities. Elements must lie in
#'   \eqn{[0, 1]}, sum to 1, contain at least 2 elements, and must not
#'   contain \code{NA} or \code{NaN} values.
#' @param q A numeric vector of probabilities. Must be the same length as
#'   \code{p}, with elements in \eqn{[0, 1]}, summing to 1, and must not
#'   contain \code{NA} or \code{NaN} values.
#'
#' @return A single non-negative numeric value giving the Jensen-Shannon
#'   divergence in nats. The value is bounded in \eqn{[0, \log 2]}.
#'
#' @details
#' The JS divergence is defined as:
#' \deqn{
#'   \mathrm{JSD}(P \| Q) =
#'   \frac{1}{2} D_{\mathrm{KL}}(P \| M) + \frac{1}{2} D_{\mathrm{KL}}(Q \| M)
#' }
#' where \eqn{M = (P + Q)/2} is the mixture distribution and
#' \eqn{D_{\mathrm{KL}}} is the KL divergence.
#'
#' Unlike [kl_divergence()], the JS divergence is symmetric and always finite
#' (even when one distribution has zero entries). Its square root is a metric.
#'
#' @examples
#' p <- c(0.2, 0.5, 0.3)
#' q <- c(0.3, 0.4, 0.3)
#' js_divergence(p, q)
#'
#' # Symmetry: JSD(P, Q) == JSD(Q, P)
#' js_divergence(q, p)
#'
#' # JSD is 0 when P == Q
#' js_divergence(p, p)
#'
#' # JSD <= log(2) for any two distributions
#' js_divergence(c(1, 0), c(0, 1))
#' log(2)
#'
#' @seealso [kl_divergence()], [cross_entropy()]
#' @export
js_divergence <- function(p, q) {
  if (!is.numeric(p)) {
    stop("'p' must be a numeric vector.")
  }
  if (!is.numeric(q)) {
    stop("'q' must be a numeric vector.")
  }
  if (length(p) < 2L) {
    stop("'p' must have at least 2 elements.")
  }
  if (length(p) != length(q)) {
    stop("'p' and 'q' must have the same length.")
  }
  if (anyNA(p)) {
    stop("'p' must not contain NA or NaN values.")
  }
  if (anyNA(q)) {
    stop("'q' must not contain NA or NaN values.")
  }
  if (any(p < 0) || any(p > 1)) {
    stop("All elements of 'p' must be in [0, 1].")
  }
  if (abs(sum(p) - 1) > 1e-8) {
    stop("Elements of 'p' must sum to 1 (tolerance 1e-8).")
  }
  if (any(q < 0) || any(q > 1)) {
    stop("All elements of 'q' must be in [0, 1].")
  }
  if (abs(sum(q) - 1) > 1e-8) {
    stop("Elements of 'q' must sum to 1 (tolerance 1e-8).")
  }

  m <- 0.5 * (p + q)
  0.5 * kl_divergence(p, m) + 0.5 * kl_divergence(q, m)
}
