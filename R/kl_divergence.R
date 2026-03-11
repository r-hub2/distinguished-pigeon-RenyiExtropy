#' Kullback-Leibler Divergence
#'
#' Computes the Kullback-Leibler (KL) divergence from distribution \eqn{Q} to
#' distribution \eqn{P}.
#'
#' @param p A numeric vector of probabilities representing the true (reference)
#'   distribution. Elements must lie in \eqn{[0, 1]}, sum to 1, contain at
#'   least 2 elements, and must not contain \code{NA} or \code{NaN} values.
#' @param q A numeric vector of probabilities representing the approximating
#'   distribution. Must be the same length as \code{p}, with elements in
#'   \eqn{[0, 1]}, summing to 1, and must not contain \code{NA} or \code{NaN}
#'   values.
#'
#' @return A single non-negative numeric value giving the KL divergence
#'   \eqn{D_{\mathrm{KL}}(P \| Q)} in nats.
#'
#' @details
#' The KL divergence is defined as:
#' \deqn{
#'   D_{\mathrm{KL}}(P \| Q) = \sum_{i=1}^n p_i \log\!\frac{p_i}{q_i}
#' }
#' Terms where \eqn{p_i = 0} are omitted (convention \eqn{0 \log 0 = 0}).
#' If \eqn{q_i = 0} but \eqn{p_i > 0} the divergence is technically infinite;
#' this function replaces such \eqn{q_i} with \eqn{10^{-15}} and emits a
#' warning.
#'
#' Note that KL divergence is not symmetric: \eqn{D_{\mathrm{KL}}(P \| Q)
#' \neq D_{\mathrm{KL}}(Q \| P)} in general. For a symmetric measure see
#' [js_divergence()].
#'
#' @examples
#' p <- c(0.2, 0.5, 0.3)
#' q <- c(0.3, 0.4, 0.3)
#' kl_divergence(p, q)
#'
#' # KL divergence is zero when P == Q
#' kl_divergence(p, p)
#'
#' # Asymmetry: KL(P||Q) != KL(Q||P)
#' kl_divergence(p, q)
#' kl_divergence(q, p)
#'
#' @seealso [js_divergence()], [cross_entropy()], [shannon_entropy()]
#' @export
kl_divergence <- function(p, q) {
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

  mask <- p > 0
  q_masked <- q[mask]

  if (any(q_masked == 0)) {
    warning(
      "Some q_i = 0 where p_i > 0; replacing with 1e-15. ",
      "The true KL divergence is infinite in these cases."
    )
    q_masked[q_masked == 0] <- 1e-15
  }

  sum(p[mask] * log(p[mask] / q_masked))
}
