#' Maximum Renyi Extropy
#'
#' Computes the maximum Renyi extropy, which is attained by the uniform
#' discrete distribution over \eqn{n} outcomes.
#'
#' @param n A single integer value giving the number of outcomes. Must satisfy
#'   \eqn{n \ge 2}.
#'
#' @return A single positive numeric value giving the maximum Renyi extropy.
#'
#' @details
#' For a uniform distribution \eqn{p_i = 1/n}, the maximum Renyi extropy is:
#' \deqn{
#'   \max_{\mathbf{p}} J_q(\mathbf{p}) = (n - 1) \log\!\left(\frac{n}{n - 1}\right)
#' }
#' Remarkably, this value is independent of the Renyi parameter \eqn{q} (for
#' any \eqn{q > 0}, \eqn{q \neq 1}).
#'
#' @examples
#' # Maximum Renyi extropy for n = 3 outcomes
#' max_renyi_extropy(3)
#'
#' # For n = 10 outcomes
#' max_renyi_extropy(10)
#'
#' # Verify against renyi_extropy() with uniform distribution
#' max_renyi_extropy(4)
#' renyi_extropy(rep(0.25, 4), q = 2)
#'
#' @seealso [renyi_extropy()], [conditional_renyi_extropy()]
#' @export
max_renyi_extropy <- function(n) {
  if (length(n) == 1L && is.na(n)) {
    stop("'n' must not be NA or NaN.")
  }
  if (!is.numeric(n) || length(n) != 1L) {
    stop("'n' must be a single numeric value.")
  }
  if (abs(n - round(n)) > 1e-8) {
    stop("'n' must be an integer value.")
  }
  if (n < 2) {
    stop("'n' must be at least 2.")
  }

  (n - 1) * log(n / (n - 1))
}
