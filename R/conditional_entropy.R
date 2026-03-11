#' Conditional Entropy
#'
#' Computes the conditional Shannon entropy \eqn{H(Y \mid X)} for two discrete
#' random variables given their joint probability matrix.
#'
#' @param joint_matrix A numeric matrix of joint probabilities, where entry
#'   \eqn{(i, j)} gives \eqn{P(X = i, Y = j)}. All entries must be
#'   non-negative and the matrix must sum to 1.  Must not contain \code{NA}
#'   or \code{NaN} values.
#'
#' @return A single non-negative numeric value giving the conditional entropy
#'   \eqn{H(Y \mid X)} in nats.
#'
#' @details
#' The conditional entropy is computed via the chain rule:
#' \deqn{
#'   H(Y \mid X) = H(X, Y) - H(X)
#' }
#' where \eqn{H(X, Y)} is the joint entropy and \eqn{H(X)} is the marginal
#' entropy of \eqn{X} (obtained by summing over rows of \code{joint_matrix}).
#'
#' The conditional entropy satisfies \eqn{0 \le H(Y \mid X) \le H(Y)}, with
#' equality on the right when \eqn{X} and \eqn{Y} are independent.
#'
#' @examples
#' # 2 x 2 joint distribution
#' Pxy <- matrix(c(0.2, 0.3, 0.1, 0.4), nrow = 2, byrow = TRUE)
#' conditional_entropy(Pxy)
#'
#' # Independent variables: H(Y|X) = H(Y)
#' px <- c(0.4, 0.6)
#' py <- c(0.3, 0.7)
#' Pxy_indep <- outer(px, py)
#' conditional_entropy(Pxy_indep)
#' shannon_entropy(py)
#'
#' @seealso [joint_entropy()], [shannon_entropy()],
#'   [conditional_renyi_extropy()]
#' @export
conditional_entropy <- function(joint_matrix) {
  if (!is.matrix(joint_matrix) || !is.numeric(joint_matrix)) {
    stop("'joint_matrix' must be a numeric matrix.")
  }
  if (anyNA(joint_matrix)) {
    stop("'joint_matrix' must not contain NA or NaN values.")
  }
  if (any(joint_matrix < 0)) {
    stop("All entries of 'joint_matrix' must be non-negative.")
  }
  if (abs(sum(joint_matrix) - 1) > 1e-8) {
    stop("Entries of 'joint_matrix' must sum to 1 (tolerance 1e-8).")
  }

  px <- rowSums(joint_matrix)
  joint_entropy(joint_matrix) - shannon_entropy(px)
}
