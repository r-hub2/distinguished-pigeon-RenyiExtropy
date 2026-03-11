#' Joint Entropy
#'
#' Computes the joint Shannon entropy for a bivariate discrete distribution
#' specified by a joint probability matrix.
#'
#' @param joint_matrix A numeric matrix of joint probabilities, where entry
#'   \eqn{(i, j)} gives \eqn{P(X = i, Y = j)}. All entries must be
#'   non-negative and the matrix must sum to 1.  Must not contain \code{NA}
#'   or \code{NaN} values.
#'
#' @return A single non-negative numeric value giving the joint entropy
#'   \eqn{H(X, Y)} in nats.
#'
#' @details
#' The joint entropy is defined as:
#' \deqn{
#'   H(X, Y) = -\sum_{i,j} P(X = i, Y = j) \log P(X = i, Y = j)
#' }
#' with the convention that \eqn{0 \log 0 = 0}. This satisfies
#' \eqn{H(X, Y) \ge \max(H(X), H(Y))} and the chain rule
#' \eqn{H(X, Y) = H(X) + H(Y \mid X)}.
#'
#' @examples
#' # 2 x 2 joint distribution
#' Pxy <- matrix(c(0.2, 0.3, 0.1, 0.4), nrow = 2, byrow = TRUE)
#' joint_entropy(Pxy)
#'
#' # Independent distributions: H(X,Y) = H(X) + H(Y)
#' px <- c(0.4, 0.6)
#' py <- c(0.3, 0.7)
#' Pxy_indep <- outer(px, py)
#' joint_entropy(Pxy_indep)
#' shannon_entropy(px) + shannon_entropy(py)
#'
#' @seealso [conditional_entropy()], [shannon_entropy()]
#' @export
joint_entropy <- function(joint_matrix) {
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

  p_pos <- joint_matrix[joint_matrix > 0]
  -sum(p_pos * log(p_pos))
}
