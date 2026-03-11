#' Conditional Renyi Extropy
#'
#' Computes the conditional Renyi extropy \eqn{J_q(Y \mid X)} for two discrete
#' random variables given their joint probability matrix.
#'
#' @param Pxy A numeric matrix representing the joint probability distribution,
#'   where entry \eqn{(i, j)} gives \eqn{P(X = i, Y = j)}. Rows correspond
#'   to values of \eqn{X} and columns to values of \eqn{Y}. All entries must
#'   be non-negative and the matrix must sum to 1. Must not contain \code{NA}
#'   or \code{NaN} values.
#' @param q A single positive numeric value giving the Renyi order parameter.
#'   Must satisfy \eqn{q > 0}. When \eqn{|q - 1| < 10^{-8}}, the limiting
#'   (Shannon) conditional extropy is returned.
#'
#' @return A single numeric value giving the conditional Renyi extropy
#'   \eqn{J_q(Y \mid X)} in nats.
#'
#' @details
#' The conditional Renyi extropy is defined via the chain rule:
#' \deqn{
#'   J_q(Y \mid X) = J_q(X, Y) - J_q(X)
#' }
#' where \eqn{J_q(\cdot)} denotes the Renyi extropy computed on the joint
#' and marginal distributions respectively.
#'
#' As \eqn{q \to 1}, this converges to the conditional Shannon extropy.
#'
#' @examples
#' # 2 x 2 joint distribution
#' Pxy <- matrix(c(0.2, 0.3, 0.1, 0.4), nrow = 2, byrow = TRUE)
#' conditional_renyi_extropy(Pxy, q = 2)
#'
#' # Limiting case q -> 1 (Shannon conditional extropy)
#' conditional_renyi_extropy(Pxy, q = 1 + 1e-9)
#'
#' # 3 x 3 joint distribution
#' Pxy3 <- matrix(c(0.1, 0.05, 0.15, 0.05, 0.2, 0.1, 0.1, 0.15, 0.1),
#'                nrow = 3, byrow = TRUE)
#' conditional_renyi_extropy(Pxy3, q = 2)
#'
#' @seealso [renyi_extropy()], [conditional_entropy()], [max_renyi_extropy()]
#' @export
conditional_renyi_extropy <- function(Pxy, q) {
  if (!is.matrix(Pxy) || !is.numeric(Pxy)) {
    stop("'Pxy' must be a numeric matrix.")
  }
  if (anyNA(Pxy)) {
    stop("'Pxy' must not contain NA or NaN values.")
  }
  if (any(Pxy < 0)) {
    stop("All entries of 'Pxy' must be non-negative.")
  }
  if (abs(sum(Pxy) - 1) > 1e-8) {
    stop("Entries of 'Pxy' must sum to 1 (tolerance 1e-8).")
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

  # Joint Renyi extropy
  P_joint <- as.vector(Pxy)
  n_joint <- length(P_joint)

  Jq_XY <- if (abs(q - 1) < 1e-8) {
    comp <- 1 - P_joint
    comp_pos <- comp[comp > 0]
    -sum(comp_pos * log(comp_pos))
  } else {
    (-(n_joint - 1) * log(n_joint - 1) +
       (n_joint - 1) * log(sum((1 - P_joint)^q))) / (1 - q)
  }

  # Marginal Renyi extropy for X (row sums)
  Px <- rowSums(Pxy)
  n1 <- length(Px)

  Jq_X <- if (abs(q - 1) < 1e-8) {
    comp <- 1 - Px
    comp_pos <- comp[comp > 0]
    -sum(comp_pos * log(comp_pos))
  } else {
    (-(n1 - 1) * log(n1 - 1) +
       (n1 - 1) * log(sum((1 - Px)^q))) / (1 - q)
  }

  Jq_XY - Jq_X
}
