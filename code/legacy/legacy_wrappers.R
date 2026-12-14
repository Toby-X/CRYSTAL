# Legacy wrapper names are kept so older scripts can still source this repo
# without immediately rewriting every function call.
CRYSTAL_binary <- crystal_binary
CRYSTAL_binary_sp <- crystal_binary_sparse
CRYSTAL_binary_sp0 <- crystal_binary_sparse_baseline
CRYSTAL_int_sp <- crystal_binary_intercept_sparse
CRYSTAL_int_sp0 <- crystal_binary_intercept_sparse_baseline
CRYSTAL_int <- crystal_binary_intercept
CRYSTAL_int_constrained <- crystal_binary_intercept_constrained

CRYSTAL_known_q <- crystal_binary_known_q
CRYSTAL_known_q_constrained <- function(response, k, q_matrix, threshold = 0.5) {
  crystal_binary_known_q(
    response = response,
    k = k,
    q_matrix = q_matrix,
    threshold = threshold,
    nonnegative = TRUE
  )
}
CRYSTAL_int_Q <- crystal_binary_intercept_known_q
CRYSTAL_int_Q_constrained <- crystal_binary_intercept_known_q_constrained

CRYSTAL_pois <- crystal_poisson
CRYSTAL_pois_sp <- crystal_poisson_sparse
CRYSTAL_pois_sp0 <- crystal_poisson_sparse_baseline
