# Full Fisher for (tau2, theta) and Jeffreys prior in one function
# Kernel (denominator form, matching your doc and covar.sep usage):
#   K_ab = exp( - sum_i (x_ai - x_bi)^2 / theta_i ) + g * I
# Gradient: dK/dtheta_i = K * ( Delta^{(i)} / theta_i^2 )   (elementwise)
# Requires: covar.sep(), distance() from library(plgp)

Fisher_info <- function(X, theta, tau2 = 1, g = sqrt(.Machine$double.eps)) {
  if (is.null(dim(X))) X <- matrix(X, ncol = 1)
  d <- length(theta)
  n <- nrow(X)
  
  # Build covariance and its inverse
  K  <- covar.sep(X, d = theta, g = g)
  Ki <- solve(K)
  
  # dK/dtheta_i
  dK_list <- vector("list", d)
  for (i in seq_len(d)) {
    Di <- distance(X[, i])                  # squared pairwise distances along dim i
    dK_list[[i]] <- K * (Di / (theta[i]^2)) # denominator parameterization
  }
  
  # Ki dK_i and traces
  Ki_dK <- lapply(dK_list, function(dK) Ki %*% dK)
  
  # t_i = tr(K^{-1} dK_i)
  t <- vapply(Ki_dK, function(A) sum(diag(A)), numeric(1))
  
  # S_ij = tr(K^{-1} dK_i K^{-1} dK_j) = sum( (Ki dK_i) * t(Ki dK_j) )
  S <- matrix(0, d, d)
  for (i in seq_len(d)) {
    for (j in i:d) {
      Sij <- sum(Ki_dK[[i]] * t(Ki_dK[[j]]))
      S[i, j] <- Sij
      S[j, i] <- Sij
    }
  }
  
  # Full Fisher blocks
  I_full <- matrix(0, d + 1, d + 1)
  I_full[1, 1] <- n / (2 * tau2^2)             # I_{tau2,tau2}
  I_full[1, 1 + seq_len(d)] <- t / (2 * tau2)  # I_{tau2,theta}
  I_full[1 + seq_len(d), 1] <- t / (2 * tau2)  # symmetric
  I_full[1 + seq_len(d), 1 + seq_len(d)] <- 0.5 * S  # I_{theta,theta}
  
  # Jeffreys prior pieces
  Jeffreys_mat <- S - (tcrossprod(t) / n)
  
  log_Jeffreys_theta <- 0.5 * determinant(Jeffreys_mat, logarithm = T)$modulus
  log_Jeffreys_joint <- -log(tau2) + 0.5 * logdetM  
  
  list(
    I_full = I_full,
    blocks = list(
      Itau2_tau2   = I_full[1, 1],
      Itau2_theta  = I_full[1, 1 + seq_len(d)],
      Itheta_theta = I_full[1 + seq_len(d), 1 + seq_len(d)]
    ),
    S = S,
    t = t,
    K = K,
    Ki = Ki,
    log_Jeffreys_theta = log_Jeffreys_theta,
    log_Jeffreys_joint = log_Jeffreys_joint
  )
}
