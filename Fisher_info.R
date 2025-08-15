

# Fisher information for lengthscale of anisotropic squared exponential kernel
# I_ij = 1/2 tr(K^{-1} K_i K^{-1} K_j),
# with K_i = K * (Delta^{(i)}/theta_i^2)   [theta-scale]
# Requires: covar.sep(), distance() from library(plgp)
Fisher_info <- function(X, theta, g = sqrt(.Machine$double.eps)) {
  if (is.null(dim(X))) X <- matrix(X, ncol = 1)
  d <- length(theta)
  n <- nrow(X)
  
  K <- covar.sep(X, d = theta, g = g)
  Ki <- solve(K)
  
  # Precompute dK/dtheta_k using your gradient formula
  dK_list <- vector("list", d)
  for (k in seq_len(d)) {
    Dk <- distance(X[, k])                   # pairwise distances along dim k
    dK_list[[k]] <- K * (Dk / (theta[k]^2))  # elementwise; diag contributes 0 since Dk_ii=0
  }
  Ki_dK <- lapply(dK_list, function(dK) Ki %*% dK)
  
  # Fisher info matrix I_ij = 1/2 * tr( Ki dK_i Ki dK_j )
  I <- matrix(0, d, d)
  for (i in seq_len(d)) {
    for (j in i:d) {
      Iij <- 0.5 * sum(Ki_dK[[i]] * t(Ki_dK[[j]]))  # tr(A B) = sum(A * t(B))
      I[i, j] <- Iij
      I[j, i] <- Iij
    }
  }
  
  list(I = I, Ki = Ki, K = K)
}
