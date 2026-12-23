# mcmc 
library(extraDistr) # for dhcauchy
library(stats) # for dlnorm
library(invgamma) # for dinvgamma
library(truncnorm) # truncate normal
library(plgp)
library(coda)



# derivative 
gradient <- function(y, x, theta, k, ki, d) {
  if(is.null(dim(x))) x<- matrix(x, ncol=1)
  n <- length(y)
  
  
  # mu_val <- 0
  kiy <- ki %*% (y)
  
  dlltheta <- rep(NA, d)
  
  # derivative 
  # loop over theta
  for(i in 1:length(dlltheta)) {
    dotK <- k * distance(x[ ,i]) / (theta[i]^2)
    
    
    dlltheta[i] <- (n/2) * (t(kiy) %*% dotK %*% kiy) / (t(y) %*% kiy) - (1/2)*sum(diag(ki %*% dotK)) 
  }
  # return
  return(c(dlltheta))
}





loglike <- function(y, x, theta, d, grad = FALSE, profile=FALSE, g=sqrt(.Machine$double.eps)) {
  n <- length(y)
  # kernel function 
  if(d != 1) {
    k <- (covar.sep(x, d=(theta), g=g))
  } else {
    D <- distance(x)
    k <- exp(-D/theta) + diag(g, n)
  } 
  
  ki <- solve(k)
  ldetk <- determinant(k, logarithm=TRUE)$modulus
  
  # quadterm
  quad <- t(y)%*%ki%*%(y)
  # log likelihood and scale parameter
  if(profile) {
    ll <- -n/2*log(quad) - (1/2)*(ldetk)
    # solve for scale 
    tau2 <- c(quad)/n
  } else { # integrate out scale parameter (fully bayesian)
    ll <- - (1/2)*(ldetk) - n/2*log(0.5*quad)
    # solve for scale 
    tau2 <- c(quad)/(n-2)
  }
  if(grad) {
    gradtheta <- gradient(y, x, theta, k, ki, d)
    return(list(loglike=c(ll), tau2=tau2, gradtheta=gradtheta))
  } else {
    return(list(loglike=c(ll), tau2=tau2))
  }
}






# metropolis hastings 
theta_mcmc <- function(y, x, N=10000, prior="gamma", sep=TRUE, profile=FALSE, uni=FALSE, g=sqrt(.Machine$double.eps), 
                       u=1.2, proposal_sd=0.5, burnin=3000) {
  n <- length(y)
  if(sep) {
    d <- ncol(x)
  } else {
    d <- 1
  }
  # store results 
  # lengthscale
  theta <- matrix(NA, nrow=N-burnin, ncol=d)
  tau2 <- numeric(N-burnin)
  loglike_vec <- numeric(N-burnin)
  # initial value
  theta_current <- initial_value(d, x)
  initial_ll <- loglike(y, x, theta_current, d, profile=profile)
  current_tau2 <- initial_ll$tau2
  current_loglike <- initial_ll$loglike
  
  # initial prior
  init_prior <- sample_prior(prior, theta_current, x, d)
  count <- 1
  
  # mcmc 
  for(i in 2:N) {
    for(j in 1:d) { # theta 
      
      theta_old <- theta_current[j]
      current_ll <- current_loglike + sum(init_prior)
      
      # proposed value 
      if(uni) {
        theta_star <- runif(1, min=theta_old/u, max=theta_old*u)
        log_hastings <- log(theta_old) - log(theta_star)
      } else {
        # another proposal 
        # to prevent theta_star goes to 0, use truncate normal. minimum is 1.490116e-10?
        log_theta_star <- rnorm(1, mean=log(theta_old), sd=proposal_sd)
        theta_star <- exp(log_theta_star)
        log_hastings <- log(theta_star) - log(theta_old)
      }
      
      
      theta_new <- theta_current
      theta_new[j] <- theta_star
      # new loglikelihood 
      ll_tau2 <- loglike(y, x, theta_new, d, profile=profile)
      # new prior
      new_prior <- sample_prior(prior, theta_new, x, d)
      new_ll <- ll_tau2$loglike + sum(new_prior)
      
      # acceptance 
      # with hastings adjustment
      ratio <- new_ll - current_ll + log_hastings
      # ratio <- new_ll - current_ll
      if(log(runif(1)) < ratio) { # accept 
        theta_current <- theta_new
        current_loglike <- ll_tau2$loglike
        init_prior <- new_prior
        current_tau2 <- ll_tau2$tau2
      }
    } # end of j
    
    if(i > burnin) { # burnin
      theta[count,] <- theta_current
      tau2[count] <- current_tau2
      loglike_vec[count] <- current_loglike
      count <- count + 1
    }

  } # end of i
  return(list(y=y, x=x, theta=theta, tau2=tau2, loglike=loglike_vec, g=g, d=d))
}

# hamiltonian monte carlo
theta_hmc <- function(y, x, N=10000, prior="gamma", sep=TRUE, profile=FALSE, g=sqrt(.Machine$double.eps), 
                      burnin=3000) {
  n <- length(y)
  if(sep) {
    d <- ncol(x)
  } else {
    d <- 1
  }
  # store results 
  # lengthscale
  theta <- matrix(NA, nrow=N-burnin, ncol=d)
  tau2 <- numeric(N-burnin)
  loglike_vec <- numeric(N-burnin)
  # initial value
  theta_current <- initial_value(d, x)
  initial_ll <- loglike(y, x, theta_current, d, profile=profile, grad=T)
  current_tau2 <- initial_ll$tau2
  current_loglike <- initial_ll$loglike
  
  # initial prior
  init_prior <- sample_prior(prior, theta_current, x, d)
  count <- 1
  
}


# sample initial value for MCMC 
initial_value <- function(d, x) {
  if(d != 1) {
    # standard deviation
    return(apply(x, 2, sd))
  } else {
    # return(rep(sd(x), ncol(x)))
    return(sd(x))
    # return(0.1)
  }
}

# prior 
sample_prior <- function(dist, theta, x=NULL, d, dist_min=NULL, dist_max=NULL, eps=sqrt(.Machine$double.eps)) {
  if(dist=="gamma") { 
    prior <- dgamma(theta-eps, 1.5, 2.6, log=TRUE)
  } else if(dist=="beta") {
    # reparameterize
    u <- theta/(1+theta)
    prior <- dbeta(u-eps, 1, 1, log=TRUE) - 2 * log1p(theta)
  } else if(dist=="cauchy") {
    prior <- dhcauchy(theta-eps, 1, log=TRUE)
  } else if(dist=="log_normal") {
    prior <- dlnorm(theta-eps, 0, 10, log=TRUE)
  } else if(dist=="inv_gamma") {
    prior <- dinvgamma(theta-eps, 5, 5, log=TRUE)
  } else if(dist=="uniform") {
    prior <- dunif(theta, 3*dist_min, 3*dist_max, log=TRUE) # can be negative infinity - exclude this? 
  } else if(dist=="reference") {
    prior <- jeffreys(x, theta, d)
  }
  return(prior)
}


prior_gradient <- function(dist, theta, d=NULL, x=NULL, gamma_alpha=1.5, gamma_beta=2.6, beta_alpha=1, beta_beta=1,
                           cauchy_sigma=1, log_normal_mu=0, log_normal_sd=10, 
                           inv_gamma_alpha=5, inv_gamma_beta=5) {
  if (any(theta <= 0)) {
    stop("All elements of theta must be positive.")
  }
  
  if(dist=="gamma") {
    log_derivative <- (gamma_alpha-1)/theta - gamma_beta
  } else if(dist=="beta") {
    log_derivative <- (beta_alpha-1)/theta - (beta_alpha+beta_beta)/(1+theta)
  } else if(dist=="cauchy") {
    log_derivative <- -(2*theta)/(cauchy_sigma^2 + theta^2)
  } else if(dist=="log_normal") {
    log_derivative <- -1/theta - (log(theta)-log_normal_mu)/(theta*log_normal_sd^2)
  } else if(dist=="inv_gamma") {
    log_derivative <- (-inv_gamma_alpha-1)/theta + inv_gamma_beta/theta^2
  } else if(dist=="uniform") {
     log_derivative <- rep(0, d)
  } else if(dist=="reference") {
    log_derivative <- jeffreys_derivative(x, theta, d)
  }
  return(log_derivative)
}

jeffreys <- function(x, theta, d, g=sqrt(.Machine$double.eps)) {
  n <- nrow(x)
  if(d != 1) {
    k <- (covar.sep(x, d=(theta), g=g))
  } else {
    D <- distance(x)
    k <- exp(-D/theta) + diag(g, n)
  } 
  ki <- solve(k)
  dK_list <- vector("list", d)
  
  for (i in seq_len(d)) {
    Di <- distance(x[, i])                   # pairwise distances along dim k
    dK_list[[i]] <- k * (Di / (theta[i]^2))  # elementwise; diag contributes 0 since Dk_ii=0
  }
  
  ki_dK <- lapply(dK_list, function(dK) ki %*% dK)
  
  # t_i = tr(K^{-1} dK_i)
  t <- vapply(ki_dK, function(A) sum(diag(A)), numeric(1))
  
  # S_ij = tr(K^{-1} dK_i K^{-1} dK_j) = sum( (Ki dK_i) * t(Ki dK_j) )
  S <- matrix(0, d, d)
  for (i in seq_len(d)) {
    for (j in i:d) {
      Sij <- sum(ki_dK[[i]] * t(ki_dK[[j]]))
      S[i, j] <- Sij
      S[j, i] <- Sij
    }
  }
  
  # Jeffreys prior pieces
  Jeffreys_mat <- S - (tcrossprod(t) / n)
  log_Jeffreys_theta <- 0.5 * determinant(Jeffreys_mat, logarithm = T)$modulus

  return(log_Jeffreys_theta)# log(\pi(\theta)) = 1/2 * log(det(I))
}

jeffreys_derivative <- function(x, theta, d, g=sqrt(.Machine$double.eps)) {
  n <- nrow(x)
  if(d != 1) {
    k <- (covar.sep(x, d=(theta), g=g))
  } else {
    D <- distance(x)
    k <- exp(-D/theta) + diag(g, n)
  } 
  ki <- solve(k)
  dK_list <- vector("list", d)
  d2K_list <- vector("list", d)
  
  for (i in seq_len(d)) {
    Di <- distance(x[, i])                   # pairwise distances along dim k
    # first derivative 
    dK_list[[i]] <- k * (Di / (theta[i]^2))  # elementwise; diag contributes 0 since Dk_ii=0
    # second derivative 
    d2K_list[[i]] <- vector("list", d)
    
    for(j in seq_len(d)) {
      Dj <- distance(x[, j]) 
      if(i==j) {
        d2K_list[[i]][[j]] <- k * (Di^2/theta[i]^4 - 2*Di/theta[i]^3)
      } else {
        d2K_list[[i]][[j]] <- k * (Di/theta[i]^2) * (Dj/theta[j]^2)
      }
    }
  }
  
  ki_dK <- lapply(dK_list, function(dK) ki %*% dK)
  
  # t_i = tr(K^{-1} dK_i)
  t <- vapply(ki_dK, function(A) sum(diag(A)), numeric(1))
  
  t_dot <- matrix(NA, nrow=d, ncol=d)
  # derivative of t
  for(i in seq_len(d)) {
    for(j in 1:d) {
        t_dot[i,j] <- -(sum(diag(ki %*% dK_list[[i]] %*% ki %*% dK_list[[j]]))) + sum(diag(ki %*% d2K_list[[i]][[j]]))
    }
  }
  
  
  # S_ij = tr(K^{-1} dK_i K^{-1} dK_j) = sum( (Ki dK_i) * t(Ki dK_j) )
  S <- matrix(0, d, d)
  S_dot <- array(NA, dim = c(d, d, d))
  for (i in seq_len(d)) {
    for (j in 1:d) {
      # S 
      Sij <- sum(ki_dK[[i]] * t(ki_dK[[j]]))
      S[i, j] <- Sij
      # S[j, i] <- Sij
      
      # drivative of S
      for(l in 1:d) {
        S_dot[i,j,l] <- - sum(diag(ki %*% dK_list[[l]] %*% ki %*% dK_list[[i]] %*% ki %*% dK_list[[j]])) + 
          sum(diag(ki %*% d2K_list[[i]][[l]] %*% ki %*% dK_list[[j]])) - 
          sum(diag(ki %*% dK_list[[i]] %*% ki %*% dK_list[[l]] %*% ki %*% dK_list[[j]])) + 
          sum(diag(ki %*% dK_list[[i]] %*% ki %*% d2K_list[[j]][[l]]))
      }
    }
  }
  
  # Jeffreys prior pieces
  Jeffreys_mat <- (S - (tcrossprod(t) / n))
  
  # Jeffereys prior derivative 
  jef_derivative <- numeric(d)
  for(i in 1:d) {
    A <- S_dot[,,i] - 1/n * (tcrossprod(t_dot[,i], t) + tcrossprod(t, t_dot[,i]))

    jef_derivative[i] <- 0.5 * sum(diag(solve(Jeffreys_mat) %*% A ))
  }
  return(jef_derivative)
  
}

prediction <- function(mcmc_sample, xx) {
  x <- mcmc_sample$x
  y <- mcmc_sample$y
  d <- mcmc_sample$d
  theta <- matrix(mcmc_sample$theta, ncol=d)
  tau2 <- mcmc_sample$tau2
  g <- mcmc_sample$g
  N <- nrow(theta)
  n_test <- nrow(xx)
  mu <- matrix(NA, nrow=n_test, ncol=N)
  sigma <- matrix(0, nrow=n_test, ncol=n_test)
  for(i in 1:N) {
    pred <- kriging(y, x, xx, d, theta[i,], tau2[i], g)
    mu[,i] <- pred$mup
    sigma <- sigma + pred$Sigmap
  }
  # aggregate
  # mu
  mu_star <- rowMeans(mu)
  # sigma
  # sigma_star <- Reduce("+", sigma)/N  + cov(t(mu))
  sigma_star <- sigma / N + cov(t(mu))
  return(list(mu_star=mu_star, sigma_star=sigma_star))
}


kriging <- function(y, x, xx, d, theta, tau2, g) {
  if(d != 1) {
    Kx<- (covar.sep(x, d=(theta), g=g))
    KXx <- (covar.sep(xx, x, d=(theta), g=0))
    KXX <- (covar.sep(xx, d=(theta), g=g)) 
  } else {
    D <- distance(x)
    DXx <- distance(xx, x)
    DXX <- distance(xx)
    Kx <- (exp(-D/theta) + diag(g, length(y)))
    KXx <- (exp(-DXx/theta))
    KXX <- (exp(-DXX/theta) + diag(g, nrow(xx)))
  } 
  # mean function 
  mup <- KXx %*% chol2inv(chol(Kx)) %*% y
  Sigmap <- tau2*(KXX-crossprod(crossprod(solve(chol(Kx)),t(KXx))))
  return(list(mup=mup, Sigmap=Sigmap))
}

# gelman rubin diagnostic and ess
mcmc_diagnostic <- function(...) {
  chains <- list(...)
  
  mcmc_list <- mcmc.list(
    lapply(chains, function(x) mcmc(x$theta))
  )
  gelman <- gelman.diag(mcmc_list)$psrf
  ess <- effectiveSize(mcmc_list)
  # plot <- gelman.plot(mcmc_list)
  return(list(gelman=gelman, ess=ess))
}
