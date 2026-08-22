# mcmc 
library(extraDistr) # for dhcauchy
library(stats) # for dlnorm
library(invgamma) # for dinvgamma
library(truncnorm) # truncate normal
library(plgp)
library(coda)



# derivative 
gradnlsep <- function(par, y, x, mu=FALSE) {
  if(is.null(dim(x))) x<- matrix(x, ncol=1)
  theta <- par[1:ncol(x)]
  n <- length(y)
  k <- GPpenalty::kernel(x, theta=theta, g=eps)
  ki <- solve(k)
  
  if (mu) {
    one <- rep(1, n)
    mu_val <- c((t(one) %*% ki %*% y) / (t(one) %*% ki %*% one))
  } else {
    mu_val <- 0
  }
  # mu_val <- 0
  kiy <- ki %*% (y-mu_val)
  
  dlltheta <- rep(NA, length(theta))
  
  # derivative 
  # loop over theta
  for(i in 1:length(dlltheta)) {
    # dotK <- k * distance(x[ ,i]) / (theta[i]^2)
    
    dotK <- - k * distance(x[, i])
    
    dlltheta[i] <- (n/2) * (t(kiy) %*% dotK %*% kiy) / (t(y-mu_val) %*% kiy) - (1/2)*sum(diag(ki %*% dotK)) 
  }
  # return
  return(-c(dlltheta))
}





loglike <- function(y, x, theta, dim, profile=FALSE, mu=FALSE,g=sqrt(.Machine$double.eps)) {
  n <- length(y)
  # kernel function 
  if(dim != 1) {
    k <- (covar.sep(x, d=(theta), g=g))
  } else {
    D <- distance(x)
    k <- exp(-D/theta) + diag(g, n)
  } 
  
  ki <- solve(k)
  ldetk <- determinant(k, logarithm=TRUE)$modulus
  
  if (mu) { # estimate mu 
    one <- rep(1, n)
    mu_val <- c(t(one) %*% ki %*% y / t(one) %*% ki %*% one)
  } else { # zero mean
    mu_val <- 0
  }
  # quadterm
  quad <- t(y-mu_val)%*%ki%*%(y-mu_val)
  # log likelihood and scale parameter
  if(profile) {
    ll <- -n/2*log(quad) - (1/2)*(ldetk)
    # solve for scale 
    tau2 <- c(quad)/n
  } else { # integrate out scale paramter 
    ll <- - (1/2)*(ldetk) - n/2*log(0.5*quad)
    # solve for scale 
    tau2 <- c(quad)/(n-2)
  }
  return(list(loglike=c(ll), tau2=tau2))
}






# mcmc
theta_mcmc <- function(y, x, N=10000, prior="gamma", sep=TRUE, profile=FALSE, uni=FALSE, g=sqrt(.Machine$double.eps), 
                       u=1.2, proposal_sd=0.5, burnin=3000) {
  # d <- ncol(x)
  # proposal_sd <- 0.5/sqrt(d) # ?????
  
  n <- length(y)
  if(sep) {
    dim <- ncol(x)
  } else {
    dim <- 1
  }
  # store results 
  # lengthscale
  theta <- matrix(NA, nrow=N, ncol=dim)
  tau2 <- c()
  loglike_vec <- c()
  # should I have g? 
  # nugget <- c()
  # nugget[1] <- g
  # initial value
  theta[1,] <- initial_value(dim, x)
  initial_ll <- loglike(y, x, theta[1,], dim, profile=profile)
  tau2[1] <- initial_ll$tau2
  loglike_vec[1] <- initial_ll$loglike
  
  # initial prior
  init_prior <- sample_prior(prior, theta[1,], x, dim)
  # current value
  theta_current <- theta[1,]
  # mcmc 
  for(i in 2:N) {
    for(j in 1:dim) { # theta 
      if(prior=="reference") {
        current_ll <- loglike_vec[i-1] + c(init_prior)
      } else {
        current_ll <- loglike_vec[i-1] + init_prior[j]
      }
      
      # proposed value 
      if(uni) {
        theta_star <- runif(1, min=theta[i-1, j]/u, max=theta[i-1, j]*u)
      } else {
        # another proposal 
        # to prevent theta_star goes to 0, use truncate normal. minimum is 1.490116e-10?
        log_theta_star <- truncnorm::rtruncnorm(1, a=log(g*0.01), mean=log(theta[i-1, j]), sd=proposal_sd)
        theta_star <- exp(log_theta_star)
      }
      
      
      theta_new <- theta_current
      theta_new[j] <- theta_star
      # new loglikelihood 
      ll_tau2 <- loglike(y, x, theta_new, dim, profile=profile)
      # new prior
      new_prior <- sample_prior(prior, theta_new, x, dim)
      if(prior=="reference") {
        new_ll <- ll_tau2$loglike + c(new_prior)
      } else {
        new_ll <- ll_tau2$loglike + new_prior[j]
      }
      # acceptance 
      # with hastings adjustment
      ratio <- new_ll - current_ll - log(theta_star) + log(theta[i-1, j])
      # ratio <- new_ll - current_ll
      if(log(runif(1)) < ratio) { # accept 
        theta[i,] <- theta_new
        current_ll <- new_ll
        theta_current <- theta_new
        loglike_vec[i] <- ll_tau2$loglike # ??????????????
        tau2[i] <- ll_tau2$tau2
      } else { # reject
        theta[i,] <- theta_current
        loglike_vec[i] <- loglike_vec[i-1]
        tau2[i] <- tau2[i-1]
      }
    } # end of j
    init_prior <- sample_prior(prior, theta_current, x, dim)
    # nugget[i] <- g
  } # end of i
  # burn in 
  theta <- theta[-c(1:burnin),]
  tau2 <- tau2[-c(1:burnin)]
  loglike_vec <- loglike_vec[-c(1:burnin)]
  # nugget <- nugget[-c(1:burnin)]
  return(list(y=y, x=x, theta=theta, tau2=tau2, loglike=loglike_vec, g=g, dim=dim))
}


# sample initial value for MCMC 
initial_value <- function(dim, x) {
  if(dim != 1) {
    # standard deviation
    return(apply(x, 2, sd))
  } else {
    # return(rep(sd(x), ncol(x)))
    return(sd(x))
    # return(0.1)
  }
}

# prior 
sample_prior <- function(dist, theta, x=NULL, dim, dist_min=NULL, dist_max=NULL, eps=sqrt(.Machine$double.eps)) {
  if(dist=="gamma") { 
    prior <- dgamma(theta-eps, 1.5, 2.6, log=TRUE)
  } else if(dist=="beta") {
    # reparameterize
    theta <- 1/(1+exp(-theta))
    prior <- dbeta(theta-eps, 1, 1, log=TRUE)
  } else if(dist=="cauchy") {
    prior <- dhcauchy(theta-eps, 1, log=TRUE)
  } else if(dist=="log_normal") {
    prior <- dlnorm(theta-eps, 0, 10, log=TRUE)
  } else if(dist=="inv_gamma") {
    prior <- dinvgamma(theta-eps, 5, 5, log=TRUE)
  } else if(dist=="uniform") {
    prior <- dunif(theta, 3*dist_min, 3*dist_max, log=TRUE) # can be negative infinity - exclude this? 
  } else if(dist=="reference") {
    prior <- jeffreys(x, theta, dim)
  }
  return(prior)
}


jeffreys <- function(x, theta, dim, g=sqrt(.Machine$double.eps)) {
  n <- nrow(x)
  if(dim != 1) {
    k <- (covar.sep(x, d=(theta), g=g))
  } else {
    D <- distance(x)
    k <- exp(-D/theta) + diag(g, n)
  } 
  ki <- solve(k)
  dK_list <- vector("list", dim)
  
  for (i in seq_len(dim)) {
    Di <- distance(x[, i])                   # pairwise distances along dim k
    dK_list[[i]] <- k * (Di / (theta[i]^2))  # elementwise; diag contributes 0 since Dk_ii=0
  }
  
  ki_dK <- lapply(dK_list, function(dK) ki %*% dK)
  
  # t_i = tr(K^{-1} dK_i)
  t <- vapply(ki_dK, function(A) sum(diag(A)), numeric(1))
  
  # S_ij = tr(K^{-1} dK_i K^{-1} dK_j) = sum( (Ki dK_i) * t(Ki dK_j) )
  S <- matrix(0, dim, dim)
  for (i in seq_len(dim)) {
    for (j in i:dim) {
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


prediction <- function(mcmc_sample, xx) {
  x <- mcmc_sample$x
  y <- mcmc_sample$y
  dim <- mcmc_sample$dim
  theta <- matrix(mcmc_sample$theta, ncol=dim)
  tau2 <- mcmc_sample$tau2
  g <- mcmc_sample$g
  N <- nrow(theta)
  n_test <- nrow(xx)
  mu <- matrix(NA, nrow=n_test, ncol=N)
  sigma <- matrix(0, nrow=n_test, ncol=n_test)
  for(i in 1:N) {
    pred <- kriging(y, x, xx, dim, theta[i,], tau2[i], g)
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


kriging <- function(y, x, xx, dim, theta, tau2, g) {
  if(dim != 1) {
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
