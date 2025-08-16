# mcmc 
library(extraDistr) # for dhcauchy
library(stats) # for dlnorm
library(invgamma) # for dinvgamma

loglike <- function(y, x, theta, dim, profile=TRUE, mu=FALSE,g=sqrt(.Machine$double.eps)) {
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
    ll <- - (1/2)*(ldetk) - n/2*(0.5*quad)
    # solve for scale 
    tau2 <- c(quad)/(n-2)
  }
  return(list(loglike=c(ll), tau2=tau2))
}


# scale_param <- function(y, x, theta, dim, mu=FALSE, g=sqrt(.Machine$double.eps)) {
#   n <- length(y)
#   if(dim != 1) {
#     k <- (covar.sep(x, d=(theta), g=g))
#   } else {
#     D <- distance(x)
#     k <- (exp(-D/theta)) + diag(g, n)
#   }
#   ki <- solve(k)  
#     
#   if(mu) {
#     one <- rep(1, n)
#     mu_val <- c(t(one) %*% ki %*% y / t(one) %*% ki %*% one)
#     scale <- c((t(y-mu_val) %*% ki %*% (y-mu_val)) / n)
#     return(list(scale=scale, mu=mu_val))
#   } else {
#     scale <- c((t(y) %*% ki %*% y) / n)
#     return(list(scale = scale))
#   }
# }

# mcmc
theta_mcmc <- function(y, x, N, prior="gamma", sep=TRUE, profile=TRUE, g=sqrt(.Machine$double.eps), u=1.2) {
  n <- length(y)
  if(sep) {
    dim <- 1
  } else {
    dim <- ncol(x)
  }
  # store results 
  # lengthscale
  theta <- matrix(NA, nrow=N, ncol=dim)
  tau2 <- c()
  loglike_vec <- c()
  # should I have g? 
  nugget <- c()
  nugget[1] <- g
  # initial value
  theta[1,] <- initial_value(dim, x)
  initial_ll <- loglike(y, x, theta[1,], dim, profile=profile)
  tau2[1] <- initial_ll$tau2
  loglike_vec[1] <- initial_ll$loglike
  
  
  current_ll <- loglike_vec[1] + sample_prior()
  theta_current <- theta[1,]
  # mcmc 
  for(i in 2:N) {
    for(j in 1:dim) { # theta 
      if(prior=="uniform") {
        dist_min <- min(dist(x[,j], method = "manhattan"))
        dist_max <- max(dist(x[,j], method = "manhattan"))
      }
      # proposed value (u=1.2)
      theta_star <- runif(1, min=theta[i-1, j]/u, max=theta[i-1, j]*u)
      theta_new <- theta_current
      theta_new[j] <- theta_star
      # new loglikelihood 
      new_ll <- loglike(y, x, theta_new, dim, profile=profile)
      
      # blah blah 
    } # end of j
  } # end of i

}


# sample initial value for MCMC 
initial_value <- function(dim, x) {
  if(dim != 1) {
    # standard deviation
    return(apply(x, 2, sd))
  }
  else {
    return(sum(apply(x, 2, sd)))
  }
}

# prior 
sample_prior <- function(dist, theta, dist_min=NULL, dist_max=NULL) {
  if(dist=="gamma") { # deepgp
    prior <- dgamma(theta, 1.5, 2.6, log=TRUE)
  } else if(dist=="beta") {
    prior <- dbeta(theta, 1, 1, log=TRUE)
  } else if(dist=="cauchy") {
    prior <- dhcauchy(theta, 1, log=TRUE)
  } else if(dist=="log_normal") {
    prior <- dlnorm(theta, 0, 10, log=TRUE)
  } else if(dist=="inv_gamma") {
    prior <- dinvgamma(theta, 5, 5, log=TRUE)
  } else if(dist=="uniform") {
    prior <- dunif(theta, 3*dist_min, 3*dist_max, log=TRUE) # can be negative infinity - exclude this? 
  } else if(dist=="reference") {
    prior <- 
  }
}