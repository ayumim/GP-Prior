# performance evaluation funcitons 

# rmse 
rmse <- function(y, mu) {
  return(sqrt(mean((y-mu)^2)))
}

# crps 
crps <- function (y, mu, s2) 
{
  if(is.matrix(s2)) s2 <- diag(s2)
  sigma <- ifelse(is.nan(sqrt(s2)), sqrt(.Machine$double.eps) * 0.000001, sqrt(s2))
  z <- (y - mu)/sigma
  return(mean(sigma * (-(1/sqrt(pi)) + 2 * dnorm(z) + z * (2 * pnorm(z) - 1))))
}

# coverage 
# coverage 
coverage <- function(y, mu, s2){
  if(is.matrix(s2)) s2 <- diag(s2)
  sigma <- ifelse(is.nan(sqrt(s2)), 0, sqrt(s2))
  upper <- mu + 1.96*sigma
  lower <- mu - 1.96*sigma
  count <- mean(y<=upper & y>=lower)
  return(count)
}