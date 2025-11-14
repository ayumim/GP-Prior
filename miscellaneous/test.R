source("mcmc_func.R")
library(lhs)
# sine 
n <- 10
n.test <- 100

x <- matrix(seq(0, 10, length=n), nrow=n)
y <- sin(x)
x.test <- matrix(seq(0, 10, length=n.test), nrow=n.test)
y.test <- sin(x.test)

# gamma 
gamma.mcmc <- theta_mcmc(y, x, u=2)
# trace plot
plot(gamma.mcmc$theta, type="l")
# prediction 
gamma.pred <- prediction(gamma.mcmc, x.test)

# rmse 
sqrt(mean((y.test-gamma.pred$mu_star)^2))

q1.gamma <- gamma.pred$mu_star + qnorm(0.025, 0, ifelse(is.nan(sqrt(diag(gamma.pred$sigma_star))), 0, sqrt(diag(gamma.pred$sigma_star))))
q2.gamma <- gamma.pred$mu_star + qnorm(0.975, 0, ifelse(is.nan(sqrt(diag(gamma.pred$sigma_star))), 0, sqrt(diag(gamma.pred$sigma_star))))



# beta 
beta.mcmc <- theta_mcmc(y, x, prior="beta", u=2)
# trace plot
plot(beta.mcmc$theta, type="l")
# prediction
beta.pred <- prediction(beta.mcmc, x.test)

# rmse 
sqrt(mean((y.test-beta.pred$mu_star)^2))

q1.beta <- beta.pred$mu_star + qnorm(0.025, 0, ifelse(is.nan(sqrt(diag(beta.pred$sigma_star))), 0, sqrt(diag(beta.pred$sigma_star))))
q2.beta <- beta.pred$mu_star + qnorm(0.975, 0, ifelse(is.nan(sqrt(diag(beta.pred$sigma_star))), 0, sqrt(diag(beta.pred$sigma_star))))
                                     

# cauchy
cauchy.mcmc <- theta_mcmc(y, x, prior="cauchy", u=2)
# trace plot
plot(cauchy.mcmc$theta, type="l")
# prediction 
cauchy.pred <- prediction(cauchy.mcmc, x.test)
# rmse 
sqrt(mean((y.test-cauchy.pred$mu_star)^2))

q1.cau <- cauchy.pred$mu_star + qnorm(0.025, 0, ifelse(is.nan(sqrt(diag(cauchy.pred$sigma_star))), 0, sqrt(diag(cauchy.pred$sigma_star))))
q2.cau <- cauchy.pred$mu_star + qnorm(0.975, 0, ifelse(is.nan(sqrt(diag(cauchy.pred$sigma_star))), 0, sqrt(diag(cauchy.pred$sigma_star))))




# log normal
log.mcmc <- theta_mcmc(y, x, prior="log_normal", u=2)
# trace plot
plot(log.mcmc$theta, type="l")
# prediction 
log.pred <- prediction(log.mcmc, x.test)

# rmse 
sqrt(mean((y.test-log.pred$mu_star)^2))

q1.log <- log.pred$mu_star + qnorm(0.025, 0, ifelse(is.nan(sqrt(diag(log.pred$sigma_star))), 0, sqrt(diag(log.pred$sigma_star))))
q2.log <- log.pred$mu_star + qnorm(0.975, 0, ifelse(is.nan(sqrt(diag(log.pred$sigma_star))), 0, sqrt(diag(log.pred$sigma_star))))



# inv gamma
inv.mcmc <- theta_mcmc(y, x, prior="inv_gamma", u=2)
# trace plot
plot(inv.mcmc$theta, type="l")
# prediction
inv.pred <- prediction(inv.mcmc, x.test)

# rmse 
sqrt(mean((y.test-inv.pred$mu_star)^2))

q1.inv <- inv.pred$mu_star + qnorm(0.025, 0, ifelse(is.nan(sqrt(diag(inv.pred$sigma_star))), 0, sqrt(diag(inv.pred$sigma_star))))
q2.inv <- inv.pred$mu_star + qnorm(0.975, 0, ifelse(is.nan(sqrt(diag(inv.pred$sigma_star))), 0, sqrt(diag(inv.pred$sigma_star))))



# reference 
ref.mcmc <- theta_mcmc(y, x, prior="reference", u=2)
# trace plot
plot(ref.mcmc$theta, type="l")

# prediction 
ref.pred <- prediction(ref.mcmc, x.test)

# rmse 
sqrt(mean((y.test-ref.pred$mu_star)^2))

q1.ref <- ref.pred$mu_star + qnorm(0.025, 0, ifelse(is.nan(sqrt(diag(ref.pred$sigma_star))), 0, sqrt(diag(ref.pred$sigma_star))))
q2.ref <- ref.pred$mu_star + qnorm(0.975, 0, ifelse(is.nan(sqrt(diag(ref.pred$sigma_star))), 0, sqrt(diag(ref.pred$sigma_star))))


# gamma 
plot(x.test, y.test, type="l", xlab="x", ylab="y", ylim=range(q1.gamma, q2.gamma), main="gamma prior")
points(x, y, pch=16)
lines(x.test, gamma.pred$mu_star, col="blue", lty=2)
polygon(c(x.test,rev(x.test)),c(q1.gamma,rev(q2.gamma)),col = rgb(0.7,0.7,0.7,0.5),border=NA)


# beta 
plot(x.test, y.test, type="l", xlab="x", ylab="y", ylim=range(q1.beta, q2.beta), main="beta prior")
points(x, y, pch=16)
lines(x.test, beta.pred$mu_star, col="blue", lty=2)
polygon(c(x.test,rev(x.test)),c(q1.beta,rev(q2.beta)),col = rgb(0.7,0.7,0.7,0.5),border=NA)

# cauchy
plot(x.test, y.test, type="l", xlab="x", ylab="y", ylim=range(q1.cau, q2.cau), main="cauchy prior")
points(x, y, pch=16)
lines(x.test, cauchy.pred$mu_star, col="blue", lty=2)
polygon(c(x.test,rev(x.test)),c(q1.cau,rev(q2.cau)),col = rgb(0.7,0.7,0.7,0.5),border=NA)


# log normal
plot(x.test, y.test, type="l", xlab="x", ylab="y", ylim=range(q1.log, q2.log), main="log normal prior")
points(x, y, pch=16)
lines(x.test, log.pred$mu_star, col="blue", lty=2)
polygon(c(x.test,rev(x.test)),c(q1.log,rev(q2.log)),col = rgb(0.7,0.7,0.7,0.5),border=NA)


# inverse gamma
plot(x.test, y.test, type="l", xlab="x", ylab="y", ylim=range(q1.inv, q2.inv), main="inverse gamma prior")
points(x, y, pch=16)
lines(x.test, inv.pred$mu_star, col="blue", lty=2)
polygon(c(x.test,rev(x.test)),c(q1.inv,rev(q2.inv)),col = rgb(0.7,0.7,0.7,0.5),border=NA)


# reference 
plot(x.test, y.test, type="l", xlab="x", ylab="y", ylim=range(q1.ref, q2.ref), main="reference prior")
points(x, y, pch=16)
lines(x.test, ref.pred$mu_star, col="blue", lty=2)
polygon(c(x.test,rev(x.test)),c(q1.ref,rev(q2.ref)),col = rgb(0.7,0.7,0.7,0.5),border=NA)



# 2 dim 
branin <- function(x, a=1, b=5.1/(4*pi^2), c=5/pi, r=6, s=10, t=1/(8*pi))
{
  x1 <- qunif(x[,1], -5, 10)
  x2 <- qunif(x[,2], 0, 15)
  term1 <- a * (x2 - b*x1^2 + c*x1 - r)^2
  term2 <- s*(1-t)*cos(x1)
  y <- term1 + term2 + s + 5*x1
  return(y)
}

n <- 10
n.test <- 200
dim <- 2

x.all <- randomLHS(n+n.test, dim)
y.all <- branin(x.all)
test <- sample(1:nrow(x.all), n.test)
x.test <- x.all[test, ]
y.test <- y.all[test]
x <- x.all[-test,]
y <- y.all[-test]
y.mean <- mean(y)
y.sd <- sd(y)
y <- (y-y.mean)/y.sd
y.test <- (y.test - y.mean)/y.sd


u <- 1.5
sep <- F

# separable or isotropic
# gamma 
gamma.mcmc <- theta_mcmc(y, x, u=u, sep=sep)
# trace plot
# iso
plot(gamma.mcmc$theta, type="l")
# sep
# plot(gamma.mcmc$theta[,1], type="l")
# plot(gamma.mcmc$theta[,2], type="l")

# prediction 
gamma.pred <- prediction(gamma.mcmc, x.test)

# rmse 
sqrt(mean((y.test-gamma.pred$mu_star)^2))

# beta 
beta.mcmc <- theta_mcmc(y, x, prior="beta", u=u, sep=sep)
# trace plot
# iso 
plot(beta.mcmc$theta, type="l")
# sep
# plot(beta.mcmc$theta[,1], type="l")
# plot(beta.mcmc$theta[,2], type="l")
# prediction
beta.pred <- prediction(beta.mcmc, x.test)

# rmse 
sqrt(mean((y.test-beta.pred$mu_star)^2))


# cauchy
cauchy.mcmc <- theta_mcmc(y, x, prior="cauchy", u=u, sep=sep)

# trace plot
# iso
plot(cauchy.mcmc$theta, type="l")
# sep
# plot(cauchy.mcmc$theta[,1], type="l")
# plot(cauchy.mcmc$theta[,2], type="l")
# prediction 
cauchy.pred <- prediction(cauchy.mcmc, x.test)
# rmse 
sqrt(mean((y.test-cauchy.pred$mu_star)^2))



# log normal
log.mcmc <- theta_mcmc(y, x, prior="log_normal", u=u, sep=sep)
# trace plot
# iso 
plot(log.mcmc$theta, type="l")
# sep
# plot(log.mcmc$theta[,1], type="l")
# plot(log.mcmc$theta[,2], type="l")
# prediction 
log.pred <- prediction(log.mcmc, x.test)

# rmse 
sqrt(mean((y.test-log.pred$mu_star)^2))


# inv gamma
inv.mcmc <- theta_mcmc(y, x, prior="inv_gamma", u=u, sep=sep)
# trace plot
# iso 
plot(inv.mcmc$theta, type="l")
# sep
# plot(inv.mcmc$theta[,1], type="l")
# plot(inv.mcmc$theta[,2], type="l")
# prediction
inv.pred <- prediction(inv.mcmc, x.test)

# rmse 
sqrt(mean((y.test-inv.pred$mu_star)^2))


# reference 
ref.mcmc <- theta_mcmc(y, x, prior="reference", u=u, sep=sep)
# trace plot
# iso 
plot(ref.mcmc$theta, type="l")
# sep
# plot(ref.mcmc$theta[,1], type="l")
# plot(ref.mcmc$theta[,2], type="l")

# prediction 
ref.pred <- prediction(ref.mcmc, x.test)

# rmse 
sqrt(mean((y.test-ref.pred$mu_star)^2))