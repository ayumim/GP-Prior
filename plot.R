
n <- 10
n.test <- 100
x <- matrix(seq(0, 1, length=n), ncol=1)
x.test <- matrix(seq(0, 1, length=n.test), ncol=1)

y <- hig02(x)
y.test <- hig02(x.test)

u <- 2
proposal_sd <- 0.5
uni <- F

set.seed(100)
# gamma 
gamma.mcmc <- theta_mcmc(y, x, uni=uni, u=u, proposal_sd=proposal_sd)
# prediction 
gamma.pred <- prediction(gamma.mcmc, x.test)

# beta 
beta.mcmc <- theta_mcmc(y, x, prior="beta", uni=uni,u=u, proposal_sd=proposal_sd)
# prediction
beta.pred <- prediction(beta.mcmc, x.test)

# cauchy
cauchy.mcmc <- theta_mcmc(y, x, prior="cauchy", uni=uni, u=u, proposal_sd=proposal_sd)
# prediction 
cauchy.pred <- prediction(cauchy.mcmc, x.test)

# log normal
log.mcmc <- theta_mcmc(y, x, prior="log_normal",  uni=uni, u=u, proposal_sd=proposal_sd)
# prediction 
log.pred <- prediction(log.mcmc, x.test)

# inv gamma
inv.mcmc <- theta_mcmc(y, x, prior="inv_gamma", uni=uni, u=u, proposal_sd=proposal_sd)
# prediction
inv.pred <- prediction(inv.mcmc, x.test)

# reference 
ref.mcmc <- theta_mcmc(y, x, prior="reference", uni=uni, u=u, proposal_sd=proposal_sd)
# prediction 
ref.pred <- prediction(ref.mcmc, x.test)


par(mfrow=c(1,1))
library(colorspace)
color = qualitative_hcl(6, palette = "Set 2")
# color <- c("#0074D9", "#B10DC9", "#85144b", "#FF4136", "#FF851B", "#FFE93F")
label <- c("Actual", "Invese Gamma", "Beta", "Half-Cauchy", "Gamma", "Log Normal", "Jeffreys")
plot(x.test, y.test, type="l", lwd=3, xlab="x", ylab="y", cex.axis=1.4, cex.lab=1.4)
points(x, y, pch=16, cex=1.4)
lines(x.test, inv.pred$mu_star, col=color[1], lty=6, lwd=6.5)
lines(x.test, beta.pred$mu_star, col=color[2], lty=3, lwd=7.7)
lines(x.test, cauchy.pred$mu_star, col=color[3], lty=4, lwd=7.7)
lines(x.test, gamma.pred$mu_star, col=color[4], lty=2, lwd=7.5)
lines(x.test, log.pred$mu_star, col=color[5], lty=5, lwd=6)
lines(x.test, ref.pred$mu_star, col=color[6], lty=7, lwd=4)
legend("topright", col=c("black",color), lwd=5, lty=c(1:7), legend=label, cex=1.5)

par(mfrow=c(2,3))
plot(inv.mcmc$theta, type="l", ylab=expression(theta), xlab="Iteration", main="Inverse Gamma", cex.axis=1.5, cex.lab=1.5, cex.main=1.4)
plot(beta.mcmc$theta, type="l", ylab=expression(theta), xlab="Iteration", main="Beta", cex.axis=1.5, cex.lab=1.5, cex.main=1.4)
plot(cauchy.mcmc$theta, type="l", ylab=expression(theta), xlab="Iteration", main="Half-Cauchy", cex.axis=1.5, cex.lab=1.5, cex.main=1.4)
plot(gamma.mcmc$theta, type="l", ylab=expression(theta), xlab="Iteration", main="Gamma", cex.axis=1.5, cex.lab=1.5, cex.main=1.4)
plot(log.mcmc$theta, type="l", ylab=expression(theta), xlab="Iteration", main="Log Normal", cex.axis=1.5, cex.lab=1.5, cex.main=1.4)
plot(ref.mcmc$theta, type="l", ylab=expression(theta), xlab="Iteration", main="Jeffreys", cex.axis=1.5, cex.lab=1.5, cex.main=1.4)

