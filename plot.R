
n <- 10
n.test <- 100
x <- matrix(seq(0, 1, length=n), ncol=1)
x.test <- matrix(seq(0, 1, length=n.test), ncol=1)

y <- grlee12(x)
y.test <- grlee12(x.test)

color <- c("#0074D9", "#B10DC9", "#85144b", "#FF4136", "#FF851B", "#FFED6FFF")
label <- c("actual", "gamma", "beta", "cauchy", "log normal", "inv gamma", "jeffrey")
plot(x.test, y.test, type="l", lwd=2, xlab="x", ylab="y")
points(x, y, pch=16)
lines(x.test, gamma.pred$mu_star, col=color[1], lty=2, lwd=2.3)
lines(x.test, beta.pred$mu_star, col=color[2], lty=3, lwd=2.3)
lines(x.test, cauchy.pred$mu_star, col=color[3], lty=4, lwd=2.3)
lines(x.test, log.pred$mu_star, col=color[4], lty=5, lwd=2.3)
lines(x.test, inv.pred$mu_star, col=color[5], lty=6, lwd=2.3)
lines(x.test, ref.pred$mu_star, col=color[6], lty=7, lwd=2.3)
legend("topright", col=c("black",color), lwd=1.6, lty=c(1:7), legend=label)

par(mfrow=c(2,3))
plot(gamma.mcmc$theta, type="l", ylab="", xlab=expression(theta), main="Gamma")
plot(beta.mcmc$theta, type="l", ylab="", xlab=expression(theta), main="Beta")
plot(cauchy.mcmc$theta, type="l", ylab="", xlab=expression(theta), main="Cauchy")
plot(log.mcmc$theta, type="l", ylab="", xlab=expression(theta), main="Log Normal")
plot(inv.mcmc$theta, type="l", ylab="", xlab=expression(theta), main="Inverse Gamma")
plot(ref.mcmc$theta, type="l", ylab="", xlab=expression(theta), main="Jeffrey")

