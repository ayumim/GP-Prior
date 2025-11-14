# simulation 
setwd("/Users/junoh/Downloads/GP-Prior-main")
source("mcmc_func.R")
source("evaluation.R")
library(matlabr)
library(randtoolbox)
library(lhs)
library(plgp)
library(extraDistr)
library(stats)
library(invgamma)

electro <- function(xx){
  if(is.null(dim(xx))) n <- length(xx) else n <- nrow(xx)
  d1 <- data.frame(xx*4+1, rep(0.02, n)) # scale X to [-1,1]
  write.csv(xx, "/Users/junoh/Downloads/GP-Prior-main/generate_text/temp_to_X.txt", row.names=F)
  write.csv(d1, "/Users/junoh/Downloads/GP-Prior-main/generate_text/temp_to_matlab.txt", row.names=F)
  run_matlab_script("/Users/junoh/Downloads/GP-Prior-main/Solveelectro.m", verbose = FALSE, desktop = FALSE,
                    splash = FALSE, display = FALSE, wait = TRUE, single_thread = FALSE,
                    intern = TRUE)
  d2 <- read.table("/Users/junoh/Downloads/GP-Prior-main/generate_text/temp_to_r.txt", sep = ",")
  out <- matrix(as.numeric(unlist(d2)), nrow = n)
  return(out[,3]) # row-wise output
}

# size of n
d <- 1
n <- 10*d
n.test <- 100*d

nmcmc <- 10000*d
burnin <- nmcmc*0.3

uni <- TRUE
u <- 2

N <- 100 

pb <- txtProgressBar(max = N, style = 3)

result.electro.rmse <- result.electro.crps <- result.electro.coverage <- matrix(NA, N, 6)
colnames(result.electro.rmse) <- colnames(result.electro.crps) <- colnames(result.electro.coverage) <- c("gamma", "beta", "cauchy", "log normal", "inv gamma", "ref")

tic <- proc.time()[3]
for(i in 1:N){
  setTxtProgressBar(pb, i)
  set.seed(i)
  
  x <- randomLHS(n, d)
  y <- electro(x)
  x.test <- randomLHS(n.test, d)
  y.test <- electro(x.test)
  # center and standardize 
  y.mean <- mean(y)
  y.sd <- sd(y)
  y <- (y-y.mean)/y.sd
  y.test <- (y.test - y.mean)/y.sd
  
  
  # gamma 
  gamma.mcmc <- theta_mcmc(y, x, N=nmcmc, burnin=burnin, uni=uni, u=u)
  # prediction 
  gamma.pred <- prediction(gamma.mcmc, x.test)
  # rmse 
  result.electro.rmse[i,1] <- rmse(y.test, gamma.pred$mu_star)
  # crps 
  result.electro.crps[i,1] <- crps(y.test, gamma.pred$mu_star, gamma.pred$sigma_star)
  # coverage 
  result.electro.coverage[i,1] <- coverage(y.test, gamma.pred$mu_star, gamma.pred$sigma_star)
  
  # beta 
  beta.mcmc <- theta_mcmc(y, x, prior="beta", N=nmcmc, burnin=burnin, uni=uni, u=u)
  # prediction
  beta.pred <- prediction(beta.mcmc, x.test)
  # rmse 
  result.electro.rmse[i,2] <- rmse(y.test, beta.pred$mu_star)
  # crps 
  result.electro.crps[i,2] <- crps(y.test, beta.pred$mu_star, beta.pred$sigma_star)
  # coverage 
  result.electro.coverage[i,2] <- coverage(y.test, beta.pred$mu_star, beta.pred$sigma_star)
  
  # cauchy
  cauchy.mcmc <- theta_mcmc(y, x, prior="cauchy", N=nmcmc, burnin=burnin, uni=uni, u=u)
  # prediction 
  cauchy.pred <- prediction(cauchy.mcmc, x.test)
  # rmse 
  result.electro.rmse[i,3] <- rmse(y.test, cauchy.pred$mu_star)
  # crps 
  result.electro.crps[i,3] <- crps(y.test, cauchy.pred$mu_star, cauchy.pred$sigma_star)
  # coverage 
  result.electro.coverage[i,3] <- coverage(y.test, cauchy.pred$mu_star, cauchy.pred$sigma_star)
  
  # log normal
  log.mcmc <- theta_mcmc(y, x, prior="log_normal", N=nmcmc, burnin=burnin, uni=uni, u=u)
  # prediction 
  log.pred <- prediction(log.mcmc, x.test)
  # rmse 
  result.electro.rmse[i,4] <- rmse(y.test, log.pred$mu_star)
  # crps 
  result.electro.crps[i,4] <- crps(y.test, log.pred$mu_star, log.pred$sigma_star)
  # coverage 
  result.electro.coverage[i,4] <- coverage(y.test, log.pred$mu_star, log.pred$sigma_star)
  
  # inv gamma
  inv.mcmc <- theta_mcmc(y, x, prior="inv_gamma", N=nmcmc, burnin=burnin, uni=uni, u=u)
  # prediction
  inv.pred <- prediction(inv.mcmc, x.test)
  # rmse 
  result.electro.rmse[i,5] <- rmse(y.test, inv.pred$mu_star)
  # crps 
  result.electro.crps[i,5] <- crps(y.test, inv.pred$mu_star, inv.pred$sigma_star)
  # coverage 
  result.electro.coverage[i,5] <- coverage(y.test, inv.pred$mu_star, inv.pred$sigma_star)
  
  # reference 
  ref.mcmc <- theta_mcmc(y, x, prior="reference", N=nmcmc, burnin=burnin, uni=uni, u=u)
  # prediction 
  ref.pred <- prediction(ref.mcmc, x.test)
  # rmse 
  result.electro.rmse[i,6] <- rmse(y.test, ref.pred$mu_star)
  # crps 
  result.electro.crps[i,6] <- crps(y.test, ref.pred$mu_star, ref.pred$sigma_star)
  # coverage 
  result.electro.coverage[i,6] <- coverage(y.test, ref.pred$mu_star, ref.pred$sigma_star)
  
  save.image("/Users/junoh/Downloads/GP-Prior-main/Electrostatic comparison_uni_2.RData")
}
close(pb); cat("\n")
toc <- proc.time()[3]

label <- c("gamma", "beta", "cauchy", "log normal", "inv gamma", "ref")
color <- c("#66C2A5FF", "#FC8D62FF", "#BEBADAFF", "#8DD3C7FF", "#FCCDE5FF", "#FFED6FFF")
par(mfrow=c(1,3))
boxplot(result.electro.rmse, names=label, main="RMSE", log="y", col=color)
boxplot(result.electro.crps, names=label, main="CRPS", log="y", col=color)
boxplot(result.electro.coverage, names=label, main="Coverage", col=color)

results <- data.frame(gamma.rmse = result.electro.rmse[,1], beta.rmse = result.electro.rmse[,2], cauchy.rmse = result.electro.rmse[,3], 
                      log.rmse = result.electro.rmse[,4], inv.rmse = result.electro.rmse[,5], ref.rmse = result.electro.rmse[,6],
                      gamma.crps = result.electro.crps[,1], beta.crps = result.electro.crps[,2], cauchy.crps = result.electro.crps[,3], 
                      log.crps = result.electro.crps[,4], inv.crps = result.electro.crps[,5], ref.crps = result.electro.crps[,6],
                      gamma.coverage = result.electro.coverage[,1], beta.coverage = result.electro.coverage[,2], cauchy.coverage = result.electro.coverage[,3], 
                      log.coverage = result.electro.coverage[,4], inv.coverage = result.electro.coverage[,5], ref.coverage = result.electro.coverage[,6])

write.csv(results, "Electrostatic_uni_2.csv", row.names = F)

