# simulation 

source("mcmc_func.R")
source("evaluation.R")
source("sim_functions.R")
library(lhs)
library(foreach)
library(doParallel)



d <- 1
# size of n
n <- d*10
n.test <- d*100

nmcmc <- 10000*d
burnin <- nmcmc*0.3

N <- 100 # ? more? 

cl <- makeCluster(18)
registerDoParallel(cl) 

tic <- proc.time()[3]
allresults <- foreach(i=1:N, .packages=c("lhs", "plgp", "extraDistr", "stats", "invgamma")) %dopar% {
  set.seed(i)
  
  x <- randomLHS(n, d)
  y <- hig02(x)
  x.test <- randomLHS(n.test, d)
  y.test <- hig02(x.test)
  # center and standardize 
  y.mean <- mean(y)
  y.sd <- sd(y)
  y <- (y-y.mean)/y.sd
  y.test <- (y.test - y.mean)/y.sd
  
  results <- data.frame(gamma.rmse = NA, beta.rmse = NA, cauchy.rmse = NA, log.rmse = NA, inv.rmse = NA, ref.rmse = NA,
                        gamma.crps = NA, beta.crps = NA, cauchy.crps = NA, log.crps = NA, inv.crps = NA, ref.crps = NA,
                        gamma.coverage = NA, beta.coverage = NA, cauchy.coverage = NA, log.coverage = NA, inv.coverage = NA, ref.coverage = NA)
  # u
  # u <- 1.5 # ???????
  
  # gamma 
  gamma.mcmc <- theta_mcmc(y, x, N=nmcmc, burnin=burnin, uni=T, u=2)
  # prediction 
  gamma.pred <- prediction(gamma.mcmc, x.test)
  # rmse 
  results$gamma.rmse <- rmse(y.test, gamma.pred$mu_star)
  # crps 
  results$gamma.crps <- crps(y.test, gamma.pred$mu_star, gamma.pred$sigma_star)
  # coverage 
  results$gamma.coverage <- coverage(y.test, gamma.pred$mu_star, gamma.pred$sigma_star)

  # beta 
  beta.mcmc <- theta_mcmc(y, x, prior="beta", N=nmcmc, burnin=burnin, uni=T, u=2)
  # prediction
  beta.pred <- prediction(beta.mcmc, x.test)
  # rmse 
  results$beta.rmse <- rmse(y.test, beta.pred$mu_star)
  # crps 
  results$beta.crps <- crps(y.test, beta.pred$mu_star, beta.pred$sigma_star)
  # coverage 
  results$beta.coverage <- coverage(y.test, beta.pred$mu_star, beta.pred$sigma_star)
  
  # cauchy
  cauchy.mcmc <- theta_mcmc(y, x, prior="cauchy", N=nmcmc, burnin=burnin, uni=T, u=2)
  # prediction 
  cauchy.pred <- prediction(cauchy.mcmc, x.test)
  # rmse 
  results$cauchy.rmse <- rmse(y.test, cauchy.pred$mu_star)
  # crps 
  results$cauchy.crps <- crps(y.test, cauchy.pred$mu_star, cauchy.pred$sigma_star)
  # coverage 
  results$cauchy.coverage <- coverage(y.test, cauchy.pred$mu_star, cauchy.pred$sigma_star)
  
  # log normal
  log.mcmc <- theta_mcmc(y, x, prior="log_normal", N=nmcmc, burnin=burnin, uni=T, u=2)
  # prediction 
  log.pred <- prediction(log.mcmc, x.test)
  # rmse 
  results$log.rmse <- rmse(y.test, log.pred$mu_star)
  # crps 
  results$log.crps <- crps(y.test, log.pred$mu_star, log.pred$sigma_star)
  # coverage 
  results$log.coverage <- coverage(y.test, log.pred$mu_star, log.pred$sigma_star)
  
  # inv gamma
  inv.mcmc <- theta_mcmc(y, x, prior="inv_gamma", N=nmcmc, burnin=burnin, uni=T, u=2)
  # prediction
  inv.pred <- prediction(inv.mcmc, x.test)
  # rmse 
  results$inv.rmse <- rmse(y.test, inv.pred$mu_star)
  # crps 
  results$inv.crps <- crps(y.test, inv.pred$mu_star, inv.pred$sigma_star)
  # coverage 
  results$inv.coverage <- coverage(y.test, inv.pred$mu_star, inv.pred$sigma_star)
  
  # reference 
  ref.mcmc <- theta_mcmc(y, x, prior="reference", N=nmcmc, burnin=burnin, uni=T, u=2)
  # prediction 
  ref.pred <- prediction(ref.mcmc, x.test)
  # rmse 
  results$ref.rmse <- rmse(y.test, ref.pred$mu_star)
  # crps 
  results$ref.crps <- crps(y.test, ref.pred$mu_star, ref.pred$sigma_star)
  # coverage 
  results$ref.coverage <- coverage(y.test, ref.pred$mu_star, ref.pred$sigma_star)
  
  return(results)
}

toc <- proc.time()[3]
stopCluster(cl)


# unlist 
results <- as.data.frame(t(sapply(allresults, function(allresults){
  unlist(allresults)
})))

# library(RColorBrewer)
# 
# library(paletteer)
# paletteer_d("RColorBrewer::Set2")
label <- c("gamma", "beta", "cauchy", "log normal", "inv gamma", "ref")
color <- c("#66C2A5FF", "#FC8D62FF", "#BEBADAFF", "#377EB8FF", "#FCCDE5FF", "#FFED6FFF")
par(mfrow=c(1,3))
boxplot(results$gamma.rmse, results$beta.rmse, results$cauchy.rmse, results$log.rmse, results$inv.rmse, results$ref.rmse,
        names=label, main="RMSE", log="y", col=color)
boxplot(results$gamma.crps, results$beta.crps, results$cauchy.crps, results$log.crps, results$inv.crps, results$ref.crps,
        names=label, main="CRPS", log="y", col=color)

boxplot(results$gamma.coverage, results$beta.coverage, results$cauchy.coverage, results$log.coverage, results$inv.coverage, results$ref.coverage,
        names=label, main="Coverage", col=color)

write.csv(results, "higdon_u=2.csv", row.names = F)
