# source("CatchModelCode.R")


## a couple models for fitting to catch data

## JAGS model for two runs
catch.model.2comp <- "model{
for(j in 1:N){
  FL[j] ~ dlnorm(mu[j, C[j]], tau)
  C[j] ~ dcat(p[j,1:2])
  p[j,1] <- rho[j]
  p[j,2] <- (1 - rho[j])
  logit(rho[j]) = delta0 + delta1*days.c[j] + delta2*days2.c[j]
  for(i in 1:2){
    mu[j,i] = alpha[i] + beta[i]*days[j]
  }
}

### Priors
## provide the xxx.mu and xxx.tau as data
for(i in 1:2){
  alpha[i] ~ dnorm(mu.alpha[i], tau.alpha[i])
  beta[i] <- exp(lbeta[i])
  lbeta[i] ~ dnorm(mu.lbeta[i], tau.lbeta[i])
}
  delta0 ~ dnorm(mu.delta0, tau.delta0)
  delta1 ~ dnorm(mu.delta1, tau.delta1)
  delta2 ~ dnorm(mu.delta2, tau.delta2)
  tau <- 1/(sigma*sigma)
  sigma ~ dunif(lb.sigma, ub.sigma)
}"



## JAGS model for a generic number of runs (n.races)
catch.model.3comp <- "model{
for(j in 1:N){
  C[j] ~ dcat(p[j,1:n.races])
  FL[j] ~ dlnorm(mu[j, C[j]], tau)
  p[j,1] <- rho[j,1]
  p[j,2] <- rho[j,2] * (1-p[j,1])
  p[j,3] <- 1- p[j,1] - p[j,2]
  
  for(i in 1:3){
    mu[j,i] = alpha[i] + beta[i]*days[j]
  }
  
  for(i in 1:2){
    rho[j,i] = delta0[i] + delta1[i]*days.c[j] + delta2[i]*days2.c[j]
  }
}

### Priors
## provide the xxx.mu and xxx.tau as data
for(i in 1:3){
  alpha[i] ~ dnorm(mu.alpha[i], tau.alpha[i])
  beta[i] <- exp(lbeta[i])
  lbeta[i] ~ dnorm(mu.lbeta[i], tau.lbeta[i])
}
for(i in 1:2){
  delta0[i] ~ dnorm(mu.delta0[i], tau.delta0[i])
  delta1[i] ~ dnorm(mu.delta1[i], tau.delta1[i])
  delta2[i] ~ dnorm(mu.delta2[i], tau.delta2[i])
}
  tau <- 1/(sigma*sigma)
  sigma ~ dunif(lb.sigma, ub.sigma)

}"

