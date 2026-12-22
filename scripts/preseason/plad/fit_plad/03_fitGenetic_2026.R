# source("fitGenetic_2026.R")

## Nov 2026

## script to fit genetic data at a site
### Fit all data on first pass


## genetic data and fits

library(ggplot2)
library(runjags)
library(parallel)
library(loo)
library(coda)
library(bayesplot)


#####--------------
### Site specific fits and plots
####--------------
all_sites <- unique(data3$site)

## those sites that just have spring and fall
sites_2comp <- all_sites[c(2:4,6,8:10)]
sites_3comp <- all_sites[c(1,5,7,11)]


## some pre-processing of variables useful for the analysis

# create a standardized time variable for estimation and prediction
days.mean <- 245
days.sd <- 55

days.for.pred <- seq(130, 350, by = 10)
pred.data <- (days.for.pred - days.mean)/days.sd
pred.data2 <- pred.data*pred.data

for(kk in 1:length(sites_2comp) ){
  site.name <- sites_2comp[kk]

# for testing:
# site.name <- "CLR"


# Pull out the site data 
data3.mod <- subset(data3, site == site.name )


## --------------------------
## Fitting
## --------------------------

ggplot(data3.mod, aes(days, fork_length_mm)) +
  geom_point(aes(colour = factor(final_run_designation)), alpha = 0.7) +
  scale_color_manual(values=c( "tomato3","gray33", "steelblue3") ) +
  facet_wrap(vars(brood_year), nrow = 2, ncol = 3) + 
  labs(color = "Run type", y = "Fork Length (mm)", x = "Days since 7/1") +
  guides(alpha ="none")
ggsave(filename = paste("figures/Data_", site.name, ".png", sep = ''), width = 6, height = 6)

#data.mod <- data3.mod

n.race <- max(data3.mod$race)
#n.site <- max(data3$Site.Ind)
n.year <- max(data3.mod$year)

days.data <- (data3.mod$days - days.mean)/days.sd
days.data.sq <- days.data*days.data


##### Code if modeling more than 1 site at a time
# #create a site vector for fitting
# site.vector <- unique(data.mod$Site)
# data.mod$SiteNum <- rep(0, length = dim(data.mod)[1])
# for(j in 1:length(site.vector)){
#   data.mod$SiteNum[which(data.mod$Site == site.vector[j])] <- j
# }


### Fit site data
source("JAGS_Site_Code.R")

nsamples <- 15000
nt <- 15
nb <- 3000
nc <- 3


ncores <- 3 #detectCores() - 1
cl <- makeCluster(ncores)


#### ------------- Fit each site - 

f_data <- list(N = length(data3.mod$fork_length_mm), y = as.numeric(data3.mod$fork_length_mm),  days = as.numeric(data3.mod$days), n.race = n.race,  R.obs = as.numeric(data3.mod$race), days_c = days.data, days2_c = days.data.sq, R = as.numeric(data3.mod$race) )

f_inits <- function() list(beta = rnorm(n.race, 3, 1.8), sigma = runif(1,0,0.5), lgamma = runif(n.race,-6,-5), delta0 = rnorm(n.race - 1, 0, 3), delta1 = rnorm(n.race - 1, 0, 3), delta2 = rnorm(n.race - 1, 0, 3) )

f_params <- c( "beta","sigma", "lgamma", "delta0", "delta1", "delta2")# "LogLik")

f_fit<- run.jags(data = f_data, inits = f_inits, monitor = f_params, model = single.site.2comp, n.chains = nc, thin = nt, sample = nsamples, burnin = nb,cl=cl, adapt = 2000, method  ="rjparallel") # method = "rjags", adapt = 2000 )

saveRDS(f_fit, file = paste("fits/fit_", site.name, ".rds" , sep = '') )

stopCluster(cl) 


### ------------- Plotting up the results of the model fits ---------

## Model 1 - treats all sites as the same, and fits different relationships for each race:
f_mcmc <- as.mcmc(f_fit)
#plot(f_mcmc)

## Posterior estimates for the parameters
mcmc_areas(
  f_mcmc,   
  pars = colnames(f_mcmc),prob = 0.90)  
  #pars = colnames(f_mcmc)[which(grepl("beta", colnames(f_mcmc) ) == TRUE)],     # make a plot for the theta parameter
  #prob = 0.90)           # shade the central 90%
ggsave(paste("fits/post_fit_", site.name, ".png", sep = ''), bg = "white" )

## mcmc_areas_ridges() may also be useful for hierarchical models


### some additional posterior plotting for specific parameters - if desired:
# 
# mcmc_areas(
#   f_mcmc,            
#   pars = colnames(f_mcmc)[which(grepl("lgamma", colnames(f_mcmc) ) == TRUE)],     # make a plot for the theta parameter
#   prob = 0.90)           # shade the central 90%
# ggsave("figures/model1_lgamma.png")
# 
# mcmc_areas(
#   f_mcmc,            
#   pars = colnames(f_mcmc)[which(grepl("delta", colnames(f_mcmc) ) == TRUE)],     # make a plot for the theta parameter
#   prob = 0.90)           # shade the central 90%
# ggsave("figures/model1_delta.png")

######
## Plot the model predictions and observed data using growth curves
######

source("plotPrediction2Comp.R")


 } #end for kk sites in sites_2comp


######## -------------  3 Component Model Fits  -------------

for(jj in 1:length(sites_3comp) ){
  site.name <- sites_2comp[jj]
  
# Pull out the site data 
data3.mod <- subset(data3, site == site.name )


## --------------------------
## Fitting
## --------------------------

ggplot(data3.mod, aes(days, fork_length_mm)) +
  geom_point(aes(colour = factor(final_run_designation)), alpha = 0.7) +
  scale_color_manual(values=c( "tomato3","gray33", "steelblue3") ) +
  facet_wrap(vars(brood_year), nrow = 2, ncol = 3) + 
  labs(color = "Run type", y = "Fork Length (mm)", x = "Days since 7/1") +
  guides(alpha ="none")
ggsave(filename = paste("figures/Data_", site.name, ".png", sep = ''), width = 6, height = 6)

#data.mod <- data3.mod

n.race <- max(data3.mod$race)
#n.site <- max(data3$Site.Ind)
n.year <- max(data3.mod$year)

days.data <- (data3.mod$days - days.mean)/days.sd
days.data.sq <- days.data*days.data

##### Code if modeling more than 1 site at a time
# #create a site vector for fitting
# site.vector <- unique(data.mod$Site)
# data.mod$SiteNum <- rep(0, length = dim(data.mod)[1])
# for(j in 1:length(site.vector)){
#   data.mod$SiteNum[which(data.mod$Site == site.vector[j])] <- j
# }

nsamples <- 15000
nt <- 15
nb <- 3000
nc <- 3


ncores <- 3 #detectCores() - 1
cl <- makeCluster(ncores)

#### ------------- Fit each site - 

f_data <- list(N = length(data3.mod$fork_length_mm), y = as.numeric(data3.mod$fork_length_mm),  days = as.numeric(data3.mod$days), n.race = n.race,  R.obs = as.numeric(data3.mod$race), days_c = days.data, days2_c = days.data.sq, R = as.numeric(data3.mod$race) )

f_inits <- function() list(beta = rnorm(n.race, 3, 1.8), sigma = runif(1,0,0.5), lgamma = runif(n.race,-6,-5), delta0 = rnorm(n.race - 1, 0, 3), delta1 = rnorm(n.race - 1, 0, 3), delta2 = rnorm(n.race - 1, 0, 3) )

f_params <- c( "beta","sigma", "lgamma", "delta0", "delta1", "delta2")# "LogLik")

f_fit<- run.jags(data = f_data, inits = f_inits, monitor = f_params, model = single.site.3comp, n.chains = nc, thin = nt, sample = nsamples, burnin = nb,cl=cl, adapt = 2000, method  ="rjparallel") # method = "rjags", adapt = 2000 )

saveRDS(f_fit, file = paste("fits/fit_", site.name, ".rds" , sep = '') )

stopCluster(cl) 


### ------------- Plotting up the results of the model fits ---------

## Model 1 - treats all sites as the same, and fits different relationships for each race:
f_mcmc <- as.mcmc(f_fit)
#plot(f_mcmc)

## Posterior estimates for the parameters
mcmc_areas(
  f_mcmc,   
  pars = colnames(f_mcmc),prob = 0.90)  
#pars = colnames(f_mcmc)[which(grepl("beta", colnames(f_mcmc) ) == TRUE)],     # make a plot for the theta parameter
#prob = 0.90)           # shade the central 90%
ggsave(paste("fits/post_fit_", site.name, ".png", sep = ''), bg = "white" )


source("plotPrediction3Comp.R")

} #end 3 component sites


