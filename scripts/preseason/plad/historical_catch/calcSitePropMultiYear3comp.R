# source("calcSitePropMultiYear3comp.R)

## script to fit catch data for multiple years
## for each year - 
## 1) provide estimates of SR by Julian week
## 2) save posterior estimates of PLAD params after fitting to catch

library(tidyverse)
library(coda)
library(runjags)
library(parallel)

###########
#### Preliminaries
###########


## Set the fry size (mm)
fry.size.value <- 45


## load catch data if needed
  remotes::install_github("SRJPE/SRJPEdata")

  
## read in the years and sites for the analysis
  
#### Runs for specific sites
# sites_years <- read.table("data/rst_catch_PLAD_ubc_lcc.csv", sep = ',', header = TRUE)
  sites_years <- read.table("data/years_to_include_rst_data_genetic_sites.csv", sep = ',', header = TRUE)
  
#R choking on this file - 
#read.table("data/rst_catch_filtered_for_PLAD_site_years.csv", sep = ',', header = TRUE)
all.sites <- unique(sites_years$site)

sites_vec <-  "tisdale" #"knights landing" 

#check if directories exist under figures and predictions and if not create them
for(s in 1:length(sites_vec)){
  dir.create(paste("figures/", sites_vec[s], sep = ''), showWarnings = FALSE)
  dir.create(paste("predictions/", sites_vec[s], sep = ''), showWarnings = FALSE)
  dir.create(paste("catchModels/", sites_vec[s], sep = ''), showWarnings = FALSE)
}

#### Set up the site info to fit to the catch data
source("CatchModelCode.R")

#### Function to convert calendar Julian week to the appropriate day for the PLAD model
calc.catch.day <- function(julian.week){
  out <-  ifelse(julian.week >= 27, (julian.week - 27)*7 + 3, 185 + (julian.week - 1)*7 + 3)
  return(out)
}

## center day values for the proportions
days.mean <- 245
days.sd <- 55


##### Function to calculate the spring run proportion given posterior distributions on the PLAD model parameters

pred.out2 <- function(new.day, fry.size, alphas, betas, sigmas, delta0, delta1, delta2){
  n.sims <- dim(betas)[1]
  n.races <- dim(betas)[2]
  colNames <- c("Spring","Fall") 
  
  days1 <- (new.day - days.mean)/days.sd
  days2 <- days1 * days1
  # calculate the proportions for the date - 
  rho <- matrix(nrow = n.sims, ncol = (n.races-1) )
  p <- matrix(nrow = n.sims, ncol = n.races)
  
  rho <- plogis(delta0 + delta1*days1 + delta2*days2)
  p[,1] <- rho
  p[,2] <- 1-rho
  
  #calculate prob of size given size and day
  piFry <- piSmolt <- matrix(nrow = n.sims, ncol = n.races)
  mean.fl <-  matrix(nrow = n.sims, ncol = n.races)
  for(i in 1:2){
    mean.fl[,i] <- alphas[,i] + betas[,i]*new.day #- sigmas^2/2
    #like[,i]<- props[,i]*dnorm(log(new.size), mean = mean.fl[,i] , sd = sigmas)
    #like[,i] <- p[,i]*dlnorm(new.size, mean = mean.fl[,i], sd = sigmas)
    piFry[,i] <- p[,i] *plnorm(fry.size, mean.fl[,i], sdlog = sigmas, lower.tail = TRUE)
    piSmolt[,i] <- p[,i] *plnorm(fry.size, mean.fl[,i], sdlog = sigmas, lower.tail = FALSE)
  }
  p.fry.sr <- piFry[,1]/rowSums(piFry)
  p.smolt.sr <- piSmolt[,1]/rowSums(piSmolt)
  
  
  return(list(p.total = p[,1], p.fry.sr = p.fry.sr, p.smolt.sr = p.smolt.sr) )
}


pred.out3 <- function(new.day, fry.size, alphas, betas, sigmas, delta0, delta1, delta2){
  n.sims <- dim(betas)[1]
  n.races <- dim(betas)[2]
  colNames <- c("Spring","Fall", "Winter") 
  
  days1 <- (new.day - days.mean)/days.sd
  days2 <- days1 * days1
  # calculate the proportions for the date - 
  rho <- matrix(nrow = n.sims, ncol = (n.races-1) )
  p <- matrix(nrow = n.sims, ncol = n.races)
  
  for(j in 1:(n.races - 1)){
  rho[,j] <- plogis(delta0[,j] + delta1[,j]*days1 + delta2[,j]*days2)
  }
  
  p[,1] <- rho[,1]
  p[,2] <- (1-p[,1])*rho[,2]
  p[,3] <- 1 - p[,1] - p[,2]
  
  #calculate prob of size given size and day
  piFry <- piSmolt <- matrix(nrow = n.sims, ncol = n.races)
  mean.fl <-  matrix(nrow = n.sims, ncol = n.races)
  for(i in 1:3){
    mean.fl[,i] <- alphas[,i] + betas[,i]*new.day #- sigmas^2/2
    piFry[,i] <- p[,i] *plnorm(fry.size, mean.fl[,i], sdlog = sigmas, lower.tail = TRUE)
    piSmolt[,i] <- p[,i] *plnorm(fry.size, mean.fl[,i], sdlog = sigmas, lower.tail = FALSE)
  }
  p.fry.sr <- piFry[,1]/rowSums(piFry)
  p.smolt.sr <- piSmolt[,1]/rowSums(piSmolt)
  
  
  return(list(p.total = p[,1], p.fry.sr = p.fry.sr, p.smolt.sr = p.smolt.sr) )
}


#### Function to plot catch and the proportions of each run - uses point estimate of the posterior

plot.catch.comp2 <- function(catch, new.day, julian.wk, alphas, betas, sigmas, delta0, delta1, delta2 ){
  n.races <- 2 #dim(betas)[2]
  colNames <- c("Spring","Fall") 
  col.vals <- c(1,2)
  
  ## process the catch data
  new.breaks <- seq(1,260, by = 5)
  h.all <- hist(catch, border = "green", col=NA, breaks = new.breaks, main = paste("Julian week ", julian.wk) ,prob = TRUE , xlab = "Fork Length")
  
  days1 <- (new.day - days.mean)/days.sd
  days2 <- days1 * days1
  # calculate the proportions for the date - 
  rho <- matrix(nrow = 1, ncol = (n.races-1) )
  p <- matrix(nrow = 1, ncol = n.races)
  
  rho <- plogis(delta0 + delta1*days1 + delta2*days2)
  p[1] <- rho
  p[2] <- 1-rho
  
  
  #calculate prob of size given size and day
  piFry <- piSmolt <- matrix(nrow = 1, ncol = n.races)
  mean.fl <-  matrix(nrow = 1, ncol = n.races)
  #like <- matrix(nrow = length(new.size), ncol = n.races)
  for(i in 1:n.races){
    mean.fl[i] <- alphas[i] + betas[i]*new.day #- sigmas^2/2
    lines(h.all$mids, p[i]*dlnorm(h.all$mids, meanlog = mean.fl[i], sdlog = sigmas ), col = col.vals[i], lwd = 1)
    #like[,i]<- props[,i]*dnorm(log(new.size), mean = mean.fl[,i] , sd = sigmas)
    #like[,i] <- p[,i]*dlnorm(new.size, mean = mean.fl[,i], sd = sigmas)
    #piFry[,i] <- p[,i] *plnorm(fry.size, mean.fl[,i], sdlog = sigmas, lower.tail = TRUE)
    #piSmolt[,i] <- p[,i] *plnorm(fry.size, mean.fl[,i], sdlog = sigmas, lower.tail = FALSE)
  }
  lines(h.all$mids, p[1]*dlnorm(h.all$mids, meanlog = mean.fl[1], sdlog = sigmas ) + p[2]*dlnorm(h.all$mids, meanlog = mean.fl[2], sdlog = sigmas ), lwd = 2, col = "darkgray", lty = 2)

}

plot.catch.comp3 <- function(catch, new.day, julian.wk, alphas, betas, sigmas, delta0, delta1, delta2 ){
  n.races <- 3 #dim(betas)[2]
  colNames <- c("Spring","Fall", "Winter") 
  col.vals <- c(1,2,4)
  
  ## process the catch data
  new.breaks <- seq(1,260, by = 5)
  h.all <- hist(catch, border = "green", col=NA, breaks = new.breaks, main = paste("Julian week ", julian.wk) ,prob = TRUE , xlab = "Fork Length")
  
  days1 <- (new.day - days.mean)/days.sd
  days2 <- days1 * days1
  # calculate the proportions for the date - 
  rho <- matrix(nrow = n.sims, ncol = (n.races-1) )
  p <- matrix(nrow = n.sims, ncol = n.races)
  
  rho <- plogis(delta0 + delta1*days1 + delta2*days2)
  p[,1] <- rho[1]
  p[,2] <- (1-p[,1])*rho[2]
  p[,3] <- 1 - p[,1] - p[,2]
  
  #calculate prob of size given size and day
  piFry <- piSmolt <- matrix(nrow = 1, ncol = n.races)
  mean.fl <-  matrix(nrow = 1, ncol = n.races)
  #like <- matrix(nrow = length(new.size), ncol = n.races)
  for(i in 1:n.races){
    mean.fl[i] <- alphas[i] + betas[i]*new.day #- sigmas^2/2
    lines(h.all$mids, p[i]*dlnorm(h.all$mids, meanlog = mean.fl[i], sdlog = sigmas ), col = col.vals[i], lwd = 1)
    #like[,i]<- props[,i]*dnorm(log(new.size), mean = mean.fl[,i] , sd = sigmas)
    #like[,i] <- p[,i]*dlnorm(new.size, mean = mean.fl[,i], sd = sigmas)
    #piFry[,i] <- p[,i] *plnorm(fry.size, mean.fl[,i], sdlog = sigmas, lower.tail = TRUE)
    #piSmolt[,i] <- p[,i] *plnorm(fry.size, mean.fl[,i], sdlog = sigmas, lower.tail = FALSE)
  }
  lines(h.all$mids, p[1]*dlnorm(h.all$mids, meanlog = mean.fl[1], sdlog = sigmas ) + p[2]*dlnorm(h.all$mids, meanlog = mean.fl[2]) +  p[3]*dlnorm(h.all$mids, meanlog = mean.fl[3], sdlog = sigmas ), lwd = 2, col = "darkgray", lty = 2)
  
}



## ***************
#### For loop across sites and years to calculate the proportion of SR
for(j in 1:length(sites_vec)){
  catch_run_year <- subset(sites_years, site == sites_vec[j], run_year)[,1]
  site.name <- sites_vec[j]
  
  site.catch <- subset(SRJPEdata::rst_catch, site == site.name) 
  
    # this is a different database that has catch binned by site
    #subset(SRJPEdata::weekly_juvenile_abundance_catch_data, site == site.name) 
  
  #### Model fits for the site
  
  ## Growth rate models
  site.mod <- readRDS(paste("data/models/sites/fitH_", site.name, sep='' ) )
  fit.samples <- combine.mcmc(site.mod, return.samples = 3000)
  fit.matrix <- as.matrix(fit.samples)
  par.names <- colnames(fit.samples)
  ## Probability of being present
  cat.mod <- readRDS(paste("data/models/sites/fitC_", site.name, sep='' ) )
  cat.samples <- combine.mcmc(cat.mod, return.samples = 3000)
  cat.matrix <- as.matrix(cat.samples)
  cat.names <- colnames(cat.samples)
  
  ###### Priors on the parameters
  alpha.ind <- which( regexpr( "mu_beta", text = par.names) > 0)
  mu.alpha <- summary(site.mod)[alpha.ind,4]
  sd.alpha <- summary(site.mod)[alpha.ind,5]
  tau.alpha <- 1/(sd.alpha*sd.alpha)
  
  sigma.ind <- which( par.names=="sigma") 
  mu.sigma <- summary(site.mod)[sigma.ind,4]
  sd.sigma <- summary(site.mod)[sigma.ind,5]
  lb.sigma <- mu.sigma - 2.0*sd.sigma
  ub.sigma <- mu.sigma + 2.0*sd.sigma
  
  beta.ind <- which( regexpr( "lmu_gamma", text = par.names) > 0)
  mu.lbeta <- summary(site.mod)[beta.ind,4]
  sd.lbeta <- summary(site.mod)[beta.ind,5]
  tau.lbeta <- 1/(sd.lbeta*sd.lbeta)
  
  delta0.ind <- which( regexpr( "delta0", text = cat.names) > 0)
  mu.delta0 <- summary(cat.mod)[delta0.ind,4]
  sd.delta0 <- summary(cat.mod)[delta0.ind,5]
  tau.delta0 <- 1/(sd.delta0*sd.delta0)
  
  delta1.ind <- which( regexpr( "delta1", text = cat.names) > 0)
  mu.delta1 <- summary(cat.mod)[delta1.ind,4]
  sd.delta1 <- summary(cat.mod)[delta1.ind,5]
  tau.delta1 <- 1/(sd.delta1*sd.delta1)
  
  delta2.ind <- which( regexpr( "delta2", text = cat.names) > 0)
  mu.delta2 <- summary(cat.mod)[delta2.ind,4]
  sd.delta2 <- summary(cat.mod)[delta2.ind,5]
  tau.delta2 <- 1/(sd.delta2*sd.delta2)
  
  
  ##### cycle over all of the julian weeks
  
  for(k in 1:length(catch_run_year)){
    
    catch.year <- catch_run_year[k]
    
    #site.catch <- subset(SRJPEdata::rst_catch, site == site.name) 
    ## note that these are not brood years - but water years-ish going Nov y-1 thru May of y (Julian weeks 45:53, 1:22)
    main_yr <- site.catch %>% 
      filter(year(date) == catch.year) %>% 
      filter(month(date) < 6)
    prev_yr <- site.catch %>% 
      filter(year(date) == (catch.year-1) ) %>% 
      filter(month(date) > 10)
    catch.data <- rbind(prev_yr, main_yr)
    
     
    # #plot the catch data:
    # data = catch.data
    # pdf(paste("figures/", site.name, catch.year, ".pdf", sep = ''), height = 8, width = 8)
    # ggplot(data, aes(x=fork_length)) + 
    #   geom_histogram(binwidth = 5) + 
    #   facet_wrap(~julian_week)
    # dev.off()
    
    FL.NA <- which(is.na(catch.data$fork_length) )
    catch.data <- catch.data[-FL.NA,]
    
    if(dim(catch.data)[1] < 1){
      next
    }
    
    
    sample.day <- calc.catch.day(catch.data$julian_week)
    the.days <- sample.day # rep(sample.day, length(catch.data$FL) )
    the.days.c <- (the.days - days.mean)/days.sd
    the.days.c2 <- the.days.c*the.days.c
    
  
    #### Fit JAGS Model
    nsamples <- 10000
    nt <- 10
    nb <- 3000
    nc <- 3
    
    ncores <- 3 #detectCores() - 1
    cl <- makeCluster(ncores)
    
    data.catch <- list(N = length(catch.data$FL), FL = catch.data$FL,  days = the.days,  days.c = the.days.c, days2.c = the.days.c2, mu.alpha = mu.alpha, tau.alpha = tau.alpha, mu.lbeta = mu.lbeta, tau.lbeta = tau.lbeta, mu.delta0 = mu.delta0, tau.delta0 = tau.delta0,  mu.delta1 = mu.delta1, tau.delta1 = tau.delta1, mu.delta2 = mu.delta2, tau.delta2 = tau.delta2, lb.sigma = lb.sigma, ub.sigma = ub.sigma) 
    
     
       
      inits.catch <- function() list(alpha = rnorm(3, mu.alpha, sd.alpha), lbeta = rnorm(3, mu.lbeta, sd.lbeta), delta0 = rnorm(2, 0, 3), delta1 = rnorm(2, 0, 3), delta2 = rnorm(2, 0, 3), sigma = runif(1, lb.sigma, ub.sigma) )
      params.catch <- c("alpha", "lbeta", "delta0", "delta1", "delta2", "sigma")
      fit.catch<- run.jags(data = data.catch, inits = inits.catch, monitor = params.catch, model = catch.model.3comp, n.chains = nc, thin = nt, burnin = nb, sample = nsamples,  cl=cl, adapt = 2000, method  ="rjparallel") # method = "rjags", adapt = 2000 )
    
      stopCluster(cl) 
      
      saveRDS(fit.catch, file = paste("catchModels/", site.name, "/", "fit_", catch.year, sep='' ) )
      
      catch.posterior <- combine.mcmc(fit.catch, return.samples = 3000)
      catch.post.matrix <- as.matrix(catch.posterior)
      catch.post.names <- colnames(catch.posterior)
      
      
      #generate parameters plots
      
      ############
      #### calculate for all weeks in the catch data set
      ############
      catch.weeks <-unique(catch.data$julian_week)
      jul.weeks <- c(45:53, 1:22) 
      n.sims <- dim(catch.post.matrix)[1]
      
      out.probs <- array(dim = c(length(jul.weeks), n.sims, 3), dimnames = list(jul.weeks, NULL, c("PrSRtotal", "PrSRfry", "PrSRsmolt")) )
      
      for(w in 1:length(jul.weeks)){
        the.day <- calc.catch.day(jul.weeks[w])
        pred.prop <- pred.out3(new.day = the.day, fry.size = fry.size.value ,alphas = catch.post.matrix[,1:3], betas = exp(catch.post.matrix[,4:6]), sigmas = catch.post.matrix[,13], delta0 = catch.post.matrix[,7:8], delta1 = catch.post.matrix[,9:10], delta2 = catch.post.matrix[,11:12])
        out.probs[w,,1] <- pred.prop$p.total
        out.probs[w,,2] <- pred.prop$p.fry.sr
        out.probs[w,,3] <- pred.prop$p.smolt.sr
      }
      
      saveRDS(out.probs, file = paste("predictions/", site.name, "/", "propSR_", catch.year, sep = '') ) 
      
      
      #make a plot of the catch and predictions for that year
      
      
   #    }else{
   #  
   #  inits.catch <- function() list(alpha = rnorm(2, mu.alpha, sd.alpha), lbeta = rnorm(2, mu.lbeta, sd.lbeta), delta0 = rnorm(1, 0, 3), delta1 = rnorm(1, 0, 3), delta2 = rnorm(1, 0, 3), sigma = runif(1, lb.sigma, ub.sigma) )
   #  params.catch <- c("alpha", "lbeta", "delta0", "delta1", "delta2", "sigma")
   #  fit.catch<- run.jags(data = data.catch, inits = inits.catch, monitor = params.catch, model = catch.model.2comp, n.chains = nc, thin = nt, burnin = nb, sample = nsamples,  cl=cl, adapt = 2000, method  ="rjparallel") # method = "rjags", adapt = 2000 )
   #  
   #  stopCluster(cl) 
   #  
   #  
   #  saveRDS(fit.catch, file = paste("catchModels/", site.name, "/", "fit_", catch.year, sep='' ) )
   #  
   #  catch.posterior <- combine.mcmc(fit.catch, return.samples = 3000)
   #  catch.post.matrix <- as.matrix(catch.posterior)
   #  catch.post.names <- colnames(catch.posterior)
   #  
   #  
   #  pdf(file = paste("figures/", site.name, "/", "params_", catch.year, ".pdf", sep='' ), height = 8, width = 8)
   #  par(mfrow = c(3,3) )
   #  #alpha1
   #  plot( density(fit.samples[,1]), col = 2 , main = "alpha_1")
   #  lines(density(catch.post.matrix[,1]) )
   #  #curve(dnorm(x, mu.alpha[1], sd.alpha[1]), 1.8, 3.2,  add = TRUE, col = 2)
   #  #alpha2
   #  plot( density(fit.samples[,2]), col = 2 , main = "alpha_2")
   #  lines(density(catch.post.matrix[,2]) )
   #  #beta1
   #  plot( density(fit.samples[,4]), col = 2  , main = "beta_1")
   #  lines(density(catch.post.matrix[,3]) )
   #  #beta2
   #  plot( density(catch.post.matrix[,4]), main = "beta_2")
   #  lines(density(fit.samples[,5]), col = 2)
   #  #sigma 
   #  plot( density(fit.samples[,3]), col = 2  , main = "sigma")
   #  lines(density(catch.post.matrix[,8]) )
   #  #delta0
   #  plot( density(cat.samples[,1]), col = 2  , main = "delta_0")
   #  lines( density(catch.post.matrix[,5]) )
   #  #delta1
   #  plot( density(cat.samples[,2]), col = 2  , main = "delta_1")
   #  lines( density(catch.post.matrix[,6]) )
   #  #delta2
   #  plot( density(cat.samples[,3]), col = 2 , main = "delta_2")
   #  lines( density(catch.post.matrix[,7]) )
   #  legend("topleft", c("Prior", "Posterior"), col = c(2,1), lty = c(1,1), cex = 0.7)
   #   dev.off()
   #  
   #  
   #  
   #   ############
   #   #### calculate for all weeks in the catch data set
   #   ############
   #   catch.weeks <-unique(catch.data$julian_week)
   #   jul.weeks <- c(45:53, 1:22) 
   #   n.sims <- dim(catch.post.matrix)[1]
   #   
   #   out.probs <- array(dim = c(length(jul.weeks), n.sims, 3), dimnames = list(jul.weeks, NULL, c("PrSRtotal", "PrSRfry", "PrSRsmolt")) )
   #   
   #   for(w in 1:length(jul.weeks)){
   #     the.day <- calc.catch.day(jul.weeks[w])
   #     pred.prop <- pred.out2(new.day = the.day, fry.size = fry.size.value ,alphas = catch.post.matrix[,1:2], betas = exp(catch.post.matrix[,3:4]), sigmas = catch.post.matrix[,8], delta0 = catch.post.matrix[,5], delta1 = catch.post.matrix[,6], delta2 = catch.post.matrix[,7])
   #     out.probs[w,,1] <- pred.prop$p.total
   #     out.probs[w,,2] <- pred.prop$p.fry.sr
   #     out.probs[w,,3] <- pred.prop$p.smolt.sr
   #   }
   #   
   #   saveRDS(out.probs, file = paste("predictions/", site.name, "/", "propSR_", catch.year, sep = '') ) 
   #   
   #   #### plot of catch for each week -
   #   pdf(paste("figures/", site.name, "/","CatchFit", catch.year,".pdf", sep = ''), height = 8, width = 8)
   #   par(mfrow = c(4,4))
   #   
   #   for(w in 1:length(catch.weeks)){
   #     the.catch <- as.matrix(subset(catch.data, julian_week == catch.weeks[w], fork_length) )
   # if(max(the.catch) < 250){
   #     the.day <- calc.catch.day(catch.weeks[w])
   #     #if(catch.weeks[w] > 43 && catch.weeks[w] < 26){
   #     plot.catch.comp2(catch = the.catch[,1], new.day = the.day, julian.wk = catch.weeks[w], alphas = colMeans(catch.post.matrix[,1:2]), betas = colMeans(exp(catch.post.matrix[,3:4]) ), sigmas = mean(catch.post.matrix[,8]) , delta0 = mean(catch.post.matrix[,5]), delta1 = mean(catch.post.matrix[,6]), delta2 = mean(catch.post.matrix[,7] ) )
   #     #}
   # }
   #   }
   #     dev.off()
   #     
   #    } # end else for specific sites
  
  } #for year

  
  } #for site



#look at how the distribution changes over the season
plot(density(out.probs[1,,1]), xlim = c(0, 1))
for(i in 2:length(jul.weeks)){ lines(density(out.probs[i,,1]), col = i) }