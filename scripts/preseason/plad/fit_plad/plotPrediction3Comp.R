# source("plotGenFun.R")

library(runjags)

## script with some plotting functions for the genetic fit models

## If need to set the site fits:

# site.name <- "ubc"
# f_fit <- readRDS( file = paste("genetic_fits/gen_", site.name, ".rds" , sep = '') )

if (!file.exists(paste("figures/", site.name, sep = '') ) ){
  dir.create(paste("figures/", site.name, sep = '') )
}

#f_fit <- readRDS( file = paste("fits/fit_", site.name, ".rds" , sep = '') )

#extract samples (3000)
fitH.samples <- combine.mcmc(f_fit, return.samples = 3000)
#fitH.beta.samples <- combine.mcmc(fitH, return.samples = 10, vars = "beta")
par.names <- colnames(fitH.samples)

beta.ind <- which( regexpr( "beta", text = par.names) > 0)
gamma.ind <- which( regexpr( "lgamma", text = par.names) > 0)
delta0.ind <- which( regexpr( "delta0", text = par.names) > 0)
delta1.ind <- which( regexpr( "delta1", text = par.names) > 0)
delta2.ind <- which( regexpr( "delta2", text = par.names) > 0)
sigma.ind <- which( regexpr( "sigma", text = par.names) > 0)

# #find a specific parameter index values 
# i<- 1 #site
# k<- 1  #race
# test.beta.ind <- which(par.names == paste("beta[",i,",", k, "]", sep = '') )

t.data <- subset(data3, site == site.name )#, -FieldID) #data2[,-7] 
race.ind <- unique(t.data$race_num)

# #find all of the parameter values associated with a specific site
# site.b.ind <- rep(0, times = n.race)
# site.g.ind <- rep(0, times = n.race)
# site.p.ind <- rep(0, times = n.race)
# for(k in 1:4){
#   site.b.ind[k] <- which(par.names == paste("beta[",i,",", k, "]", sep = '') )
#   site.g.ind[k] <- which(par.names == paste("gamma[",i,",", k, "]", sep = '') )
#   site.p.ind[k] <- which(par.names == paste("pi[",i,",", k, "]", sep = '') )
# }
# site.sig.ind <- which(par.names == "sigma" )


#first index is the loc, second is the race
betas <- fitH.samples[,beta.ind]
gamma <- fitH.samples[,gamma.ind]
#pis <- fitH.samples[,site.p.ind]
delta0 <- fitH.samples[,delta0.ind]
delta1 <- fitH.samples[,delta1.ind]
delta2 <- fitH.samples[,delta2.ind]
sigma <- fitH.samples[,sigma.ind]


#### Predictions for the growth equations #####

new.days <- seq(50, 350, by = 10)
#calculate prob of size given size and day
#like <- matrix(nrow = dim(betas)[1], ncol = dim(betas)[2])
race.num <- dim(betas)[2]
mean.fl <-  array(dim = c(race.num, length(new.days), dim(betas)[1]) )
obs.size <- array(dim = c(race.num, length(new.days), dim(betas)[1]))

for(j in race.ind){  #race
  for(k in 1:length(new.days)){
    mean.fl[j,k,] <- exp(betas[,j] + exp(gamma[,j])*new.days[k])
    obs.size[j,k,] <- rlnorm(dim(betas)[1], meanlog = log(mean.fl[j,k,]) - sigma^2/2, sdlog = sigma)
  }
}


#calculate quantiles for plotting
mean.fl.q <- array(dim = c(race.num, length(new.days), 5) )
obs.size.q <- array(dim = c(race.num, length(new.days), 5) )

for(j in race.ind){  #race
  for(k in 1:length(new.days)){
    mean.fl.q[j,k, ]<- quantile(mean.fl[j,k,], probs = c(0.5, 0.025, 0.25, 0.75, 0.975))
    obs.size.q[j,k, ]<- quantile(obs.size[j,k,], probs = c(0.5, 0.025, 0.25, 0.75, 0.975))
  }
}



#### Predictions for the proportions equations #####
## center day values for the proportions
days.mean <- 245
days.sd <- 55

n.sims <- dim(betas)[1]
n.races <- dim(betas)[2]
# colNames <- c("Spring","Fall", "Winter") 

days1p <- (new.days - days.mean)/days.sd
days2p <- days1p * days1p
# calculate the proportions for the date - 
rho <- array(dim = c(length(new.days),  n.sims, n.races - 1 ) ) #matrix(nrow = n.sims, ncol = 2)
p <- array(dim = c(length(new.days),  n.sims, n.races ) ) #matrix(nrow = n.sims, ncol = 2) #matrix(nrow = n.sims, ncol = 3)
for(k in 1:length(new.days)){
  for(i in 1:2){
    rho[k, ,i] <- plogis(delta0[,i] + delta1[,i]*days1p[k] + delta2[,i]*days2p[k])
  }
p[k, ,1] <- rho[k, ,1]
p[k, ,2] <- rho[k, ,2]*(1-p[k, ,1])
p[k, ,3] <- 1 - p[k, ,1] - p[k, ,2]
}

prob.q <- array(dim = c(race.num, length(new.days), 5) ) 

for(j in race.ind){  #race
  for(k in 1:length(new.days)){
    prob.q[j,k, ]<- quantile(p[k,,j], probs = c(0.5, 0.025, 0.25, 0.75, 0.975))
  }
}


#### Figures 


poly.cols <- c("gray", "pink", "lightblue")
poly2.cols <- c("darkgray", "pink3", "lightblue3")
point.cols <- c(1, 2, 4)
fig.titles <- c("Spring","Fall", "Winter")

png(paste("figures/", site.name, "/ForkLength.png", sep = ''), height = 6, width = 6, res = 300, units = 'in')
par(mfrow = c(2,2))
for(j in race.ind){
  # plots for different races
  plot(new.days, mean.fl.q[j,,1], type = 'l', col = j, ylab = "Fork Length", xlab = "Days", main = fig.titles[j], ylim = c(25, 110))
  polygon(c(new.days, rev(new.days) ), c(mean.fl.q[j,,2], rev(mean.fl.q[j,,5]) ), col = poly.cols[j], border = poly.cols[j])
  polygon(c(new.days, rev(new.days) ), c(mean.fl.q[j,,3], rev(mean.fl.q[j,,4]) ), col = poly2.cols[j], border = poly2.cols[j])
  
  #lines(new.days, mean.fl.q[j,,5], lty = 3, col = j)
  lines(new.days, obs.size.q[j,,2], lty = 3, col = poly.cols[j], lwd = 2)
  lines(new.days, obs.size.q[j,,5], lty = 3, col = poly.cols[j], lwd = 2)
  lines(new.days, mean.fl.q[j,,1], col = point.cols[j], lwd = 2)
  points(subset(t.data, race_num == j, c(days, fork_length_mm) ), col = point.cols[j], pch = 15)
}
dev.off()

png(paste("figures/", site.name, "/Props.png", sep = '')  , height = 6, width = 6, res = 300, units = 'in')
par(mfrow = c(2,2))
for(j in race.ind){
  plot(new.days, prob.q[j,,1], type = 'l', col = j, ylab = "Proportion", xlab = "Days", main = fig.titles[j], ylim = c(0, 1))
  polygon(c(new.days, rev(new.days) ), c(prob.q[j,,2], rev(prob.q[j,,5]) ), col = poly.cols[j], border = poly.cols[j])
  polygon(c(new.days, rev(new.days) ), c(prob.q[j,,3], rev(prob.q[j,,4]) ), col = poly2.cols[j], border = poly2.cols[j])
  lines(new.days, prob.q[j,,1], col = point.cols[j], lwd = 2)
}
dev.off()


#Calculate the probability of run type for specific days

plad.predCI <- function(new.size, new.day, betas, gammas, sigma, delta0, delta1, delta2) {
  colNames <- c("Spring","Fall", "Winter") 
  n_races <- dim(betas)[2]
  n_sims <- dim(betas)[1]
  
  #calculate prob of size given size and day
  like <- mean.fl <- prob <- matrix(nrow=n_sims, ncol = n_races)
  rho <- matrix(nrow  = n_sims, ncol = (n_races-1) )
  for(i in 1:(n_races-1)){
    rho[,i] <- plogis(delta0[,i] + delta1[,i]*days1p[k] + delta2[,i]*days2p[k])
  }
  prob[,1] <- rho[,1]
  prob[,2] <- rho[,2]*(1-prob[,1])
  prob[,3] <- 1 - prob[,1] - prob[,2]
  
  for(i in 1:n_races){
    mean.fl[,i] <- betas[,i] + exp(gammas[,i])*new.day #- sigmas^2/2
    like[,i]<- prob[,i]*dlnorm(new.size, mean = mean.fl[,i] , sd = sigma)
  }
  prob <- like/rowSums(like)
  q.prob <- apply(prob, 2, function(x) quantile(x, probs = c(0.5,  0.025, 0.25, 0.75, 0.975)))
  
  colnames(q.prob)<- colNames
  #return(list(q.prob=q.prob, prob=prob, like=like))
  return(q.prob)
}

test.samples1 <- plad.predCI(new.size = 60, new.day = 150, betas = betas , gammas = gamma, sigma = sigma, delta0 = delta0, delta1=delta1, delta2=delta2)


size.vals <- seq(37.5, 117.5, by = 5)
date.vals <- seq(70, 335, by = 7)
sim.vals <- 500
out.array <- array(dim = c(length(size.vals), length(date.vals), 5, n.races), dimnames = list(size.vals, date.vals, c(0.5,  0.025, 0.25, 0.75, 0.975), c("Spring","Fall", "Winter") ) )
for(f in 1:length(size.vals)){
  for(j in 1:length(date.vals)){
    out.array[f,j, , ] <- plad.predCI(new.size = size.vals[f], new.day = date.vals[j], betas = betas , gammas = gamma, sigma = sigma, delta0 = delta0, delta1=delta1, delta2=delta2)
  }
}

# heatmap(out.array[,,1,3])
  
# ### Plots of out.array along a given day
# day_ind <- 30 
# 
# plot(size.vals, out.array[,day_ind,1,1], type = 'l', col = 0, xlab = "Fork Length", ylab = "Probability", main = paste("Day", date.vals[day_ind]) , ylim = c(0, 1))
# for(j in 1:n.races){
# polygon(c(size.vals, rev(size.vals) ), c(out.array[,day_ind,2,j], rev(out.array[,day_ind,5,j]) ), col = adjustcolor(poly.cols[j], alpha.f = 0.5), border = poly.cols[j])
# polygon(c(size.vals, rev(size.vals) ), c(out.array[,day_ind,3,j], rev(out.array[,day_ind,4,j]) ), col = adjustcolor(poly2.cols[j], alpha.f = 0.5) , border = poly2.cols[j])  
# 
# lines(size.vals, out.array[,day_ind,1,j], col = point.cols[j], lwd = 2)
# }
# 
# 
# ### An alternative figure - 
# 
# alt.cols <- c("gray", "#FF999F", "#DAD6FF")
# alt2.cols <- c("gray31", "#FF3D49", "#897AFF")
# point.cols <- c("black","#CC000C" , "#250AFF")
# fig.titles <- c("Spring","Fall", "Winter")
# 
# jpeg("example_ribbon.jpeg", width = 6, height = 4, units = 'in', quality = 100, res = 300)
# plot(size.vals, out.array[,day_ind,1,1], type = 'l', col = 0, xlab = "Fork Length", ylab = "Probability", main = paste("Day", date.vals[day_ind]) , ylim = c(0, 1.4))
# for(j in 1:n.races){
#   #polygon(c(size.vals, rev(size.vals) ), c(out.array[,day_ind,2,j], rev(out.array[,day_ind,5,j]) ), col = adjustcolor(poly.cols[j], alpha.f = 0.5), border = poly.cols[j])
#   polygon(c(size.vals, rev(size.vals) ), c(out.array[,day_ind,3,j], rev(out.array[,day_ind,4,j]) ), col = adjustcolor(alt2.cols[j], alpha.f = 0.5) , border = alt2.cols[j])  
#   lines(size.vals, out.array[,day_ind,2,j], col = point.cols[j],lty = 3) 
#   lines(size.vals, out.array[,day_ind,5,j], col = point.cols[j], lty = 3)
#   lines(size.vals, out.array[,day_ind,1,j], col = point.cols[j], lwd = 2)
# }
#  #abline(h = 1)
# legend("top", fig.titles , col = point.cols, lwd = 2, horiz = TRUE, bty = 'n')
# dev.off()


days_vec <- c(5, 15, 25, 35)
png(paste("figures/", site.name, "/PredictedDays.png", sep = ''), height = 6, width = 6, res = 300, units = 'in')
par(mfrow = c(2,2))
for(aa in 1:length(days_vec)){
  plot(size.vals, out.array[,days_vec[aa],1,1], type = 'l', col = 0, xlab = "Fork Length", ylab = "Probability", main = paste("Day", date.vals[days_vec[aa]]) , ylim = c(0, 1))
  for(j in 1:n.races){
    polygon(c(size.vals, rev(size.vals) ), c(out.array[,days_vec[aa],2,j], rev(out.array[,days_vec[aa],5,j]) ), col = adjustcolor(poly.cols[j], alpha.f = 0.5), border = poly.cols[j])
    polygon(c(size.vals, rev(size.vals) ), c(out.array[,days_vec[aa],3,j], rev(out.array[,days_vec[aa],4,j]) ), col = adjustcolor(poly2.cols[j], alpha.f = 0.5) , border = poly2.cols[j])  
    
    lines(size.vals, out.array[,days_vec[aa],1,j], col = point.cols[j], lwd = 2)
  }
}
dev.off()

# ## --- WCAG compliant-ish jpeg figure 
# 
# alt.cols <- c("gray", "#FF999F", "#DAD6FF")
# alt2.cols <- c("gray31", "#FF3D49", "#897AFF")
# point.cols <- c("black","#CC000C" , "#250AFF")
# fig.titles <- c("Spring","Fall", "Winter")
# 
# 
# days_vec <- c(5, 15, 25, 35)
# 
# jpeg(paste("figures/pladPredDaysWCAG_", site.name, ".jpg", sep = ''), width = 8, height = 8, units = 'in', quality = 100, res = 300, pointsize = 12)
# par(mfrow = c(2,2))
# for(aa in 1:length(days_vec)){
# plot(size.vals, out.array[,days_vec[aa],1,1], type = 'l', col = 0, xlab = "Fork Length (mm)", ylab = "Probability", main = paste("Day", date.vals[days_vec[aa]]) , ylim = c(0, 1.4))
# for(j in 1:n.races){
#   #polygon(c(size.vals, rev(size.vals) ), c(out.array[,day_ind,2,j], rev(out.array[,day_ind,5,j]) ), col = adjustcolor(poly.cols[j], alpha.f = 0.5), border = poly.cols[j])
#   polygon(c(size.vals, rev(size.vals) ), c(out.array[,days_vec[aa],3,j], rev(out.array[,days_vec[aa],4,j]) ), col = adjustcolor(alt2.cols[j], alpha.f = 0.5) , border = alt2.cols[j])  
#   lines(size.vals, out.array[,days_vec[aa],2,j], col = point.cols[j],lty = 3) 
#   lines(size.vals, out.array[,days_vec[aa],5,j], col = point.cols[j], lty = 3)
#   lines(size.vals, out.array[,days_vec[aa],1,j], col = point.cols[j], lwd = 2)
# }
# #abline(h = 1)
# legend("top", fig.titles , col = point.cols, lwd = 2, horiz = TRUE, bty = 'n')
# 
# }
# dev.off()







