# source("filterGenetic.R")

## Nov 2026
## script to filter the genetic samples for YOY and plot the samples by site

library(ggplot2)

## Filter into run designations 

winter <- subset(data.temp, final_run_designation == "WINTER")
spring <- subset(data.temp, final_run_designation == "SPRING") 
fall <- subset(data.temp, final_run_designation == "FALL OR LATE FALL")
hetero <- subset(data.temp, final_run_designation == "GREB1L HETEROZYGOTE")

#find the yearlings - they are mostly spring run 
spr.thresh <- spring$fork_length_mm > 5 + 0.35*spring$days
sp.year.ind1<- which(spring$days < 275 & spr.thresh)
spring.noyearlings <- spring[ -sp.year.ind1,]

fal.thresh <- fall$fork_length_mm > 5 + 0.35*fall$days
fal.year.ind1 <- which(fall$days < 275 & fal.thresh)
fall.noyearlings <- fall[-fal.year.ind1,]

png("figures/Yearlings.png", height = 4, width = 6, res = 300, units = 'in')
plot(fall$days, fall$fork_length_mm, pch = 15, col = 2, cex = 0.5, xlab = "days", ylab = "Fork Length (mm)")
points(winter$days, winter$fork_length_mm, col = 4, pch = 15, cex = 0.5)
points(spring$days, spring$fork_length_mm, pch = 15, cex = 0.5)
abline(5,0.35)
points(spring$days[sp.year.ind1], spring$fork_length_mm[sp.year.ind1], col = 6)
points(fall$days[fal.year.ind1], fall$fork_length_mm[fal.year.ind1], col = 5)
dev.off()

data3 <- rbind(spring.noyearlings, fall.noyearlings, winter) 

data3$race_num <- rep(0, length = dim(data3)[1])
race.vector <- unique(data3$final_run_designation)
for(j in 1:length(race.vector)){
  data3$race_num[which(data3$final_run_designation == race.vector[j])] <- j
}

# Use the broodyear to make a vector of years 1..3
year.vector <- sort( unique(data3$brood_year) )
data3$year_num <- rep(0, length = dim(data3)[1])
for(j in 1:length(year.vector)){
  data3$year_num[which(data3$brood_year == year.vector[j])] <- j
}

#png figure
ggplot(data3, aes(days, fork_length_mm)) +
  geom_point(aes(colour = factor(final_run_designation), alpha = 0.7)) +
  scale_color_manual(values=c( "tomato3","gray33", "steelblue3") ) +
  #scale_alpha(range = c(0.5, 0.5, 0.5) ) +
  facet_wrap(vars(site), nrow = 4, ncol = 3) + 
  labs(color = "Run", alpha = NULL) +
  guides(alpha ="none")
ggsave(filename = "figures/DataPlot.png", width = 8, height = 8)


