# source("readGenetic.R")

## Nov 2026

## script to read EDI downloaded genetic data and prepare for model fitting

library(lubridate)
library(stringr)

# script to fit plad models to the data obtained from multiple sites in the first year study

#data set
data.temp <- read.table("data/genetic_identification_data.csv", header = TRUE, sep = ',')

## remove the NA dates
na_dates <- which(is.na(data.temp$datetime_collected))
data.temp <- data.temp[-na_dates,]

## remove the NA lengths
na_lengths <- which(is.na(data.temp$fork_length_mm))
data.temp <- data.temp[-na_lengths,]

## create the number of days starting with July 1 as the first day
time_capture <- as.POSIXct(data.temp$datetime_collected) #, format = "%Y-%m-%d %H:%M:%OS")
year_capture <- year(time_capture)
#brood_year <- sapply(time_capture, function(x) ifelse( month(x) < 6, year_capture, year_capture - 1))

brood_year <- rep(0, length = length(year_capture))
for(i in 1:length(year_capture)){
  brood_year[i] <- ifelse( month(time_capture[i]) < 6, year_capture[i] - 1, year_capture[i])
}

base_day <- as.POSIXlt(paste("6/30/", brood_year, sep = ''), format = "%m/%d/%Y")
diff_day <- time_capture - base_day

## add to the data set
data.temp$days <- as.integer(diff_day)

### Extract and add the site abbreviation
data.temp$site <- str_sub(data.temp$sample_id, 1, 3)


### Add the brood year to the data set
data.temp$brood_year <- brood_year

## -----------------------------
### check out the data:

with(data.temp, table(site, final_run_designation))
with(data.temp, table(site ))
with(data.temp, table(final_run_designation ))



