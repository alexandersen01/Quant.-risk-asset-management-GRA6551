#
# The point of the exercise is to make sure you understand what we mean by "aggregation" in this case, and why it causes the CLT to gradualy produce Gaussians.
#
# Returns are standardized using 1.25*mad deviation, instead of the more common standard deviation. The graphs would of course look exactly the same  
# if we standardized with sd. 1.25*mad = sd only for a Gaussian: you may check that 1.25*dmad below is smaller than sd(rets) initially, and then the two
# measures converge as we aggregate.
#
# The code computes four separate plots.  
#
# Suggested exercises:
# - 
# - place all the plots in one window (see code from lesson 1)
# - overlay a Gaussian density to each histogram  (         "            )
# - verify, visually, that if instead of squaring lagged returns, we take the fourth power (^4), tails are so fat that even quartely returns
#   are not fully Gaussian. 

rm(list = ls())                             # remove all variables in R environment

n = 1000000                                # set number of data points
u = rnorm(n+1)                             # draw n+1 random variables from the standard normal distribution
rets = u[1:n]*abs(u[2:(n+1)])^2                 # generate simulated daily returns of the specified form
dmad = mean(abs(rets-mean(rets)))          # compute mean absolute deviation for daily returns
dret = rets / (1.25*dmad)                  # standardize daily returns by 1.25*mad
hist(dret, breaks = 100, freq = F)          # plot histogram of daily returns

# place all horizons of interest in a vector
hv = c(1,5,21,63)  # 1 day, 1 month (a month has roughly 21 trading days), 1 quarter

for(h in hv) { 
  temp = vector(length = n/h)                # initialize empty vector in which to store weekly returns
  for(w in 1:(n/h)){                          # start for loop that goes from w = 1 to w = n/5 (where n/5 is rounded to nearest integer automatically)
    temp[w] = sum(rets[(1+(w-1)*h):(w*h)]) # store the sum of five daily returns for each week
  }                                           # end for loop
  wmad = mean(abs(temp-mean(temp)))          # compute mean absolute deviation for weekly returns
  wret = temp / (1.25*wmad)                  # standardize weekly returns by 1.25*mad
  hist(wret, breaks = 100, freq = F)          # plot histogram of weekly returns
}  
