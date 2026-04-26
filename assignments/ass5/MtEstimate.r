#
# MtEstimate.r
#
# Estimate a mixture of two student-t by maximum likelihood, on simulated or real data, then computes VaR, ES, and plots the estimated distribution and the QQ plot. 
#
# Notes:
#
# - Analytical derivatives are not coded, so numerical derivatives are used (we would code analytical derivatives for maximum speed). 
# - Some additional code (book-keeping) due to formulating starting values and printing final estimates in terms of v1,dof1,prob ... but maximizing for log(v1), log(dof1), log(prob/(1-prob))
#
# Suggested exercises:
# - Experiment with simulated data, changing parameters. Create left-skewed distributions, right-skewed distributions, and bimodal distributions.
# - For simulated data, overlap the plot of the density from the estimated parameters with the true density. Notice that the estimated pdf may be near perfect (and
#   so the QQ plot) even if the parameters are not exactly right. That's because very similar pdfs can be obtained with different combinations of parameters. 
# - Experiment on SP.csv data, at various horizons
# - Try some silly starting values and see if BFGS gives you a good answer. If not, does the two-step procedure work?
#

rm(list = ls())                             # remove all variables from R environment
library(stats4)                             # import stats4 library (in order to use 'mle' function)

# The next line is needed unless using simulated data
# setwd('path to sp.csv file')		    # set working directory to where the csv file is stored

simulateData = 1                          # indicate whether you want to simulate data (1) or import data (0)
horizon      = 1                          # relevant if importing data: horizon h to compute p(t+h) - p(t), the cumulative log returns

conf         = c(0.95,0.99,0.999)        # confidence levels for VaR and ES estimation
ndraws       = 100000                    # number of simulations when computing VaR and ES, e.g. 100k 

# step 1a: generate or import data: x is a (n,1) vector of data
if(simulateData == 1){ # simulate data if simulateData == 1; generate data from mixture of two student-t
    n  = 10000                              # number of data points to simulate
    m1 = 0                                 # mean of first distribution
    m2 = -1.5                                # mean of second distribution
    v1 = 1                                 # scale (variance if dof1 high) of first student-t
    v2 = 4                                 # scale parameter of second student-t
    dof1 = 8                               # degrees of freedom for first distribution
    dof2 = 8                               # degrees of freedom for second distribution
    prob = 0.7                             # probability of simulated data to come from first distribution
    # generate data
    x1 = sqrt(v1)*rt(n, df = dof1) + m1    # draw n random t(m1,v1,dof1) distributed data points
    x2 = sqrt(v2)*rt(n, df = dof2) + m2    # draw n random t(m2,v2,dof2) distributed data points
    u = runif(n) < prob                    # draw n uniformly distributed number between 0 and 1. store as 1 if small than prob, 0 otherwise
    x = x1*u + x2*(1-u)                    # use u to determine when to have x come from x1 and when to have x come from x2
    # if simulateData != 1 then get data from sp.csv
}else{
    data = data.frame(read.csv("sp.csv"))
    data = data[data[,1]>19900101,]
    sp = data[,5]
    lret = log(sp[2:length(sp)]) - log(sp[1:(length(sp)-1)])
    if(horizon == 1){ x = lret}
    if(horizon > 1){
        x = vector(length = length(lret)-horizon)
        for(i in 1:(length(lret)-horizon)){
            x[i] = sum(lret[i:(i+horizon-1)])
        }
    }
}


# Step 1: define minus the log-likelihood (minus since we are going to call mle(), which is defined as mle(minuslogl,start,...))

# Preliminary step:
# We define a function that returns the pdf of a t-distribution. R has the function dt(y,dof), which gives the density of a t(0,1,dof) -- mean 0, scale 1.
# To obtain the density of a t(m,v,dof), we apply the theorem (see slides) p(x) = p(y)*dy/dx, where here y = (x - m)/sqrt(v) is t(0,1,dof), and dy/dx = 1/sqrt(v) 
pdfStudent = function(x,m,v,dof){
    s = sqrt(v)
    y = (x-m)/s
    p = dt(y, df = dof)/s      # notice that we divide by s
    return(p)
}

# We could define the log-likelihood in terms of v1,v2,prob,dof1,dof2, like this ....
minusLogPdfMt1 = function(m1,m2,v1,v2,prob,dof1,dof2){
    pdfMt = prob*pdfStudent(x,m1,v1,dof1) + (1-prob)*pdfStudent(x,m2,v2,dof2)
    return(-sum(log(pdfMt))) # log(pdfMt) is a (n,1) vector of the log-likelihoods of each observation. Notice how log(prod(pdfMt)) is theoretically the same but very poor practice for a computer
}
# This was simple but has the following drawbacks: i) this is a constrained optimization, because v1,v2,prob,dof1 and dof2 cannot be negative. Constrained optimima are harder and slower to find. 
# i) more subtle: the MLE distribution converges to a Gaussian slowly for v1,v2,...,dof2. 
# We can improve on both fronts by working with logs, at the cost of some additional book-keeping. For prob, which is also constrained to be smaller than 1, we work with the logit transformation
# log( prob/(1-prob)), which is reversed by prob = exp(logitprob) / (1+exp(logitprob)), where logitprob = log(prob/1-prob) 

minusLogPdfMt2 = function(m1,m2,logv1,logv2,logitprob,logdof1,logdof2){
    v1 = exp(logv1)
    v2 = exp(logv2)
    prob = exp(logitprob) / (1+exp(logitprob))
    dof1 = exp(logdof1)
    dof2 = exp(logdof2)
    pdfMt = prob*pdfStudent(x,m1,v1,dof1) + (1-prob)*pdfStudent(x,m2,v2,dof2)
    return(-sum(log(pdfMt)))
}

# Step 2: define starting values

# Preliminary step. R's built-in 'mle' function requires (annoyingly!) the starting values for parameter estimates to be
# given as a named list. The following function simply takes a vector of values and returns a named list (with the same values in it). Here I work with the parameter definitions in minusLogPdfMt2

makeNamedList = function(param){
    namedList = list()
    namedList$m1 = as.numeric(param[1])
    namedList$m2 = as.numeric(param[2])
    namedList$logv1 = as.numeric(param[3])
    namedList$logv2 = as.numeric(param[4])
    namedList$logitprob = as.numeric(param[5])
    namedList$logdof1 = as.numeric(param[6])
    namedList$logdof2 = as.numeric(param[7])
    return(namedList)
}

# Starting values: m2 = m1, the second component has smaller probability and larger variance 
# begin by setting starting values for MLE
mean1  =  mean(x)            # guess that mean of distribution 1 = mean of data set
mean2  =  mean1              # guess that mean of distribution 2 = mean of data set
v1     =  var(x)*0.5          # guess that variance of distribution 1 = 0.5* var(x)
v2     =  v1*4              # guess that variance of distribution 2 = 4*v1
prob   =  0.8                 # guess that probability of x coming from distribution 1 is 0.8
dof1   =  7                   # guess that distribution 1 has 7 dof
dof2   =  7                   # guess that distribution 2 has 7 dof
# the 'mle' function requires a 'named list' as starting values. Notice how the starting values are in terms of logv1 etc...
param0 = makeNamedList(c(mean1,mean2,log(v1),log(v2),log(prob/(1-prob)),log(dof1),log(dof2)))    # make named list of starting values

# Step 3: optimize. See slides for 'BFGS'. Here I set the convergence tolerance to 1e-5 but I could leave it at the default (which is a smaller number, hence slower)
paramMLE = mle(minusLogPdfMt2, start = param0, method = 'BFGS', control = list(reltol = 1e-5))     

# We could also, at the cost of longer computations, used a two-step approach: 1) use a stochastic, derivative-free method (which can escape local modes) to get roughly to the right area,
# then 2) use the estimate from 1) as the starting value for a more efficient, derivative-based optimizer like BFGS. The idea is that the method in 1) is chosen to be inefficient, but robust
# in making progress in climbing the log-likelihood even from a poor starting value, while the method in 2) is more efficient once we are reasonably close to the mode, but more fragile otherwise.
# The method in 1) --- here SANN for 'simulated annealing' --- is given a maximum number of iterations (here 200), or else it could take a long time.

# fist step: simulated annealing (stochastic, no derivatives)
# init = mle(minusLogPdfMt2, start = param0, method = 'SANN', control = list(maxit = 200))     # estimate parameters based on initial guess

# second step, BFGS (using estimates from first step as starting values)
# param1 = makeNamedList(init@coef)                                                              # store parameter estimates from initial MLE
# paramMLE = mle(minusLogPdfMt2, start = param1, method = 'BFGS', control = list(reltol = 1e-5))     # estimate parameters starting from previous ML parameter estimates


# Step 3: having obtained an estimate, we can display the estimated parameters (in terms of v1,dof1,prob..), compute VaR, ES etc..., plot the implied distribution ...


# minusLogPdfMt2 function (the one we maximize) takes the logs of some parameters. in order to interpret them, we convert them back to their original values
disaggregateParam = function(mleCoefs){
    coef = list()
    coef$m1 = mleCoefs[1]
    coef$m2 = mleCoefs[2]
    coef$v1 = exp(mleCoefs[3])
    coef$v2 = exp(mleCoefs[4])
    coef$prob = exp(mleCoefs[5])/(1+exp(mleCoefs[5]))
    coef$dof1 = exp(mleCoefs[6])
    coef$dof2 = exp(mleCoefs[7])
    return(coef)
}


# show results of MLE estimation
resl = disaggregateParam(paramMLE@coef)
annu = c(resl$m1, resl$m2, sqrt(resl$v1), sqrt(resl$v2))
tble = data.frame(c(annu, resl$prob, resl$dof1, resl$dof2))
colnames(tble) = c(paste('MLE estimate of a mixture of two student-t'))
rownames(tble) = c('m1','m2','sqrt(v1)','sqrt(v2)','prob','dof1','dof2')
tble

# plot PDF between 1st and 99th quantile 
min_data = quantile(x,0.001)                                          
max_data = quantile(x,0.999)                                          

grid = seq(min_data, max_data, length = length(x))         # use min and max values to construct a sequence (or grid) of x values for plotting
pdf = resl$prob*pdfStudent(grid,resl$m1,resl$v1,resl$dof1) + (1-resl$prob)*pdfStudent(grid,resl$m2,resl$v2,resl$dof2) # compute PDF of each value on the grid
plot(grid,pdf, type = 'l', xlab = 'x', ylab = 'density')    # plot the PDF on the grid

# compute VaR and ES by simulation

x1 = sqrt(resl$v1)*rt(ndraws, df = resl$dof1) + resl$m1    # draw ndraws data points from t distribution with mean, variance, and dof from ML estimates
x2 = sqrt(resl$v2)*rt(ndraws, df = resl$dof2) + resl$m2    # draw ndraws data points from t distribution with mean, variance, and dof from ML estimates
u  = runif(ndraws) < resl$prob                              # draw ndraws uniformly distributed numbers between 0 and 1 to determine if x comes from x1 or x1 based on the estimated prob from MLE
data_simul = x1*u + x2*(1-u)                               # generate simulated data from mix of the two t-distributions

losses = -data_simul                                       # convert x to losses
srtl = sort(losses)                                        # sort losses from smallest to largest (in order to get simulated VaR and ES)
vars = vector(length = length(conf))                       # initialize empty vector in which to store VaR estimates
eshf = vector(length = length(conf))                       # initialize empty vector in which to store ES estimates
for(i in 1:length(conf)){                                   # loop over different confidence intervals in conf
    vars[i] = srtl[ndraws*conf[i]]                         # take sorted loss element number ndraws*conf[i] to represent VaR at conf[i] confidence
    eshf[i] = mean(srtl[(ndraws*conf[i]):length(srtl)])    # take mean of sorted loss elements at and above ndraws*conf[i] to represent ES at conf[i] confidence
}                                                           # terminate for loop

# make table of VaR and ES estimates
resl = rbind(vars,eshf)
colnames(resl) = conf
rownames(resl) = c('VaR','ES')
resl

# QQ plot. Ideally a straight line at a 45 degree angle. 
n = length(x)  # store length of x
if(n>1000){ q = seq(0.001,0.999, length = 999)}else{ q = seq(0.01,0.99, length = 100) }       # make quantile seqeunce of length 1000 of n > 1000 otherwise length 100
empq = quantile(x,q)                                                           # compute empirical quantiles from x
theq = quantile(data_simul,q)                                                  # compute theoretical quantiles from data simulated based on ML estimates
plot(empq, theq, xlab = 'empirical quantiles', ylab = 'theoretical quantiles')  # plot empirical against theoretical quantiles

