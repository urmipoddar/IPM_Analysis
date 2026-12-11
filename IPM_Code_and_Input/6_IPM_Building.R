
## ************************************************************************** ##
## Author: Urmi Poddar

## Purpose:
## Building the IPM from vital-rates model
##
## ************************************************************************** ##
#Loading data and packages-----------------------------------------
library(tidyverse)
library(glmmTMB)
library(gamlss)

surv_models <- readRDS("Output/SurvivalModels.rds")
grow_models <- readRDS("Output/GrowthModels.rds")
cone_models <- readRDS("Output/ConeProductionModels.rds")
rec_models    <- readRDS("Output/RecruitmentModels.rds")
growth_dat  <- readRDS("Output/growth_dat.rds")
 
# Selecting top-ranked model for growth and survival
# the other top-4 models are used later for structural uncertainty
mSurv <- surv_models[[1]]
mGrow <- grow_models[[1]]
 
areas     <- c("DW", "SCC", "RP")
fire_date <- as.Date("1995-09-01")

pines_long <- read.csv("Data/pine_demography_cleaned_long.csv")

#Creating mesh points--------------------------------------
#Mesh is created on log scale 
# since height spans from <1 cm to ~500 cm
# and growth model is already on log scales

#minimum and maximum observed height
print(c(min(pines_long$HT, na.rm=T), 
    max(pines_long$HT, na.rm =T)))

#upper and lower limits
L <- log(0.25) #slightly lower than min observed height
U <- log(1000) #roughly twice of max observed height

#mesh points and bin width
m_points <- 200 #number of mesh points
h <- (U-L)/m_points #bin width on log scale
y <- L+(1:m_points - 0.5)*h #meshpoints on log scale
z <- exp(y) #mesh points on raw scale

#sub bins for the integration method
n_sub <- 5 #number of sub bins in each bin
offsets <- (((1:n_sub)-0.5)/n_sub)*h - (h/2) #position of sub bins within each bin, 
                                             #relative to bin mid-point
#Survival and growth matrices-------------------------------
#function for predicting survival at a given value of height
#for each value of AREA and time since fire
surv_fun <- function(z, area, tsf, censusinterval = 1, model = mSurv){
    
  #creating new data grid for prediction
  newdat <- data.frame(HT=z, 
      AREA = factor(area, levels = areas), 
      TimeSinceFire = tsf, 
      CensusInterval = censusinterval,
      PLOTCODE=NA,IND_ID = NA)
  
  #predicting survival (1 minus mortality)
  s <- 1- predict(model, newdata = newdat, 
        type = "response", re.form = NA)
  
  return(s)
  
}

#Function for extracting a given distribution parameter (mu, sigma, nu or tau)
#from the chosen growth model, with random() terms left out (i.e. set to zero)
lin_pred <- function(model = mGrow, parameter, newdata, data){

  #extracting fixed-effect part of model formula
  f <- formula(model, what = parameter) #model formula
  term_labels <- attr(terms(f), "term.labels") #names of predictors in formula
  fixed_terms <- 
    term_labels[!grepl("^random\\(", term_labels)] #dropping random effects
  has_int <- attr(terms(f), "intercept") == 1 #whether the formula has intercept
  rhs <- if (length(fixed_terms) == 0) ~1 else #converting list of fixed terms back to formula
    reformulate(fixed_terms, intercept = has_int)

  #creating design matrix for the new data, using the fitting data's terms
  tt <- terms(model.frame(rhs, data = data))
  X  <- model.matrix(tt, data = newdata)

  #multiplying design matrix by the matching coefficients
  b <- coef(model, what = parameter) #extracting coefficient valuess
  drop(X %*% b[colnames(X)]) #multiplying design matrix by coefficients
}

#lower limit for the growth shape parameters (sigma, nu, tau):
#height below this limit will use values at the limit
ht_shape_min <- unname(quantile(growth_dat$HT, 0.01)) #1st percentile of starting heights
print(c(ht_shape_min))

#function for predicting probability of growing from y -> y'
#for given values of y, y', AREA and time since fire
growth_fun <- function(y_prime, y, area, tsf = NA,
        censusinterval = 1,  model = mGrow){
  
  #creating new data grid for prediction
  newdat <- data.frame(HT=exp(y), 
      AREA = factor(area, levels = areas), 
      TimeSinceFire = tsf, 
      CensusInterval = censusinterval)
  
  #creating copy of newdat with heights held 
  # within the lower limit of the growth data,
  #used for the shape parameters only
  newdat_shape <- newdat
  newdat_shape$HT <- pmax(exp(y), 
        ht_shape_min)
  
  #extracting distribution parameters
  mu    <- lin_pred(model, "mu", newdat, growth_dat)     
  sigma <- exp(lin_pred(model, "sigma", newdat_shape, growth_dat))  
  nu    <- exp(lin_pred(model, "nu", newdat_shape, growth_dat))
  tau   <- exp(lin_pred(model, "tau", newdat_shape, growth_dat))

  #ouputting probability of landing in bin centered at y'
  #as the difference b/w CDF at y'-h/2 and y'+h/2
  pST3(y_prime + h/2, mu, sigma, nu, tau) - 
    pST3(y_prime - h/2, mu, sigma, nu, tau)

}

#creating a list of n_sub growth matrices for each AREA
#one matrix per starting sub-point (rows = next size, columns = current size)
G_sub <- lapply(setNames(areas, areas), function(a){
      lapply(offsets,function(d){
              outer(y,y+d, growth_fun, area=a)})})

#checking that after averaging, 
# growth matrix column sums add up to 1 (or close to 1) 
G_avg <- lapply(G_sub, function(g) Reduce(`+`, g) / n_sub)
sapply(G_avg, function(g){range(colSums(g))}) #all are close to 1


make_P <- function(area, tsf, censusinterval = 1){
  P_sub <- lapply(seq_along(offsets),function(k){
    s_k <- surv_fun(exp(y+offsets[k]), area=area,
      tsf = tsf, censusinterval = censusinterval)
    sweep(G_sub[[area]][[k]], 2, s_k, "*")
  })
  Reduce("+",P_sub)/n_sub
}

