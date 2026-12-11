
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

#setting upper and lower limits of kernel
L <- log(0.25) #slightly lower than min observed height
U <- log(1000) #roughly twice of max observed height

#setting bin width and selecting mesh points
m_points <- 200 #number of mesh points
h <- (U-L)/m_points #bin width on log scale
y <- L+(1:m_points - 0.5)*h #meshpoints on log scale
z <- exp(y) #mesh points on raw scale

#creating sub bins for each bin for the integration method
n_sub <- 5 #number of sub bins in each bin
offsets <- (((1:n_sub)-0.5)/n_sub)*h - (h/2) #position of sub bins within each bin, 
                                             #relative to the bin's mesh point (bin mid-point)
#Functions for creating survival-growth kernels-------------------------------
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

#function for creating the survival x growth matrix (P matrix)
#for a given AREA and time since fire value
make_P <- function(area, tsf, censusinterval = 1){

  #creating sub-matrices for each offset within each bin
  P_sub <- lapply(seq_along(offsets),function(k){
    s_k <- surv_fun(exp(y+offsets[k]), area=area,
      tsf = tsf, censusinterval = censusinterval)
    sweep(G_sub[[area]][[k]], 2, s_k, "*")
  })

  #averaging over sub bins for each bin to get final matrix
  Reduce("+",P_sub)/n_sub
}

#Predicted vs observed comparison for  survival-growth kernel------------------------
#Projecting population dynamics from census 3 onwards 
# using the survival-growth kernel and 
# comparing projections with observed outcomes

#calculating time since fire at census 3
census3_date <- min(as.Date(pines_long$START_DATE[
                  pines_long$CENSUS_NUM==3])) #census 3 date
tsf0 <- time_length(census3_date - fire_date, "years")

#calculating total area sampled in each AREA
area_sampled <- pines_long|>
  distinct(AREA,PLOTCODE, SDLAREA)|>
  group_by(AREA)|>
  summarise(TotalArea = sum(SDLAREA))

#calculating observed density 
# (number of individuals of cohort 1&2 alive per m^2)
# and median height, for each census x AREA combination
observed <- pines_long|>
  filter(COHORT%in% c(1,2))|>
  mutate(START_DATE = as.Date(START_DATE))|>
  group_by(AREA, CENSUS_NUM, START_DATE)|>
    filter(STAT == 1)|>
  distinct(IND_ID, .keep_all = T)|>
  summarise(NumInds = n(), 
    MedianHT = median(HT, na.rm =T))|>
  left_join(area_sampled)|>
  mutate(Density = NumInds/TotalArea)|>
  mutate(TimeSinceFire = 
    time_length(START_DATE-fire_date, "years"))

#creating vector of size distribution at census 3 (n0)
edges <- L + (0:m_points)*h #bins for size vector on log scale
cohorts1_2_alive3 <- pines_long|>
  filter(COHORT %in% c(1,2) & CENSUS_NUM == 3 &
        STAT == 1) #selecting cohort 1 & 2 individuals alive at census 3
make_n0 <- function(area){ #function for creating n0 for a given AREA
   #selecting area
  d <- cohorts1_2_alive3|>filter(AREA==area)
  
  #removing missing heights
  ht <- d$HT[!is.na(d$HT)] 

  #calculating proportion of individuals in each size (log ht) class
  props <- table(cut(log(ht), 
        breaks = edges,include.lowest = T))/length(ht)
  
  #outputting density per size class per unit area
  as.numeric(props)*nrow(d)/area_sampled$TotalArea[area_sampled$AREA==area]
}

n0 <- lapply(setNames(areas, areas), make_n0)

#creating function for projecting populations with P matrix
project_P <- function(area, n_start, n_years){
  N <- matrix(NA, 
    nrow = m_points, 
      ncol = n_years + 1)   #one column per year
  N[, 1] <- n_start #first column = input size distribution
  for (k in 1:n_years){
    tsf <- tsf0 + (k - 1)
    N[, k + 1] <- make_P(area, tsf) %*% N[, k]
  }
  N
}

#generating projections
projections <- lapply(setNames(areas, areas),
      function(a){project_P(a, n0[[a]], n_years = 12)})

#calculating predicted population density for each AREA and year
pred_density <- lapply(projections, colSums)|> #density = sum of size distribution
  bind_rows()|> #converting to dataframe
  mutate(TimeSinceFire = (0:12)+tsf0)|> #adding time since fire column
  pivot_longer(DW:RP, #converting to long format
    names_to = "AREA", 
    values_to = "Density")

ggplot(pred_density, aes(TimeSinceFire, Density))+
  geom_point()+facet_wrap(~AREA)+
  xlab("Time Since Fire")+
  ylab("Predicted Density per m^2")

#Combining predicted and observed density into one dataframe
pred_density <- pred_density|>
  mutate(Type = "Predicted")
pred_obs_density <- observed|>
  ungroup()|>
  select(AREA, TimeSinceFire, Density)|>
  mutate(Type = "Observed")|>
  rbind(pred_density)

#function for calculating median height (cm) from a population vector
median_ht <- function(n){
  cum_p <- cumsum(n) / sum(n)    #cumulative proportion of individuals across size classes
  z[which.max(cum_p >= 0.5)]     #first size class where it reaches 50%
}

#calculating median projected height for each year and AREA
pred_medianHT <- lapply(areas, function(a){
  N <- projections[[a]]
  tibble(AREA = a,
         Year = 0:(ncol(N) - 1),         #years since census 3 (0 = census 3)
         TimeSinceFire = tsf0 + Year,
         MedianHT = apply(N, 2, median_ht))
})|>bind_rows()|>select(!Year)

#Combining predicted and observed density into one dataframe
pred_medianHT <- pred_medianHT|>
  mutate(Type = "Predicted")
pred_obs_medianHT <- observed|>
  ungroup()|>
  select(AREA, TimeSinceFire, MedianHT)|>
  mutate(Type = "Observed")|>
  rbind(pred_medianHT)

#plotting
ggplot(pred_obs_density, 
        aes(TimeSinceFire, Density, fill=Type))+
  geom_point(pch = 21, size = 2, alpha = 0.8)+
  theme_bw()+xlab("Time Since Fire")+
  ylab("Density (individuals per m^2)")+
  facet_wrap(~AREA, nrow = 3, scales = "free")+
  ggtitle("Cohort 1 and 2 only")

ggplot(pred_obs_medianHT, 
        aes(TimeSinceFire, MedianHT, fill=Type))+
  geom_point(pch = 21, size = 2, alpha = 0.8)+
  theme_bw()+xlab("Time Since Fire")+
  ylab("Median Height (cm)")+
  facet_wrap(~AREA, nrow = 3, scales = "free")+
  ggtitle("Cohort 1 and 2 only")
