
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
plot_info <- read.csv("Data/plot_information.csv")

#Preparing data for IPM building and predicted vs observed comparison------------
#Converting area and site area to factors
pines_long$AREA <- factor(pines_long$AREA, 
                          levels = c("DW", "SCC", "RP"))
pines_long$SITEAREA <- factor(pines_long$SITEAREA, 
                         levels = c("DW1", "DW2A", "DW2B",
                                    "DW2C", "DW3", "SCC5", "RP1", 
                                    "RP2"))

#Calculating time since fire at census 3
#will be used for projections
census3_date <- min(as.Date(pines_long$START_DATE[
                  pines_long$CENSUS_NUM==3])) #census 3 date 
tsf_census3 <- time_length(census3_date - fire_date, "years")

#calculating total area sampled in each AREA
#will be used for calculating observed density (individuals per m^2)
area_sampled <- pines_long|>
  distinct(AREA,PLOTCODE, SDLAREA)|>
  group_by(AREA)|>
  summarise(TotalArea = sum(SDLAREA))

#Creating dataframe for number of cones found after fire
#will be used for building recruitment kernel for first year of study (census 1 and 2)
cones_after_fire <- plot_info|>
  select(OLDCODE, CONES1, PLTAREA)|>
  rename(PLOTCODE = OLDCODE)

#Creating dataframe for recruitment in first year of study 
# i.e.census 1 and 2 (within ~1 yr of fire)
#will be used for building recruitment kernel for first year of study (census 1 and 2)
recruits1 <- pines_long|>
  filter(CENSUS_NUM %in% c(1,2))|>
  group_by(PLOTCODE, AREA,
     SITEAREA, CENSUS_NUM, START_DATE, SDLAREA)|>
  summarise(NumRecruits = sum(COHORT==CENSUS_NUM))|>
  group_by(PLOTCODE, AREA, SITEAREA, SDLAREA)|>
  #summing up the number of recruits found in census 1 and 2
  summarise(NumRecruits = sum(NumRecruits))|>
  #joining with cones after fire dataframe
  left_join(cones_after_fire)|>
  ungroup()|>
  mutate(SmallPlot = as.numeric(SDLAREA==4))

#Creating dataframe for size (height) of first two cohorts at census 3
#will be used for building recruitment kernel for first year of study (census 1 and 2)
cohorts1_2_alive3_htmeas <- pines_long|>
  filter(COHORT %in% c(1,2) & CENSUS_NUM == 3)|>
  filter(STAT ==1 & !is.na(HT))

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
m_points <- 100 #number of mesh points
h <- (U-L)/m_points #bin width on log scale
y <- L+(1:m_points - 0.5)*h #meshpoints on log scale
z <- exp(y) #mesh points on raw scale
edges <- L + (0:m_points)*h #bins for size vector on log scale

#creating sub bins for each bin for the integration method
n_sub <- 10 #number of sub bins in each bin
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
growth_fun <- function(y_prime, y, area, tsf,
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
make_G_sub <- function(area, tsf, censusinterval = 1){
  lapply(offsets, function(d){
    outer(y, y + d, growth_fun, area = area, tsf = tsf,
          censusinterval = censusinterval)})
}

#function for creating the survival x growth matrix (P matrix)
#for a given AREA and time since fire value
make_P <- function(area, tsf, censusinterval = 1){

  #growth matrices for this AREA and year
  G_sub <- make_G_sub(area, tsf, censusinterval)

  #survival x growth at each starting sub-point
  P_sub <- lapply(seq_along(offsets), function(k){
    s_k <- surv_fun(exp(y + offsets[k]), area = area,
      tsf = tsf, censusinterval = censusinterval)
    sweep(G_sub[[k]], 2, s_k, "*")
  })

  #averaging over sub-points
  Reduce(`+`, P_sub) / n_sub
}

#checking that after averaging, 
# growth matrix column sums add up to 1 (or close to 1)
G_avg <- lapply(setNames(areas, areas), 
  function(a){Reduce("+", make_G_sub(a, tsf_census3))/n_sub})
sapply(G_avg, function(g){range(colSums(g))}) #all are close to 1

#Predicted vs observed comparison for survival-growth kernel------------------------
#Projecting population dynamics from census 3 onwards 
# using the survival-growth kernel and 
# comparing projections with observed outcomes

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
    MedianHT = median(HT, na.rm =T),
    HT_95 = quantile(HT, probs = 0.95, na.rm = T))|>
  left_join(area_sampled)|>
  mutate(Density = NumInds/TotalArea)|>
  mutate(TimeSinceFire = 
    time_length(START_DATE-fire_date, "years"))

#creating vector of size distribution at census 3 (n0)
cohorts1_2_alive3 <- pines_long|>
  filter(COHORT %in% c(1,2) & CENSUS_NUM == 3 &
        STAT == 1) #selecting cohort 1 & 2 individuals alive at census 3
make_n0_cohort_1_2 <- function(area){ #function for creating n0 for a given AREA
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

n0_cohort_1_2 <- lapply(setNames(areas, areas), make_n0_cohort_1_2)

#creating function for projecting populations with P matrix
project_P <- function(area, n_start, n_years){
  N <- matrix(NA, 
    nrow = m_points, 
      ncol = n_years + 1)   #one column per year
  N[, 1] <- n_start #first column = input size distribution
  for (k in 1:n_years){
    tsf <- tsf_census3 + (k - 1)
    N[, k + 1] <- make_P(area, tsf) %*% N[, k]
  }
  N
}

#generating projections
projections <- lapply(setNames(areas, areas),
      function(a){project_P(a, n0_cohort_1_2[[a]], n_years = 12)})

#calculating predicted population density for each AREA and year
pred_density <- lapply(projections, colSums)|> #density = sum of size distribution
  bind_rows()|> #converting to dataframe
  mutate(TimeSinceFire = (0:12)+tsf_census3)|> #adding time since fire column
  pivot_longer(DW:RP, #converting to long format
    names_to = "AREA", 
    values_to = "Density")

#Combining predicted and observed density into one dataframe
pred_density <- pred_density|>
  mutate(Type = "Predicted")
pred_obs_density <- observed|>
  ungroup()|>
  select(AREA, TimeSinceFire, Density)|>
  mutate(Type = "Observed")|>
  rbind(pred_density)

#function for quantiles of the size distribution from a population vector
quantile_ht <- function(n, prob =0.5){#default is median
  cum_p <- cumsum(n) / sum(n)    #cumulative proportion of individuals across size classes
  z[which.max(cum_p >= prob)]     #first size class where cumulative sum reaches prob%
}

#calculating median projected height for each year and AREA
pred_medianHT <- lapply(areas, function(a){
  N <- projections[[a]]
  tibble(AREA = a,
         Year = 0:(ncol(N) - 1),      #years since census 3 (0 = census 3)
         TimeSinceFire = tsf_census3 + Year,
         MedianHT = apply(N, 2, quantile_ht),
        HT_95 = apply(N, 2, quantile_ht, prob = 0.95))
})|>bind_rows()|>select(!Year)

#Combining predicted and observed density into one dataframe
pred_medianHT <- pred_medianHT|>
  mutate(Type = "Predicted")
pred_obs_medianHT <- observed|>
  ungroup()|>
  select(AREA, TimeSinceFire, MedianHT, HT_95)|>
  mutate(Type = "Observed")|>
  rbind(pred_medianHT)

#plotting
ggplot(pred_obs_density, 
        aes(TimeSinceFire, Density, fill=Type))+
  geom_point(pch = 21, size = 2, alpha = 0.8)+
  theme_bw()+xlab("Time Since Fire")+
  ylab("Density (individuals per m^2)")+
  facet_wrap(~AREA, nrow = 3, scales = "free")+
  ggtitle("Cohort 1 and 2 only, projections from census 3")

ggplot(pred_obs_medianHT, 
        aes(TimeSinceFire, MedianHT, fill=Type))+
  geom_point(pch = 21, size = 2, alpha = 0.8)+
  theme_bw()+xlab("Time Since Fire")+
  ylab("Median Height (cm)")+
  facet_wrap(~AREA, nrow = 3, scales = "free")+
  ggtitle("Cohort 1 and 2 only, projections from census 3")

ggplot(pred_obs_medianHT, 
        aes(TimeSinceFire, HT_95, fill=Type))+
  geom_point(pch = 21, size = 2, alpha = 0.8)+
  theme_bw()+xlab("Time Since Fire")+
  ylab("95% quantile Height (cm)")+
  facet_wrap(~AREA, nrow = 3, scales = "free")+
  ggtitle("Cohort 1 and 2 only, projections from census 3")

#Functions for creating recruitment kernel for year 2+-------------------------------
mSize0 <- rec_models[["mSize0"]]
m_Recruit2plus <- rec_models[["m_Recruit2plus"]]

#function for creating size distribution at first detection
make_c0 <- function(area, model = mSize0){
  
  #combining SCC and DW, as was done while fitting mSize0
  area_grp <- ifelse(area == "RP", "RP", "DW_SCC") 

  #creating new data for prediction
  new_data <- data.frame(AREA_combined = area_grp)

  #extracting fitted parameters for the size distribution at first detection
  mu <- predict(model, newdata = new_data, type = "response")
  sd <- predict(model, newdata = new_data, type = "disp")
  
   #ouputting probability of recruit being of size y
  #as the difference b/w CDF at y-h/2 and y+h/2
  pnorm(y+h/2, mu, sd) - pnorm(y-h/2, mu, sd)
}

#creating size distribution and checking that it sums to 1 for each AREA
c0 <- lapply(setNames(areas, areas), make_c0)
sapply(c0, sum)    #close to 1

#function for predicting number of recruits per unit area
#for time since fire > 2
rec_density <- function(area, tsf_rec,census_interval = 1,
   plot_area = 1,model = m_Recruit2plus){
  newdat <- data.frame(AREA = factor(area, levels = areas),
    TimeSinceFire = tsf_rec,Interval = census_interval, 
    SDLAREA = plot_area, PLOTCODE = NA)
  
  predict(model, newdata = newdat, 
    type = "response", re.form = NA)
}

#Predicted vs observed comparison for survival-growth + year 2+ recruitment kernel------------------------
#Projecting population dynamics from census 3 onwards 
# using the survival-growth kernel and recruitment kernel for yr 2+ 
# and comparing projections with observed outcomes

#calculating observed density 
# (number of individuals  per m^2)
# and median height, for each census x AREA combination
observed2 <- pines_long|>
  mutate(START_DATE = as.Date(START_DATE))|>
  group_by(AREA, CENSUS_NUM, START_DATE)|>
    filter(STAT == 1)|>
  distinct(IND_ID, .keep_all = T)|>
  summarise(NumInds = n(), 
    MedianHT = median(HT, na.rm =T),
    HT_95 = quantile(HT, probs = 0.95, na.rm = T))|>
  left_join(area_sampled)|>
  mutate(Density = NumInds/TotalArea)|>
  mutate(TimeSinceFire = 
    time_length(START_DATE-fire_date, "years"))

#creating vector of size distribution at census 3 (n0)
alive3 <- pines_long|>
  filter( CENSUS_NUM == 3 &
        STAT == 1) #selecting individuals alive at census 3

make_n0_allcohorts <- function(area){ #function for creating n0 for a given AREA
   #selecting area
  d <- alive3|>filter(AREA==area)
  
  #removing missing heights
  ht <- d$HT[!is.na(d$HT)] 

  #calculating proportion of individuals in each size (log ht) class
  props <- table(cut(log(ht), 
        breaks = edges,include.lowest = T))/length(ht)
  
  #outputting density per size class per unit area
  as.numeric(props)*nrow(d)/area_sampled$TotalArea[area_sampled$AREA==area]
}

n0_allcohorts <- lapply(setNames(areas, areas), make_n0_allcohorts)

#creating function for projecting populations with P+R matrix
project_PR <- function(area, n_start, n_years){
  N <- matrix(NA, nrow = m_points, ncol = n_years + 1)
  N[, 1] <- n_start
  for (k in 1:n_years){
    tsf <- tsf_census3 + (k - 1)
    N[, k + 1] <- make_P(area, tsf) %*% N[, k] +     #survivors, grown
                  rec_density(area, 2 + k) * make_c0(area)   #new recruits
  }
  N
}

#generating projections
projections2 <- lapply(setNames(areas, areas),
      function(a){project_PR(a, n0_allcohorts[[a]], n_years = 12)})

#calculating predicted population density for each AREA and year
pred_density2 <- lapply(projections2, colSums)|> #density = sum of size distribution
  bind_rows()|> #converting to dataframe
  mutate(TimeSinceFire = (0:12)+tsf_census3)|> #adding time since fire column
  pivot_longer(DW:RP, #converting to long format
    names_to = "AREA", 
    values_to = "Density")

#Combining predicted and observed density into one dataframe
pred_density2 <- pred_density2|>
  mutate(Type = "Predicted")
pred_obs_density2 <- observed2|>
  ungroup()|>
  select(AREA, TimeSinceFire, Density)|>
  mutate(Type = "Observed")|>
  rbind(pred_density2)

#function for quantiles of the size distribution from a population vector
quantile_ht <- function(n, prob =0.5){#default is median
  cum_p <- cumsum(n) / sum(n)    #cumulative proportion of individuals across size classes
  z[which.max(cum_p >= prob)]     #first size class where cumulative sum reaches prob%
}

#calculating median projected height for each year and AREA
pred_medianHT2 <- lapply(areas, function(a){
  N <- projections2[[a]]
  tibble(AREA = a,
         Year = 0:(ncol(N) - 1),      #years since census 3 (0 = census 3)
         TimeSinceFire = tsf_census3 + Year,
         MedianHT = apply(N, 2, quantile_ht),
        HT_95 = apply(N, 2, quantile_ht, prob = 0.95))
})|>bind_rows()|>select(!Year)

#Combining predicted and observed density into one dataframe
pred_medianHT2 <- pred_medianHT2|>
  mutate(Type = "Predicted")
pred_obs_medianHT2 <- observed2|>
  ungroup()|>
  select(AREA, TimeSinceFire, MedianHT, HT_95)|>
  mutate(Type = "Observed")|>
  rbind(pred_medianHT2)

#plotting
ggplot(pred_obs_density2, 
        aes(TimeSinceFire, Density, fill=Type))+
  geom_point(pch = 21, size = 2, alpha = 0.8)+
  theme_bw()+xlab("Time Since Fire")+
  ylab("Density (individuals per m^2)")+
  facet_wrap(~AREA, nrow = 3, scales = "free")+
  ggtitle("All cohorts, projections start from census 3")

ggplot(pred_obs_medianHT2, 
        aes(TimeSinceFire, MedianHT, fill=Type))+
  geom_point(pch = 21, size = 2, alpha = 0.8)+
  theme_bw()+xlab("Time Since Fire")+
  ylab("Median Height (cm)")+
  facet_wrap(~AREA, nrow = 3, scales = "free")+
  ggtitle("All cohorts, projections start from census 3")

ggplot(pred_obs_medianHT2, 
        aes(TimeSinceFire, HT_95, fill=Type))+
  geom_point(pch = 21, size = 2, alpha = 0.8)+
  theme_bw()+xlab("Time Since Fire")+
  ylab("95% quantile Height (cm)")+
  facet_wrap(~AREA, nrow = 3, scales = "free")+
  ggtitle("All cohorts, projections start from census 3")

#Functions for creating 1st yr recruitment kernel-----------------------------
mRecruit1 <- rec_models[["mRecruit1"]]
mSurv1 <- rec_models[["mSurv1"]]
mSize1 <- rec_models[["mSize1"]]
mCone <- cone_models[["mCone"]]
mSer <- cone_models[["mSer"]]

#Expected cone production per tree of height z
cones_per_tree <- function(z, area, model = mCone){
  newdat <- data.frame(AREA = 
    factor(area, levels = levels(model$frame$AREA)),
    HT = z , PLOTCODE =NA)
  predict(model, newdata = newdat, type = "response", re.form = NA)
}

#Proportion of trees that are serotinous
prop_serotinous <- function(area, model = mSer){
  newdat = data.frame(AREA = factor(area, levels = levels(model$frame$AREA)))
  predict(model, newdata = newdat, type = "response")

}

#expected cone density (cones per unit area) 
# produced by a population vector n
cone_dens <- function(n, area, serotinous_only = FALSE){
  cones <- sum(n * cones_per_tree(z, area))   #cones per tree x trees per unit area, summed over sizes
  if (serotinous_only) cones * prop_serotinous(area) else cones
}

#expected number of first-year recruits per unit area, 
# given number of cones and plot area
##cone_density: cones per m^2; CONES1 in the data was cones per 25 m^2
rec1_density <- function(cone_density,area,  plot_area = 1,
      small_plot = 0, cone_count_area = 25, model = mRecruit1){
  newdat <- data.frame(AREA = area, SDLAREA = plot_area,
    CONES1 = cone_density*cone_count_area, 
    SmallPlot = small_plot)
  
  predict(model, newdata = newdat, 
    type = "response")

}

#expected survival of first year recruits up to census 3
survival_1styr <- function(area, model = mSurv1){

  newdat <- data.frame(PLOTCODE = NA, 
    AREA =factor(area, levels = levels(model$frame$AREA)))
  
  predict(model, newdata = newdat, type ="response", re.form = NA)
}

#size distribution of first year recruits at census 3
make_c1 <- function(sitearea, model = mSize1, 
  data = cohorts1_2_alive3_htmeas){

  #factor levels as used when fitting mSize1
  #(levels if the column is a factor, alphabetical order if it is character)
  lv <- function(x) if (is.factor(x)) levels(x) else sort(unique(x))

  #AREA that the SITEAREA belongs to
  area <- unique(as.character(data$AREA[data$SITEAREA == sitearea]))

  #creating new data for prediction
  newdat <- data.frame(SITEAREA = 
    factor(sitearea, levels = lv(data$SITEAREA)),
      AREA   = factor(area, levels = lv(data$AREA)))

  #extracting distribution parameters
  mu    <- lin_pred(model, "mu", newdat, data)            #identity link
  sigma <- exp(lin_pred(model, "sigma", newdat, data))    #log link
  nu    <- lin_pred(model, "nu", newdat, data)            #identity link

  #outputting probability of being in the bin centred at y
  #as the difference b/w CDF at y+h/2 and y-h/2
  pSN1(y + h/2, mu, sigma, nu) - pSN1(y - h/2, mu, sigma, nu)
}

#checking that size distribution from make_c1 sums to 1 for each SITEAREA
sites <- unique(as.character(cohorts1_2_alive3_htmeas$SITEAREA))
sapply(sites, function(s) sum(make_c1(s))) #all are colse to 1

#Predicted vs observed comparison for full survival-growth + recruitment kernel------------------------
#Projecting population dynamics from starting from census 1
# using intial cone counts and the full survival-growth-recruitment kernel
# and comparing projections with observed outcomes

#Function for creating size distribution of first-year recruits at census 3,
# given the number of cones available after fire
make_n0_from_cones <- function(area){
  #predicted density of recruits per SITEAREA
  rec_by_site <- recruits1|>
    filter(AREA == area)|>
    mutate(pred_recruits = rec1_density(CONES1/25, 
      area = AREA, plot_area = SDLAREA,
      small_plot = SmallPlot))|>
    group_by(SITEAREA)|>
    summarise(rec = sum(pred_recruits))

  #predicted recruits x size distribution, summed over SITEAREAs
  size_dist <- Reduce(`+`, lapply(seq_len(nrow(rec_by_site)), function(i)
    rec_by_site$rec[i] * make_c1(as.character(rec_by_site$SITEAREA[i]))))

  size_dist * survival_1styr(area) / area_sampled$TotalArea[area_sampled$AREA == area]
}

#Predicting size distribution at the end of year 2
#Starting from cone counts after fire, and adding recruits from cohorts 3 and 4
n0_model <- lapply(setNames(areas, areas), function(a)
  make_n0_from_cones(a) +   #recruits from pre-fire cones (cohort 1 and 2)
  rec_density(a, tsf = 2) * make_c0(a))  #recruits from unkown source (cohort 3 & 4)

#predicted vs observed starting density and median height at census 3
rbind(predicted = sapply(n0_model, sum), observed = sapply(n0_allcohorts, sum))
rbind(predicted = sapply(n0_model, quantile_ht), observed = sapply(n0_allcohorts, quantile_ht))

#projecting population dynamics from census 3 onwards 
#using n0_model as starting size distribution
projections3 <- lapply(setNames(areas, areas), function(a)
  project_PR(a, n0_model[[a]], n_years = 12))


#calculating predicted population density for each AREA and year
pred_density3 <- lapply(projections3, colSums)|> #density = sum of size distribution
  bind_rows()|> #converting to dataframe
  mutate(TimeSinceFire = (0:12)+tsf_census3)|> #adding time since fire column
  pivot_longer(DW:RP, #converting to long format
    names_to = "AREA", 
    values_to = "Density")

#Combining predicted and observed density into one dataframe
pred_density3 <- pred_density3|>
  mutate(Type = "Predicted")
pred_obs_density3 <- observed2|>
  ungroup()|>
  select(AREA, TimeSinceFire, Density)|>
  mutate(Type = "Observed")|>
  rbind(pred_density3)

#function for quantiles of the size distribution from a population vector
quantile_ht <- function(n, prob =0.5){#default is median
  cum_p <- cumsum(n) / sum(n)    #cumulative proportion of individuals across size classes
  z[which.max(cum_p >= prob)]     #first size class where cumulative sum reaches prob%
}

#calculating median projected height for each year and AREA
pred_medianHT3 <- lapply(areas, function(a){
  N <- projections3[[a]]
  tibble(AREA = a,
         Year = 0:(ncol(N) - 1),      #years since census 3 (0 = census 3)
         TimeSinceFire = tsf_census3 + Year,
         MedianHT = apply(N, 2, quantile_ht),
        HT_95 = apply(N, 2, quantile_ht, prob = 0.95))
})|>bind_rows()|>select(!Year)

#Combining predicted and observed density into one dataframe
pred_medianHT3 <- pred_medianHT3|>
  mutate(Type = "Predicted")
pred_obs_medianHT3 <- observed2|>
  ungroup()|>
  select(AREA, TimeSinceFire, MedianHT, HT_95)|>
  mutate(Type = "Observed")|>
  rbind(pred_medianHT3)

#plotting
ggplot(pred_obs_density3, 
        aes(TimeSinceFire, Density, fill=Type))+
  geom_point(pch = 21, size = 2, alpha = 0.8)+
  theme_bw()+xlab("Time Since Fire")+
  ylab("Density (individuals per m^2)")+
  facet_wrap(~AREA, nrow = 3, scales = "free")+
  ggtitle("All cohorts,projections starting from cones")

ggplot(pred_obs_medianHT3, 
        aes(TimeSinceFire, MedianHT, fill=Type))+
  geom_point(pch = 21, size = 2, alpha = 0.8)+
  theme_bw()+xlab("Time Since Fire")+
  ylab("Median Height (cm)")+
  facet_wrap(~AREA, nrow = 3, scales = "free")+
   ggtitle("All cohorts, projections starting from cones")

ggplot(pred_obs_medianHT3, 
        aes(TimeSinceFire, HT_95, fill=Type))+
  geom_point(pch = 21, size = 2, alpha = 0.8)+
  theme_bw()+xlab("Time Since Fire")+
  ylab("95% quantile Height (cm)")+
  facet_wrap(~AREA, nrow = 3, scales = "free")+
  ggtitle("All cohorts, projections starting from cones")
