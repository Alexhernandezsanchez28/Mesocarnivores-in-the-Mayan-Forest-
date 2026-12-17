# Activity patterns analysis of mesocarnivore species
# Reproducible analysis script for supplementary materials of article:
# "Revealing spatiotemporal patterns and dynamics of mesocarnivores in the Mayan Forest at southeastern Mexico"

# This script was adapted from Iannarilli et al. (2024) and modified for the analyses presented in the associated publication. 
# The original code and this adaptation are distributed under the CC BY-NC-SA 4.0 License. 
# Original source: https://doi.org/10.13020/w1x9-3650.

# Load libraries
rm(list = ls())
set.seed(129)
library(dplyr)
library(lubridate)
library(GLMMadaptive)
library(lmtest)
library(ggpubr)


# Load data
Oce <- read.csv("Species_data.csv") %>% 
  filter(Species == "Leopardus pardalis") %>% #Change species name
  droplevels %>% 
  mutate(DateTimeOriginal = ymd_hms(DateTimeOriginal))

cov <- read.csv("CamSession.csv", as.is = TRUE) %>% 
  select(c(Session, Station, Date_setup, Date_retr, 
           Problem1_from, Problem1_to, Problem2_from, Problem2_to, 
           Problem3_from, Problem3_to, Problem4_from, Problem4_to, 
           Problem5_from, Problem5_to, Problem6_from, Problem6_to, 
           Problem7_from, Problem7_to, Problem8_from, Problem8_to, 
           Problem9_from, Problem9_to)) %>% 
  mutate(Date_setup = dmy(Date_setup),
         Date_retr = dmy(Date_retr),
         Problem1_from = dmy(Problem1_from),
         Problem1_to = dmy(Problem1_to),
         Problem2_from = dmy(Problem2_from),
         Problem2_to = dmy(Problem2_to),
         Problem3_from = dmy(Problem3_from),
         Problem3_to = dmy(Problem3_to),
         Problem4_from = dmy(Problem4_from),
         Problem4_to = dmy(Problem4_to),
         Problem5_from = dmy(Problem5_from),
         Problem5_to = dmy(Problem5_to),
         Problem6_from = dmy(Problem6_from),
         Problem6_to = dmy(Problem6_to),
         Problem7_from = dmy(Problem7_from),
         Problem7_to = dmy(Problem7_to),
         Problem8_from = dmy(Problem8_from),
         Problem8_to = dmy(Problem8_to),
         Problem9_from = dmy(Problem9_from),
         Problem9_to = dmy(Problem9_to))

# Merge time of deployment and retrieval + problems
site <- cov
site$end <- ymd("2000-01-01")
for(i in 1:nrow(site)){
  site$end[i] <-  min(site$Date_retr[i], 
                      site$Problem9_from[i], 
                      na.rm = TRUE)}

summary(site$Date_setup)
summary(site$end)

# Create dataframe to store captures 
# (model does not converge if using 30 minutes)
occasions <- vector("list", length = nrow(site))
for(i in 1:nrow(site)){
  occasions[[i]] <- data.frame(Site = site$Station[i],
                               start = seq(from = ymd_hms(paste(site$Date_setup[i], "00:00:00", sep = " ")), 
                                           to = ymd_hms(paste(site$end[i], "23:59:59", sep = " ")), 
                                           by = '60 min'
                               )) %>% 
    mutate(end = c(start[2:length(start)], 
                   start[length(start)]+minutes(60))) }

occasions <- do.call(rbind.data.frame, occasions)
occasions$capt <- 0
head(occasions)


# Store captures
for(i in 1:nrow(Oce)){
  occasions[occasions$Site == as.character(Oce$Station[i])
            & occasions$start <= Oce$DateTimeOriginal[i] 
            & occasions$end > Oce$DateTimeOriginal[i], "capt"] <- 1}
table(occasions$capt)

# Format data 
occasions$Time <- hour(occasions$start)
occasions$Site <- as.factor(occasions$Site)
nrow(occasions)

# Format data for cbind(success, failure)
occasions_cbind <- occasions %>% 
  group_by(Site, Time) %>% 
  summarize(success = sum(capt),
            failure = n() - success)
head(occasions_cbind)

# Unimodal 
unimodal <- mixed_model(fixed = cbind(success, failure) ~ cos(2*pi*Time/24) + sin(2*pi*Time/24), 
                        random = ~ cos(2*pi*Time/24) + sin(2*pi*Time/24) || Site,
                        family = binomial(),
                        data = occasions_cbind)
summary(unimodal)

# Bimodal 
bimodal <- mixed_model(fixed = cbind(success, failure) ~ cos(2*pi*Time/24) + sin(2*pi*Time/24)+
                         cos(2*pi*Time/12) + sin(2*pi*Time/12), 
                       random = ~ cos(2*pi*Time/24) + sin(2*pi*Time/24)+
                         cos(2*pi*Time/12) + sin(2*pi*Time/12) || Site,
                       family = binomial(),
                       data = occasions_cbind)
summary(bimodal)

null_mod <- mixed_model(fixed = cbind(success, failure) ~ 1, 
                        random = ~ 1 | Site,
                        family = binomial(),
                        data = occasions_cbind)
summary(null_mod)


# AICc comparison

#Model_info() function for mixed_model models
model_AICc <- function(..., data) {
  models <- list(...)
  names <- as.character(match.call(expand.dots = FALSE)$...)
  n <- nrow(data)
  
  results <- lapply(models, function(mod) {
    aic <- AIC(mod)
    k <- attr(logLik(mod), "df")
    aicc <- aic + (2 * k * (k + 1)) / (n - k - 1)
    list(aic = aic, aicc = aicc, k = k) })
  
  # Extract AICc and calculate weights
  aicc_vals <- sapply(results, function(x) x$aicc)
  delta <- aicc_vals - min(aicc_vals)
  weights <- exp(-0.5 * delta) / sum(exp(-0.5 * delta))
  
  # Build table
  table <- data.frame(
    Model = names,
    AIC = sapply(results, function(x) x$aic),
    AICc = aicc_vals,
    K = sapply(results, function(x) x$k),
    Akaike_Weight = round(weights, 4))
  
  table[order(table$AICc, decreasing = FALSE), ]}

model_AICc(null_mod, unimodal, bimodal, data = occasions_cbind)


# Build a new dataset 
newdat <- with(occasions_cbind, 
               expand.grid(Time = seq(min(Time), max(Time), length.out = 24)))

# Obtain the estimated activity curves
predict_unimodal <- effectPlotData(unimodal, newdat, marginal = FALSE) %>% 
  mutate(Model = "Unimodal")
predict_bimodal <- effectPlotData(bimodal, newdat, marginal = FALSE) %>% 
  mutate(Model = "Bimodal")
predict_cathemeral <- effectPlotData(null_mod, newdat, marginal = FALSE) %>% 
  mutate(Model = "Cathemeral")


# Join and plot results
pl_shapes <- predict_bimodal %>% 
  ggplot(., aes(x = Time, y = plogis(pred), group = Model, fill = Model)) +
  geom_line(aes(colour = Model), linewidth = 1) +
  geom_ribbon(aes(ymin = plogis(low), ymax = plogis(upp), colour = NULL), alpha = 0.3, linewidth = 0.25) +
  scale_color_manual(values = "#0072B2")+
  scale_fill_manual(values = "#0072B2")+
  #coord_cartesian(ylim = c(0, 0.00010)) +
  labs(x = "Time of day (hour)", y = "Predicted activity pattern \n (probability)", title =expression(italic("Leopardus pardalis")))+
  theme_minimal()+
  theme(legend.position = "",
        legend.title = element_blank(),
        legend.text = element_text(size=10),
        legend.margin=margin(0,0,5.0,0),
        legend.box.margin=margin(-5,-10,-10,-10),
        plot.title = element_text(size=10,face="bold"),
        axis.line = element_line(colour = 'black', linetype = 'solid'),
        axis.ticks = element_line(colour = 'black', linetype = 'solid'),
        axis.title = element_text(size=9,face="bold"),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = 'lightgrey', linetype = 'dashed', linewidth=0.5),
        panel.grid.minor.x = element_blank(),
        strip.text = element_text(size = 9, colour = "black", face = "bold", hjust = 0)) +
  #panel.grid.minor.x = element_line(colour='deepskyblue4', linetype = 'dotted', size=0.35))+
  scale_x_continuous(breaks=seq(0,23,length.out=7), labels=seq(0,24,4)) 
#scale_y_continuous(breaks=seq(0, 0.0001, length.out = 5), labels = scales::number_format(accumary = 0.0001))                     

pl_shapes

# Save plot
ggsave("Fig1_Oce_pattern.jpg", plot = pl_shapes, device = "jpeg", width = 12, height = 10,  units = "cm", dpi = 300)



# Effects of covariates on mesocarnivore activity patterns
# Analysis of categorical covariates: season

# Load libraries
rm(list = ls())
set.seed(129)
library(dplyr) 
library(lubridate) 
library(GLMMadaptive)
library(ggpubr)
library(mgcv)
library(forcats)
library(stringr)

# Load data
datF <- read.csv("Species_data.csv", as.is = TRUE) %>% 
  filter(Species == "Urocyon cinereoargenteus") %>% droplevels() %>%  #Change species name
  mutate(DateTimeOriginal = ymd_hms(DateTimeOriginal))

cov <- read.csv("CamSession.csv", as.is = TRUE) %>% 
  select(c(Session, Station, Date_setup, Date_retr, # Include the covariate to be analyzed
           Problem1_from, Problem1_to, Problem2_from, Problem2_to, 
           Problem3_from, Problem3_to, Problem4_from, Problem4_to, 
           Problem5_from, Problem5_to, Problem6_from, Problem6_to, 
           Problem7_from, Problem7_to, Problem8_from, Problem8_to, 
           Problem9_from, Problem9_to)) %>% 
  mutate(Date_setup = dmy(Date_setup),
         Date_retr = dmy(Date_retr),
         Problem1_from = dmy(Problem1_from),
         Problem1_to = dmy(Problem1_to),
         Problem2_from = dmy(Problem2_from),
         Problem2_to = dmy(Problem2_to),
         Problem3_from = dmy(Problem3_from),
         Problem3_to = dmy(Problem3_to),
         Problem4_from = dmy(Problem4_from),
         Problem4_to = dmy(Problem4_to),
         Problem5_from = dmy(Problem5_from),
         Problem5_to = dmy(Problem5_to),
         Problem6_from = dmy(Problem6_from),
         Problem6_to = dmy(Problem6_to),
         Problem7_from = dmy(Problem7_from),
         Problem7_to = dmy(Problem7_to),
         Problem8_from = dmy(Problem8_from),
         Problem8_to = dmy(Problem8_to),
         Problem9_from = dmy(Problem9_from),
         Problem9_to = dmy(Problem9_to))

# Extract Season information from Session column
datF$Season <- as.factor(str_extract(datF$Session, "Dry|Rainy"))

# Merge time of deployment and retrieval + problems
site <- cov
site$end <- ymd("2000-01-01")
for(i in 1:nrow(site)){
  site$end[i] <-  min(site$Date_retr[i], 
                      site$Problem9_from[i], 
                      na.rm = TRUE)}

# Create dataframe to store captures 
occasions <- vector("list", length = nrow(site))
for(i in 1:nrow(site)){
  occasions[[i]] <- data.frame(Session = site$Session[i],
                               Site = site$Station[i],
                               start = seq(from = ymd_hms(paste(site$Date_setup[i], "00:00:00", sep = " ")), 
                                           to = ymd_hms(paste(site$end[i], "23:59:59", sep = " ")), by = '60 min'
                               ) ) %>% 
    mutate(end = c(start[2:length(start)], 
                   start[length(start)]+minutes(60))) }

occasions <- do.call(rbind.data.frame, occasions)
occasions$capt <- 0

# Store captures
for(i in 1:nrow(datF)){
  occasions[occasions$Session == as.character(datF$Session[i]) & occasions$Site == as.character(datF$Station[i]) &
              occasions$start <= datF$DateTimeOriginal[i] & occasions$end > datF$DateTimeOriginal[i], "capt"] <- 1
}

# Format data 
occasions$Time <- hour(occasions$start)
occasions$Season <- as.factor(str_extract(occasions$Session, "Dry|Rainy"))
table(occasions$Season, occasions$capt)

occasions$Site <- as.factor(occasions$Site)

# Format data for cbind(success, failure)
occasions_cbind <- occasions %>% 
  group_by(Site, Time, Season) %>% 
  summarize(success = sum(capt),
            failure = n() - success)

head(occasions_cbind)

# Run model
trig_rand_int <- mixed_model(fixed = cbind(success, failure) ~ 
                               cos(2 * pi * Time/24) * Season +
                               sin(2 * pi * Time/24) * Season +
                               sin(2 * pi * Time/12) * Season +
                               cos(2 * pi * Time/12) * Season ,
                             random = ~  1  |   Site,
                             data = occasions_cbind, 
                             family = binomial(), 
                             iter_EM = 0)
summary(trig_rand_int)

# Run model
trig_rand_int_no_cov <- mixed_model(fixed = cbind(success, failure) ~ 
                                      cos(2 * pi * Time/24) +
                                      sin(2 * pi * Time/24) +
                                      sin(2 * pi * Time/12) +
                                      cos(2 * pi * Time/12),
                                    random = ~  1  |   Site,
                                    data = occasions_cbind, 
                                    family = binomial(), 
                                    iter_EM = 0)

summary(trig_rand_int_no_cov)


# AICc comparison

#Model_info() function for mixed_model models
model_AICc <- function(..., data) {
  models <- list(...)
  names <- as.character(match.call(expand.dots = FALSE)$...)
  n <- nrow(data)
  
  results <- lapply(models, function(mod) {
    aic <- AIC(mod)
    k <- attr(logLik(mod), "df")
    aicc <- aic + (2 * k * (k + 1)) / (n - k - 1)
    list(aic = aic, aicc = aicc, k = k) })
  
  # Extract AICc and calculate weights
  aicc_vals <- sapply(results, function(x) x$aicc)
  delta <- aicc_vals - min(aicc_vals)
  weights <- exp(-0.5 * delta) / sum(exp(-0.5 * delta))
  
  # Build table
  table <- data.frame(
    Model = names,
    AIC = sapply(results, function(x) x$aic),
    AICc = aicc_vals,
    K = sapply(results, function(x) x$k),
    Akaike_Weight = round(weights, 4))
  
  table[order(table$AICc, decreasing = FALSE), ]}

model_AICc(trig_rand_int, trig_rand_int_no_cov, data = occasions_cbind)


# Build estimate of activity
newdat <- with(occasions_cbind, 
               expand.grid(Time = seq(min(Time), 24, length.out = 48), 
                           Season = levels(Season)))
pred_rand_int <- effectPlotData(trig_rand_int, newdat, marginal = FALSE) 

# Plot
(pl_trig <- ggplot(pred_rand_int, aes(Time, plogis(pred))) +
    geom_ribbon(aes(ymin = plogis(low), ymax = plogis(upp), color = Season, fill = Season), alpha = 0.3, linewidth = 0.25) +
    geom_line(aes(color = Season), linewidth = 1) +
    scale_color_manual(values = c("orange", "darkgreen")) +
    scale_fill_manual(values = c("orange", "darkgreen")) +
    coord_cartesian(ylim = c(0, 0.0006)) +
    labs(x = "Time of day (hour)", y = "Predicted activity pattern \n (probability)", title =expression(italic("Urocyon cinereoargenteus")))+
    theme_minimal()+
    theme(legend.position = "bottom",
          legend.title = element_blank(),
          legend.text = element_text(size=10),
          legend.margin=margin(0,0,5.0,0),
          legend.box.margin=margin(-5,-10,-10,-10),
          plot.title = element_text(size=10,face="bold"),
          axis.line = element_line(colour = 'black', linetype = 'solid'),
          axis.ticks = element_line(colour = 'black', linetype = 'solid'),
          axis.title = element_text(size=9,face="bold"),
          panel.grid.minor.y = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = 'lightgrey', linetype = 'dashed', linewidth=0.5),
          panel.grid.minor.x = element_blank(),
          strip.text = element_text(size = 9, colour = "black", face = "bold", hjust = 0)
    ) +
    scale_x_continuous(breaks=seq(0,23,length.out=7), labels=seq(0,24,4))) 

# Save plot
ggsave("Fig_Fox_Sea_patterns.jpg", plot = pl_trig, device = "jpeg", width = 12, height = 10, units = "cm", dpi = 300)



# Analysis of continuous covariates: distance to the edge
# Load libraries
rm(list = ls())
set.seed(129)
library(dplyr) 
library(lubridate) 
library(GLMMadaptive)
library(ggpubr)
library(mgcv)
library(forcats)
library(stringr)

# Load data
datO <- read.csv("Species_data.csv", as.is = TRUE) %>% 
  filter(Species == "Leopardus pardalis") %>% droplevels() %>%  
  mutate(DateTimeOriginal = ymd_hms(DateTimeOriginal))

cov <- read.csv("CamSession.csv", as.is = TRUE) %>% 
  select(c(Session, DistEdge, Station, Date_setup, Date_retr, 
           Problem1_from, Problem1_to, Problem2_from, Problem2_to, 
           Problem3_from, Problem3_to, Problem4_from, Problem4_to, 
           Problem5_from, Problem5_to, Problem6_from, Problem6_to, 
           Problem7_from, Problem7_to, Problem8_from, Problem8_to, 
           Problem9_from, Problem9_to)) %>% 
  mutate(Date_setup = dmy(Date_setup),
         Date_retr = dmy(Date_retr),
         Problem1_from = dmy(Problem1_from),
         Problem1_to = dmy(Problem1_to),
         Problem2_from = dmy(Problem2_from),
         Problem2_to = dmy(Problem2_to),
         Problem3_from = dmy(Problem3_from),
         Problem3_to = dmy(Problem3_to),
         Problem4_from = dmy(Problem4_from),
         Problem4_to = dmy(Problem4_to),
         Problem5_from = dmy(Problem5_from),
         Problem5_to = dmy(Problem5_to),
         Problem6_from = dmy(Problem6_from),
         Problem6_to = dmy(Problem6_to),
         Problem7_from = dmy(Problem7_from),
         Problem7_to = dmy(Problem7_to),
         Problem8_from = dmy(Problem8_from),
         Problem8_to = dmy(Problem8_to),
         Problem9_from = dmy(Problem9_from),
         Problem9_to = dmy(Problem9_to))

# Extract DistEdge information from Session column
datO$DistEdge <- as.numeric(datO$DistEdge)

# Merge time of deployment and retrieval + problems
site <- cov
site$end <- ymd("2000-01-01")
for(i in 1:nrow(site)){
  site$end[i] <-  min(site$Date_retr[i], 
                      site$Problem9_from[i], 
                      na.rm = TRUE)}

# Create dataframe to store captures 
occasions <- vector("list", length = nrow(site))
for(i in 1:nrow(site)){
  occasions[[i]] <- data.frame(DistEdge = site$DistEdge[i],
                               Site = site$Station[i],
                               start = seq(from = ymd_hms(paste(site$Date_setup[i], "00:00:00", sep = " ")), 
                                           to = ymd_hms(paste(site$end[i], "23:59:59", sep = " ")), by = '60 min'
                               ) ) %>% 
    mutate(end = c(start[2:length(start)], 
                   start[length(start)]+minutes(60))) }

occasions <- do.call(rbind.data.frame, occasions)
occasions$capt <- 0

# Store captures
for(i in 1:nrow(datO)){
  occasions[occasions$DistEdge == as.numeric(datO$DistEdge[i]) & occasions$Site == as.character(datO$Station[i]) &
              occasions$start <= datO$DateTimeOriginal[i] & occasions$end > datO$DateTimeOriginal[i], "capt"] <- 1}

# Format data 
occasions$Time <- hour(occasions$start)
occasions$DistEdge <- as.numeric(occasions$DistEdge)
table(occasions$DistEdge, occasions$capt)

occasions$Site <- as.factor(occasions$Site)

# Format data for cbind(success, failure)
occasions_cbind <- occasions %>% 
  group_by(Site, Time, DistEdge) %>% 
  summarize(success = sum(capt),
            failure = n() - success)

occasions_cbind$DistEdge_scaled <- (round(scale(occasions_cbind$DistEdge),digits = 3))

# Random intercept-only trigonometric GLMM
mod_trig_cont <- mixed_model(fixed = cbind(success, failure) ~ 
                               cos(2 * pi * Time/24) * DistEdge_scaled + 
                               sin(2 * pi * Time/24) * DistEdge_scaled +
                               sin(2 * pi * Time/12) * DistEdge_scaled + 
                               cos(2 * pi * Time/12) * DistEdge_scaled,
                             random = ~  1  |   Site,
                             data = occasions_cbind, 
                             family = binomial(), 
                             iter_EM = 0)
summary(mod_trig_cont)

# Null random intercept-only trigonometric GLMM
mod_trig_cont_null <- mixed_model(fixed = cbind(success, failure) ~ cos(2 * pi * Time/24) + sin(2 * pi * Time/24) +
                                    sin(2 * pi * Time/12) + cos(2 * pi * Time/12),
                                  random = ~  1  |   Site,
                                  data = occasions_cbind, 
                                  family = binomial(), 
                                  iter_EM = 0)
summary(mod_trig_cont_null)

#AICc comparison

#Model_info() function for mixed_model models
model_AICc <- function(..., data) {
  models <- list(...)
  names <- as.character(match.call(expand.dots = FALSE)$...)
  n <- nrow(data)
  
  results <- lapply(models, function(mod) {
    aic <- AIC(mod)
    k <- attr(logLik(mod), "df")
    aicc <- aic + (2 * k * (k + 1)) / (n - k - 1)
    list(aic = aic, aicc = aicc, k = k) })
  
  # Extract AICc and calculate weights
  aicc_vals <- sapply(results, function(x) x$aicc)
  delta <- aicc_vals - min(aicc_vals)
  weights <- exp(-0.5 * delta) / sum(exp(-0.5 * delta))
  
  # Build table
  table <- data.frame(
    Model = names,
    AIC = sapply(results, function(x) x$aic),
    AICc = aicc_vals,
    K = sapply(results, function(x) x$k),
    Akaike_Weight = round(weights, 4))
  
  table[order(table$AICc, decreasing = FALSE), ]}

model_AICc(mod_trig_cont, mod_trig_cont_null, data = occasions_cbind)

# Create a new dataset for the estimates
newdat <- with(occasions_cbind, 
               expand.grid(Time = seq(min(Time), 24, length.out = 48),
                           DistEdge_scaled = quantile(DistEdge_scaled, probs = c(0.025, 0.5, 0.975)),
                           Site = NA # Site does not matter
               )) %>% 
  mutate(DistEdge_scaled_ft = as.factor(DistEdge_scaled),
         DistEdge_scaled_ft = fct_recode(DistEdge_scaled_ft, 
                                         "Near" = levels(DistEdge_scaled_ft)[1], 
                                         "Intermediate" = levels(DistEdge_scaled_ft)[2], 
                                         "Far" = levels(DistEdge_scaled_ft)[3]))

# Trigonometric estimates
cond_eff_cont <- effectPlotData(mod_trig_cont, newdat, marginal = FALSE) %>% 
  mutate(pred = plogis(pred),
         low = plogis(low),
         upp = plogis(upp),
         Model = "Trig GLMM")

pred_cont <- cond_eff_cont

# Plot results
(pl_trig <- ggplot(pred_cont, aes(Time, pred)) +
    geom_ribbon(aes(ymin = low, ymax = upp, color = DistEdge_scaled_ft, fill = DistEdge_scaled_ft), alpha = 0.3, linewidth = 0.25) +
    geom_line(aes(color = DistEdge_scaled_ft), linewidth = 1) +
    scale_color_manual(values = c(Near = "orange", Intermediate = "darkgreen", Far = "#0072B2")) +
    scale_fill_manual(values = c(Near = "orange", Intermediate = "darkgreen", Far = "#0072B2")) +
    labs(x = "Time of day (hour)", y = "Predicted activity pattern \n (probability)",title = expression(italic("Leopardus pardalis")))+
    coord_cartesian(ylim = c(0, 0.003)) +
    theme_minimal()+
    theme(legend.position = "bottom",
          legend.title = element_blank(),
          legend.text = element_text(size=10),
          legend.margin=margin(0,0,5.0,0),
          legend.box.margin=margin(-5,-10,-10,-10),
          plot.title = element_text(size=10,face="bold"),
          axis.line = element_line(colour = 'black', linetype = 'solid'),
          axis.ticks = element_line(colour = 'black', linetype = 'solid'),
          axis.title = element_text(size=9,face="bold"),
          panel.grid.minor.y = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = 'lightgrey', linetype = 'dashed', linewidth=0.5),
          panel.grid.minor.x = element_blank(),
          strip.text = element_text(size = 9, colour = "black", face = "bold", hjust = 0) ) +
    scale_x_continuous(breaks=seq(0,23,length.out=7), labels=seq(0,24,4)) 
  #scale_y_continuous(breaks=seq(0, 0.001, length.out = 5), labels = scales::number_format(accuracy = 0.0001))  
)

# Save plot
ggsave("Fig_Oce_DistEdge_patterns.jpg", plot = pl_trig, device = "jpeg", width = 12, height = 10, units = "cm", dpi = 600)




