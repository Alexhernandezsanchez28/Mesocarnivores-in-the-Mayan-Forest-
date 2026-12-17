# Temporal partitioning analysis of mesocarnivore species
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
library(ggpubr)
library(mgcv)
library(forcats)

# Load data: Species interactions
dat <- read.csv("Species_data.csv", as.is = TRUE) %>% 
  filter(c(Species == "Nasua narica" | Species == "Leopardus pardalis")) %>% droplevels() %>%  #Change interacting species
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

# Where both species were detected at the same site during a session?
# List sites with at least a detection on a given session
site_Coa <- dat %>% filter(Species == "Nasua narica") %>% group_by(Session, Station) %>% 
  summarize(n = n()) 

site_Oce <- dat %>% filter(Species == "Leopardus pardalis") %>% group_by(Session, Station) %>% 
  summarize(n = n()) 

site <- semi_join(site_Coa, site_Oce, by = c("Session", "Station")) %>% 
  mutate(Sess_site = paste(Session, Station, sep = "_"))

# Add binary variable for presence of other species
dat$oth_sp <- NA
for(i in 1:nrow(dat)){
  dat$oth_sp[i] <- ifelse(paste(dat$Session[i], dat$Station[i], sep = "_") %in% site$Sess_site, 1,0)}
table(dat$Species, dat$oth_sp)

# Prepare data for model-based methods
# Merge time of deployment and retrieval + problems
site_Coa2 <- cov
site_Coa2$end <- ymd("2000-01-01")
for(i in 1:nrow(site_Coa2)){
  site_Coa2$end[i] <-  min(site_Coa2$Date_retr[i], 
                          site_Coa2$Problem9_from[i], 
                          na.rm = TRUE)}

# Create dataframe to store captures 
occasions_Coa <- vector("list", length = nrow(site_Coa2))
for(i in 1:nrow(site_Coa2)){
  occasions_Coa[[i]] <- data.frame(Session = site_Coa2$Session[i],
                                  site = site_Coa2$Station[i],
                                  start = seq(from = ymd_hms(paste(site_Coa2$Date_setup[i], "00:00:00", sep = " ")), 
                                              to = ymd_hms(paste(site_Coa2$end[i], "23:59:59", sep = " ")), by = '1 hour')
  ) %>% 
    mutate(end = c(start[2:length(start)], 
                   start[length(start)]+minutes(60))) }

occasions_Coa <- do.call(rbind.data.frame, occasions_Coa)
occasions_Coa$capt <- 0
occasions_Oce <- occasions_Coa

dat_Coa <- dat %>% filter(Species == "Nasua narica")
for(i in 1:nrow(dat_Coa)){
  occasions_Coa[occasions_Coa$Session == as.character(dat_Coa$Session[i]) &
                 occasions_Coa$site == as.character(dat_Coa$Station[i]) &
                 occasions_Coa$start <= dat_Coa$DateTimeOriginal[i] & 
                 occasions_Coa$end > dat_Coa$DateTimeOriginal[i], "capt"] <- 1}

# Format data 
occasions_Coa$Time <- hour(occasions_Coa$start)
occasions_Coa$oth_sp <- NA
for(i in 1:nrow(occasions_Coa)){
  occasions_Coa$oth_sp[i] <- ifelse(paste(occasions_Coa$Session[i], occasions_Coa$site[i], sep = "_") %in% site$Sess_site, 1,0)}
table(occasions_Coa$oth_sp, occasions_Coa$capt)

occasions_Coa$site <- as.factor(occasions_Coa$site)
occasions_Coa$oth_sp <- as.factor(occasions_Coa$oth_sp)

# Format data for cbind(success, failure)
occasions_Coa_cbind <- occasions_Coa %>% 
  group_by(site, Time, oth_sp) %>% 
  summarize(success = sum(capt),
            failure = n() - success)

# Store captures
dat_Oce <- dat %>% filter(Species == "Leopardus pardalis")
for(i in 1:nrow(dat_Oce)){
  occasions_Oce[occasions_Oce$Session == as.character(dat_Oce$Session[i]) &
                 occasions_Oce$site == as.character(dat_Oce$Station[i]) &
                 occasions_Oce$start <= dat_Oce$DateTimeOriginal[i] & 
                 occasions_Oce$end > dat_Oce$DateTimeOriginal[i], "capt"] <- 1}

# Format data 
occasions_Oce$Time <- hour(occasions_Oce$start)
occasions_Oce$oth_sp <- NA
for(i in 1:nrow(occasions_Oce)){
  occasions_Oce$oth_sp[i] <- ifelse(paste(occasions_Oce$Session[i], occasions_Oce$site[i], sep = "_") %in% site$Sess_site, 1,0)}
table(occasions_Oce$oth_sp, occasions_Oce$capt)

occasions_Oce$site <- as.factor(occasions_Oce$site)
occasions_Oce$oth_sp <- as.factor(occasions_Oce$oth_sp)

# Format data for cbind(success, failure)
occasions_Oce_cbind <- occasions_Oce %>% 
  group_by(site, Time, oth_sp) %>% 
  summarize(success = sum(capt),
            failure = n() - success)

# Run model: Coati
mod_trig_Coa <- mixed_model(fixed = cbind(success, failure) ~ cos(2*pi*Time/24)*oth_sp + sin(2*pi*Time/24)*oth_sp +
                             cos(2*pi*Time/12)*oth_sp + sin(2*pi*Time/12)*oth_sp, 
                           random = ~ 1 | site,
                           family = binomial(),
                           data = occasions_Coa_cbind,
                           iter_EM = 0) 
summary(mod_trig_Coa)

# Run model: Ocelot
mod_trig_Oce <- mixed_model(fixed = cbind(success, failure) ~ cos(2*pi*Time/24)*oth_sp + sin(2*pi*Time/24)*oth_sp +
                             cos(2*pi*Time/12)*oth_sp + sin(2*pi*Time/12)*oth_sp, 
                           random = ~ 1 | site,
                           family = binomial(),
                           data = occasions_Oce_cbind,
                           iter_EM = 0) 
summary(mod_trig_Oce)

newdat <- with(occasions_Coa_cbind, expand.grid(Time = seq(min(Time), 24, length.out = 48), 
                                               oth_sp = as.factor(c(0,1))))
cond_eff_Coa <- effectPlotData(mod_trig_Coa, newdat, marginal = TRUE)
cond_eff_Coa$Species <- "Nasua narica"


newdat <- with(occasions_Oce_cbind, expand.grid(Time = seq(min(Time), 24, length.out = 48), 
                                               oth_sp = as.factor(c(0,1))))
cond_eff_Oce <- effectPlotData(mod_trig_Oce, newdat, marginal = TRUE)
cond_eff_Oce$Species <- "Leopardus pardalis"

cond_eff <- rbind(cond_eff_Coa, cond_eff_Oce) %>% 
  mutate(oth_sp_labels = fct_recode(oth_sp, "Without the other species" = "0", "With the other species" = "1"))

cond_eff$Species <- factor(cond_eff$Species, levels = c("Nasua narica", "Leopardus pardalis"))

(pl_trig <- ggplot(cond_eff, aes(Time, plogis(pred), color=Species, group=Species)) +
    geom_ribbon(aes(ymin=plogis(low), ymax=plogis(upp), fill=Species), alpha=0.5, linewidth = 0.25) +
    geom_line(size=1) +
    labs(x = "Time of day (hour)", y = "Predicted activity pattern \n (probability)", title = "A: trigonometric GLMMs")+
    scale_color_manual(values = c("Nasua narica" = "#E69F00", "Leopardus pardalis" = "#0072B2"),
                       labels = c("Nasua narica" = expression(italic("Nasua narica")),
                         "Leopardus pardalis" = expression(italic("Leopardus pardalis")))) +
    scale_fill_manual(values = c("Nasua narica" = "#E69F00", "Leopardus pardalis" = "#0072B2"),
                      labels = c("Nasua narica" = expression(italic("Nasua narica")),
                        "Leopardus pardalis" = expression(italic("Leopardus pardalis")))) +
    theme_minimal()+
    theme(legend.position = "bottom",
          legend.title = element_blank(),
          plot.title = element_blank(),
          axis.line = element_line(colour = 'black', linetype = 'solid'),
          axis.ticks = element_line(colour = 'black', linetype = 'solid'),
          axis.title = element_text(size=9,face="bold"),
          panel.grid.minor.y = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = 'lightgrey', linetype = 'dashed', linewidth=0.5),
          panel.grid.minor.x = element_blank(),
          strip.text = element_text(face = "bold")) +
    scale_x_continuous(breaks=seq(0,24,4), labels=seq(0,24,4)) +
    facet_wrap(~oth_sp_labels, scales = "fixed"))

ggsave("Fig_Coa_Oce_patterns.jpg", plot = pl_trig, device = "jpeg", units = "cm", width = 24, height = 10, dpi = 600)


# Trigonometric GLMM (random intercept-only)
# Run model
mod_trig_Coa_null <- mixed_model(fixed = cbind(success, failure) ~ cos(2*pi*Time/24) + sin(2*pi*Time/24) +
                                  cos(2*pi*Time/12) + sin(2*pi*Time/12), 
                                random = ~ 1 | site,
                                family = binomial(),
                                data = occasions_Coa_cbind,
                                iter_EM = 0) 

# Run model
mod_trig_Oce_null <- mixed_model(fixed = cbind(success, failure) ~ cos(2*pi*Time/24) + sin(2*pi*Time/24) +
                                  cos(2*pi*Time/12) + sin(2*pi*Time/12), 
                                random = ~ 1 | site,
                                family = binomial(),
                                data = occasions_Oce_cbind,
                                iter_EM = 0) 

#AIC comparison
AIC(mod_trig_Coa_null, mod_trig_Coa)
AIC(mod_trig_Coa_null) - AIC(mod_trig_Coa)


AIC(mod_trig_Oce_null, mod_trig_Oce)
AIC(mod_trig_Oce_null) - AIC(mod_trig_Oce)

