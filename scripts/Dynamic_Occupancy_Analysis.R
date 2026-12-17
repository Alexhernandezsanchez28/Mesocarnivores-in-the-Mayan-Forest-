# Dynamic occupancy analysis of mesocarnivore species
# Reproducible analysis script for supplementary materials of article:
# "Revealing spatiotemporal patterns and dynamics of mesocarnivores in the Mayan Forest at southeastern Mexico"


# Input files must be placed in the working directory unless a path is specified.

# 1. Initialize session and load required packages
rm(list = ls())
library(camtrapR)
library(tidyverse)
library(unmarked)
library(AICcmodavg)
library(usdm)
library(ggplot2)


# 2. Import detection histories and assemble species-specific matrices
Table <- read.csv("Species_data.csv")

Detec_hist <- "C:/Users/HP/Documents/Mesocarnivores/Matrices/" #Specify the working directory path
ylist <- lapply(unique(Table$Species), function(sp) {
  archivo <- file.path(Detec_hist, paste0(sp, ".csv"))
  as.matrix(read.csv(archivo, row.names = 1))
})

names(ylist) <- unique(Table$Species)

Oce<-ylist$`Leopardus pardalis`
Coa <- ylist$`Nasua narica`
GFox <- ylist$`Urocyon cinereoargenteus`
Yag <- ylist$`Herpailurus yagouaroundi`
Rac <- ylist$`Procyon lotor`
Tay <- ylist$`Eira barbara`
Mar <- ylist$`Leopardus wiedii`


# 3. Prepare site-level covariates and assess multicollinearity (VIF threshold = 3)
cov <- read.csv("Covariates.csv")

cov.num <- cov %>% select(where(is.numeric)) %>% scale() %>% as.data.frame()
VIF.mat <- vifstep(cov.num, th = 3)
VIF.usdm <- VIF.mat@results
print(VIF.usdm)
cov.fac <- cov %>% select(where(is.character))
covs <- data.frame(cov.fac, cov.num)


# 4. Import observation-level covariates (pre-standardized matrices)
Rainreal <- read.csv("Rain_real.csv")
Rainstand <- read.csv("Rain_stand.csv")

Tempreal <- read.csv("Temp_real.csv")
Tempstand <- read.csv("Temp_stand.csv")

Lillustand <- read.csv("Ilulun_stand.csv")

obs.covs <- list(Rain = Rainstand, Temp = Tempstand, Lillu = Lillustand)


# 5. Prepare primary-period covariates for 19 sampling seasons
trendseason <- matrix(rep(seq_len(19), nrow(Oce)), nrow = nrow(Oce), ncol = 19, byrow = TRUE)

NDVI500real <- read.csv("NDVI500_real.csv")
NDVI500stand <- read.csv("NDVI500_stand.csv")

NDVI1000real <- read.csv("NDVI1000_real.csv")
NDVI1000stand <- read.csv("NDVI1000_stand.csv")

yearly.site.covs <- list(Season = trendseason, N500 = NDVI500stand, N1000 = NDVI1000stand)


###################################OCELOT#######################################

# 6. Construct the multi-season occupancy data object
# Confirm identical site ordering and appropriate observation/primary-period dimensions.
umfOce <- unmarkedMultFrame(y = Oce, siteCovs = covs, yearlySiteCovs = yearly.site.covs,
                           obsCovs = obs.covs, numPrimary = 19)
summary(umfOce)


# 7. Stage 1: Fit candidate detection models with constant ecological parameters
(p.NullOce <- colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~1, data = umfOce, control = list(trace = 1)))

(p.FullOce<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain+Temp+Lillu+Season+Veg+N1000, data=umfOce, control = list(trace = 1)))

(p.EnvOce<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain+Temp+Lillu, data=umfOce, control = list(trace = 1)))

(p.TempOce<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp, data=umfOce, control = list(trace = 1)))

(p.HabOce<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Season+Veg+N1000, data=umfOce, control = list(trace = 1)))

(p.VegOce<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Veg, data=umfOce, control = list(trace = 1)))

(p.CombOce<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp+Veg, data=umfOce, control = list(trace = 1)))

canmodpOce <- list(p.NullOce, p.FullOce, p.EnvOce, p.TempOce, p.HabOce, p.VegOce, p.CombOce)
modnampOce <- c("Null", "Full", "Env", "Temp", "Hab", "Veg", "Comb")
p.Oce <- aictab(cand.set = canmodpOce, modnames = modnampOce, second.ord = TRUE)
print(p.Oce)


# 8. Stage 2: Evaluate initial occupancy covariates, retaining the the best-fitting detection model
(psi.FullOce<- colext(psiformula = ~Veg+NDVI1000+Dist+DistRoad+DistEdge, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp, data=umfOce, control = list(maxit = 1000, trace = 1)))

(psi.HabOce<-colext(psiformula = ~Veg+NDVI1000, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp, data=umfOce, control = list(trace = 1)))

(psi.NDVI1000Oce<- colext(psiformula = ~NDVI1000, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp, data=umfOce, control = list(trace = 1)))

(psi.AntOce<- colext(psiformula = ~Dist+DistRoad+DistEdge, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp, data=umfOce, control = list(trace = 1)))

(psi.DistEdgeOce<- colext(psiformula = ~DistEdge, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp, data=umfOce, control = list(trace = 1)))

(psi.CombOce<- colext(psiformula = ~NDVI1000+DistEdge, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp, data=umfOce, control = list(trace = 1)))

canmodpsiOce <- list(p.TempOce, psi.FullOce, psi.HabOce, psi.NDVI1000Oce, psi.AntOce, psi.DistEdgeOce, psi.CombOce)
modnampsiOce <- c("Temp", "Full", "Habitat", "NDVI1000", "AnthrDist", "DistEdge", "Combined")
psi.Oce <- aictab(cand.set = canmodpsiOce, modnames = modnampsiOce, second.ord = TRUE)
print(psi.Oce)


# 9. Stage 3: Evaluate colonization and extinction covariates, retaining the best-fitting occupancy model

(gam.FullOce<-colext(psiformula = ~1, gammaformula = ~Season+Veg+N1000+DistEdge+DistRoad+Dist, epsilonformula = ~1, pformula = ~Temp, data=umfOce, control = list(trace = 1)))

(gam.CombOce<-colext(psiformula = ~1, gammaformula = ~Season+DistRoad, epsilonformula = ~1, pformula = ~Temp, data=umfOce, control = list(trace = 1)))

(eps.FullOce<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~Season+Veg+N1000+DistEdge+DistRoad+Dist, pformula = ~Temp, data=umfOce, control = list(trace = 1)))

(eps.CombOce<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~Season+DistEdge, pformula = ~Temp, data=umfOce, control = list(trace = 1)))

(gameps.CombOce<-colext(psiformula = ~1, gammaformula = ~DistRoad, epsilonformula = ~Season+DistEdge, pformula = ~Temp, data=umfOce, control = list(trace = 1)))

canmodgamepsOce <- list(p.TempOce, gam.FullOce, gam.CombOce, eps.FullOce, eps.CombOce, gameps.CombOce)
modnamgamepsOce <- c("Temp", "FullCol", "CombCol", "FullExt", "CombExt", "CombColExt")
gameps.Oce <- aictab(cand.set = canmodgamepsOce, modnames = modnamgamepsOce, second.ord = TRUE)
print(gameps.Oce)


# 10. Summarize the selected best-fitting model and extract uncertainty estimates
summary(eps.CombOce)

for (parameter in c("psi", "col", "ext", "det")) print(confint(eps.CombOce, type = parameter, level = 0.95))

# These linear combinations represent specific covariate settings, not overall averages.
for (parameter in c("psi", "col", "ext", "det")) {
  coefficients <- switch(parameter, psi = 1, col = 1, ext = c(1, 1, 1), det = c(1, 1))
  estimate <- backTransform(linearComb(eps.CombOce, coefficients, type = parameter))
  print(estimate)
  print(confint(estimate))}


# 11. Assess goodness of fit using a parametric bootstrap (1,000 simulations)
boot.c1 <- mb.gof.test(eps.CombOce, print.table = TRUE, nsim = 1000,
                       plot.hist = TRUE, plot.seasons = FALSE)


# 12. Plot predicted detection probability
n_obs <- 2052
temp_seq <- seq(min(unlist(Tempstand)), max(unlist(Tempstand)), length.out = 100)

newdata_list <- lapply(temp_seq, function(t) {
  data.frame(Temp = rep(t, n_obs))})

pred_list <- lapply(newdata_list, function(nd) {
  predict(eps.CombOce, type = "det", newdata = nd)})

pred_df <- bind_rows(pred_list) %>%
  group_by(grupo = rep(1:100, each = n_obs)) %>%
  summarise(
    Predicted = mean(Predicted),
    lower = mean(lower),
    upper = mean(upper))

pred_df$Temp_real <- seq(min(unlist(Tempreal)), max(unlist(Tempreal)), length.out = 100)

TempOce <- ggplot(pred_df, aes(x = Temp_real, y = Predicted)) +
  geom_line(color = "#0072B2", linewidth = 1.2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#0072B2", alpha = 0.3) +
  labs(x = "Temperature (°C)", y = "Detection probability (p)") +
  scale_x_continuous(breaks = c(18, 22, 26, 30)) +
  theme_minimal(base_size = 13) +
  theme(
    axis.title.x = element_text(margin = margin(t = 5)),  
    axis.title.y = element_text(margin = margin(r = 5)),   
    strip.text = element_text(size = 12, face = "bold", color = "black", margin = margin(t = 0.5, b = 0.5)),
    strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.margin=margin(t=0.2,r=0.2,b=0.1,l=0.1, unit="cm"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks.length = unit(5, "pt"),  
    axis.ticks = element_line(color = "black", size = 0.5))+
  ylim(0, 1)

TempOce

ggsave("Figure1Oce.jpg", plot = TempOce, width = 11, height = 8, units = "cm", dpi = 300)


# 13. Plot predicted extinction probability
media_edge <- mean(cov$DistEdge, na.rm = TRUE)
sd_edge <- sd(cov$DistEdge, na.rm = TRUE)

distedge_real <- seq(min(cov$DistEdge, na.rm = TRUE), max(cov$DistEdge, na.rm = TRUE), length.out = 100)
distedge_std <- (distedge_real - media_edge) / sd_edge

pred_epsOce <- predict(eps.CombOce, type = "ext", newdata = data.frame(DistEdge = distedge_std, Season = 0))
pred_epsOce$DistEdge_real <- distedge_real

DistEdgeOce <- ggplot(pred_epsOce, aes(x = distedge_real, y = Predicted)) +
  geom_line(color = "#E69F00", linewidth = 1.2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.3, fill = "#E69F00") +
  labs(x = "Distance to the edge (m)", y = "Extinction probability (ε)") +
  theme_minimal(base_size = 13)+
  theme(
    axis.title.x = element_text(margin = margin(t = 5)),  
    axis.title.y = element_text(margin = margin(r = 5)),
    strip.text = element_text(size = 12, face = "bold", color = "black", margin = margin(t = 0.5, b = 0.5)),
    strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.margin=margin(t=0.2,r=0.4,b=0.1,l=0.1, unit="cm"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks.length = unit(5, "pt"), 
    axis.ticks = element_line(color = "black", size = 0.5))+
  scale_x_continuous(breaks=seq(6000,30000,8000), labels=seq(6000,30000,8000)) + 
  ylim(0.00, 1.00)

DistEdgeOce

ggsave("Figure2Oce.jpg", plot = DistEdgeOce, width = 11, height = 8, units = "cm", dpi = 300)


# 14. Plot seasonal variation in predicted extinction probability
season_labels <- c("Dry14", "Rainy14", "Dry15", "Rainy15", "Dry16", "Rainy16",
                   "Dry17", "Rainy17", "Dry18", "Rainy18", "Dry19", "Rainy19",
                   "Dry20", "Rainy20", "Dry21", "Rainy21", "Dry22", "Rainy22", "Dry23")

predeps_seasonOce <- predict(eps.CombOce, type = "ext", newdata = data.frame(Season = 1:19, DistEdge = 0))

predeps_seasonOce$Season <- factor(season_labels, levels = season_labels)

SeasonOce <- ggplot(predeps_seasonOce, aes(x = Season, y = Predicted, group = 1)) +
  geom_line(color = "forestgreen", linewidth = 1.2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.3, fill = "forestgreen") +
  labs(x = "Season", y = "Extinction probability (ε)") +
  theme_minimal(base_size = 13)+
  theme(
    axis.title.x = element_text(margin = margin(t = 5)), 
    axis.title.y = element_text(margin = margin(r = 5)),
    strip.text = element_text(size = 12, face = "bold", color = "black", margin = margin(t = 0.5, b = 0.5)),
    strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.margin=margin(t=0.2,r=0.2,b=0.1,l=0.1, unit="cm"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks.length = unit(5, "pt"),  
    axis.ticks = element_line(color = "black", size = 0.5))+
  #scale_x_continuous(breaks=seq(1,19,6), labels=seq(1,19,6)) +
  ylim(0.00, 1.00)

SeasonOce

ggsave("Figure3Oce.jpg", plot = SeasonOce, device = "jpeg", width= 11, height = 8, units = "cm", dpi=300)


# 15. Estimate and visualize smoothed occupancy dynamics
oce<-nonparboot(eps.CombOce, B=1000)

psi_predsOce<-data.frame(year=c(1:19),
                         smoothed_occ = smoothed(eps.CombOce)[2,],
                         SE = oce@smoothed.mean.bsse[2,])

psi_predsOce <- psi_predsOce %>%
  mutate(lower = pmax(smoothed_occ - SE, 0),
        upper = pmin(smoothed_occ + SE, 1))

psi_predsOce$year<-as.factor(psi_predsOce$year)
str(psi_predsOce)

psi_predsOce$year<-factor(psi_predsOce$year, labels = c("Dry14", "Rainy14", "Dry15", "Rainy15", "Dry16", "Rainy16",
                                                        "Dry17", "Rainy17", "Dry18", "Rainy18", "Dry19", "Rainy19",
                                                        "Dry20", "Rainy20", "Dry21", "Rainy21", "Dry22", "Rainy22", "Dry23"))

psi_Oce<-ggplot(psi_predsOce, aes(y=smoothed_occ, x=year))+ 
  geom_point(size=2, color = "#0072B2")+
  geom_errorbar(aes(ymin = lower, ymax= upper), width= 0.2, color = "#0072B2")+
  labs(x = "Temporada", y = expression(psi)) +
  theme_minimal(base_size = 13) +
  theme(
    axis.title.y = element_text(margin = margin(r = 5)),
    strip.text = element_text(size = 12, face = "bold", color = "black", margin = margin(t = 0.5, b = 0.5)),
    strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
    panel.spacing = unit(1.0, "lines"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.margin=margin(t=0.2,r=0.2,b=0.1,l=0.1, unit="cm"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks.length = unit(5, "pt"),  # ← longitud de los guiones
    axis.ticks = element_line(color = "black", size = 0.5))+
  ylim(0,1)

psi_Oce

ggsave("FigPsiOce.jpg", plot = psi_Oce, device = "jpeg", width= 11, height = 8, units = "cm", dpi=300)




###################################COATI#######################################

# 6. Construct the multi-season occupancy data object
# Confirm identical site ordering and appropriate observation/primary-period dimensions.

umfCoa <- unmarkedMultFrame(y = Coa, siteCovs = covs, yearlySiteCovs = yearly.site.covs, 
                            obsCovs = obs.covs, numPrimary = 19)
summary(umfCoa)

siteCovs(umfCoa)$Veg <- relevel(factor(siteCovs(umfCoa)$Veg), ref = "LFTF")
levels(siteCovs(umfCoa)$Veg)

# 7. Stage 1: Fit candidate detection models with constant ecological parameters
(p.NullCoa <- colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~1, data = umfOce, control = list(trace = 1)))

(p.FullCoa<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain+Temp+Lillu+Season+Veg+N1000, data=umfCoa, control = list(trace = 1)))

(p.EnvCoa<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain+Temp+Lillu, data=umfCoa, control = list(trace = 1)))

(p.TempCoa<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp, data=umfCoa, control = list(trace = 1)))

(p.HabCoa<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Season+Veg+N1000, data=umfCoa, control = list(trace = 1)))

(p.VegCoa<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Veg, data=umfCoa, control = list(trace = 1)))

(p.CombCoa<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

canmodpCoa <- list(p.NullCoa, p.FullCoa, p.EnvCoa, p.TempCoa, p.HabCoa, p.VegCoa, p.CombCoa)
modnampCoa <- c("Null", "Full", "Env", "Temp", "Hab", "Veg", "Comb") 
p.Coa<- aictab(canmodpCoa, second.ord = T,  modnampCoa)

p.Coa

p.CombCoa #Second best-supported model retained for subsequent modeling stages to account for potential variation in detection probability associated with both covariates.


# 8. Stage 2: Evaluate initial occupancy covariates, retaining the the best-fitting detection model
(psi.FullCoa<- colext(psiformula = ~Veg+NDVI500+Dist+DistRoad+DistEdge, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

(psi.HabCoa<-colext(psiformula = ~Veg+NDVI500, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

(psi.NDVI500Coa<- colext(psiformula = ~NDVI500, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

(psi.AntCoa<- colext(psiformula = ~Dist+DistRoad+DistEdge, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

(psi.DistRoadCoa<- colext(psiformula = ~DistRoad, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

(psi.CombCoa<- colext(psiformula = ~NDVI500+DistRoad, gammaformula = ~1, epsilonformula = ~1, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

canmodpsiCoa <- list(p.CombCoa, psi.FullCoa, psi.HabCoa, psi.NDVI500Coa, psi.AntCoa, psi.DistRoadCoa, psi.CombCoa)
modnampsiCoa <- c("Temp+Veg", "Full", "Habitat", "NDVI500", "AnthrDist", "DistRoad", "Combined") 
psi.Coa<- aictab(canmodpsiCoa, second.ord = T,  modnampsiCoa)

psi.Coa


# 9. Stage 3: Evaluate colonization and extinction covariates, retaining the best-fitting occupancy model
(gam.FullCoa<-colext(psiformula = ~1, gammaformula = ~Season+Veg+N500+DistEdge+DistRoad+Dist, epsilonformula = ~1, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

(gam.CombCoa<-colext(psiformula = ~1, gammaformula = ~N500+DistRoad, epsilonformula = ~1, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

(eps.FullCoa<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~Season+Veg+N500+DistEdge+DistRoad+Dist, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

(eps.CombCoa<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~Season, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

(gameps.CombCoa<-colext(psiformula = ~1, gammaformula = ~DistRoad, epsilonformula = ~Season, pformula = ~Temp+Veg, data=umfCoa, control = list(trace = 1)))

canmodgamepsCoa <- list(p.CombCoa, gam.FullCoa, gam.CombCoa, eps.FullCoa, eps.CombCoa, gameps.CombCoa)
modnamgamepsCoa <- c("Temp+Veg", "FullCol", "CombCol", "FullExt", "CombExt", "CombColExt") 
gameps.Coa<- aictab(canmodgamepsCoa, second.ord = T,  modnamgamepsCoa)

gameps.Coa


# 10. Summarize the selected best-fitting model and extract uncertainty estimates
summary(p.CombCoa)

for (parameter in c("psi", "col", "ext", "det")) print(confint(p.CombCoa, type = parameter, level = 0.95))

# These linear combinations represent specific covariate settings, not overall averages.
for (parameter in c("psi", "col", "ext", "det")) {
  coefficients <- switch(parameter, psi = 1, col = 1, ext = 1, det = c(1, 1, 1, 1))
  estimate <- backTransform(linearComb(p.CombCoa, coefficients, type = parameter))
  print(estimate)
  print(confint(estimate))}


# 11. Assess goodness of fit using a parametric bootstrap (1,000 simulations)
boot.c1<-mb.gof.test (p.CombCoa, print.table=TRUE, nsim=1000, plot.hist=TRUE, plot.seasons=F)


# 12. Plot predicted detection probability
n_obs <- 2052
temp_seq <- seq(min(unlist(Tempstand)), max(unlist(Tempstand)), length.out = 100)

veg_ref <- "MSPTF"

newdata_list <- lapply(temp_seq, function(t) {
  data.frame(Temp = rep(t, n_obs),
             Veg = factor(rep(veg_ref, n_obs), levels = c("LFTF", "MSPTF", "LDTF")))
})


pred_list <- lapply(newdata_list, function(nd) {
  predict(p.CombCoa, type = "det", newdata = nd)
})

pred_df <- bind_rows(pred_list) %>%
  group_by(grupo = rep(1:100, each = n_obs)) %>%
  summarise(
    Predicted = mean(Predicted),
    lower = mean(lower),
    upper = mean(upper)
  )

pred_df$Temp_real <- seq(min(unlist(Tempreal)), max(unlist(Tempreal)), length.out = 100)

TempCoa <- ggplot(pred_df, aes(x = Temp_real, y = Predicted)) +
  geom_line(color = "#0072B2", linewidth = 1.2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#0072B2", alpha = 0.3) +
  labs(
    x = "Temperature (°C)",
    y = "Detection probability (p)"
  ) +
  scale_x_continuous(breaks = c(18, 22, 26, 30)) +
  theme_minimal(base_size = 13) +
  theme(
    axis.title.x = element_text(margin = margin(t = 5)),  # separa título del eje X
    axis.title.y = element_text(margin = margin(r = 5)),   # separa título del eje Y
    strip.text = element_text(size = 12, face = "bold", color = "black", margin = margin(t = 0.5, b = 0.5)),
    strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.margin=margin(t=0.2,r=0.2,b=0.1,l=0.1, unit="cm"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks.length = unit(5, "pt"),  # ← longitud de los guiones
    axis.ticks = element_line(color = "black", size = 0.5))+
  ylim(0, 1)

TempCoa

ggsave("Figure1Coa.jpg", plot = TempCoa, device = "jpeg", width= 11, height = 8, units = "cm", dpi=300)


# 13. Plot predicted detection probability
newdata_pCoa <- data.frame(
  Veg = factor(c("LFTF", "MSPTF", "LDTF"), levels = c("LFTF", "MSPTF", "LDTF")),
  Temp = 0)

pred_pCoa <- predict(p.CombCoa, type = "det", newdata = newdata_pCoa)

pred_pCoa <- cbind(newdata_pCoa, pred_pCoa)

VegCoa <- ggplot(pred_pCoa, aes(x = Veg, y = Predicted)) +
  geom_point(size = 1.5, color = "forestgreen") +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "forestgreen") +
  labs(
    x = "Type of vegetation",
    y = "Detection probability (p)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.title.x = element_text(margin = margin(t = 5)),  # separa título del eje X
    axis.title.y = element_text(margin = margin(r = 5)),   # separa título del eje Y
    strip.text = element_text(size = 12, face = "bold", color = "black", margin = margin(t = 0.5, b = 0.5)),
    strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.margin=margin(t=0.2,r=0.2,b=0.1,l=0.1, unit="cm"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks.length = unit(5, "pt"),  # ← longitud de los guiones
    axis.ticks = element_line(color = "black", size = 0.5))+
  ylim(0, 1)

VegCoa

ggsave("Figure2Coa.jpg", plot = VegCoa, device = "jpeg", width= 11, height = 8, units = "cm", dpi=300)


# 14. Estimate and visualize smoothed occupancy dynamics
coa<-nonparboot(p.CombCoa, B=1000)

psi_predsCoa<-data.frame(year=c(1:19),
                         smoothed_occ = smoothed(p.CombCoa)[2,],
                         SE = coa@smoothed.mean.bsse[2,])

psi_predsCoa <- psi_predsCoa %>%
  mutate(
    lower = pmax(smoothed_occ - SE, 0),
    upper = pmin(smoothed_occ + SE, 1)
  )

psi_predsCoa$year<-as.factor(psi_predsCoa$year)
str(psi_predsCoa)

psi_predsCoa$year<-factor(psi_predsCoa$year, labels = c("Dry14", "Rainy14", "Dry15", "Rainy15", "Dry16", "Rainy16",
                                                        "Dry17", "Rainy17", "Dry18", "Rainy18", "Dry19", "Rainy19",
                                                        "Dry20", "Rainy20", "Dry21", "Rainy21", "Dry22", "Rainy22", "Dry23"))

psi_Coa<-ggplot(psi_predsCoa, aes(y=smoothed_occ, x=year))+ 
  geom_point(size=2, color = "#0072B2")+
  geom_errorbar(aes(ymin = lower, ymax= upper), width= 0.2, color = "#0072B2")+
  labs(x = "Temporada", y = expression(psi)) +
  theme_minimal(base_size = 13) +
  theme(
    axis.title.y = element_text(margin = margin(r = 5)),
    strip.text = element_text(size = 12, face = "bold", color = "black", margin = margin(t = 0.5, b = 0.5)),
    strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
    panel.spacing = unit(1.0, "lines"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.margin=margin(t=0.2,r=0.2,b=0.1,l=0.1, unit="cm"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks.length = unit(5, "pt"),  # ← longitud de los guiones
    axis.ticks = element_line(color = "black", size = 0.5))+
  ylim(0,1)

psi_Coa

ggsave("FigPsiCoa.jpg", plot = psi_Coa, device = "jpeg", width= 11, height = 8, units = "cm", dpi=300)




###################################GRAY FOX#######################################

# 6. Construct the multi-season occupancy data object
# Confirm identical site ordering and appropriate observation/primary-period dimensions.
umfGFox <- unmarkedMultFrame(y = GFox, siteCovs = covs, yearlySiteCovs = yearly.site.covs, 
                             obsCovs = obs.covs, numPrimary = 19)
summary(umfGFox)


# 7. Stage 1: Fit candidate detection models with constant ecological parameters
(p.NullGFox <- colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~1, data = umfOce, control = list(trace = 1)))

(p.FullGFox<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain+Temp+Lillu+Season+Veg+N500, data=umfGFox, control = list(trace = 1)))

(p.EnvGFox<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain+Temp+Lillu, data=umfGFox, control = list(trace = 1)))

(p.RainGFox<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

(p.HabGFox<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Season+Veg+N500, data=umfGFox, control = list(trace = 1)))

(p.N500GFox<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~N500, data=umfGFox, control = list(trace = 1)))

(p.CombGFox<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain+N500, data=umfGFox, control = list(trace = 1)))

canmodpGFox <- list(p.NullGFox, p.FullGFox, p.EnvGFox, p.RainGFox, p.HabGFox, p.N500GFox, p.CombGFox)
modnampGFox <- c("Null", "Full", "Env", "Rain", "Hab", "N500", "Comb") 
p.GFox<- aictab(canmodpGFox, second.ord = T,  modnampGFox)

p.GFox

p.RainGFox #Second best-supported model retained for subsequent modeling stages to account for potential variation in detection probability associated with rain.


# 8. Stage 2: Evaluate initial occupancy covariates, retaining the the best-fitting detection model
(psi.FullGFox<- colext(psiformula = ~Veg+NDVI500+Dist+DistRoad+DistEdge, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

(psi.HabGFox<-colext(psiformula = ~Veg+NDVI500, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

(psi.NDVI500GFox<- colext(psiformula = ~NDVI500, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

(psi.AntGFox<- colext(psiformula = ~Dist+DistRoad+DistEdge, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

(psi.DistRoadGFox<- colext(psiformula = ~DistRoad, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

(psi.CombGFox<- colext(psiformula = ~NDVI500+DistRoad, gammaformula = ~1, epsilonformula = ~1, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

canmodpsiGFox <- list(p.RainGFox, psi.FullGFox, psi.HabGFox, psi.NDVI500GFox, psi.AntGFox, psi.DistRoadGFox, psi.CombGFox)
modnampsiGFox <- c("Rain", "Full", "Habitat", "NDVI500", "AnthrDist", "DistRoad", "Combined") 
psi.GFox<- aictab(canmodpsiGFox, second.ord = T,  modnampsiGFox)

psi.GFox


# 9. Stage 3: Evaluate colonization and extinction covariates, retaining the best-fitting occupancy model
(gam.FullGFox<-colext(psiformula = ~1, gammaformula = ~Season+Veg+N500+DistEdge+DistRoad+Dist, epsilonformula = ~1, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

(gam.CombGFox<-colext(psiformula = ~1, gammaformula = ~Dist, epsilonformula = ~1, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

(eps.FullGFox<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~Season+Veg+N500+DistEdge+DistRoad+Dist, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

(eps.CombGFox<-colext(psiformula = ~1, gammaformula = ~1, epsilonformula = ~Dist, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

(gameps.CombGFox<-colext(psiformula = ~1, gammaformula = ~Dist, epsilonformula = ~Dist, pformula = ~Rain, data=umfGFox, control = list(trace = 1)))

canmodgamepsGFox <- list(p.RainGFox, gam.FullGFox, gam.CombGFox, eps.FullGFox, eps.CombGFox, gameps.CombGFox)
modnamgamepsGFox <- c("Rain", "FullCol", "CombCol", "FullExt", "CombExt", "CombColExt") 
gameps.GFox<- aictab(canmodgamepsGFox, second.ord = T,  modnamgamepsGFox)

gameps.GFox


# 10. Summarize the selected best-fitting model and extract uncertainty estimates
summary(p.RainGFox)

for (parameter in c("psi", "col", "ext", "det")) print(confint(p.RainGFox, type = parameter, level = 0.90))

# These linear combinations represent specific covariate settings, not overall averages.
for (parameter in c("psi", "col", "ext", "det")) {
  coefficients <- switch(parameter, psi = 1, col = 1, ext = 1, det = c(1, 1))
  estimate <- backTransform(linearComb(p.RainGFox, coefficients, type = parameter))
  print(estimate)
  print(confint(estimate))}


# 11. Assess goodness of fit using a parametric bootstrap (1,000 simulations)
boot.c1<-mb.gof.test (p.RainGFox, print.table=TRUE, nsim=1000, plot.hist=TRUE, plot.seasons=F)


# 12. Plot predicted detection probability
n_obs <- 2052
rain_seq <- seq(min(unlist(Rainstand)), max(unlist(Rainstand)), length.out = 100)
newdata_list <- lapply(rain_seq, function(t) {
  data.frame(Rain = rep(t, n_obs))})

pred_list <- lapply(newdata_list, function(nd) {
  predict(p.RainGFox, type = "det", newdata = nd, se.fit = TRUE)})

pred_df <- bind_rows(pred_list) %>%
  group_by(grupo = rep(1:100, each = n_obs)) %>%
  summarise(
    Predicted = mean(Predicted),
    SE = mean(SE)) %>%
  mutate(
    lower = pmax(0, Predicted - 1.645 * SE),
    upper = pmin(1, Predicted + 1.645 * SE))

pred_df$Rain_real <- seq(min(unlist(Rainreal)), max(unlist(Rainreal)), length.out = 100)

RainGFox <- ggplot(pred_df, aes(x = Rain_real, y = Predicted)) +
  geom_line(color = "#0072B2", linewidth = 1.2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#0072B2", alpha = 0.3) +
  labs(
    x = "Precipitacion (mm)",
    y = "Detection probability (p)"
  ) +
  #scale_x_continuous(breaks = c(18, 22, 26, 30)) +
  theme_minimal(base_size = 13) +
  theme(
    axis.title.x = element_text(margin = margin(t = 5)),  # separa título del eje X
    axis.title.y = element_text(margin = margin(r = 5)),   # separa título del eje Y
    strip.text = element_text(size = 12, face = "bold", color = "black", margin = margin(t = 0.5, b = 0.5)),
    strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.margin=margin(t=0.2,r=0.2,b=0.1,l=0.1, unit="cm"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks.length = unit(5, "pt"),  # ← longitud de los guiones
    axis.ticks = element_line(color = "black", size = 0.5))+
  ylim(0, 1)

RainGFox

ggsave("Figure1GFox.jpg", plot = RainGFox, device = "jpeg", width= 11, height = 8, units = "cm", dpi=300)


# 13. Estimate and visualize smoothed occupancy dynamics
gfox<-nonparboot(p.RainGFox, B=1000)

psi_predsGFox<-data.frame(year=c(1:19),
                          smoothed_occ = smoothed(p.RainGFox)[2,],
                          SE = gfox@smoothed.mean.bsse[2,])

psi_predsGFox <- psi_predsGFox %>%
  mutate(
    lower = pmax(smoothed_occ - SE, 0),
    upper = pmin(smoothed_occ + SE, 1)
  )

psi_predsGFox$year<-as.factor(psi_predsGFox$year)
str(psi_predsGFox)

psi_predsGFox$year<-factor(psi_predsGFox$year, labels = c("Dry14", "Rainy14", "Dry15", "Rainy15", "Dry16", "Rainy16",
                                                          "Dry17", "Rainy17", "Dry18", "Rainy18", "Dry19", "Rainy19",
                                                          "Dry20", "Rainy20", "Dry21", "Rainy21", "Dry22", "Rainy22", "Dry23"))

psi_GFox<-ggplot(psi_predsGFox, aes(y=smoothed_occ, x=year))+ 
  geom_point(size=2, color = "#0072B2")+
  geom_errorbar(aes(ymin = lower, ymax= upper), width= 0.2, color = "#0072B2")+
  labs(x = "Temporada", y = expression(psi)) +
  theme_minimal(base_size = 13) +
  theme(
    axis.title.y = element_text(margin = margin(r = 5)),
    strip.text = element_text(size = 12, face = "bold", color = "black", margin = margin(t = 0.5, b = 0.5)),
    strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.5),
    panel.spacing = unit(1.0, "lines"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.margin=margin(t=0.2,r=0.2,b=0.1,l=0.1, unit="cm"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks.length = unit(5, "pt"),  # ← longitud de los guiones
    axis.ticks = element_line(color = "black", size = 0.5))+
  ylim(0,1)

psi_GFox

ggsave("FigPsiGFoxa.jpg", plot = psi_GFox, device = "jpeg", width= 11, height = 8, units = "cm", dpi=300)

