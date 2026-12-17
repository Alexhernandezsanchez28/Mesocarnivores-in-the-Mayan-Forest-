# Spatial co-occurrence analysis of mesocarnivore species
# Reproducible analysis script for supplementary materials of article:
# "Revealing spatiotemporal patterns and dynamics of mesocarnivores in the Mayan Forest at southeastern Mexico"

# The R codes used as the basis for this study are openly available in the Dryad repository at 
# https://doi.org/10.5061/dryad.59zw3r26t (MacKenzie et al. 2021).

## Set working directory

## Load functions for analysis, this file assumed to be in the working directory
source("functions.R") # Download the file from the repository mentioned above

## Coding used for species detections, as stored in variable det_idx
## ocelot=spA, coati=spB, gfox=spC
state_code(nSpec) # NA for missing values, i.e., the value '1' indicates no species detected in survey
head(det_idx)

class(det_idx)
str(det_idx)


############Hypotheses of interactions: among mesocarnivores ##################
### Data all set up, ready for the analyses. Need to define models and run them.

# Start simple. No species interactions for occupancy or detection.

##########################################################################
# Species occur independently, with no species interaction or seasonal effects on occupancy and detection,
## overall occupancy the same each season
m1<-list(psi=~(spA+spB+spC),
         p=~DspA+DspB+DspC)

# Call model without fitting to check design matrices
res1<-msms_occmod(model=m1,data=det_idx,k=k,nSpec=nSpec,fit=FALSE)
unique(res1$psiX)
unique(res1$pX)

# Now fit model with random initial values. 
# Keep the results with the smallest AIC value. 
res1<-msms_occmod(model=m1,data=det_idx,k=k,nSpec=nSpec,init=runif(12,-0.5,0.5))

# AIC value
res1$aic


##########################################################################
# The probability of coati and gray fox occurrence and detection would be negatively influenced by the presence and detection of ocelots, 
# and the probability of coati and gray fox co-occurrence would be positive. 
## random changes in occupancy state over time, but level of occupancy the same each season 
m2<-list(psi=~(spA+spB+spC
               +spA:spB+spA:spC+spB:spC), ## 2-way interactions between species
         p=~DspA+DspB+DspC+DspA:DspB+DspA:DspC+DspB:DspC)

# Call model without fitting to check design matrices
res2<-msms_occmod(model=m2,data=det_idx,k=k,nSpec=nSpec,fit=FALSE)
unique(res2$psiX)
unique(res2$pX)

# Now fit model with random initial values. 
# Keep the results with the smallest AIC value. 
res2<-msms_occmod(model=m2,data=det_idx,k=k,nSpec=nSpec,init=runif(9,-0.5,0.5))

# AIC value
res2$aic


##########################################################################
# Species co-occur according to H2, but the probability of occurrence in the current season 
# would depend on the presence of the focal species in the previous season 

## 'Dyn' is keyword defined in 'functions.R', =0 for 1st season, and =1 thereafter
## 'PSX' is indicator variable for whether species X present in previous season
m3<-list(psi=~(spA+spB+spC):I(1-Dyn)+ # species occurrence in 1st season (the I function is required for R to perform the calcualtion within a formuala)
           +  spA:spB+spA:spC+spB:spC  # 2-way interaction between species
         + (spA+spB+spC):Dyn # species occurrence in seasons 2+
         + (PSA:spA+PSB:spB+PSC:spC):Dyn # occurrence in season 2+ depends on presence of species in previous season (makes it a Markovian model)
         , 
         p=~DspA+DspB+DspC+DspA:DspB+DspA:DspC+DspB:DspC)

# Call model without fitting to check design matrices
res3<-msms_occmod(model=m3,data=det_idx,k=k,nSpec=nSpec,fit=FALSE)
unique(res3$psiX)
unique(res3$pX)

# Now fit model with random initial values.
# Keep the results with the smallest AIC value. 
res3<-msms_occmod(model=m3,data=det_idx,k=k,nSpec=nSpec,init=runif(15,-0.5,0.5))

# AIC value
res3$aic


##########################################################################
# Species co-occur according to H2, but the probability of occurrence in the current season 
# would depend on the presence of focal and other species in the previous season

m4<-list(psi=~(spA+spB+spC):I(1-Dyn)+ # species occurrence in 1st season (the I function is required for R to perform the calcualtion within a formula)
           +  spA:spB+spA:spC+spB:spC # 2-way interaction between species
         + (spA+spB+spC):Dyn # species occurrence in seasons 2+
         + (PSA:spA+PSB:spB+PSC:spC):Dyn # occurrence in season 2+ depends on presence of species in previous season (makes it a Markovian model)
         + (PSA:PSB:spA + PSA:PSC:spA # occurrence in season 2+ depends on presence of non-focal species in previous season
         + PSB:PSA:spB + PSB:PSC:spB
         + PSC:PSA:spC + PSC:PSB:spC):Dyn,
         p=~DspA+DspB+DspC+DspA:DspB+DspA:DspC+DspB:DspC)

# Call model without fitting to check design matrices
res4<-msms_occmod(model=m4,data=det_idx,k=k,nSpec=nSpec,fit=FALSE)
unique(res4$psiX)
unique(res4$pX)

# Now fit model with random initial values. 
# Keep the results with the smallest AIC value. 
res4<-msms_occmod(model=m4,data=det_idx,k=k,nSpec=nSpec,init=runif(21,-0.5,0.5))

# AIC value
res4$aic


##########################################################################
# The probability of coati and gray fox occurrence would be negatively influenced by the presence of ocelots
m5 <- list(psi=~(spA+spB+spC
                 +spA:spB+spA:spC+spB:spC),           
           p=~DspA+DspB+DspC)

# Call model without fitting to check design matrices
res5<-msms_occmod(model=m5,data=det_idx,k=k,nSpec=nSpec,fit=FALSE)
unique(res5$psiX)
unique(res5$pX)

# Now fit model with random initial values. 
# Keep the results with the smallest AIC value. 
res5<-msms_occmod(model=m5,data=det_idx,k=k,nSpec=nSpec,init=runif(12,-0.5,0.5))

# AIC value
res5$aic


##########################################################################
# The probability of occupancy of all species would vary seasonally, and the probability of detection 
# would depend on a species-specific seasonal effect

m6 <- list(psi=~(spA+spB+spC+SEAS), # seasonal effect
           p=~DspA+DspB+DspC+DspA:SEAS+DspB:SEAS+DspC:SEAS)

# Call model without fitting to check design matrices
res6<-msms_occmod(model=m6,data=det_idx,k=k,nSpec=nSpec,fit=FALSE)
unique(res6$psiX)
unique(res6$pX)

# Now fit model with random initial values. 
# Keep the results with the smallest AIC value. 
res6<-msms_occmod(model=m6,data=det_idx,k=k,nSpec=nSpec,init=runif(15,-1,1)) 

# AIC value
res6$aic


##########################################################################
# The probability of detection would be influenced by a seasonal effect for each species

m7<-list(psi=~(spA+spB+spC+spA:spB+spA:spC+spB:spC), 
         p=~(DspA+DspB+DspC+DspA:SEAS+DspB:SEAS+DspC:SEAS))

# Call model without fitting to check design matrices
res7<-msms_occmod(model=m7,data=det_idx,k=k,nSpec=nSpec,fit=FALSE)
unique(res7$psiX)
unique(res7$pX)

# Now fit model with random initial values. 
# Keep the results with the smallest AIC value. 
res7 <- msms_occmod(model=m7, data=det_idx, k=k, nSpec=nSpec, init=runif(15,-0.5,0.5)) 

# AIC value
res7$aic


##########################################################################

resTab<-as.data.frame(t(sapply(list(res1,res2,res3,res4,res5,res6,res7),function(mod) {
  c(mod$aic,mod$neg2ll,nrow(mod$beta$psi)+nrow(mod$beta$p))})))
names(resTab)<-c("aic","neg2ll","K")

resTab$Daic<-resTab$aic-min(resTab$aic)
resTab$w<-exp(-resTab$Daic/2)
resTab$w<-resTab$w/sum(resTab$w)

resTab

## mlogit coefficients. Results may differ slightly from what is published depending on initial values used
res3$beta$psi
res3$beta$p
