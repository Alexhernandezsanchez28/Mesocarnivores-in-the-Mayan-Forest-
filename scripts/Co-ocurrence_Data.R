# Spatial co-occurrence analysis of mesocarnivore species
# Reproducible analysis script for supplementary materials of article:
# "Revealing spatiotemporal patterns and dynamics of mesocarnivores in the Mayan Forest at southeastern Mexico"

# Load pre-processsed species detection data prior to co-occurrence analysis.

# Load libraries
rm(list = ls())
library(camtrapR)
library(unmarked)
library(dplyr)

# Import detection histories and assemble species-specific matrices
Table <- read.csv ("Species_data.csv")

Detec_hist <- "C:/Users/HP/Documents/Mesocarnivores/Matrices/" #Specify the working directory path

# Create a ylist with the detection matrices
ylist <- lapply(unique(Table$Species), function(sp) {
  archivo <- paste0(Detec_hist, sp, ".csv")
  matriz <- read.csv(archivo, row.names = 1)  # ← assuming the first column is the station name
  return(as.matrix(matriz))
})

names(ylist) <- unique(Table$Species)
sapply(ylist, dim)

(ylist)
Oce<-ylist$`Leopardus pardalis`
Coa <- ylist$`Nasua narica`
GFox <- ylist$`Urocyon cinereoargenteus`
Jag <- ylist$`Panthera onca`
Pum <- ylist$`Puma concolor`

ylistM <- list(
  spA = Oce,   # Leopardus pardalis
  spB = Coa,   # Nasua narica
  spC = GFox   # Urocyon cinereoargenteus
)

sapply(ylistM, dim)

ylistP <- list(
  spA = Oce,   # Leopardus pardalis
  spB = Pum,   # Puma concolor
  spC = Jag    # Panthera onca
)

sapply(ylistP, dim)

state_code <- function(nSpec) {
  spec.lab <- paste0("sp", LETTERS[1:nSpec])
  spXmat <- expand.grid(lapply(spec.lab, function(xx) c(0, 1)))
  names(spXmat) <- spec.lab
  rownames(spXmat) <- apply(spXmat, 1, function(row) paste0(names(spXmat)[as.logical(row)], collapse = "_"))
  spXmat <- data.frame(det_code = 1:nrow(spXmat), spXmat)
  return(spXmat)
}
state_table <- state_code(3)

#Amongst mesocarnivores
create_det_idx <- function(ylistM, state_table) {
  n_sites <- nrow(ylistM[[1]])
  n_occasions <- ncol(ylistM[[1]])
  n_species <- length(ylistM)
  
  det_idx <- matrix(NA, n_sites, n_occasions)
  
  for (i in 1:n_sites) {
    for (j in 1:n_occasions) {
      detection <- sapply(ylistM, function(mat) mat[i, j])
      if (all(is.na(detection))) {
        det_idx[i, j] <- NA
      } else {
        detection[is.na(detection)] <- 0
        match_row <- which(apply(state_table[, -1], 1, function(x) all(x == detection)))
        if (length(match_row) == 1) {
          det_idx[i, j] <- state_table$det_code[match_row]
        } else {
          det_idx[i, j] <- NA
        }
      }
    }
  }
  
  return(det_idx)
}

det_idx <- create_det_idx(ylistM, state_table)

#Mesocarnivores vs Top predators
create_det_idx <- function(ylistP, state_table) {
  n_sites <- nrow(ylistP[[1]])
  n_occasions <- ncol(ylistP[[1]])
  n_species <- length(ylistP)
  
  det_idx <- matrix(NA, n_sites, n_occasions)
  
  for (i in 1:n_sites) {
    for (j in 1:n_occasions) {
      detection <- sapply(ylistP, function(mat) mat[i, j])
      if (all(is.na(detection))) {
        det_idx[i, j] <- NA
      } else {
        detection[is.na(detection)] <- 0
        match_row <- which(apply(state_table[, -1], 1, function(x) all(x == detection)))
        if (length(match_row) == 1) {
          det_idx[i, j] <- state_table$det_code[match_row]
        } else {
          det_idx[i, j] <- NA
        }
      }
    }
  }
  
  return(det_idx)
}

det_idx <- create_det_idx(ylistP, state_table)



T <- ncol(det_idx) / 6  # number of seasons
k <- rep(6, T)          # surveys per season
nSpec <- 3              # number of species

n_sites <- nrow(det_idx)
n_occasions <- ncol(det_idx)   # total number of sampling occasions

# A season for every occasion
SEAS <- rep(1:19, each = 6)   # 19 seasons, 6 occasions each
SEAS <- factor(SEAS)
