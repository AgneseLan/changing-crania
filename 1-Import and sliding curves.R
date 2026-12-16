
#CH.1 - Import landmarks and slide curves

#Code for reading in curves, resampling, and sliding
#Make sure to run the SLIDER3D_2 function first
#Code adapted from Ryan Felice

#LOAD LIBRARIES ----
#always do this first!!
library(tidyverse)
library(Morpho)
library(geomorph)
library(Rvcg)
library(paleomorph)
library(qgraph)
library(ape)
library(geiger)
library(abind)
library("devtools")
library(SURGE)
library(RColorBrewer)
library(magick)
library(readr)
#devtools::install_github("rnfelice/SURGE")
library(SURGE)
library(rgl)

# set working directory
wd <- "D:/OneDrive/my research project/R analyses/changing-crania/Data"
setwd(wd)

#import table defining curves
curve_table <- readr::read_csv("./Modified_curve_def - copia.csv", show_col_types = FALSE)

my_curves <- create_curve_info(curve_table, n_fixed = 35)

#identify the folder where your pts files are
ptsfolder <- paste(wd,"/pts", sep = "")

#import the pts file names
ptslist <- dir(ptsfolder, pattern='\\.pts$', recursive=FALSE)

setwd(ptsfolder)

subsampled.lm <- import_chkpt_data(
  ptslist,
  my_curves,
  subsampl = TRUE,
  verbose = TRUE
)

# #if you have any missing points, Checkpoint will set them to 9999
subsampled.lm[subsampled.lm == 9999] <- NA

# #correct rare infinite values
subsampled.lm[subsampled.lm == Inf] <- NA
subsampled.lm[subsampled.lm == -Inf] <- NA

spheres3d(subsampled.lm[,,"aml_5"], r = 1) 
#spheres3d(subsampled.lm[,,"aml_1"], r = 1, color = "red") 

#SET WORKING DIRECTORY TO ASCII PLY
plyfolder <- paste(wd,"/ply2", sep = "")
setwd(plyfolder)

checkLM(
  subsampled.lm,
  path="D:/OneDrive/my research project/R analyses/changing-crania/Data/ply/",
  pt.size=1,
  suffix=".ply",
  render="s",
  begin = 7
)

newpts <- subsampled.lm

#Create missing list 

misslist<-createMissingList(dim(newpts)[3])
for (j in 1:dim(newpts)[[3]]){
  misslist[[j]]<-which(is.na(newpts[,1,j]))
} 

newpts2<-fixLMtps(newpts)

#check that pts and ply names matcth

ptslist2 <- gsub("\\.pts$", "", ptslist)

plylist <- dir(plyfolder, pattern='\\.ply$', recursive=FALSE)
plylist2 <- gsub("\\.ply$", "", plylist)

setdiff(plylist2, ptslist2)

newpts2 <- newpts2$out

spheres3d(newpts2[,,2], r = 1)

######RUN THE SLIDER 3D_2 CODE####

#Run code for 1a-slider3d function

#Make sure all ply are ASCII with function in 1b-ply files check script

###!!SET WD to plyASCII from console!! -->

dimnames(newpts2)[[3]]<-gsub(".ply","", dimnames(newpts2)[[3]])

#Slide points on surface
slided4.all <- slider3d_2(newpts2, SMvector= my_curves$Sliding.LMs,
                          outlines = my_curves$Curves, 
                          #copy ply folder path to ensure it works - set as working directory from console to print
                          sur.path = "D:/OneDrive/my research project/R analyses/changing-crania/Data/plyASCII",
                          sur.name = NULL, 
                          meshlist = paste("",dimnames(newpts2)[[3]],".ply",sep=""), ignore = NULL,
                          sur.type = "ply", tol = 1e-10, deselect = FALSE, inc.check = FALSE,
                          recursive = TRUE, iterations = 3, initproc = TRUE,
                          pairedLM = 0, mc.cores = 1, bending=TRUE,
                          fixRepro = F, stepsize=0.2)


setwd("D:/OneDrive/my research project/R analyses/changing-crania")

dimnames(slided4.all[["dataslide"]])[3] <- dimnames(newpts2)[3]

#re-estimate missing post sliding
slided4.all$dataslide[which(is.na(newpts))] <- NA

#Fix missing landmarks
slided.lms <- fixLMtps(slided4.all$dataslide)

slid.lms <- slided.lms$out


# export landmark data
write.csv(
  slid.lms,
  "D:/OneDrive/my research project/R analyses/changing-crania/Output/resampled_landmarks.csv",
  row.names = FALSE
)


checkLM(
  slid.lms,
  path="D:/OneDrive/my research project/R analyses/changing-crania/Data/plyASCII/",
  pt.size=1,
  suffix=".ply",
  render="s"
)

#Checking specimens----

# Select two specimens
spec1 <- slid.lms[,,"aml_1"]
spec2 <- slid.lms[,,"aml_5"]

# Calculate coordinate differences
landmark_diff <- spec2 - spec1

# Create landmark comparison table
landmark_comparison <- data.frame(
  Landmark = 1:332,
  X_spec1 = spec1[,1], Y_spec1 = spec1[,2], Z_spec1 = spec1[,3],
  X_spec2 = spec2[,1], Y_spec2 = spec2[,2], Z_spec2 = spec2[,3],
  X_diff = landmark_diff[,1], Y_diff = landmark_diff[,2], Z_diff = landmark_diff[,3],
  Distance = sqrt(rowSums(landmark_diff^2))
)

# Sort landmarks by largest difference
landmark_comparison <- landmark_comparison[order(-landmark_comparison$Distance),]

# View comparison
View(landmark_comparison)

# 3D visualisation
plot3d(spec1, col = "blue", size = 1, type = "s")
points3d(spec2, col = "red", size = 6)

####APPLY PATCHES###
