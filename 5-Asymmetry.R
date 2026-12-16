
#CH.5 - Asymmetry

#LOAD LIBRARIES ----
#always do this first!!
library(geomorph) 
library(geiger)
library(dplyr)
library(ggplot2)
library(tidyr)
library(tidyverse)
library(ggrepel)
library(gginnards)
library(ggphylomorpho)
library(ggfortify)
library(RColorBrewer) 
library(borealis)
library(ggthemes)
library(ggpubr)
library(ggplotify)
library(Morpho)
library(rphylopic)
library(png)
library(gridExtra)
library(phytools)
library(evomap)
library(landvR)
library(paleomorph)
library(abind)
library(rray)
library(reshape2)
library(scales)
library(Rvcg)
library(rgl)
library(SURGE)
set.seed(17)

#require(devtools)
#install_github("JeroenSmaers/evomap")
#devtools::install_github("wabarr/ggphylomorpho")
#devtools::install_github("aphanotus/borealis")
#devtools::install_github("TGuillerme/landvR")


#apropos("x") lists objects with matching part of name

#SYMMETRY ANALYSIS WITH BILAT.SYMMETRY ----
#Save list of landmarks on curves
sink("Output/curves.txt")
print(my_curves$Curves)
sink() 
#Make csv file with landpairs

#Import csv file with landpairs and transform in 2D array - use only single landmarks!
landpairs <- read_csv("Data/landpairs_LM.csv", col_names = F)
landpairs <- array(c(landpairs$X1, landpairs$X2), dim = c(nrow(landpairs),2)) #first is number of rows
landpairs

#Create object with fixed LMs numbers
fixed_LMs <- c(1:35)

#Make new shape array with only LMs before GPA
shape_array_LM <- shape_array[fixed_LMs,,]

#Analysis of bilateral symmetry
skull_symmetry_all <- bilat.symmetry(shape_array_LM, ind = Ids, object.sym = TRUE, land.pairs = landpairs) 

#Check ANOVA results - significance value of analysis - if no significant value for "side" means objects are symmetrical
summary(skull_symmetry_all)

#Plot on mesh to visualize asymmetry
plot(skull_symmetry_all) 

rgl.snapshot(filename = "Output/skull_symmetry_all.png") 

#Plot better spheres for directional asymmetry
#Highlight region where most asymmetry is - select rows
landpairs

#Divide landpairs by side
landpairs_L <- landpairs[,1]
landpairs_R <- landpairs[,2]

#Vector of midline points
midline <- c(1:11)

#Mean shape for plot
mean_shape_symm <- mshape(skull_symmetry_all[["symm.shape"]])
mean_shape_symm <- array(as.numeric(mean_shape_symm), dim = dim(mean_shape_symm))

#3D plot
skull_symmetry_all_points <- c(
  #first half of skull, left landmarks
  spheres3d(skull_symmetry_all[["DA.component"]][landpairs_L,,1], radius=.005, color ="#DF536B"),
 #second half of skull, right landmarks
 spheres3d(skull_symmetry_all[["DA.component"]][landpairs_R,,2], radius=.005,  color ="#DF536B"),
#mean symmetric shape 
spheres3d(mean_shape_symm[,1], mean_shape_symm[,2], mean_shape_symm[,3], radius=.004, color = "gray90"),
#midline points
spheres3d(mean_shape_symm[midline,], radius=.004, color = "gray70"))

##FLUCTUATING ASYMMETRY ----

#identify the folder where your pts files are
ptsfolder2 <- paste(wd,"/pts2", sep = "")

#import the pts file names
ptslist2 <- dir(ptsfolder2, pattern='\\.pts$', recursive=FALSE)

setwd(ptsfolder2)

shape_array2 <- import_chkpt_data(
  ptslist2,
  my_curves,
  subsampl = TRUE,
  verbose = TRUE
)

# #if you have any missing points, Checkpoint will set them to 9999
shape_array2[shape_array2 == 9999] <- NA

# #correct rare infinite values
shape_array2[shape_array2 == Inf] <- NA
shape_array2[shape_array2== -Inf] <- NA

#Change back WD --->

#Import classifiers
classifiers2 <- read_csv("Data/specimens_data2.csv")
glimpse(classifiers2)

#Make sure the specimens are in the same order before proceeding!!!
shape_array2 <- shape_array2[, , match(classifiers2$sample, dimnames(shape_array2)[[3]])]

identical(dimnames(shape_array2)[[3]], classifiers2$sample, attrib.as.set = T)

#Make new shape array with only LMs before GPA
shape_array_LM2 <- shape_array2[fixed_LMs,,]

#Make full array with all Cuban specmens for FA analysis
cuban_ids <- classifiers$sample[classifiers$country == "Cuban"]

shape_array_C <- abind(shape_array_LM[,,match(cuban_ids, dimnames(shape_array_LM)[[3]])],shape_array_LM2, along = 3)

#Create replica vector
dimnames(shape_array_C)[[3]]

rep <- c(rep(1, 10), rep(2, 10))

#Analysis of bilateral symmetry
skull_symmetry_FA <- bilat.symmetry(shape_array_C, ind = dimnames(shape_array_C)[[3]], replicate = rep, object.sym = TRUE, land.pairs = landpairs) 

#Check ANOVA results - significance value of analysis - if no significant value for "side" means objects are symmetrical
summary(skull_symmetry_FA)

##Asymmetry by variable ----

#First create all vectors
# By region
Cuban <- classifiers$sample[classifiers$country == "Cuban"]
Venezuelan <- classifiers$sample[classifiers$country == "Venezuelan"]

# By sex
Female <- classifiers$sample[classifiers$sex == "F"]
Male <- classifiers$sample[classifiers$sex == "M"]

# By type
Mod <- classifiers$sample[classifiers$type == "Mod"]
Unmod <- classifiers$sample[classifiers$type == "Unmod"]

# By region and type
Cuban_Mod <- classifiers$sample[classifiers$country == "Cuban" & classifiers$type == "Mod"]
Cuban_Unmod <- classifiers$sample[classifiers$country == "Cuban" & classifiers$type == "Unmod"]
Venezuelan_Mod <- classifiers$sample[classifiers$country == "Venezuelan" & classifiers$type == "Mod"]
Venezuelan_Unmod <- classifiers$sample[classifiers$country == "Venezuelan" & classifiers$type == "Unmod"]

# Bilateral symmetry by region
skull_symmetry_Cuban <- bilat.symmetry(shape_array_LM[,,dimnames(shape_array_LM)[[3]] %in% Cuban], ind = Cuban, object.sym = TRUE, land.pairs = landpairs)
summary(skull_symmetry_Cuban)

skull_symmetry_Venezuelan <- bilat.symmetry(shape_array_LM[,,dimnames(shape_array_LM)[[3]] %in% Venezuelan], ind = Venezuelan, object.sym = TRUE, land.pairs = landpairs)
summary(skull_symmetry_Venezuelan)

# Bilateral symmetry by sex
skull_symmetry_Female <- bilat.symmetry(shape_array_LM[,,dimnames(shape_array_LM)[[3]] %in% Female], ind = Female, object.sym = TRUE, land.pairs = landpairs)
summary(skull_symmetry_Female)

skull_symmetry_Male <- bilat.symmetry(shape_array_LM[,,dimnames(shape_array_LM)[[3]] %in% Male], ind = Male, object.sym = TRUE, land.pairs = landpairs)
summary(skull_symmetry_Male)


# Bilateral symmetry by type
skull_symmetry_Mod <- bilat.symmetry(shape_array_LM[,,dimnames(shape_array_LM)[[3]] %in% Mod], ind = Mod, object.sym = TRUE, land.pairs = landpairs)
summary(skull_symmetry_Mod)

skull_symmetry_Unmod <- bilat.symmetry(shape_array_LM[,,dimnames(shape_array_LM)[[3]] %in% Unmod], ind = Unmod, object.sym = TRUE, land.pairs = landpairs)
summary(skull_symmetry_Unmod)


# Bilateral symmetry by region and type
skull_symmetry_Cuban_Mod <- bilat.symmetry(shape_array_LM[,,dimnames(shape_array_LM)[[3]] %in% Cuban_Mod], ind = Cuban_Mod, object.sym = TRUE, land.pairs = landpairs)
summary(skull_symmetry_Cuban_Mod)

skull_symmetry_Cuban_Unmod <- bilat.symmetry(shape_array_LM[,,dimnames(shape_array_LM)[[3]] %in% Cuban_Unmod], ind = Cuban_Unmod, object.sym = TRUE, land.pairs = landpairs)
summary(skull_symmetry_Cuban_Unmod)

skull_symmetry_Venezuelan_Mod <- bilat.symmetry(shape_array_LM[,,dimnames(shape_array_LM)[[3]] %in% Venezuelan_Mod], ind = Venezuelan_Mod, object.sym = TRUE, land.pairs = landpairs)
summary(skull_symmetry_Venezuelan_Mod)

skull_symmetry_Venezuelan_Unmod <- bilat.symmetry(shape_array_LM[,,dimnames(shape_array_LM)[[3]] %in% Venezuelan_Unmod], ind = Venezuelan_Unmod, object.sym = TRUE, land.pairs = landpairs)
summary(skull_symmetry_Venezuelan_Unmod)


sink("Output/skull symmetry.txt")

cat("BILATERAL SYMMETRY ANALYSES\n\n")

cat("OVERALL SAMPLE\n")
cat("A non-significant side effect indicates no significant directional asymmetry (DA).\n")
summary(skull_symmetry_all)

cat("\n\nBY COUNTRY\n")
print("no sign asymmetry in each region")
summary(skull_symmetry_Cuban)
summary(skull_symmetry_Venezuelan)

cat("\n\nBY SEX\n")
print("no sign asymmetry in each sex")
summary(skull_symmetry_Female)
summary(skull_symmetry_Male)

cat("\n\nBY TYPE\n")
print("no sign asymmetry in each type")
summary(skull_symmetry_Mod)
summary(skull_symmetry_Unmod)

cat("\n\nBY COUNTRY AND TYPE\n")
print("no sign asymmetry in each region by type")
summary(skull_symmetry_Cuban_Mod)
summary(skull_symmetry_Cuban_Unmod)
summary(skull_symmetry_Venezuelan_Mod)
summary(skull_symmetry_Venezuelan_Unmod)

cat("\n\nFLUCTUATING ASYMMETRY ANALYSIS\n")
cat("A non-significant individual:side effect indicates no statistically significant FA.\n")
summary(skull_symmetry_FA)

sink()

#####
# ch. 6 Clustering
