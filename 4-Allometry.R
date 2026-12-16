
#CH. 4 - Allometry and shape ANOVA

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
library(rray)
library(abind)
library(reshape2)
library(scales)

#require(devtools)
#install_github("JeroenSmaers/evomap")
#devtools::install_github("wabarr/ggphylomorpho")
#devtools::install_github("aphanotus/borealis")
#devtools::install_github("kassambara/easyGgplot2")
#remotes::install_github("r-lib/rray")

#ALLOMETRY CORRECTION ----
##Evaluate allometry and get the allometry-free shapes using LogCS, use this for analyses

#Regression shape on logCS size
allometry <- procD.lm(gdf$coords ~ gdf$size, turbo = F, iter=999, print.progress = TRUE) 

#Main results of ANOVA analysis of allometry with logCS
summary(allometry) 

#Regression score of shape vs logCS - regression method with "RegScore" plotting
allometry_plot_regscore <- plot(allometry, type = "regression",predictor = gdf$size, reg.type = "RegScore",
                                main = "Shape vs logCS",xlab = "logCS", pch = 21, col = "chartreuse4", bg = "chartreuse4", cex = 1.2, font.main = 2)   #improve graphics
text(x = gdf$size, y = allometry_plot_regscore$RegScore, labels = gdf$Id,
     pos = 3, offset = 0.5, cex = 0.75)    #improve appearance of labels

##Add regression line with confidence intervals to plot
#Create object to use for linear model
allometry_regscores <- allometry_plot_regscore[["RegScore"]] 

#Linear model for line
allometry_regline <- lm(allometry_regscores ~ gdf$size)

# Add regression line
abline(allometry_regline, col = "black", lwd = 2)

# Add 95% confidence interval
allometry_pred <- predict(allometry_regline, interval = "confidence")
ord <- order(gdf$size)
lines(gdf$size[ord], allometry_pred[ord, "lwr"], lty = 2, col = "black")
lines(gdf$size[ord], allometry_pred[ord, "upr"], lty = 2, col = "black")

#Regression shape on logCS size and type
allometry_type <- procD.lm(gdf$coords ~ gdf$size * gdf$type, turbo = F, iter=999, print.progress = TRUE) 

#Main results of ANOVA analysis of allometry with logCS
summary(allometry_type) 

#Regression score of shape vs logCS - regression method with "RegScore" plotting
allometry_type_plot_regscore <- plot(allometry_type, type = "regression",predictor = gdf$size, reg.type = "RegScore",
                                main = "Shape vs logCS * type",xlab = "logCS", pch = 21, col = "darkorchid1", bg = "darkorchid1", cex = 1.2, font.main = 2)   #improve graphics
text(x = gdf$size, y = allometry_type_plot_regscore$RegScore, labels = gdf$Id,
     pos = 3, offset = 0.5, cex = 0.75)    #improve appearance of labels

##Add regression line with confidence intervals to plot
#Create object to use for linear model
allometry_type_regscores <- allometry_type_plot_regscore[["RegScore"]] 

#Linear model for line
allometry_type_regline <- lm(allometry_type_regscores ~ gdf$size)

# Add regression line
abline(allometry_type_regline, col = "black", lwd = 2)

# Add 95% confidence interval
allometry_type_pred <- predict(allometry_type_regline, interval = "confidence")
ord <- order(gdf$size)
lines(gdf$size[ord], allometry_type_pred[ord, "lwr"], lty = 2, col = "black")
lines(gdf$size[ord], allometry_type_pred[ord, "upr"], lty = 2, col = "black")

#Regression shape on logCS size and sex
allometry_sex <- procD.lm(gdf$coords ~ gdf$size * gdf$sex, turbo = F, iter=999, print.progress = TRUE) 

#Main results of ANOVA analysis of allometry with logCS
summary(allometry_sex) 

#Regression score of shape vs logCS - regression method with "RegScore" plotting
allometry_sex_plot_regscore <- plot(allometry_sex, type = "regression",predictor = gdf$size, reg.type = "RegScore",
                                     main = "Shape vs logCS * sex",xlab = "logCS", pch = 21, col = "gold3", bg = "gold3", cex = 1.2, font.main = 2)   #improve graphics
text(x = gdf$size, y = allometry_sex_plot_regscore$RegScore, labels = gdf$Id,
     pos = 3, offset = 0.5, cex = 0.75)    #improve appearance of labels

##Add regression line with confidence intervals to plot
#Create object to use for linear model
allometry_sex_regscores <- allometry_sex_plot_regscore[["RegScore"]] 

#Linear model for line
allometry_sex_regline <- lm(allometry_sex_regscores ~ gdf$size)

# Add regression line
abline(allometry_sex_regline, col = "black", lwd = 2)

# Add 95% confidence interval
allometry_sex_pred <- predict(allometry_sex_regline, interval = "confidence")
ord <- order(gdf$size)
lines(gdf$size[ord], allometry_sex_pred[ord, "lwr"], lty = 2, col = "black")
lines(gdf$size[ord], allometry_sex_pred[ord, "upr"], lty = 2, col = "black")

#Regression shape on logCS size and region
allometry_region <- procD.lm(gdf$coords ~ gdf$size * gdf$region, turbo = F, iter=999, print.progress = TRUE) 

#Main results of ANOVA analysis of allometry with logCS
summary(allometry_region) 

#Regression score of shape vs logCS - regression method with "RegScore" plotting
allometry_region_plot_regscore <- plot(allometry_region, type = "regression",predictor = gdf$size, reg.type = "RegScore",
                                    main = "Shape vs logCS * region",xlab = "logCS", pch = 21, col = "dodgerblue", bg = "dodgerblue", cex = 1.2, font.main = 2)   #improve graphics
text(x = gdf$size, y = allometry_region_plot_regscore$RegScore, labels = gdf$Id,
     pos = 3, offset = 0.5, cex = 0.75)    #improve appearance of labels

##Add regression line with confidence intervals to plot
#Create object to use for linear model
allometry_region_regscores <- allometry_region_plot_regscore[["RegScore"]] 

#Linear model for line
allometry_region_regline <- lm(allometry_region_regscores ~ gdf$size)

# Add regression line
abline(allometry_region_regline, col = "black", lwd = 2)

# Add 95% confidence interval
allometry_region_pred <- predict(allometry_region_regline, interval = "confidence")
ord <- order(gdf$size)
lines(gdf$size[ord], allometry_region_pred[ord, "lwr"], lty = 2, col = "black")
lines(gdf$size[ord], allometry_region_pred[ord, "upr"], lty = 2, col = "black")

#Regression shape on type and region
shape_type_region <- procD.lm(gdf$coords ~ gdf$type * gdf$region, turbo = F, iter=999, print.progress = TRUE) 

#Main results of ANOVA analysis of allometry with logCS
summary(shape_type_region) 

sink("Output/allometry and shape.txt")
print("shape vs size")
summary(allometry) 
print("shape vs size * type")
summary(allometry_type) 
print("shape is sign. correlated with type but not with size")
print("shape vs size * sex")
summary(allometry_sex) 
print("shape vs size * region")
summary(allometry_region) 
print("shape vs type and region")
summary(shape_type_region) 
print("shape varies mostly with modification but also by region, no sign interatciton between the two")
sink()

###### 
#Next - ch. 5 - Asymmetry
