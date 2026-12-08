
#CH.3 - Run GPA and PCA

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
library(car)
library(Rvcg)
library(scales)
library(rgl)
library(ggnewscale)

#devtools::install_github("JeroenSmaers/evomap")
#devtools::install_github("wabarr/ggphylomorpho")
#devtools::install_github("aphanotus/borealis")

#DATA PREP ----

###SET WD to root folder from console!! -->

#Import classifiers
classifiers <- read_csv("Data/specimens_data.csv")
glimpse(classifiers)

#Make sure the specimens are in the same order before proceeding!!!
shape_array <- patchedLMs[, , match(classifiers$sample, dimnames(patchedLMs)[[3]])]

identical(dimnames(shape_array)[[3]], classifiers$sample, attrib.as.set = T)

#Check for outliers in raw data shape array, they would be displayed in red
#Might be due to absent bones, check misstable list
plotOutliers(shape_array)
#Plot outliers landmarks to search for possible problems - check file name to find number in classifiers
#checkLM(shape_array, path="Data/ply/", pt.size = 5, suffix=".ply", render = "s", begin = 162, point = "s")

#Save txt file of output
sink("Output/outliers_raw.txt")
print(plotOutliers(shape_array))
sink() 
#Mark where outliers end based on plot

#Save specimens names as object
specimens <- dimnames(shape_array)[[3]]

#Save Id as object, useful for later analysis
Ids <- classifiers$specimen_ID

#Save sex as factor, useful for later analysis
sex <- as.factor(classifiers$sex)
#Check how many colors are needed
levels(sex) #2
#To capitalize or change spelling
levels(sex) <- c("Female", "Male")

#Save type as factor, useful for later analysis
type <- as.factor(classifiers$type)
#Check how many colors are needed
levels(type) #2
#To capitalize or change spelling
levels(type) <- c("Modified", "Unmodified")

#Save region as factor, useful for later analysis
region <- as.factor(classifiers$country)
#Check how many colors are needed
levels(region) #2
#To capitalize or change spelling
levels(region) <- c("Cuba" , "Venezuela")

##Create project palettes----

#Colours

sex_colours <- c("#E69F00", "#0072B2")

type_colours <- c("#009E73", "#CC79A7")

region_colours <- c("#D55E00", "#F0E442")

#Shapes

sex_shapes <- c(16,1) #circles

type_shapes <- c(17,2) #triangles

region_shapes <- c(15,0) #squares


#GPA ALIGNMENT ----

#Procrustes alignment, should also show mean config coordinates
gpa <- gpagen(shape_array) 

#Save Centroid size as object
Csize <- gpa$Csize 
#Log-transform Centroid size as object
logCsize <- log10(Csize) 

#Save mean shape to create links
mean_shape <- gpa$consensus 

#Coordinates of all specimens after GPA alignment
coords <- gpa$coords 

#Plot all specimens with mean to check that all landmarks are ok
plotAllSpecimens(coords, mean = TRUE, label = F)
#Save screenshot of 3D viewer

#Check for outliers, they would be displayed in red - most immature ones are normal as outliers
plotOutliers(coords)
#Plot landmarks from outliers in 3D to check how they look
spheres3d(mean_shape, r = 0.0005)
spheres3d(coords[,,"aml_10"], r = 0.0005, col="red")

#checkLM(shape_array, path="", pt.size = 2, suffix=".ply", render="s", begin = 65) 
#to run if needed to check plotting of points on mesh

##Make data frame for analyses in geomorph
gdf <- geomorph.data.frame(coords = coords,
                           Id = classifiers$sample, sex = classifiers$sex, type = classifiers$type,
                           region = classifiers$country, size = logCsize)
glimpse(gdf)

#Checking specimens----

# Select two specimens
spec1 <- gdf$coords[,,"aml_1"]
spec2 <- gdf$coords[,,"aml_5"]
spec3 <- gdf$coords[,,"aml_4"]

# Calculate coordinate differences
landmark_diff <- spec2 - spec1
landmark_diff1 <- spec3 - spec1
landmark_diff2 <- spec3 - spec2

# Create landmark comparison table
# Calculate Euclidean distances between corresponding landmarks
landmark_comparison <- data.frame(
  Landmark = 1:dim(gdf$coords)[1],
  aml_1_vs_aml_5 = sqrt(rowSums((spec2 - spec1)^2)),
  aml_1_vs_aml_4 = sqrt(rowSums((spec3 - spec1)^2)),
  aml_5_vs_aml_4 = sqrt(rowSums((spec3 - spec2)^2))
)

# View difference table
View(landmark_comparison)

# Sort landmarks by largest difference
landmark_comparison <- landmark_comparison[order(-landmark_comparison$Distance),]

# View comparison
View(landmark_comparison)

# 3D visualisation
plot3d(spec1, col = "blue", size = 1, type = "s")
points3d(spec2, col = "red", size = 6)
#plot3d(spec3, col = "gray", size = 0.5, type = "s")

#PCA COMPLETE DATASET ----

#Run PCA on complete dataset
PCA_all <- gm.prcomp(gdf$coords)

#List of PC components and proportion of variation
PCA_all 

#Save PCA results to file
sink("Output/PCA_all_components.txt")
print("PCA complete dataset")
print(PCA_all)
sink() 

##View plot
pca_plot <- plot(PCA_all, main = "PCA all data - PC1-PC2",  pch = 21, #title and type of point to be used
                 col = "deeppink",   #border of points
                 bg = "deeppink",    #fill of points
                 cex = 1,            #size of points (1=regular)
                 font.main = 2)       #bold font for title
#Add quick labels to plot
text(x = PCA_all$x[,1], y = PCA_all$x[,2], labels = rownames(PCA_all$x), 
     pos = 1,       #position relative to data point
     offset = 0.5,  #distance from data point
     cex = 0.75)    #font size (1=regular)

#Save PC scores as object to use later
pcscores_all <- PCA_all$x 

#####Save shapes of extremes for axes used in plot----
PC1min_all <- PCA_all[["shapes"]][["shapes.comp1"]][["min"]]
PC1max_all <- PCA_all[["shapes"]][["shapes.comp1"]][["max"]] 
PC2min_all <- PCA_all[["shapes"]][["shapes.comp2"]][["min"]] 
PC2max_all <- PCA_all[["shapes"]][["shapes.comp2"]][["max"]] 

#Show 3D deformation from mean with points overlay, do this for all 4 extremes - using spheres3D for points
#PC1min colors
#spheres3d(mean_shape, radius=.0005, color = "gray60", alpha = 0.5, fastTransparency = T) - plot mean specimens with transparency
PC1min_all_points <- spheres3d(PC1min_all, radius=.001, color = col_modules)

rgl.snapshot(filename = "Output/PC1min_all.png") 
rgl.snapshot(filename = "Output/PC1min_all1.png") 
clear3d()

#PC1max colors
PC1max_all_points <- spheres3d(PC1max_all, radius=.001, color = col_modules)

rgl.snapshot(filename = "Output/PC1max_all.png") 
rgl.snapshot(filename = "Output/PC1max_all1.png") 
clear3d()

#PC2min colors
PC2min_all_points <- spheres3d(PC2min_all, radius=.001, color = col_modules)

rgl.snapshot(filename = "Output/PC2min_all.png") 
rgl.snapshot(filename = "Output/PC2min_all1.png") 
clear3d()

#PC2max colors
PC2max_all_points <- spheres3d(PC2max_all, radius=.001, color = col_modules)

rgl.snapshot(filename = "Output/PC2max_all.png") 
rgl.snapshot(filename = "Output/PC2max_all1.png") 
clear3d()

##Make better PCA plot using ggplot----
#Read PC scores as tibble
pcscores_all <- as_tibble(pcscores_all)
#Add labels and other attributes to tibble as columns
pcscores_all <- pcscores_all %>% mutate(specimens = gdf$Id, region = gdf$region, type = gdf$type,
                                        sex = gdf$sex, size = gdf$size)
glimpse(pcscores_all)

#Nice PCA plot with stages and type
PCA_all_ggplot <- ggplot(  pcscores_all,
  aes(x = Comp1, y = Comp2, label = specimens)) +
  geom_point(    aes(shape = type, colour = region),size = 3) +
  geom_text_repel(colour = "black", size = 4, max.overlaps = Inf) +
  scale_shape_manual(name = "Modification", values = type_shapes) +
  scale_colour_manual(name = "Region", values = region_colours, guide = guide_legend(label.theme = element_text(size = 10, face = "italic"))) +
  theme_bw() +
  xlab(paste0("PC 1 (",round(as.numeric(PCA_all$sdev[1]^2 / sum(PCA_all$sdev^2) * 100), 2),"%)")) +
  ylab(paste0("PC 2 (",round(as.numeric(PCA_all$sdev[2]^2 / sum(PCA_all$sdev^2) * 100), 2),"%)")) +
  theme(legend.title = element_text(size = 12, face = "bold"))

#Visualize plot and save as PDF using menu in bar on the right
PCA_all_ggplot

#Make hulls for PCA plot with hulls around regions
# Divide by region first
hulls_all_type_Cuba <- pcscores_all %>%
  filter(region %in% c("Cuban")) %>%
  group_by(type) %>%
  slice(chull(Comp1, Comp2)) %>%
  rename(x = Comp1, y = Comp2)

hulls_all_type_Ven <- pcscores_all %>%
  filter(region %in% c("Venezuelan")) %>%
  group_by(type) %>%
  slice(chull(Comp1, Comp2)) %>%
  rename(x = Comp1, y = Comp2)

# PCA plot with four unfilled hull outlines
PCA_all_type_ggplot <- ggplot(pcscores_all, aes(x = Comp1, y = Comp2, label = specimens)) +
  geom_polygon(data = hulls_all_type_Cuba, aes(x = x, y = y, colour = type, group = type), fill = NA, linewidth = 0.8, linetype = "solid", show.legend = FALSE) +
  geom_polygon(data = hulls_all_type_Ven, aes(x = x, y = y, colour = type, group = type), fill = NA, linewidth = 0.8, linetype = "dotted", show.legend = FALSE) +
  scale_colour_manual(values = type_colours) +
  ggnewscale::new_scale_colour() +
  geom_point(aes(shape = type, colour = region), size = 3) +
  geom_text_repel(colour = "black", size = 4, max.overlaps = Inf) +
  scale_shape_manual(name = "Modification", values = type_shapes) +
  scale_colour_manual(name = "Region", values = region_colours) +
  guides(shape = guide_legend(name = "Modification", override.aes = list(colour = type_colours, linetype = c("solid", "dotted"), linewidth = 1.2))) +
  theme_bw() +
  xlab(paste0("PC 1 (", round(PCA_all$sdev[1]^2 / sum(PCA_all$sdev^2) * 100, 2), "%)")) +
  ylab(paste0("PC 2 (", round(PCA_all$sdev[2]^2 / sum(PCA_all$sdev^2) * 100, 2), "%)")) +
  theme(legend.title = element_text(size = 12, face = "bold"))

PCA_all_type_ggplot

#Add phylopics for type
PCA_all_type_ggplot <- 
  PCA_all_type_ggplot +
  add_phylopic(myst, alpha = 1, x = -0.05, y = -0.15, ysize = 0.03, color = "gray30")+
  add_phylopic(odont, alpha = 1, x = 0.2, y = 0.2, ysize = 0.05, color = "gray20")
PCA_all_type_ggplot

#Make hulls for PCA plot with hulls around type
hulls_all_sex <- pcscores_all %>%
  group_by(sex) %>%
  slice(chull(Comp1, Comp2)) %>%
  rename(x = Comp1, y = Comp2)

#Nice PCA plot with hulls around type 
PCA_all_sex_ggplot1 <- ggplot(pcscores_all, aes(x = Comp1, y = Comp2))+
  geom_polygon(data = hulls_all_sex, aes(x = x, y = y, region = sex, colour = sex, linetype = region), inherit.aes = F,
               size = 0.8, alpha = 0.005, show.legend = FALSE)+ #colored hulls with transparency
  geom_point(size = 4, aes(shape = type, alpha = type, colour = sex, fill = sex))+
  scale_colour_manual(name = "sex", labels = levels(type), 
                      values = mypalette_taxa, aesthetics = c("colour","fill"),
                      guide = guide_legend(label.theme = element_text(size =10, angle = 0, face = "italic")))+ #to be ordered as they appear in tibble
  scale_alpha_manual(name = "Growth stage", labels =  levels(sex), #to be ordered as they appear in tibble
                     values = c(0.3, 0.5, 0.7, 1))+            #legend and color adjustments
  scale_shape_manual(name = "Growth stage", labels =  levels(sex), 
                     values = shapes_cat)+
  scale_linetype_manual(values = c(1, 2))+
  theme_bw()+
  xlab("PC 1 (45.41%)")+ #copy this from standard PCA plot (PCA_all_plot)
  ylab("PC 2 (23.85%)")+
  theme(legend.title = element_text(size = 11, face = "bold"))+
  guides(shape = guide_legend(override.aes = list(fill = "grey10", colour = "grey10")))

#Visualize plot and save as PDF using menu in bar on the right
PCA_all_sex_ggplot1

##PCA mysticeti only----
#Nice PCA plot with hulls around type - myst only
pcscores_all_myst <- pcscores_all %>% filter(region == "mysticeti")
hulls_all_sex_myst <- hulls_all_sex %>% filter(region == "mysticeti")

PCA_all_sex_myst_ggplot <- ggplot(pcscores_all_myst, aes(x = Comp1, y = Comp2))+
  geom_polygon(data = hulls_all_sex_myst, aes(x = x, y = y, region = sex, colour = sex, linetype = ), inherit.aes = F,
               linewidth = 1, alpha = 0.005, show.legend = FALSE)+ #colored hulls with transparency
  geom_point(size = 4, aes(shape = type, alpha = type, colour = sex, fill = sex))+
  scale_colour_manual(name = "sex", labels = levels(as.factor(pcscores_all_myst$sex)), 
                      values = mypalette_taxa[-c(6,7,9)], aesthetics = c("colour","fill"),
                      guide = guide_legend(label.theme = element_text(size =10, angle = 0, face = "italic")))+ #to be ordered as they appear in tibble
  scale_alpha_manual(name = "Growth stage", labels =  levels(sex), #to be ordered as they appear in tibble
                     values = c(0.3, 0.5, 0.7, 1))+            #legend and color adjustments
  scale_shape_manual(name = "Growth stage", labels =  levels(sex), 
                     values = shapes_cat)+
  scale_linetype_manual(values = c(3,1,2))+
  theme_bw()+
  xlab("PC 1 (45.41%)")+ #copy this from standard PCA plot (PCA_all_plot)
  ylab("PC 2 (23.85%)")+
  theme(legend.title = element_text(size = 11, face = "bold"), 
        legend.position = c(0.85,0.23), legend.key = element_blank(),
        legend.background=element_blank())+
  guides(shape = guide_legend(override.aes = list(fill = "grey10", colour = "grey10")),
         color = "none", fill = "none")

#Visualize plot and save as PDF using menu in bar on the right
PCA_all_sex_myst_ggplot

#Add phylopics for type
PCA_all_sex_myst_ggplot <- 
  PCA_all_sex_myst_ggplot +
  add_phylopic(Bala, alpha = 1, x = -0.22, y = -0.12, ysize = 0.017, color = mypalette_taxa[1])+
  add_phylopic(Ball, alpha = 1, x = 0, y = 0, ysize = 0.012, color = mypalette_taxa[2])+
  add_phylopic(Bals, alpha = 1, x = -0.12, y = 0.07, ysize = 0.014, color = mypalette_taxa[3])+
  add_phylopic(Cap, alpha = 1, x = -0.23, y = 0, ysize = 0.015, color = mypalette_taxa[4])+
  add_phylopic(Esch, alpha = 1, x = -0.09, y = -0.15, ysize = 0.012, color = mypalette_taxa[5])+
  add_phylopic(Meg, alpha = 1, x = -0.03, y = 0.14, ysize = 0.015, color = mypalette_taxa[8])
PCA_all_sex_myst_ggplot

#Get shapes at extremes Mysticeti
#Specify predicted shapes based on position in morphospace (here x/y coordinates)

PC_myst <- PCA_all$x[rows_mysticeti,1:2]
#User-picked spots can be anything, but it in this case evenly-spaced PCA coordinates
preds <- shape.predictor(gdf$coords[,,rows_mysticeti], x= PC_myst, Intercept = FALSE,
                         predPC1_PC2min = c(-0.26, -0.21),
                         predPC1_PC2max = c(0.07, 0.17))

#PC1_PC2max colors
PC1_PC2max_myst_points <- spheres3d(preds$predPC1_PC2max, radius=.002, color = col_modules)

rgl.snapshot(filename = "Output/PC1_PC2max_myst.png") 
rgl.snapshot(filename = "Output/PC1_PC2max_myst1.png") 
clear3d()

#PC1_PC2min colors
PC1_PC2min_myst_points <- spheres3d(preds$predPC1_PC2min, radius=.002, color = col_modules)

rgl.snapshot(filename = "Output/PC1_PC2min_myst.png") 
rgl.snapshot(filename = "Output/PC1_PC2min_myst1.png") 
clear3d()


###Regression PC1 and PC2 ----

#Calculate regression for each component for size
reg_PC1all_size <- lm(Comp1 ~ size, data = pcscores_all)
reg_PC2all_size <- lm(Comp2 ~ size, data = pcscores_all)

#View results and p-value
summary(reg_PC1all_size)
summary(reg_PC2all_size)
anova(reg_PC1all_size)
anova(reg_PC2all_size)

#Save results of significant regression to file
sink("Output/PC1-2all_size_lm.txt")
print("PC1")
summary(reg_PC1all_size)
anova(reg_PC1all_size)
print("PC2")
summary(reg_PC2all_size)
anova(reg_PC2all_size)
sink() 

#Calculate regression for each component taking  into account
reg_PC1all_ <- lm(Comp1 ~ , data = pcscores_all)
reg_PC2all_ <- lm(Comp2 ~ , data = pcscores_all)

#View results and p-value
summary(reg_PC1all_)
summary(reg_PC2all_)
anova(reg_PC1all_)
anova(reg_PC2all_)

#Save results of significant regression to file
sink("Output/PC1-2all__lm.txt")
print("PC1")
summary(reg_PC1all_)
anova(reg_PC1all_)
print("PC2")
summary(reg_PC2all_)
anova(reg_PC2all_)
sink() 

#Calculate regression for each component taking sex into account
reg_PC1all_sex <- lm(Comp1 ~ sex, data = pcscores_all)
reg_PC2all_sex <- lm(Comp2 ~ sex, data = pcscores_all)

#View results and p-value
summary(reg_PC1all_sex)
summary(reg_PC2all_sex)
anova(reg_PC1all_sex)
anova(reg_PC2all_sex)

#Save results of significant regression to file
sink("Output/PC1-2all_sex_lm.txt")
print("PC1")
summary(reg_PC1all_sex)
anova(reg_PC1all_sex)
print("PC2")
summary(reg_PC2all_sex)
anova(reg_PC2all_sex)
sink() 

#Calculate regression for each component taking type into account
reg_PC1all_type <- lm(Comp1 ~ type, data = pcscores_all)
reg_PC2all_type <- lm(Comp2 ~ type, data = pcscores_all)

#View results and p-value
summary(reg_PC1all_type)
summary(reg_PC2all_type)
anova(reg_PC1all_type)
anova(reg_PC2all_type)

#Save results of significant regression to file
sink("Output/PC1-2all_type_lm.txt")
print("PC1")
summary(reg_PC1all_type)
anova(reg_PC1all_type)
print("PC2")
summary(reg_PC2all_type)
anova(reg_PC2all_type)
sink() 

#Calculate regression for each component taking region into account
reg_PC1all_region <- lm(Comp1 ~ region, data = pcscores_all)
reg_PC2all_region <- lm(Comp2 ~ region, data = pcscores_all)

#View results and p-value
summary(reg_PC1all_region)
summary(reg_PC2all_region)
anova(reg_PC1all_region)
anova(reg_PC2all_region)

#Save results of significant regression to file
sink("Output/PC1-2all_region_lm.txt")
print("PC1")
summary(reg_PC1all_region)
anova(reg_PC1all_region)
print("PC2")
summary(reg_PC2all_region)
anova(reg_PC2all_region)
sink() 

#Calculate regression for each component taking  mode into account
reg_PC1all_ <- lm(Comp1 ~ , data = pcscores_all)
reg_PC2all_ <- lm(Comp2 ~ , data = pcscores_all)

#View results and p-value
summary(reg_PC1all_)
summary(reg_PC2all_)
anova(reg_PC1all_)
anova(reg_PC2all_)

#Save results of significant regression to file
sink("Output/PC1-2all__lm.txt")
print("PC1")
summary(reg_PC1all_)
anova(reg_PC1all_)
print("PC2")
summary(reg_PC2all_)
anova(reg_PC2all_)
sink() 

#Calculate regression for each component taking  mode into account - Mysticeti only
reg_PC1all__myst <- lm(Comp1[rows_mysticeti] ~ [rows_mysticeti], data = pcscores_all)
reg_PC2all__myst <- lm(Comp2[rows_mysticeti] ~ [rows_mysticeti], data = pcscores_all)

#View results and p-value
summary(reg_PC1all__myst)
summary(reg_PC2all__myst)
anova(reg_PC1all__myst)
anova(reg_PC2all__myst)

#Save results of significant regression to file
sink("Output/PC1-2all__myst_lm.txt")
print("PC1")
summary(reg_PC1all__myst)
anova(reg_PC1all__myst)
print("PC2")
summary(reg_PC2all__myst)
anova(reg_PC2all__myst)
sink() 

#Calculate regression for each component taking  into account - Mysticeti only
reg_PC1all__myst <- lm(Comp1[rows_mysticeti] ~ [rows_mysticeti], data = pcscores_all)
reg_PC2all__myst <- lm(Comp2[rows_mysticeti] ~ [rows_mysticeti], data = pcscores_all)

#View results and p-value
summary(reg_PC1all__myst)
summary(reg_PC2all__myst)
anova(reg_PC1all__myst)
anova(reg_PC2all__myst)

#Save results of significant regression to file
sink("Output/PC1-2all__myst_lm.txt")
print("PC1")
summary(reg_PC1all__myst)
anova(reg_PC1all__myst)
print("PC2")
summary(reg_PC2all__myst)
anova(reg_PC2all__myst)
sink() 

#Calculate regression for each component taking sex into account - Mysticeti only
reg_PC1all_sex_myst <- lm(Comp1[rows_mysticeti] ~ sex[rows_mysticeti], data = pcscores_all)
reg_PC2all_sex_myst <- lm(Comp2[rows_mysticeti] ~ sex[rows_mysticeti], data = pcscores_all)

#View results and p-value
summary(reg_PC1all_sex_myst)
summary(reg_PC2all_sex_myst)
anova(reg_PC1all_sex_myst)
anova(reg_PC2all_sex_myst)

#Save results of significant regression to file
sink("Output/PC1-2all_sex_myst_lm.txt")
print("PC1")
summary(reg_PC1all_sex_myst)
anova(reg_PC1all_sex_myst)
print("PC2")
summary(reg_PC2all_sex_myst)
anova(reg_PC2all_sex_myst)
sink() 

#Calculate regression for each component taking  mode and sex into account
reg_PC1all__cat <- lm(Comp1 ~  * type, data = pcscores_all)
reg_PC2all__cat <- lm(Comp2 ~  * type, data = pcscores_all)

#View results and p-value
summary(reg_PC1all__cat)
summary(reg_PC2all__cat)
anova(reg_PC1all__cat)
anova(reg_PC2all__cat)

#Save results of significant regression to file
sink("Output/PC1-2all__cat_lm.txt")
print("PC1")
summary(reg_PC1all__cat)
anova(reg_PC1all__cat)
print("PC2")
summary(reg_PC2all__cat)
anova(reg_PC2all__cat)
sink() 

#Save results of all regressions to 1 file
sink("Output/PC1-2_all_lm.txt")
print("PC1")
anova(reg_PC1all_size)
anova(reg_PC1all_)
anova(reg_PC1all_sex)
anova(reg_PC1all_type)
anova(reg_PC1all_region)
anova(reg_PC1all_sex_myst)
anova(reg_PC1all__myst)
anova(reg_PC1all_)
anova(reg_PC1all__myst)
anova(reg_PC1all__cat)
print("PC2")
anova(reg_PC2all_size)
anova(reg_PC2all_)
anova(reg_PC2all_sex)
anova(reg_PC2all_type)
anova(reg_PC2all_region)
anova(reg_PC2all_sex_myst)
anova(reg_PC2all__myst)
anova(reg_PC2all_)
anova(reg_PC2all__myst)
anova(reg_PC2all__cat)
sink()

###### 
#Next - ch. 4 - ANOVA  whole skull