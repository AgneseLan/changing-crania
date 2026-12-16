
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
Ids <- classifiers$sample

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

#Meshes warped min and max
#Find best specimen for refmesh
ref_specimen <- findMeanSpec(gdf$coords)
ref_specimen

#Decimate corresponding mesh, check and delete teeth if needed
#Import mesh
ref_mesh <- read.ply("D:/OneDrive/my research project/R analyses/changing-crania/Data/refmesh.ply")

#Mean shape meshes for reference
ref_shape <- mshape(gdf$coords)

# Warp reference mesh
mesh_PC1_min <- warpRefMesh(ref_mesh, ref_shape, PC1min_all)
shade3d(mesh_PC1_min, color = "lightgrey", specular = "white")
rgl.snapshot(filename = "Output/PC1min_all.png") 
rgl.snapshot(filename = "Output/PC1min_all1.png") 
clear3d()

mesh_PC1_max <- warpRefMesh(ref_mesh, ref_shape,  PC1max_all)
shade3d(mesh_PC1_max, color = "lightgrey", specular = "white")
rgl.snapshot(filename = "Output/PC1max_all.png") 
rgl.snapshot(filename = "Output/PC1max_all1.png") 
clear3d()

mesh_PC2_min <- warpRefMesh(ref_mesh, ref_shape,  PC2min_all)
shade3d(mesh_PC2_min, color = "lightgrey", specular = "white")
rgl.snapshot(filename = "Output/PC2min_all.png") 
rgl.snapshot(filename = "Output/PC2min_all1.png") 
clear3d()

mesh_PC2_max <- warpRefMesh(ref_mesh, ref_shape, PC2max_all)
shade3d(mesh_PC2_max, color = "lightgrey", specular = "white")
rgl.snapshot(filename = "Output/PC2max_all.png") 
rgl.snapshot(filename = "Output/PC2max_all1.png") 
clear3d()

#Save meshes
vcgPlyWrite(mesh_PC1_min, filename = file.path("Output/PC1_min.ply"), writeCol =F)
vcgPlyWrite(mesh_PC1_max, filename = file.path("Output/PC1_max.ply"), writeCol =F)
vcgPlyWrite(mesh_PC2_min, filename = file.path("Output/PC2_min.ply"), writeCol =F)
vcgPlyWrite(mesh_PC2_max, filename = file.path("Output/PC2_max.ply"), writeCol =F)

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

#Plot
PCA_all_type_ggplot <- ggplot(pcscores_all, aes(x = Comp1, y = Comp2, label = specimens)) +
  geom_polygon(data = hulls_all_type_Cuba, aes(x = x, y = y, colour = type, group = type), fill = NA, linewidth = 1.1, linetype = "solid", show.legend = FALSE) +
  geom_polygon(data = hulls_all_type_Ven, aes(x = x, y = y, colour = type, group = type), fill = NA, linewidth = 1.1, linetype = "dashed", show.legend = FALSE) +
  scale_colour_manual(values = type_colours) +
  ggnewscale::new_scale_colour() +
  geom_point(aes(shape = type, colour = region), size = 3) +
  geom_segment(data = data.frame(region = factor(c("Cuban", "Venezuelan"), levels = c("Cuban", "Venezuelan")), 
               x = NA, y = NA, xend = NA, yend = NA), aes(x = x, y = y, xend = xend, yend = yend, linetype = region), 
               colour = "black", linewidth = 1.1, inherit.aes = FALSE, show.legend = T) +
  geom_text_repel(colour = "black", size = 4, max.overlaps = Inf) +
  scale_shape_manual(name = "Modification", values = type_shapes) +
  scale_colour_manual(name = "Region", values = region_colours, breaks = c("Cuban", "Venezuelan")) +
  scale_linetype_manual(name = "Region", values = c("Cuban" = "solid", "Venezuelan" = "dashed"), breaks = c("Cuban", "Venezuelan")) +
  guides(shape = guide_legend(override.aes = list(colour = type_colours, linetype = 0, size = 5)), 
         colour = guide_legend(keywidth = unit(1.4, "cm"), override.aes = list(linetype = c("solid", "dashed"), linewidth = 1.2, size = 5)))+
  theme_bw() +
  xlab(paste0("PC 1 (", round(PCA_all$sdev[1]^2 / sum(PCA_all$sdev^2) * 100, 2), "%)")) +
  ylab(paste0("PC 2 (", round(PCA_all$sdev[2]^2 / sum(PCA_all$sdev^2) * 100, 2), "%)")) +
  theme(legend.title = element_text(size = 12, face = "bold"))

PCA_all_type_ggplot

# Make hulls around sex
hulls_all_sex <- pcscores_all %>%
  group_by(sex, type) %>%
  slice(chull(Comp1, Comp2)) %>%
  rename(x = Comp1, y = Comp2)

# PCA plot with hulls around sex and points based on type
PCA_all_sex_ggplot <- ggplot(pcscores_all, aes(x = Comp1, y = Comp2, label = specimens)) +
  geom_polygon(data = hulls_all_sex, aes(x = x, y = y, colour = sex, linetype = type, group = interaction(sex, type)), fill = NA, linewidth = 1.1) +
  geom_point(aes(colour = sex, shape = type), size = 3) +
  geom_text_repel(colour = "black", size = 4, max.overlaps = Inf) +
  scale_colour_manual(name = "Sex", values = sex_colours) +
  scale_shape_manual(name = "Modification", values = type_shapes) +
  theme_bw() +
  xlab(paste0("PC 1 (", round(PCA_all$sdev[1]^2 / sum(PCA_all$sdev^2) * 100, 2), "%)")) +
  ylab(paste0("PC 2 (", round(PCA_all$sdev[2]^2 / sum(PCA_all$sdev^2) * 100, 2), "%)")) +
  theme(legend.title = element_text(size = 12, face = "bold"))

PCA_all_sex_ggplot

###Regression PC1 and PC2 ----
#Calculate regression for each component taking family into account
reg_PC1_region <- lm(Comp1 ~ region, data = pcscores_all)
reg_PC2_region <- lm(Comp2 ~ region, data = pcscores_all)

#View results and p-value
summary(reg_PC1_region)
summary(reg_PC2_region)
anova(reg_PC1_region)
anova(reg_PC2_region)

#Calculate regression for each component taking type into account
reg_PC1_type <- lm(Comp1 ~ type, data = pcscores_all)
reg_PC2_type <- lm(Comp2 ~ type, data = pcscores_all)

#View results and p-value
summary(reg_PC1_type)
summary(reg_PC2_type)
anova(reg_PC1_type)
anova(reg_PC2_type)

#Calculate regression for each component taking sex into account
reg_PC1_sex <- lm(Comp1 ~ sex, data = pcscores_all)
reg_PC2_sex <- lm(Comp2 ~ sex, data = pcscores_all)

#View results and p-value
summary(reg_PC1_sex)
summary(reg_PC2_sex)
anova(reg_PC1_sex)
anova(reg_PC2_sex)

#Calculate regression for each component taking region and type into account
reg_PC1_region_type <- lm(Comp1 ~ region + type, data = pcscores_all)
reg_PC2_region_type <- lm(Comp2 ~ region + type, data = pcscores_all)

#View results and p-value
summary(reg_PC1_region_type)
summary(reg_PC2_region_type)
anova(reg_PC1_region_type)
anova(reg_PC2_region_type)

#Calculate regression for each component taking region and sex into account
reg_PC1_region_sex <- lm(Comp1 ~ region * sex, data = pcscores_all)
reg_PC2_region_sex <- lm(Comp2 ~ region * sex, data = pcscores_all)

#View results and p-value
summary(reg_PC1_region_sex)
summary(reg_PC2_region_sex)
anova(reg_PC1_region_sex)
anova(reg_PC2_region_sex)

#Calculate regression for each component taking sex and type into account
reg_PC1_sex_type <- lm(Comp1 ~ sex * type, data = pcscores_all)
reg_PC2_sex_type <- lm(Comp2 ~ sex * type, data = pcscores_all)

#View results and p-value
summary(reg_PC1_sex_type)
summary(reg_PC2_sex_type)
anova(reg_PC1_sex_type)
anova(reg_PC2_sex_type)

#Calculate regression for each component taking region, sex and type into account
reg_PC1_region_sex_type <- lm(Comp1 ~ region + sex + type, data = pcscores_all)
reg_PC2_region_sex_type <- lm(Comp2 ~ region + sex + type, data = pcscores_all)

#View results and p-value
summary(reg_PC1_region_sex_type)
summary(reg_PC2_region_sex_type)
anova(reg_PC1_region_sex_type)
anova(reg_PC2_region_sex_type)

#Save results of res regressions to 1 file
sink("Output/PC1-2_lm.txt")
print("PC1")
anova(reg_PC1_region)
anova(reg_PC1_type)
anova(reg_PC1_sex)
anova(reg_PC1_region_type)
summary(reg_PC1_region_type)
anova(reg_PC1_region_sex)
anova(reg_PC1_sex_type)
anova(reg_PC1_region_sex_type)
print("PC2")
anova(reg_PC2_region)
anova(reg_PC2_type)
anova(reg_PC2_sex)
anova(reg_PC2_region_type)
summary(reg_PC2_region_type)
anova(reg_PC2_region_sex)
anova(reg_PC2_sex_type)
anova(reg_PC2_region_sex_type)
sink()

###### 
#Allometry