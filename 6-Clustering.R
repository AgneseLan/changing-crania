#CH. 6 - Clustering analyses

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
library(reshape2)
library(scales)
require(grid)
library(Anthropometry)
library(cluster)

#require(devtools)
#install_github("JeroenSmaers/evomap")
#devtools::install_github("wabarr/ggphylomorpho")
#devtools::install_github("aphanotus/borealis")
#devtools::install_github("kassambara/ggcorrplot")
#apropos("x") lists objects with matching part of name

#CLUSTERING SHAPES ----
#Test if modified and unmodified shapes cluster together

#Whole skull
gpa2 <- gpagen(shape_array, verbose = T)

#Save proc distances
proc_dist <- gpa2$procD

#Clustering ward
cluster_pDist_ward <- hclust(proc_dist, method = "ward.D2")

#Calculate best number or clusters
# Calculate average silhouette width for Ward clusters
sil_width <- numeric(6)

for (k in 2:6) {
  groups <- cutree(cluster_pDist_ward, k = k)
  sil_width[k] <- mean(silhouette(groups, proc_dist)[, "sil_width"])
}

# Plot silhouette results
plot(2:6, sil_width[2:6], type = "b", pch = 19, xlab = "Number of clusters", ylab = "Average silhouette width", main = "Optimal number of clusters")

# Identify optimal number
k_best <- which.max(sil_width)
k_best

#All specs
plot(cluster_pDist_ward, labels = Ids, main = "Cluster Proc. Distances",
     xlab = NULL, ylab = "ProcDist") #labels specimens
rect.hclust(cluster_pDist_ward, k = 3)
plot(cluster_pDist_ward, labels = region, main = "Cluster Proc. Distances",
     xlab = NULL, ylab = "ProcDist") #labels regions
rect.hclust(cluster_pDist_ward, k = 3)
plot(cluster_pDist_ward, labels = type, main = "Cluster Proc. Distances",
     xlab = NULL, ylab = "ProcDist") #labels types
rect.hclust(cluster_pDist_ward, k = 3)
plot(cluster_pDist_ward, labels = sex, main = "Cluster Proc. Distances",
     xlab = NULL, ylab = "ProcDist") #labels sexes
rect.hclust(cluster_pDist_ward, k = 3)

jpeg("Output/cluster_plot_specimen.jpg", width = 2400, height = 1800, res = 300)
plot(cluster_pDist_ward, labels = Ids, main = "Cluster Proc. Distances", xlab = NULL, ylab = "ProcDist")
rect.hclust(cluster_pDist_ward, k = 3)
dev.off()
jpeg("Output/cluster_plot_region.jpg", width = 2400, height = 1800, res = 300)
plot(cluster_pDist_ward, labels = region, main = "Cluster Proc. Distances", xlab = NULL, ylab = "ProcDist")
rect.hclust(cluster_pDist_ward, k = 3)
dev.off()
jpeg("Output/cluster_plot_type.jpg", width = 2400, height = 1800, res = 300)
plot(cluster_pDist_ward, labels = type, main = "Cluster Proc. Distances", xlab = NULL, ylab = "ProcDist")
rect.hclust(cluster_pDist_ward, k = 3)
dev.off()
jpeg("Output/cluster_plot_sex.jpg", width = 2400, height = 1800, res = 300)
plot(cluster_pDist_ward, labels = sex, main = "Cluster Proc. Distances", xlab = NULL, ylab = "ProcDist")
rect.hclust(cluster_pDist_ward, k = 3)
dev.off()

# Assign cluster membership
ward_groups <- cutree(cluster_pDist_ward, k = k_best)

# Compare clusters with existing classifications
cluster_results <- data.frame(sample = Ids, cluster = factor(ward_groups), region = region, type = type, sex = sex)

# Cluster membership by type
table(cluster_results$cluster, cluster_results$type)

# Cluster membership by region
table(cluster_results$cluster, cluster_results$region)

# Cluster membership by sex
table(cluster_results$cluster, cluster_results$sex)

##Calculate kmeans grouping using shape data ----
#Use k optimized using clustering plots

#k=3 best
shape_clusters <- LloydShapes(gpa2$coords, numClust = 3, simul = F, verbose = T)

asig <- shape_clusters$asig 
table(asig) 

#Plot with kmeans cluster labels
plot(cluster_pDist_ward, labels = asig, main = "Cluster Proc. Distances",
     xlab = NULL, ylab = "ProcDist")
rect.hclust(cluster_pDist_ward, k = 3)

#k = 2
shape_clusters2 <- LloydShapes(gpa2$coords, numClust = 2, simul = F, verbose = T)

asig2 <- shape_clusters2$asig 
table(asig2) 

#Plot with kmeans cluster labels
plot(cluster_pDist_ward, labels = asig2, main = "Cluster Proc. Distances",
     xlab = NULL, ylab = "ProcDist")
rect.hclust(cluster_pDist_ward, k = 2)

clusters_all_ward <- rect.hclust(cluster_pDist_ward, k = 3)

#Clusters table to save
clusters_table <- data.frame(sample = dimnames(gpa2$coords)[[3]],
  country = classifiers$country[match(dimnames(gpa2$coords)[[3]], classifiers$sample)],
  type = classifiers$type[match(dimnames(gpa2$coords)[[3]], classifiers$sample)],
  sex = classifiers$sex[match(dimnames(gpa2$coords)[[3]], classifiers$sample)],
  cluster = shape_clusters$asig)

write.csv(clusters_table, "Output/clusters_table.csv", row.names = F)

#Save results of significant regression to file
sink("Output/cluster_analyses.txt")
print("All specimens - k=3")
print("ward")
clusters_all_ward
print("kmeans shape")
table(asig)
setNames(asig, Ids)
sink() 

##Kmeans on PC scores ----

# K-means clustering (2 clusters)
kmeans_2 <- kmeans(PCA_all$x, centers = 2, nstart = 100)

# Add cluster assignments
pcscores_all$cluster <- factor(kmeans_2$cluster)

# Plot PC1 against PC2 k=2
PCA_kmeans2_ggplot <- ggplot(pcscores_all, aes(x = Comp1, y = Comp2, label = specimens)) +
  geom_point(aes(shape = type, colour = region), size = 3) +
  geom_text_repel(colour = "black", size = 4, max.overlaps = Inf) +
  stat_ellipse(data = subset(pcscores_all, cluster == 1), aes(x = Comp1, y = Comp2), inherit.aes = FALSE, colour = "black", linetype = "solid", linewidth = 1) +
  stat_ellipse(data = subset(pcscores_all, cluster == 2), aes(x = Comp1, y = Comp2), inherit.aes = FALSE, colour = "grey", linetype = "dashed", linewidth = 1) +
  scale_shape_manual(name = "Modification", values = type_shapes) +
  scale_colour_manual(name = "Region", values = region_colours, guide = guide_legend(label.theme = element_text(size = 10, face = "italic"))) +
  theme_bw() +
  xlab(paste0("PC 1 (", round(as.numeric(PCA_all$sdev[1]^2 / sum(PCA_all$sdev^2) * 100), 2), "%)")) +
  ylab(paste0("PC 2 (", round(as.numeric(PCA_all$sdev[2]^2 / sum(PCA_all$sdev^2) * 100), 2), "%)")) +
  theme(legend.title = element_text(size = 12, face = "bold"))

PCA_kmeans2_ggplot 

# K-means clustering (3 clusters)
kmeans_3 <- kmeans(PCA_all$x, centers = 3, nstart = 100)

# Add cluster assignments
pcscores_all$cluster <- factor(kmeans_3$cluster)

# Plot PC1 against PC2 k=2
PCA_kmeans3_ggplot <- ggplot(pcscores_all, aes(x = Comp1, y = Comp2, label = specimens)) +
  geom_point(aes(shape = type, colour = region), size = 3) +
  geom_text_repel(colour = "black", size = 4, max.overlaps = Inf) +
  stat_ellipse(data = subset(pcscores_all, cluster == 1), colour = "black", linetype = "solid", linewidth = 1) +
  stat_ellipse(data = subset(pcscores_all, cluster == 2), colour = "grey50", linetype = "dashed", linewidth = 1) +
  stat_ellipse(data = subset(pcscores_all, cluster == 3), colour = "grey75", linetype = "dotted", linewidth = 1) +
  scale_shape_manual(name = "Modification", values = type_shapes) +
  scale_colour_manual(name = "Region", values = region_colours, guide = guide_legend(label.theme = element_text(size = 10, face = "italic"))) +
  theme_bw() +
  xlab(paste0("PC 1 (", round(as.numeric(PCA_all$sdev[1]^2 / sum(PCA_all$sdev^2) * 100), 2), "%)")) +
  ylab(paste0("PC 2 (", round(as.numeric(PCA_all$sdev[2]^2 / sum(PCA_all$sdev^2) * 100), 2), "%)")) +
  theme(legend.title = element_text(size = 12, face = "bold"))

PCA_kmeans3_ggplot 
