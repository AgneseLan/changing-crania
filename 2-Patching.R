
#CH.2 - Apply patches

#LOAD LIBRARIES ----
#always do this first!!
library(Rvcg)
library(SURGE)
library(rgl)
library(Morpho)
library(tidyverse)
library(geomorph)

## ---- Setup ----

#Read in template done in Checkpoint
patch_coords <- read.table(
  "D:/OneDrive/my research project/R analyses/changing-crania/Data/patching/aml_2_patch.pts"
) |>
  dplyr::select(-1) |>
  as.matrix()

template_mesh <- vcgImport(
  "D:/OneDrive/my research project/R analyses/changing-crania/Data/patching/aml_2.ply"
)

curve_table <- readr::read_csv(
  "D:/OneDrive/my research project/R analyses/changing-crania/Data/Modified_curve_def - copia.csv",
  show_col_types = FALSE
)

my_curves <- create_curve_info(curve_table, n_fixed = 35)

template_specimen <- slid.lms[,, "aml_2"]

#Read curves and points
points <- my_curves$Fixed

curves <- unlist(my_curves$Curve.in)

curvein <- my_curves$Curve.in

#Check model and save
shade3d(template_mesh, col="white")
spheres3d(template_specimen[points,], radius=2.5, col="#DF536B")
spheres3d(template_specimen[curves,], radius=1.5, col="#2297E6")

rgl.snapshot("D:/OneDrive/my research project/R analyses/changing-crania/Output/land_curves_ant.png")
rgl.snapshot("D:/OneDrive/my research project/R analyses/changing-crania/Output/land_curves_dorsal.png")
rgl.snapshot("D:/OneDrive/my research project/R analyses/changing-crania/Output/land_curves_post.png")
rgl.snapshot("D:/OneDrive/my research project/R analyses/changing-crania/Output/land_curves_ventral.png")
rgl.snapshot("D:/OneDrive/my research project/R analyses/changing-crania/Output/land_curves_lat.png")


#Create patch atlas

atlas <- createAtlas(
  mesh = template_mesh,
  landmarks = template_specimen,
  patch = patch_coords,
  corrCurves = curvein,
  patchCurves = NULL,
  keep.fix = points
)

plotAtlas(atlas)

save(atlas,file="D:/OneDrive/my research project/R analyses/changing-crania/Output/atlas.Rdata")

rgl.snapshot("D:/OneDrive/my research project/R analyses/changing-crania/Output/atlas_ant.png")
rgl.snapshot("D:/OneDrive/my research project/R analyses/changing-crania/Output/atlas_dorsal.png")
rgl.snapshot("D:/OneDrive/my research project/R analyses/changing-crania/Output/atlas_post.png")
rgl.snapshot("D:/OneDrive/my research project/R analyses/changing-crania/Output/atlas_ventral.png")
rgl.snapshot("D:/OneDrive/my research project/R analyses/changing-crania/Output/atlas_lat.png")



#Patching and checking----
patched_specimens <- placePatch(
  atlas = atlas,
  dat.array = slid.lms,
  inflate = 1,
  path = "D:/OneDrive/my research project/R analyses/changing-crania/Data/plyASCII/",
  fileext = ".ply"
)

checkLM(patched_specimens,
  path = "D:/OneDrive/my research project/R analyses/changing-crania/Data/plyASCII/",
  pt.size = 1,
  suffix = ".ply",
  render = "s",
  begin = 1
)

patchedLMs <- patched_specimens

save(patchedLMs,
  file="D:/OneDrive/my research project/R analyses/changing-crania/Output/patchedLMs.Rdata")

#Checking specimens----

# Select two specimens
spec1 <- patchedLMs[,,"aml_1"]
spec2 <- patchedLMs[,,"aml_5"]

# Calculate coordinate differences
landmark_diff <- spec2 - spec1

# Create landmark comparison table
landmark_comparison <- data.frame(
  Landmark = 1:559,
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