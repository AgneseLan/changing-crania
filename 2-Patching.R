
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

save(atlas,file="D:/OneDrive/my research project/R analyses/changing-crania/Output/atlas.R")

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

checkLM(
  patched_specimens,
  path = "D:/OneDrive/my research project/R analyses/changing-crania/Data/plyASCII/",
  pt.size = 1,
  suffix = ".ply",
  render = "s",
  begin = 1
)

patchedLMs <- patched_specimens

save(
  patchedLMs,
  file="D:/OneDrive/my research project/R analyses/changing-crania/Output/patchedLMs.Rdata"
)
