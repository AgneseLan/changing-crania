
library(Rvcg)
library(rgl)


#script for converting binary to ASCII .ply files ----


#set working directory with ascii or binary ply files
#set output folder
#Create it first
outputfolder<-("D:/OneDrive/my research project/R analyses/changing-crania/Data/plyASCII")
meshlist<-dir(pattern='.ply',recursive=F)

for (i in seq_along(meshlist)) {
  
  x <- vcgImport(file = meshlist[i])
  
  filename <- basename(meshlist[i])
  outfile <- file.path(outputfolder, filename)
  
  vcgPlyWrite(x, filename = outfile, binary = FALSE)
  
  cat("Saved:", outfile, "\n")
}

#check for duplictaed vertices or faces in ply ----

# Folder containing your PLY files
ply_folder <- "D:/OneDrive/my research project/R analyses/changing-crania/Data/plyASCII"

# Find all PLY files, including those in subfolders
ply_files <- list.files(
  ply_folder,
  pattern = "\\.ply$",
  full.names = TRUE,
  recursive = TRUE,
  ignore.case = TRUE
)

# Function to count duplicate vertices and faces
check_ply_duplicates <- function(file) {
  
  tryCatch({
    
    mesh <- vcgImport(file = normalizePath(file, winslash = "/", mustWork = TRUE))
    
    # ---- 1. Duplicate vertices ----
    
    vertices <- t(mesh$vb[1:3, , drop = FALSE])
    
    duplicate_vertices <- duplicated(as.data.frame(vertices))
    
    n_duplicate_vertices <- sum(duplicate_vertices)
    
    # ---- 2. Duplicate triangular and quadrilateral faces ----
    
    check_faces <- function(faces, vertices) {
      
      if (is.null(faces) || length(faces) == 0) {
        return(c(index_duplicates = 0, geometric_duplicates = 0))
      }
      
      # Faces stored as columns
      faces <- as.matrix(faces)
      
      # Duplicate faces using the same vertex indices,
      # regardless of vertex order
      index_keys <- apply(faces, 2, function(ids) {
        paste(sort(ids), collapse = "_")
      })
      
      n_index_duplicates <- sum(duplicated(index_keys))
      
      # Also check geometrically identical faces that may
      # use different vertex indices
      geometric_keys <- apply(faces, 2, function(ids) {
        
        xyz <- vertices[ids, , drop = FALSE]
        
        xyz <- xyz[
          do.call(order, as.data.frame(xyz)),
          ,
          drop = FALSE
        ]
        
        paste(
          sprintf("%.17g", as.vector(t(xyz))),
          collapse = "_"
        )
      })
      
      n_geometric_duplicates <- sum(duplicated(geometric_keys))
      
      c(
        index_duplicates = n_index_duplicates,
        geometric_duplicates = n_geometric_duplicates
      )
    }
    
    # Triangular faces
    tri <- check_faces(mesh$it, vertices)
    
    # Quadrilateral faces, if present
    quad <- check_faces(mesh$ib, vertices)
    
    data.frame(
      file = basename(file),
      path = file,
      duplicate_vertices = n_duplicate_vertices,
      duplicate_tri_faces = unname(tri["index_duplicates"]),
      duplicate_tri_faces_geometric = unname(tri["geometric_duplicates"]),
      duplicate_quad_faces = unname(quad["index_duplicates"]),
      duplicate_quad_faces_geometric = unname(quad["geometric_duplicates"]),
      status = "OK"
    )
    
  }, error = function(e) {
    
    data.frame(
      file = basename(file),
      path = file,
      duplicate_vertices = NA,
      duplicate_tri_faces = NA,
      duplicate_tri_faces_geometric = NA,
      duplicate_quad_faces = NA,
      duplicate_quad_faces_geometric = NA,
      status = paste("ERROR:", conditionMessage(e))
    )
  })
}

# Run the check on every PLY file
results <- do.call(
  rbind,
  lapply(ply_files, check_ply_duplicates)
)

# List only files containing duplicates or errors
problem_files <- results[
  results$status != "OK" |
    results$duplicate_vertices > 0 |
    results$duplicate_tri_faces > 0 |
    results$duplicate_tri_faces_geometric > 0 |
    results$duplicate_quad_faces > 0 |
    results$duplicate_quad_faces_geometric > 0,
]

# Display results
print(problem_files, row.names = FALSE)

# Save complete results
write.csv(
  results,
  file.path(ply_folder, "PLY_duplicate_check_all.csv"),
  row.names = FALSE
)

# Save only problematic files
write.csv(
  problem_files,
  file.path(ply_folder, "PLY_duplicate_check_problems.csv"),
  row.names = FALSE
)
