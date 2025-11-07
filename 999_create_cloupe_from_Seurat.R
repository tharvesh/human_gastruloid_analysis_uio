library(loupeR)
library(Seurat)

# Pass seurat object as commandline argument
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop("Usage: Rscript 999_create_cloupe_from_Seurat.R <seurat_object_path>")
}

seurat_object_path <- args[1]

# Check if file exists
if (!file.exists(seurat_object_path)) {
  stop("Seurat object file not found: ", seurat_object_path)
}

cat("Loading Seurat object from:", seurat_object_path, "\n")

# Load the Seurat object
seurat_obj <- readRDS(seurat_object_path)

# Print object information for debugging
cat("Seurat object loaded successfully.\n")
cat("Object dimensions:", dim(seurat_obj), "\n")
cat("Available assays:", names(seurat_obj@assays), "\n")
cat("Default assay:", DefaultAssay(seurat_obj), "\n")

# Set default assay to RNA if not already set
if (DefaultAssay(seurat_obj) != "RNA") {
  cat("Setting default assay to RNA...\n")
  DefaultAssay(seurat_obj) <- "RNA"
}

# Check if object has layers (Seurat v5) - handled later in the code

cat("Creating Loupe file...\n")

# Create Loupe file from Seurat object with error handling
tryCatch({
  # Extract assay and counts
  assay <- seurat_obj[["RNA"]]
  
  # Check if counts_matrix_from_assay function exists
  if (!exists("counts_matrix_from_assay")) {
    cat("Using alternative method to extract counts...\n")
    counts <- LayerData(assay, layer = "counts")
  } else {
    counts <- counts_matrix_from_assay(assay)
  }
  
  cat("Counts matrix dimensions:", dim(counts), "\n")
  cat("Counts matrix class:", class(counts), "\n")
  
  # Check if select_clusters and select_projections functions exist
  if (!exists("select_clusters")) {
    cat("Using alternative method to extract clusters...\n")
    clusters <- list()
    if ("seurat_clusters" %in% colnames(seurat_obj@meta.data)) {
      clusters$seurat_clusters <- seurat_obj$seurat_clusters
    }
    if ("orig.ident" %in% colnames(seurat_obj@meta.data)) {
      clusters$orig.ident <- seurat_obj$orig.ident
    }
  } else {
    clusters <- select_clusters(seurat_obj)
  }
  
  if (!exists("select_projections")) {
    cat("Using alternative method to extract projections...\n")
    projections <- list()
    if ("umap" %in% names(seurat_obj@reductions)) {
      projections$UMAP <- Embeddings(seurat_obj, reduction = "umap")
    }
    if ("tsne" %in% names(seurat_obj@reductions)) {
      projections$tSNE <- Embeddings(seurat_obj, reduction = "tsne")
    }
  } else {
    projections <- select_projections(seurat_obj)
  }
  
  cat("Number of cluster types:", length(clusters), "\n")
  cat("Number of projection types:", length(projections), "\n")
  
  # Create Loupe file
  create_loupe(
    counts,
    clusters = clusters,
    projections = projections
  )
  
  cat("Loupe file created successfully.\n")
  
}, error = function(e) {
  cat("Error creating Loupe file:", e$message, "\n")
  
  # Try alternative approach with minimal parameters
  cat("Trying alternative approach...\n")
  tryCatch({
    assay <- seurat_obj[["RNA"]]
    counts <- LayerData(assay, layer = "counts")
    
    # Create minimal clusters and projections
    clusters <- list()
    if ("seurat_clusters" %in% colnames(seurat_obj@meta.data)) {
      clusters$seurat_clusters <- seurat_obj$seurat_clusters
    }
    
    projections <- list()
    if ("umap" %in% names(seurat_obj@reductions)) {
      projections$UMAP <- Embeddings(seurat_obj, reduction = "umap")
    }
    
    # Try with minimal parameters
    create_loupe(counts, clusters = clusters, projections = projections)
    cat("Alternative approach successful.\n")
    
  }, error = function(e2) {
    cat("Alternative approach also failed:", e2$message, "\n")
    cat("Please check your Seurat object structure and loupeR package version.\n")
    stop(e2)
  })
})

# Get the basename of the input file and create the output filename
input_basename <- tools::file_path_sans_ext(basename(seurat_object_path))
output_filename <- paste0(input_basename, ".cloupe")

# Rename the converted.cloupe file to the desired name
if (file.exists("converted.cloupe")) {
  file.rename("converted.cloupe", output_filename)
  cat("Renamed converted.cloupe to:", output_filename, "\n")
} else {
  cat("Warning: converted.cloupe file not found\n")
}

cat("Script completed.\n")