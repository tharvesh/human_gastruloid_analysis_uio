# Load required libraries
library(Seurat)
library(SeuratObject)
library(ggplot2)
library(data.table)
library(UCell)
library(scCustomize)

# Create output directory for plots
output_dir <- "501_manual_annotation"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Set plot parameters for publication quality
plot_width <- 6  # inches
plot_height <- 6  # inches
plot_dpi <- 300
plot_colors <- c("grey", "darkgreen")

# Function to save any plot as PNG with consistent formatting
save_plot <- function(plot, filename, title = NULL, day_subfolder = NULL, keep_legend = FALSE) {
  if (inherits(plot, "ggplot")) {
    plot <- plot +
      theme_minimal() +
      theme(
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = ifelse(keep_legend, "right", "none")
      )
  }
  
  # Use day-specific subfolder if provided
  if (!is.null(day_subfolder)) {
    full_path <- file.path(output_dir, day_subfolder, filename)
  } else {
    full_path <- file.path(output_dir, filename)
  }
  
  tryCatch({
    ggsave(full_path, plot, width = plot_width, height = plot_height, dpi = plot_dpi)
  }, error = function(e) {
    png(full_path, width = plot_width * plot_dpi, height = plot_height * plot_dpi, res = plot_dpi)
    print(plot)
    dev.off()
  })
  
  cat("Saved:", full_path, "\n")
}

# Create binary FeaturePlots (expressed vs not expressed)
create_binary_featureplots <- function(seurat_obj, gene_list, prefix, reduction = "umap",
                                       assay = "RNA", colors = c("grey", "darkred"),
                                       point_size = 0.8, filename_suffix = "", day_subfolder = NULL) {
  DefaultAssay(seurat_obj) <- assay
  
  if (!reduction %in% Reductions(seurat_obj)) {
    stop("Reduction '", reduction, "' not found in the Seurat object.")
  }
  
  umap_df <- as.data.frame(Embeddings(seurat_obj, reduction = reduction))
  umap_df$dim_1 <- umap_df[[1]]
  umap_df$dim_2 <- umap_df[[2]]
  
  for (gene in gene_list) {
    if (gene %in% rownames(seurat_obj)) {
      expr_values <- GetAssayData(seurat_obj, layer = "data")[gene, ]
      expr_flag <- expr_values > 0
      
      plot_df <- umap_df
      plot_df$expr_flag <- ifelse(expr_flag, "expressed", "not_expressed")
      
      plot <- ggplot(plot_df, aes(x = dim_1, y = dim_2, color = expr_flag)) +
        geom_point(size = point_size, alpha = 0.8) +
        scale_color_manual(values = c("not_expressed" = colors[1],
                                      "expressed" = colors[2]),
                           name = "Expression") +
        labs(x = "UMAP 1", y = "UMAP 2") +
        theme(legend.position = "none")
      
      filename <- paste0(prefix, "_binary_", gene, filename_suffix, ".png")
      save_plot(plot, filename, NULL, day_subfolder)
    } else {
      cat("Warning: Gene", gene, "not found in the dataset\n")
    }
  }
}

# Define marker gene lists
endothelial_markers <- c("CD34", "ECSCR", "TAL1", "FLT4", "CDH5", "HHEX", "ESAM",
                         "MEF2C", "PECAM1", "CD93", "TEK", "KDR", "SOX7", "SOX18", 
                         "ICAM1", "FLT1", "RHOJ", "CLEC4M", "ERG", "CALCRL", 
                         "PCAT19", "TM4SF1", "GIMAP4", "ADGRL4", "ADGRF5", "CD34",
                         "PLVAP", "LYVE1", "SOST", "CLDN5")

gut_endoderm <- c("CLDN6", "EPCAM", "NPNT", "APELA", "VEGFA", "WFDC2", "LRAT", "CDH1", "APOA2",
                  "ESRP1", "MAL2", "MCOLN3", "SPINT1", "SPINT2", "CYB5A", "SOX2", "SOX4",
                  "SOX17", "CDH1", "CDH3", "FRAS1", "F11R", "BCAM", "CD9", "CDH3", "PLBD1",
                  "IGFBP6", "FOXA1", "FOXA3", "CLDN3", "CLDN4", "CLDN7", "HNF1B", "IHH", "HOXC6",
                  "LRRN4", "CDX2", "LYPD6B", "KRT8", "UGT8", "FN1", "TNNC1", "MSX2", "GPX2", "KLF5",
                  "HOXA9", "PODXL")

lpm_like_early_pharyngeal <- c("LUM", "PRRX1", "HTRA1", "LIX1", "SERTM2", "DCN", "HAND1", "PLSCR5", "IGF2",
                               "FOXF1", "CXCL12", "DLK1", "COL3A1", "COL1A1", "BMP4", "BMP5", "BMPER",
                               "RGS4", "DNAH2", "MSX1", "MYL7", "TNNI1", "TNNT2", "GATA6", "SNAI2", "FN1",
                               "PITX2", "WNT5A", "VIM", "HOXB2", "HOXB5", "HOXB6", "EVX1", "IRX3", "NXPH2",
                               "CDH11", "NID2", "IRX5", "COL6A2", "COL6A3", "TCF24", "DOK4")

intermediate_mesoderm <- c("OSR1", "PAX2", "PAX8", "LHX1", "ADGRL4", "PCDH15", "GATA3", "CBLN1", "ITGA8",
                           "IGF2", "TMCC3", "JAG1", "IRX3", "HS3ST3B1", "BST2", "G0S2", "WT1", "RDH10",
                           "CDH6", "BST2")

somite <- c("PAX3", "MEOX1", "MEOX2", "TCF15", "SIX1", "EBF3", "EYA1", "NBL1", "PDGFRB",
            "TBX18", "BOC", "FMOD", "FLRT2", "FOXC2", "FOXD1", "DDIT4L", "PCOLCE",
            "RDH10", "AFF1", "PKDCC", "IGFBP5", "LRIG3", "COLEC12", "ALCAM", "COL1A2",
            "NNAT", "FST", "SFRP1")

paraxial_mersoderm <- c("RIPPLY1", "IL18", "ADAM12", "SSTR2", "TMEM132B", "PCDH8", "TRPC6",
                        "NOTCH1", "SIX1", "PCDH19", "PRL", "FOXC1", "FOXC2", "ALDH1A2", "DLL1", "DLL3",
                        "WNT5A", "MESP2", "NTS")

psm <- c("TBX6", "MSGN1", "TBXT", "FGF8", "HES7", "DLL1", "DLL3", "ENPP2", "APLNR",
         "EOGT", "PLXNA2", "WNT5A", "FGF17", "CDX1", "HOXA9", "HOXA10", "HOXC6", "SP5",
         "AXIN2", "WNT8A", "ARL4D", "ADA2", "CITED1", "SKAP1", "SPRY4", "ACTN3",
         "SMC6", "PCDH8", "CDX4")

# Create markers list for UCell scoring
markers_list <- list()
markers_list$endothelial <- endothelial_markers
markers_list$gut_endoderm <- gut_endoderm
markers_list$intermediate_mesoderm <- intermediate_mesoderm
markers_list$lpm_like_early_pharyngeal <- lpm_like_early_pharyngeal
markers_list$paraxial_mersoderm <- paraxial_mersoderm
markers_list$psm <- psm
markers_list$somite <- somite

# Process each day
days <- c("day2", "day3", "day4", "day5")

for (day in days) {
  cat("\n=== Processing", day, "===\n")
  
  # Create day-specific subfolder
  day_subfolder <- day
  day_output_path <- file.path(output_dir, day_subfolder)
  if (!dir.exists(day_output_path)) {
    dir.create(day_output_path, recursive = TRUE)
  }
  
  # Load the integrated object for this day
  rds_file <- paste0("201_integrate_samples_by_day/201_seurat_integrated_", day, "_pipeline_complete.RDS")
  
  if (!file.exists(rds_file)) {
    cat("Warning: RDS file not found:", rds_file, "- skipping", day, "\n")
    next
  }
  
  cat("Loading:", rds_file, "\n")
  integ_obj <- readRDS(rds_file)
  
  # Ensure the RNA assay is available and join layers if needed
  DefaultAssay(integ_obj) <- "RNA"
  
  # Create binary feature plots for each marker set
  cat("Creating binary feature plots for", day, "\n")
  create_binary_featureplots(integ_obj, endothelial_markers, "Endothelial", day_subfolder = day_subfolder)
  create_binary_featureplots(integ_obj, gut_endoderm, "Gut", day_subfolder = day_subfolder)
  create_binary_featureplots(integ_obj, lpm_like_early_pharyngeal, "Early_pharyngeal", day_subfolder = day_subfolder)
  create_binary_featureplots(integ_obj, intermediate_mesoderm, "Intermediate_Mesoderm", day_subfolder = day_subfolder)
  create_binary_featureplots(integ_obj, somite, "Somite", day_subfolder = day_subfolder)
  
  # Create FeaturePlots for each marker gene
  cat("Creating FeaturePlots for marker genes for", day, "\n")
  
  # Function to create and save FeaturePlots for a gene list
  create_featureplots <- function(seurat_obj, gene_list, prefix, day_subfolder = NULL) {
    DefaultAssay(seurat_obj) <- "RNA"
    
    for (gene in gene_list) {
      if (gene %in% rownames(seurat_obj)) {
        featureplot <- FeaturePlot(seurat_obj, features = gene)
        filename <- paste0(prefix, "_FeaturePlot_", gene, ".png")
        save_plot(featureplot, filename, NULL, day_subfolder, keep_legend = TRUE)
      } else {
        cat("Warning: Gene", gene, "not found in the dataset\n")
      }
    }
  }
  
  create_featureplots(integ_obj, endothelial_markers, "Endothelial", day_subfolder = day_subfolder)
  create_featureplots(integ_obj, gut_endoderm, "Gut", day_subfolder = day_subfolder)
  create_featureplots(integ_obj, lpm_like_early_pharyngeal, "Early_pharyngeal", day_subfolder = day_subfolder)
  create_featureplots(integ_obj, intermediate_mesoderm, "Intermediate_Mesoderm", day_subfolder = day_subfolder)
  create_featureplots(integ_obj, somite, "Somite", day_subfolder = day_subfolder)
  
  # Create and save DotPlots
  cat("Creating DotPlots for", day, "\n")
  
  dotplot_somite <- DotPlot(integ_obj, features = somite, cols = c("grey", "darkred")) + coord_flip()
  save_plot(dotplot_somite, paste0("DotPlot_somite_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  dotplot_pharyngeal <- DotPlot(integ_obj, features = lpm_like_early_pharyngeal, cols = c("grey", "darkred")) + coord_flip()
  save_plot(dotplot_pharyngeal, paste0("DotPlot_early_pharyngeal_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  dotplot_gut <- DotPlot(integ_obj, features = unique(gut_endoderm), cols = c("grey", "darkred")) + coord_flip()
  save_plot(dotplot_gut, paste0("DotPlot_gut_endoderm_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  dotplot_endothelial <- DotPlot(integ_obj, features = unique(endothelial_markers), cols = c("grey", "darkred")) + coord_flip()
  save_plot(dotplot_endothelial, paste0("DotPlot_endothelial_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  dotplot_paraxial <- DotPlot(integ_obj, features = unique(paraxial_mersoderm), cols = c("grey", "darkred")) + coord_flip()
  save_plot(dotplot_paraxial, paste0("DotPlot_paraxial_mesoderm_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  dotplot_psm <- DotPlot(integ_obj, features = unique(psm), cols = c("grey", "darkred")) + coord_flip()
  save_plot(dotplot_psm, paste0("DotPlot_psm_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  # Calculate UCell module scores
  cat("Calculating UCell module scores for", day, "\n")
  integ_obj <- AddModuleScore_UCell(integ_obj, features = markers_list)
  integ_obj_meta <- integ_obj@meta.data
  
  # Create and save VlnPlots for UCell scores
  cat("Creating VlnPlots for UCell scores for", day, "\n")
  
  vlnplot_endothelial <- VlnPlot(integ_obj, features = "endothelial_UCell")
  save_plot(vlnplot_endothelial, paste0("VlnPlot_endothelial_UCell_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  vlnplot_gut <- VlnPlot(integ_obj, features = "gut_endoderm_UCell")
  save_plot(vlnplot_gut, paste0("VlnPlot_gut_endoderm_UCell_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  vlnplot_intermediate <- VlnPlot(integ_obj, features = "intermediate_mesoderm_UCell")
  save_plot(vlnplot_intermediate, paste0("VlnPlot_intermediate_mesoderm_UCell_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  vlnplot_psm <- VlnPlot(integ_obj, features = "psm_UCell")
  save_plot(vlnplot_psm, paste0("VlnPlot_psm_UCell_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  vlnplot_pharyngeal <- VlnPlot(integ_obj, features = "lpm_like_early_pharyngeal_UCell")
  save_plot(vlnplot_pharyngeal, paste0("VlnPlot_lpm_like_early_pharyngeal_UCell_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  vlnplot_somite <- VlnPlot(integ_obj, features = "somite_UCell")
  save_plot(vlnplot_somite, paste0("VlnPlot_somite_UCell_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  vlnplot_paraxial <- VlnPlot(integ_obj, features = "paraxial_mersoderm_UCell")
  save_plot(vlnplot_paraxial, paste0("VlnPlot_paraxial_mersoderm_UCell_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  
  # Create and save FeaturePlots for UCell scores
  cat("Creating FeaturePlots for UCell scores for", day, "\n")
  
  featureplot_pharyngeal <- FeaturePlot(integ_obj, features = "lpm_like_early_pharyngeal_UCell")
  save_plot(featureplot_pharyngeal, paste0("FeaturePlot_lpm_like_early_pharyngeal_UCell_", day, ".png"), NULL, day_subfolder)
  
  featureplot_endothelial <- FeaturePlot(integ_obj, features = "endothelial_UCell")
  save_plot(featureplot_endothelial, paste0("FeaturePlot_endothelial_UCell_", day, ".png"), NULL, day_subfolder)
  
  featureplot_gut <- FeaturePlot(integ_obj, features = "gut_endoderm_UCell")
  save_plot(featureplot_gut, paste0("FeaturePlot_gut_endoderm_UCell_", day, ".png"), NULL, day_subfolder)
  
  featureplot_intermediate <- FeaturePlot(integ_obj, features = "intermediate_mesoderm_UCell")
  save_plot(featureplot_intermediate, paste0("FeaturePlot_intermediate_mesoderm_UCell_", day, ".png"), NULL, day_subfolder)
  
  featureplot_somite <- FeaturePlot(integ_obj, features = "somite_UCell")
  save_plot(featureplot_somite, paste0("FeaturePlot_somite_UCell_", day, ".png"), NULL, day_subfolder)
  
  featureplot_paraxial <- FeaturePlot(integ_obj, features = "paraxial_mersoderm_UCell")
  save_plot(featureplot_paraxial, paste0("FeaturePlot_paraxial_mersoderm_UCell_", day, ".png"), NULL, day_subfolder)
  
  featureplot_psm <- FeaturePlot(integ_obj, features = "psm_UCell")
  save_plot(featureplot_psm, paste0("FeaturePlot_psm_UCell_", day, ".png"), NULL, day_subfolder)
  
  # Identify cell types based on maximum UCell scores
  cat("Identifying cell types based on UCell scores for", day, "\n")
  cols_to_check <- c("psm_UCell", "paraxial_mersoderm_UCell", "somite_UCell",
                     "intermediate_mesoderm_UCell", "gut_endoderm_UCell", "endothelial_UCell",
                     "lpm_like_early_pharyngeal_UCell")
  
  # Check that all UCell columns exist
  available_cols <- cols_to_check[cols_to_check %in% colnames(integ_obj_meta)]
  if (length(available_cols) == 0) {
    cat("Warning: No UCell columns found in metadata for", day, "\n")
  } else if (length(available_cols) < length(cols_to_check)) {
    cat("Warning: Some UCell columns missing for", day, "- using available columns\n")
    cols_to_check <- available_cols
  }
  
  if (length(cols_to_check) > 0) {
    integ_obj_meta$cell_ident_ucell <- cols_to_check[max.col(integ_obj_meta[cols_to_check], ties.method = "first")]
    # Create a new column in the metadata with the max UCell score
    integ_obj_meta$max_ucell_score <- apply(integ_obj_meta[cols_to_check], 1, max)
    # Create a new column in the metadata called "cell_ident_ucell_confidence_0.2"
    # that is use the max_ucell_score and if it is greater than 0.1, then the cell_ident_ucell_confidence_0.2 is the
    # cell_ident_ucell, otherwise it is "Unknown"
    integ_obj_meta$cell_ident_ucell_confidence_0.1 <- ifelse(integ_obj_meta$max_ucell_score > 0.1, integ_obj_meta$cell_ident_ucell, "Unknown")
    integ_obj <- AddMetaData(integ_obj, metadata = integ_obj_meta)
    
    # Create binary UMAP highlighting Unknown cells
    cat("Creating binary UMAP for Unknown cells for", day, "\n")
    umap_df <- as.data.frame(Embeddings(integ_obj, reduction = "umap"))
    umap_df$dim_1 <- umap_df[[1]]
    umap_df$dim_2 <- umap_df[[2]]
    umap_df$is_unknown <- ifelse(integ_obj_meta$cell_ident_ucell_confidence_0.1 == "Unknown", "Unknown", "Other")
    
    umap_unknown_binary <- ggplot(umap_df, aes(x = dim_1, y = dim_2, color = is_unknown)) +
      geom_point(size = 0.8, alpha = 0.8) +
      scale_color_manual(values = c("Other" = "grey", "Unknown" = "darkred"),
                         name = "Cell Type") +
      labs(x = "UMAP 1", y = "UMAP 2", title = "Unknown Cells (darkred) vs Others (grey)") +
      theme_minimal() +
      theme(
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none"
      )
    
    save_plot(umap_unknown_binary, paste0("UMAP_binary_Unknown_", day, ".png"), NULL, day_subfolder)

    # Create and save RidgePlot (60cm x 30cm)
    cat("Creating RidgePlot for", day, "\n")
    ridgeplot <- RidgePlot(integ_obj, features = cols_to_check, group.by = "cell_ident_ucell")
    
    ridgeplot_confidence_0.1 <- RidgePlot(integ_obj, features = cols_to_check, group.by = "cell_ident_ucell_confidence_0.1")
    
    # Save RidgePlot with 60cm x 30cm dimensions (60cm width, 30cm height)
    ridgeplot_width_cm <- 60
    ridgeplot_height_cm <- 30
    ridgeplot_width_inches <- ridgeplot_width_cm / 2.54
    ridgeplot_height_inches <- ridgeplot_height_cm / 2.54
    
    ridgeplot_path <- file.path(output_dir, day_subfolder, paste0("RidgePlot_UCell_scores_", day, ".png"))
    ridgeplot_confidence_0.1_path <- file.path(output_dir, day_subfolder, paste0("RidgePlot_UCell_scores_confidence_0.1_", day, ".png"))
    tryCatch({
      ggsave(ridgeplot_path, ridgeplot, width = ridgeplot_width_inches, height = ridgeplot_height_inches, dpi = plot_dpi)
      ggsave(ridgeplot_confidence_0.1_path, ridgeplot_confidence_0.1, width = ridgeplot_width_inches, height = ridgeplot_height_inches, dpi = plot_dpi)
    }, error = function(e) {
      png(ridgeplot_path, width = ridgeplot_width_inches * plot_dpi, height = ridgeplot_height_inches * plot_dpi, res = plot_dpi)
      png(ridgeplot_confidence_0.1_path, width = ridgeplot_width_inches * plot_dpi, height = ridgeplot_height_inches * plot_dpi, res = plot_dpi)
      print(ridgeplot)
      print(ridgeplot_confidence_0.1)
      dev.off()
    })
    cat("Saved:", ridgeplot_path, "\n")
  }
  # Plot UMAP by cell_ident_ucell_confidence_0.1
  umap_confidence_0.1 <- DimPlot(integ_obj, reduction = "umap", group.by = "cell_ident_ucell_confidence_0.1")
  save_plot(umap_confidence_0.1, paste0("UMAP_cell_ident_ucell_confidence_0.1_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  # Plot UMAP by cell_ident_ucell
  umap_cell_ident_ucell <- DimPlot(integ_obj, reduction = "umap", group.by = "cell_ident_ucell")
  save_plot(umap_cell_ident_ucell, paste0("UMAP_cell_ident_ucell_", day, ".png"), NULL, day_subfolder, keep_legend = TRUE)
  # Save integ_obj_meta to a csv file
  write.csv(integ_obj_meta, paste0("integ_obj_meta_", day, ".csv"), row.names = TRUE)

  cat("Completed processing for", day, "\n")
  
  # Clear memory
  rm(integ_obj, integ_obj_meta)
  gc()
}

cat("\n=== All days processed successfully ===\n")
