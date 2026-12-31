# TOOL spatial-transcriptomics-seurat-clustering-v5-HD.R: "Seurat v5 -Cluster bins" (This tool clusters Visium HD data using graph-based approach and visualizes clusters on UMAP plot. For 8 µm assays, a sketch-based workflow is used: a representative subset of bins is clustered in memory, and the results are then projected back to all bins. This improves performance, especially for identifying rare and spatially restricted groups.)
# INPUT seurat_object.Robj: "Seurat object" TYPE GENERIC
# OUTPUT OPTIONAL seurat_obj_clustering.Robj
# OUTPUT OPTIONAL clustering_plots.pdf
# PARAMETER OPTIONAL dims.reduction: "Number of principal components to use" TYPE INTEGER DEFAULT 30 (You can define this based on the PCA elbow plots.)
# PARAMETER OPTIONAL res: "Resolution for granularity for clustering" TYPE DECIMAL DEFAULT 0.8 (Resolution parameter that sets the granularity of the clustering. Higher values lead to bigger number of clusters.)
# PARAMETER OPTIONAL sketch.ncells: "Number of bins to use in sketch" TYPE INTEGER DEFAULT 50000 (Number of bins to include in the sketch for the 8 µm assay.)
# RUNTIME R-4.5.1-visium-hd
# SLOTS 4
# TOOLS_BIN ""

# 2026-02 ML
# 2026-06 ML added sketch-based clustering option for 8um assay
# 2026-08 JV Highlight all the clusters in plots

# Load seurat object (called seurat_obj)

load("seurat_object.Robj")
library(Seurat)
library(dplyr)
library(Matrix)
library(gplots)
library(ggplot2)
library(patchwork)
library(Biobase)
library("ragg")
library("magick")
library(future)

# An error occurring with bigger data, this will fix it
options(future.globals.maxSize = 4 * 1024^3) # 4 GiB


source(file.path(chipster.common.lib.path, "tool-utils.R"))
#print(package.version("Seurat"))
#documentVersion("Seurat", package.version("Seurat"))

#assay_names <- Assays(seurat_obj) # e.g. "Spatial.008um" "Spatial.016um"

# Only actual Spatial assays (no sketch if someone wants to recluster)

assay_names <- grep("^Spatial\\.", Assays(seurat_obj), value = TRUE)

# pdf(file = "clustering_plots.pdf", width = 9, height = 12)

# for (i in 1:length(assay_names)) {
#     DefaultAssay(seurat_obj) <- assay_names[i]
#     assay_bin   <- assay_names[i]
#     just.bin    <- sub("Spatial\\.", "", assay_names[i])
#     pca_bin     <- paste("pca.", just.bin, sep = "")
#     cluster_bin <- paste("seurat_cluster.", just.bin, sep = "")
#     umap_bin    <- paste("umap.", just.bin, sep = "")

#     # Decide whether to use sketch-based clustering for this assay.
#     # Sketching is only applied to the 8um assay when the user has enabled it.
#     do.sketch <- (use.sketch == "yes") && grepl("008um", assay_bin)

#     if (do.sketch) {
#         # ---- Sketch-based clustering (8um assay only) ----------------------
#         # Follows the Seurat v5 Visium HD vignette exactly.
#         # The full dataset stays in memory throughout (no BPCells package needed).
#         # Reduction and metadata names match the vignette so that downstream
#         # tools can rely on them: cluster labels in "seurat_cluster.projected",
#         # full-dataset UMAP in "full.umap.sketch", full PCA in "full.pca.sketch".

#         # Step 1: build the sketch (leverage-score subsampling).
#         # DefaultAssay must be the full 8um assay here.
#         # ScaleData is required before SketchData: LeverageScore aborts with
#         # "too slow" error if the scaled matrix is absent.
#         DefaultAssay(seurat_obj) <- assay_bin
#         seurat_obj <- FindVariableFeatures(seurat_obj, verbose = FALSE)
#         seurat_obj <- ScaleData(seurat_obj, verbose = FALSE)
#         seurat_obj <- SketchData(
#             object         = seurat_obj,
#             ncells         = sketch.ncells,
#             method         = "LeverageScore",
#             sketched.assay = "sketch",
#             features = VariableFeatures(seurat_obj)
#         )

#         # Step 2: cluster the sketch assay
#         DefaultAssay(seurat_obj) <- "sketch"
#         seurat_obj <- FindVariableFeatures(seurat_obj, verbose = FALSE)
#         seurat_obj <- ScaleData(seurat_obj, verbose = FALSE)
#         seurat_obj <- RunPCA(seurat_obj, assay = "sketch", reduction.name = "pca.sketch", verbose = FALSE)
#         seurat_obj <- FindNeighbors(seurat_obj, assay = "sketch", reduction = "pca.sketch", dims = 1:dims.reduction, verbose = FALSE)
#         seurat_obj <- FindClusters(seurat_obj, resolution = res, cluster.name = "seurat_cluster.sketched", verbose = FALSE)
#         # return.model = TRUE is required so ProjectData can extend the UMAP to all bins
#         seurat_obj <- RunUMAP(seurat_obj, reduction = "pca.sketch", reduction.name = "umap.sketch", return.model = TRUE, dims = 1:dims.reduction, verbose = FALSE)

#         # Step 3: project cluster labels and UMAP back to all 8um bins.
#         # After this call:
#         #   cluster labels  -> seurat_obj$seurat_cluster.projected  (all bins)
#         #   full PCA        -> seurat_obj[["full.pca.sketch"]]
#         #   full UMAP       -> seurat_obj[["full.umap.sketch"]]
#         seurat_obj <- ProjectData(
#             object             = seurat_obj,
#             assay              = assay_bin,
#             full.reduction     = "full.pca.sketch",
#             sketched.assay     = "sketch",
#             sketched.reduction = "pca.sketch",
#             umap.model         = "umap.sketch",
#             dims               = 1:dims.reduction,
#             refdata            = list(seurat_cluster.projected = "seurat_cluster.sketched")
#         )
#         # Copy projected labels into the standard per-assay cluster column so
#         # the rest of the loop (SpatialDimPlot) works the same as the non-sketch path.
#         seurat_obj[[cluster_bin]] <- seurat_obj[["seurat_cluster.projected"]]

#         # Switch to the full assay for plotting
#         DefaultAssay(seurat_obj) <- assay_bin

#         # Visualisation: UMAP of all bins (projected) + spatial map
#         dim.plot <- DimPlot(seurat_obj, reduction = "full.umap.sketch", group.by = cluster_bin,
#                             label = TRUE, repel = TRUE, alpha = 0.1) +
#             NoLegend() +
#             ggtitle(paste0(just.bin, " (sketch-based, n=", sketch.ncells, ")"))

#     } else {
#         print("Finding neighbors")
#         # ---- Standard clustering -------------------------------------------
#         seurat_obj <- FindNeighbors(seurat_obj, reduction = pca_bin, dims = 1:dims.reduction, verbose = FALSE)
#                 print("Finding clusters")

#         seurat_obj <- FindClusters(seurat_obj, resolution = res, cluster.name = cluster_bin, verbose = FALSE)
#                 print("Finding UMAP")

#         seurat_obj <- RunUMAP(seurat_obj, reduction = pca_bin, reduction.name = umap_bin, dims = 1:dims.reduction, verbose = FALSE)

#         dim.plot <- DimPlot(seurat_obj, reduction = umap_bin, group.by = cluster_bin,
#                             label = TRUE, repel = TRUE) +
#             NoLegend() +
#             ggtitle(just.bin)
#     }

#     cluster.plot <- SpatialDimPlot(seurat_obj, group.by = cluster_bin,
#                                    pt.size.factor = 1.2, label = TRUE,
#                                    repel = TRUE, label.size = 4) +
#         theme(legend.position = "right")

#     Idents(seurat_obj) <- "seurat_clusters"

#     # Print all the clusters highlighted one by one

#     cells <- CellsByIdentities(seurat_obj)

#     p <- SpatialDimPlot(seurat_obj, cells.highlight = cells[setdiff(names(cells), "NA")],
#                     cols.highlight = c("#FFFF00","grey50"), facet.highlight = T, combine=T) + NoLegend()

#     print(dim.plot)
#     print(cluster.plot)
#     print(p)

# } # end loop over assays

# dev.off()

# Png to Pdf

## PARAMETER OPTIONAL use.sketch: "Use sketch-based clustering for 8 µm assay" TYPE [yes: yes, no: no] DEFAULT yes (Use sketch-based clustering for the 8 µm assay. A representative subset of bins is selected using leverage scores, clustered in memory, and the cluster labels and UMAP are then projected back to all bins. Recommended for large datasets. The 16 µm assay is always clustered using the standard method.)

output_dir <- paste0(getwd(), "/Clustering_plots")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

plots <- list()

for (i in seq_along(assay_names)) {
    DefaultAssay(seurat_obj) <- assay_names[i]
    assay_bin <- assay_names[i]
    just.bin <- sub("Spatial\\.", "", assay_names[i])
    pca_bin <- paste("pca.", just.bin, sep = "")
    cluster_bin <- paste("seurat_cluster.", just.bin, sep = "")
    umap_bin <- paste("umap.", just.bin, sep = "")
    #use.sketch == "yes"

    # Decide whether to use sketch-based clustering for this assay.
    # Sketching is only applied to the 8um assay when the user has enabled it.
    #do.sketch <- (use.sketch == "yes") && grepl("008um", assay_bin)

    # Use sketch clustering for 8um bin assay.

    if (assay_bin == "Spatial.008um") {
        #if (do.sketch) {
        # ---- Sketch-based clustering (8um assay only) ----------------------
        # Follows the Seurat v5 Visium HD vignette exactly.
        # The full dataset stays in memory throughout (no BPCells package needed).
        # Reduction and metadata names match the vignette so that downstream
        # tools can rely on them: cluster labels in "seurat_cluster.projected",
        # full-dataset UMAP in "full.umap.sketch", full PCA in "full.pca.sketch".

        # Step 1: build the sketch (leverage-score subsampling).
        # DefaultAssay must be the full 8um assay here.
        # ScaleData is required before SketchData: LeverageScore aborts with
        # "too slow" error if the scaled matrix is absent.
        DefaultAssay(seurat_obj) <- assay_bin
        seurat_obj <- FindVariableFeatures(seurat_obj, verbose = FALSE)
        seurat_obj <- ScaleData(seurat_obj, verbose = FALSE)
        seurat_obj <- SketchData(
            object = seurat_obj,
            ncells = sketch.ncells,
            method = "LeverageScore",
            sketched.assay = "sketch",
            features = VariableFeatures(seurat_obj)
        )

        # Step 2: cluster the sketch assay
        DefaultAssay(seurat_obj) <- "sketch"
        seurat_obj <- FindVariableFeatures(seurat_obj, verbose = FALSE)
        seurat_obj <- ScaleData(seurat_obj, verbose = FALSE)
        seurat_obj <- RunPCA(seurat_obj, assay = "sketch", reduction.name = "pca.sketch", verbose = FALSE)
        seurat_obj <- FindNeighbors(
            seurat_obj,
            assay = "sketch",
            reduction = "pca.sketch",
            dims = 1:dims.reduction,
            verbose = FALSE
        )
        seurat_obj <- FindClusters(
            seurat_obj,
            resolution = res,
            cluster.name = "seurat_cluster.sketched",
            verbose = FALSE
        )
        # return.model = TRUE is required so ProjectData can extend the UMAP to all bins
        seurat_obj <- RunUMAP(
            seurat_obj,
            reduction = "pca.sketch",
            reduction.name = "umap.sketch",
            return.model = TRUE,
            dims = 1:dims.reduction,
            verbose = FALSE
        )

        # Step 3: project cluster labels and UMAP back to all 8um bins.
        # After this call:
        #   cluster labels  -> seurat_obj$seurat_cluster.projected  (all bins)
        #   full PCA        -> seurat_obj[["full.pca.sketch"]]
        #   full UMAP       -> seurat_obj[["full.umap.sketch"]]
        # If these exist, NULL them
        seurat_obj[["full.pca.sketch"]] <- NULL
        seurat_obj[["full.umap.sketch"]] <- NULL
        seurat_obj <- ProjectData(
            object = seurat_obj,
            assay = assay_bin,
            full.reduction = "full.pca.sketch",
            sketched.assay = "sketch",
            sketched.reduction = "pca.sketch",
            umap.model = "umap.sketch",
            dims = 1:dims.reduction,
            refdata = list(seurat_cluster.projected = "seurat_cluster.sketched")
        )
        # Copy projected labels into the standard per-assay cluster column so
        # the rest of the loop (SpatialDimPlot) works the same as the non-sketch path.
        #seurat_obj[[cluster_bin]] <- seurat_obj$seurat_cluster.projected

        # Makes the cluster numbers go in order.
        seurat_obj[[cluster_bin]] <- factor(as.numeric(seurat_obj$seurat_cluster.projected))
        # Switch to the full assay for plotting
        DefaultAssay(seurat_obj) <- assay_bin

        # Visualisation: UMAP of all bins (projected) + spatial map

        umap_bin <- "full.umap.sketch"

        dim.plot <- DimPlot(
            seurat_obj,
            reduction = umap_bin,
            group.by = cluster_bin,
            label = TRUE,
            repel = TRUE,
            alpha = 0.3
        ) +
            NoLegend() +
            ggtitle(paste0("Spatial.008um", "Projected clustering (full dataset)"))

        sketch_plot <- DimPlot(
            seurat_obj,
            reduction = "umap.sketch",
            group.by = cluster_bin,
            label = TRUE,
            repel = TRUE,
            alpha = 0.3
        ) +
            NoLegend() +
            ggtitle(paste0(just.bin, " (UMAP of sketch cells, n=", sketch.ncells, ")"))

        plots[[paste0(just.bin, "_0_sketch_only")]] <- sketch_plot
    } else {
        print("Finding neighbors")
        # ---- Standard clustering -------------------------------------------
        seurat_obj <- FindNeighbors(seurat_obj, reduction = pca_bin, dims = 1:dims.reduction, verbose = FALSE)
        print("Finding clusters")

        seurat_obj <- FindClusters(seurat_obj, resolution = res, cluster.name = cluster_bin, verbose = FALSE)
        print("Finding UMAP")

        seurat_obj <- RunUMAP(
            seurat_obj,
            reduction = pca_bin,
            reduction.name = umap_bin,
            dims = 1:dims.reduction,
            verbose = FALSE
        )

        dim.plot <- DimPlot(seurat_obj, reduction = umap_bin, group.by = cluster_bin, label = TRUE, repel = TRUE) +
            NoLegend() +
            ggtitle(just.bin)
    }

    cluster.plot <- SpatialDimPlot(
        seurat_obj,
        group.by = cluster_bin,
        pt.size.factor = 1.2,
        label = TRUE,
        repel = TRUE,
        label.size = 4
    ) +
        theme(legend.position = "right")

    Idents(seurat_obj) <- seurat_obj@meta.data[[cluster_bin]]

    # Take the cells of the seurat object
    cells <- CellsByIdentities(seurat_obj)

    highlight.plot <- SpatialDimPlot(
        seurat_obj,
        cells.highlight = cells[setdiff(names(cells), "NA")],
        cols.highlight = c("#FFFF00", "grey50"),
        facet.highlight = T,
        combine = T
    ) +
        NoLegend()

    highlight.plot <- highlight.plot + plot_annotation(title = paste(just.bin, "Each cluster highlighted"))

    # Plotting begins

    plots[[paste0(just.bin, "_p0")]] <- dim.plot
    plots[[paste0(just.bin, "_p1")]] <- cluster.plot
    plots[[paste0(just.bin, "_p2")]] <- highlight.plot
}

# Loop over the plots and save each as a separate PNG
# for (nm in names(plots)) {
#     agg_png(
#         filename = file.path(output_dir, paste0(nm, ".png")),
#         width = 10,
#         height = 10,
#         res = 300,
#         bitsize = 16,
#         units = "in"
#     )
#     print(plots[[nm]])
#     dev.off()
# }

# png_files <- list.files(
#     output_dir,
#     pattern = "\\.png$",
#     full.names = TRUE
# )

# # Sort them so the PDF follows assay -> plot order
# png_files <- sort(png_files)

# # Read all PNGs
# images <- image_read(png_files)

# image_write(images, format = "pdf", path = "clustering_plots.pdf")

source(file.path(chipster.common.lib.path, "image-save.R"))

save_plots_as_pdf(plots, pdf_file = "clustering_plots.pdf", png_dir = "/Clustering_plots")


# Make this the default since this is the recommended assay for this type of analysis by Seurat

if ("Spatial.008um" %in% assay_names) {
    DefaultAssay(seurat_obj) <- "Spatial.008um"
}


save(seurat_obj, file = "seurat_obj_clustering.Robj")

# EOF
