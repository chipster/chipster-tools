# TOOL spatial-transcriptomics-seurat-subset-regions-HD-v5.R: "Seurat v5 -Subset regions " (Given a Seurat object with clustering information, this tool subsets regions based on selected clusters. Alternatively, you can define the region with a CSV file of coordinates.)
# INPUT seurat_obj_clustering.Robj: "Seurat object" TYPE GENERIC
# INPUT OPTIONAL coords.file.csv: "Coordinates file" TYPE GENERIC
# OUTPUT OPTIONAL spatial_plot_8um_clusters.pdf
# OUTPUT OPTIONAL spatial_plot_8um_coordinates_file.pdf
# OUTPUT OPTIONAL spatial_plot_16um_clusters.pdf
# OUTPUT OPTIONAL spatial_plot_16um_coordinates_file.pdf
# OUTPUT OPTIONAL seurat_obj_subset.Robj
# PARAMETER assay: "Assay to use" TYPE [Spatial.008um: Spatial.008um, Spatial.016um: Spatial.016um] DEFAULT Spatial.008um
# PARAMETER subset_by: "Subset based on" TYPE [clusters: clusters, coords_file: "coordinates file"] DEFAULT clusters (Subset the chosen clusters, or the region defined in the coordinates CSV file. The coordinates file subset includes all clusters inside the region.)
# PARAMETER OPTIONAL banksy: "Type of clusters" TYPE [TRUE: BANKSY, FALSE: Seurat] DEFAULT FALSE (Seurat or BANKSY clusters, used for subsetting and for the cluster labels in the plots.)
# PARAMETER OPTIONAL chosen_clusters: "Subset of clusters" TYPE STRING DEFAULT "0,1,2,3,4,5" (Clusters to subset when subsetting based on clusters. If you list multiple clusters, use comma \(,\) as separator, for example "1,2,3,4".)
# PARAMETER OPTIONAL label.size: "Label size of the plots" TYPE INTEGER DEFAULT 3
# RUNTIME R-4.5.1-visium-hd
# SLOTS 6
# TOOLS_BIN ""

# 2026-07-17 JV

library(Seurat)
library(SeuratObject)
library(ggplot2)
library("sf")

# If user selects banksy clussters, then banksy var becomes TRUE.
banksy <- as.logical(banksy)
coords.file <- subset_by == "coords_file"

if (coords.file && !file.exists("coords.file.csv")) {
    stop(
        "CHIPSTER-NOTE: You chose to subset based on a coordinates file, but no coordinates file was given. Please select the CSV file as an input, too."
    )
}

chosen_clusters <- as.character(chosen_clusters) # A parameter
chosen_clusters <- trimws(unlist(strsplit(chosen_clusters, ",")))
chosen_clusters <- strtoi(chosen_clusters, base = 0L)

load("seurat_obj_clustering.Robj")

# Check that the chosen assay is in the input
if (!(assay %in% Assays(seurat_obj))) {
    stop(paste0(
        "CHIPSTER-NOTE: Your data has no ",
        assay,
        " bins. It has: ",
        paste(grep("^Spatial\\.", Assays(seurat_obj), value = TRUE), collapse = ", "),
        ". Choose that in the Assay parameter."
    ))
}
if (banksy && !("banksy_cluster" %in% colnames(seurat_obj@meta.data))) {
    stop("CHIPSTER-NOTE: Your data has no BANKSY clusters. Run the BANKSY tool first, or choose Seurat clusters.")
}


# Make graphs empty because it is causing issues
# seurat_obj <- UpdateSeuratObject(seurat_obj)

# Graphs causing issues, remove them by replacing with empty list
seurat_obj@graphs <- list()


## Here 8um
if (assay == "Spatial.008um") {
    # Recompute graphs if needed
    #subset_obj <- RunPCA(seurat_obj, dims = 1:10)
    #subset_obj <- FindNeighbors(subset_obj, dims = 1:10)
    #subset_obj <- FindClusters(subset_obj)

    DefaultAssay(seurat_obj) <- "Spatial.008um"

    # Set some clusters as Idents
    if (banksy) {
        seurat_obj <- SetIdent(seurat_obj, value = seurat_obj$banksy_cluster)
    } else {
        seurat_obj <- SetIdent(seurat_obj, value = seurat_obj$seurat_cluster.projected)
    }

    if (!coords.file) {
        # Subset
        subset_obj <- subset(seurat_obj, idents = chosen_clusters)

        # The simplest way to do this
        pdf(file = "spatial_plot_8um_clusters.pdf")
        p <- SpatialDimPlot(subset_obj, label = T, crop = T, label.size = label.size) +
            NoLegend() #+
        #SpatialDimPlot(subset_obj, label = T, crop = F, label.size = 3)

        print(p)
        dev.off()
    } else {
        img_name <- Images(seurat_obj, assay = assay)[1]

        coordinates <- as.data.frame(read.csv("coords.file.csv"))

        head(coordinates)

        segment <- CreateSegmentation(coordinates)

        # Overlay function wants an "sf" package
        # Note that we use seurat_obj here since we want all clusters included with this file
        seurat_obj[[img_name]] <- Overlay(seurat_obj[[img_name]], segment)
        # Keep only the cells inside the segment, so that the saved object is this subset
        subset_obj <- subset(seurat_obj, cells = Cells(seurat_obj[[img_name]]))

        pdf("spatial_plot_8um_coordinates_file.pdf")
        p <- SpatialDimPlot(subset_obj, label = T, crop = T, label.size = label.size) + NoLegend()
        print(p)
        dev.off()
    }

    # }
}

#print("Starting 16um")

## Here 16um
if (assay == "Spatial.016um") {
    # Recompute graphs if needed
    #subset_obj <- RunPCA(seurat_obj, dims = 1:10)
    #subset_obj <- FindNeighbors(subset_obj, dims = 1:10)
    #subset_obj <- FindClusters(subset_obj)

    DefaultAssay(seurat_obj) <- "Spatial.016um"

    # Set some clusters as Idents
    if (banksy) {
        seurat_obj <- SetIdent(seurat_obj, value = seurat_obj$banksy_cluster)
    } else {
        seurat_obj <- SetIdent(seurat_obj, value = seurat_obj$seurat_cluster.016um)
    }

    if (!coords.file) {
        # Subset
        subset_obj <- subset(seurat_obj, idents = chosen_clusters)

        # Check amount of images -> Message sent to Meilahti
        print("Images of sobj")
        print(names(subset_obj@images))

        # The simplest way to do this
        pdf(file = "spatial_plot_16um_clusters.pdf")
        p <- SpatialDimPlot(subset_obj, label = T, crop = T, label.size = label.size) +
            NoLegend() #+
        #SpatialDimPlot(subset_obj, label = T, crop = F, label.size = 3)

        print(p)
        dev.off()
    } else {
        img_name <- Images(seurat_obj, assay = assay)[1]

        coordinates <- as.data.frame(read.csv("coords.file.csv"))

        head(coordinates)

        segment <- CreateSegmentation(coordinates)

        # Overlay function wants an "sf" package
        seurat_obj[[img_name]] <- Overlay(seurat_obj[[img_name]], segment)
        # Keep only the cells inside the segment, so that the saved object is this subset
        subset_obj <- subset(seurat_obj, cells = Cells(seurat_obj[[img_name]]))

        pdf("spatial_plot_16um_coordinates_file.pdf")
        p <- SpatialDimPlot(subset_obj, label = T, crop = T, label.size = label.size) + NoLegend()
        print(p)
        dev.off()
    }
}

seurat_obj <- subset_obj # Save exactly as seurat_obj because other tools expect it

save(seurat_obj, file = "seurat_obj_subset.Robj")

# EOF
