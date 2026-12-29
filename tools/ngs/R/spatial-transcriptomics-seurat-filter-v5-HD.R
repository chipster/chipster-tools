# TOOL spatial-transcriptomics-seurat-filter-v5-HD.R: "Seurat v5 -Filter bins" (This tool filters out bins based on mitochondrial, ribosomal and hemoglobin transcript percentage.)
# INPUT OPTIONAL seurat_spatial_setup.Robj: "Seurat object" TYPE GENERIC
# OUTPUT OPTIONAL seurat_obj_filtered.Robj
# OUTPUT OPTIONAL QC_plots_filtered.pdf
# PARAMETER OPTIONAL mitocutoff: "Filter out bins which have higher mitochondrial transcript percentage" TYPE DECIMAL FROM 0 TO 100 DEFAULT 20 (Filter out bins that have higher percentage of mitochondrial transcripts than this.)
# PARAMETER OPTIONAL minribo: "Filter out bins which have lower ribosomal transcript percentage" TYPE DECIMAL FROM 0 TO 100 DEFAULT 0 (Filter out bins that have lower ribosomal transcript percentage than this.)
# PARAMETER OPTIONAL hbcutoff: "Filter out bins which have higher hemoglobin transcript percentage" TYPE DECIMAL FROM 0 TO 100 DEFAULT 20 (Filter out bins that have higher percentage of hemoglobin transcripts than this.)
# RUNTIME R-4.5.1-visium-hd
# SLOTS 3
# TOOLS_BIN ""

# PARAMETER OPTIONAL genes: "Genes to filter" TYPE [NULL: Null, mt: Mitochondrial, Hb: Hemoglobin, both: Both] DEFAULT NULL (You can choose to remove genes based on the top expressed genes plot for example mitochondrial or hemoglobin genes.)

# 2026-02 ML

library(Seurat)
library(Biobase)
library(ragg)
library(magick)

print(package.version("Seurat"))
documentVersion("Seurat", package.version("Seurat"))


# Load the R-Seurat-object (called seurat_obj)
load("seurat_spatial_setup.Robj")
print(Version(seurat_obj))

## PARAMETER OPTIONAL which_bin: "Filter based on this bin" TYPE [008um: 8um, 016um: 16um] DEFAULT 008um (Which bin is used for filtering according the thresholds set below.)
## Choose the bin (based on which_bin parameter)
# DefaultAssay(seurat_obj) <- paste("Spatial.", which_bin, sep="") # "Spatial.008um"
# nCount_bin <- paste("nCount_Spatial.", which_bin, sep="")
# nFeature_bin <- paste("nFeature_Spatial.", which_bin, sep="")

# Subset: remove potential empties, multiplets and broken cells based on parameters
seurat_obj <- subset(seurat_obj, subset = percent.mt <= mitocutoff & percent.hb <= hbcutoff & percent.rb >= minribo)

assay_names <- Assays(seurat_obj)

plots <- list()
for (i in seq_along(assay_names)) {
    assay_bin <- assay_names[i]
    DefaultAssay(seurat_obj) <- assay_bin

    nCount_bin <- paste0("nCount_", assay_bin)
    nFeature_bin <- paste0("nFeature_", assay_bin)
    just.bin <- sub("Spatial\\.", "", assay_bin)

    # seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-|^mt-|^Mt-", assay = assay_bin)
    # seurat_obj[["percent.hb"]] <- PercentageFeatureSet(seurat_obj, pattern = "^HB[^(P)]|^Hb[^(p)]", assay = assay_bin)
    # seurat_obj[["percent.rb"]] <- PercentageFeatureSet(
    #     seurat_obj,
    #     pattern = "^RPS|^RPL|^rps|^rpl|^Rps|^Rpl",
    #     assay = assay_bin
    # )

    # Create the four plots
    p1 <- (VlnPlot(seurat_obj, features = c(nCount_bin, nFeature_bin), pt.size = 0, ncol = 2) + NoLegend())

    p2 <- (VlnPlot(seurat_obj, features = c("percent.mt", "percent.hb"), pt.size = 0, ncol = 2) + NoLegend()) # , "percent.rb"

    plot1 <- p1 / p2

    plot2 <- (SpatialFeaturePlot(seurat_obj, c(nCount_bin, nFeature_bin, "percent.mt", "percent.hb"))) # + theme(legend.position = "right") , "percent.rb"

    plots[[paste0(just.bin, "_violin")]] <- plot1
    plots[[paste0(just.bin, "_spatial")]] <- plot2
}


# Save plots

source(file.path(chipster.common.lib.path, "image-save.R"))

save_plots_as_pdf(plots, pdf_file = "QC_plots_filtered.pdf", png_dir = "/temp_plots")

# Save the Robj for the next tool
save(seurat_obj, file = "seurat_obj_filtered.Robj")

## EOF
