save_plots_as_pdf <- function(plots_list, pdf_file, png_dir = "plot_pngs", width = 10, height = 10, res = 300) {
    library(ragg)
    library(magick)

    plots <- plots_list
    output_dir <- file.path(getwd(), png_dir)
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

    # Loop over the plots and save each as a separate PNG
    for (j in seq_along(plots)) {
        filename <- file.path(
            output_dir,
            paste0("plot_", sprintf("%03d", j), ".png")
        )

        agg_png(
            filename = filename,
            width = width,
            height = height,
            res = res,
            bitsize = 16,
            units = "in"
        )

        print(plots[[j]])

        dev.off()
    }

    png_files <- list.files(
        output_dir,
        pattern = "\\.png$",
        full.names = TRUE
    )

    # Sort them so the PDF follows assay -> plot order
    png_files <- sort(png_files)

    # Read all PNGs
    images <- image_read(png_files)

    image_write(images, format = "pdf", path = pdf_file, density = res)
}
