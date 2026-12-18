options(warn = 1)
library(data.table)
library(ggplot2)
library(patchwork)

setDTthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
for (package in c("ggplot2", "patchwork", "ggrastr", "ragg")) {
    cat(package, as.character(packageVersion(package)), "\n")
}
umap = rbindlist(lapply(c("scRNA", "snRNA"), function(layer) {
    path = paste0("atlas_", layer, "_plot_data.tsv.gz")
    data = fread(cmd = paste("gzip -cd --", shQuote(path)),
                 select = c("UMAP_1", "UMAP_2", "mural_identity", "modality", "GUCY1B1", "GUCY1A1"))
    cat(path, nrow(data), ncol(data), "\n")
    data
}))
markers = fread("marker_dotplot.tsv", colClasses = list(character = "atlas_cluster"))

identity_labels = c(outside_mural_gate = "Other vascular–stromal cells",
                    Pericyte = "Pericyte",
                    Boundary_Mural_Excluded = "Boundary-excluded mural cells",
                    vSMC = "Vascular smooth muscle cell")
identity_colors = c(outside_mural_gate = "#C2C2C2", Boundary_Mural_Excluded = "#93ABC0",
                    Pericyte = "#0072B2", vSMC = "#D55E00")
stopifnot(setequal(unique(umap$mural_identity), names(identity_labels)),
          uniqueN(umap$modality) == 2L,
          identical(unique(markers$modality), "scRNA-seq"),
          all(is.finite(umap$UMAP_1)), all(is.finite(umap$UMAP_2)))
umap[, mural_identity := factor(mural_identity, levels = names(identity_colors))]
umap[, modality := factor(modality, levels = c("scRNA-seq", "snRNA-seq"))]

font = Sys.getenv("S13_FIGURE_FONT")
umap_theme = theme_void(base_size = 7, base_family = font) +
    theme(plot.title = element_text(size = 8, hjust = 0.5, margin = margin(b = 2)),
          strip.placement = "outside",
          strip.text.x = element_text(size = 7, margin = margin(b = 2)),
          panel.spacing.x = grid::unit(2, "mm"),
          legend.text = element_text(size = 6.5),
          legend.title = element_text(size = 6.5),
          legend.position = "bottom",
          legend.key.size = grid::unit(3, "mm"),
          legend.margin = margin(t = 2),
          plot.margin = margin(1, 2, 0, 2, unit = "mm"))

umap_plots = list(
    ggplot(umap[order(mural_identity)], aes(UMAP_1, UMAP_2, color = mural_identity)) +
        ggrastr::geom_point_rast(size = 0.15, stroke = 0, raster.dpi = 300) +
        scale_color_manual(values = identity_colors, breaks = names(identity_labels), labels = identity_labels) +
        guides(color = guide_legend(ncol = 2, byrow = TRUE, override.aes = list(size = 2.1))) +
        facet_grid(cols = vars(modality)) +
        coord_equal() + labs(title = "Mural identity", color = NULL) + umap_theme
)

for (gene in c("GUCY1B1", "GUCY1A1")) {
    stopifnot(all(is.finite(umap[[gene]])), all(umap[[gene]] >= 0), max(umap[[gene]]) > 0)
    umap_plots[[length(umap_plots) + 1L]] =
        ggplot(umap[order(get(gene))], aes(UMAP_1, UMAP_2, color = .data[[gene]])) +
        ggrastr::geom_point_rast(size = 0.15, stroke = 0, raster.dpi = 300) +
        scale_color_gradientn(colors = c("#D0D0D0", "#9DBDDD", "#387FB4", "#084679"),
                              limits = c(0, max(umap[[gene]])),
                              breaks = scales::breaks_extended(n = 4)) +
        guides(color = guide_colorbar(title.position = "top", barwidth = grid::unit(29, "mm"),
                                     barheight = grid::unit(2, "mm"))) +
        facet_grid(cols = vars(modality)) +
        coord_equal() + labs(title = bquote(italic(.(gene))), color = "RNA data") + umap_theme +
        theme(strip.text.x = element_blank())
}

cluster_order = unique(markers[, .(atlas_cluster, mural_eligible_frac)])
cluster_order[, cluster_number := as.integer(atlas_cluster)]
stopifnot(!anyNA(cluster_order$cluster_number), !anyDuplicated(cluster_order$atlas_cluster))
setorder(cluster_order, -mural_eligible_frac, cluster_number)
stopifnot(nrow(cluster_order) == 33L, uniqueN(markers$marker) == 14L,
          nrow(cluster_order) / uniqueN(markers$marker) >= 2)
markers[, atlas_cluster := factor(atlas_cluster, levels = rev(cluster_order$atlas_cluster))]
markers[, marker := factor(marker, levels = unique(marker))]

dot = ggplot(markers, aes(marker, atlas_cluster, size = pct_expressing, color = mean_data)) +
    geom_point() +
    scale_size_area(max_size = 3.0, limits = c(0, 1), breaks = c(0.25, 0.50, 0.75, 1),
                    labels = scales::label_percent()) +
    scale_color_gradient(low = "#CDD9E5", high = "#084679",
                         breaks = scales::breaks_extended(n = 4)) +
    guides(color = guide_colorbar(title.position = "top", barwidth = grid::unit(36, "mm"),
                                  barheight = grid::unit(2, "mm")),
           size = guide_legend(title.position = "top", nrow = 1,
                               override.aes = list(color = "#487BA7"))) +
    labs(title = "scRNA-seq marker expression", x = NULL, y = "Atlas cluster",
         size = "Cells expressing", color = "Mean RNA data") +
    theme_minimal(base_size = 7, base_family = font) +
    theme(aspect.ratio = 2.05,
          plot.title = element_text(size = 8, margin = margin(b = 3)),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
          axis.text.y = element_text(size = 6.5),
          axis.title.y = element_text(size = 7.5),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(color = "#EBEBEB", linewidth = 0.23),
          legend.position = "bottom",
          legend.box = "vertical",
          legend.spacing.y = grid::unit(0.5, "mm"),
          legend.text = element_text(size = 6.5),
          legend.title = element_text(size = 6.5),
          legend.key.width = grid::unit(8, "mm"),
          plot.margin = margin(1, 4, 1, 3, unit = "mm"))

umap_grid = wrap_plots(umap_plots, ncol = 1) +
    plot_annotation(title = "a", theme = theme(
        plot.title = element_text(family = font, size = 9, face = "bold",
                                  margin = margin(1, 0, 0, 1, unit = "mm"))))
dot = dot + labs(tag = "b") + theme(plot.tag = element_text(size = 9, face = "bold"))
for (format in c("pdf", "png")) {
    output = paste0("figS13_1.", format)
    if (format == "pdf") {
        grDevices::cairo_pdf(output, width = 162 / 25.4, height = 159 / 25.4,
                             family = font, bg = "white")
    } else {
        ragg::agg_png(output, width = 162, height = 159, units = "mm",
                      res = 300, background = "white")
    }
    figure = wrap_elements(full = patchworkGrob(umap_grid)) | dot
    figure = figure + plot_layout(widths = c(99, 63))
    print(figure, newpage = FALSE)
    invisible(dev.off())
}
cat("Dot plot cluster order, top to bottom:", paste(cluster_order$atlas_cluster, collapse = ","), "\n")
print(file.info(c("figS13_1.pdf", "figS13_1.png"))[, "size", drop = FALSE])
