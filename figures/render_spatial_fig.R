options(warn = 1)
library(data.table)
library(ggplot2)

cat(R.version.string, "\n")
print(packageVersion("ggplot2"))

source_path = "../cluster/s04_full/spatial_domain_summary.tsv"
spatial = fread(source_path)
spatial[, domain := factor(domain,
    levels = c("vascular_enriched", "tumor_mask", "tumor_rim", "tumor_core"),
    labels = c("Vascular\nenriched", "Tumor\nbody", "Tumor\nrim", "Tumor\ncore"))]
spatial[, dataset := factor(dataset,
    levels = c("GSE179572", "GSE320505", "GSE200278", "GSE223501"),
    labels = c("GSE179572 · Visium", "GSE320505 · Visium",
               "GSE200278 · Slide-seq", "GSE223501 · Slide-seq"))]
stopifnot(nrow(spatial) == 16L, !anyNA(spatial$domain), !anyNA(spatial$dataset),
          !anyDuplicated(spatial[, .(dataset, domain)]),
          all(is.finite(spatial$pooled_detection_rate)),
          all(spatial$pooled_detection_rate >= 0 & spatial$pooled_detection_rate <= 1),
          all(spatial$n_spots > 0))

font_family = Sys.getenv("S13_FIGURE_FONT")
stopifnot(nzchar(font_family))
# Muted blue sampled from the prior project delivery.
domain_color = "#6D9FDB"
p = ggplot(spatial, aes(domain, pooled_detection_rate)) +
    geom_col(width = 0.65, fill = domain_color, colour = "#333333", linewidth = 0.19) +
    facet_wrap(vars(dataset), nrow = 1L, scales = "free_y") +
    scale_y_continuous(labels = scales::label_percent(accuracy = NULL),
                       expand = expansion(mult = c(0, 0.09))) +
    labs(x = NULL, y = expression(italic(GUCY1B1)~detection~rate)) +
    theme_classic(base_size = 6, base_family = font_family) +
    theme(axis.text = element_text(size = 7, colour = "#222222"),
          axis.title = element_text(size = 7),
          axis.line = element_line(linewidth = 0.38),
          axis.ticks = element_line(linewidth = 0.28),
          axis.ticks.length = grid::unit(2.5, "pt"),
          strip.background = element_blank(),
          strip.text = element_text(size = 7, margin = margin(b = 3)),
          panel.spacing.x = grid::unit(3, "mm"),
          plot.margin = margin(0.35, 0.35, 0.35, 0.35, unit = "mm"))

built = ggplot_build(p)
bars = built$data[[1]]
drawn = data.table(dataset_id = as.integer(bars$PANEL), domain_id = as.integer(bars$x),
                   rate = bars$ymax)
expected = spatial[, .(dataset_id = as.integer(dataset), domain_id = as.integer(domain),
                        rate = pooled_detection_rate)]
setorder(drawn, dataset_id, domain_id)
setorder(expected, dataset_id, domain_id)
stopifnot(nrow(bars) == nrow(spatial), all(bars$ymin == 0),
          identical(drawn$dataset_id, expected$dataset_id),
          identical(drawn$domain_id, expected$domain_id),
          identical(drawn$rate, expected$rate))
grDevices::cairo_pdf(file = file.path(Sys.getenv("TMPDIR"), "check.pdf"),
                     family = font_family, width = 183 / 25.4, height = 62 / 25.4)
grob = ggplotGrob(p)
invisible(dev.off())
unlink(file.path(Sys.getenv("TMPDIR"), "check.pdf"))
stopifnot(sum(grepl("^panel-", grob$layout$name)) == 4L, 183 / 62 / 4 < 0.75)

ggsave("figS13_5.pdf", p, device = cairo_pdf, width = 183, height = 62,
       units = "mm", bg = "white")
ggsave("figS13_5.png", p, width = 183, height = 62,
       units = "mm", dpi = 300, bg = "white")
cat(source_path, nrow(spatial), ncol(spatial), "\n")
print(file.info(c("figS13_5.pdf", "figS13_5.png"))[, "size", drop = FALSE])
