library(Seurat)
library(ggplot2)

# Run from the project root. Reuse the frozen S11 fig7 input layer and calls.
tau = read.csv("04_analysis/threshold_calibration.csv")$tau[1]
source_table = read.csv("04_analysis/S10_pericyte_gucy1b1_per_library.csv")
groups = c("Normal_brain", "BCBM", "Lung_BrM", "CRBM")
labels = c(Normal_brain = "Normal", BCBM = "Breast BrM",
           Lung_BrM = "Lung BrM", CRBM = "Colorectal BrM")
libraries = list(
  Normal_brain = c("HC14", "HC19", "HC35", "HC03", "HC07", "HC37"),
  BCBM = c("Breast_1", "Breast_2", "Breast_3", "Breast_1_biol.rep", "BRCA_1", "BRCA_2"),
  Lung_BrM = c("Lung_1", "Lung_2", "Lung_3"),
  CRBM = c("Colorectal", "COAD_1", "RECT_1")
)
sample_ids = unlist(libraries, use.names = FALSE)
expected_group = rep(names(libraries), lengths(libraries))
stopifnot(length(tau) == 1L, is.finite(tau),
          !anyDuplicated(source_table$sample_id),
          setequal(source_table$sample_id, sample_ids))

rows = vector("list", length(sample_ids))
for (i in seq_along(sample_ids)) {
  sample_id = sample_ids[i]
  is_normal = expected_group[i] == "Normal_brain"
  directory = if (is_normal) "04_analysis/rds/normal" else "04_analysis/rds"
  sample = readRDS(file.path(directory, paste0(sample_id, ".rds")))
  metadata = sample@meta.data
  stopifnot(all(c("mural_compartment", "Pericyte.score", "SMC.score") %in% names(metadata)))
  mural = which(as.logical(metadata$mural_compartment))
  difference = as.numeric(metadata$Pericyte.score) - as.numeric(metadata$SMC.score)
  if (is_normal) {
    calls = ifelse(difference[mural] > tau, "Pericyte", "SMC")
    if (!identical(unname(calls), unname(as.character(metadata$lineage[mural])))) {
      stop("HC archived lineage differs from frozen-threshold calls: ", sample_id)
    }
  }
  group = if (is_normal) "Normal_brain" else as.character(sample$cancer_type[1])
  stopifnot(identical(group, expected_group[i]))
  normalized = GetAssayData(sample, assay = "RNA", layer = "data")
  stopifnot(identical(colnames(normalized), rownames(metadata)))
  pericytes = mural[difference[mural] > tau]
  expression = as.numeric(normalized["GUCY1B1", ])[pericytes]
  stopifnot(all(is.finite(expression)))
  rows[[i]] = data.frame(group = rep(group, length(expression)), expression = expression)
  rm(sample, metadata, normalized)
  invisible(gc())
}
cells = do.call(rbind, rows)
positive = cells[cells$expression > 0, ]
observed = data.frame(group = groups,
  n_expressing = as.integer(table(factor(positive$group, levels = groups))),
  n_pericyte = as.integer(table(factor(cells$group, levels = groups))))
reference = aggregate(cbind(n_expressing, n_pericyte) ~ cancer_type, source_table, sum)
reference = reference[match(groups, reference$cancer_type), ]
reference$group = reference$cancer_type
reference = reference[, names(observed)]
observed$pct_expressing = round(100 * observed$n_expressing / observed$n_pericyte, 1)
reference$pct_expressing = round(100 * reference$n_expressing / reference$n_pericyte, 1)
cat("fig7 source table (library totals pooled by group)\n")
print(reference, row.names = FALSE)
cat("fig7 reconstructed plot input\n")
print(observed, row.names = FALSE)
if (!identical(unname(as.matrix(observed)), unname(as.matrix(reference)))) {
  stop("S13: fig7 group counts or detection rates differ from the delivered source table")
}
stopifnot(all(observed$n_expressing >= 2L))

directory = "05_delivery/S13_范例图"
dir.create(directory, recursive = TRUE, showWarnings = FALSE)
# Share the y scale across the two panels and retain the entire observed range.
upper = ceiling(2 * max(positive$expression)) / 2
for (variant in c("main", "CRC")) {
  third = if (variant == "main") "Lung_BrM" else "CRBM"
  levels = c("Normal_brain", "BCBM", third)
  panel = positive[positive$group %in% levels, ]
  panel$group = factor(panel$group, levels = levels)
  p = ggplot(panel, aes(group, expression)) +
    geom_violin(aes(fill = group), scale = "width", trim = TRUE,
                width = 0.86, colour = "grey25", linewidth = 0.25) +
    geom_boxplot(fill = "white", colour = "grey20", width = 0.095,
                 linewidth = 0.28, outlier.shape = NA) +
    scale_fill_manual(values = setNames(c("#F4746A", "#6D9FDB", "#EFB382"), levels),
                      guide = "none") +
    scale_x_discrete(labels = labels) +
    scale_y_continuous(breaks = seq(0, upper, by = 0.5),
                       expand = expansion(mult = c(0, 0.035))) +
    expand_limits(y = c(0, upper)) +
    labs(x = NULL, y = "GUCY1B1 expression") +
    theme_classic(base_size = 9, base_family = "sans") +
    theme(axis.text = element_text(colour = "black", size = 8),
          axis.line = element_line(linewidth = 0.3),
          axis.ticks = element_line(linewidth = 0.3),
          plot.margin = margin(5, 7, 5, 5))
  path = file.path(directory, paste0("fig7_example_", variant))
  ggsave(paste0(path, ".png"), p, device = ragg::agg_png,
         width = 3.2, height = 2.8, units = "in", dpi = 300, bg = "white")
  ggsave(paste0(path, ".pdf"), p, device = cairo_pdf,
         width = 3.2, height = 2.8, units = "in", bg = "white")
}
cat("Shared y-axis pre-expansion limits: 0 to", upper, "\n")
cat(R.version.string, "\n")
for (package in c("Seurat", "ggplot2", "ragg")) {
  cat(package, as.character(packageVersion(package)), "\n")
}
