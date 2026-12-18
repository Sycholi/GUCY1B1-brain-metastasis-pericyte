library(Matrix)
library(SingleCellExperiment)
library(Seurat)

set.seed(20261120)

args = commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(2L, 3L))
s01_dir = args[[1]]
output_dir = args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

qc = read.delim(file.path(s01_dir, "qc_table.tsv"))
pilot = length(args) == 3L && identical(args[[3]], "--pilot")
stopifnot(length(args) == 2L || pilot)
stopifnot(!anyDuplicated(qc$rds))

PERI.SIG = c("PDGFRB","RGS5","NOTCH3","KCNJ8","ABCC9","ANPEP","MCAM")
SMC.SIG  = c("MYH11","ACTA2","MYL9","TAGLN")

PROG.CLASSICAL = c("PDGFRB","RGS5","NOTCH3","KCNJ8","ABCC9","ANPEP")
PROG.PROLIF    = c("MKI67","TOP2A","STMN1","PCNA","MCM2")
PROG.IFN       = c("ISG15","IFIT1","IFIT3","OAS1","MX1","IFI6")
PROG.MATRIX    = c("THY1","COL1A1","COL3A1","POSTN","CTHRC1","MMP2")
programs = list(classical_contractile = PROG.CLASSICAL, proliferative = PROG.PROLIF,
                interferon = PROG.IFN, matrix_remodeling = PROG.MATRIX)

exclusion_markers = c("PECAM1", "VWF", "EPCAM", "KRT8", "PTPRC", "SOX10", "MLANA")
marker_genes = unique(c(PERI.SIG, SMC.SIG, exclusion_markers,
                        "ACTG2", "COL1A1", "DCN", "PDGFRA", "CLDN5"))
layer_records = list()
cluster_records = list()
cell_records = list()

for (modality in c("scRNA-seq", "snRNA-seq")) {
  layer_qc = qc[qc$modality == modality, , drop = FALSE]
  if (nrow(layer_qc) == 0L) {
    next
  }
  objects = vector("list", nrow(layer_qc))
  for (i in seq_len(nrow(layer_qc))) {
    sce = readRDS(file.path(s01_dir, layer_qc$rds[i]))
    meta = as.data.frame(colData(sce))
    stopifnot(ncol(sce) == layer_qc$n_vascular_stromal[i],
              all(meta$modality == modality),
              all(meta$sample_id == layer_qc$sample_id[i]),
              identical(colnames(sce), rownames(meta)),
              all(c("GUCY1B1", "GUCY1A1") %in% rownames(sce)))
    meta$cell_umi = meta$nCount_RNA
    if ("counts_layer" %in% names(layer_qc)) {
      counts_layer = layer_qc$counts_layer[i]
      stopifnot(counts_layer %in% c("raw", "corrected"))
      if (counts_layer == "corrected") {
        stopifnot(layer_qc$dataset[i] == "GSE324453", all(meta$counts_layer == counts_layer))
      }
      meta$counts_layer = counts_layer
    }
    objects[[i]] = CreateSeuratObject(counts = counts(sce), meta.data = meta)
  }
  obj = objects[[1]]
  if (length(objects) > 1L) {
    obj = merge(obj, y = objects[-1], merge.data = FALSE)
    obj = JoinLayers(obj, assay = "RNA")
  }
  rm(objects, sce)
  merged_depth = Matrix::colSums(LayerData(obj, layer = "counts"))
  if ("counts_layer" %in% names(layer_qc)) {
    corrected = obj$counts_layer == "corrected"
    stopifnot(all(merged_depth[!corrected] == obj$cell_umi[!corrected]),
              all(abs(merged_depth[corrected] - obj$cell_umi[corrected]) /
                    obj$cell_umi[corrected] <= 1e-6))
  } else {
    stopifnot(all(merged_depth == obj$cell_umi))
  }

  obj = NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4)
  annotation_features = rownames(obj)[!grepl("^GUCY1[AB][13]($|\\.)", rownames(obj))]
  annotation_assay = FindVariableFeatures(
    subset(obj[["RNA"]], features = annotation_features), nfeatures = 2000
  )
  VariableFeatures(obj) = VariableFeatures(annotation_assay)
  rm(annotation_assay)
  obj = ScaleData(obj)
  obj = RunPCA(obj, npcs = 30, seed.use = 20261120)

  harmony_applied = nrow(layer_qc) >= 2L
  reduction = "pca"
  if (harmony_applied) {
    set.seed(20261120)
    obj = harmony::RunHarmony(obj, group.by.vars = "sample_id")
    reduction = "harmony"
    harmony_status = "HARMONY_APPLIED sample_id"
  } else {
    stopifnot(pilot)
    harmony_status = "HARMONY_SKIPPED single_sample_layer"
  }
  cat(harmony_status, "modality=", modality, "\n", sep = " ")
  obj$harmony_applied = harmony_applied
  obj$harmony_status = harmony_status
  obj = RunUMAP(obj, reduction = reduction, dims = 1:20, seed.use = 20261120)
  obj = FindNeighbors(obj, reduction = reduction, dims = 1:20)
  obj = FindClusters(obj, algorithm = 1, resolution = 0.5, random.seed = 20261120)
  obj$atlas_cluster = as.character(Idents(obj))

  normalized = LayerData(obj, layer = "data")
  positive_markers = c("PDGFRB", "RGS5")
  missing_positive = setdiff(positive_markers, rownames(normalized))
  for (marker in missing_positive) {
    cat("MISSING_POSITIVE_MARKER", marker, "modality=", modality, "\n")
  }
  present_markers = intersect(marker_genes, rownames(normalized))
  clusters = split(colnames(obj), Idents(obj))
  cluster_means = matrix(NA_real_, nrow = length(clusters), ncol = length(marker_genes),
                         dimnames = list(names(clusters), marker_genes))
  cluster_means[, present_markers] = t(vapply(clusters, function(cells) {
    Matrix::rowMeans(normalized[present_markers, cells, drop = FALSE])
  }, setNames(numeric(length(present_markers)), present_markers)))
  pdgfrb_pct = rep(NA_real_, length(clusters))
  positive_pass = rep(TRUE, length(clusters))
  if ("PDGFRB" %in% present_markers) {
    pdgfrb_pct = vapply(clusters, function(cells) {
      Matrix::rowMeans(normalized["PDGFRB", cells, drop = FALSE] > 0)
    }, numeric(1))
    positive_pass = cluster_means[, "PDGFRB"] > 0.5 & pdgfrb_pct > 0.25
  }
  if ("RGS5" %in% present_markers) {
    positive_pass = positive_pass & cluster_means[, "RGS5"] > 0
  }
  if (length(missing_positive)) {
    positive_pass[] = FALSE
    for (cluster in names(clusters)) {
      cat(sprintf("POSITIVE_GATE_FORCE_FALSE missing=%s modality=%s cluster=%s\n",
                  paste(missing_positive, collapse = ","), modality, cluster))
    }
  }
  present_exclusions = intersect(exclusion_markers, present_markers)
  exclusions_pass = rowSums(cluster_means[, present_exclusions, drop = FALSE] > 0.5) == 0L
  mural_eligible = positive_pass & exclusions_pass
  boundary_excluded = !exclusions_pass
  cell_cluster = match(obj$atlas_cluster, names(clusters))
  obj$Mural_Eligible = unname(mural_eligible[cell_cluster])
  obj$Boundary_Mural_Excluded = unname(boundary_excluded[cell_cluster])

  eligible_cells = colnames(obj)[obj$Mural_Eligible]
  obj$peri_minus_smc = NA_real_
  obj$mural_identity = ifelse(obj$Mural_Eligible, "mural_unassigned",
                              ifelse(obj$Boundary_Mural_Excluded, "Boundary_Mural_Excluded",
                                     "outside_mural_gate"))
  if (length(eligible_cells)) {
    mural = subset(obj, cells = eligible_cells)
    mural = AddModuleScore(mural, features = list(PERI.SIG, SMC.SIG),
                           pool = annotation_features, name = "MuralScore",
                           ctrl = 50, seed = 20261120)
    difference = mural$MuralScore1 - mural$MuralScore2
    obj$peri_minus_smc[match(colnames(mural), colnames(obj))] = difference
    obj$mural_identity[match(colnames(mural), colnames(obj))] =
      ifelse(is.na(difference), "mural_unassigned", ifelse(difference >= -1.1, "Pericyte", "vSMC"))
  }

  obj$program_state = NA_character_
  obj$pericyte_subcluster = NA_character_
  for (program in names(programs)) {
    obj[[program]] = NA_real_
  }
  pericytes = colnames(obj)[obj$mural_identity == "Pericyte"]
  if (length(pericytes)) {
    peri = subset(obj, cells = pericytes)
    peri = AddModuleScore(peri, features = programs, pool = annotation_features,
                          name = "Program", ctrl = 50, seed = 20261120)
    scores = as.matrix(peri[[]][paste0("Program", seq_along(programs))])
    colnames(scores) = names(programs)
    best = max.col(scores, ties.method = "first")
    ordered_top_two = apply(scores, 1, function(x) sort(x, decreasing = TRUE)[1:2])
    state = names(programs)[best]
    state[ordered_top_two[1, ] - ordered_top_two[2, ] < 0.2 |
            ordered_top_two[1, ] < 0.4] = "mixed_unassigned"
    peri$program_state = state
    peri = FindNeighbors(peri, reduction = reduction, dims = 1:15)
    peri = FindClusters(peri, algorithm = 1, resolution = 0.4, random.seed = 20261120)
    peri$pericyte_subcluster = as.character(Idents(peri))
    indices = match(colnames(peri), colnames(obj))
    obj$program_state[indices] = peri$program_state
    obj$pericyte_subcluster[indices] = peri$pericyte_subcluster
    for (program in names(programs)) {
      obj[[program]][indices, 1] = scores[, program]
    }
  }

  raw = LayerData(obj, layer = "counts")
  meta = obj[[]]
  cell_records[[modality]] = data.frame(
    cell_id = rownames(meta),
    meta[, c("dataset", "sample_id", "patient_id", "histology", "tissue_site", "modality",
             "cell_umi", "atlas_cluster", "harmony_applied", "harmony_status",
             "Mural_Eligible", "Boundary_Mural_Excluded", "peri_minus_smc", "mural_identity", "program_state",
             "pericyte_subcluster", names(programs))],
    gucy1b1_umi = as.numeric(raw["GUCY1B1", ]),
    gucy1a1_umi = as.numeric(raw["GUCY1A1", ]),
    gucy1b1_log_normalized = as.numeric(normalized["GUCY1B1", ])
  )
  if ("counts_layer" %in% names(layer_qc)) cell_records[[modality]]$counts_layer = meta$counts_layer
  cluster_records[[modality]] = data.frame(
    modality = modality, atlas_cluster = rownames(cluster_means),
    n_cells = lengths(clusters), pdgfrb_pct = pdgfrb_pct, positive_pass = positive_pass,
    exclusions_pass = exclusions_pass, Mural_Eligible = mural_eligible,
    Boundary_Mural_Excluded = boundary_excluded,
    harmony_applied = harmony_applied, harmony_status = harmony_status, cluster_means
  )
  layer_records[[modality]] = data.frame(
    modality = modality, n_samples = nrow(layer_qc), n_cells = ncol(obj),
    harmony_applied = harmony_applied, harmony_status = harmony_status,
    n_mural_eligible = sum(obj$Mural_Eligible), n_pericytes = length(pericytes),
    n_boundary_mural_excluded = sum(obj$Boundary_Mural_Excluded),
    n_mural_unassigned = sum(obj$mural_identity == "mural_unassigned"),
    fraction_mural_unassigned = if (length(eligible_cells)) {
      sum(obj$mural_identity == "mural_unassigned") / length(eligible_cells)
    } else {
      NA_real_
    }
  )
  path = file.path(output_dir, if (modality == "scRNA-seq") "scRNA_atlas.rds" else "snRNA_atlas.rds")
  saveRDS(obj, path)
  saved = readRDS(path)
  stopifnot(identical(dim(saved), dim(obj)), file.info(path)$size > 0,
            identical(saved$harmony_applied, obj$harmony_applied))
  cat("READBACK", path, nrow(saved), ncol(saved), file.info(path)$size, "bytes\n")
}
tables = list(layer_summary.tsv = layer_records, cluster_markers.tsv = cluster_records,
              cell_annotation.tsv = cell_records)
for (name in names(tables)) {
  tab = do.call(rbind, tables[[name]])
  path = file.path(output_dir, name)
  write.table(tab, path, sep = "\t", row.names = FALSE, quote = FALSE)
  saved = read.delim(path)
  stopifnot(identical(dim(saved), dim(tab)), file.info(path)$size > 0)
  cat("READBACK", path, nrow(saved), ncol(saved), file.info(path)$size, "bytes\n")
}
