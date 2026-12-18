library(Matrix)
library(Seurat)
library(SingleCellExperiment)
library(scDblFinder)

set.seed(20261120)
source("pipeline/03_input_adapters.R")

target_symbols = c(ENSG00000061918 = "GUCY1B1", ENSG00000164116 = "GUCY1A1")
broad_markers = c("PDGFRB", "RGS5", "NOTCH3", "ACTA2", "MYH11",
                  "COL1A1", "PECAM1", "CLDN5")
args = commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
samples = read.delim(args[[1]], colClasses = "character")
if ("allow_noninteger_counts" %in% names(samples)) {
  stopifnot(all(samples$allow_noninteger_counts %in% c("TRUE", "FALSE")))
  samples$allow_noninteger_counts = samples$allow_noninteger_counts == "TRUE"
} else {
  samples$allow_noninteger_counts = FALSE
}
stopifnot(all(samples$dataset[which(samples$allow_noninteger_counts)] == "GSE324453"))
output_dir = args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if ("patient_relation_unverified" %in% names(samples)) {
  samples$patient_relation_unverified = as.logical(samples$patient_relation_unverified)
} else {
  samples$patient_relation_unverified = FALSE
}
if (any(samples$sample_id == "RDS_METADATA_REQUIRED")) {
  stop("STRIDE_BM_MAP_REQUIRED: GSE357868 sample manifest requires an RDS sample crosswalk")
}
unmapped = is.na(samples$patient_id) & !samples$patient_relation_unverified
if (any(unmapped)) {
  stop("PATIENT_MAP_INCOMPLETE: ", paste(samples$sample_id[unmapped], collapse = ", "))
}
ineligible = samples$sort_status == "CD45_fractionated"
if (any(ineligible)) {
  cat("SORTED_INPUT_EXCLUDED", samples$sample_id[ineligible], "\n")
  samples = samples[!ineligible, ]
}
print(R.version.string)
for (pkg in c("Matrix", "Seurat", "SingleCellExperiment", "scDblFinder")) {
  cat(pkg, as.character(packageVersion(pkg)), "\n")
}

samples = samples[order(match(samples$dataset, unique(samples$dataset))), ]
previous_dataset = ""
results = vector("list", nrow(samples))
for (i in seq_len(nrow(samples))) {
  sample_id = samples$sample_id[i]
  modality = samples$modality[i]
  dataset = samples$dataset[i]
  inputs = strsplit(samples$file_path[i], "|", fixed = TRUE)[[1]]
  if (!identical(dataset, previous_dataset)) {
    shared = new.env(parent = emptyenv())
    previous_dataset = dataset
    cat("ADAPTER", dataset, sum(samples$dataset == dataset), "\n")
  }
  adapter = get(paste0("adapt_", dataset), mode = "function")
  if (dataset == "GSE223499" && identical(inputs, "EXCLUDED_INPUT_MISMATCH")) {
    cat("EXCLUDED_INPUT_MISMATCH", dataset, sample_id, "\n")
    results[[i]] = data.frame(
      samples[i, c(names(samples)[1:9], "patient_relation_unverified")],
      input_sample = "EXCLUDED_INPUT_MISMATCH",
      n_input = NA_integer_, n_qc = NA_integer_, n_singlet = NA_integer_,
      n_doublets = NA_integer_, doublet_method = NA_character_,
      n_vascular_stromal = NA_integer_, rds = NA_character_
    )
    next
  }
  sources = sub("::.*$", "", inputs)
  if (!all(file.exists(sources))) {
    stop("MISSING_QUANTIFICATION_INPUT: ", paste(sources[!file.exists(sources)], collapse = " | "))
  }
  input_dir = file.path(output_dir, "input", dataset)
  dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
  cat("\nSAMPLE", sample_id, modality, paste(inputs, collapse = " | "), "\n")
  parsed = adapter(inputs, sample_id, input_dir, shared)
  counts = parsed$counts
  feature_ids = parsed$ids
  feature_symbols = parsed$symbols
  rm(parsed)
  invalid_entries = sum(!is.finite(counts@x) | counts@x < 0)
  if (invalid_entries) {
    stop("NON_INTEGER_OR_INVALID_COUNTS: ", dataset, " ", sample_id, "; entries=", invalid_entries)
  }
  noninteger_entries = sum(counts@x != floor(counts@x))
  if (samples$allow_noninteger_counts[i]) {
    cat("CORRECTED_COUNTS", dataset, sample_id, "\n")
    if (noninteger_entries) {
      cat("WARNING NON_INTEGER_COUNTS", dataset, sample_id, "entries=", noninteger_entries, "\n")
    }
  } else if (noninteger_entries) {
    stop("NON_INTEGER_OR_INVALID_COUNTS: ", dataset, " ", sample_id,
         "; entries=", noninteger_entries)
  }
  feature_ids = sub("\\.[0-9]+$", "", feature_ids)
  feature_symbols[feature_symbols == "GUCY1B3"] = "GUCY1B1"
  feature_symbols[feature_symbols == "GUCY1A3"] = "GUCY1A1"
  id_match = match(feature_ids, names(target_symbols))
  feature_symbols[!is.na(id_match)] = unname(target_symbols[id_match[!is.na(id_match)]])
  for (symbol in unname(target_symbols)) {
    if (sum(feature_symbols == symbol) != 1L) {
      stop("TARGET_NOT_UNIQUELY_MAPPED: ", dataset, " ", sample_id, " ", symbol)
    }
    cat("ANCHOR", feature_ids[feature_symbols == symbol], symbol, "\n")
  }
  rownames(counts) = make.unique(feature_symbols)
  stopifnot(!anyDuplicated(colnames(counts)))
  n_input = ncol(counts)
  obj = CreateSeuratObject(counts = counts)
  obj[["percent.mt"]] = PercentageFeatureSet(obj, pattern = "^MT-")
  qc = obj[[]]
  if (dataset == "GSE223499" && identical(Sys.getenv("S13_INPUT_QC_SUMMARY"), "1")) {
    print(summary(qc[, c("nFeature_RNA", "nCount_RNA")]))
    stopifnot(all(is.finite(qc$nCount_RNA)), all(qc$nCount_RNA >= qc$nFeature_RNA))
  }
  if (modality == "scRNA-seq") {
    qc_keep = with(qc, nFeature_RNA >= 200 & nFeature_RNA <= 6000 &
                     nCount_RNA < 30000 & percent.mt < 20)
  } else {
    qc_keep = with(qc, nFeature_RNA >= 200 & nFeature_RNA <= 6000 & percent.mt < 5)
  }
  obj = subset(obj, cells = rownames(qc)[qc_keep])
  n_qc = ncol(obj)
  cat("QC input_features", nrow(counts), "input_cells", n_input, "retained", n_qc, "\n")
  rm(counts, qc)

  doublet_method = "scDblFinder"
  if (dataset == "GSE357868") {
    stopifnot(isTRUE(as.logical(samples$author_doublets_present[i])))
    doublet_method = "AUTHOR_DOUBLETS_PRESENT"
    cat(doublet_method, sample_id, "\n")
  } else {
    set.seed(20261120)
    sce = scDblFinder(SingleCellExperiment(assays = list(counts = LayerData(obj, layer = "counts"))))
    stopifnot(identical(colnames(sce), colnames(obj)), !anyNA(sce$scDblFinder.class))
    obj = subset(obj, cells = colnames(sce)[sce$scDblFinder.class == "singlet"])
    rm(sce)
  }
  n_singlet = ncol(obj)
  cat("DOUBLETS singlet", n_singlet, "removed", n_qc - n_singlet, "\n")
  gc()

  # 保留原始全基因文库深度，两个目标基因不参与特征选择或聚类。
  annotation_features = rownames(obj)[!grepl("^GUCY1[AB][13]($|\\.)", rownames(obj))]
  obj = NormalizeData(obj, scale.factor = 1e4)
  annotation_assay = FindVariableFeatures(
    subset(obj[["RNA"]], features = annotation_features), nfeatures = 2000
  )
  VariableFeatures(obj) = VariableFeatures(annotation_assay)
  rm(annotation_assay)
  obj = ScaleData(obj)
  obj = RunPCA(obj, npcs = 30)
  obj = FindNeighbors(obj, dims = 1:20)
  obj = FindClusters(obj, resolution = 0.5, random.seed = 20261120)
  stopifnot(length(VariableFeatures(obj)) == 2000L, ncol(Embeddings(obj, "pca")) == 30L)
  cat("WHOLE_SAMPLE clusters", nlevels(Idents(obj)), "\n")

  broad_present = intersect(broad_markers, rownames(obj))
  cat("BROAD_MARKERS present", paste(broad_present, collapse = ","), "\n")
  stopifnot(length(broad_present) > 0L)
  broad_data = LayerData(obj, layer = "data")[broad_present, , drop = FALSE]
  whole_clusters = split(colnames(obj), Idents(obj))
  broad_keep = vapply(whole_clusters, function(cells) {
    data = broad_data[, cells, drop = FALSE]
    any(Matrix::rowMeans(data) > 0.25 | Matrix::rowMeans(data > 0) > 0.15)
  }, logical(1))
  vascular = subset(obj, cells = unlist(whole_clusters[broad_keep], use.names = FALSE))
  n_vascular = ncol(vascular)
  cat("BROAD_GATE clusters", sum(broad_keep), "cells", n_vascular, "\n")
  rm(obj, broad_data, whole_clusters)

  # 保留宽门细胞的原始计数与全样本文库深度，供联合图谱使用。
  metadata = S4Vectors::DataFrame(vascular[[]], row.names = colnames(vascular))
  for (field in c(names(samples)[1:9], "patient_relation_unverified")) {
    metadata[[field]] = rep(samples[[field]][i], n_vascular)
  }
  if (samples$allow_noninteger_counts[i]) metadata$counts_layer = rep("corrected", n_vascular)
  metadata$barcode = colnames(vascular)
  metadata$whole_sample_cluster = as.character(Idents(vascular))
  counts = LayerData(vascular, layer = "counts")
  cell_id = paste(samples$dataset[i], sample_id, colnames(counts), sep = ":")
  colnames(counts) = cell_id
  rownames(metadata) = cell_id
  sce = SingleCellExperiment(assays = list(counts = counts), colData = metadata)
  stopifnot(ncol(sce) == n_vascular, nrow(sce) == nrow(vascular),
            identical(colnames(sce), rownames(colData(sce))))
  rds = file.path(output_dir, paste0(samples$dataset[i], "_", sample_id, ".rds"))
  saveRDS(sce, rds)
  rm(sce, counts, vascular)
  gc()
  saved = readRDS(rds)
  stopifnot(ncol(saved) == n_vascular, file.info(rds)$size > 0)
  cat("RDS", rds, nrow(saved), ncol(saved), file.info(rds)$size, "bytes\n")
  rm(saved)

  results[[i]] = data.frame(
    samples[i, c(names(samples)[1:9], "patient_relation_unverified")],
    input_sample = paste(basename(inputs), collapse = "|"),
    n_input = n_input,
    n_qc = n_qc,
    n_singlet = n_singlet,
    n_doublets = n_qc - n_singlet,
    doublet_method = doublet_method,
    n_vascular_stromal = n_vascular,
    rds = basename(rds)
  )
  if (all(samples$allow_noninteger_counts)) results[[i]]$counts_layer = "corrected"
}

qc_path = file.path(output_dir, "qc_table.tsv")
write.table(do.call(rbind, results), qc_path, sep = "\t", row.names = FALSE, quote = FALSE)
stopifnot(nrow(read.delim(qc_path)) == nrow(samples), file.info(qc_path)$size > 0)
cat("QC_TABLE", qc_path, file.info(qc_path)$size, "bytes\n")
