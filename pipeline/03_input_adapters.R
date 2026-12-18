archive_inputs = function(inputs, output_dir) {
  fields = strsplit(inputs, "::", fixed = TRUE)
  stopifnot(all(lengths(fields) == 2L))
  archive = unique(vapply(fields, `[`, "", 1L))
  members = vapply(fields, `[`, "", 2L)
  stopifnot(length(archive) == 1L, file.exists(archive))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(untar(archive, files = members, exdir = output_dir) == 0L)
  file.path(output_dir, members)
}

read_triplet = function(inputs) {
  paths = lapply(c("matrix.*mtx", "features|genes", "barcodes"), function(pattern) {
    inputs[grepl(pattern, basename(inputs), ignore.case = TRUE)]
  })
  stopifnot(all(lengths(paths) == 1L))
  features = read.delim(paths[[2]], header = FALSE, colClasses = "character")
  barcode_conn = gzfile(paths[[3]])
  barcodes = readLines(barcode_conn)
  close(barcode_conn)
  matrix_conn = gzfile(paths[[1]])
  counts = as(Matrix::readMM(matrix_conn), "CsparseMatrix")
  stopifnot(nrow(counts) == nrow(features), ncol(counts) == length(barcodes))
  colnames(counts) = barcodes
  list(counts = counts, ids = features[[1]], symbols = features[[min(ncol(features), 2L)]])
}

adapt_GSE186344 = function(inputs, sample_id, output_dir, shared) read_triplet(inputs)
adapt_GSE188545 = function(inputs, sample_id, output_dir, shared) read_triplet(inputs)
adapt_GSE291804 = function(inputs, sample_id, output_dir, shared) read_triplet(inputs)
adapt_GSE200218 = function(inputs, sample_id, output_dir, shared) read_triplet(inputs)
adapt_GSE223499 = function(inputs, sample_id, output_dir, shared) {
  h5 = inputs[grepl("_sn_raw_feature_bc_matrix[.]h5$", inputs)]
  csv = inputs[grepl("_sn_counts[.]csv[.]gz$", inputs)]
  if (length(h5)) {
    stopifnot(length(h5) == 1L)
    exported = tempfile("GSE223499_")
    dir.create(exported)
    on.exit(unlink(exported, recursive = TRUE), add = TRUE)
    script = "04_analysis/S13/cluster/s01_GSE223499_h5.py"
    python = file.path(Sys.getenv("HOME"), "anaconda3/envs/ivdd-scvi/bin/python")
    stopifnot(system2(python, shQuote(c(script, h5, exported))) == 0L)
    features = read.delim(file.path(exported, "features"), header = FALSE,
                          colClasses = "character", quote = "", comment.char = "")
    barcodes = readLines(file.path(exported, "barcodes"))
    p = readBin(file.path(exported, "p"), integer(), length(barcodes) + 1L, endian = "little")
    nnz = tail(p, 1L)
    i = readBin(file.path(exported, "i"), integer(), nnz, endian = "little")
    x = readBin(file.path(exported, "x"), numeric(), nnz, endian = "little")
    counts = Matrix::sparseMatrix(i = i, p = p, x = x, index1 = FALSE,
                                  dims = c(nrow(features), length(barcodes)),
                                  dimnames = list(NULL, barcodes))
    gex = features[[3]] == "Gene Expression"
    stopifnot(any(gex), !anyDuplicated(barcodes), all(nzchar(barcodes)))
    if (!all(gex)) counts = counts[gex, , drop = FALSE]
    return(list(counts = counts, ids = features[[1]][gex], symbols = features[[2]][gex]))
  }
  if (!length(csv)) return(read_triplet(inputs))
  stopifnot(length(csv) == 1L)
  tab = data.table::fread(cmd = paste("gzip -dc", shQuote(csv)),
                         data.table = FALSE, check.names = FALSE)
  stopifnot(ncol(tab) > 1L, !anyDuplicated(names(tab)[-1L]),
            all(nzchar(names(tab)[-1L])), all(vapply(tab[-1L], is.numeric, logical(1))))
  feature = as.character(tab[[1L]])
  stopifnot(all(nzchar(feature)), !anyNA(feature), !anyDuplicated(feature))
  counts = Matrix::Matrix(as.matrix(tab[-1L]), sparse = TRUE)
  cat("COUNTS_INPUT CSV", csv, "features", nrow(counts), "barcodes", ncol(counts), "\n")
  list(counts = counts, ids = feature, symbols = feature)
}
adapt_GSE256490 = function(inputs, sample_id, output_dir, shared) read_triplet(inputs)
adapt_GSE140393 = function(inputs, sample_id, output_dir, shared) read_triplet(inputs)
adapt_GSE234832 = function(inputs, sample_id, output_dir, shared) {
  read_triplet(archive_inputs(inputs, output_dir))
}
adapt_GSE248388 = function(inputs, sample_id, output_dir, shared) {
  read_triplet(archive_inputs(inputs, output_dir))
}
adapt_GSE254379 = function(inputs, sample_id, output_dir, shared) {
  read_triplet(archive_inputs(inputs, output_dir))
}
adapt_GSE202371 = function(inputs, sample_id, output_dir, shared) {
  paths = archive_inputs(inputs, output_dir)
  counts_path = paths[grepl("counts.tsv.gz", paths, fixed = TRUE)]
  tab = data.table::fread(cmd = paste("gzip -dc", shQuote(counts_path)),
                         data.table = FALSE, check.names = FALSE)
  meta = read.delim(paths[grepl("cellname.list.txt.gz", paths, fixed = TRUE)],
                    colClasses = "character")
  indices = match(names(tab)[-1L], meta$CellIndex)
  stopifnot(!anyNA(indices), !anyDuplicated(meta$CellIndex))
  counts = Matrix::Matrix(as.matrix(tab[-1L]), sparse = TRUE)
  colnames(counts) = meta$CellName[indices]
  list(counts = counts, ids = tab[[1]], symbols = tab[[1]])
}

slice_counts = function(counts, cells, features = rownames(counts), ids = features) {
  stopifnot(length(cells) > 0L, length(features) == nrow(counts), length(ids) == nrow(counts))
  list(counts = as(counts[, cells, drop = FALSE], "CsparseMatrix"), ids = ids, symbols = features)
}

adapt_GSE131907 = function(inputs, sample_id, output_dir, shared) {
  if (is.null(shared$counts)) {
    input_rds = inputs[grepl("\\.rds", inputs, ignore.case = TRUE)]
    inner_rds = file.path(output_dir, "GSE131907_Lung_Cancer_raw_UMI_matrix.rds")
    if (!file.exists(inner_rds)) {
      temp_rds = paste0(inner_rds, ".part")
      stopifnot(system2("gzip", c("-dc", shQuote(input_rds)), stdout = temp_rds) == 0L)
      stopifnot(file.rename(temp_rds, inner_rds))
    }
    shared$counts = readRDS(inner_rds)
    shared$meta = read.delim(inputs[grepl("annotation", inputs)], colClasses = "character")
    stopifnot(!anyDuplicated(shared$meta$Index))
  }
  cells = shared$meta$Index[shared$meta$Sample == sample_id]
  stopifnot(length(cells) > 0L, all(cells %in% colnames(shared$counts)))
  selected = shared$counts[, cells, drop = FALSE]
  counts = Matrix::Matrix(as.matrix(selected), sparse = TRUE)
  list(counts = counts, ids = rownames(selected), symbols = rownames(selected))
}
adapt_GSE328575 = function(inputs, sample_id, output_dir, shared) {
  if (is.null(shared$object)) shared$object = readRDS(inputs)
  object = shared$object
  cells = which(object$Sample == sample_id)
  features = SummarizedExperiment::rowData(object)
  slice_counts(SummarizedExperiment::assay(object, "counts"), cells,
               rownames(object), features$ID)
}
adapt_GSE324453 = function(inputs, sample_id, output_dir, shared) {
  if (is.null(shared$object)) shared$object = readRDS(inputs)
  object = shared$object
  counts = SeuratObject::LayerData(object, assay = "RNA", layer = "counts")
  metadata = object[[]]
  sample_field = if ("sample_id" %in% names(metadata)) "sample_id" else "sampleDemuxIDstrict"
  stopifnot(sample_field %in% names(metadata))
  cells = rownames(metadata)[which(metadata[[sample_field]] == sample_id)]
  slice_counts(counts, cells)
}

stride_composition = function(object, output_dir) {
  info = object[[]]
  stopifnot(all(c("sample_id", "sample", "sample_type", "cell_type") %in% names(info)))
  annotations = info[, c("sample_id", "sample", "sample_type", "cell_type")]
  names(annotations)[1] = "object_sample_id"
  # Exact STRIDE_BM sample labels, if the object carries an explicit crosswalk.
  stride_fields = names(info)[vapply(info, function(x) {
    is.atomic(x) && any(grepl("^STRIDE_BM", x))
  }, logical(1))]
  if (length(stride_fields) > 1L) {
    stop("STRIDE_BM_MAP_AMBIGUOUS fields=", paste(stride_fields, collapse = ","))
  }
  annotations$stride_bm_id = if (length(stride_fields)) {
    labels = as.character(info[[stride_fields]])
    labels[!grepl("^STRIDE_BM", labels)] = ""
    labels
  } else rep("", nrow(info))
  annotations$adjacent_normal = grepl("adjacent[ _-]+normal|normal[ _-]+adjacent",
                                      paste(annotations$sample, annotations$sample_type), ignore.case = TRUE)
  annotations$glioma = grepl("glioma|glioblastoma",
                             paste(annotations$sample, annotations$sample_type, annotations$cell_type),
                             ignore.case = TRUE)
  composition = aggregate(list(n_cells = rep(1L, nrow(info))), annotations, sum)
  write.table(composition, file.path(output_dir, "GSE357868_metadata_composition.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("STRIDE_METADATA", nrow(info), "cells", length(unique(info$sample_id)), "object_sample_ids",
      sum(annotations$adjacent_normal), "adjacent_normal_labeled_cells",
      sum(annotations$glioma), "glioma_labeled_cells\n")
  annotations
}
adapt_GSE357868 = function(inputs, sample_id, output_dir, shared) {
  if (is.null(shared$object)) {
    shared$object = readRDS(inputs)
    shared$annotations = stride_composition(shared$object, output_dir)
  }
  a = shared$annotations
  cells = which(a$object_sample_id == sample_id & !a$adjacent_normal & !a$glioma)
  if (!length(cells)) stop("OBJECT_SAMPLE_ID_NOT_FOUND: GSE357868 ", sample_id)
  slice_counts(SeuratObject::LayerData(shared$object, assay = "RNA", layer = "counts"), cells)
}

adapt_GSE243292 = function(inputs, sample_id, output_dir, shared) {
  h5ad = file.path(output_dir, sub("\\.gz$", "", basename(inputs)))
  if (!file.exists(h5ad)) {
    temp_h5ad = paste0(h5ad, ".part")
    stopifnot(system2("gzip", c("-dc", shQuote(inputs)), stdout = temp_h5ad) == 0L)
    stopifnot(file.rename(temp_h5ad, h5ad))
  }
  python = Sys.getenv("S13_H5AD_PYTHON", path.expand("~/anaconda3/envs/ivdd-scvi/bin/python"))
  script = file.path("04_analysis", "S13", "cluster", "s01_GSE243292_h5ad.py")
  prefix = file.path(output_dir, sub("^.*sample ", "normal_", sample_id))
  stopifnot(system2(python, shQuote(c(script, h5ad, sample_id, prefix))) == 0L)
  read_triplet(paste0(prefix, c("_matrix.mtx.gz", "_features.tsv.gz", "_barcodes.tsv.gz")))
}

write_stride_manifest = function(input, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  object = readRDS(input)
  a = stride_composition(object, output_dir)
  brm = unique(a[nzchar(a$stride_bm_id) & !a$adjacent_normal & !a$glioma,
                 c("object_sample_id", "stride_bm_id", "sample_type")])
  status = if (nrow(brm) == 7L && !anyDuplicated(brm$stride_bm_id) &&
                !anyDuplicated(brm$object_sample_id)) "MATCH" else "STRIDE_BM_MAP_REQUIRED"
  normal = unique(a$object_sample_id[a$adjacent_normal & !a$glioma])
  status_table = data.frame(
    criterion = c("a_tissue_labels", "b_independent_donors_or_pairing",
                  "c_pericyte_denominators", "d_R4_testability"),
    status = c(if (length(normal) && status == "MATCH") "LABELED" else "UNRESOLVED",
               "UNRESOLVED", "PENDING_S02", "PENDING_S03"),
    detail = c(paste(status, "STRIDE_BM_libraries", nrow(brm), "adjacent_normal_libraries", length(normal)),
               "Require source donor and pairing fields for adjacent normal",
               "Evaluate before target readouts", "Evaluate against R4 before target readouts")
  )
  write.table(status_table, file.path(output_dir, "GSE357868_T2sc_upgrade_check.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  if (status != "MATCH") {
    cat(status, "observed_object_sample_ids=", paste(unique(a$object_sample_id), collapse = ","), "\n")
    return(invisible(FALSE))
  }

  manifest = data.frame(
    dataset = "GSE357868", sample_id = brm$stride_bm_id, patient_id = brm$stride_bm_id,
    histology = brm$sample_type, tissue_site = "BrM", modality = "scRNA-seq",
    chemistry = NA_character_, sort_status = "unsorted", role = "primary",
    file_path = basename(input), patient_relation_unverified = FALSE
  )
  if (length(normal)) {
    manifest = rbind(manifest, data.frame(
      dataset = "GSE357868", sample_id = normal, patient_id = NA_character_,
      histology = NA_character_, tissue_site = "Adjacent_normal", modality = "scRNA-seq",
      chemistry = NA_character_, sort_status = "unsorted", role = "descriptive-only",
      file_path = basename(input), patient_relation_unverified = TRUE
    ))
  }
  write.table(manifest, file.path(output_dir, "GSE357868_manifest_rows.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(TRUE)
}
