args = commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3L)
manifest = read.delim(args[[1]], colClasses = "character")
download = do.call(rbind, lapply(strsplit(args[[2]], ",", fixed = TRUE)[[1]], function(path) {
  read.delim(path, colClasses = "character")[, c("accession", "file_name", "expected_bytes")]
}))
stopifnot(!anyDuplicated(download[c("accession", "file_name")]))
output_dir = args[[3]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
pilot = "--pilot" %in% args
datasets = setdiff(args[-(1:3)], "--pilot")
if (length(datasets)) manifest = manifest[manifest$dataset %in% datasets, ]
if (pilot) manifest = manifest[!duplicated(manifest$dataset), ]
python = path.expand("~/anaconda3/bin/python")
reader = "04_analysis/S13/cluster/s04_spatial_counts.py"
cat(R.version.string, "\n")
for (pkg in c("Seurat", "Matrix", "RANN", "data.table")) {
  cat(pkg, as.character(packageVersion(pkg)), "\n")
}

tumor_core = c("EPCAM", "KRT8", "KRT18")
tumor_specific = list(Melanoma = c("MLANA", "PMEL", "SOX10", "TYRP1"),
                      Lung = c("NKX2-1", "SFTPC"), LUAD = c("NKX2-1", "SFTPC"),
                      NSCLC = c("NKX2-1", "SFTPC"), Lung_unspecified = c("NKX2-1", "SFTPC"),
                      Breast = c("GATA3", "ERBB2"), RCC = c("CA9", "CDH1", "KRT20"),
                      Thyroid = c("TG", "TPO"), CRC = c("CDX2", "KRT20"),
                      SCLC = c("ASCL1", "SYP"))
vascular = c("PDGFRB", "RGS5", "NOTCH3")
slices = parallel::mclapply(seq_len(nrow(manifest)), function(i) {
  domain_rows = list()
  sample = manifest[i, ]
  dataset = sample$dataset
  id = sample$sample_id
  platform = sample$modality
  cat("SLICE", dataset, id, platform, "\n")
  specific_markers = if (is.na(sample$histology)) NULL else tumor_specific[[sample$histology]]
  tumor_markers = c(tumor_core, specific_markers)
  panel_status = if (length(specific_markers)) NA_character_ else "HISTOLOGY_PANEL_FALLBACK"
  fields = strsplit(strsplit(sample$file_path, "|", fixed = TRUE)[[1]], "::", fixed = TRUE)
  archive = fields[[1]][1]
  members = vapply(fields, `[`, "", 2L)
  stopifnot(length(members) == 2L)
  source_rows = download[download$accession == dataset, ]
  direct_files = platform == "Slide-seq" && all(members %in% source_rows$file_name)
  if (direct_files) {
    input = file.path(dirname(archive), members)
    size_keys = members
    observed_bytes = file.info(input)$size
  } else {
    size_keys = basename(archive)
    observed_bytes = file.info(archive)$size
  }
  nominal_bytes = as.numeric(source_rows$expected_bytes[match(size_keys, source_rows$file_name)])
  record = data.frame(dataset, sample_id = id, platform,
                      archive = if (direct_files) paste(input, collapse = "|") else archive,
                      expected_bytes = paste(nominal_bytes, collapse = "|"),
                      observed_bytes = paste(observed_bytes, collapse = "|"), status = NA_character_,
                      reason = NA_character_, panel_status,
                      tumor_markers_detectable = NA_character_,
                      vascular_markers_detectable = NA_character_)
  if (anyNA(observed_bytes) || anyNA(nominal_bytes) || any(observed_bytes != nominal_bytes)) {
    record$status = "NO_QUALIFYING_INPUT"
    record$reason = if (anyNA(observed_bytes)) "INPUT_MISSING" else "INPUT_SIZE_MISMATCH"
    return(list(status = record))
  }
  sample_dir = file.path(output_dir, "input", dataset, id)
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)
  if (!direct_files) {
    input = file.path(sample_dir, members)
    if (!all(file.exists(input)) &&
        (untar(archive, files = members, exdir = sample_dir) != 0L || !all(file.exists(input)))) {
      record$status = "NO_QUALIFYING_INPUT"
      record$reason = "ARCHIVE_MEMBERS_UNAVAILABLE"
      return(list(status = record))
    }
  }
  if (platform == "Visium") {
    positions = input[2]
    if (dataset == "GSE179572") {
      spatial_members = untar(positions, list = TRUE)
      position_member = grep("(^|/)tissue_positions(_list)?[.]csv$", spatial_members, value = TRUE)
      stopifnot(length(position_member) == 1L)
      position_path = file.path(sample_dir, position_member)
      if (!file.exists(position_path)) {
        stopifnot(untar(positions, files = position_member, exdir = sample_dir) == 0L)
      }
      positions = position_path
    }
    layout = read.csv(positions, header = FALSE, colClasses = "character")
    stopifnot(ncol(layout) == 6L)
    if (layout[1, 1] == "barcode") layout = layout[-1, ]
    layout = layout[layout[[2]] == "1", ]
    coordinates = data.frame(barcode = layout[[1]], x = as.numeric(layout[[6]]),
                             y = as.numeric(layout[[5]]))
  } else {
    coords_path = tempfile(tmpdir = sample_dir)
    status = system2("gzip", c("-cd", shQuote(input[2])), stdout = coords_path)
    stopifnot(status == 0L)
    layout = read.csv(coords_path, check.names = FALSE)
    unlink(coords_path)
    names(layout) = tolower(names(layout))
    barcode_col = intersect(names(layout), c("barcode", "barcodes", "bead", "bead_barcode"))
    if (!length(barcode_col) && names(layout)[1] %in% c("v1", "")) barcode_col = names(layout)[1]
    x_col = intersect(names(layout), c("x", "xcoord", "x_coord", "xcoord_um", "x_um"))
    y_col = intersect(names(layout), c("y", "ycoord", "y_coord", "ycoord_um", "y_um"))
    if (length(barcode_col) != 1L || length(x_col) != 1L || length(y_col) != 1L) {
      stop("SPATIAL_COORDINATE_SCHEMA_REQUIRED: ", dataset, " ", id, " ", paste(names(layout), collapse = ","))
    }
    coordinates = data.frame(barcode = as.character(layout[[match(barcode_col, names(layout))]]),
                             x = layout[[x_col]], y = layout[[y_col]])
  }

  # Read all-feature depth and only the rows used for scoring.
  extracted = tempfile(tmpdir = sample_dir)
  aliases = c("ENSG00000061918", "GUCY1B3", "TTF1")
  stopifnot(system2(python, shQuote(c(reader, platform, input[1], extracted,
                                    unique(c(tumor_markers, vascular, "GUCY1B1", aliases))))) == 0L)
  tab = data.table::fread(extracted, header = TRUE, sep = "\t", data.table = FALSE, check.names = FALSE)
  unlink(extracted)
  barcodes = names(tab)[-1]
  if (dataset == "GSE223501") barcodes = sub("[.]1$", "-1", barcodes)
  stopifnot(!anyDuplicated(coordinates$barcode), !anyDuplicated(barcodes))
  use = which(barcodes %in% coordinates$barcode)
  stopifnot(length(use) >= 7L)
  xy = coordinates[match(barcodes[use], coordinates$barcode), ]
  stopifnot(all(is.finite(xy$x)), all(is.finite(xy$y)))
  selected = as.matrix(tab[, 1L + use, drop = FALSE])
  depth = selected[1, ]
  counts = selected[-1, , drop = FALSE]
  symbols = tab[[1]][-1]
  if (!"GUCY1B1" %in% symbols) symbols[symbols %in% aliases[1:2]] = "GUCY1B1"
  if (!"NKX2-1" %in% symbols) symbols[symbols == "TTF1"] = "NKX2-1"
  gene = which(symbols == "GUCY1B1")
  tumor_rows = which(symbols %in% tumor_markers)
  vascular_rows = which(symbols %in% vascular)
  record$tumor_markers_detectable = paste(symbols[tumor_rows], collapse = ",")
  record$vascular_markers_detectable = paste(symbols[vascular_rows], collapse = ",")
  if (length(gene) != 1L || !length(tumor_rows) || !length(vascular_rows)) {
    record$status = "NO_QUALIFYING_INPUT"
    record$reason = paste("SPATIAL_FEATURES_UNAVAILABLE", length(gene),
                          length(tumor_rows), length(vascular_rows))
    return(list(status = record))
  }

  # The residual row restores the full denominator for Seurat LogNormalize.
  other_counts = depth - colSums(counts)
  stopifnot(all(is.finite(depth)), all(depth > 0), all(other_counts >= 0))
  normalized = Seurat::NormalizeData(
    Matrix::Matrix(rbind(counts, other_counts), sparse = TRUE),
    normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE
  )
  tumor_score = as.numeric(scale(Matrix::colMeans(normalized[tumor_rows, , drop = FALSE])))
  vascular_score = as.numeric(scale(Matrix::colMeans(normalized[vascular_rows, , drop = FALSE])))
  if (any(!is.finite(tumor_score)) || any(!is.finite(vascular_score))) {
    record$status = "NO_QUALIFYING_INPUT"
    record$reason = "SPATIAL_MODULE_Z_SCORE_UNDEFINED"
    return(list(status = record))
  }
  mask = tumor_score >= quantile(tumor_score, 0.667)
  rich = vascular_score >= quantile(vascular_score, 0.75)
  z = as.numeric(normalized[gene, ])
  neighbours = RANN::nn2(as.matrix(xy[c("x", "y")]), k = 7L)$nn.idx
  pairs = t(vapply(seq_len(nrow(neighbours)), function(j) {
    as.integer(head(neighbours[j, neighbours[j, ] != j], 6L))
  }, integer(6L)))
  rim = !mask & (rowSums(matrix(mask[pairs], ncol = 6L)) > 0L |
                   seq_along(mask) %in% pairs[mask, , drop = FALSE])
  boundary = mask & (rowSums(matrix(!mask[pairs], ncol = 6L)) > 0L |
                       seq_along(mask) %in% pairs[!mask, , drop = FALSE])
  core = mask & !boundary & rowSums(matrix(boundary[pairs], ncol = 6L)) == 0L &
    !(seq_along(mask) %in% pairs[boundary, , drop = FALSE])
  spots = data.frame(
    dataset, sample_id = id, xy, tumor_score, vascular_score, tumor_mask = mask,
    tumor_rim = rim, tumor_core = core, vascular_enriched = rich, gucy1b1_data = z
  )
  domains = list(tumor_mask = mask, tumor_rim = rim, tumor_core = core, vascular_enriched = rich)
  for (name in names(domains)) {
    keep = domains[[name]]
    domain_rows[[length(domain_rows) + 1L]] = data.frame(
      dataset, sample_id = id, platform, tissue_site = sample$tissue_site,
      histology = sample$histology, panel_status, domain = name, n_spots = sum(keep),
      n_gucy1b1_positive = sum(z[keep] > 0), detection_rate = if (any(keep)) mean(z[keep] > 0) else NA_real_,
      mean_gucy1b1_data = if (any(keep)) mean(z[keep]) else NA_real_
    )
  }
  record$status = "DESCRIPTIVE_ONLY"
  record$reason = NA_character_
  list(status = record, spots = spots, domains = do.call(rbind, domain_rows))
}, mc.cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")),
   mc.preschedule = FALSE)

failed = vapply(slices, function(slice) is.null(slice) || inherits(slice, "try-error"), logical(1))
if (any(failed)) {
  stop("SPATIAL_SLICE_EXECUTION_FAILED: ", paste(manifest$sample_id[failed], collapse = ", "),
       "\n", paste(unlist(slices[failed]), collapse = "\n"))
}
status_rows = lapply(slices, "[[", "status")
spot_rows = Filter(Negate(is.null), lapply(slices, "[[", "spots"))
domain_rows = Filter(Negate(is.null), lapply(slices, "[[", "domains"))
domain_summary = list()
if (length(domain_rows)) {
  domains = do.call(rbind, domain_rows)
  for (rows in split(domains, list(domains$dataset, domains$domain), drop = TRUE)) {
    nonempty = rows$n_spots > 0L
    spots = sum(rows$n_spots)
    positive = sum(rows$n_gucy1b1_positive)
    domain_summary[[length(domain_summary) + 1L]] = data.frame(
      dataset = rows$dataset[1], platform = rows$platform[1], domain = rows$domain[1],
      n_slices = nrow(rows), n_nonempty_slices = sum(nonempty), n_spots = spots,
      n_gucy1b1_positive = positive, pooled_detection_rate = if (spots) positive / spots else NA_real_,
      pooled_mean_gucy1b1_data = if (spots) weighted.mean(
        rows$mean_gucy1b1_data[nonempty], rows$n_spots[nonempty]) else NA_real_
    )
  }
}
outputs = list(spatial_status.tsv = status_rows, spatial_spots.tsv = spot_rows,
               spatial_domain_readouts.tsv = domain_rows, spatial_domain_summary.tsv = domain_summary)
for (name in names(outputs)) {
  if (!length(outputs[[name]])) next
  tab = do.call(rbind, outputs[[name]])
  path = file.path(output_dir, name)
  write.table(tab, path, sep = "\t", quote = FALSE, row.names = FALSE)
  saved = read.delim(path)
  stopifnot(identical(dim(saved), dim(tab)), file.info(path)$size > 0)
  cat("READBACK", path, nrow(saved), ncol(saved), file.info(path)$size, "bytes\n")
  if (name == "spatial_status.tsv") {
    print(table(tab$dataset, tab$status))
    excluded = tab$status != "DESCRIPTIVE_ONLY"
    if (any(excluded)) print(tab[excluded, ], row.names = FALSE)
  }
}
