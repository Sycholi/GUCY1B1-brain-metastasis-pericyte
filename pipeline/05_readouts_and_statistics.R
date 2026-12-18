args = commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L ||
            (length(args) == 5L && args[[5]] %in%
               c("--sensitivity-snrna", "--sensitivity-depth-only")) ||
            (length(args) == 6L && identical(args[[5]], "--precomputed")))
precomputed = length(args) == 6L
sensitivity = length(args) >= 5L
if (!precomputed) set.seed(20261120)
depth_only = sensitivity && identical(args[[5]], "--sensitivity-depth-only")
modalities = if (sensitivity) "snRNA-seq" else c("scRNA-seq", "snRNA-seq")
s01_dir = args[[1]]
s02_dir = args[[2]]
output_dir = args[[3]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
cat(R.version.string, "\n")
cat("WILCOXON_ENGINE exact conditional rank sums\n")

cell = read.delim(file.path(s02_dir, "cell_annotation.tsv"))
if (sensitivity && !precomputed) {
  depth_path = file.path(output_dir, "corrected_counts_depth.tsv")
  if (depth_only || !file.exists(depth_path)) {
    loadNamespace("Matrix")
    loadNamespace("SeuratObject")
    cat("Matrix", as.character(packageVersion("Matrix")),
        "SeuratObject", as.character(packageVersion("SeuratObject")), "\n")
    atlas = readRDS(file.path(s02_dir, "snRNA_atlas.rds"))
    corrected_cell = cell[cell$counts_layer == "corrected", ]
    atlas_metadata = atlas[[]]
    stopifnot(nrow(corrected_cell) > 0L,
              all(corrected_cell$cell_id %in% rownames(atlas_metadata)),
              "nCount_RNA" %in% names(atlas_metadata))
    rna = atlas[["RNA"]]
    count_layers = SeuratObject::Layers(rna, search = "^counts([.]|$)")
    stopifnot(length(count_layers) > 0L)
    depth_rows = list()
    for (layer in count_layers) {
      ids = intersect(SeuratObject::Cells(rna, layer = layer), corrected_cell$cell_id)
      if (!length(ids)) next
      counts = methods::as(SeuratObject::LayerData(rna, layer = layer, cells = ids),
                           "dgCMatrix")
      stopifnot(setequal(colnames(counts), ids), all(is.finite(counts@x)),
                all(counts@x >= 0))
      atlas_depth = atlas_metadata[colnames(counts), "nCount_RNA"]
      counts_depth = Matrix::colSums(counts)
      depth_rows[[layer]] = data.frame(
        cell_id = colnames(counts), nCount_RNA = atlas_depth, corrected_depth = counts_depth,
        corrected_delta = counts_depth - atlas_depth,
        corrected_relative_delta = (counts_depth - atlas_depth) / pmax(atlas_depth, 1),
        counts_source = "CORRECTED_COUNTS")
    }
    depth = do.call(rbind, depth_rows)
    stopifnot(!anyDuplicated(depth$cell_id), setequal(corrected_cell$cell_id, depth$cell_id))
    original_delta = abs(depth$corrected_depth - depth$nCount_RNA) /
      pmax(depth$nCount_RNA, 1)
    if (any(!is.finite(original_delta) | original_delta > 1e-6)) {
      stop("CORRECTED_COUNTS_ORIGINAL_DEPTH_MISMATCH: ",
           sum(!is.finite(original_delta) | original_delta > 1e-6), " nuclei")
    }
    write.table(depth, depth_path, sep = "\t", row.names = FALSE, quote = FALSE)
    saved = read.delim(depth_path)
    stopifnot(identical(dim(saved), dim(depth)), file.info(depth_path)$size > 0)
    cat("CORRECTED_COUNTS FRACTIONAL_BINOMIAL\n")
    cat("READBACK", depth_path, nrow(saved), ncol(saved), file.info(depth_path)$size, "bytes\n")
    print(quantile(depth$corrected_delta))
    print(quantile(depth$corrected_relative_delta))
    rm(atlas, rna, counts, depth_rows)
  } else {
    depth = read.delim(depth_path)
  }
}

peri = cell[cell$mural_identity == "Pericyte", , drop = FALSE]
stopifnot(!anyNA(peri$program_state),
          all(peri$gucy1b1_umi >= 0 & peri$gucy1a1_umi >= 0),
          all(peri$gucy1b1_umi + peri$gucy1a1_umi <= peri$cell_umi))
if (precomputed) {
  thinned_path = file.path(output_dir, "pericyte_depth_matched.tsv")
  thinned = read.delim(thinned_path)
  stopifnot(!anyDuplicated(peri$cell_id), !anyDuplicated(thinned$cell_id),
            setequal(peri$cell_id, thinned$cell_id))
  thinned = thinned[match(peri$cell_id, thinned$cell_id), , drop = FALSE]
  for (field in c("dataset", "sample_id", "counts_layer", "gucy1b1_umi", "gucy1a1_umi")) {
    stopifnot(isTRUE(all.equal(thinned[[field]], peri[[field]])))
  }
  stopifnot(identical(thinned$counts_source,
                      ifelse(peri$counts_layer == "corrected", "CORRECTED_COUNTS", "RAW_COUNTS")),
            is.logical(thinned$depth_eligible), !anyNA(thinned$depth_eligible))
  for (field in c("gucy1b1_thinned", "gucy1a1_thinned")) {
    counts = thinned[[field]]
    kept = counts[thinned$depth_eligible]
    stopifnot(all(is.finite(kept) & kept >= 0 & kept == floor(kept)),
              all(is.na(counts[!thinned$depth_eligible])))
  }
  peri[, c("depth_eligible", "gucy1b1_thinned", "gucy1a1_thinned")] =
    thinned[, c("depth_eligible", "gucy1b1_thinned", "gucy1a1_thinned")]
  cat("CORRECTED_COUNTS PRECOMPUTED", thinned_path, nrow(thinned), ncol(thinned),
      file.info(thinned_path)$size, "bytes\n")
} else {
  peri$depth_eligible = rep(FALSE, nrow(peri))
  peri$gucy1b1_thinned = rep(NA_integer_, nrow(peri))
  peri$gucy1a1_thinned = rep(NA_integer_, nrow(peri))
  thinning_depth = peri$cell_umi
  size_b = peri$gucy1b1_umi
  size_a = peri$gucy1a1_umi
  if (sensitivity) {
    corrected_peri = peri$counts_layer == "corrected"
    depth_index = match(peri$cell_id[corrected_peri], depth$cell_id)
    stopifnot(!anyNA(depth_index))
    stopifnot(all(depth$counts_source == "CORRECTED_COUNTS"))
    thinning_depth[corrected_peri] = depth$corrected_depth[depth_index]
  }
  for (modality in modalities) {
    target = if (modality == "scRNA-seq") 2000L else 1500L
    keep = which(peri$modality == modality & thinning_depth >= target)
    probability = target / thinning_depth[keep]
    raw = if (sensitivity) !corrected_peri[keep] else rep(TRUE, length(keep))
    stopifnot(all(size_b[keep][raw] == floor(size_b[keep][raw])),
              all(size_a[keep][raw] == floor(size_a[keep][raw])))
    peri$depth_eligible[keep] = TRUE
    peri$gucy1b1_thinned[keep] = rbinom(length(keep), floor(size_b[keep]), probability)
    peri$gucy1a1_thinned[keep] = rbinom(length(keep), floor(size_a[keep]), probability)
    fraction_b = size_b[keep] - floor(size_b[keep])
    fraction_a = size_a[keep] - floor(size_a[keep])
    fractional_b = which(fraction_b > 0)
    fractional_a = which(fraction_a > 0)
    peri$gucy1b1_thinned[keep[fractional_b]] =
      peri$gucy1b1_thinned[keep[fractional_b]] +
      rbinom(length(fractional_b), 1, fraction_b[fractional_b] * probability[fractional_b])
    peri$gucy1a1_thinned[keep[fractional_a]] =
      peri$gucy1a1_thinned[keep[fractional_a]] +
      rbinom(length(fractional_a), 1, fraction_a[fractional_a] * probability[fractional_a])
  }
  if (sensitivity) {
    thinned = peri[, c("cell_id", "dataset", "sample_id", "counts_layer", "depth_eligible",
                      "gucy1b1_umi", "gucy1a1_umi", "gucy1b1_thinned", "gucy1a1_thinned")]
    thinned$counts_source = ifelse(corrected_peri, "CORRECTED_COUNTS", "RAW_COUNTS")
    thinned$cell_umi_for_thinning = thinning_depth
    thinned_path = file.path(output_dir, "pericyte_depth_matched.tsv")
    if (depth_only || !file.exists(thinned_path)) {
      write.table(thinned, thinned_path, sep = "\t", row.names = FALSE, quote = FALSE)
      saved = read.delim(thinned_path)
      stopifnot(identical(dim(saved), dim(thinned)), file.info(thinned_path)$size > 0)
      cat("READBACK", thinned_path, nrow(saved), ncol(saved), file.info(thinned_path)$size, "bytes\n")
    }
    if (depth_only) quit(save = "no")
  }
}


qc = read.delim(file.path(s01_dir, "qc_table.tsv"))
if (precomputed) {
  qc = qc[qc$modality == "snRNA-seq", , drop = FALSE]
  stopifnot(nrow(qc) == 77L, !any(qc$dataset == "GSE324453"))
  qc$counts_layer = "raw"
  corrected_qc = read.delim(args[[6]], colClasses = c(patient_id = "character"))
  corrected_qc = corrected_qc[corrected_qc$dataset == "GSE324453", , drop = FALSE]
  patient_map = read.delim(args[[4]], colClasses = "character")
  stopifnot(nrow(patient_map) == 28L, !anyDuplicated(patient_map$library_id),
            all(patient_map$dataset == "GSE324453" & patient_map$status == "MATCHED" &
                  patient_map$analysis_layer == "CORRECTED_COUNTS"),
            setequal(patient_map$library_id, corrected_qc$sample_id))
  corrected_qc$patient_id = patient_map$patient_id[match(corrected_qc$sample_id,
                                                       patient_map$library_id)]
  qc = rbind(qc[, names(corrected_qc), drop = FALSE], corrected_qc)
  manifest = as.data.frame(lapply(qc, as.character))
  cat("CORRECTED_COUNTS PATIENT_MAP", nrow(patient_map), "libraries",
      length(unique(corrected_qc$patient_id)), "patients\n")
} else {
  manifest = read.delim(args[[4]], colClasses = "character")
}
if (sensitivity) {
  corrected = qc$dataset == "GSE324453"
  stopifnot(all(qc$modality == "snRNA-seq"), sum(corrected) == 28L,
            identical(qc$counts_layer, ifelse(corrected, "corrected", "raw")))
  missing_patients = corrected & (is.na(qc$patient_id) | !nzchar(qc$patient_id))
  if (any(missing_patients)) {
    stop("SENSITIVITY_PATIENT_MAP_REQUIRED: GSE324453 missing patient_id for ",
         sum(missing_patients), " libraries")
  }
  stopifnot(length(unique(qc$patient_id[corrected])) == 26L,
            identical(sort(as.integer(table(qc$patient_id[corrected]))), c(rep(1L, 24), 2L, 2L)))
}
qc_key = paste(qc$dataset, qc$sample_id, sep = ":")
manifest_key = paste(manifest$dataset, manifest$sample_id, sep = ":")
stopifnot(!anyDuplicated(qc_key), !anyDuplicated(manifest_key))
indices = match(qc_key, manifest_key)
stopifnot(!anyNA(indices))
for (field in c("patient_id", "histology", "tissue_site", "modality")) {
  stopifnot(identical(as.character(qc[[field]]), manifest[[field]][indices]))
}
cell_key = paste(cell$dataset, cell$sample_id, sep = ":")
stopifnot(!anyDuplicated(cell$cell_id),
          all(cell_key %in% qc_key),
          identical(as.integer(table(factor(cell_key, levels = qc_key))),
                    as.integer(qc$n_vascular_stromal)))
patient_inference = !manifest$role[indices] %in% "descriptive-only"
if (any(!patient_inference)) {
  cat("LIBRARY_READOUT_ONLY", qc_key[!patient_inference], "\n")
}
qc$patient_key = paste(qc$modality, qc$dataset, qc$patient_id, qc$tissue_site, sep = ":")
peri_key = paste(peri$dataset, peri$sample_id, sep = ":")
program_states = c("classical_contractile", "proliferative", "interferon",
                   "matrix_remodeling", "mixed_unassigned")
readouts = list()
for (unit in c("sample", "patient", "patient_state")) {
  records = list()
  keys = if (unit == "sample") qc_key else qc$patient_key
  for (key in unique(keys[unit == "sample" | patient_inference])) {
    sample_group = qc[keys == key, , drop = FALSE]
    group = peri[peri_key %in% qc_key[keys == key], , drop = FALSE]
    states = if (unit == "patient_state") program_states else NA_character_
    for (state in states) {
      cells = if (is.na(state)) group else group[group$program_state == state, , drop = FALSE]
      n_raw = nrow(cells)
      kept = cells[cells$depth_eligible, , drop = FALSE]
      n_depth = nrow(kept)
      b_raw = cells$gucy1b1_umi > 0
      a_raw = cells$gucy1a1_umi > 0
      b_depth = kept$gucy1b1_thinned > 0
      a_depth = kept$gucy1a1_thinned > 0

      records[[length(records) + 1L]] = data.frame(
        sample_group[1, c("dataset", "patient_id", "histology", "tissue_site", "modality")],
        sample_id = if (unit == "sample") sample_group$sample_id else NA_character_,
        program_state = state,
        n_singlet = sum(sample_group$n_singlet),
        n_pericytes = n_raw,
        n_depth_eligible = n_depth,
        n_gucy1b1_raw_positive = sum(b_raw),
        n_gucy1b1_depth_positive = sum(b_depth),
        eligible_raw = n_raw >= 10L,
        eligible_depth = n_depth >= 10L,
        pericyte_fraction_of_singlets = n_raw / sum(sample_group$n_singlet),
        fraction_of_patient_pericytes = if (nrow(group)) n_raw / nrow(group) else NA_real_,
        depth_retained_fraction = if (n_raw) n_depth / n_raw else NA_real_,
        gucy1b1_raw_detection = if (n_raw >= 10L) mean(b_raw) else NA_real_,
        gucy1b1_depth_detection = if (n_depth >= 10L) mean(b_depth) else NA_real_,
        gucy1b1_positive_median_log_normalized =
          if (n_raw >= 10L && any(b_raw)) median(cells$gucy1b1_log_normalized[b_raw]) else NA_real_,
        gucy1a1_raw_detection = if (n_raw >= 10L) mean(a_raw) else NA_real_,
        gucy1a1_depth_detection = if (n_depth >= 10L) mean(a_depth) else NA_real_,
        double_positive_raw = if (n_raw >= 10L) mean(b_raw & a_raw) else NA_real_,
        double_positive_depth = if (n_depth >= 10L) mean(b_depth & a_depth) else NA_real_,
        gucy1a1_among_gucy1b1_positive_raw =
          if (n_raw >= 10L && any(b_raw)) mean(a_raw[b_raw]) else NA_real_,
        gucy1a1_among_gucy1b1_positive_depth =
          if (n_depth >= 10L && any(b_depth)) mean(a_depth[b_depth]) else NA_real_
      )
    }
  }
  readouts[[paste0(unit, "_readouts.tsv")]] = if (length(records)) do.call(rbind, records)
    else readouts[["sample_readouts.tsv"]][FALSE, ]
}

patient = readouts[["patient_readouts.tsv"]]
for (i in seq_len(nrow(patient))) {
  if (!patient$eligible_raw[i]) {
    cat("PATIENT_LT_10_PERICYTES", patient$patient_id[i], patient$n_pericytes[i], "\n")
  }
  retained = patient$depth_retained_fraction[i]
  if (!is.na(retained) && retained < 0.30) {
    cat("DEPTH_RETAINED_LT_30_PCT", patient$patient_id[i], retained, "\n")
  }
}

# Count equally likely patient-label assignments at every attainable rank sum.
# Doubled midranks preserve ties as integer indices in the permutation distribution.
exact_wilcoxon_p = function(x, y) {
  if (length(x) > length(y)) {
    swap = x
    x = y
    y = swap
  }
  ranks = as.integer(2 * rank(c(x, y), ties.method = "average"))
  n = length(x)
  observed = sum(ranks[seq_len(n)])
  expected = n * (length(ranks) + 1L)
  ranks = sort(ranks)
  max_sum = sum(tail(ranks, n))
  allocations = matrix(0, nrow = n + 1L, ncol = max_sum + 1L)
  allocations[1L, 1L] = 1
  for (i in seq_along(ranks)) {
    for (k in seq.int(min(i, n), 1L)) {
      max_previous = if (k == 1L) 0L else sum(ranks[seq.int(i - k + 1L, i - 1L)])
      source = seq_len(max_previous + 1L)
      dest = source + ranks[i]
      allocations[k + 1L, dest] = allocations[k + 1L, dest] + allocations[k, source]
    }
  }
  sums = 0:max_sum
  extreme = abs(sums - expected) >= abs(observed - expected)
  sum(allocations[n + 1L, extreme]) / sum(allocations[n + 1L, ])
}

# Each endpoint uses the patient table and its own qualified denominator.
endpoints = c("gucy1b1_depth_detection", "gucy1b1_raw_detection",
              "gucy1b1_positive_median_log_normalized")
comparisons = list()
patient_id = paste(patient$dataset, patient$patient_id, sep = ":")
brm = patient$tissue_site == "BrM"
primary = patient$tissue_site == "Primary"
sn = patient$modality == "snRNA-seq"
sc = patient$modality == "scRNA-seq"

# Cohort and tissue source are part of each contrast label.
contrasts = list()
for (ref in c("GSE188545", "GSE243292")) {
  for (tumor in c("GSE324453", "GSE223499", "GSE200218", "Combined")) {
    tumor_studies = c("GSE324453", "GSE223499", "GSE200218")
    keep = if (tumor == "Combined") tumor_studies else tumor
    brain_region = if (ref == "GSE188545") "MTG" else "DLPFC"
    contrast_tumor = if (precomputed && tumor == "Combined") "Combined69" else tumor
    contrasts[[length(contrasts) + 1L]] = list(
      "T2-sn", paste(contrast_tumor, "vs", ref, brain_region), "snRNA-seq",
      sn & brm & patient$dataset %in% keep, sn & patient$dataset == ref &
        patient$tissue_site == brain_region,
      "Same modality; study and brain region differ")
  }
}
contrasts[[length(contrasts) + 1L]] = list(
  "T2-sc", "GSE256490 MET vs TL", "scRNA-seq",
  sc & brm & patient$dataset == "GSE256490",
  sc & patient$tissue_site == "TL" & patient$dataset == "GSE256490",
  "Independent donor tissue-source comparison; no alpha=0.05 interpretation; MET_patient3 primary site uncertain")
for (study in c("GSE131907", "GSE223499", "GSE328575")) {
  modality = if (study == "GSE223499") "snRNA-seq" else "scRNA-seq"
  contrasts[[length(contrasts) + 1L]] = list(
    "T3", paste(study, "BrM vs primary"), modality,
    patient$dataset == study & brm, patient$dataset == study & primary, "Within study")
}
contrasts[[length(contrasts) + 1L]] = list(
  "T3", "CRC BrM vs GSE132465", "scRNA-seq", sc & brm & patient$histology %in% "CRC",
  sc & patient$dataset == "GSE132465" & primary, "Cross-study primary tumor reference", "descriptive")
contrasts[[length(contrasts) + 1L]] = list(
  "T3", "BCBM vs GSE176078", "scRNA-seq", sc & brm & patient$histology %in% "Breast",
  sc & patient$dataset == "GSE176078" & primary, "Cross-study primary tumor reference", "descriptive")
contrasts[[length(contrasts) + 1L]] = list(
  "T4", "GSE131907 BrM vs mLN", "scRNA-seq", brm & patient$dataset == "GSE131907",
  patient$dataset == "GSE131907" & patient$tissue_site == "mLN", "Within study")
contrasts[[length(contrasts) + 1L]] = list(
  "T4", "BrM vs GSE266330 bone metastasis", "scRNA-seq", sc & brm,
  sc & patient$dataset == "GSE266330", "Cross-study bone metastasis reference", "descriptive")
for (modality in c("scRNA-seq", "snRNA-seq")) {
  contrasts[[length(contrasts) + 1L]] = list(
    "T4", "GSE200218 BrM vs extracranial", modality,
    patient$dataset == "GSE200218" & patient$modality == modality & brm,
    patient$dataset == "GSE200218" & patient$modality == modality &
      patient$tissue_site == "Extracranial", "Within study")
}
if (sensitivity) contrasts = Filter(function(test) identical(test[[1]], "T2-sn"), contrasts)

set.seed(20261120)
for (endpoint in endpoints) {
  values = patient[[endpoint]]
  tests = contrasts
  for (modality in modalities) {
    eligible = which(brm & patient$modality == modality & !is.na(patient$histology) &
                      patient$histology != "Unknown" & is.finite(values))
    histology = patient$histology[eligible]
    group_sizes = table(histology)
    labels = names(group_sizes)
    omnibus_labels = names(group_sizes[group_sizes >= 3L])
    omnibus = which(histology %in% omnibus_labels)
    omnibus_p = NA_real_
    if (length(omnibus_labels) >= 2L) {
      omnibus_p = kruskal.test(values[eligible][omnibus], histology[omnibus])$p.value
    }
    comparisons[[length(comparisons) + 1L]] = data.frame(
      layer = "T1", contrast = "Kruskal-Wallis", modality = modality, endpoint = endpoint,
      status = if (is.finite(omnibus_p)) "TESTED" else "NO_QUALIFYING_INPUT",
      reason = if (length(omnibus_labels) < 2L) "Fewer than two histologies with n >= 3"
        else if (!is.finite(omnibus_p)) "All eligible values tied" else paste(omnibus_labels, collapse = ","),
      n_a = NA_integer_, n_b = NA_integer_, min_achievable_P = NA_real_,
      p_value = omnibus_p, p_BH = NA_real_, HL = NA_real_, CI_low = NA_real_,
      CI_high = NA_real_, median_difference = NA_real_, rank_biserial = NA_real_
    )
    if (length(labels) >= 2L) {
      pairs = combn(labels, 2L)
      for (i in seq_len(ncol(pairs))) {
        group = pairs[, i]
        tests[[length(tests) + 1L]] = list(
          "T1", paste(group, collapse = " vs "), modality,
          brm & patient$modality == modality & patient$histology %in% group[1],
          brm & patient$modality == modality & patient$histology %in% group[2],
          "Within-modality BrM histology contrast")
      }
    }
  }
  for (test in tests) {
    layer = test[[1]]
    ia = which(test[[4]] & is.finite(values))
    ib = which(test[[5]] & is.finite(values))
    x = values[ia]
    y = values[ib]
    n_a = length(x)
    n_b = length(y)
    min_p = if (n_a && n_b) 2 * exp(-lchoose(n_a + n_b, n_a)) else NA_real_
    shared = any(patient_id[ia] %in% patient_id[ib])
    descriptive = if (sensitivity) layer == "T2-sn" else length(test) == 6L
    statistic = hl = ci_low = ci_high = median_diff = rank_biserial = NA_real_
    reason = test[[6]]
    status = "NO_QUALIFYING_INPUT"
    if (n_a && n_b && shared) {
      status = "NOT_TESTABLE"
      reason = "Overlapping patient IDs; independent-groups analysis requires adjudication"
    } else if (n_a && n_b) {
      differences = outer(x, y, "-")
      hl = median(differences)
      median_diff = median(x) - median(y)
      rank_biserial = mean(sign(differences))
      ci = quantile(replicate(2000L, {
        xb = x[sample.int(n_a, n_a, replace = TRUE)]
        yb = y[sample.int(n_b, n_b, replace = TRUE)]
        median(outer(xb, yb, "-"))
      }), c(0.025, 0.975), names = FALSE)
      ci_low = ci[1]
      ci_high = ci[2]
      status = if (descriptive) "DESCRIPTIVE_ONLY" else "TESTED"
      restricted = layer == "T2-sc" && identical(test[[2]], "GSE256490 MET vs TL")
      invalid_tl_met = restricted && (n_a > 3L || n_b > 4L)
      if (invalid_tl_met) {
        status = "NOT_TESTABLE"
        reason = "GSE256490 donor counts exceed the signed MET=3 / TL=4 design"
      } else if (!descriptive && min(n_a, n_b) >= 3L) {
        statistic = exact_wilcoxon_p(x, y)
      }
      if (!descriptive && (is.na(statistic) || min_p >= 0.05 || restricted)) {
        status = "NOT_TESTABLE"
        reason = paste0("min_achievable_P=", format(min_p, digits = 8), "; ", reason)
      }
    } else {
      reason = paste("Missing eligible patients in at least one group;", reason)
    }
    comparisons[[length(comparisons) + 1L]] = data.frame(
      layer = layer, contrast = test[[2]], modality = test[[3]], endpoint = endpoint,
      status = status, reason = reason, n_a = n_a, n_b = n_b,
      min_achievable_P = min_p, p_value = statistic, p_BH = NA_real_,
      HL = hl, CI_low = ci_low, CI_high = ci_high,
      median_difference = median_diff, rank_biserial = rank_biserial
    )
  }
}
comparison = do.call(rbind, comparisons)
for (endpoint in endpoints) {
  family = comparison$layer == "T1" & comparison$endpoint == endpoint &
    comparison$contrast != "Kruskal-Wallis" &
    !is.na(comparison$n_a) & comparison$n_a >= 3L & comparison$n_b >= 3L
  comparison$p_BH[family] = p.adjust(comparison$p_value[family], method = "BH", n = sum(family))
}
r4 = comparison[!is.na(comparison$n_a), c(
  "layer", "contrast", "modality", "endpoint", "n_a", "n_b", "min_achievable_P", "status", "reason")]
readouts[["r4_testability.tsv"]] = r4

# T5 is computed in s04. R7 sample metadata adjudication precedes the
# GSE357868 T2-sc contrast and is not inferred from its expression readouts.
if (!sensitivity) {
  pending = comparison[1, , drop = FALSE]
  pending[1, ] = NA
  pending$layer = "T5"
  pending$contrast = "Spatial domains"
  pending$status = "NO_QUALIFYING_INPUT"
  pending$reason = "Spatial inputs are handled in s04"
  comparison = rbind(comparison, pending)
  if (any(manifest$dataset == "GSE357868")) {
    pending$layer = "T2-sc"
    pending$contrast = "GSE357868 BrM vs adjacent brain"
    pending$status = "NOT_TESTABLE"
    pending$reason = "R7 tissue and donor metadata qualification required"
    comparison = rbind(comparison, pending)
  }
}
readouts[["comparison_status.tsv"]] = comparison
status_counts = unique(comparison[c("layer", "status", "reason")])
for (i in seq_len(nrow(status_counts))) {
  cat(sprintf("layer=%s\tstatus=%s\treason=%s\n", status_counts$layer[i],
              status_counts$status[i], status_counts$reason[i]))
}

for (name in names(readouts)) {
  path = file.path(output_dir, name)
  if (sensitivity) readouts[[name]]$analysis_layer = "CORRECTED_COUNTS"
  write.table(readouts[[name]], path, sep = "\t", row.names = FALSE, quote = FALSE)
  saved = read.delim(path)
  stopifnot(identical(dim(saved), dim(readouts[[name]])), file.info(path)$size > 0)
  cat("READBACK", path, nrow(saved), ncol(saved), file.info(path)$size, "bytes\n")
}
