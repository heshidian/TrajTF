# TF-CRE-target scoring core. Input matrices have observations (cells or bins)
# in rows and features in columns.

tfcre_assert_matrix <- function(x, label) {
  if (is.data.frame(x)) x <- as.matrix(x)
  numeric_matrix <- if (inherits(x, "Matrix")) is.numeric(x@x) else
    is.matrix(x) && is.numeric(x)
  if (!numeric_matrix) {
    stop(label, " must be a numeric matrix")
  }
  if (nrow(x) < 3L || ncol(x) < 1L) stop(label, " has insufficient dimensions")
  if (is.null(rownames(x)) || is.null(colnames(x)) ||
      anyNA(rownames(x)) || anyNA(colnames(x)) ||
      any(!nzchar(rownames(x))) || any(!nzchar(colnames(x))) ||
      anyDuplicated(rownames(x)) || anyDuplicated(colnames(x))) {
    stop(label, " needs unique, nonempty row and column names")
  }
  values <- if (inherits(x, "sparseMatrix")) x@x else as.vector(x)
  if (anyNA(values) || any(!is.finite(values))) {
    stop(label, " contains NA, NaN or infinite values")
  }
  x
}

tfcre_required <- function(x, fields, label) {
  missing <- setdiff(fields, names(x))
  if (length(missing)) stop(label, " is missing: ", paste(missing, collapse = ", "))
}

tfcre_validate_config <- function(config) {
  tfcre_required(config, c("binning", "preprocessing", "clip", "screen", "errors", "plot"), "Config")
  tfcre_required(config$binning, c("n_breaks", "boundary", "drop_empty"), "Config binning")
  tfcre_required(config$preprocessing,
                 c("gene_normalization", "motif_normalization", "scale_to", "smooth_window"),
                 "Config preprocessing")
  tfcre_required(config$clip, c("tf_gene", "motif", "target"), "Config clip")
  tfcre_required(config$screen,
                 c("pairwise_rho_min", "time_rho_min", "require_time_trend", "require_auc_order"),
                 "Config screen")
  tfcre_required(config$errors, c("missing_targets", "invalid_curve", "min_targets"), "Config errors")
  tfcre_required(config$plot,
                 c("enabled", "top_n", "tf_gene_clip", "motif_clip", "target_clip"),
                 "Config plot")
  if (!is.numeric(config$binning$n_breaks) || length(config$binning$n_breaks) != 1L ||
      config$binning$n_breaks < 3 || config$binning$n_breaks != as.integer(config$binning$n_breaks)) {
    stop("binning.n_breaks must be an integer >= 3")
  }
  if (!config$binning$boundary %in% c("exclude_min", "include_min")) {
    stop("binning.boundary must be exclude_min or include_min")
  }
  if (!is.logical(config$binning$drop_empty) || length(config$binning$drop_empty) != 1L) {
    stop("binning.drop_empty must be true or false")
  }
  if (!config$preprocessing$gene_normalization %in% c("depth_log2", "none") ||
      !config$preprocessing$motif_normalization %in% c("none", "depth_log2")) {
    stop("Normalization must be depth_log2 or none")
  }
  if (!is.numeric(config$preprocessing$scale_to) ||
      length(config$preprocessing$scale_to) != 1L || config$preprocessing$scale_to <= 0) {
    stop("preprocessing.scale_to must be positive")
  }
  k <- config$preprocessing$smooth_window
  if (!is.numeric(k) || length(k) != 1L || k < 1 || k != as.integer(k)) {
    stop("preprocessing.smooth_window must be a positive integer")
  }
  for (name in c("tf_gene", "motif", "target")) {
    v <- config$clip[[name]]
    if (!is.numeric(v) || length(v) != 2L || any(!is.finite(v)) || v[1L] >= v[2L]) {
      stop("clip.", name, " must be [lower, upper]")
    }
  }
  for (name in c("pairwise_rho_min", "time_rho_min")) {
    v <- config$screen[[name]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < -1 || v > 1) {
      stop("screen.", name, " must be within [-1, 1]")
    }
  }
  if (!is.logical(config$screen$require_time_trend) ||
      length(config$screen$require_time_trend) != 1L ||
      !is.logical(config$screen$require_auc_order) ||
      length(config$screen$require_auc_order) != 1L) {
    stop("screen.require_time_trend and require_auc_order must be boolean")
  }
  if (!config$errors$missing_targets %in% c("error", "drop") ||
      !config$errors$invalid_curve %in% c("error", "skip")) {
    stop("errors.missing_targets must be error/drop; invalid_curve must be error/skip")
  }
  if (!is.numeric(config$errors$min_targets) || config$errors$min_targets < 1 ||
      config$errors$min_targets != as.integer(config$errors$min_targets)) {
    stop("errors.min_targets must be a positive integer")
  }
  if (!is.logical(config$plot$enabled) || !is.numeric(config$plot$top_n) ||
      config$plot$top_n < 1 || config$plot$top_n != as.integer(config$plot$top_n)) {
    stop("plot.enabled must be boolean and plot.top_n a positive integer")
  }
  for (name in c("tf_gene_clip", "motif_clip", "target_clip")) {
    v <- config$plot[[name]]
    if (!is.numeric(v) || length(v) != 2L || any(!is.finite(v)) || v[1L] >= v[2L]) {
      stop("plot.", name, " must be [lower, upper]")
    }
  }
  invisible(config)
}

tfcre_validate_bundle <- function(bundle, config) {
  tfcre_validate_config(config)
  tfcre_required(bundle,
                 c("level", "gene", "motif", "candidate_tfs", "tf_gene_map", "targets", "metadata"),
                 "Input bundle")
  tfcre_required(bundle$metadata, c("gene_measure", "motif_measure"), "Input metadata")
  if (!bundle$level %in% c("cell", "binned")) stop("Input level must be cell or binned")
  bundle$gene <- tfcre_assert_matrix(bundle$gene, "gene")
  bundle$motif <- tfcre_assert_matrix(bundle$motif, "motif")
  if (!setequal(rownames(bundle$gene), rownames(bundle$motif))) {
    stop("Gene and motif observation IDs must be identical")
  }
  bundle$motif <- bundle$motif[rownames(bundle$gene), , drop = FALSE]
  if (!is.character(bundle$candidate_tfs) || length(bundle$candidate_tfs) == 0L ||
      anyNA(bundle$candidate_tfs) || any(!nzchar(bundle$candidate_tfs)) ||
      anyDuplicated(bundle$candidate_tfs)) {
    stop("candidate_tfs must be a nonempty ordered vector of unique TF names")
  }
  if (is.data.frame(bundle$tf_gene_map)) {
    if (!all(c("TF", "gene_feature") %in% names(bundle$tf_gene_map))) {
      stop("tf_gene_map data frame needs TF and gene_feature columns")
    }
    bundle$tf_gene_map <- setNames(as.character(bundle$tf_gene_map$gene_feature),
                                    as.character(bundle$tf_gene_map$TF))
  }
  if (!is.character(bundle$tf_gene_map) || is.null(names(bundle$tf_gene_map)) ||
      anyDuplicated(names(bundle$tf_gene_map)) || anyNA(bundle$tf_gene_map)) {
    stop("tf_gene_map must be a named character vector")
  }
  if (!is.list(bundle$targets) || is.null(names(bundle$targets)) ||
      anyDuplicated(names(bundle$targets))) {
    stop("targets must be a named list of gene feature vectors")
  }
  for (tf in bundle$candidate_tfs) {
    if (!tf %in% colnames(bundle$motif)) stop("Missing motif profile for ", tf)
    if (!tf %in% names(bundle$tf_gene_map)) stop("Missing TF-to-gene map for ", tf)
    if (!bundle$tf_gene_map[[tf]] %in% colnames(bundle$gene)) {
      stop("Missing gene feature for ", tf, ": ", bundle$tf_gene_map[[tf]])
    }
    if (!tf %in% names(bundle$targets)) stop("Missing target list for ", tf)
    genes <- bundle$targets[[tf]]
    if (!is.character(genes) || anyNA(genes) || any(!nzchar(genes)) ||
        anyDuplicated(genes)) stop("Invalid or duplicate target genes for ", tf)
  }
  if (!is.null(bundle$motif_plot)) {
    tfcre_required(bundle$metadata, "plot_motif_measure", "Input metadata with motif_plot")
    bundle$motif_plot <- tfcre_assert_matrix(bundle$motif_plot, "motif_plot")
    if (!setequal(rownames(bundle$motif_plot), rownames(bundle$gene))) {
      stop("motif_plot observation IDs must match gene")
    }
    bundle$motif_plot <- bundle$motif_plot[rownames(bundle$gene), , drop = FALSE]
    if (!all(bundle$candidate_tfs %in% colnames(bundle$motif_plot))) {
      stop("motif_plot lacks candidate TF columns")
    }
  }
  if (bundle$level == "cell") {
    if (is.null(bundle$pseudotime) || !is.numeric(bundle$pseudotime) ||
        is.null(names(bundle$pseudotime)) || anyDuplicated(names(bundle$pseudotime)) ||
        anyNA(bundle$pseudotime) || any(!is.finite(bundle$pseudotime)) ||
        !setequal(names(bundle$pseudotime), rownames(bundle$gene))) {
      stop("Cell input requires finite named pseudotime for exactly the matrix cells")
    }
    bundle$pseudotime <- bundle$pseudotime[rownames(bundle$gene)]
  } else {
    tfcre_required(bundle$metadata,
                   c("n_breaks", "smooth_window", "gene_normalization", "motif_normalization"),
                   "Binned input metadata")
    wanted <- list(n_breaks = config$binning$n_breaks,
                   smooth_window = config$preprocessing$smooth_window,
                   gene_normalization = config$preprocessing$gene_normalization,
                   motif_normalization = config$preprocessing$motif_normalization)
    for (key in names(wanted)) {
      if (!identical(as.character(bundle$metadata[[key]]), as.character(wanted[[key]]))) {
        stop("Binned input metadata disagrees with config: ", key)
      }
    }
  }
  bundle
}

tfcre_center_roll_mean <- function(x, k) {
  if (k == 1L) return(x)
  if (length(x) < k) stop("Smoothing window exceeds number of nonempty bins")
  right <- data.table::frollmean(x, k, align = "right", na.rm = FALSE)
  if (k %% 2L == 0L) {
    c(rep(right[k], floor(k / 2L) - 1L), right[-seq_len(k - 1L)],
      rep(right[length(right)], floor(k / 2L)))
  } else {
    c(rep(right[k], floor(k / 2L)), right[-seq_len(k - 1L)],
      rep(right[length(right)], floor(k / 2L)))
  }
}

tfcre_make_profiles <- function(bundle, config) {
  if (bundle$level == "binned") {
    return(list(gene = bundle$gene, motif = bundle$motif,
                motif_plot = bundle$motif_plot, bin_counts = NULL,
                excluded_cells = character()))
  }
  pt <- bundle$pseudotime
  breaks <- seq(floor(min(pt)), ceiling(max(pt)),
                length.out = as.integer(config$binning$n_breaks) + 1L)
  n <- length(breaks) - 1L
  groups <- lapply(seq_len(n), function(k) {
    keep <- pt > breaks[k] & pt <= breaks[k + 1L]
    if (k == 1L && config$binning$boundary == "include_min") {
      keep <- pt >= breaks[k] & pt <= breaks[k + 1L]
    }
    names(pt)[keep]
  })
  labels <- paste0("T.", head(breaks, -1L), "_", tail(breaks, -1L))
  counts <- data.frame(bin = labels, lower = head(breaks, -1L),
                       upper = tail(breaks, -1L), n_cells = lengths(groups))
  if (config$binning$drop_empty) {
    groups <- groups[lengths(groups) > 0L]
  } else if (any(lengths(groups) == 0L)) {
    stop("Empty bins present; set drop_empty=true or change n_breaks")
  }
  if (length(groups) < 3L) stop("Fewer than three nonempty bins")
  # Use the original labels after filtering, preserving order.
  names(groups) <- counts$bin[counts$n_cells > 0L]
  aggregate <- function(x) {
    out <- do.call(rbind, lapply(groups, function(ids) {
      if (inherits(x, "Matrix")) Matrix::colSums(x[ids, , drop = FALSE])
      else colSums(x[ids, , drop = FALSE])
    }))
    dimnames(out) <- list(names(groups), colnames(x))
    out
  }
  gene <- aggregate(bundle$gene)
  motif <- aggregate(bundle$motif)
  motif_plot <- if (!is.null(bundle$motif_plot)) aggregate(bundle$motif_plot) else NULL
  norm <- function(x, method) {
    if (method == "none") return(x)
    if (any(x < 0)) stop("depth_log2 normalization cannot be applied to negative values")
    totals <- rowSums(x)
    if (any(!is.finite(totals) | totals <= 0)) stop("A bin has zero total signal")
    log2(sweep(x, 1L, totals, `/`) * config$preprocessing$scale_to + 1)
  }
  gene <- norm(gene, config$preprocessing$gene_normalization)
  motif <- norm(motif, config$preprocessing$motif_normalization)
  if (!is.null(motif_plot)) motif_plot <- norm(motif_plot, config$preprocessing$motif_normalization)
  smooth <- function(x) {
    result <- apply(x, 2L, tfcre_center_roll_mean,
                    k = as.integer(config$preprocessing$smooth_window))
    matrix(result, nrow = nrow(x), ncol = ncol(x),
           dimnames = dimnames(x))
  }
  gene <- smooth(gene)
  motif <- smooth(motif)
  if (!is.null(motif_plot)) motif_plot <- smooth(motif_plot)
  used <- unique(unlist(groups, use.names = FALSE))
  list(gene = gene, motif = motif, motif_plot = motif_plot,
       bin_counts = counts, excluded_cells = setdiff(names(pt), used))
}

tfcre_running <- function(values, clip) {
  values <- matrix(as.numeric(values), nrow = 1L)
  sigma <- matrixStats::rowSds(values)
  if (!is.finite(sigma) || sigma == 0) return(NULL)
  values <- sweep(values - rowMeans(values), 1L, sigma, `/`)
  values <- as.numeric(values)
  values[which(values > clip[2L])] <- clip[2L]
  values[which(values < clip[1L])] <- clip[1L]
  span <- max(values) - min(values)
  if (!is.finite(span) || span == 0) return(NULL)
  delta <- diff(values)
  delta <- unlist(lapply(seq_along(delta), function(k) {
    if (delta[k] == 0) 0 else if (delta[k] > 0) {
      1 * (abs(delta[k]) / span)
    } else {
      -1 * (abs(delta[k]) / span)
    }
  }))
  cumsum(delta)
}

tfcre_auc <- function(v) sum((head(v, -1L) + tail(v, -1L)) / 2)

tfcre_score <- function(bundle, profiles, config) {
  gene <- profiles$gene
  motif <- profiles$motif
  tfs <- bundle$candidate_tfs
  nsteps <- nrow(gene) - 1L
  running <- list(gene = matrix(NA_real_, length(tfs), nsteps,
                                dimnames = list(tfs, seq_len(nsteps))),
                  motif = matrix(NA_real_, length(tfs), nsteps,
                                 dimnames = list(tfs, seq_len(nsteps))),
                  target = matrix(NA_real_, length(tfs), nsteps,
                                  dimnames = list(tfs, seq_len(nsteps))))
  target_profile <- matrix(NA_real_, nrow(gene), length(tfs),
                           dimnames = list(rownames(gene), tfs))
  rows <- vector("list", length(tfs))
  skipped_row <- function(tf, n_targets, n_missing, reason) {
    data.frame(TF = tf, gene_feature = bundle$tf_gene_map[[tf]],
               n_targets = n_targets, n_missing_targets = n_missing,
               status = reason, rho_gene_time = NA_real_,
               rho_motif_time = NA_real_, rho_target_time = NA_real_,
               cor_gene_motif = NA_real_, cor_gene_target = NA_real_,
               cor_motif_target = NA_real_, auc_gene = NA_real_,
               auc_motif = NA_real_, auc_target = NA_real_)
  }
  for (idx in seq_along(tfs)) {
    tf <- tfs[idx]
    target_ids <- bundle$targets[[tf]]
    missing <- setdiff(target_ids, colnames(gene))
    if (length(missing) && config$errors$missing_targets == "error") {
      stop(tf, " has ", length(missing), " missing target genes; first: ", missing[1L])
    }
    target_ids <- target_ids[target_ids %in% colnames(gene)]
    if (length(target_ids) < config$errors$min_targets) {
      reason <- paste0("target_count_below_", config$errors$min_targets)
      if (config$errors$invalid_curve == "error") stop(tf, ": ", reason)
      rows[[idx]] <- skipped_row(tf, length(target_ids), length(missing), reason)
      next
    }
    target <- rowSums(gene[, target_ids, drop = FALSE]) / length(target_ids)
    target_profile[, tf] <- target
    a <- tfcre_running(gene[, bundle$tf_gene_map[[tf]]], config$clip$tf_gene)
    b <- tfcre_running(motif[, tf], config$clip$motif)
    c <- tfcre_running(target, config$clip$target)
    if (is.null(a) || is.null(b) || is.null(c)) {
      if (config$errors$invalid_curve == "error") stop(tf, ": zero-variance or constant curve")
      rows[[idx]] <- skipped_row(tf, length(target_ids), length(missing), "invalid_curve")
      next
    }
    running$gene[tf, ] <- a
    running$motif[tf, ] <- b
    running$target[tf, ] <- c
    rows[[idx]] <- data.frame(TF = tf, gene_feature = bundle$tf_gene_map[[tf]],
                              n_targets = length(target_ids), n_missing_targets = length(missing),
                              status = "ok",
                              rho_gene_time = unname(cor(a, seq_along(a), method = "spearman")),
                              rho_motif_time = unname(cor(b, seq_along(b), method = "spearman")),
                              rho_target_time = unname(cor(c, seq_along(c), method = "spearman")),
                              cor_gene_motif = unname(cor(a, b, method = "spearman")),
                              cor_gene_target = unname(cor(a, c, method = "spearman")),
                              cor_motif_target = unname(cor(b, c, method = "spearman")),
                              auc_gene = tfcre_auc(a), auc_motif = tfcre_auc(b),
                              auc_target = tfcre_auc(c))
  }
  scores <- do.call(rbind, rows)
  scores$passes_pairwise <- with(scores,
    status == "ok" & cor_gene_motif > config$screen$pairwise_rho_min &
      cor_gene_target > config$screen$pairwise_rho_min &
      cor_motif_target > config$screen$pairwise_rho_min)
  scores$passes_trend <- with(scores,
    status == "ok" & rho_gene_time > config$screen$time_rho_min &
      rho_motif_time > config$screen$time_rho_min &
      rho_target_time > config$screen$time_rho_min)
  scores$passes_auc <- with(scores,
    status == "ok" & auc_gene > auc_motif & auc_motif > auc_target)
  scores$selected <- scores$passes_pairwise &
    (!config$screen$require_time_trend | scores$passes_trend) &
    (!config$screen$require_auc_order | scores$passes_auc)
  scores$selected[is.na(scores$selected)] <- FALSE
  list(scores = scores, running = running, target_profile = target_profile)
}
