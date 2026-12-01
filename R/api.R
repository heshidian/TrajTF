# Public file interface for TF-CRE-target scoring.

tfcre_config <- function(preset = "example_cell") {
  preset <- match.arg(preset, choices = "example_cell")
  path <- system.file("extdata", paste0("config_", preset, ".json"),
                      package = "TrajTF")
  if (!nzchar(path)) stop("Bundled configuration is missing: ", preset)
  jsonlite::fromJSON(path, simplifyVector = TRUE)
}

tfcre_read_config <- function(path) {
  config <- jsonlite::fromJSON(path, simplifyVector = TRUE)
  tfcre_validate_config(config)
  config
}

tfcre_read_table <- function(path, fields) {
  x <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE,
                         colClasses = "character")
  if (!all(fields %in% names(x))) {
    stop(path, " requires columns: ", paste(fields, collapse = ", "))
  }
  x
}

tfcre_read_four <- function(gene_file, motif_file, trajectory_file, pairs_file,
                            gene_measure = "user-supplied gene matrix; measure unspecified",
                            motif_measure = "user-supplied motif activity; measure unspecified") {
  pairs <- tfcre_read_table(pairs_file, c("TF", "Target"))
  if (nrow(pairs) == 0L || anyNA(pairs[, c("TF", "Target")]) ||
      any(!nzchar(pairs$TF)) || any(!nzchar(pairs$Target)) ||
      anyDuplicated(pairs[, c("TF", "Target")])) {
    stop("Pair table needs unique, nonempty TF-Target pairs")
  }
  tfs <- unique(pairs$TF)
  targets <- split(pairs$Target, factor(pairs$TF, levels = tfs))
  trajectory <- tfcre_read_table(trajectory_file, c("cell", "pseudotime"))
  if (nrow(trajectory) == 0L || anyNA(trajectory$cell) ||
      any(!nzchar(trajectory$cell)) || anyDuplicated(trajectory$cell)) {
    stop("Trajectory needs one unique, nonempty cell ID per row")
  }
  pseudotime <- suppressWarnings(as.numeric(trajectory$pseudotime))
  if (anyNA(pseudotime) || any(!is.finite(pseudotime))) {
    stop("Trajectory pseudotime must be finite numbers")
  }
  list(level = "cell", gene = t(readRDS(gene_file)), motif = t(readRDS(motif_file)),
       candidate_tfs = tfs, tf_gene_map = stats::setNames(tfs, tfs), targets = targets,
       pseudotime = stats::setNames(pseudotime, trajectory$cell),
       metadata = list(gene_measure = gene_measure, motif_measure = motif_measure))
}

tfcre_run <- function(gene_file, motif_file, trajectory_file, pairs_file,
                      config, outdir,
                      gene_measure = "user-supplied gene matrix; measure unspecified",
                      motif_measure = "user-supplied motif activity; measure unspecified",
                      check_only = FALSE) {
  if (is.character(config) && length(config) == 1L) config <- tfcre_read_config(config)
  bundle <- tfcre_read_four(gene_file, motif_file, trajectory_file, pairs_file,
                            gene_measure, motif_measure)
  files <- c(gene = gene_file, motif = motif_file, trajectory = trajectory_file,
             pairs = pairs_file)
  tfcre_run_bundle(bundle, config, outdir, input_files = files,
                   check_only = check_only)
}

tfcre_run_bundle <- function(bundle, config, outdir, input_files = NULL,
                             check_only = FALSE) {
  if (is.character(config) && length(config) == 1L) config <- tfcre_read_config(config)
  bundle <- tfcre_validate_bundle(bundle, config)
  if (check_only) return(invisible(bundle))
  profiles <- tfcre_make_profiles(bundle, config)
  result <- tfcre_score(bundle, profiles, config)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  utils::write.table(result$scores, file.path(outdir, "all_tf_scores.tsv"),
                     sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
  saveRDS(result$scores, file.path(outdir, "all_tf_scores.rds"))
  selected <- result$scores[result$scores$selected, , drop = FALSE]
  utils::write.table(selected, file.path(outdir, "selected_tfs.tsv"),
                     sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
  saveRDS(result$running, file.path(outdir, "running_scores.rds"))
  saveRDS(list(gene = profiles$gene, motif = profiles$motif,
               motif_plot = profiles$motif_plot, target = result$target_profile),
          file.path(outdir, "binned_profiles.rds"), compress = "gzip")
  if (!is.null(profiles$bin_counts)) {
    utils::write.table(profiles$bin_counts, file.path(outdir, "bin_counts.tsv"),
                       sep = "\t", row.names = FALSE, quote = FALSE)
    utils::write.table(data.frame(cell = profiles$excluded_cells),
                       file.path(outdir, "excluded_cells.tsv"), sep = "\t",
                       row.names = FALSE, quote = FALSE)
  }
  if (nrow(selected) > 0L) {
    heatmap_matrices <- tfcre_heatmap_matrices(bundle, profiles, result,
                                               selected, config)
    saveRDS(heatmap_matrices, file.path(outdir, "heatmap_matrices.rds"))
    if (config$plot$enabled) {
      tfcre_plot_selected(heatmap_matrices, outdir)
    }
  }
  report <- data.frame(
    field = c("input_level", "n_observations", "n_bins", "n_candidate_tfs",
              "n_selected_tfs", "n_excluded_cells", "gene_measure", "motif_measure"),
    value = as.character(c(bundle$level, nrow(bundle$gene), nrow(profiles$gene),
                           length(bundle$candidate_tfs), nrow(selected),
                           length(profiles$excluded_cells), bundle$metadata$gene_measure,
                           bundle$metadata$motif_measure)))
  utils::write.table(report, file.path(outdir, "input_report.tsv"), sep = "\t",
                     row.names = FALSE, quote = FALSE)
  md5 <- if (is.null(input_files)) NULL else as.list(tools::md5sum(input_files))
  manifest <- list(input_files = as.list(input_files), input_md5 = md5,
                   R = R.version.string, n_selected = nrow(selected),
                   selected_tfs = selected$TF, metadata = bundle$metadata,
                   parameters = config)
  jsonlite::write_json(manifest, file.path(outdir, "run_manifest.json"),
                       pretty = TRUE, auto_unbox = TRUE, null = "null")
  invisible(list(scores = result$scores, selected = selected,
                 running = result$running, profiles = profiles))
}

tfcre_heatmap_matrices <- function(bundle, profiles, result, selected, config) {
  tf <- head(selected$TF, as.integer(config$plot$top_n))
  zclip <- function(m, limits) {
    m <- sweep(m - rowMeans(m), 1L, matrixStats::rowSds(m), `/`)
    m[m > limits[2L]] <- limits[2L]
    m[m < limits[1L]] <- limits[1L]
    m
  }
  g <- t(profiles$gene[, bundle$tf_gene_map[tf], drop = FALSE])
  rownames(g) <- tf
  motif_source <- if (is.null(profiles$motif_plot)) profiles$motif else profiles$motif_plot
  m <- t(motif_source[, tf, drop = FALSE])
  target <- t(result$target_profile[, tf, drop = FALSE])
  g <- zclip(g, config$plot$tf_gene_clip)
  m <- zclip(m, config$plot$motif_clip)
  target <- zclip(target, config$plot$target_clip)
  if (!identical(rownames(g), rownames(m)) ||
      !identical(rownames(g), rownames(target)) ||
      !identical(colnames(g), colnames(m)) ||
      !identical(colnames(g), colnames(target))) {
    stop("Heatmap matrices must have matching TF rows and pseudotime columns")
  }
  list(tf_expression = g, motif_activity = m,
       mean_target_expression = target)
}

tfcre_plot_selected <- function(matrices, outdir) {
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE) ||
      !requireNamespace("RColorBrewer", quietly = TRUE)) {
    stop("Plotting requires ComplexHeatmap and RColorBrewer")
  }
  gene_palette <- grDevices::colorRampPalette(c("#050535", "#194be8", "#a54be8", "#ffdb33"))(100L)
  motif_palette <- grDevices::colorRampPalette(c("#2166ac", "#85c7e8", "#fee08b", "#d73027", "#a50026"))(100L)
  target_palette <- grDevices::colorRampPalette(
    rev(RColorBrewer::brewer.pal(7L, "RdYlBu")))(100L)
  heatmap <- ComplexHeatmap::Heatmap(matrices$tf_expression,
    name = "TF expression", column_title = "TF expression",
    col = gene_palette, cluster_rows = FALSE, cluster_columns = FALSE,
    show_column_names = FALSE, show_row_names = TRUE, row_names_side = "left")
  heatmap <- heatmap + ComplexHeatmap::Heatmap(matrices$motif_activity,
    name = "Motif activity", column_title = "TF motif activity",
    col = motif_palette, cluster_rows = FALSE, cluster_columns = FALSE,
    show_column_names = FALSE, show_row_names = FALSE)
  heatmap <- heatmap + ComplexHeatmap::Heatmap(matrices$mean_target_expression,
    name = "Target expression", column_title = "Mean target-gene expression",
    col = target_palette, cluster_rows = FALSE, cluster_columns = FALSE,
    show_column_names = FALSE, show_row_names = FALSE)
  grDevices::pdf(file.path(outdir, "selected_tf_heatmaps.pdf"), width = 14,
                 height = max(6.5, 0.33 * nrow(matrices$tf_expression) + 2.5))
  on.exit(grDevices::dev.off(), add = TRUE)
  ComplexHeatmap::draw(heatmap, heatmap_legend_side = "bottom")
  invisible(NULL)
}
