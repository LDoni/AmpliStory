top_taxa_table <- function(ps, rank = "Genus", top_n = 10) {
  if (is.null(phyloseq::tax_table(ps, errorIfNULL = FALSE))) {
    return(data.frame())
  }

  counts <- as(phyloseq::otu_table(ps), "matrix")
  if (phyloseq::taxa_are_rows(ps)) {
    counts <- t(counts)
  }
  rel <- sweep(counts, 1, rowSums(counts), "/", check.margin = FALSE)
  rel[!is.finite(rel)] <- 0
  tax <- as.data.frame(as(phyloseq::tax_table(ps), "matrix"), stringsAsFactors = FALSE)
  label_column <- if (rank %in% colnames(tax)) rank else if ("Genus" %in% colnames(tax)) "Genus" else colnames(tax)[ncol(tax)]
  labels <- tax[match(colnames(rel), rownames(tax)), label_column]
  labels[is.na(labels) | labels == ""] <- colnames(rel)[is.na(labels) | labels == ""]
  totals <- tapply(colSums(rel), labels, sum)
  totals <- sort(totals, decreasing = TRUE)
  summary <- utils::head(totals, top_n)
  data.frame(
    taxon = names(summary),
    relative_abundance = as.numeric(summary),
    stringsAsFactors = FALSE
  )
}

subset_report_samples <- function(ps, metadata, sample_filter_column = NULL, sample_filter_values = NULL) {
  if (is.null(sample_filter_column) || is.null(sample_filter_values)) {
    return(list(phyloseq = ps, metadata = metadata, selected_samples = rownames(metadata)))
  }
  if (!(sample_filter_column %in% colnames(metadata))) {
    stop(sprintf("Sample filter column '%s' was not found in metadata.", sample_filter_column), call. = FALSE)
  }

  allowed <- trimws(strsplit(sample_filter_values, ",", fixed = TRUE)[[1]])
  keep <- rownames(metadata)[as.character(metadata[[sample_filter_column]]) %in% allowed]
  if (length(keep) == 0) {
    stop("Sample filtering removed all samples from the report.", call. = FALSE)
  }

  list(
    phyloseq = phyloseq::prune_samples(keep, ps),
    metadata = metadata[keep, , drop = FALSE],
    selected_samples = keep
  )
}

render_amplistory_report <- function(ps,
                                     metadata,
                                     output_file = "amplistory_report.html",
                                     sample_column = NULL,
                                     batch_column = NULL,
                                     group_column = NULL,
                                     alpha_color_column = NULL,
                                     beta_color_column = NULL,
                                     composition_color_column = NULL,
                                     sample_filter_column = NULL,
                                     sample_filter_values = NULL,
                                     composition_rank = "Genus",
                                     palette = "viridis",
                                     negative_column = NULL,
                                     negative_regex = "negative|neg|blank|ntc|control|kit|water",
                                     min_depth = 5000) {
  harmonized <- harmonize_phyloseq_metadata(ps, metadata)
  filtered <- subset_report_samples(
    ps = harmonized$phyloseq,
    metadata = harmonized$metadata,
    sample_filter_column = sample_filter_column,
    sample_filter_values = sample_filter_values
  )

  metrics <- compute_qc_metrics(filtered$phyloseq)
  qc <- detect_qc_flags(
    metrics = metrics,
    metadata = filtered$metadata,
    min_depth = min_depth,
    batch_column = batch_column,
    negative_column = negative_column,
    negative_regex = negative_regex
  )

  output_dir <- dirname(output_file)
  report_stub <- tools::file_path_sans_ext(basename(output_file))
  plot_dir <- file.path(output_dir, paste0(report_stub, "_downloads"))
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

  params <- list(
    phyloseq_obj = filtered$phyloseq,
    metadata = filtered$metadata,
    metrics = metrics,
    qc = qc,
    top_taxa = top_taxa_table(filtered$phyloseq, rank = composition_rank),
    sample_column = sample_column,
    batch_column = batch_column,
    group_column = group_column,
    alpha_color_column = if (!is.null(alpha_color_column)) alpha_color_column else group_column,
    beta_color_column = if (!is.null(beta_color_column)) beta_color_column else if (!is.null(batch_column)) batch_column else group_column,
    composition_color_column = if (!is.null(composition_color_column)) composition_color_column else group_column,
    composition_rank = composition_rank,
    palette = palette,
    plot_dir = plot_dir,
    sample_filter_column = sample_filter_column,
    sample_filter_values = sample_filter_values,
    dropped_phyloseq = harmonized$dropped_phyloseq,
    dropped_metadata = harmonized$dropped_metadata
  )

  template <- system.file("rmarkdown/templates/amplistory/skeleton/skeleton.Rmd", package = "AmpliStory")
  if (template == "") {
    root <- getOption("amplistory_root", getwd())
    template <- file.path(root, "inst", "rmarkdown", "templates", "amplistory", "skeleton", "skeleton.Rmd")
  }

  rmarkdown::render(
    input = template,
    output_file = basename(output_file),
    output_dir = output_dir,
    params = params,
    envir = new.env(parent = globalenv()),
    quiet = TRUE
  )

  invisible(output_file)
}
