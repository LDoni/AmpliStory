top_taxa_table <- function(ps, top_n = 10) {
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
  label_column <- if ("Genus" %in% colnames(tax)) "Genus" else colnames(tax)[ncol(tax)]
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

render_amplistory_report <- function(ps,
                                     metadata,
                                     output_file = "amplistory_report.html",
                                     sample_column = NULL,
                                     batch_column = NULL,
                                     group_column = NULL,
                                     negative_column = NULL,
                                     negative_regex = "negative|neg|blank|ntc|control|kit|water",
                                     min_depth = 5000) {
  harmonized <- harmonize_phyloseq_metadata(ps, metadata)
  metrics <- compute_qc_metrics(harmonized$phyloseq)
  qc <- detect_qc_flags(
    metrics = metrics,
    metadata = harmonized$metadata,
    min_depth = min_depth,
    batch_column = batch_column,
    negative_column = negative_column,
    negative_regex = negative_regex
  )

  params <- list(
    phyloseq_obj = harmonized$phyloseq,
    metadata = harmonized$metadata,
    metrics = metrics,
    qc = qc,
    top_taxa = top_taxa_table(harmonized$phyloseq),
    sample_column = sample_column,
    batch_column = batch_column,
    group_column = group_column,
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
    output_dir = dirname(output_file),
    params = params,
    envir = new.env(parent = globalenv()),
    quiet = TRUE
  )

  invisible(output_file)
}
