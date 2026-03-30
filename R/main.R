parse_cli_args <- function(args) {
  opts <- list(
    input_type = "auto",
    phyloseq = NULL,
    feature_table = NULL,
    taxonomy = NULL,
    tree = NULL,
    metadata = NULL,
    output = "amplistory_report.html",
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
    min_depth = 5000
  )

  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    val <- if (i < length(args)) args[[i + 1]] else NULL

    if (key == "--input-type") {
      opts$input_type <- val
      i <- i + 2
    } else if (key %in% c("-p", "--phyloseq")) {
      opts$phyloseq <- val
      i <- i + 2
    } else if (key %in% c("-f", "--feature-table")) {
      opts$feature_table <- val
      i <- i + 2
    } else if (key %in% c("-t", "--taxonomy")) {
      opts$taxonomy <- val
      i <- i + 2
    } else if (key == "--tree") {
      opts$tree <- val
      i <- i + 2
    } else if (key %in% c("-m", "--metadata")) {
      opts$metadata <- val
      i <- i + 2
    } else if (key %in% c("-o", "--output")) {
      opts$output <- val
      i <- i + 2
    } else if (key %in% c("-s", "--sample-column")) {
      opts$sample_column <- val
      i <- i + 2
    } else if (key %in% c("-b", "--batch-column")) {
      opts$batch_column <- val
      i <- i + 2
    } else if (key %in% c("-g", "--group-column")) {
      opts$group_column <- val
      i <- i + 2
    } else if (key == "--alpha-color-column") {
      opts$alpha_color_column <- val
      i <- i + 2
    } else if (key == "--beta-color-column") {
      opts$beta_color_column <- val
      i <- i + 2
    } else if (key == "--composition-color-column") {
      opts$composition_color_column <- val
      i <- i + 2
    } else if (key == "--sample-filter-column") {
      opts$sample_filter_column <- val
      i <- i + 2
    } else if (key == "--sample-filter-values") {
      opts$sample_filter_values <- val
      i <- i + 2
    } else if (key == "--composition-rank") {
      opts$composition_rank <- val
      i <- i + 2
    } else if (key == "--palette") {
      opts$palette <- val
      i <- i + 2
    } else if (key %in% c("-n", "--negative-column")) {
      opts$negative_column <- val
      i <- i + 2
    } else if (key == "--negative-regex") {
      opts$negative_regex <- val
      i <- i + 2
    } else if (key == "--min-depth") {
      opts$min_depth <- as.integer(val)
      i <- i + 2
    } else if (key %in% c("-h", "--help")) {
      cat("Usage: amplistory [input selector] [options]\n")
      cat("Input selectors:\n")
      cat("      --input-type               auto|phyloseq|qiime2|biom|mothur\n")
      cat("  -p, --phyloseq                 Path to phyloseq RDS object\n")
      cat("  -f, --feature-table            Feature table path (.qza, .biom, .shared, or other supported table)\n")
      cat("  -t, --taxonomy                 Optional taxonomy file (.qza or tabular file)\n")
      cat("      --tree                     Optional tree file or tree artifact\n")
      cat("  -m, --metadata                 Optional metadata table\n")
      cat("Report options:\n")
      cat("  -o, --output                   Output HTML report\n")
      cat("  -s, --sample-column            Metadata sample ID column\n")
      cat("  -b, --batch-column             Batch column\n")
      cat("  -g, --group-column             Default grouping column\n")
      cat("      --alpha-color-column       Metadata column for alpha plots\n")
      cat("      --beta-color-column        Metadata column for beta plots\n")
      cat("      --composition-color-column Metadata column for composition plots\n")
      cat("      --sample-filter-column     Metadata column used to subset samples before reporting\n")
      cat("      --sample-filter-values     Comma-separated allowed values for the sample filter\n")
      cat("      --composition-rank         Taxonomic rank for composition plots\n")
      cat("      --palette                  viridis|magma|plasma|inferno|Set2|Dark2|Paired\n")
      cat("  -n, --negative-column          Negative control column\n")
      cat("      --negative-regex           Regex for controls\n")
      cat("      --min-depth                Minimum depth threshold\n")
      return(NULL)
    } else {
      stop(sprintf("Unknown argument: %s", key), call. = FALSE)
    }
  }

  opts
}

amplistory_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  opts <- parse_cli_args(args)
  if (is.null(opts)) {
    return(invisible(NULL))
  }

  if (is.null(opts$phyloseq) && is.null(opts$feature_table)) {
    stop("Provide either --phyloseq or --feature-table. Use --help for usage.", call. = FALSE)
  }

  inputs <- read_amplistory_inputs(
    input_type = opts$input_type,
    phyloseq_path = opts$phyloseq,
    feature_table_path = opts$feature_table,
    taxonomy_path = opts$taxonomy,
    tree_path = opts$tree,
    metadata_path = opts$metadata,
    sample_column = opts$sample_column
  )

  render_amplistory_report(
    ps = inputs$phyloseq,
    metadata = inputs$metadata,
    output_file = opts$output,
    sample_column = inputs$sample_column,
    batch_column = opts$batch_column,
    group_column = opts$group_column,
    alpha_color_column = opts$alpha_color_column,
    beta_color_column = opts$beta_color_column,
    composition_color_column = opts$composition_color_column,
    sample_filter_column = opts$sample_filter_column,
    sample_filter_values = opts$sample_filter_values,
    composition_rank = opts$composition_rank,
    palette = opts$palette,
    negative_column = opts$negative_column,
    negative_regex = opts$negative_regex,
    min_depth = opts$min_depth
  )

  invisible(opts$output)
}
