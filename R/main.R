parse_cli_args <- function(args) {
  opts <- list(
    phyloseq = NULL,
    metadata = NULL,
    output = "amplistory_report.html",
    sample_column = NULL,
    batch_column = NULL,
    group_column = NULL,
    negative_column = NULL,
    negative_regex = "negative|neg|blank|ntc|control|kit|water",
    min_depth = 5000
  )

  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    val <- if (i < length(args)) args[[i + 1]] else NULL

    if (key %in% c("-p", "--phyloseq")) {
      opts$phyloseq <- val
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
      cat("Usage: amplistory --phyloseq object.rds --metadata metadata.tsv [options]\n")
      cat("  -p, --phyloseq        Path to phyloseq RDS object\n")
      cat("  -m, --metadata        Path to metadata table\n")
      cat("  -o, --output          Output HTML report\n")
      cat("  -s, --sample-column   Metadata sample ID column\n")
      cat("  -b, --batch-column    Batch column\n")
      cat("  -g, --group-column    Plot grouping column\n")
      cat("  -n, --negative-column Negative control column\n")
      cat("      --negative-regex  Regex for controls\n")
      cat("      --min-depth       Minimum depth threshold\n")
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
  if (is.null(opts$phyloseq) || is.null(opts$metadata)) {
    stop("--phyloseq and --metadata are required. Use --help for usage.", call. = FALSE)
  }

  inputs <- read_amplistory_inputs(
    phyloseq_path = opts$phyloseq,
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
    negative_column = opts$negative_column,
    negative_regex = opts$negative_regex,
    min_depth = opts$min_depth
  )

  invisible(opts$output)
}
