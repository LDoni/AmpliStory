parse_shiny_args <- function(args) {
  args <- args[args != "--args"]

  opts <- list(
    input_type = "auto",
    phyloseq_path = NULL,
    feature_table_path = NULL,
    taxonomy_path = NULL,
    tree_path = NULL,
    metadata_path = NULL,
    sample_column = NULL,
    batch_column = NULL,
    negative_column = NULL,
    negative_regex = "negative|neg|blank|ntc|control|kit|water",
    min_depth = 5000
  )

  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    value <- if (i < length(args)) args[[i + 1]] else NULL

    if (key %in% c("--input-type") && !is.null(value)) {
      opts$input_type <- value
      i <- i + 2
    } else if (key %in% c("--phyloseq") && !is.null(value)) {
      opts$phyloseq_path <- value
      i <- i + 2
    } else if (key %in% c("--feature-table") && !is.null(value)) {
      opts$feature_table_path <- value
      i <- i + 2
    } else if (key %in% c("--taxonomy") && !is.null(value)) {
      opts$taxonomy_path <- value
      i <- i + 2
    } else if (key %in% c("--tree") && !is.null(value)) {
      opts$tree_path <- value
      i <- i + 2
    } else if (key %in% c("--metadata") && !is.null(value)) {
      opts$metadata_path <- value
      i <- i + 2
    } else if (key %in% c("--sample-column") && !is.null(value)) {
      opts$sample_column <- value
      i <- i + 2
    } else if (key %in% c("--batch-column") && !is.null(value)) {
      opts$batch_column <- value
      i <- i + 2
    } else if (key %in% c("--negative-column") && !is.null(value)) {
      opts$negative_column <- value
      i <- i + 2
    } else if (key %in% c("--negative-regex") && !is.null(value)) {
      opts$negative_regex <- value
      i <- i + 2
    } else if (key %in% c("--min-depth") && !is.null(value)) {
      opts$min_depth <- suppressWarnings(as.numeric(value))
      if (is.na(opts$min_depth)) {
        stop("--min-depth must be numeric.", call. = FALSE)
      }
      i <- i + 2
    } else if (key %in% c("--help", "-h")) {
      cat(
"AmpliStory Shiny launcher\n\n",
"Usage:\n",
"  ./amplistory-shiny --phyloseq object.rds [options]\n",
"  ./amplistory-shiny --input-type qiime2 --feature-table table.qza --metadata metadata.tsv [options]\n\n",
"Options:\n",
"  --input-type TYPE        auto|phyloseq|qiime2|biom|mothur\n",
"  --phyloseq PATH          phyloseq RDS input\n",
"  --feature-table PATH     feature table input\n",
"  --taxonomy PATH          taxonomy sidecar\n",
"  --tree PATH              tree sidecar\n",
"  --metadata PATH          metadata table\n",
"  --sample-column NAME     sample id column in metadata\n",
"  --batch-column NAME      metadata column used for batch interpretation\n",
"  --negative-column NAME   metadata column marking negative controls\n",
"  --negative-regex REGEX   regex fallback for negative controls\n",
"  --min-depth N            minimum depth threshold\n",
"  --help                   show this message\n",
sep = "")
      quit(save = "no", status = 0)
    } else {
      stop(sprintf("Unknown or incomplete option: %s", key), call. = FALSE)
    }
  }

  opts
}

run_amplistory_cli_app <- function(args = commandArgs(trailingOnly = TRUE)) {
  opts <- parse_shiny_args(args)
  do.call(run_amplistory_app, opts)
}
