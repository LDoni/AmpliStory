detect_delimiter <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("tsv", "txt")) {
    return("\t")
  }
  ","
}

read_metadata_table <- function(path) {
  utils::read.table(
    file = path,
    sep = detect_delimiter(path),
    header = TRUE,
    quote = "\"",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

detect_sample_column <- function(metadata, sample_column = NULL) {
  if (!is.null(sample_column) && sample_column %in% colnames(metadata)) {
    return(sample_column)
  }

  candidates <- c("SampleID", "sample_id", "sample", "Sample", "sample_name")
  match <- candidates[candidates %in% colnames(metadata)]
  if (length(match) > 0) {
    return(match[[1]])
  }

  colnames(metadata)[[1]]
}

read_amplistory_inputs <- function(phyloseq_path, metadata_path, sample_column = NULL) {
  ps <- readRDS(phyloseq_path)
  if (!inherits(ps, "phyloseq")) {
    stop("The provided RDS file does not contain a phyloseq object.", call. = FALSE)
  }

  metadata <- read_metadata_table(metadata_path)
  sample_column <- detect_sample_column(metadata, sample_column)
  metadata[[sample_column]] <- as.character(metadata[[sample_column]])
  rownames(metadata) <- metadata[[sample_column]]

  list(
    phyloseq = ps,
    metadata = metadata,
    sample_column = sample_column
  )
}
