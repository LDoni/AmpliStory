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

  candidates <- c("SampleID", "sample_id", "sample", "Sample", "sample_name", "#SampleID")
  match <- candidates[candidates %in% colnames(metadata)]
  if (length(match) > 0) {
    return(match[[1]])
  }

  colnames(metadata)[[1]]
}

normalize_metadata <- function(metadata, sample_column = NULL) {
  if (nrow(metadata) == 0) {
    stop("Metadata table is empty.", call. = FALSE)
  }

  sample_column <- detect_sample_column(metadata, sample_column)
  metadata[[sample_column]] <- as.character(metadata[[sample_column]])
  rownames(metadata) <- metadata[[sample_column]]

  list(
    metadata = metadata,
    sample_column = sample_column
  )
}

metadata_from_phyloseq <- function(ps) {
  md <- as.data.frame(phyloseq::sample_data(ps), stringsAsFactors = FALSE)
  md$sample_id <- phyloseq::sample_names(ps)
  md <- md[, c("sample_id", setdiff(colnames(md), "sample_id")), drop = FALSE]
  rownames(md) <- md$sample_id
  md
}

blank_metadata_from_phyloseq <- function(ps) {
  sample_ids <- as.character(phyloseq::sample_names(ps))
  md <- data.frame(sample_id = sample_ids, stringsAsFactors = FALSE)
  rownames(md) <- md$sample_id
  md
}

read_amplistory_inputs <- function(input_type = "auto",
                                   phyloseq_path = NULL,
                                   feature_table_path = NULL,
                                   taxonomy_path = NULL,
                                   tree_path = NULL,
                                   metadata_path = NULL,
                                   sample_column = NULL) {
  import_amplistory_inputs(
    input_type = input_type,
    phyloseq_path = phyloseq_path,
    feature_table_path = feature_table_path,
    taxonomy_path = taxonomy_path,
    tree_path = tree_path,
    metadata_path = metadata_path,
    sample_column = sample_column
  )
}
