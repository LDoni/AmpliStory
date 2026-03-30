detect_input_type <- function(input_type = "auto",
                              phyloseq_path = NULL,
                              feature_table_path = NULL) {
  if (!is.null(input_type) && input_type != "auto") {
    return(input_type)
  }
  if (!is.null(phyloseq_path)) {
    return("phyloseq")
  }
  if (!is.null(feature_table_path)) {
    ext <- tolower(tools::file_ext(feature_table_path))
    if (ext == "qza") {
      return("qiime2")
    }
    if (ext == "biom") {
      return("biom")
    }
    if (grepl("shared$", feature_table_path, ignore.case = TRUE)) {
      return("mothur")
    }
  }
  stop("Unable to auto-detect input type. Please specify --input-type.", call. = FALSE)
}

parse_taxonomy_strings <- function(taxonomy_strings) {
  cleaned <- gsub("\\(.*?\\)", "", taxonomy_strings)
  cleaned <- gsub('"', "", cleaned)
  split_tax <- strsplit(cleaned, ";")
  max_len <- max(vapply(split_tax, length, integer(1)))
  ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  if (max_len > length(ranks)) {
    ranks <- c(ranks, paste0("Rank", seq_len(max_len - length(ranks)) + length(ranks)))
  }
  mat <- do.call(rbind, lapply(split_tax, function(x) {
    x <- trimws(x)
    length(x) <- max_len
    x
  }))
  colnames(mat) <- ranks[seq_len(ncol(mat))]
  mat
}

read_taxonomy_table <- function(taxonomy_path) {
  tax <- read_metadata_table(taxonomy_path)
  if (ncol(tax) < 2) {
    stop("Taxonomy table must have at least two columns.", call. = FALSE)
  }
  feature_ids <- as.character(tax[[1]])
  taxonomy_col <- as.character(tax[[ncol(tax)]])
  tax_mat <- parse_taxonomy_strings(taxonomy_col)
  rownames(tax_mat) <- feature_ids
  phyloseq::tax_table(as.matrix(tax_mat))
}

read_tree_if_present <- function(tree_path) {
  if (is.null(tree_path)) {
    return(NULL)
  }
  if (!requireNamespace("ape", quietly = TRUE)) {
    stop("Package 'ape' is required to import tree files.", call. = FALSE)
  }
  ape::read.tree(tree_path)
}

import_phyloseq_inputs <- function(phyloseq_path, metadata_path = NULL, sample_column = NULL) {
  ps <- readRDS(phyloseq_path)
  if (!inherits(ps, "phyloseq")) {
    stop("The provided RDS file does not contain a phyloseq object.", call. = FALSE)
  }

  if (!is.null(metadata_path)) {
    normalized <- normalize_metadata(read_metadata_table(metadata_path), sample_column)
    metadata <- normalized$metadata
    sample_column <- normalized$sample_column
  } else if (!is.null(phyloseq::sample_data(ps, errorIfNULL = FALSE))) {
    metadata <- metadata_from_phyloseq(ps)
    sample_column <- "sample_id"
  } else {
    metadata <- blank_metadata_from_phyloseq(ps)
    sample_column <- "sample_id"
  }

  list(
    phyloseq = ps,
    metadata = metadata,
    sample_column = sample_column,
    input_type = "phyloseq"
  )
}

import_biom_inputs <- function(feature_table_path,
                               metadata_path = NULL,
                               taxonomy_path = NULL,
                               tree_path = NULL,
                               sample_column = NULL) {
  if (!requireNamespace("biomformat", quietly = TRUE)) {
    stop("Package 'biomformat' is required to import BIOM tables.", call. = FALSE)
  }

  biom <- biomformat::read_biom(feature_table_path)
  counts <- biomformat::biom_data(biom)
  otu <- phyloseq::otu_table(as.matrix(counts), taxa_are_rows = TRUE)
  ps <- phyloseq::phyloseq(otu)

  if (!is.null(taxonomy_path)) {
    ps <- phyloseq::merge_phyloseq(ps, read_taxonomy_table(taxonomy_path))
  }
  tree <- read_tree_if_present(tree_path)
  if (!is.null(tree)) {
    ps <- phyloseq::merge_phyloseq(ps, phyloseq::phy_tree(tree))
  }

  if (!is.null(metadata_path)) {
    normalized <- normalize_metadata(read_metadata_table(metadata_path), sample_column)
    metadata <- normalized$metadata
    sample_column <- normalized$sample_column
  } else {
    metadata <- blank_metadata_from_phyloseq(ps)
    sample_column <- "sample_id"
  }

  list(
    phyloseq = ps,
    metadata = metadata,
    sample_column = sample_column,
    input_type = "biom"
  )
}

import_mothur_inputs <- function(feature_table_path,
                                 metadata_path = NULL,
                                 taxonomy_path = NULL,
                                 tree_path = NULL,
                                 sample_column = NULL) {
  shared <- read_metadata_table(feature_table_path)
  required_cols <- c("Group", "numOtus")
  if (!all(required_cols %in% colnames(shared))) {
    stop("Mothur shared file must contain Group and numOtus columns.", call. = FALSE)
  }

  otu_cols <- setdiff(colnames(shared), c("label", "Group", "numOtus"))
  count_df <- shared[, otu_cols, drop = FALSE]
  count_mat <- t(as.matrix(data.frame(lapply(count_df, as.numeric), check.names = FALSE)))
  colnames(count_mat) <- as.character(shared$Group)
  rownames(count_mat) <- otu_cols
  ps <- phyloseq::phyloseq(phyloseq::otu_table(count_mat, taxa_are_rows = TRUE))

  if (!is.null(taxonomy_path)) {
    ps <- phyloseq::merge_phyloseq(ps, read_taxonomy_table(taxonomy_path))
  }
  tree <- read_tree_if_present(tree_path)
  if (!is.null(tree)) {
    ps <- phyloseq::merge_phyloseq(ps, phyloseq::phy_tree(tree))
  }

  if (!is.null(metadata_path)) {
    normalized <- normalize_metadata(read_metadata_table(metadata_path), sample_column)
    metadata <- normalized$metadata
    sample_column <- normalized$sample_column
  } else {
    metadata <- blank_metadata_from_phyloseq(ps)
    sample_column <- "sample_id"
  }

  list(
    phyloseq = ps,
    metadata = metadata,
    sample_column = sample_column,
    input_type = "mothur"
  )
}

import_qiime2_inputs <- function(feature_table_path,
                                 metadata_path = NULL,
                                 taxonomy_path = NULL,
                                 tree_path = NULL,
                                 sample_column = NULL) {
  if (!requireNamespace("qiime2R", quietly = TRUE)) {
    stop("Package 'qiime2R' is required to import QIIME2 artifacts.", call. = FALSE)
  }
  if (is.null(metadata_path)) {
    stop("QIIME2 import currently requires --metadata so sample metadata can be attached.", call. = FALSE)
  }

  ps <- qiime2R::qza_to_phyloseq(
    features = feature_table_path,
    taxonomy = taxonomy_path,
    tree = tree_path,
    metadata = metadata_path
  )

  normalized <- normalize_metadata(read_metadata_table(metadata_path), sample_column)
  metadata <- normalized$metadata
  sample_column <- normalized$sample_column

  list(
    phyloseq = ps,
    metadata = metadata,
    sample_column = sample_column,
    input_type = "qiime2"
  )
}

import_amplistory_inputs <- function(input_type = "auto",
                                     phyloseq_path = NULL,
                                     feature_table_path = NULL,
                                     taxonomy_path = NULL,
                                     tree_path = NULL,
                                     metadata_path = NULL,
                                     sample_column = NULL) {
  resolved_type <- detect_input_type(input_type, phyloseq_path, feature_table_path)

  if (resolved_type == "phyloseq") {
    return(import_phyloseq_inputs(phyloseq_path, metadata_path, sample_column))
  }
  if (resolved_type == "biom") {
    return(import_biom_inputs(feature_table_path, metadata_path, taxonomy_path, tree_path, sample_column))
  }
  if (resolved_type == "mothur") {
    return(import_mothur_inputs(feature_table_path, metadata_path, taxonomy_path, tree_path, sample_column))
  }
  if (resolved_type == "qiime2") {
    return(import_qiime2_inputs(feature_table_path, metadata_path, taxonomy_path, tree_path, sample_column))
  }

  stop(sprintf("Unsupported input type: %s", resolved_type), call. = FALSE)
}
