harmonize_phyloseq_metadata <- function(ps, metadata) {
  ps_samples <- as.character(phyloseq::sample_names(ps))
  md_samples <- as.character(rownames(metadata))
  common <- intersect(ps_samples, md_samples)

  if (length(common) == 0) {
    stop("No shared sample IDs were found between phyloseq and metadata.", call. = FALSE)
  }

  dropped_from_ps <- setdiff(ps_samples, common)
  dropped_from_md <- setdiff(md_samples, common)

  ps_h <- phyloseq::prune_samples(common, ps)
  md_h <- metadata[common, , drop = FALSE]

  list(
    phyloseq = ps_h,
    metadata = md_h,
    matched_samples = common,
    dropped_phyloseq = dropped_from_ps,
    dropped_metadata = dropped_from_md
  )
}
