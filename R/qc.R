safe_shannon <- function(x) {
  x <- x[x > 0]
  total <- sum(x)
  if (total <= 0) {
    return(0)
  }
  p <- x / total
  -sum(p * log(p))
}

detect_negative_controls <- function(metadata, negative_column = NULL, negative_regex = "negative|neg|blank|ntc|control|kit|water") {
  if (!is.null(negative_column) && negative_column %in% colnames(metadata)) {
    idx <- grepl(negative_regex, metadata[[negative_column]], ignore.case = TRUE)
    return(rownames(metadata)[idx])
  }

  matches <- rep(FALSE, nrow(metadata))
  for (column in colnames(metadata)) {
    matches <- matches | grepl(negative_regex, metadata[[column]], ignore.case = TRUE)
  }
  rownames(metadata)[matches]
}

compute_qc_metrics <- function(ps) {
  counts <- as(phyloseq::otu_table(ps), "matrix")
  if (phyloseq::taxa_are_rows(ps)) {
    counts <- t(counts)
  }

  reads <- rowSums(counts)
  richness <- rowSums(counts > 0)
  shannon <- apply(counts, 1, safe_shannon)
  dominance <- apply(counts, 1, function(x) {
    total <- sum(x)
    if (total <= 0) {
      return(0)
    }
    max(x) / total
  })

  data.frame(
    sample_id = rownames(counts),
    reads = as.numeric(reads),
    richness = as.numeric(richness),
    shannon = as.numeric(shannon),
    dominance = as.numeric(dominance),
    stringsAsFactors = FALSE
  )
}

detect_qc_flags <- function(metrics,
                            metadata,
                            min_depth = 5000,
                            batch_column = NULL,
                            negative_column = NULL,
                            negative_regex = "negative|neg|blank|ntc|control|kit|water") {
  median_depth <- stats::median(metrics$reads)
  low_depth_threshold <- max(min_depth, median_depth * 0.2)

  alerts <- data.frame(
    sample_id = character(),
    severity = character(),
    message = character(),
    stringsAsFactors = FALSE
  )
  narratives <- character()

  low_depth_samples <- metrics$sample_id[metrics$reads < low_depth_threshold]
  if (length(low_depth_samples) > 0) {
    alerts <- rbind(
      alerts,
      data.frame(
        sample_id = low_depth_samples,
        severity = "warning",
        message = paste("Sample", low_depth_samples, "has insufficient sequencing depth for robust comparisons."),
        stringsAsFactors = FALSE
      )
    )
    narratives <- c(
      narratives,
      sprintf("%d samples fall below the operational depth threshold of %.0f reads.", length(low_depth_samples), low_depth_threshold)
    )
  }

  dominance_samples <- metrics$sample_id[metrics$dominance >= 0.6]
  if (length(dominance_samples) > 0) {
    narratives <- c(
      narratives,
      sprintf("Observed diversity is strongly dominated by a few highly abundant taxa in %d samples.", length(dominance_samples))
    )
  }

  richness_mad <- stats::mad(metrics$richness)
  if (!is.na(richness_mad) && richness_mad > 0) {
    z <- 0.6745 * (metrics$richness - stats::median(metrics$richness)) / richness_mad
    outliers <- metrics$sample_id[abs(z) > 2.5]
    if (length(outliers) > 0) {
      alerts <- rbind(
        alerts,
        data.frame(
          sample_id = outliers,
          severity = "warning",
          message = paste("Sample", outliers, "shows atypical observed richness relative to the dataset."),
          stringsAsFactors = FALSE
        )
      )
      narratives <- c(
        narratives,
        sprintf("Richness outliers are present: %s.", paste(outliers, collapse = ", "))
      )
    }
  }

  negatives <- detect_negative_controls(metadata, negative_column, negative_regex)
  if (length(negatives) > 0) {
    neg_metrics <- metrics[metrics$sample_id %in% negatives, , drop = FALSE]
    flagged_neg <- neg_metrics$sample_id[neg_metrics$reads >= max(100, stats::median(metrics$reads) * 0.01)]
    if (length(flagged_neg) > 0) {
      alerts <- rbind(
        alerts,
        data.frame(
          sample_id = flagged_neg,
          severity = "critical",
          message = paste("Negative control", flagged_neg, "shows a signal incompatible with a clean blank."),
          stringsAsFactors = FALSE
        )
      )
      narratives <- c(
        narratives,
        "Negative controls show a signal compatible with contamination, carry-over, or index hopping."
      )
    }
  }

  if (!is.null(batch_column) && batch_column %in% colnames(metadata)) {
    idx <- match(metrics$sample_id, rownames(metadata))
    batch_values <- as.character(metadata[idx, batch_column, drop = TRUE])
    valid <- !is.na(batch_values) & batch_values != ""
    if (sum(valid) >= 2) {
      batch_means <- stats::aggregate(metrics$reads[valid], list(batch = batch_values[valid]), mean)
      if (nrow(batch_means) >= 2) {
        spread <- max(batch_means$x) / max(1, min(batch_means$x))
        if (is.finite(spread) && spread >= 2) {
          narratives <- c(
            narratives,
            sprintf("Batch %s shows a shift compatible with a technical effect.", as.character(batch_means$batch[which.max(batch_means$x)]))
          )
        }
      }
    }
  }

  if (length(narratives) == 0) {
    narratives <- "The dataset looks broadly coherent under the current QC heuristics, with no dominant red flags."
  }

  list(
    alerts = alerts,
    narratives = narratives,
    low_depth_threshold = low_depth_threshold,
    negative_controls = negatives
  )
}
