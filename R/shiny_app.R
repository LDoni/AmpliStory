resolve_palette_values <- function(name, n) {
  n <- max(1, n)
  if (name %in% c("viridis", "magma", "plasma", "inferno")) {
    fn <- get(name, asNamespace("viridisLite"))
    return(fn(n))
  }
  if (name %in% rownames(RColorBrewer::brewer.pal.info)) {
    max_n <- RColorBrewer::brewer.pal.info[name, "maxcolors"]
    base_cols <- RColorBrewer::brewer.pal(min(max_n, max(3, min(n, max_n))), name)
    if (n <= length(base_cols)) {
      return(base_cols[seq_len(n)])
    }
    return(grDevices::colorRampPalette(base_cols)(n))
  }
  viridisLite::viridis(n)
}

build_composition_long <- function(ps, rank = "Genus", top_n = 10) {
  if (is.null(phyloseq::tax_table(ps, errorIfNULL = FALSE))) {
    return(NULL)
  }

  counts <- as(phyloseq::otu_table(ps), "matrix")
  if (phyloseq::taxa_are_rows(ps)) {
    counts <- t(counts)
  }
  rel <- sweep(counts, 1, rowSums(counts), "/", check.margin = FALSE)
  rel[!is.finite(rel)] <- 0
  tax <- as.data.frame(as(phyloseq::tax_table(ps), "matrix"), stringsAsFactors = FALSE)
  rank_col <- if (rank %in% colnames(tax)) rank else if ("Genus" %in% colnames(tax)) "Genus" else colnames(tax)[ncol(tax)]
  labels <- tax[match(colnames(rel), rownames(tax)), rank_col]
  labels[is.na(labels) | labels == ""] <- colnames(rel)[is.na(labels) | labels == ""]
  grouped <- rowsum(t(rel), group = labels)
  composition_df <- t(grouped)
  composition_df <- composition_df[, order(colSums(composition_df), decreasing = TRUE), drop = FALSE]
  top_n <- min(top_n, ncol(composition_df))
  keep_taxa <- colnames(composition_df)[seq_len(top_n)]
  collapsed <- composition_df[, keep_taxa, drop = FALSE]
  if (ncol(composition_df) > top_n) {
    collapsed <- cbind(collapsed, Other = rowSums(composition_df[, setdiff(colnames(composition_df), keep_taxa), drop = FALSE]))
  }
  long_df <- as.data.frame(collapsed, stringsAsFactors = FALSE)
  long_df$sample_id <- rownames(long_df)
  long_df <- reshape(
    long_df,
    varying = setdiff(colnames(long_df), "sample_id"),
    v.names = "abundance",
    timevar = "taxon",
    times = setdiff(colnames(long_df), "sample_id"),
    direction = "long"
  )
  rownames(long_df) <- NULL
  long_df
}

build_ordination_df <- function(ps, metadata) {
  counts <- as(phyloseq::otu_table(ps), "matrix")
  if (phyloseq::taxa_are_rows(ps)) {
    counts <- t(counts)
  }
  rel <- sweep(counts, 1, rowSums(counts), "/", check.margin = FALSE)
  rel[!is.finite(rel)] <- 0
  if (nrow(rel) < 3 || ncol(rel) < 2) {
    return(NULL)
  }
  bc <- vegan::vegdist(rel, method = "bray")
  ord <- stats::cmdscale(bc, k = 2, eig = TRUE)
  ordination_df <- data.frame(
    sample_id = rownames(ord$points),
    Axis1 = ord$points[, 1],
    Axis2 = ord$points[, 2],
    stringsAsFactors = FALSE
  )
  extra_md <- metadata[ordination_df$sample_id, setdiff(colnames(metadata), "sample_id"), drop = FALSE]
  cbind(ordination_df, extra_md)
}

create_amplistory_app <- function(input_type = "auto",
                                  phyloseq_path = NULL,
                                  feature_table_path = NULL,
                                  taxonomy_path = NULL,
                                  tree_path = NULL,
                                  metadata_path = NULL,
                                  sample_column = NULL,
                                  batch_column = NULL,
                                  negative_column = NULL,
                                  negative_regex = "negative|neg|blank|ntc|control|kit|water",
                                  min_depth = 5000) {
  if (!requireNamespace("shiny", quietly = TRUE)) {
    stop("Package 'shiny' is required to run the app.", call. = FALSE)
  }
  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop("Package 'plotly' is required to run the app.", call. = FALSE)
  }

  inputs <- read_amplistory_inputs(
    input_type = input_type,
    phyloseq_path = phyloseq_path,
    feature_table_path = feature_table_path,
    taxonomy_path = taxonomy_path,
    tree_path = tree_path,
    metadata_path = metadata_path,
    sample_column = sample_column
  )
  harmonized <- harmonize_phyloseq_metadata(inputs$phyloseq, inputs$metadata)
  metadata <- harmonized$metadata
  sample_ids <- rownames(metadata)
  metadata_columns <- c("None", colnames(metadata))
  taxonomy_available <- !is.null(phyloseq::tax_table(harmonized$phyloseq, errorIfNULL = FALSE))
  tax_ranks <- if (taxonomy_available) colnames(as(phyloseq::tax_table(harmonized$phyloseq), "matrix")) else "Genus"
  if (length(tax_ranks) == 0) {
    tax_ranks <- "Genus"
  }

  ui <- shiny::fluidPage(
    shiny::titlePanel("AmpliStory Explore"),
    shiny::sidebarLayout(
      shiny::sidebarPanel(
        shiny::selectizeInput("samples", "Samples", choices = sample_ids, selected = sample_ids, multiple = TRUE),
        shiny::selectInput("alpha_color", "Alpha color column", choices = metadata_columns, selected = if (!is.null(batch_column) && batch_column %in% colnames(metadata)) batch_column else "None"),
        shiny::selectInput("beta_color", "Beta color column", choices = metadata_columns, selected = if (!is.null(batch_column) && batch_column %in% colnames(metadata)) batch_column else "None"),
        shiny::selectInput("composition_rank", "Composition rank", choices = tax_ranks, selected = if ("Genus" %in% tax_ranks) "Genus" else tax_ranks[[1]]),
        shiny::selectInput("palette", "Palette", choices = c("viridis", "magma", "plasma", "inferno", "Set2", "Dark2", "Paired"), selected = "viridis"),
        shiny::numericInput("min_depth", "Minimum depth threshold", value = min_depth, min = 0, step = 100),
        shiny::downloadButton("download_alpha", "Download alpha plot"),
        shiny::downloadButton("download_beta", "Download beta plot"),
        shiny::downloadButton("download_composition", "Download composition plot"),
        width = 3
      ),
      shiny::mainPanel(
        shiny::tabsetPanel(
          shiny::tabPanel("General",
            shiny::uiOutput("summary_ui"),
            shiny::plotOutput("depth_plot", height = "360px"),
            shiny::tableOutput("alerts_table")
          ),
          shiny::tabPanel("Alpha",
            shiny::plotOutput("alpha_plot", height = "420px"),
            shiny::tableOutput("alpha_table")
          ),
          shiny::tabPanel("Beta",
            plotly::plotlyOutput("beta_plot", height = "480px")
          ),
          shiny::tabPanel("Composition",
            shiny::plotOutput("composition_plot", height = "480px"),
            shiny::tableOutput("composition_table")
          )
        ),
        width = 9
      )
    )
  )

  server <- function(input, output, session) {
    filtered <- shiny::reactive({
      shiny::req(input$samples)
      keep <- intersect(input$samples, rownames(metadata))
      shiny::validate(shiny::need(length(keep) > 0, "Select at least one sample."))
      list(
        ps = phyloseq::prune_samples(keep, harmonized$phyloseq),
        metadata = metadata[keep, , drop = FALSE]
      )
    })

    metrics_data <- shiny::reactive({
      compute_qc_metrics(filtered()$ps)
    })

    qc_data <- shiny::reactive({
      detect_qc_flags(
        metrics = metrics_data(),
        metadata = filtered()$metadata,
        min_depth = input$min_depth,
        batch_column = if (batch_column %in% colnames(filtered()$metadata)) batch_column else NULL,
        negative_column = if (!is.null(negative_column) && negative_column %in% colnames(filtered()$metadata)) negative_column else NULL,
        negative_regex = negative_regex
      )
    })

    plot_metrics <- shiny::reactive({
      m <- metrics_data()
      extra_cols <- setdiff(colnames(filtered()$metadata), colnames(m))
      cbind(m, filtered()$metadata[match(m$sample_id, rownames(filtered()$metadata)), extra_cols, drop = FALSE])
    })

    alpha_plot_obj <- shiny::reactive({
      pm <- plot_metrics()
      color_col <- input$alpha_color
      p <- ggplot2::ggplot(pm, ggplot2::aes(x = reads, y = shannon))
      if (!is.null(color_col) && color_col != "None" && color_col %in% colnames(pm)) {
        lev <- unique(as.character(pm[[color_col]]))
        cols <- resolve_palette_values(input$palette, length(lev))
        p <- p +
          ggplot2::geom_point(ggplot2::aes_string(color = color_col), size = 3, alpha = 0.85) +
          ggplot2::scale_color_manual(values = stats::setNames(cols, lev))
      } else {
        p <- p + ggplot2::geom_point(color = "#157a6e", size = 3, alpha = 0.85)
      }
      p +
        ggplot2::labs(x = "Reads", y = "Shannon diversity", title = "Depth versus Shannon diversity") +
        ggplot2::theme_minimal(base_size = 12)
    })

    beta_plot_obj <- shiny::reactive({
      ord_df <- build_ordination_df(filtered()$ps, filtered()$metadata)
      shiny::validate(shiny::need(!is.null(ord_df), "Beta diversity ordination requires at least 3 samples and 2 taxa."))
      color_col <- input$beta_color
      p <- ggplot2::ggplot(ord_df, ggplot2::aes(x = Axis1, y = Axis2, text = sample_id))
      if (!is.null(color_col) && color_col != "None" && color_col %in% colnames(ord_df)) {
        lev <- unique(as.character(ord_df[[color_col]]))
        cols <- resolve_palette_values(input$palette, length(lev))
        p <- p +
          ggplot2::geom_point(ggplot2::aes_string(color = color_col), size = 3.2, alpha = 0.9) +
          ggplot2::scale_color_manual(values = stats::setNames(cols, lev))
      } else {
        p <- p + ggplot2::geom_point(color = "#1f5aa6", size = 3.2, alpha = 0.9)
      }
      p +
        ggplot2::labs(title = "Bray-Curtis PCoA", x = "Axis 1", y = "Axis 2") +
        ggplot2::theme_minimal(base_size = 12)
    })

    composition_plot_obj <- shiny::reactive({
      long_df <- build_composition_long(filtered()$ps, rank = input$composition_rank, top_n = 10)
      shiny::validate(shiny::need(!is.null(long_df), "No taxonomy table is available in the phyloseq object."))
      long_df$sample_id <- factor(long_df$sample_id, levels = metrics_data()$sample_id)
      ggplot2::ggplot(long_df, ggplot2::aes(x = sample_id, y = abundance, fill = taxon)) +
        ggplot2::geom_col(width = 0.9) +
        ggplot2::labs(x = NULL, y = "Relative abundance", title = paste("Top", input$composition_rank, "composition by sample")) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1))
    })

    output$summary_ui <- shiny::renderUI({
      qc <- qc_data()
      tags <- lapply(qc$narratives, function(x) shiny::tags$li(x))
      shiny::tags$div(class = "lead", shiny::tags$ul(tags))
    })

    output$depth_plot <- shiny::renderPlot({
      pm <- plot_metrics()
      qc <- qc_data()
      pm$sample_id <- factor(pm$sample_id, levels = pm$sample_id[order(pm$reads, decreasing = TRUE)])
      ggplot2::ggplot(pm, ggplot2::aes(x = sample_id, y = reads, fill = reads < qc$low_depth_threshold)) +
        ggplot2::geom_col() +
        ggplot2::geom_hline(yintercept = qc$low_depth_threshold, linetype = 2, color = "#b42318") +
        ggplot2::scale_fill_manual(values = c("TRUE" = "#cf4c39", "FALSE" = "#1f5aa6")) +
        ggplot2::labs(x = NULL, y = "Reads", title = "Sequencing depth by sample") +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1), legend.position = "none")
    })

    output$alerts_table <- shiny::renderTable({
      alerts <- qc_data()$alerts
      if (nrow(alerts) == 0) {
        data.frame(severity = "info", message = "No critical alerts were produced by the current rule set.")
      } else {
        alerts
      }
    })

    output$alpha_plot <- shiny::renderPlot({
      alpha_plot_obj()
    })

    output$alpha_table <- shiny::renderTable({
      plot_metrics()[, c("sample_id", "reads", "richness", "shannon", "dominance"), drop = FALSE]
    })

    output$beta_plot <- plotly::renderPlotly({
      plotly::ggplotly(beta_plot_obj())
    })

    output$composition_plot <- shiny::renderPlot({
      composition_plot_obj()
    })

    output$composition_table <- shiny::renderTable({
      top_taxa_table(filtered()$ps, rank = input$composition_rank, top_n = 10)
    })

    output$download_alpha <- shiny::downloadHandler(
      filename = function() "amplistory_alpha_plot.png",
      content = function(file) {
        ggplot2::ggsave(file, plot = alpha_plot_obj(), width = 10, height = 5, dpi = 150)
      }
    )

    output$download_beta <- shiny::downloadHandler(
      filename = function() "amplistory_beta_plot.png",
      content = function(file) {
        ggplot2::ggsave(file, plot = beta_plot_obj(), width = 10, height = 5, dpi = 150)
      }
    )

    output$download_composition <- shiny::downloadHandler(
      filename = function() "amplistory_composition_plot.png",
      content = function(file) {
        ggplot2::ggsave(file, plot = composition_plot_obj(), width = 12, height = 5.5, dpi = 150)
      }
    )
  }

  shiny::shinyApp(ui = ui, server = server)
}

run_amplistory_app <- function(...) {
  app <- create_amplistory_app(...)
  shiny::runApp(app)
}
