# AmpliStory

AmpliStory is a standalone R package for narrative QC and biostatistical reporting on `phyloseq` objects. It is designed as a downstream companion to workflows like AmpWrap, not as part of the pipeline itself.

## Goal

Take a processed `phyloseq` object plus sample metadata and produce a readable HTML report that highlights what is in the samples, which taxa dominate, what broad community patterns are visible, and which samples or controls deserve caution.

## MVP

- input: `phyloseq` object in `.rds` format
- input: metadata table in `.tsv` or `.csv`
- output: HTML report
- focus: sample QC, dominant taxa, broad composition patterns, outliers, low-depth samples, and simple control or batch diagnostics

## Current package layout

- `R/`: core functions for I/O, harmonization, QC, report generation, and CLI parsing
- `inst/rmarkdown/templates/amplistory/`: report template used to render the HTML report
- `amplistory`: CLI wrapper for local use before package installation

## Current API

```r
inputs <- read_amplistory_inputs("object.rds", "metadata.tsv")
render_amplistory_report(
  ps = inputs$phyloseq,
  metadata = inputs$metadata,
  output_file = "amplistory_report.html"
)
```

## Current CLI

```bash
./amplistory   --phyloseq object.rds   --metadata metadata.tsv   --output amplistory_report.html   --batch-column batch   --group-column habitat
```

## Status

This repository currently contains the first working package skeleton:

- metadata and `phyloseq` matching
- sample-level QC metrics
- narrative heuristics for low depth, dominance, outliers, negative controls, and simple batch warnings
- HTML report template with core plots and tables

## Next steps

1. Add an example dataset and an end-to-end rendering test.
2. Strengthen batch-effect detection beyond library-size shifts.
3. Add stacked barplots at configurable taxonomic ranks.
4. Add package installation instructions and dependency checks.
