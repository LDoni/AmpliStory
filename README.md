# AmpliStory

AmpliStory is a standalone R package for narrative QC and biostatistical reporting on `phyloseq` objects. It is designed as a downstream companion to workflows like AmpWrap, not as part of the pipeline itself.

## Goal

Take a processed community dataset plus sample metadata and produce a readable HTML report that highlights what is in the samples, which taxa dominate, what broad community patterns are visible, and which samples or controls deserve caution.

## Supported Inputs

- `phyloseq` `.rds`
- `QIIME2` feature tables via `.qza` plus optional taxonomy/tree artifacts
- `BIOM` feature tables plus optional taxonomy/tree sidecars
- `mothur` `.shared` tables plus optional taxonomy/tree sidecars

Internally, every importer is normalized to a `phyloseq` object before QC and report rendering.

## Current package layout

- `R/`: core functions for I/O, harmonization, importers, QC, report generation, and CLI parsing
- `inst/rmarkdown/templates/amplistory/`: report template used to render the HTML report
- `amplistory`: CLI wrapper for local use before package installation

## Current CLI

```bash
./amplistory --phyloseq object.rds --output amplistory_report.html
./amplistory --input-type qiime2 --feature-table table.qza --taxonomy taxonomy.qza --metadata metadata.tsv --output amplistory_report.html
./amplistory --input-type biom --feature-table table.biom --taxonomy taxonomy.tsv --metadata metadata.tsv --output amplistory_report.html
./amplistory --input-type mothur --feature-table table.shared --taxonomy consensus.taxonomy --metadata metadata.tsv --output amplistory_report.html
```

## Status

This repository currently contains a working package skeleton with:

- importer dispatch for `phyloseq`, `QIIME2`, `BIOM`, and `mothur`
- metadata and sample matching
- sample-level QC metrics
- narrative heuristics for low depth, dominance, outliers, negative controls, and simple batch warnings
- HTML report template with core plots and tables

## Next steps

1. Add an example dataset and end-to-end tests for each importer.
2. Strengthen batch-effect detection beyond library-size shifts.
3. Add stacked barplots at configurable taxonomic ranks.
4. Add installation instructions for optional importer dependencies like `qiime2R`.
