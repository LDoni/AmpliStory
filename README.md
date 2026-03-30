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

## Outputs

AmpliStory now supports two frontends on top of the same analysis core:

- a portable HTML report for sharing and archiving
- a Shiny app for interactive exploration, filtering, and plot downloads

## Current CLI

```bash
./amplistory --phyloseq object.rds --output amplistory_report.html
./amplistory --input-type qiime2 --feature-table table.qza --taxonomy taxonomy.qza --metadata metadata.tsv --output amplistory_report.html
./amplistory --input-type biom --feature-table table.biom --taxonomy taxonomy.tsv --metadata metadata.tsv --output amplistory_report.html
./amplistory --input-type mothur --feature-table table.shared --taxonomy consensus.taxonomy --metadata metadata.tsv --output amplistory_report.html
```

## Shiny usage

From R:

```r
app <- create_amplistory_app(
  phyloseq_path = "object.rds",
  metadata_path = "metadata.tsv",
  batch_column = "batch"
)
shiny::runApp(app)
```

or directly:

```r
run_amplistory_app(
  phyloseq_path = "object.rds",
  metadata_path = "metadata.tsv",
  batch_column = "batch"
)
```

From the shell:

```bash
./amplistory-shiny --phyloseq object.rds --batch-column batch
```

Real local example:

```bash
./amplistory-shiny --phyloseq /home/userbio/Sea4Blue/phyloseq_obj_ALL.rds --batch-column sequencing --negative-column DNA
```

## Current status

This repository currently contains:

- importer dispatch for `phyloseq`, `QIIME2`, `BIOM`, and `mothur`
- metadata and sample matching
- sample-level QC metrics
- narrative heuristics for low depth, dominance, outliers, negative controls, and simple batch warnings
- HTML report template with metadata-driven plotting and downloadable PNGs
- a Shiny frontend with sample selection, metadata-driven coloring, taxonomic-rank switching, and plot downloads

## Next steps

1. Add example datasets and end-to-end tests.
2. Strengthen batch-effect detection beyond library-size shifts.
3. Add richer compositional summaries and differential views.
4. Add installation instructions for optional importer dependencies like `qiime2R`.
