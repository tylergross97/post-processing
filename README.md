# post-processing

Nextflow DSL2 pipeline for neoantigen candidate prioritisation. Steps 7 and 8 of the neoantigen prediction workflow.

## Overview

Takes outputs from four upstream pipelines and produces a ranked list of neoantigen candidates with expression, binding affinity, and tumour clonality annotations.

```
variants_expression CSV  ──┐
binding_predictions TSV  ──┼─► NEOANTIGEN_DOWNSTREAM ──► merged candidates ──► TERTIARY ──► filtered_variants.csv
purecn_variants CSV      ──┘                                                        ▲
                                                                            (clonality join)
```

**Step 7 — NEOANTIGEN_DOWNSTREAM**
- Filters variants to PASS calls with expression > 0
- Merges with MHC-I binding predictions (rank < 0.5)
- Maps Ensembl gene IDs to HGNC symbols via MyGene.info
- Outputs merged candidate table + QC plots

**Step 8 — TERTIARY**
- Joins merged candidates with PureCN cancer cell fraction (CCF) estimates
- Filters to high-impact consequence types (frameshift, inframe deletion, missense)
- Outputs final prioritised variant table

## Inputs

The pipeline takes a samplesheet CSV via `--input`:

```csv
sample_id,variants_expression,binding_predictions,purecn_path
PID262622_T,s3://bucket/vcf_expression_annotator/vcf_to_csv/PID262622_T_neoantigen.csv,s3://bucket/epitopeprediction/predictions/PID262622_T.tsv,s3://bucket/purecn/purecn/PID262622_T_purecn_output_variants.csv
```

| Column | Source pipeline | Description |
|--------|----------------|-------------|
| `sample_id` | — | Sample identifier |
| `variants_expression` | vcf-expression-annotator | Expression-annotated variant CSV |
| `binding_predictions` | nf-core/epitopeprediction | Binding predictions TSV |
| `purecn_path` | nextflow-purecn | PureCN per-variant CCF CSV |

## Outputs

| File | Process | Description |
|------|---------|-------------|
| `{sample_id}/merged_df_final2.csv` | NEOANTIGEN_DOWNSTREAM | Variants merged with binding predictions |
| `{sample_id}/*.csv` | NEOANTIGEN_DOWNSTREAM | Intermediate tables |
| `{sample_id}/*.png` | NEOANTIGEN_DOWNSTREAM | QC plots (expression density, AF distribution, etc.) |
| `{sample_id}_filtered_variants.csv` | TERTIARY | Final prioritised neoantigen candidates |
| `{sample_id}_key_columns_hist.png` | TERTIARY | Histogram of key scoring columns |

## Usage

```bash
nextflow run tylergross97/post-processing \
    --input samplesheet.csv \
    --outdir results \
    -profile wave
```

### On Seqera Platform

The pipeline is configured on the launchpad. Pass the samplesheet as a Seqera Dataset via `--input`.

## Parameters

| Parameter | Required | Default | Description |
|-----------|----------|---------|-------------|
| `--input` | Yes | — | Path or dataset:// URI to the samplesheet CSV |
| `--outdir` | No | `results` | Output directory |

## Container

Both processes use a frozen Wave container built from `environment.yml`:

```
community.wave.seqera.io/library/python_pandas_numpy_matplotlib_pruned:a0f64479063f7592
```

Packages: `python=3.11`, `pandas`, `numpy`, `matplotlib`, `seaborn`, `scikit-learn`, `mygene`

## Resource requirements

| Label | CPUs | Memory |
|-------|------|--------|
| `process_medium` (NEOANTIGEN_DOWNSTREAM) | 4 | 16 GB |
| `process_low` (TERTIARY) | 2 | 8 GB |

## Pipeline position

This pipeline is step 7+8 of the neoantigen prediction workflow, orchestrated by [neoantigen-prefect](https://github.com/tylergross97/neoantigen-prefect):

```
sarek (1) ──► vcf-expression-annotator (4) ──►
hlatyping (2) ──► epitopeprediction (5) ──────► post-processing (7+8)
rnaseq (3) ──────────────────────────────►
sarek (1) ──► nextflow-purecn (6) ───────►
```
