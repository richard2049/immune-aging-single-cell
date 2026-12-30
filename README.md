# Immune Aging Single-Cell

**How do immune-cell composition and gene expression in human peripheral blood
immune cells vary with age, and how accurately can single-cell RNA profiles
predict chronological age?**

This project reanalyzes the Blood Age Atlas using a reproducible Snakemake
workflow. It accounts for repeated blood draws from the same person and
distinguishes cell frequencies, RNA associations, and prediction performance.

[![CI on main](https://github.com/richard2049/immune-aging-single-cell/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/richard2049/immune-aging-single-cell/actions/workflows/ci.yml)

The source atlas includes **317 visits from 166 people aged 25–85**. The
maintained profile selected **1 million cells** from the deposited PBMC count
matrix. Composition and prediction each used **316 visits from 166 people**.
Eligibility varies by analysis. [Study and data access](docs/real_data.md#blood-age-atlas-inputs)

## Selected results

| Question | Reviewed finding |
| --- | --- |
| Which immune-cell fractions vary with age? | Older age was associated with lower relative MAIT and CD8 T-cell fractions and higher non-classical monocyte and regulatory T-cell fractions. For all four, estimates pointed in the same direction and met a 5% false discovery rate cutoff in both analyses. |
| How accurately can RNA profiles predict chronological age? | Mean absolute error was 12.64 years per visit in internal evaluation. Folds were grouped by person and scVI learned from the full cohort. The paired comparison with Ridge was uncertain. |
| Does a senescence-related RNA score vary with age in CD8 T cells? | Among 40 signature-by-cell-type tests, a pooled nine-gene SASP-related score showed a positive association with age in both analyses. Specific differences in CD8 subpopulation composition may contribute to this association. The score cannot establish cellular senescence or protein secretion. |

![Adjusted composition estimates and 95% confidence intervals for ten populations, comparing all eligible visits with one visit per person](docs/assets/blood_age_atlas_composition_effects.png)

*Composition effects are adjusted log-odds per decade. The estimates describe
relative cell fractions in this cohort. The one-visit check reuses the same
cohort, and both analyses estimate population-level age associations.*

Explore the [age-prediction figure](RESULTS.md#internal-chronological-age-prediction)
and the [CD8 RNA signature figure](RESULTS.md#cd8-t-cell-rna-signature).
The [full results](RESULTS.md) include estimates, intervals, source tables, and
the status of the pseudobulk analysis.

## How the analysis works

The accepted run uses scVI, clustering, and CellTypist, with checkpoint and
annotation review before downstream models. The one-million-cell profile
passed cells through local QC and SOLO stages without additional filtering.

```mermaid
flowchart TD
    A["Blood Age Atlas count matrix and metadata"] --> B["1 million cells selected and joined to metadata"]
    B --> C["scVI and clustering checkpoint checks"]
    C --> D["CellTypist and approved analysis labels"]
    D --> E["Visits identified by Tube_id"]
    D --> L["Multiplexed libraries identified by File_name"]
    E --> F["Repeated visits grouped by Donor_id"]
    F --> G["Composition and RNA signatures"]
    F --> H["Internal chronological age prediction"]
    F --> I["Pseudobulk inference"]
```

See the [analysis decisions](docs/analysis_decisions.md), [verification contract](docs/verification_contract.md),
and [pseudobulk design](docs/pseudobulk_de_design.md).

## Run the demo

From the repository root, create the CPU environment and run the PBMC3K
workflow. Internet access is required for the initial data and model downloads.

```bash
conda env create -f environment.yml
conda activate immune-aging-scvi
python -m snakemake -s workflows/Snakefile -c 1 --configfile config/demo.yaml
```

The demo runs quality control, doublet detection, scVI training, clustering,
and CellTypist annotation. Inspect `results/figures/umap_cell_type.png` and
`results/tables/cell_type_fractions.csv`.

PBMC3K contains cells from a single donor without usable age metadata.
The age-dependent analyses therefore produce empty result tables and labelled
placeholder figures.

Use the [archived full demo run](docs/validation/demo_end_to_end.md#execution)
as a runtime reference. The duration of the main scVI training step depends
on the hardware and software environment.

See the [runbook](docs/reproducibility.md) for Windows and optional GPU setup,
real-data rebuilds, output paths, and validation checks.

To regenerate the three main study figures from published aggregate tables
without rerunning the models, see
[Figure and analysis provenance](RESULTS.md#figure-and-analysis-provenance).

## Documentation and citation

- [Documentation index](docs/README.md)
- [Data access and metadata](docs/real_data.md)
- [Profiles and method settings](docs/configuration.md)
- [Troubleshooting](docs/troubleshooting.md)
- [Citation metadata for the software release](CITATION.cff)

Original code and documentation use the [BSD 3-Clause License](LICENSE).
External datasets, pretrained models, and third-party software have their
own terms.
