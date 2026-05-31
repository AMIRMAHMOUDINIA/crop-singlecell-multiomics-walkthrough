# crop-singlecell-multiomics-walkthrough

![Python](https://img.shields.io/badge/Python-3.10%2B-blue)
![License: MIT](https://img.shields.io/badge/License-MIT-green)
![Data](https://img.shields.io/badge/Data-synthetic%20demo-orange)

## Why I made this

I made this walkthrough to practice reading cell-atlas-style data as biological information rather than only as clusters on a plot. The synthetic tables include cell types, marker-like expression values, accessibility-like scores, and simple transcript, protein, and metabolite module scores.

The data are synthetic and intended only for testing the workflow.

## What the demo contains

The repository creates small cell-level tables for rice, soybean, and faba bean. The faba bean table includes extra module-score columns so the workflow can practice connecting cell-level signals to trait hypotheses.

The goal is modest: organize the reasoning from cell identity to marker programs, from marker programs to molecular modules, and from molecular modules to a cautious trait hypothesis.

## Preview

![Faba bean cell overview](results/faba_cell_overview.png)

![Faba bean multi-omics module heatmap](results/multiomic_module_heatmap.png)

![Cell-type-to-trait reasoning flowchart](results/cell_type_to_trait_flowchart.png)

## Running the workflow

```bash
pip install -r requirements.txt
make reproduce
make test
```

## Outputs

- `results/rice_umap_overview.png`
- `results/soybean_umap_overview.png`
- `results/faba_cell_overview.png`
- `results/marker_heatmap.png`
- `results/multiomic_module_heatmap.png`
- `results/trait_bridge_summary.csv`
- `results/regulator_pairing_summary.csv`
- `results/cell_type_trait_hypotheses.csv`
- `results/cell_type_to_trait_flowchart.png`

## Notes and limitations

The UMAP-style coordinates, marker values, regulatory scores, and trait-bridge scores are simulated. A real analysis would require raw single-cell quality control, normalization, integration, cell-type annotation, batch-effect handling, and validation against phenotype or genetic data.
