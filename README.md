# State-dependent Arctic river–shelf coupling: the roles of hydrograph timing and freshwater memory

MATLAB code and derived data accompanying the manuscript by Min Zhao, Diandian Bai, and Huapeng Qin. The package covers main-text Figures 1–10 and Supplementary Figures S1–S4.

## Reproduce the figures from the included data

Clone or download this repository, open its root folder in MATLAB, and run:

```matlab
run_all
```

MATLAB reads the bundled files in `data/processed/` and writes 600 dpi PNG and PDF exports under `outputs/`. This workflow needs only MATLAB and the files in this repository. It was verified in MATLAB R2025b.

For 13 figures, the scripts load the plot data and layout from editable MATLAB `.fig` files and render new exports. Supplementary Figure S3 reruns its ridge-parameter and delete-one-year analyses directly from the included Figure 6 annual CSV. The numerical CSV/MAT files can also be used independently to inspect model scores, freshwater and salinity results, and quality-control records.

## Recompute the derived data from original products

The analysis scripts in `preprocessing/` are available for readers who want to start from the original data products. See [data sources and setup](DATA.md) for the input layout and software. Generated files go to `outputs/processed/`.

| Path | Contents |
| --- | --- |
| `figures/` | Figure entry points that use only bundled derived inputs |
| `data/processed/` | Derived CSV/MAT tables, editable plot data, and processing notes |
| `data/reference/` | Archived statistical diagnostics used by the Figure 6 and 9 preprocessing scripts |
| `preprocessing/` | Original-data processing and analysis scripts |
| `openresearch_config.m` | Input and output path configuration |

The MATLAB code is released under the [MIT License](LICENSE). Source data retain their providers' attribution and usage terms.
