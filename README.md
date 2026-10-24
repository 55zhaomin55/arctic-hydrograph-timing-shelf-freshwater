# River Hydrograph Shape and Shelf Salinity Across Arctic River–Shelf Systems

Two-stage MATLAB open-research package accompanying the manuscript
*River Hydrograph Shape and Shelf Salinity Across Arctic River–Shelf Systems*.
It reproduces Figures 1–11 and
Supplementary Figures S1–S3 without publishing the large source datasets.

## Reproduce the figures (no raw data required)

The repository contains processed CSV/MAT products and compact MATLAB figure
assets in `data/processed/`. After cloning, run:

```matlab
addpath(pwd)
run_figures
```

Outputs are written to `outputs/`. Scripts in `figures/` do not call `ncread`,
`shaperead`, or the original ArcticGRO file and contain no local absolute
paths. Figures 1–4, 6–11, S1, and S2 are exported from compact `.fig` assets.
Figures 5 and S3 use processed rasters because their original runs did not
save `.fig` files; their numerical CSV products remain available for reuse.

## Regenerate processed data (raw data required locally)

Arrange the originals outside the repository as described in [`DATA.md`](DATA.md):

```matlab
setenv('OPENRESEARCH_DATA_ROOT','/absolute/path/to/raw-data')
addpath(pwd)
validate_setup
run_preprocessing
```

Only `preprocessing/` reads original data. It writes derived CSV, MAT, and
figure assets to `data/processed/`; original datasets remain outside Git.

## Structure

```text
preprocessing/          raw-data processing and statistical calculations
data/processed/         reusable derived tables and compact figure state
figures/                raw-data-free reproduction scripts
run_preprocessing.m     regenerate processed products from original data
run_figures.m           reproduce every figure from processed products
openresearch_config.m   portable path configuration
outputs/                regenerated PNG/PDF files (ignored by Git)
```

## Software

- MATLAB R2020b or newer
- NetCDF support, M_Map, and Mapping Toolbox for preprocessing
- MATLAB R2020b or newer only for `run_figures`

The CSV files cover annual/monthly river input, salinity anomalies,
freshwater volume, matched years, model scores, spatial correlations,
sensitivity results, and QC. Code is released under the MIT License. Before
publication, add the final manuscript citation, DOI, author/contact details,
and the source-data citations required by each provider.
