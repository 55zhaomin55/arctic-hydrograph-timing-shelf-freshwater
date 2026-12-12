# Data sources and reproduction

## Source products

- **ArcticGRO** daily discharge for the Mackenzie, Kolyma, Lena, Yenisei, and Ob rivers, Discharge Dataset version 20250327. [ArcticGRO data](https://arcticgreatrivers.org/data/)
- **ESA CCI** Sea Surface Salinity v5.5, monthly September fields for 2010–2023. [ESA CCI SSS](https://climate.esa.int/en/projects/sea-surface-salinity/)
- **TOPAZ4B** Arctic Ocean Physics Reanalysis, monthly fields for 2010–2023. The scripts read salinity, grid and bathymetry variables, and (for Figure 11) horizontal velocities. [Copernicus Marine product](https://doi.org/10.48670/moi-00007)
- **ERA5** monthly averaged 10 m wind components. [Climate Data Store](https://doi.org/10.24381/cds.f17050d7)
- **Geographic inputs** include prepared basin outlines, IHO Sea Areas v3 polygons, and Natural Earth 1:10m rivers and lake centerlines. [ArcticGRO watershed boundaries](https://arcticgreatrivers.org/data/#spatial-data), [IHO Sea Areas](https://doi.org/10.14284/323), [Natural Earth river lines](https://www.naturalearthdata.com/downloads/10m-physical-vectors/10m-rivers-lake-centerlines/)

## Local setup for recomputation

Install MATLAB with Mapping Toolbox and Statistics and Machine Learning Toolbox, and add [M_Map](https://www.eoas.ubc.ca/~rich/map.html) to the MATLAB path. Arrange the files as shown below or customize the paths in a copy of `openresearch_local_config.example.m` named `openresearch_local_config.m`.

```text
raw-data/
├── ArcticGRO/discharge.mat
├── ESA_CCI/YYYY/*-YYYY0915-fv5.5.nc
├── TOPAZ4/YYYY/*_YYYYMM15_*.nc
├── wind/data_stream-moda_stepType-avgua.nc
├── basins/{maken,kolyma,lena,yenisei,ob}/{basin}.mat
└── shapefiles/
    ├── IHO/Arctic_Marginal_Seas.{shp,shx,dbf}
    └── NaturalEarth/ne_10m_rivers_lake_centerlines.{shp,shx,dbf}
```

The daily discharge MAT file is a study-specific adapter with `date`, `discharge`, and `river_names`. Retain the original six-column order (Mackenzie, Yukon, Kolyma, Lena, Yenisei, Ob) for the scripts’ indexing. The optional `flag_code`, `flag_legend`, and source provenance fields are described by the scripts that read them. Basin files contain coordinates in longitude and latitude order. The IHO input is the study’s prepared Arctic subset. Original NetCDF files and these prepared source inputs must be supplied for recomputation.

From the repository root, run

```matlab
setenv('OPENRESEARCH_DATA_ROOT','/path/to/raw-data')
validate_setup
run_preprocessing
```

Set `OPENRESEARCH_OUTPUT_ROOT` to redirect rendered figures and `OPENRESEARCH_PROCESSED_OUTPUT_ROOT` to redirect the computed products.

## Standalone integrated analysis

The five CSV files under `data/reference/integrated-timing-state/` were copied from commit `dd9f81a` and retain that version's figure numbering and definitions. They supply the standalone `Integrated_Timing_AntecedentState_Analysis.m` script. Its output is written under `outputs/processed/IntegratedTimingState/` by default. The revised figure scripts read their source products independently of these archived CSVs.
