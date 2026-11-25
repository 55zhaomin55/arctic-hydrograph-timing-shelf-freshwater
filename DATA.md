# Data sources and reproduction

## Included data

`data/processed/` contains the small numerical products and MATLAB figure data needed by the figure workflow. These files were generated with the current manuscript scripts. The download includes no original NetCDF, river-discharge MAT, or shapefiles. The `.fig` inputs store derived plot values, vector geometry, and layout. Figures 1 and 2 account for most of the download because of their coastline and basin geometry.

`data/reference/phase3_robustness/tables/` contains archived values imported by the Figure 6 and Figure 9 scripts. The Figure 6 randomization input contains the saved primary trend-preserving results. Its model-performance input contains the four principal fixed-Z linear-bottom model scores, extracted from the archived reconciliation table. The Figure 9 input contains the saved synchronized whole-field permutation results. The figure scripts use these reference values as inputs. The repository reproduces the principal analyses but the original permutation runs are represented by their archived summaries.

## Original products for preprocessing

- Arctic Great Rivers Observatory Discharge Dataset, version 20250327 as cited in the manuscript. [ArcticGRO data](https://arcticgreatrivers.org/data/)
- ESA CCI Sea Surface Salinity v5.5, September monthly fields for 2010–2023. [ESA CCI SSS](https://climate.esa.int/en/projects/sea-surface-salinity/)
- Copernicus Marine TOPAZ4B Arctic Ocean Physics Reanalysis, April–September monthly fields for 2010–2023. Figure S4 uses surface velocities in addition to salinity and grid variables. [Copernicus Marine product](https://doi.org/10.48670/moi-00007)
- ERA5 monthly averaged 10 m winds. [Climate Data Store](https://doi.org/10.24381/cds.f17050d7)
- IHO Sea Areas v3 and Natural Earth 1:10m rivers and lake centerlines. [IHO Sea Areas](https://doi.org/10.14284/323), [Natural Earth river lines](https://www.naturalearthdata.com/downloads/10m-physical-vectors/10m-rivers-lake-centerlines/)

## Local input layout for original-data processing

```text
raw-data/
├── ArcticGRO/
│   ├── discharge.mat
│   └── ArcticGRO_six_rivers_1972_2024_corrected.mat
├── ESA_CCI/YYYY/*-YYYY0915-fv5.5.nc
├── TOPAZ4/YYYY/*_YYYYMM15_*.nc
├── wind/data_stream-moda_stepType-avgua.nc
├── basins/{maken,kolyma,lena,yenisei,ob}/{basin}.mat
└── shapefiles/
    ├── IHO/Arctic_Marginal_Seas.{shp,shx,dbf}
    └── NaturalEarth/ne_10m_rivers_lake_centerlines.{shp,shx,dbf}
```

The ArcticGRO MAT files are study-specific adapters. The daily adapter stores `date`, `discharge`, and `river_names`. Figure 4's corrected adapter stores `years`, `date_ymd`, `discharge`, `monthly_volume_km3`, `monthly_coverage`, and `river_names`. The scripts check the six-river column order Mackenzie, Yukon, Kolyma, Lena, Yenisei, Ob. The basin MAT files and Arctic IHO shapefile are prepared study inputs. The package's standard figure workflow uses the derived plot geometry and tables included under `data/processed/`.

For preprocessing, put M_Map on the MATLAB path and enable Mapping Toolbox and Statistics and Machine Learning Toolbox. From the repository root run:

```matlab
setenv('OPENRESEARCH_DATA_ROOT','/path/to/raw-data')
validate_setup
run_preprocessing
```

For a different input layout, copy `openresearch_local_config.example.m` to `openresearch_local_config.m` and edit its paths. The local file is ignored by Git. `OPENRESEARCH_OUTPUT_ROOT` redirects reproduced figures. `OPENRESEARCH_PROCESSED_OUTPUT_ROOT` redirects original-data processing outputs from their default location at `outputs/processed/`.
