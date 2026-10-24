# Data and provenance

## Data committed to GitHub

`data/processed/` contains only derived products: reusable CSV tables, one
derived MAT file, compact MATLAB figure assets, and two processed raster assets
for runs that did not create `.fig` files. These products are sufficient for
`run_figures`; they are not original geophysical datasets.

## Raw data used only during preprocessing

Keep raw data outside this repository. Point `OPENRESEARCH_DATA_ROOT` to:

```text
raw-data/
├── ArcticGRO/ArcticGRO_six_rivers_1972_2024_corrected.mat
├── ESA_CCI/                 # monthly ESA CCI SSS NetCDF files
├── TOPAZ4/                  # monthly TOPAZ4 NetCDF files
├── wind/data_stream-moda_stepType-avgua.nc
├── basins/{maken,kolyma,lena,yenisei,ob}/*.mat
└── shapefiles/
    ├── IHO/Arctic_Marginal_Seas.{shp,shx,dbf,...}
    └── NaturalEarth/ne_10m_rivers_lake_centerlines.{shp,shx,dbf,...}
```

Add each provider's license, DOI, version, access date, and required citation
before publication. The repository deliberately does not redistribute those
source files.

## Processing sequence

1. `run_preprocessing` reads local originals and refreshes `data/processed/`.
2. Review derived files for disclosure/licensing constraints and file size.
3. `run_figures` reads only `data/processed/` and writes to `outputs/`.
