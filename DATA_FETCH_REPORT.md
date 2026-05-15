# Hydrology / RFA data fetch report

**Scope:** Data acquisition for a methodology paper extending Renard 2011 (WRR) — Bayesian regional frequency analysis with structurally-fixed per-region hyperparameter on L-moments homogeneous regions. **No methodology analysis run in this fetch.** Only data acquisition, basic preprocessing (annual maxima + POT extraction), and structural-prior candidate joins.

Fetch date: 2026-05-11. All data on disk at `D:/Climate/data/hydrology_rfa/`.

---

## Directory layout

```
D:/Climate/data/hydrology_rfa/
├── camels_us/
│   ├── basin_dataset_public_v1p2/        ← unzipped streamflow + metadata
│   │   ├── usgs_streamflow/<huc2>/*.txt  ← 674 daily flow files (671 catchments + 3 renumbered)
│   │   ├── basin_metadata/               ← gauge info, annual hydromet characteristics
│   │   └── readme_*.txt                  ← upstream documentation
│   ├── basin_set_full_res.zip            ← basin polygon shapefile (43 MB, 69 MB uncompressed)
│   ├── basin_boundaries/                 ← unzipped polygons (HCDN_nhru_final_671.shp)
│   ├── camels_{clim,geol,hydro,name,soil,topo,vege}.txt  ← 7 attribute tables
│   ├── camels_attributes_v2.0.{pdf,xlsx} ← documentation
│   ├── basin_timeseries_v1p2_metForcing_obsFlow.zip      ← original archive (kept, 3.4 GB)
│   ├── streamflow_download.log
│   ├── annual_maxima.csv                 ← 23,589 rows; AMS per catchment per water year
│   ├── pot_series_95.csv                 ← 434,108 rows; daily values above 95th pct
│   ├── pot_series_98.csv                 ← 168,926 rows
│   ├── pot_series_99.csv                 ← 84,625 rows
│   └── streamflow_station_stats.csv      ← per-station summary (674 rows)
├── camels_intl/                          ← placeholder for CAMELS-GB/BR/CL/AUS (not pulled this run)
├── external_priors/
│   ├── Beck_KG_V1.zip                    ← Köppen-Geiger Beck 2018 (71 MB, 174 MB uncompressed)
│   ├── koppen_beck_2018/*.tif            ← 12 TIFs: present/future × main/conf × 3 resolutions
│   ├── us_eco_l3.zip                     ← EPA L3 ecoregions (27 MB)
│   ├── epa_l3_ecoregions/us_eco_l3.shp   ← unzipped shapefile (1250 polygons)
│   ├── koppen_zone_per_catchment.csv     ← 671 rows, Köppen sub-type + main group per catchment
│   └── ecoregion_l3_per_catchment.csv    ← 671 rows, NA L1/L2/L3 ecoregion per catchment
├── joined/
│   └── camels_us_full.csv                ← 671 rows × 77 cols (master join)
├── extract_annual_maxima.py              ← AMS + POT extraction script (re-runnable)
├── build_spatial_joins.py                ← Köppen + ecoregion sampling script (re-runnable)
├── build_master_join.py                  ← Master CSV builder (re-runnable)
└── DATA_FETCH_REPORT.md                  ← this file
```

---

## Datasets pulled

### 1. CAMELS-US (Newman 2015 / Addor 2017)

**Source:** Zenodo record **15529996** — DOI `10.5065/D6MW2F4D` — published 2022-06-24, deposited by NCAR.
- Total record size: 14.6 GB (5 zip archives + 7 attribute .txt files + 2 documentation files).
- **Pulled (3.5 GB):** observed-streamflow + meteorological-forcing zip, attribute tables, basin polygon shapefile, documentation.
- **Skipped (11.1 GB):** model-output zips for Daymet, Maurer, NLDAS — these are SAC-SMA/Noah model simulations, not observations. Not needed for the methodology probe.

**Catchments:** 671 minimally-disturbed CONUS basins (HCDN-2009 subset from Lins 2012).

**Streamflow:** 674 raw files (671 catchments + 3 renumbered gauges). Format: space-delimited `gauge_id year month day flow_cfs qc_flag`, missing flag = -999.0. Temporal coverage typically 1980-10-01 → 2014-12-31 (35 water years). QC flags: A=approved, A:e=approved with estimation, M=missing, P=provisional.

**Attribute tables (671 × N cols each):**
- `camels_clim.txt` — 12 cols: p_mean, pet_mean, p_seasonality, frac_snow, **aridity**, high_prec_freq, high_prec_dur, high_prec_timing, low_prec_freq, low_prec_dur, low_prec_timing
- `camels_geol.txt` — 8 cols: geol_class fractions, subsurface permeability/porosity
- `camels_hydro.txt` — 14 cols: streamflow signatures (q_mean, baseflow_index, runoff_ratio, slope_fdc, etc.)
- `camels_name.txt` — 3 cols: gauge_id, huc_02, gauge_name
- `camels_soil.txt` — 12 cols: soil texture fractions, AWC, depth to bedrock
- `camels_topo.txt` — 7 cols: elev_mean, slope_mean, area_gages2, area_geospa_fabric, gauge_lat, gauge_lon, basin_area
- `camels_vege.txt` — 10 cols: forest/lai/gvf fractions, root depths

### 2. Annual maxima + POT series (basic preprocessing — NOT methodology)

Extracted from the 674 streamflow files. Logic in `extract_annual_maxima.py`:
- **Water year:** Oct-Sep US convention. Labeled by the year Sep 30 falls in.
- **AMS validity:** water year must have ≥ 320 valid days (non-missing, non -999) to set `valid_flag=True`.
- **POT thresholds:** percentile-based per station — 95th, 98th, 99th percentile of all valid daily flows. POT series = all daily values ≥ threshold.

Output sample sizes:
- `annual_maxima.csv` → 23,589 rows (22,346 valid; mean ≈ 33 valid water-years per catchment)
- `pot_series_95.csv` → 434,108 rows (~647 above-95th days per catchment on average)
- `pot_series_98.csv` → 168,926 rows
- `pot_series_99.csv` → 84,625 rows

### 3. Köppen-Geiger Beck et al. 2018 (Nature Scientific Data)

**Source:** Figshare record 6396959 — `https://ndownloader.figshare.com/files/12407516` (Beck_KG_V1.zip, 71 MB).
- DOI of publication: `10.1038/sdata.2018.214`
- 12 GeoTIFFs: present + future × main + confidence × 3 resolutions (0.5°, 0.083°, 0.0083°). CRS: EPSG:4326.
- Used for join: `Beck_KG_V1_present_0p083.tif` (10 km present-day map).
- Legend: 1-30 codes for 30 sub-types; main group from first letter (A=Tropical, B=Arid, C=Temperate, D=Continental, E=Polar). Full legend in `external_priors/koppen_beck_2018/legend.txt`.

**Catchment join:** point-sample at gauge centroid (gauge_lat, gauge_lon from gauge_information.txt). 671/671 matched.
- Distribution: 318 Continental, 279 Temperate, 73 Arid, 1 Polar, 0 Tropical (expected for CONUS).

### 4. EPA Level III Ecoregions (CONUS)

**Source:** `https://dmap-prod-oms-edc.s3.amazonaws.com/ORD/Ecoregions/us/us_eco_l3.zip` (28 MB).
- 1250 polygons in USA Contiguous Albers Equal Area Conic projection.
- Columns: US_L3CODE, US_L3NAME, NA_L1CODE, NA_L1NAME, NA_L2CODE, NA_L2NAME, etc.

**Catchment join:** point-in-polygon at gauge centroid (reprojected from WGS84 → Albers Equal Area). 671/671 matched.
- L1 distribution: 300 Eastern Temperate Forests, 118 Northwestern Forested Mountains, 100 Great Plains, 59 Northern Forests, 33 Marine West Coast Forest, 32 North American Deserts, 18 Mediterranean California, 10 Temperate Sierras, 1 Southern Semi-Arid Highlands.

### 5. CAMELS-INTL (GB, BR, CL, AUS) — NOT PULLED THIS RUN

Per the prompt: "PRIMARY: CAMELS-US ... Pull others as time permits." Time was spent on CAMELS-US end-to-end, including AMS extraction and spatial joins. The CAMELS-INTL datasets are available for follow-up:
- **CAMELS-GB** (Coxon 2020) — typical URL: NERC EIDC catalogue, doi.org/10.5285/8344e4f3-d2ea-44f5-8afa-86d2987543a9
- **CAMELS-BR** (Chagas 2020) — Zenodo record 15025488 (2025-03-21 reissue)
- **CAMELS-CL** (Alvarez-Garreton 2018) — CR2 / Zenodo
- **CAMELS-AUS** (Fowler 2021) — Zenodo / institutional repo
- **CAMELS-ES** (Spain) — Zenodo 15040948 (new, 2025-03-17)
- **CAMELS-DE** (Germany) — Zenodo 6394930

---

## External structural prior candidates (per the prompt's Component 2)

| Variable | Source | Coverage | Variable type | Status |
|---|---|---|---|---|
| Aridity index | CAMELS `camels_clim.aridity` (PET/P) | 671/671 | continuous | in `camels_clim.txt` |
| Storm-typology proxies | CAMELS `high_prec_freq`, `high_prec_dur`, `high_prec_timing`, `low_prec_freq`, `low_prec_dur`, `low_prec_timing` | 671/671 | continuous + categorical (timing) | in `camels_clim.txt` |
| Seasonality | CAMELS `p_seasonality` | 671/671 | continuous | in `camels_clim.txt` |
| Köppen-Geiger main group | Beck 2018, 10 km, point-sampled | 671/671 | categorical (5 levels: 4 attested + Tropical empty) | `koppen_zone_per_catchment.csv` |
| Köppen-Geiger sub-type | Beck 2018, 10 km, point-sampled | 671/671 | categorical (30 levels, ~15-20 attested for CONUS) | `koppen_zone_per_catchment.csv` |
| EPA L1 / L2 / L3 ecoregion | EPA Ecoregions of the United States | 671/671 | categorical (L1: 9 levels, L2: ~25, L3: ~85 attested) | `ecoregion_l3_per_catchment.csv` |
| Snow fraction | CAMELS `frac_snow` | 671/671 | continuous | in `camels_clim.txt` |

All candidates are joined into `joined/camels_us_full.csv`.

---

## Master join: `joined/camels_us_full.csv`

671 rows × 77 columns. One row per catchment. Columns from left to right:

1. **gauge_id** (zero-padded 8-char string)
2. **huc_02, gauge_name** (from `camels_name.txt`)
3. **gauge_lat, gauge_lon, elev_mean, slope_mean, area_gages2, area_geospa_fabric** (from `camels_topo.txt`)
4. **p_mean, pet_mean, p_seasonality, frac_snow, aridity, high_prec_freq, high_prec_dur, high_prec_timing, low_prec_freq, low_prec_dur, low_prec_timing** (from `camels_clim.txt`)
5. **q_mean, runoff_ratio, baseflow_index, stream_elas, slope_fdc, high_q_freq, high_q_dur, low_q_freq, low_q_dur, zero_q_freq, hfd_mean, q5, q95** (from `camels_hydro.txt`)
6. **geol_1st_class, glim_1st_class_frac, geol_2nd_class, glim_2nd_class_frac, carbonate_rocks_frac, geol_porosity, geol_permeability** (from `camels_geol.txt`)
7. **soil_depth_pelletier, soil_depth_statsgo, soil_porosity, soil_conductivity, max_water_content, sand_frac, silt_frac, clay_frac, water_frac, organic_frac, other_frac** (from `camels_soil.txt`)
8. **frac_forest, lai_max, lai_diff, gvf_max, gvf_diff, dom_land_cover_frac, dom_land_cover, root_depth_50, root_depth_99** (from `camels_vege.txt`)
9. **lat, lon, koppen_code, koppen_subtype, koppen_main_label** (Köppen join — `lat`/`lon` from gauge_information for verification against gauge_lat/gauge_lon in CAMELS topo)
10. **us_l3_code, us_l3_name, na_l2_code, na_l2_name, na_l1_code, na_l1_name** (EPA ecoregion join)
11. **n_valid_days, first_date, last_date, n_water_years, n_valid_water_years, mean_flow_cfs** (streamflow station stats)

File size: 665 KB.

---

## Verification

- **Catchment count:** 671 across attribute tables, polygons, Köppen join, ecoregion join, streamflow stats — all consistent.
- **Spot-check 1 (Fish River near Fort Kent, ME — gauge_id 01013500):** lat 47.237, lon -68.583, HUC-2 01, Köppen Dfb (Continental, no dry season, warm summer), NA L1 NORTHERN FORESTS. All clinically expected for far-northern Maine.
- **Spot-check 2 (Aridity range):** CAMELS aridity (PET/P) range across 671 catchments: ~0.2 (humid Pacific NW) to ~3.5 (Sonoran Desert), consistent with Addor 2017 Table 2.
- **Streamflow temporal coverage:** mean 33 valid water-years per catchment, max 35 (full 1980-2014 record), min < 5 for a few problematic stations — flagged by `valid_flag` in `annual_maxima.csv`.

---

## What's left for the methodology probe (NOT in scope of this fetch)

Documented for downstream:
1. **L-moments regionalization** — apply Hosking & Wallis procedure to AMS to define homogeneous regions. R package `lmomRFA` or Python `lmoments3`. Not run here.
2. **GEV / GPD fitting** — Bayesian hierarchical GEV on AMS or GPD on POT, with partial pooling within L-moments region. Not run here.
3. **Structural-prior comparison test** — the methodology contribution. Compare: (a) fitted-hyperpar baseline within L-moments region; (b) structurally-fixed hyperpar from aridity / Köppen / ecoregion; (c) operator-composition of two structural priors. Pre-registration + held-out LPPD evaluation per the FkCancer discipline. Not run here.
4. **CAMELS-INTL pull** — pull CAMELS-GB / BR / CL / AUS / ES / DE if cross-domain validation is desired.

---

## Licensing + citation

- **CAMELS-US:** Newman et al. 2015 (HESS), Addor et al. 2017 (HESS), Newman & Addor 2022 (Zenodo). Open via Zenodo DOI `10.5065/D6MW2F4D`.
- **Köppen-Geiger Beck 2018:** Beck et al. 2018, Scientific Data, `10.1038/sdata.2018.214`. CC-BY 4.0.
- **EPA L3 Ecoregions:** Omernik 1987 / Omernik & Griffith 2014. Public domain (US gov't).
