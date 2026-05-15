"""
Spatial joins: Köppen-Geiger (Beck 2018) + EPA L3 ecoregion at each CAMELS catchment centroid.

Inputs:
- gauge_information.txt: gauge_id, lat, lon (centroid)
- Beck_KG_V1_present_0p083.tif: 10 km Köppen-Geiger grid (1-30 codes)
- us_eco_l3.shp: EPA Level III ecoregions (USA Contiguous Albers Equal Area)

Outputs:
- external_priors/koppen_zone_per_catchment.csv (gauge_id, koppen_code, koppen_subtype, koppen_main)
- external_priors/ecoregion_l3_per_catchment.csv (gauge_id, us_l3_code, us_l3_name, na_l1_code, na_l1_name)
"""
import os
import pandas as pd
import numpy as np
import rasterio
import geopandas as gpd
from shapely.geometry import Point

ROOT = "D:/Climate/data/hydrology_rfa"

# Köppen sub-type code (1-30) → 5-main-group (per Beck 2018 legend)
KOPPEN_LEGEND = {
    1: "Af", 2: "Am", 3: "Aw",
    4: "BWh", 5: "BWk", 6: "BSh", 7: "BSk",
    8: "Csa", 9: "Csb", 10: "Csc",
    11: "Cwa", 12: "Cwb", 13: "Cwc",
    14: "Cfa", 15: "Cfb", 16: "Cfc",
    17: "Dsa", 18: "Dsb", 19: "Dsc", 20: "Dsd",
    21: "Dwa", 22: "Dwb", 23: "Dwc", 24: "Dwd",
    25: "Dfa", 26: "Dfb", 27: "Dfc", 28: "Dfd",
    29: "ET", 30: "EF",
}
KOPPEN_MAIN = {
    "A": "Tropical", "B": "Arid", "C": "Temperate",
    "D": "Continental", "E": "Polar",
}

# 1) Read gauge information
gi = pd.read_csv(
    os.path.join(ROOT, "camels_us/basin_dataset_public_v1p2/basin_metadata/gauge_information.txt"),
    sep=r"\s{2,}|\t", engine="python", skipinitialspace=True)
gi.columns = [c.strip() for c in gi.columns]
gi = gi.rename(columns={"GAGE_ID": "gauge_id", "LAT": "lat", "LONG": "lon"})
gi["gauge_id"] = gi["gauge_id"].astype(str).str.zfill(8)
gi["lat"] = gi["lat"].astype(float)
gi["lon"] = gi["lon"].astype(float)
print(f"Gauge info loaded: {len(gi)} catchments")
print(gi[["gauge_id", "lat", "lon"]].head())

# 2) Köppen sampling
koppen_tif = os.path.join(ROOT, "external_priors/koppen_beck_2018/Beck_KG_V1_present_0p083.tif")
print(f"\n=== sampling Köppen from {koppen_tif} ===")
with rasterio.open(koppen_tif) as src:
    print(f"  bounds: {src.bounds}")
    print(f"  shape: {src.shape}  crs: {src.crs}")
    coords = [(row.lon, row.lat) for _, row in gi.iterrows()]
    vals = list(src.sample(coords))
    koppen_codes = [int(v[0]) for v in vals]

koppen_df = pd.DataFrame({
    "gauge_id": gi["gauge_id"],
    "lat": gi["lat"], "lon": gi["lon"],
    "koppen_code": koppen_codes,
})
koppen_df["koppen_subtype"] = koppen_df["koppen_code"].map(KOPPEN_LEGEND).fillna("UNKNOWN")
koppen_df["koppen_main_letter"] = koppen_df["koppen_subtype"].str[0]
koppen_df["koppen_main_label"] = koppen_df["koppen_main_letter"].map(KOPPEN_MAIN).fillna("UNKNOWN")
koppen_df.to_csv(os.path.join(ROOT, "external_priors/koppen_zone_per_catchment.csv"), index=False)
print(f"  saved koppen_zone_per_catchment.csv ({len(koppen_df)} rows)")
print(f"  main-group distribution:")
print(koppen_df["koppen_main_label"].value_counts())

# 3) EPA L3 ecoregion point-in-polygon
print("\n=== loading EPA L3 shapefile ===")
eco = gpd.read_file(os.path.join(ROOT, "external_priors/epa_l3_ecoregions/us_eco_l3.shp"))
print(f"  {len(eco)} polygons, CRS: {eco.crs.name}")

# Build gauge points in WGS84 then reproject to ecoregion CRS
gauge_pts = gpd.GeoDataFrame(
    gi.copy(), geometry=[Point(row.lon, row.lat) for _, row in gi.iterrows()],
    crs="EPSG:4326")
gauge_pts_eco_crs = gauge_pts.to_crs(eco.crs)

# Spatial join (point-in-polygon)
joined = gpd.sjoin(gauge_pts_eco_crs, eco[["US_L3CODE", "US_L3NAME", "NA_L1CODE", "NA_L1NAME",
                                            "NA_L2CODE", "NA_L2NAME", "geometry"]],
                    how="left", predicate="within")
print(f"  joined: {len(joined)} rows ({joined['US_L3CODE'].notna().sum()} matched)")

eco_df = joined[["gauge_id", "lat", "lon", "US_L3CODE", "US_L3NAME", "NA_L2CODE", "NA_L2NAME",
                 "NA_L1CODE", "NA_L1NAME"]].copy()
# Sometimes a point lands on multiple polygons (overlapping borders); drop duplicates per gauge
eco_df = eco_df.drop_duplicates(subset=["gauge_id"], keep="first")
eco_df.columns = ["gauge_id", "lat", "lon", "us_l3_code", "us_l3_name", "na_l2_code",
                  "na_l2_name", "na_l1_code", "na_l1_name"]
eco_df.to_csv(os.path.join(ROOT, "external_priors/ecoregion_l3_per_catchment.csv"), index=False)
print(f"  saved ecoregion_l3_per_catchment.csv ({len(eco_df)} rows, "
      f"{eco_df['us_l3_code'].notna().sum()} matched)")
print(f"  L1 distribution (top 10):")
print(eco_df["na_l1_name"].value_counts().head(10))
