"""
Master join: CAMELS-US attributes + spatial-join external priors + streamflow station stats.

Inputs (all in D:/Climate/data/hydrology_rfa/):
- camels_us/camels_{clim,geol,hydro,name,soil,topo,vege}.txt   (671 catchments each, ;-delim)
- external_priors/koppen_zone_per_catchment.csv
- external_priors/ecoregion_l3_per_catchment.csv
- streamflow_station_stats.csv

Output:
- joined/camels_us_full.csv   (671 rows, one per catchment, all attributes + external priors + stats)
"""
import os
import pandas as pd

ROOT = "D:/Climate/data/hydrology_rfa"

# Load all CAMELS attribute tables
def read_camels_txt(name):
    fp = os.path.join(ROOT, "camels_us", f"camels_{name}.txt")
    df = pd.read_csv(fp, sep=";")
    df["gauge_id"] = df["gauge_id"].astype(str).str.zfill(8)
    return df

clim = read_camels_txt("clim")
geol = read_camels_txt("geol")
hydro = read_camels_txt("hydro")
name = read_camels_txt("name")
soil = read_camels_txt("soil")
topo = read_camels_txt("topo")
vege = read_camels_txt("vege")

print("CAMELS attribute tables:")
for tbl_name, df in [("clim", clim), ("geol", geol), ("hydro", hydro), ("name", name),
                      ("soil", soil), ("topo", topo), ("vege", vege)]:
    print(f"  {tbl_name:6s} {len(df):>4} rows  {df.shape[1]} cols")

# Spatial joins
koppen = pd.read_csv(os.path.join(ROOT, "external_priors/koppen_zone_per_catchment.csv"),
                     dtype={"gauge_id": str})
koppen["gauge_id"] = koppen["gauge_id"].str.zfill(8)

eco = pd.read_csv(os.path.join(ROOT, "external_priors/ecoregion_l3_per_catchment.csv"),
                  dtype={"gauge_id": str})
eco["gauge_id"] = eco["gauge_id"].str.zfill(8)

# Station stats
stats = pd.read_csv(os.path.join(ROOT, "camels_us/streamflow_station_stats.csv"),
                    dtype={"gauge_id": str})
stats["gauge_id"] = stats["gauge_id"].str.zfill(8)
# Dedupe stats (674 rows from extras, keep one per gauge_id)
stats = stats.drop_duplicates(subset=["gauge_id"], keep="first")
print(f"  stats  {len(stats):>4} rows  (after dedup)")

# Merge everything on gauge_id
df = (name
      .merge(topo, on="gauge_id", how="left")
      .merge(clim, on="gauge_id", how="left")
      .merge(hydro, on="gauge_id", how="left")
      .merge(geol, on="gauge_id", how="left")
      .merge(soil, on="gauge_id", how="left")
      .merge(vege, on="gauge_id", how="left")
      .merge(koppen[["gauge_id", "lat", "lon", "koppen_code", "koppen_subtype",
                     "koppen_main_label"]], on="gauge_id", how="left")
      .merge(eco[["gauge_id", "us_l3_code", "us_l3_name", "na_l2_code", "na_l2_name",
                  "na_l1_code", "na_l1_name"]], on="gauge_id", how="left")
      .merge(stats[["gauge_id", "n_valid_days", "first_date", "last_date",
                    "n_water_years", "n_valid_water_years", "mean_flow_cfs"]],
             on="gauge_id", how="left"))

print(f"\nMaster join: {len(df)} rows × {df.shape[1]} cols")
print(f"  cols (subset): {list(df.columns)[:15]} ...")

# Save
out_path = os.path.join(ROOT, "joined/camels_us_full.csv")
df.to_csv(out_path, index=False)
print(f"\nSaved {out_path}")
print(f"  file size: {os.path.getsize(out_path):,} bytes")

# Quick summary stats
print("\n=== summary ===")
print(f"  catchments with all attributes: {df.dropna(subset=['p_mean', 'baseflow_index']).shape[0]}")
print(f"  catchments with Köppen: {df['koppen_main_label'].notna().sum()}")
print(f"  catchments with US L3 ecoregion: {df['us_l3_code'].notna().sum()}")
print(f"  catchments with streamflow stats: {df['n_valid_water_years'].notna().sum()}")
print(f"\n  Köppen × NA_L1 cross-tab (top groups):")
print(pd.crosstab(df["koppen_main_label"], df["na_l1_name"]).iloc[:, :6])
