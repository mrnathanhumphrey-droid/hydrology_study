"""
CAMELS-US: Annual maxima (AMS) + peaks-over-threshold (POT) extraction.

Per the readme:
- Streamflow files: usgs_streamflow/<huc2>/<gauge_id>_streamflow_qc.txt
- Format: gauge_id year month day flow_cfs qc_flag (no header, space-delimited)
- Missing value: -999.00

Water year (US convention): Oct 1 of year Y -> Sep 30 of year Y+1, labeled as water_year Y+1.

Validity: an AMS is valid only if the water year has >320 days of non-missing data.
"""
import os
import sys
import glob
import pandas as pd
import numpy as np

ROOT = "D:/Climate/data/hydrology_rfa/camels_us"
STREAMFLOW_DIR = os.path.join(ROOT, "basin_dataset_public_v1p2", "usgs_streamflow")

POT_THRESHOLDS = [95, 98, 99]
MIN_DAYS_PER_WATER_YEAR = 320

files = sorted(glob.glob(os.path.join(STREAMFLOW_DIR, "*", "*_streamflow_qc.txt")))
print(f"Found {len(files)} streamflow files")

ams_rows = []
pot_rows = {p: [] for p in POT_THRESHOLDS}
station_stats = []

for i, fp in enumerate(files):
    if i % 50 == 0:
        print(f"  [{i:>4}/{len(files)}] processing...")
    df = pd.read_csv(
        fp, sep=r"\s+", header=None,
        names=["gauge_id", "year", "month", "day", "flow_cfs", "qc_flag"],
        dtype={"gauge_id": str, "year": int, "month": int, "day": int,
               "flow_cfs": float, "qc_flag": str})
    gauge_id = df["gauge_id"].iloc[0]

    # date column + missing mask
    df["date"] = pd.to_datetime(
        df[["year", "month", "day"]].rename(columns={"year": "year", "month": "month", "day": "day"}),
        errors="coerce")
    valid = (df["flow_cfs"] > -999.0) & df["date"].notna()
    df_valid = df.loc[valid].copy()

    # water year: Oct-Sep, labeled as the year Sep 30 falls in
    df_valid["water_year"] = df_valid["date"].dt.year + (df_valid["date"].dt.month >= 10).astype(int)

    # AMS per water year + valid_flag
    grouped = df_valid.groupby("water_year")
    for wy, g in grouped:
        n_days = len(g)
        amax = g["flow_cfs"].max()
        valid_flag = n_days >= MIN_DAYS_PER_WATER_YEAR
        ams_rows.append({
            "gauge_id": gauge_id,
            "water_year": wy,
            "annual_max_flow_cfs": amax,
            "n_days_valid": n_days,
            "valid_flag": valid_flag,
        })

    # POT thresholds: percentile over all valid daily flows for this station
    if len(df_valid) > 0:
        flows = df_valid["flow_cfs"].values
        for p in POT_THRESHOLDS:
            thr = np.percentile(flows, p)
            mask = df_valid["flow_cfs"] >= thr
            for _, row in df_valid.loc[mask].iterrows():
                pot_rows[p].append({
                    "gauge_id": gauge_id,
                    "date": row["date"].strftime("%Y-%m-%d"),
                    "flow_cfs": row["flow_cfs"],
                    "threshold_cfs": thr,
                })

    # per-station stats
    station_stats.append({
        "gauge_id": gauge_id,
        "n_total_days": len(df),
        "n_valid_days": int(valid.sum()),
        "first_date": df_valid["date"].min().strftime("%Y-%m-%d") if len(df_valid) else None,
        "last_date": df_valid["date"].max().strftime("%Y-%m-%d") if len(df_valid) else None,
        "n_water_years": int(grouped.ngroups),
        "n_valid_water_years": int((grouped.size() >= MIN_DAYS_PER_WATER_YEAR).sum()),
        "mean_flow_cfs": float(df_valid["flow_cfs"].mean()) if len(df_valid) else None,
    })

print("Writing outputs ...")
ams_df = pd.DataFrame(ams_rows)
ams_df.to_csv(os.path.join(ROOT, "annual_maxima.csv"), index=False)
print(f"  annual_maxima.csv: {len(ams_df):,} rows, "
      f"{ams_df['gauge_id'].nunique()} stations, "
      f"{ams_df['valid_flag'].sum():,} valid (>={MIN_DAYS_PER_WATER_YEAR} days)")

for p, rows in pot_rows.items():
    pot_df = pd.DataFrame(rows)
    pot_df.to_csv(os.path.join(ROOT, f"pot_series_{p}.csv"), index=False)
    print(f"  pot_series_{p}.csv: {len(pot_df):,} rows")

stats_df = pd.DataFrame(station_stats)
stats_df.to_csv(os.path.join(ROOT, "streamflow_station_stats.csv"), index=False)
print(f"  streamflow_station_stats.csv: {len(stats_df)} rows")
print("Done.")
