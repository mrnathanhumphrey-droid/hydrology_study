"""
Step 1 of the hydrology methodology probe.

Per PRE_REGISTRATION_HYDROLOGY.md §3:
- 5-feature Ward's hierarchical clustering on z-scored:
  lat, lon, log(area_gages2), elev_mean, aridity
- Three K grids: K=10 (primary), K=6, K=15 (for granularity cascade)
- Heterogeneity H1 per region (Hosking-Wallis 1997)
- Drop regions with n_r < 4 (singleton rule)
- Random seed 20260511

Writes:
  results/regionalization_K{K}.csv      per-catchment region assignment
  results/regionalization_summary.csv   per-region n_r, H1, dropped flag
  results/q_normalized_K{K}.csv         index-flood-normalized AMS, per (gauge, water_year)
"""
import os
import json
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.stats import zscore
from lmoments3 import distr as ld
from lmoments3.distr import gev

ROOT = "D:/Climate/data/hydrology_rfa"
RNG_SEED = 20260511
K_GRID = [6, 10, 15]
K_PRIMARY = 10
SINGLETON_THRESHOLD = 4  # drop regions with n_r < this

print(f"=== Regionalization: K_grid={K_GRID}, primary={K_PRIMARY}, singleton<{SINGLETON_THRESHOLD} ===")

# Load joined master
df = pd.read_csv(os.path.join(ROOT, "joined/camels_us_full.csv"),
                  dtype={"gauge_id": str})
print(f"Catchments: {len(df)}")

# Site characteristics for clustering (per §3)
feats_raw = pd.DataFrame({
    "lat": df["gauge_lat"],
    "lon": df["gauge_lon"],
    "log_area": np.log(df["area_gages2"]),
    "elev_mean": df["elev_mean"],
    "aridity": df["aridity"],
})
# Drop any NaN rows (should be 0 given the data fetch validated 671/671)
mask = feats_raw.notna().all(axis=1)
print(f"Catchments with all 5 features: {mask.sum()} / {len(df)}")
df = df[mask].reset_index(drop=True)
feats_raw = feats_raw[mask].reset_index(drop=True)

# Z-score CONUS-wide
feats_z = feats_raw.apply(zscore)
print(f"Z-scored features (CONUS-wide):")
print(feats_z.describe().round(3))

# Load AMS for index-flood normalization + L-moments H1 computation
ams = pd.read_csv(os.path.join(ROOT, "camels_us/annual_maxima.csv"),
                   dtype={"gauge_id": str})
ams = ams[ams["valid_flag"] == True].copy()
print(f"\nValid AMS rows: {len(ams):,}")

# Per-gauge mean AMS for index-flood normalization
ams_per_gauge_mean = ams.groupby("gauge_id")["annual_max_flow_cfs"].mean()
ams["q_normalized"] = ams["annual_max_flow_cfs"] / ams["gauge_id"].map(ams_per_gauge_mean)

# Catchments with sufficient AMS record (>= 10 valid water years for stable L-moments)
n_valid_per_gauge = ams.groupby("gauge_id").size()
gauges_with_ams = set(n_valid_per_gauge[n_valid_per_gauge >= 10].index)
print(f"Gauges with >=10 valid AMS years: {len(gauges_with_ams)}")
df = df[df["gauge_id"].isin(gauges_with_ams)].reset_index(drop=True)
feats_z = feats_z.loc[df.index].reset_index(drop=True)
print(f"Catchments retained: {len(df)}")

# Re-index features to match retained catchments
feats_z = pd.DataFrame({
    "lat": zscore(df["gauge_lat"]),
    "lon": zscore(df["gauge_lon"]),
    "log_area": zscore(np.log(df["area_gages2"])),
    "elev_mean": zscore(df["elev_mean"]),
    "aridity": zscore(df["aridity"]),
})

# ----- Ward's hierarchical clustering -----
np.random.seed(RNG_SEED)
print(f"\n=== Ward's hierarchical clustering ===")
Z = linkage(feats_z.values, method="ward")
print(f"Linkage shape: {Z.shape}")

# Function to compute H1 statistic per region (Hosking-Wallis 1997)
# H1 is based on L-CV (L-moment coefficient of variation) heterogeneity vs simulated homogeneous regions
def compute_H1(region_q_dict, n_sim=500, rng=None):
    """H1 from H&W 1997, eq 4.3. region_q_dict: {gauge_id: array of normalized AMS}"""
    if rng is None:
        rng = np.random.default_rng(20260511)
    gauge_ids = list(region_q_dict.keys())
    n_gauges = len(gauge_ids)
    if n_gauges < 2:
        return np.nan
    # Compute per-site L-moment ratios
    ns = [len(region_q_dict[g]) for g in gauge_ids]
    try:
        from lmoments3 import lmom_ratios
        per_site = [lmom_ratios(region_q_dict[g], nmom=4) for g in gauge_ids]
        # L-CV (= L2/L1), L-skew (=t3), L-kurt (=t4)
        t_per_site = np.array([[s[1]/s[0], s[2], s[3]] for s in per_site])
        t_regional = np.average(t_per_site, axis=0, weights=ns)
        # V1: weighted sd of L-CV at sites vs regional mean
        V1_obs = np.sqrt(np.average((t_per_site[:, 0] - t_regional[0])**2, weights=ns))
    except Exception as e:
        print(f"  L-moments computation failed: {e}")
        return np.nan
    # Simulate n_sim homogeneous regions with same per-site n's, fitted kappa distribution
    # Simplified: use GEV fitted to pooled data, simulate, recompute V1
    pooled = np.concatenate(list(region_q_dict.values()))
    try:
        gev_params = gev.lmom_fit(pooled)
        V1_sim = []
        for _ in range(n_sim):
            sim_t = []
            for n_i in ns:
                samp = gev.rvs(**gev_params, size=n_i, random_state=rng)
                sim_lmom = lmom_ratios(samp, nmom=4)
                sim_t.append([sim_lmom[1]/sim_lmom[0], sim_lmom[2], sim_lmom[3]])
            sim_t = np.array(sim_t)
            sim_t_reg = np.average(sim_t, axis=0, weights=ns)
            sim_V1 = np.sqrt(np.average((sim_t[:, 0] - sim_t_reg[0])**2, weights=ns))
            V1_sim.append(sim_V1)
        V1_sim = np.array(V1_sim)
        mu_V = V1_sim.mean()
        sd_V = V1_sim.std()
        if sd_V == 0:
            return np.nan
        H1 = (V1_obs - mu_V) / sd_V
        return float(H1)
    except Exception as e:
        print(f"  H1 simulation failed: {e}")
        return np.nan

# Process each K
all_summary = []
for K in K_GRID:
    print(f"\n=== K={K} ===")
    labels = fcluster(Z, t=K, criterion="maxclust")
    df_K = df.copy()
    df_K["region"] = labels
    counts = df_K["region"].value_counts().sort_index()
    print(f"  region sizes: {counts.values.tolist()}")

    # Apply singleton rule
    valid_regions = counts[counts >= SINGLETON_THRESHOLD].index.tolist()
    dropped_regions = counts[counts < SINGLETON_THRESHOLD].index.tolist()
    df_K["region_used"] = df_K["region"].where(df_K["region"].isin(valid_regions), other=np.nan)
    print(f"  valid regions (n>={SINGLETON_THRESHOLD}): {len(valid_regions)}")
    if dropped_regions:
        print(f"  dropped regions (singleton/small): {dropped_regions} "
              f"({(df_K['region_used'].isna()).sum()} catchments)")

    # Compute H1 per valid region
    H1_per_region = {}
    rng = np.random.default_rng(RNG_SEED + K)
    for r in valid_regions:
        gauge_ids_r = df_K[df_K["region"] == r]["gauge_id"].tolist()
        region_q = {g: ams[ams["gauge_id"] == g]["q_normalized"].values for g in gauge_ids_r}
        H1_per_region[r] = compute_H1(region_q, n_sim=200, rng=rng)
        print(f"    region {r}: n={len(gauge_ids_r)}, H1={H1_per_region[r]:.3f}" if H1_per_region[r] is not None and not np.isnan(H1_per_region[r]) else f"    region {r}: n={len(gauge_ids_r)}, H1=NaN")

    # Save per-K assignment
    out_assign = df_K[["gauge_id", "region", "region_used"]].copy()
    out_assign["K"] = K
    out_assign.to_csv(os.path.join(ROOT, f"results/regionalization_K{K}.csv"), index=False)

    # Summary row per region
    for r in counts.index:
        all_summary.append({
            "K": K,
            "region": int(r),
            "n_catchments": int(counts[r]),
            "H1": float(H1_per_region.get(r, np.nan)) if r in valid_regions else np.nan,
            "valid_n_geq_4": r in valid_regions,
        })

summary_df = pd.DataFrame(all_summary)
summary_df.to_csv(os.path.join(ROOT, "results/regionalization_summary.csv"), index=False)
print(f"\nSaved results/regionalization_summary.csv ({len(summary_df)} rows)")
print(f"  H1 distribution per K:")
print(summary_df.groupby("K")["H1"].describe())

# Save the index-flood-normalized AMS for downstream Stan use (primary K only)
ams_with_region = ams.merge(
    pd.read_csv(os.path.join(ROOT, f"results/regionalization_K{K_PRIMARY}.csv"),
                dtype={"gauge_id": str})[["gauge_id", "region_used"]],
    on="gauge_id", how="left")
ams_with_region = ams_with_region[ams_with_region["region_used"].notna()].copy()
ams_with_region["region_used"] = ams_with_region["region_used"].astype(int)
ams_with_region[["gauge_id", "water_year", "annual_max_flow_cfs", "q_normalized", "region_used"]].to_csv(
    os.path.join(ROOT, f"results/q_normalized_K{K_PRIMARY}.csv"), index=False)
print(f"\nSaved results/q_normalized_K{K_PRIMARY}.csv ({len(ams_with_region):,} rows)")
print(f"  retained catchments: {ams_with_region['gauge_id'].nunique()}")
print(f"  retained regions: {ams_with_region['region_used'].nunique()}")
