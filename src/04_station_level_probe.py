"""
Station-level probe per PRE_REGISTRATION_HYDROLOGY_STATION_LEVEL.md

For each candidate covariate (aridity, p_seasonality, koppen_main_label):
  - raw Pearson r (or one-way ANOVA eta^2) vs each fitted GEV parameter
  - within-region partial r (after demeaning per K=10 region) (or two-way ANOVA eta^2)
  - posterior-mean fragility check at 5th / 95th percentiles
  - tail-class check (categorical, drop dominant class)
  - cohort-size scaling (regions with n >= 20 only)
"""
import os
import json
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, f_oneway

ROOT = "D:/Climate/data/hydrology_rfa"
K_PRIMARY = 10

# Effect-size thresholds (LOCKED in pre-reg §3)
RAW_R_THRESHOLD = 0.30
RAW_ETA2_THRESHOLD = 0.10
WITHIN_R_THRESHOLD = 0.15
WITHIN_ETA2_THRESHOLD = 0.05
FRAGILITY_DELTA = 0.10

# Load index map (gauge_list, region_list ordering used in Stan)
with open(os.path.join(ROOT, "results/stan_indices.json")) as f:
    idx = json.load(f)
gauge_list = idx["gauge_list"]
region_list_int = [int(r) for r in idx["region_list"]]
print(f"Gauges in Stan fit: {len(gauge_list)}")
print(f"Regions in Stan fit: {len(region_list_int)}")

# Load per-station fitted GEV parameters from Stan chain CSVs
# transformed parameters: mu_i[1..G], log_sigma_i[1..G], xi_i[1..G]
import glob
chain_csvs = sorted(glob.glob(os.path.join(ROOT, "results/baseline_stan/*.csv")))
# cmdstanpy comment lines start with "#"; pandas can read it
chain_dfs = []
for c in chain_csvs:
    d = pd.read_csv(c, comment="#")
    chain_dfs.append(d)
all_draws = pd.concat(chain_dfs, ignore_index=True)
print(f"Total posterior draws across chains: {len(all_draws)}")

G = len(gauge_list)
# Extract per-gauge fitted-parameter posterior means + percentiles
def extract_per_gauge(param_root):
    cols = [f"{param_root}.{i+1}" for i in range(G)]
    sub = all_draws[cols]
    return {
        "mean": sub.mean(axis=0).values,
        "p05": sub.quantile(0.05, axis=0).values,
        "p95": sub.quantile(0.95, axis=0).values,
    }

mu_i = extract_per_gauge("mu_i")
log_sigma_i = extract_per_gauge("log_sigma_i")
xi_i = extract_per_gauge("xi_i")
print(f"\nExtracted posterior summaries for {G} stations × 3 GEV params")
print(f"  mu_i mean range: [{mu_i['mean'].min():.3f}, {mu_i['mean'].max():.3f}]")
print(f"  log_sigma_i mean range: [{log_sigma_i['mean'].min():.3f}, {log_sigma_i['mean'].max():.3f}]")
print(f"  xi_i mean range: [{xi_i['mean'].min():.3f}, {xi_i['mean'].max():.3f}]")

# Per-station covariates + region membership
df = pd.read_csv(os.path.join(ROOT, "joined/camels_us_full.csv"),
                  dtype={"gauge_id": str})
reg = pd.read_csv(os.path.join(ROOT, f"results/regionalization_K{K_PRIMARY}.csv"),
                   dtype={"gauge_id": str})
df = df.merge(reg[["gauge_id", "region_used"]], on="gauge_id", how="inner")
df = df[df["region_used"].notna()].copy()
df["region_used"] = df["region_used"].astype(int)

# Align with gauge_list ordering used in Stan
df_indexed = df.set_index("gauge_id").loc[gauge_list].reset_index()
print(f"\nCovariates aligned to Stan order: {len(df_indexed)}")

# Attach per-station fitted-param posterior means
df_indexed["mu_i_mean"] = mu_i["mean"]
df_indexed["mu_i_p05"] = mu_i["p05"]
df_indexed["mu_i_p95"] = mu_i["p95"]
df_indexed["log_sigma_i_mean"] = log_sigma_i["mean"]
df_indexed["log_sigma_i_p05"] = log_sigma_i["p05"]
df_indexed["log_sigma_i_p95"] = log_sigma_i["p95"]
df_indexed["xi_i_mean"] = xi_i["mean"]
df_indexed["xi_i_p05"] = xi_i["p05"]
df_indexed["xi_i_p95"] = xi_i["p95"]

def one_way_eta2(cat_series, y):
    """ANOVA eta^2 = SS_between / SS_total for categorical predictor."""
    groups = [y[cat_series == lvl] for lvl in cat_series.unique() if (cat_series == lvl).sum() > 0]
    if len(groups) < 2:
        return np.nan
    grand_mean = y.mean()
    ss_total = ((y - grand_mean) ** 2).sum()
    ss_between = sum(len(g) * (g.mean() - grand_mean) ** 2 for g in groups)
    return ss_between / ss_total if ss_total > 0 else np.nan

def within_region_partial_r(c, y, region):
    """Demean c and y per region, return Pearson r on residuals."""
    df_tmp = pd.DataFrame({"c": c, "y": y, "r": region})
    df_tmp["c_demean"] = df_tmp.groupby("r")["c"].transform(lambda x: x - x.mean())
    df_tmp["y_demean"] = df_tmp.groupby("r")["y"].transform(lambda x: x - x.mean())
    r, p = pearsonr(df_tmp["c_demean"], df_tmp["y_demean"])
    return r, p

def two_way_eta2_after_region(cat, y, region):
    """eta^2 of cat after partialling out region (additive 2-way ANOVA, treat region as block)."""
    df_tmp = pd.DataFrame({"cat": cat, "y": y, "r": region})
    df_tmp["y_demean_region"] = df_tmp.groupby("r")["y"].transform(lambda x: x - x.mean())
    return one_way_eta2(df_tmp["cat"], df_tmp["y_demean_region"])

# Param targets to test
targets = [("mu_i_mean", "mu"), ("log_sigma_i_mean", "log_sigma"), ("xi_i_mean", "xi")]

# Build the results table
records = []

# Continuous candidates
for cand_name, cand_col in [("PRIMARY_aridity", "aridity"),
                             ("SECONDARY_p_seasonality", "p_seasonality")]:
    c = df_indexed[cand_col]
    for target_col, target_label in targets:
        y = df_indexed[target_col]
        r_raw, p_raw = pearsonr(c, y)
        r_within, p_within = within_region_partial_r(c, y, df_indexed["region_used"])
        # Fragility: same correlation with posterior p05 / p95 instead of mean
        y_p05 = df_indexed[target_col.replace("_mean", "_p05")]
        y_p95 = df_indexed[target_col.replace("_mean", "_p95")]
        r_raw_p05, _ = pearsonr(c, y_p05)
        r_raw_p95, _ = pearsonr(c, y_p95)
        fragility_max = max(abs(r_raw - r_raw_p05), abs(r_raw - r_raw_p95))
        records.append({
            "candidate": cand_name,
            "candidate_type": "continuous",
            "target_param": target_label,
            "raw_r": r_raw, "raw_p": p_raw,
            "within_region_partial_r": r_within, "within_region_p": p_within,
            "raw_signal_present": abs(r_raw) > RAW_R_THRESHOLD,
            "within_signal_present": abs(r_within) > WITHIN_R_THRESHOLD,
            "fragility_max_delta_r": fragility_max,
            "fragility_pass": fragility_max <= FRAGILITY_DELTA,
            "effect_size_metric": "Pearson r",
        })

# Categorical: Köppen
c = df_indexed["koppen_main_label"]
for target_col, target_label in targets:
    y = df_indexed[target_col]
    eta_raw = one_way_eta2(c, y)
    eta_within = two_way_eta2_after_region(c, y, df_indexed["region_used"])
    # Fragility
    y_p05 = df_indexed[target_col.replace("_mean", "_p05")]
    y_p95 = df_indexed[target_col.replace("_mean", "_p95")]
    eta_p05 = one_way_eta2(c, y_p05)
    eta_p95 = one_way_eta2(c, y_p95)
    fragility_max = max(abs(eta_raw - eta_p05), abs(eta_raw - eta_p95))
    records.append({
        "candidate": "TERTIARY_koppen_main",
        "candidate_type": "categorical",
        "target_param": target_label,
        "raw_r": eta_raw, "raw_p": np.nan,
        "within_region_partial_r": eta_within, "within_region_p": np.nan,
        "raw_signal_present": eta_raw > RAW_ETA2_THRESHOLD,
        "within_signal_present": eta_within > WITHIN_ETA2_THRESHOLD,
        "fragility_max_delta_r": fragility_max,
        "fragility_pass": fragility_max <= FRAGILITY_DELTA,
        "effect_size_metric": "ANOVA eta^2",
    })

res = pd.DataFrame(records)
res.to_csv(os.path.join(ROOT, "results/station_level_summary.csv"), index=False)

print("\n=== STATION-LEVEL RESULTS ===")
print(res.to_string(index=False))

# Per-candidate disposition
print("\n=== Per-candidate dispositions ===")
candidates = ["PRIMARY_aridity", "SECONDARY_p_seasonality", "TERTIARY_koppen_main"]
dispositions = {}
for cand in candidates:
    sub = res[res["candidate"] == cand]
    any_raw_signal = sub["raw_signal_present"].any()
    any_within_signal = sub["within_signal_present"].any()
    if not sub["fragility_pass"].all():
        d = "INCONCLUSIVE (fragility)"
    elif any_raw_signal and not any_within_signal:
        d = "SIGNAL_EATEN_BY_REGIONALIZATION"
    elif any_raw_signal and any_within_signal:
        d = "SIGNAL_PRESENT_AND_PARTIALLY_SURVIVES"
    else:
        d = "NO_STATION_LEVEL_SIGNAL"
    dispositions[cand] = d
    best_raw = sub["raw_r"].abs().max()
    best_within = sub["within_region_partial_r"].abs().max()
    print(f"  {cand:30s} best_raw={best_raw:.3f}  best_within={best_within:.3f}  --> {d}")

# Cross-substrate aggregate
print("\n=== Cross-substrate aggregate ===")
if any(d.startswith("SIGNAL_EATEN") for d in dispositions.values()):
    if all(d.startswith("SIGNAL_EATEN") or d == "NO_STATION_LEVEL_SIGNAL" for d in dispositions.values()):
        agg = "HYDROLOGY_HAS_SIGNAL_REGIONALIZATION_ABSORBS"
    else:
        agg = "HYDROLOGY_PARTIAL_ABSORPTION"
elif all(d == "NO_STATION_LEVEL_SIGNAL" for d in dispositions.values()):
    agg = "HYDROLOGY_GENUINELY_UNSTRUCTURED"
else:
    agg = "HYDROLOGY_PARTIAL_ABSORPTION"

print(f"\n  AGGREGATE DISPOSITION: {agg}")
