"""
Five cheap threads on the hydrology probe data, all using existing baseline Stan draws.

Threads:
  1. p_seasonality deep dive — why is it flat? non-linear / threshold / range-limited?
  2. aridity -> GEV functional form — linear / threshold / curved?
  3. posterior-uncertainty (per-station SD) correlation with aridity
  4. L1 sweep across all CAMELS attributes — find other operationalization-mismatch candidates
  5. granularity-absorption curve — within-region partial r at K=6, K=10, K=15

Output: results/deeper_threads/ (one file per thread + summary)
"""
import os
import glob
import json
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from scipy.stats import f_oneway

ROOT = "D:/Climate/data/hydrology_rfa"
OUT_DIR = os.path.join(ROOT, "results/deeper_threads")
os.makedirs(OUT_DIR, exist_ok=True)

# ============= LOAD =============
with open(os.path.join(ROOT, "results/stan_indices.json")) as f:
    idx = json.load(f)
gauge_list = idx["gauge_list"]
G = len(gauge_list)

chain_csvs = sorted(glob.glob(os.path.join(ROOT, "results/baseline_stan/*.csv")))
chain_dfs = [pd.read_csv(c, comment="#") for c in chain_csvs]
all_draws = pd.concat(chain_dfs, ignore_index=True)

def per_gauge_stats(root):
    cols = [f"{root}.{i+1}" for i in range(G)]
    sub = all_draws[cols]
    return {
        "mean": sub.mean(axis=0).values,
        "sd": sub.std(axis=0).values,
        "p05": sub.quantile(0.05, axis=0).values,
        "p95": sub.quantile(0.95, axis=0).values,
        "width": (sub.quantile(0.95, axis=0) - sub.quantile(0.05, axis=0)).values,
    }

mu = per_gauge_stats("mu_i")
log_sigma = per_gauge_stats("log_sigma_i")
xi = per_gauge_stats("xi_i")

# CAMELS joined + region assignments at all K
df = pd.read_csv(os.path.join(ROOT, "joined/camels_us_full.csv"),
                  dtype={"gauge_id": str})
reg_dict = {}
for K in [6, 10, 15]:
    r = pd.read_csv(os.path.join(ROOT, f"results/regionalization_K{K}.csv"),
                     dtype={"gauge_id": str})
    reg_dict[K] = r.set_index("gauge_id")["region_used"]
df = df.merge(reg_dict[10].rename("region_K10"), left_on="gauge_id", right_index=True, how="left")
df["region_K10"] = df["region_K10"].astype("Int64")

# Align to Stan gauge order
df_i = df.set_index("gauge_id").loc[gauge_list].reset_index()
for K in [6, 10, 15]:
    df_i[f"region_K{K}"] = df_i["gauge_id"].map(reg_dict[K]).astype("Int64")
# Attach per-station GEV summaries
df_i["mu_mean"] = mu["mean"]; df_i["mu_sd"] = mu["sd"]; df_i["mu_width"] = mu["width"]
df_i["xi_mean"] = xi["mean"]; df_i["xi_sd"] = xi["sd"]; df_i["xi_width"] = xi["width"]
df_i["log_sigma_mean"] = log_sigma["mean"]; df_i["log_sigma_sd"] = log_sigma["sd"]; df_i["log_sigma_width"] = log_sigma["width"]
print(f"Stations: {len(df_i)}  (3 GEV params × posterior mean/sd/width attached)")

# Helpers
def within_region_partial_r(c, y, region):
    """Pearson r after demeaning both c and y within region."""
    if y.std() == 0 or c.std() == 0:
        return (np.nan, np.nan)
    d = pd.DataFrame({"c": c, "y": y, "r": region}).dropna()
    if d["r"].nunique() < 2:
        return pearsonr(d["c"], d["y"])
    d["c_dm"] = d.groupby("r")["c"].transform(lambda x: x - x.mean())
    d["y_dm"] = d.groupby("r")["y"].transform(lambda x: x - x.mean())
    return pearsonr(d["c_dm"], d["y_dm"])


# ============= THREAD 1: p_seasonality deep dive =============
print("\n" + "="*60)
print("THREAD 1: why is p_seasonality flat?")
print("="*60)

ps = df_i["p_seasonality"]
print(f"  p_seasonality CONUS range: [{ps.min():.3f}, {ps.max():.3f}], "
      f"sd={ps.std():.3f}, IQR=[{ps.quantile(.25):.3f}, {ps.quantile(.75):.3f}]")
print(f"  aridity range for comparison: [{df_i['aridity'].min():.2f}, {df_i['aridity'].max():.2f}], "
      f"sd={df_i['aridity'].std():.2f}")

# 1a. Linear vs Spearman vs binned
print("\n  Pearson vs Spearman (does ranking help?):")
for target_name, y in [("mu", df_i["mu_mean"]), ("log_sigma", df_i["log_sigma_mean"]), ("xi", df_i["xi_mean"])]:
    r_p, _ = pearsonr(ps, y)
    r_s, _ = spearmanr(ps, y)
    print(f"    vs {target_name:10s}  Pearson={r_p:+.3f}  Spearman={r_s:+.3f}")

# 1b. Binned look — does it become significant in some range?
print("\n  Decile-binned mean GEV params (looking for non-monotone):")
df_i["ps_decile"] = pd.qcut(ps, 10, labels=False, duplicates="drop")
binned = df_i.groupby("ps_decile").agg(
    n=("gauge_id", "size"),
    ps_mid=("p_seasonality", "mean"),
    mu_mean=("mu_mean", "mean"),
    log_sigma_mean=("log_sigma_mean", "mean"),
    xi_mean=("xi_mean", "mean"),
).round(3)
print(binned.to_string())

# 1c. Does p_seasonality predict MEAN AMS (not GEV params themselves)?
# Pull mean_flow_cfs from joined file — that's the index flood Q_bar
print(f"\n  vs raw mean_flow_cfs (index flood): r = "
      f"{pearsonr(ps, df_i['mean_flow_cfs'])[0]:+.3f}")
print(f"  vs log(mean_flow_cfs):                r = "
      f"{pearsonr(ps, np.log(df_i['mean_flow_cfs']))[0]:+.3f}")
print(f"  (test: maybe seasonality drives BASE flow, not GEV of index-flood-normalized AMS)")

# Save
binned.to_csv(os.path.join(OUT_DIR, "thread1_pseasonality_decile.csv"))


# ============= THREAD 2: aridity -> GEV functional form =============
print("\n" + "="*60)
print("THREAD 2: aridity -> GEV functional form")
print("="*60)

ar = df_i["aridity"]
for tname, y in [("mu", df_i["mu_mean"]), ("xi", df_i["xi_mean"])]:
    print(f"\n  Target: {tname}_i")
    # Linear fit
    from numpy.polynomial import polynomial as P
    p1 = np.polyfit(ar, y, 1)
    yhat_lin = np.polyval(p1, ar)
    mse_lin = ((y - yhat_lin) ** 2).mean()
    # Quadratic
    p2 = np.polyfit(ar, y, 2)
    yhat_q = np.polyval(p2, ar)
    mse_q = ((y - yhat_q) ** 2).mean()
    # Cubic
    p3 = np.polyfit(ar, y, 3)
    yhat_c = np.polyval(p3, ar)
    mse_c = ((y - yhat_c) ** 2).mean()
    # Log-aridity linear (handles right skew)
    log_ar = np.log(ar)
    p1l = np.polyfit(log_ar, y, 1)
    yhat_log = np.polyval(p1l, log_ar)
    mse_log = ((y - yhat_log) ** 2).mean()
    print(f"    linear MSE:     {mse_lin:.5f}  (slope={p1[0]:+.4f})")
    print(f"    quadratic MSE:  {mse_q:.5f}  (improvement vs linear: {(1-mse_q/mse_lin)*100:+.1f}%)")
    print(f"    cubic MSE:      {mse_c:.5f}  (improvement vs linear: {(1-mse_c/mse_lin)*100:+.1f}%)")
    print(f"    log-aridity MSE:{mse_log:.5f}  (improvement vs linear: {(1-mse_log/mse_lin)*100:+.1f}%)")

# Threshold / segmented test: does residual change sign across aridity quartiles?
print("\n  Aridity quartile mean residual (after linear fit, looking for systematic curvature):")
for tname, y in [("mu", df_i["mu_mean"]), ("xi", df_i["xi_mean"])]:
    p1 = np.polyfit(ar, y, 1)
    resid = y - np.polyval(p1, ar)
    df_i[f"_{tname}_resid"] = resid
    df_i[f"_ar_q"] = pd.qcut(ar, 4, labels=False)
    by_q = df_i.groupby("_ar_q")[f"_{tname}_resid"].mean()
    print(f"    {tname}: Q1={by_q[0]:+.4f}  Q2={by_q[1]:+.4f}  Q3={by_q[2]:+.4f}  Q4={by_q[3]:+.4f}")
    print(f"    {'  (systematic curvature)' if abs(by_q.diff().abs().diff().fillna(0)).sum() > 0.005 else '  (approximately linear)'}")


# ============= THREAD 3: posterior-uncertainty correlation =============
print("\n" + "="*60)
print("THREAD 3: posterior-uncertainty (per-station SD/width) vs aridity")
print("="*60)

for tname, sd_col, width_col in [("mu", "mu_sd", "mu_width"),
                                   ("log_sigma", "log_sigma_sd", "log_sigma_width"),
                                   ("xi", "xi_sd", "xi_width")]:
    r_sd, p_sd = pearsonr(ar, df_i[sd_col])
    r_w, p_w = pearsonr(ar, df_i[width_col])
    print(f"  aridity -> posterior SD of {tname:10s}: r={r_sd:+.3f} (p={p_sd:.2e})")
    print(f"  aridity -> posterior 90%-CI width of {tname:10s}: r={r_w:+.3f} (p={p_w:.2e})")
print(f"\n  Interpretation: positive r = drier stations have wider posteriors (data informs less)")
print(f"  Negative r = drier stations have tighter posteriors (data informs more)")


# ============= THREAD 4: L1 sweep across CAMELS attributes =============
print("\n" + "="*60)
print("THREAD 4: L1 sweep — per-station + within-K10 partial r across all CAMELS attributes")
print("="*60)

# Identify all numeric attribute cols (skip identifiers, gauge_id, names, etc.)
EXCLUDE = {"gauge_id", "huc_02", "gauge_name", "gauge_lat", "gauge_lon",
           "region", "region_used", "region_K6", "region_K10", "region_K15",
           "ps_decile", "_ar_q",
           "lat", "lon", "koppen_code", "koppen_subtype", "koppen_main_label",
           "us_l3_code", "us_l3_name", "na_l2_code", "na_l2_name", "na_l1_code", "na_l1_name",
           "n_valid_days", "first_date", "last_date", "n_water_years", "n_valid_water_years",
           "mean_flow_cfs",
           # GEV summaries themselves (we're predicting these)
           "mu_mean", "mu_sd", "mu_width", "xi_mean", "xi_sd", "xi_width",
           "log_sigma_mean", "log_sigma_sd", "log_sigma_width",
           "_mu_resid", "_xi_resid"}

attr_cols = []
for c in df_i.columns:
    if c in EXCLUDE:
        continue
    if pd.api.types.is_numeric_dtype(df_i[c]):
        nn = df_i[c].notna().sum()
        if nn >= 0.95 * len(df_i):  # mostly populated
            attr_cols.append(c)
print(f"  Numeric CAMELS attributes to sweep: {len(attr_cols)}")

sweep = []
for c in attr_cols:
    vec = df_i[c]
    if vec.std() == 0:
        continue
    valid = vec.notna()
    for tname, y in [("mu", df_i["mu_mean"]), ("log_sigma", df_i["log_sigma_mean"]), ("xi", df_i["xi_mean"])]:
        v = vec[valid]; yv = y[valid]; rv = df_i["region_K10"][valid]
        r_raw, p_raw = pearsonr(v, yv)
        r_within, p_within = within_region_partial_r(v, yv, rv)
        sweep.append({
            "attribute": c,
            "target_param": tname,
            "raw_r": r_raw, "raw_p": p_raw,
            "within_K10_partial_r": r_within, "within_K10_p": p_within,
            "raw_abs_r": abs(r_raw),
            "within_abs_r": abs(r_within),
        })
sweep_df = pd.DataFrame(sweep).sort_values("raw_abs_r", ascending=False)
sweep_df.to_csv(os.path.join(OUT_DIR, "thread4_l1_camels_sweep.csv"), index=False)

print(f"\n  Top 20 by raw |r| (any GEV param):")
print(sweep_df.head(20)[["attribute", "target_param", "raw_r", "within_K10_partial_r"]].to_string(index=False))

print(f"\n  Top 20 by within-region |r| (signal that survives Renard clustering):")
print(sweep_df.sort_values("within_abs_r", ascending=False).head(20)
      [["attribute", "target_param", "raw_r", "within_K10_partial_r"]].to_string(index=False))

# How many candidates pass the original screening thresholds?
n_raw_pass = (sweep_df["raw_abs_r"] > 0.30).sum()
n_within_pass = (sweep_df["within_abs_r"] > 0.15).sum()
n_both = ((sweep_df["raw_abs_r"] > 0.30) & (sweep_df["within_abs_r"] > 0.15)).sum()
print(f"\n  Sweep summary:")
print(f"    {n_raw_pass} (attribute × GEV param) pairs with |raw_r| > 0.30")
print(f"    {n_within_pass} pairs with |within-K10 r| > 0.15")
print(f"    {n_both} pairs that pass BOTH thresholds")
print(f"    Total pairs tested: {len(sweep_df)}")


# ============= THREAD 5: granularity-absorption curve =============
print("\n" + "="*60)
print("THREAD 5: within-region partial r vs K (absorption curve)")
print("="*60)

# Take aridity -> mu_i as the strongest signal; map absorption across K=6/10/15
abs_curve = []
for K in [6, 10, 15]:
    for tname, y in [("mu", df_i["mu_mean"]), ("log_sigma", df_i["log_sigma_mean"]), ("xi", df_i["xi_mean"])]:
        r_within, p_within = within_region_partial_r(df_i["aridity"], y, df_i[f"region_K{K}"])
        r_raw, _ = pearsonr(df_i["aridity"], y)
        abs_curve.append({
            "K": K,
            "target_param": tname,
            "raw_r": r_raw,
            "within_partial_r": r_within,
            "absorption_pct": 100 * (1 - abs(r_within) / abs(r_raw)) if abs(r_raw) > 1e-6 else np.nan,
        })
ac_df = pd.DataFrame(abs_curve)
ac_df.to_csv(os.path.join(OUT_DIR, "thread5_absorption_curve.csv"), index=False)
print(ac_df.round(3).to_string(index=False))

print("\n" + "="*60)
print("ALL 5 THREADS COMPLETE")
print("="*60)
print(f"  outputs at: {OUT_DIR}")
print(f"    thread1_pseasonality_decile.csv")
print(f"    thread4_l1_camels_sweep.csv")
print(f"    thread5_absorption_curve.csv")
