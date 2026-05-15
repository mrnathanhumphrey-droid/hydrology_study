"""
Step 3: Screening per PRE_REGISTRATION_HYDROLOGY.md §6.

For each candidate covariate, compute within-region range (z-scored CONUS-wide
per §5), then correlate (Pearson) with log(baseline-fitted tau_*_r) for each
parameter * in {mu, log_sigma, xi}.

Advancement: |r| > 0.50 AND p < 0.05 on at least one of the three parameters.

K = 10 (primary) regionalization used.

Writes:
  results/screening_summary.csv
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

ROOT = "D:/Climate/data/hydrology_rfa"
K_PRIMARY = 10

# Load data
df = pd.read_csv(os.path.join(ROOT, "joined/camels_us_full.csv"),
                  dtype={"gauge_id": str})
reg = pd.read_csv(os.path.join(ROOT, f"results/regionalization_K{K_PRIMARY}.csv"),
                   dtype={"gauge_id": str})
df = df.merge(reg[["gauge_id", "region_used"]], on="gauge_id", how="inner")
df = df[df["region_used"].notna()].copy()
df["region_used"] = df["region_used"].astype(int)

tau = pd.read_csv(os.path.join(ROOT, "results/baseline_tau_r.csv"))

# Compute within-region range for each candidate
# Per §5: c̃_r = (max - min within region) / sd_CONUS(c)
def within_region_range_continuous(col):
    sd_conus = df[col].std()
    return df.groupby("region_used")[col].agg(lambda x: (x.max() - x.min())) / sd_conus

def within_region_count_categorical(col):
    """For Köppen: count of unique main groups in each region (z-scored)."""
    counts = df.groupby("region_used")[col].nunique()
    return (counts - counts.mean()) / counts.std()

candidates = {
    "PRIMARY_aridity_range": within_region_range_continuous("aridity"),
    "SECONDARY_pseasonality_range": within_region_range_continuous("p_seasonality"),
    "TERTIARY_koppen_main_count": within_region_count_categorical("koppen_main_label"),
}

# Show the within-region range values
print("=== Within-region range (z-scored) per candidate × region ===")
candidate_df = pd.concat(candidates, axis=1)
print(candidate_df.round(3))

# Build screening table
records = []
for cand_name, cand_series in candidates.items():
    for tau_col in ["tau_mu_r_mean", "tau_lsigma_r_mean", "tau_xi_r_mean"]:
        # Align by region
        merged = pd.DataFrame({
            "candidate_range": cand_series,
            "log_tau": np.log(tau.set_index("region")[tau_col]),
        }).dropna()
        if len(merged) < 4:
            continue
        r, p = pearsonr(merged["candidate_range"], merged["log_tau"])
        records.append({
            "candidate": cand_name,
            "tau_parameter": tau_col.replace("_mean", "").replace("tau_", "").replace("_r", ""),
            "pearson_r": r,
            "p_value": p,
            "n_regions": len(merged),
            "passes_screen": (abs(r) > 0.50) and (p < 0.05),
        })

screen_df = pd.DataFrame(records)
screen_df.to_csv(os.path.join(ROOT, "results/screening_summary.csv"), index=False)

print("\n=== Screening results ===")
print(screen_df.to_string(index=False))

# Advancement decision: per pre-reg §6
print("\n=== Advancement (|r|>0.50 AND p<0.05 on at least one parameter) ===")
advance = {}
for cand in candidates:
    sub = screen_df[screen_df["candidate"] == cand]
    passes_any = sub["passes_screen"].any()
    best_r = sub["pearson_r"].abs().max()
    best_p = sub.loc[sub["pearson_r"].abs().idxmax(), "p_value"]
    advance[cand] = passes_any
    flag = "ADVANCE" if passes_any else "FAIL"
    print(f"  {cand:40s} best |r|={best_r:.3f} (p={best_p:.4f})  -->{flag}")

n_survivors = sum(advance.values())
print(f"\n=== Total survivors: {n_survivors} / 3 ===")
if n_survivors == 0:
    print("\n>>> ALL CANDIDATES FAIL SCREENING <<<")
    print("Per pre-reg §6: probe terminates at CROSS_DOMAIN_NULL_AT_HYDROLOGY without validation.")
else:
    print(f"\n>>> {n_survivors} survivor(s) advance to validation phase <<<")
    survivors = [c for c, a in advance.items() if a]
    print(f"  survivors: {survivors}")
