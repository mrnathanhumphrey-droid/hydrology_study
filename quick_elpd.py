"""Quick ELPD signal extraction across the 4 LOO fits.

Bypasses the broken eval. Reads each fit's 4 chain CSVs, extracts log_lik_test
columns, computes ELPD = sum_i logmeanexp(log_lik_test[draws, i]) per fit.

Compares baseline vs aridity vs low_prec_freq vs shuffled to surface whether
the structural priors beat baseline + whether shuffled (NULL) beats them.
"""
import pathlib, numpy as np, pandas as pd
from scipy.special import logsumexp

ROOT = pathlib.Path(r"D:/Climate/data/hydrology_rfa/results/per_station")

def load_fit_loglik(fit_dir):
    chains = sorted(fit_dir.glob("per_station_structural_gev-*.csv"))
    if not chains:
        return None
    draws_per_chain = []
    for ch_path in chains:
        df = pd.read_csv(ch_path, comment="#")
        ll_cols = [c for c in df.columns if c.startswith("log_lik_test.")]
        if not ll_cols:
            return None
        draws_per_chain.append(df[ll_cols].values)  # (draws, N_test)
    return np.vstack(draws_per_chain)  # (total_draws, N_test)

results = []
for spec in ["baseline","low_prec_freq","aridity","shuffled"]:
    fit_dir = ROOT / spec / "loo"
    ll = load_fit_loglik(fit_dir)
    if ll is None:
        print(f"{spec}: log_lik_test missing")
        continue
    n_draws, n_test = ll.shape
    # ELPD per held-out obs: logmeanexp = logsumexp(ll) - log(n_draws)
    lppd_per_obs = logsumexp(ll, axis=0) - np.log(n_draws)
    elpd_sum = lppd_per_obs.sum()
    elpd_se = np.sqrt(n_test) * lppd_per_obs.std()
    results.append({
        "spec": spec, "n_draws": n_draws, "n_test": n_test,
        "elpd": round(elpd_sum, 2), "elpd_se": round(elpd_se, 2),
        "lppd_per_obs_mean": round(lppd_per_obs.mean(), 3),
    })
    print(f"{spec:<14} n_draws={n_draws:5,}  n_test={n_test:5,}  ELPD={elpd_sum:+.2f} (SE {elpd_se:.2f})")

if len(results) >= 2:
    print("\n=== Pairwise ELPD differences (vs baseline) ===")
    baseline = next((r for r in results if r["spec"]=="baseline"), None)
    if baseline:
        for r in results:
            if r["spec"] == "baseline": continue
            d = r["elpd"] - baseline["elpd"]
            # Approximate SE of difference using independent-pointwise approximation
            print(f"  {r['spec']:<14} vs baseline  ΔELPD = {d:+.2f}")

import json
out_p = pathlib.Path(r"D:/Climate/data/hydrology_rfa/results/per_station/quick_elpd_summary.json")
out_p.write_text(json.dumps(results, indent=2))
print(f"\nwrote {out_p}")
