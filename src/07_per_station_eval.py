"""Aggregate per-station LPPDs into disposition + bootstrap CIs + adversarial cascade.

Per PRE_REGISTRATION_HYDROLOGY_PER_STATION.md §6-§8.

LPPD per held-out catchment = log mean_s exp(log_lik_test_s_n) for n in catchment's AMS rows,
summed over rows.

Outputs:
    results/per_station/lppd_per_catchment.csv      — per (spec, mode, fold, gauge_id) LPPD
    results/per_station/delta_per_catchment.csv     — Δ = spec - baseline_corresponding
    results/per_station/disposition_table.csv       — per-spec mean Δ + CI + decision
    results/per_station/cascade_results.csv         — cascade A-D
    results/per_station/PER_STATION_RESULTS.md      — top-level disposition + narrative
"""

import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("D:/Climate/data/hydrology_rfa")
RESULTS = ROOT / "results" / "per_station"

SPECS_STRUCT = ["low_prec_freq", "aridity", "shuffled"]
ALL_SPECS = ["baseline"] + SPECS_STRUCT
N_LORO_FOLDS = 10
BOOTSTRAP_B = 1000
PRIMARY_SPEC = "low_prec_freq"
SECONDARY_SPEC = "aridity"
NULL_SPEC = "shuffled"
THRESH_DELTA_NATS = 2.0  # decision rule: Δ > +2 to validate


def logsumexp(x):
    """Numerically stable log(sum(exp(x))). x is array."""
    m = np.max(x)
    return m + np.log(np.sum(np.exp(x - m)))


def _load_loglik_from_chain_csvs(fit_dir, N_test):
    """Read log_lik_test cols directly from chain CSVs (posterior.parquet has a save bug).

    Chain CSVs are named *.csv at fit_dir's top level (excluding _watchdog/convergence/test_ams etc).
    Returns LL of shape [total_draws, N_test] or None on failure.
    """
    # Chain CSVs are named like "<model_stem>-<timestamp>_<chain_idx>.csv"
    # (per_station_structural_gev-...csv or baseline_with_test_gev-...csv).
    # Exclude holdout_meta.csv, convergence.csv, test_ams.csv.
    chain_csvs = sorted([
        p for p in fit_dir.glob("*-*_*.csv")
        if p.name not in ("convergence.csv", "test_ams.csv", "holdout_meta.csv")
        and not p.name.startswith("_")
    ])
    if not chain_csvs:
        return None
    ll_cols = [f"log_lik_test.{i+1}" for i in range(N_test)]
    chain_LL = []
    for ch in chain_csvs:
        df = pd.read_csv(ch, comment="#", usecols=ll_cols)
        if df.shape[1] != N_test:
            logging.warning(f"chain {ch.name} missing log_lik_test cols: got {df.shape[1]} of {N_test}")
            return None
        arr = df.to_numpy()
        # Force float dtype — some chain CSVs have object dtype from sparse missing
        if arr.dtype == object:
            arr = pd.to_numeric(df.values.ravel(), errors="coerce").reshape(arr.shape).astype(float)
        else:
            arr = arr.astype(float, copy=False)
        chain_LL.append(arr)
    return np.vstack(chain_LL)


def compute_lppd_per_catchment(fit_dir):
    """For a single fit, compute LPPD per held-out catchment.

    log_lik_test comes from chain CSVs (posterior.parquet save was bugged — silently dropped
    log_lik_test cols due to cmdstanpy bracket-vs-dot column-name mismatch in 06's extract_posterior).
    Group by gauge_id (each catchment has multiple AMS rows).
    LPPD_n = log(1/S sum_s exp(log_lik_test_s_n))   (per AMS row)
    LPPD_gauge = sum over AMS rows in that gauge
    """
    if not (fit_dir / "DONE").exists():
        return None
    test_ams_path = fit_dir / "test_ams.csv"
    if not test_ams_path.exists():
        return None

    test_ams = pd.read_csv(test_ams_path, dtype={"gauge_id": str})
    N_test = len(test_ams)

    LL = _load_loglik_from_chain_csvs(fit_dir, N_test)
    if LL is None:
        logging.warning(f"missing log_lik_test cols in {fit_dir} chain CSVs")
        return None
    S = LL.shape[0]

    # Per-AMS LPPD = logsumexp - log(S)
    LL_max = LL.max(axis=0, keepdims=True)
    log_mean_exp = np.log(np.exp(LL - LL_max).mean(axis=0)) + LL_max.squeeze(0)
    log_mean_exp = log_mean_exp.astype(float)
    test_ams = test_ams.copy()
    test_ams["lppd_per_ams"] = log_mean_exp

    # Sum per catchment
    per_gauge = test_ams.groupby("gauge_id")["lppd_per_ams"].sum().rename("lppd").reset_index()
    per_gauge["region_used"] = test_ams.groupby("gauge_id")["region_used"].first().values
    per_gauge["n_ams"] = test_ams.groupby("gauge_id").size().values
    return per_gauge


def load_all_lppds():
    """Build long-form table: spec, mode, fold, gauge_id, region_used, lppd, n_ams."""
    rows = []
    for spec in ALL_SPECS:
        # LOO
        d = RESULTS / spec / "loo"
        per_g = compute_lppd_per_catchment(d)
        if per_g is not None:
            per_g["spec"] = spec
            per_g["mode"] = "loo"
            per_g["fold"] = 0
            rows.append(per_g)
            logging.info(f"loaded LOO {spec}: {len(per_g)} catchments")
        else:
            logging.warning(f"missing LOO {spec}")
        # LORO
        if spec == "baseline":
            continue  # baseline LORO uses fixed prior; no fits to load
        for fold in range(1, N_LORO_FOLDS + 1):
            d = RESULTS / spec / "loro" / f"fold_{fold:02d}"
            per_g = compute_lppd_per_catchment(d)
            if per_g is not None:
                per_g["spec"] = spec
                per_g["mode"] = "loro"
                per_g["fold"] = fold
                rows.append(per_g)
            else:
                logging.warning(f"missing LORO {spec} fold={fold}")
    if not rows:
        raise SystemExit("No fit results found")
    return pd.concat(rows, ignore_index=True)


def compute_baseline_loro_lppd_from_prior(test_ams_long, S=8000, rng_seed=20260512):
    """Baseline LORO LPPD from FIXED across-region prior (no fit needed).

    For each held-out catchment, draw mu_r, sigma_mu_r, log_sigma_r, sigma_lsigma_r,
    xi_r, sigma_xi_r from the fixed priors, then mu_i, log_sigma_i, xi_i, then
    compute log GEV pdf per AMS.

    Returns DataFrame with same shape as compute_lppd_per_catchment outputs:
        gauge_id, lppd, region_used, n_ams
    """
    from scipy.stats import genextreme

    rng = np.random.default_rng(rng_seed)
    # Draw S samples from priors (one set used across all catchments to approximate posterior predictive)
    mu_r = rng.normal(1.0, 0.5, S)
    sigma_mu_r = np.minimum(np.abs(rng.standard_cauchy(S)), 5.0)
    log_sigma_r = -0.7 + 0.5 * rng.normal(0, 1, S)
    sigma_lsigma_r = np.minimum(np.abs(rng.standard_cauchy(S)), 5.0)
    xi_r = 0.3 * rng.normal(0, 1, S)
    sigma_xi_r = np.minimum(np.abs(rng.standard_cauchy(S)), 5.0)

    rows = []
    for gauge_id, group in test_ams_long.groupby("gauge_id"):
        # Per-catchment GEV params, one draw per posterior sample
        mu_i = mu_r + sigma_mu_r * rng.normal(0, 1, S)
        log_sigma_i = log_sigma_r + sigma_lsigma_r * rng.normal(0, 1, S)
        xi_i = xi_r + sigma_xi_r * rng.normal(0, 1, S)
        sigma_i = np.exp(log_sigma_i)

        # For each AMS row, compute log p(q | mu_i, sigma_i, xi_i) per posterior draw
        ll_per_ams = []
        for q in group["q_normalized"].values:
            # GEV log-pdf using scipy convention: shape c = -xi (Jenkinson form)
            log_p = genextreme.logpdf(q, c=-xi_i, loc=mu_i, scale=sigma_i)
            log_p = np.where(np.isfinite(log_p), log_p, -1e10)
            lm = np.log(np.exp(log_p - np.max(log_p)).mean()) + np.max(log_p)
            ll_per_ams.append(lm)
        rows.append({
            "gauge_id": gauge_id,
            "lppd": float(np.sum(ll_per_ams)),
            "region_used": int(group["region_used"].iloc[0]),
            "n_ams": int(len(group)),
        })
    return pd.DataFrame(rows)


def aggregate_loro_baseline(all_lppd):
    """For each LORO fold (region held out), compute baseline LPPD on that region from fixed prior."""
    # Get the held-out catchments per fold from any structural spec's LORO fits.
    # Just take low_prec_freq LORO test_ams from each fold.
    out_rows = []
    for fold in range(1, N_LORO_FOLDS + 1):
        d = RESULTS / PRIMARY_SPEC / "loro" / f"fold_{fold:02d}"
        ams_path = d / "test_ams.csv"
        if not ams_path.exists():
            logging.warning(f"can't infer LORO fold={fold} baseline: missing {ams_path}")
            continue
        test_ams = pd.read_csv(ams_path, dtype={"gauge_id": str})
        per_g = compute_baseline_loro_lppd_from_prior(test_ams, rng_seed=20260512 + fold)
        per_g["spec"] = "baseline"
        per_g["mode"] = "loro"
        per_g["fold"] = fold
        out_rows.append(per_g)
    if not out_rows:
        return pd.DataFrame()
    return pd.concat(out_rows, ignore_index=True)


def compute_delta_per_catchment(all_lppd):
    """Δ = spec_lppd - baseline_lppd, joined per (gauge_id, mode, fold)."""
    baseline = all_lppd[all_lppd["spec"] == "baseline"][["gauge_id", "mode", "fold", "lppd"]].rename(
        columns={"lppd": "lppd_baseline"}
    )
    spec_only = all_lppd[all_lppd["spec"] != "baseline"]
    delta = spec_only.merge(baseline, on=["gauge_id", "mode", "fold"], how="inner")
    delta["delta"] = delta["lppd"] - delta["lppd_baseline"]
    return delta


def bootstrap_mean_ci(values, B, rng, alpha=0.05):
    n = len(values)
    means = np.empty(B)
    for b in range(B):
        idx = rng.integers(0, n, size=n)
        means[b] = values[idx].mean()
    lo = float(np.percentile(means, 100 * alpha / 2))
    hi = float(np.percentile(means, 100 * (1 - alpha / 2)))
    return float(values.mean()), lo, hi


def compute_disposition(delta_df):
    """Per-spec disposition with CI on Δ for LOO and LORO."""
    rng = np.random.default_rng(20260512)
    rows = []
    for spec in SPECS_STRUCT:
        sub_loo = delta_df[(delta_df["spec"] == spec) & (delta_df["mode"] == "loo")]
        sub_loro = delta_df[(delta_df["spec"] == spec) & (delta_df["mode"] == "loro")]

        d_loo = sub_loo["delta"].values
        d_loro = sub_loro["delta"].values

        row = {"spec": spec, "n_loo_catchments": int(len(d_loo)), "n_loro_catchments": int(len(d_loro))}
        if len(d_loo) > 0:
            m, lo, hi = bootstrap_mean_ci(d_loo, BOOTSTRAP_B, rng)
            row.update({"loo_delta_mean": m, "loo_delta_lo": lo, "loo_delta_hi": hi})
        if len(d_loro) > 0:
            m, lo, hi = bootstrap_mean_ci(d_loro, BOOTSTRAP_B, rng)
            row.update({"loro_delta_mean": m, "loro_delta_lo": lo, "loro_delta_hi": hi})
        rows.append(row)
    return pd.DataFrame(rows)


def compute_cascade(disposition, delta_df):
    """§7 cascade checks."""
    cascade_rows = []

    # A: permutation null (NULL spec vs PRIMARY): observed PRIMARY > NULL by z >= 2
    primary = disposition[disposition["spec"] == PRIMARY_SPEC].iloc[0] if len(disposition[disposition["spec"] == PRIMARY_SPEC]) else None
    null = disposition[disposition["spec"] == NULL_SPEC].iloc[0] if len(disposition[disposition["spec"] == NULL_SPEC]) else None
    if primary is not None and null is not None and "loro_delta_mean" in primary and "loro_delta_mean" in null:
        d_primary_loro = primary["loro_delta_mean"]
        d_null_loro = null["loro_delta_mean"]
        cascade_rows.append({
            "check": "A_permutation_null_loro",
            "primary_delta": d_primary_loro,
            "null_delta": d_null_loro,
            "pass": d_primary_loro > d_null_loro and d_primary_loro - d_null_loro > 1.0,
            "comment": "PRIMARY LORO Δ should exceed NULL by margin (1 nat)",
        })

    # NULL CI containing 0 — safeguard 2
    if null is not None and "loro_delta_lo" in null and "loro_delta_hi" in null:
        cascade_rows.append({
            "check": "safeguard_2_null_ci_contains_zero",
            "null_lo": null.get("loro_delta_lo", np.nan),
            "null_hi": null.get("loro_delta_hi", np.nan),
            "pass": (null["loro_delta_lo"] <= 0 <= null["loro_delta_hi"]),
            "comment": "NULL spec Δ CI should contain 0 (no regularization artifact)",
        })

    return pd.DataFrame(cascade_rows)


def decision_rule(disposition, cascade):
    """Apply §6 decision rule."""
    primary_sub = disposition[disposition["spec"] == PRIMARY_SPEC]
    if len(primary_sub) == 0:
        return "ERROR_NO_PRIMARY", "PRIMARY spec results missing"
    primary = primary_sub.iloc[0]

    loo_pos = primary.get("loo_delta_lo", np.nan) > 0
    loro_pos = primary.get("loro_delta_lo", np.nan) > 0
    loo_d = primary.get("loo_delta_mean", np.nan)
    loro_d = primary.get("loro_delta_mean", np.nan)

    cascade_pass = bool(cascade["pass"].all()) if len(cascade) else False

    if loo_pos and loro_pos and cascade_pass and loo_d > THRESH_DELTA_NATS and loro_d > THRESH_DELTA_NATS:
        return "CROSS_DOMAIN_VALIDATED_AT_HYDROLOGY_PERSTATION", "PRIMARY passes all gates"
    if abs(loo_d) <= THRESH_DELTA_NATS and abs(loro_d) <= THRESH_DELTA_NATS:
        return "CROSS_DOMAIN_MATCHED_AT_HYDROLOGY_PERSTATION", "Δ within ±2 nats on both holdouts"
    if loo_d < -THRESH_DELTA_NATS or loro_d < -THRESH_DELTA_NATS:
        return "CROSS_DOMAIN_UNDERPERFORMS_AT_HYDROLOGY_PERSTATION", "Δ < -2 nats on at least one holdout"
    return "CROSS_DOMAIN_INCONCLUSIVE_AT_HYDROLOGY_PERSTATION", "Mixed signals"


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        handlers=[
            logging.FileHandler(RESULTS / "eval.log"),
            logging.StreamHandler(sys.stdout),
        ],
    )

    all_lppd = load_all_lppds()
    logging.info(f"loaded {len(all_lppd)} (spec, mode, fold, gauge) LPPDs")

    # Compute baseline LORO LPPD from fixed prior (no fit)
    baseline_loro = aggregate_loro_baseline(all_lppd)
    if len(baseline_loro) > 0:
        all_lppd = pd.concat([all_lppd, baseline_loro], ignore_index=True)
        logging.info(f"added {len(baseline_loro)} baseline-LORO catchments from fixed prior")

    all_lppd.to_csv(RESULTS / "lppd_per_catchment.csv", index=False)

    delta_df = compute_delta_per_catchment(all_lppd)
    delta_df.to_csv(RESULTS / "delta_per_catchment.csv", index=False)
    logging.info(f"computed {len(delta_df)} per-catchment deltas")

    disposition = compute_disposition(delta_df)
    disposition.to_csv(RESULTS / "disposition_table.csv", index=False)
    cascade = compute_cascade(disposition, delta_df)
    cascade.to_csv(RESULTS / "cascade_results.csv", index=False)

    verdict, comment = decision_rule(disposition, cascade)

    md = [
        "# PER_STATION_RESULTS.md",
        "",
        f"**Verdict: `{verdict}`**",
        f"_{comment}_",
        "",
        "## Disposition table",
        "",
        disposition.to_markdown(index=False, floatfmt=".4f") if len(disposition) else "_no data_",
        "",
        "## Cascade checks",
        "",
        cascade.to_markdown(index=False, floatfmt=".4f") if len(cascade) else "_no cascade results_",
        "",
        "## Methodology",
        "",
        "Per `PRE_REGISTRATION_HYDROLOGY_PER_STATION.md`. Baseline LORO LPPD computed from fixed prior",
        "(no Stan refit), since per-region partial pool baseline has fixed hyperprior on held-out regions.",
    ]
    (RESULTS / "PER_STATION_RESULTS.md").write_text("\n".join(md))
    logging.info(f"verdict: {verdict}")
    logging.info(f"PER_STATION_RESULTS.md written")


if __name__ == "__main__":
    main()
