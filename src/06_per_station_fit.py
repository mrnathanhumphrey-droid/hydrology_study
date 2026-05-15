"""One-shot Stan fit for per-station hydrology probe.

Per PRE_REGISTRATION_HYDROLOGY_PER_STATION.md.

Usage:
    python 06_per_station_fit.py --spec {baseline,low_prec_freq,aridity,shuffled} \\
                                  --mode {loo,loro} \\
                                  [--fold N]  # required for loro, ignored for loo

Output: results/per_station/{spec}/{mode}/fold_{N}/  (or .../loo/)
    posterior.parquet     — posterior draws of key params + log_lik_test per held-out AMS row
    summary.csv            — convergence diagnostics
    holdout_meta.csv       — held-out gauges + region + covariate values
    DONE                   — empty marker file (idempotency)
"""

import os
RTOOLS = "C:/Users/Nate/.cmdstan/RTools40"
os.environ["PATH"] = f"{RTOOLS}/mingw64/bin;{RTOOLS}/usr/bin;" + os.environ.get("PATH", "")

import argparse
import json
import subprocess as sp
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from cmdstanpy import CmdStanModel

ROOT = Path("D:/Climate/data/hydrology_rfa")
RESULTS = ROOT / "results"
STAN_DIR = ROOT / "stan"

# Pre-reg locks
SAMPLING_SEEDS_BASE = 20260512
LOO_HOLDOUT_SEED = 20260512
LOO_N_HOLDOUT = 100
SHUFFLE_SEED = 20260512
ITER_WARMUP = 2000
ITER_SAMPLING = 2000
ADAPT_DELTA = 0.95
MAX_TREEDEPTH = 12
N_CHAINS = 4

STAN_BASELINE = STAN_DIR / "baseline_with_test_gev.stan"
STAN_STRUCTURAL = STAN_DIR / "per_station_structural_gev.stan"


def load_data():
    """Load joined CSV + AMS + regionalization. Returns gauge_df + ams_df merged on gauge_id."""
    joined = pd.read_csv(ROOT / "joined/camels_us_full.csv", dtype={"gauge_id": str})
    region = pd.read_csv(RESULTS / "regionalization_K10.csv", dtype={"gauge_id": str})
    ams = pd.read_csv(RESULTS / "q_normalized_K10.csv", dtype={"gauge_id": str})

    # gauge-level df with all needed covariates + region
    gauge_df = joined[["gauge_id", "gauge_lat", "gauge_lon", "area_gages2",
                        "elev_mean", "aridity", "p_seasonality", "low_prec_freq"]].copy()
    gauge_df = gauge_df.merge(region[["gauge_id", "region_used"]], on="gauge_id", how="inner")

    # Drop gauges that don't appear in q (dropped singletons etc.)
    valid_gauges = set(ams["gauge_id"].unique())
    gauge_df = gauge_df[gauge_df["gauge_id"].isin(valid_gauges)].reset_index(drop=True)

    return gauge_df, ams


def z_score_conus(values):
    """Z-score over CONUS (the whole dataset). Returns (z_values, mean, sd)."""
    m, s = float(np.nanmean(values)), float(np.nanstd(values, ddof=1))
    return (values - m) / s, m, s


def build_covariate(spec, gauge_df):
    """Returns dict {gauge_id: c_value} z-scored CONUS-wide."""
    if spec == "baseline":
        return None  # baseline has no covariate
    elif spec == "low_prec_freq":
        col = "low_prec_freq"
    elif spec == "aridity":
        col = "aridity"
    elif spec == "shuffled":
        col = "low_prec_freq"  # use low_prec_freq values, but shuffled
    else:
        raise ValueError(f"unknown spec: {spec}")

    raw = gauge_df[col].values.astype(float)
    if np.isnan(raw).any():
        n_nan = int(np.isnan(raw).sum())
        raise ValueError(f"{n_nan} NaN values in {col}")
    z, m, s = z_score_conus(raw)

    if spec == "shuffled":
        rng = np.random.default_rng(SHUFFLE_SEED)
        z = rng.permutation(z)

    return {gid: float(zv) for gid, zv in zip(gauge_df["gauge_id"].values, z)}, (m, s)


def pick_loo_holdout(gauge_df):
    """Return sorted list of 100 gauge_ids held out for LOO."""
    rng = np.random.default_rng(LOO_HOLDOUT_SEED)
    all_gauges = sorted(gauge_df["gauge_id"].unique())
    chosen = rng.choice(all_gauges, size=LOO_N_HOLDOUT, replace=False)
    return sorted(chosen.tolist())


def loro_holdout(gauge_df, fold):
    """Return list of gauge_ids in region == fold."""
    return sorted(gauge_df[gauge_df["region_used"] == fold]["gauge_id"].tolist())


def build_stan_data(gauge_df, ams, holdout_gids, covariate_map, mode):
    """Build train/test partition + Stan-ready data dict.

    holdout_gids: list of gauge_ids to hold out (test set)
    covariate_map: dict {gauge_id: c_value} or None for baseline
    mode: "loo" or "loro" — affects region_of_test_gauge encoding for LORO held-out region
    """
    train_mask_gauge = ~gauge_df["gauge_id"].isin(holdout_gids)
    train_gauges = gauge_df[train_mask_gauge].reset_index(drop=True)
    test_gauges = gauge_df[~train_mask_gauge].reset_index(drop=True)

    # Trained-region set (for LORO, held-out region is excluded)
    if mode == "loro":
        loro_region = test_gauges["region_used"].iloc[0]  # all held-out gauges in same region
        trained_regions = sorted(train_gauges["region_used"].unique())
        assert loro_region not in trained_regions, f"LORO leak: held-out region {loro_region} in train"
    else:
        trained_regions = sorted(gauge_df["region_used"].unique())

    region_to_idx = {r: i + 1 for i, r in enumerate(trained_regions)}
    R = len(trained_regions)

    # Train gauges -> 1..G_train
    train_gauges["gauge_idx_1based"] = train_gauges.index + 1
    G_train = len(train_gauges)
    train_gauge_to_idx = dict(zip(train_gauges["gauge_id"], train_gauges["gauge_idx_1based"]))
    train_region_of_gauge = [region_to_idx[r] for r in train_gauges["region_used"]]

    # Train AMS
    train_ams = ams[ams["gauge_id"].isin(train_gauges["gauge_id"])].copy()
    train_ams["gauge_idx_1based"] = train_ams["gauge_id"].map(train_gauge_to_idx)
    N_train = len(train_ams)

    # Test gauges -> 1..G_test
    test_gauges["gauge_idx_1based"] = test_gauges.index + 1
    G_test = len(test_gauges)
    test_gauge_to_idx = dict(zip(test_gauges["gauge_id"], test_gauges["gauge_idx_1based"]))
    # region encoding: 0 = held-out region (LORO), else 1..R
    test_region_of_gauge = []
    for r in test_gauges["region_used"]:
        if r in region_to_idx:
            test_region_of_gauge.append(region_to_idx[r])
        else:
            test_region_of_gauge.append(0)  # LORO held-out region

    # Test AMS
    test_ams = ams[ams["gauge_id"].isin(test_gauges["gauge_id"])].copy()
    test_ams["gauge_idx_1based"] = test_ams["gauge_id"].map(test_gauge_to_idx)
    N_test = len(test_ams)

    stan_data = {
        "N_train": N_train,
        "G_train": G_train,
        "R": R,
        "q_train": train_ams["q_normalized"].tolist(),
        "gauge_train_idx": train_ams["gauge_idx_1based"].astype(int).tolist(),
        "region_of_train_gauge": train_region_of_gauge,

        "N_test": N_test,
        "G_test": G_test,
        "q_test": test_ams["q_normalized"].tolist(),
        "gauge_test_idx": test_ams["gauge_idx_1based"].astype(int).tolist(),
        "region_of_test_gauge": test_region_of_gauge,
    }

    if covariate_map is not None:
        stan_data["c_train"] = [covariate_map[g] for g in train_gauges["gauge_id"]]
        stan_data["c_test"] = [covariate_map[g] for g in test_gauges["gauge_id"]]

    return stan_data, train_gauges, test_gauges, train_ams, test_ams, trained_regions


def write_holdout_meta(out_dir, train_gauges, test_gauges, train_ams, test_ams, covariate_map):
    """Save metadata about which gauges/regions are in train/test."""
    test_meta = test_gauges[["gauge_id", "region_used"]].copy()
    if covariate_map is not None:
        test_meta["c_value"] = test_meta["gauge_id"].map(covariate_map)
    test_meta["n_ams"] = test_meta["gauge_id"].map(test_ams["gauge_id"].value_counts())
    test_meta.to_csv(out_dir / "holdout_meta.csv", index=False)


def make_init(R, G_train, has_covariate):
    """Safe init: Gumbel-shape limit per probe 1 lesson."""
    init = {
        "log_sigma_r_raw": [0.0] * R,
        "xi_r_raw": [0.0] * R,
        "sigma_lsigma_r": [0.1] * R,
        "sigma_xi_r": [0.05] * R,
        "mu_i_z": [0.0] * G_train,
        "log_sigma_i_z": [0.0] * G_train,
        "xi_i_z": [0.0] * G_train,
    }
    if has_covariate:
        init["alpha_mu"] = 1.0
        init["beta_mu"] = 0.0
        init["tau_mu"] = 0.1
    else:
        init["mu_r_raw"] = [0.0] * R
        init["sigma_mu_r"] = [0.1] * R
    return init


def spawn_watchdog(out_dir, stem):
    """Zombie watchdog — kills Stan exe if no CSV growth for 15 min."""
    WATCHDOG_LOG = out_dir / "stan_watchdog.log"
    STALL_MIN = 15
    script = f"""
import time, os, subprocess, glob
OUT_DIR = r"{out_dir}"
STALL_MIN = {STALL_MIN}
EXE_STEM = r"{stem}"
LAST_SIZES = {{}}
LAST_TS = {{}}
while True:
    time.sleep(60)
    csvs = sorted(glob.glob(os.path.join(OUT_DIR, "*.csv")))
    now = time.time()
    for c in csvs:
        sz = os.path.getsize(c)
        if c not in LAST_SIZES:
            LAST_SIZES[c] = sz; LAST_TS[c] = now
        elif sz > LAST_SIZES[c]:
            LAST_SIZES[c] = sz; LAST_TS[c] = now
        else:
            stalled = (now - LAST_TS[c]) / 60
            if stalled > STALL_MIN:
                subprocess.run(["taskkill", "/F", "/IM", f"{{EXE_STEM}}.exe"], capture_output=True)
                with open(r"{WATCHDOG_LOG}", "a") as f:
                    f.write(f"KILLED stalled stan exe at {{time.strftime('%H:%M:%S')}} after {{stalled:.0f}}min no progress\\n")
                return
    with open(r"{WATCHDOG_LOG}", "a") as f:
        f.write(f"watchdog tick {{time.strftime('%H:%M:%S')}}: {{len(csvs)}} CSVs\\n")
"""
    p = out_dir / "_watchdog.py"
    p.write_text(script)
    proc = sp.Popen(["python", str(p)], stdout=sp.DEVNULL, stderr=sp.DEVNULL)
    return proc


def extract_posterior(fit, out_dir, has_covariate, N_test, R):
    """Extract relevant draws + log_lik_test."""
    draws = fit.draws_pd()
    cols = ["log_lik_test." + str(i + 1) for i in range(N_test)]
    # Get them all + the params
    keep = list(cols)
    if has_covariate:
        keep += ["alpha_mu", "beta_mu", "tau_mu"]
    else:
        keep += [f"mu_r.{r+1}" for r in range(R)] + [f"sigma_mu_r.{r+1}" for r in range(R)]
    keep += [f"log_sigma_r.{r+1}" for r in range(R)] + [f"sigma_lsigma_r.{r+1}" for r in range(R)]
    keep += [f"xi_r.{r+1}" for r in range(R)] + [f"sigma_xi_r.{r+1}" for r in range(R)]
    # Only keep those that exist
    keep = [c for c in keep if c in draws.columns]
    draws[keep].to_parquet(out_dir / "posterior.parquet")
    return draws


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--spec", required=True, choices=["baseline", "low_prec_freq", "aridity", "shuffled"])
    p.add_argument("--mode", required=True, choices=["loo", "loro"])
    p.add_argument("--fold", type=int, default=-1, help="LORO region index 1..10")
    args = p.parse_args()

    # Out dir
    if args.mode == "loo":
        out_dir = RESULTS / "per_station" / args.spec / "loo"
    else:
        assert args.fold > 0, "LORO requires --fold"
        out_dir = RESULTS / "per_station" / args.spec / "loro" / f"fold_{args.fold:02d}"
    out_dir.mkdir(parents=True, exist_ok=True)

    if (out_dir / "DONE").exists():
        print(f"[SKIP] already DONE: {out_dir}")
        return

    log_path = out_dir / "fit.log"
    log_f = open(log_path, "a", buffering=1)
    def L(*a):
        msg = " ".join(str(x) for x in a)
        print(msg)
        log_f.write(msg + "\n")
    L(f"=== FIT {args.spec} {args.mode} fold={args.fold} START {time.strftime('%Y-%m-%d %H:%M:%S')} ===")

    # Load + prep
    gauge_df, ams = load_data()
    L(f"loaded: {len(gauge_df)} gauges, {len(ams)} AMS")

    covariate_map = None
    cov_meta = None
    if args.spec != "baseline":
        covariate_map, cov_meta = build_covariate(args.spec, gauge_df)
        L(f"covariate '{args.spec}': mean={cov_meta[0]:.4f}, sd={cov_meta[1]:.4f}, "
          f"z-range=[{min(covariate_map.values()):.2f}, {max(covariate_map.values()):.2f}]")

    if args.mode == "loo":
        holdout_gids = pick_loo_holdout(gauge_df)
        L(f"LOO: {len(holdout_gids)} gauges held out (seed {LOO_HOLDOUT_SEED})")
    else:
        holdout_gids = loro_holdout(gauge_df, args.fold)
        L(f"LORO fold={args.fold}: {len(holdout_gids)} gauges in region {args.fold} held out")

    stan_data, train_g, test_g, train_a, test_a, trained_regions = build_stan_data(
        gauge_df, ams, holdout_gids, covariate_map, args.mode,
    )
    L(f"train: G={stan_data['G_train']}, N={stan_data['N_train']}, R={stan_data['R']} (regions {trained_regions})")
    L(f"test:  G={stan_data['G_test']}, N={stan_data['N_test']}")

    # Save data + holdout meta
    with open(out_dir / "stan_data.json", "w") as f:
        json.dump({k: (v if isinstance(v, (int, float, list)) else int(v)) for k, v in stan_data.items()}, f)
    write_holdout_meta(out_dir, train_g, test_g, train_a, test_a, covariate_map)

    # Compile model
    has_covariate = args.spec != "baseline"
    stan_file = STAN_STRUCTURAL if has_covariate else STAN_BASELINE
    stem = stan_file.stem
    L(f"compiling {stan_file.name}...")
    t0 = time.time()
    model = CmdStanModel(stan_file=stan_file)
    L(f"  compile: {time.time()-t0:.1f}s")

    # Init
    init = make_init(stan_data["R"], stan_data["G_train"], has_covariate)

    # Watchdog
    wd_proc = spawn_watchdog(out_dir, stem)
    L(f"watchdog spawned (PID {wd_proc.pid})")

    # Sample
    L(f"sampling: {N_CHAINS} chains x {ITER_WARMUP}+{ITER_SAMPLING}, adapt_delta={ADAPT_DELTA}")
    t0 = time.time()
    try:
        seeds = [SAMPLING_SEEDS_BASE + args.fold * 100 + i for i in range(N_CHAINS)]
        fit = model.sample(
            data=stan_data,
            chains=N_CHAINS,
            iter_warmup=ITER_WARMUP,
            iter_sampling=ITER_SAMPLING,
            seed=seeds,
            adapt_delta=ADAPT_DELTA,
            max_treedepth=MAX_TREEDEPTH,
            parallel_chains=N_CHAINS,
            refresh=500,
            inits=init,
            output_dir=str(out_dir),
            show_progress=False,
        )
    finally:
        try: wd_proc.terminate()
        except: pass
    wall_min = (time.time() - t0) / 60
    L(f"sampling complete: {wall_min:.1f} min wall")

    # Diagnostics
    summary = fit.summary()
    monitored_prefixes = ["alpha_mu", "beta_mu", "tau_mu", "mu_r", "log_sigma_r", "xi_r",
                          "sigma_mu_r", "sigma_lsigma_r", "sigma_xi_r"]
    mask = summary.index.to_series().str.startswith(tuple(monitored_prefixes))
    mon = summary[mask].copy()
    rhat_max = float(mon["R_hat"].max())
    ess_min = float(mon["ESS_bulk"].min())
    L(f"R-hat max: {rhat_max:.4f}; ESS_bulk min: {ess_min:.0f}")
    mon.to_csv(out_dir / "convergence.csv")

    # Save posterior + log_lik_test
    extract_posterior(fit, out_dir, has_covariate, stan_data["N_test"], stan_data["R"])

    # Holdout AMS metadata for LPPD aggregation (per-AMS row to per-gauge mapping)
    test_a[["gauge_id", "water_year", "q_normalized", "region_used", "gauge_idx_1based"]].to_csv(
        out_dir / "test_ams.csv", index=False
    )

    (out_dir / "DONE").write_text(json.dumps({
        "wall_min": wall_min,
        "rhat_max": rhat_max,
        "ess_min": ess_min,
        "N_train": stan_data["N_train"], "G_train": stan_data["G_train"],
        "N_test": stan_data["N_test"], "G_test": stan_data["G_test"],
        "R": stan_data["R"], "trained_regions": [int(r) for r in trained_regions],
    }, indent=2))
    L(f"=== FIT DONE ({wall_min:.1f} min) ===")
    log_f.close()


if __name__ == "__main__":
    main()
