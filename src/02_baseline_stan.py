"""
Step 2: baseline Stan fit per PRE_REGISTRATION_HYDROLOGY.md §4.

K=10 primary regionalization, index-flood-normalized AMS, 4 chains parallel,
2000 warmup + 2000 sample per chain, adapt_delta=0.95, max_treedepth=12.

Writes:
  results/baseline_stan/      (cmdstan output csvs)
  results/baseline_tau_r.csv  (posterior mean / sd of tau_mu_r, tau_lsigma_r, tau_xi_r per region)
  results/baseline_convergence.csv  (R-hat / ESS per monitored param)
"""
import os
# Prepend RTools40 + CmdStan toolchain paths BEFORE cmdstanpy imports
# (the FkCancer "CmdStan Windows install dance" gotcha)
RTOOLS = "C:/Users/Nate/.cmdstan/RTools40"
os.environ["PATH"] = (
    f"{RTOOLS}/mingw64/bin;{RTOOLS}/usr/bin;" + os.environ.get("PATH", "")
)
import json
import time
import numpy as np
import pandas as pd
from cmdstanpy import CmdStanModel

ROOT = "D:/Climate/data/hydrology_rfa"
STAN_FILE = os.path.join(ROOT, "stan/baseline_gev_partial_pool.stan")
OUT_DIR = os.path.join(ROOT, "results/baseline_stan")
os.makedirs(OUT_DIR, exist_ok=True)

# Load data
q = pd.read_csv(os.path.join(ROOT, "results/q_normalized_K10.csv"),
                 dtype={"gauge_id": str})
print(f"AMS rows: {len(q):,}")
print(f"Gauges: {q['gauge_id'].nunique()}")
print(f"Regions: {q['region_used'].nunique()}")

# Build integer indices
gauge_list = sorted(q["gauge_id"].unique())
gauge_to_idx = {g: i + 1 for i, g in enumerate(gauge_list)}  # 1-indexed for Stan
region_list = sorted(q["region_used"].unique())
region_to_idx = {r: i + 1 for i, r in enumerate(region_list)}

# Per-gauge region (must be consistent — pull from regionalization)
region_of_gauge_df = q.groupby("gauge_id")["region_used"].first()
region_of_gauge = [region_to_idx[region_of_gauge_df[g]] for g in gauge_list]

stan_data = {
    "N": len(q),
    "G": len(gauge_list),
    "R": len(region_list),
    "q": q["q_normalized"].tolist(),
    "gauge_idx": [gauge_to_idx[g] for g in q["gauge_id"]],
    "region_of_gauge": region_of_gauge,
}
print(f"Stan data: N={stan_data['N']}, G={stan_data['G']}, R={stan_data['R']}")

# Save data + index maps for later
with open(os.path.join(ROOT, "results/stan_indices.json"), "w") as f:
    json.dump({
        "gauge_list": gauge_list,
        "region_list": [int(r) for r in region_list],
        "gauge_to_idx": gauge_to_idx,
        "region_to_idx": {int(k): v for k, v in region_to_idx.items()},
    }, f, indent=2)

# Compile + fit
print(f"\n=== compiling Stan model ===")
t0 = time.time()
model = CmdStanModel(stan_file=STAN_FILE)
print(f"  compile time: {time.time() - t0:.1f}s")

print(f"\n=== firing 4 chains in parallel ===")
print(f"  warmup=2000, sample=2000, adapt_delta=0.95, max_treedepth=12")
print(f"  seeds: 20260511 + chain_idx")

# Safe init: every gauge at Gumbel-shape limit, raw=0
# (random init in [-2,2] makes per-gauge xi swing too wide, GEV support fails)
R = len(region_list); G = len(gauge_list)
init_dict = {
    "mu_r_raw": [0.0] * R,
    "log_sigma_r_raw": [0.0] * R,
    "xi_r_raw": [0.0] * R,
    "sigma_mu_r": [0.1] * R,
    "sigma_lsigma_r": [0.1] * R,
    "sigma_xi_r": [0.05] * R,
    "mu_i_z": [0.0] * G,
    "log_sigma_i_z": [0.0] * G,
    "xi_i_z": [0.0] * G,
}
print(f"  init: all gauges at Gumbel-shape limit (xi=0, mu=1, sigma~0.5)")

# Zombie watchdog: spawn background process that kills Stan exe's if no CSV
# growth for STALL_MIN minutes (per user note: zombies can stall a fit).
STALL_MIN = 15
WATCHDOG_LOG = os.path.join(ROOT, "results/stan_watchdog.log")

watchdog_script = f"""
import time, os, subprocess, glob
OUT_DIR = r"{OUT_DIR}"
STALL_MIN = {STALL_MIN}
LAST_SIZES = {{}}
LAST_TS = {{}}
while True:
    time.sleep(60)
    csvs = sorted(glob.glob(os.path.join(OUT_DIR, "*.csv")))
    now = time.time()
    msg = []
    for c in csvs:
        sz = os.path.getsize(c)
        if c not in LAST_SIZES:
            LAST_SIZES[c] = sz; LAST_TS[c] = now
        elif sz > LAST_SIZES[c]:
            LAST_SIZES[c] = sz; LAST_TS[c] = now
        else:
            stalled = (now - LAST_TS[c]) / 60
            msg.append(f"  STALL {{os.path.basename(c)}}: {{stalled:.1f}}min, {{sz}}B")
            if stalled > STALL_MIN:
                # kill zombie
                subprocess.run(["taskkill", "/F", "/IM", "baseline_gev_partial_pool.exe"], capture_output=True)
                with open(r"{WATCHDOG_LOG}", "a") as f:
                    f.write(f"KILLED stalled stan exe at {{time.strftime('%H:%M:%S')}} after {{stalled:.0f}}min no progress\\n")
                return
    with open(r"{WATCHDOG_LOG}", "a") as f:
        f.write(f"watchdog tick {{time.strftime('%H:%M:%S')}}: {{len(csvs)}} CSVs\\n")
        for m in msg: f.write(m + "\\n")
"""
watchdog_path = os.path.join(ROOT, "results/_watchdog.py")
with open(watchdog_path, "w") as f:
    f.write(watchdog_script)
import subprocess as sp
wd_proc = sp.Popen(["python", watchdog_path], stdout=sp.DEVNULL, stderr=sp.DEVNULL)
print(f"  zombie watchdog spawned (PID {wd_proc.pid}, stall_min={STALL_MIN})")

t0 = time.time()
fit = model.sample(
    data=stan_data,
    chains=4,
    iter_warmup=2000,
    iter_sampling=2000,
    seed=[20260511, 20260512, 20260513, 20260514],
    adapt_delta=0.95,
    max_treedepth=12,
    parallel_chains=4,
    refresh=200,
    inits=init_dict,
    output_dir=OUT_DIR,
    show_progress=True,
)
# Kill watchdog now that sampling completed
try: wd_proc.terminate()
except: pass
wall_min = (time.time() - t0) / 60
print(f"\n=== sampling complete: {wall_min:.1f} min wall ===")

# Convergence
print(f"\n=== convergence diagnostics ===")
summary = fit.summary()
monitored = ["mu_r", "log_sigma_r", "xi_r", "sigma_mu_r", "sigma_lsigma_r", "sigma_xi_r",
             "tau_mu_r", "tau_lsigma_r", "tau_xi_r"]
mask = summary.index.to_series().str.startswith(tuple(monitored))
mon = summary[mask].copy()
print(f"  monitored params: {len(mon)}")
print(f"  R-hat max: {mon['R_hat'].max():.4f}  (>1.05: {(mon['R_hat'] > 1.05).sum()})")
print(f"  ESS bulk min: {mon['ESS_bulk'].min():.0f}")
print(f"  ESS tail min: {mon['ESS_tail'].min():.0f}")
mon.to_csv(os.path.join(ROOT, "results/baseline_convergence.csv"))

# Extract posterior mean / sd of tau_*_r per region
draws = fit.draws_pd()
print(f"\n=== posterior summary: per-region tau_*_r ===")
tau_records = []
for r_idx, r in enumerate(region_list, start=1):
    tau_records.append({
        "region": int(r),
        "n_catchments": int((q["region_used"] == r).groupby(q["gauge_id"]).first().sum()),
        "tau_mu_r_mean": float(draws[f"tau_mu_r[{r_idx}]"].mean()),
        "tau_mu_r_sd": float(draws[f"tau_mu_r[{r_idx}]"].std()),
        "tau_lsigma_r_mean": float(draws[f"tau_lsigma_r[{r_idx}]"].mean()),
        "tau_lsigma_r_sd": float(draws[f"tau_lsigma_r[{r_idx}]"].std()),
        "tau_xi_r_mean": float(draws[f"tau_xi_r[{r_idx}]"].mean()),
        "tau_xi_r_sd": float(draws[f"tau_xi_r[{r_idx}]"].std()),
        "mu_r_mean": float(draws[f"mu_r[{r_idx}]"].mean()),
        "log_sigma_r_mean": float(draws[f"log_sigma_r[{r_idx}]"].mean()),
        "xi_r_mean": float(draws[f"xi_r[{r_idx}]"].mean()),
    })
tau_df = pd.DataFrame(tau_records)
tau_df.to_csv(os.path.join(ROOT, "results/baseline_tau_r.csv"), index=False)
print(tau_df[["region", "n_catchments", "tau_mu_r_mean", "tau_lsigma_r_mean", "tau_xi_r_mean"]].round(3))

print(f"\n=== outputs ===")
print(f"  results/baseline_stan/*.csv  ({len(os.listdir(OUT_DIR))} files)")
print(f"  results/baseline_convergence.csv")
print(f"  results/baseline_tau_r.csv")
