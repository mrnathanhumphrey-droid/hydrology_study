# PRE_REGISTRATION_HYDROLOGY_PER_STATION.md

**Status:** LOCKED 2026-05-11 on "go and fire" trigger. This document is the Mode A follow-up to probe 1's `CROSS_DOMAIN_NULL_AT_HYDROLOGY` disposition — a new pre-registration testing per-station structural prior on μ, NOT litigation of probe 1.

**Scope:** Methodology probe — replace the per-region partial-pool mean of the GEV location parameter μ_i with a direct per-station structural function μ_i = α + β·c_i + ε_i, where c_i is an external scientific quantity. Per-region partial pool on σ_i and ξ_i is retained. Comparison: held-out predictive log-score vs Renard 2011-form baseline (already on disk, `runs/baseline_stan/`).

**Decision favors NULL by default.** Probe 2 showed per-station Pearson |r| up to −0.78 (raw) and −0.55 (within-K10); that is *evidence the signal exists per-station*, NOT evidence the structural form will beat partial pool out-of-sample. All decision rules below are null-favored.

---

## §0. Retro context

- **Probe 1 disposition:** `CROSS_DOMAIN_NULL_AT_HYDROLOGY` at §6 screening. Operationalization: `(within-region range of aridity) → (per-region precision τ_r)`. 0 of 3 candidates passed screening.
- **L1 retro classification:** Mode A (operationalization mismatch). Per-station diagnostic on the same baseline draws revealed:
  - `low_prec_freq → μ_i`: raw r = −0.78, within-K10 partial r = −0.55 (STRONGEST per L1 sweep, Thread 4).
  - `aridity → μ_i`: raw r = −0.718, within-K10 partial r = −0.513.
  - Linear h(·) is adequate; quadratic adds 1–4% (Thread 2).
- **This probe asks a different upstream question:** does a per-station structural prior on μ beat partial pool out-of-sample? Probe 1 stands. This is its own locked decision.

---

## §1. Primary hypothesis

- **H_NULL:** Per-station structural prior μ_i = α + β·c_i + ε_i does NOT improve LORO or station-LOO predictive log-score vs the Renard 2011-form per-region partial-pool baseline (Δ ≤ 0 or CI includes 0).
- **H_ALT:** Per-station structural prior improves Δ_LPPD_LORO > 0 AND Δ_LPPD_LOO_station > 0, both with 95% bootstrap CI strictly above 0, surviving the adversarial cascade.

**Disposition ladder:**

| Disposition | Criteria |
|---|---|
| `CROSS_DOMAIN_VALIDATED_AT_HYDROLOGY_PERSTATION` | Δ_LORO > +2 nats AND Δ_LOO_station > +2 nats AND both CIs exclude 0 AND survives all 4 cascade checks AND all 3 safeguards clean |
| `CROSS_DOMAIN_MATCHED_AT_HYDROLOGY_PERSTATION` | \|Δ\| ≤ 2 nats on both holdouts AND CIs include 0 (parameter reduction without performance loss is a real finding) |
| `CROSS_DOMAIN_UNDERPERFORMS_AT_HYDROLOGY_PERSTATION` | Δ < −2 nats on either holdout OR CI excludes 0 on negative side |
| `CROSS_DOMAIN_INCONCLUSIVE_AT_HYDROLOGY_PERSTATION` | Any cascade check fails |

---

## §2. Data

Same as probe 1. No new fetch.

- **Catchments:** 671 CAMELS-US (HCDN-2009 subset) at `joined/camels_us_full.csv`.
- **AMS:** `camels_us/annual_maxima.csv` (22,346 valid water-years).
- **Pre-fit normalization (UNCHANGED):** index flood `q_ij = AMS_ij / mean(AMS_i)`.
- **Per-catchment covariates:** from `joined/camels_us_full.csv`:
  - PRIMARY: `low_prec_freq` (fraction of days with precip < 1 mm). Strongest L1-sweep covariate.
  - SECONDARY: `aridity` (CAMELS PET/P). Canonical hydroclimatic covariate.
- **Covariate normalization (LOCKED):** z-score per CONUS — `c_i ← (c_i − mean_CONUS(c)) / sd_CONUS(c)`. Locked so β is interpretable as nats per SD.

---

## §3. Model specification (LOCKED)

### Per-station structural-prior model (test)

```stan
q_ij ~ GEV(μ_i, σ_i, ξ_i)             // per-gauge GEV on dimensionless q
μ_i  ~ Normal(α + β · c_i, τ_μ)        // PER-STATION STRUCTURAL on μ
σ_i  ~ Lognormal(log(σ_r), σ_σ_r)      // per-region partial pool retained
ξ_i  ~ Normal(ξ_r, σ_ξ_r)              // per-region partial pool retained

// Region hyperparameters (K=10 same as baseline):
σ_r  ~ Half-Normal(0, 0.5)
ξ_r  ~ Normal(0, 0.3)
1/σ_σ_r² = τ_σ_r ~ Half-Cauchy(0, 1)
1/σ_ξ_r² = τ_ξ_r ~ Half-Cauchy(0, 1)

// Structural hyperparameters (the prior is the test):
α    ~ Normal(1.0, 0.5)               // dimensionless, index-flood centered
β    ~ Normal(0, 0.5)                 // CENTERED AT NULL EFFECT
τ_μ  ~ Half-Normal(0, 0.3)
```

Only μ_i is structurally replaced. σ_i and ξ_i retain Renard 2011-form partial pooling. Rationale:
- Probe 2 per-station r is strongest for μ. ξ has comparable signal but wider posterior uncertainty (Thread 3); μ-only is the cleanest single-channel test.
- Comparison is apples-to-apples for everything below μ.

### Baseline (already on disk, from probe 1)

`runs/baseline_stan/` — Renard 2011-form 4-chain × 2000+2000 fit, K=10, R-hat max 1.0086. Reused without refit. The per-region partial pool on μ_i (μ_i ~ Normal(μ_r, σ_μ_r)) is the comparator.

### Sampling parameters (LOCKED)

4 chains × 2000 warmup × 2000 sample = 8000 post-warmup draws. Adapt_delta = 0.95. Max_treedepth = 12. Convergence threshold R-hat ≤ 1.05 on all monitored parameters. Same Gumbel-shape safe init (ξ=0, μ=1, σ~0.5) per probe 1's lesson. Random seed 20260512 + chain index.

### Compute estimate

Per probe 1 baseline took ~2h10m wall on 4 chains. Per-station model has 671 extra ε_i parameters (vs 671 μ_i — same parameter count actually, just different mean structure). Expect comparable wall time. With LORO refit ×10 regions + station-LOO refit ×10 regions = ~20 hr per spec on this machine.

Two specs (PRIMARY + SECONDARY) → ~40 hr. NULL spec (shuffled c) shares LORO infrastructure → ~20 hr. **Total compute: ~60 hr Stan wall.**

(Cheaper option: only run LORO not LOO. ~30 hr. Decide at fire-it.)

---

## §4. Hold-out schemes (LOCKED)

### LORO (leave-one-region-out)

Use the K=10 region assignments from probe 1's regionalization at `results/regionalization_K10.csv`. For each region r ∈ {1, ..., 10}:
1. Refit BOTH baseline and structural model on all-but-region-r catchments.
2. Compute predictive log p(q_test | params) on each held-out catchment's AMS using posterior predictive integration (4000 draws × per-catchment per-water-year).
3. Sum: `LPPD_LORO_r = Σ_{i ∈ r} Σ_{j} log p(q_ij | params_test)`.
4. Total: `LPPD_LORO = Σ_r LPPD_LORO_r`.

Tests cross-region generalization — the structural prior must transfer to a region whose catchments were not seen during fitting.

### Station-LOO (leave-one-station-out)

For computational tractability, sample 100 random catchments without replacement (seed 20260512) for the LOO test set; the model is refit ONCE excluding all 100 catchments, then per-catchment LPPD is computed on each held-out station.

This is NOT 671-fold LOO refit (would be 671 × 20 hr). It's a single fit + 100 per-catchment LPPDs, tests within-region generalization with the per-station structural prior carrying the load.

### Bootstrap CIs (LOCKED)

B = 1000 catchment-level bootstrap on per-catchment LPPD contributions (per-region for LORO, per-station for LOO). Report 95% CI on Δ = structural − baseline.

---

## §5. Specs (LOCKED)

| Spec | Covariate c | Hypothesis |
|---|---|---|
| **PRIMARY** | `low_prec_freq` (z-scored CONUS) | Strongest L1-sweep covariate; expect Δ > 0 with CI excluding 0 if substrate has per-station prior signal |
| **SECONDARY** | `aridity` (z-scored CONUS) | Canonical hydroclimatic covariate; supports PRIMARY if both produce Δ > 0 |
| **NULL** | shuffled covariate (PRIMARY's `low_prec_freq` values random-permuted across stations, seed 20260512) | Adversarial null — must produce Δ ≤ 0 OR CI including 0; if positive, the apparent PRIMARY signal is a regularization artifact |
| **SANITY (no compute)** | n/a | Identity verification: structural model fit with β fixed = 0, α fixed = grand mean → must recover baseline LPPD to within MC noise (paper-grade smoke test) |

No additional candidates. No spec is dropped based on intermediate results.

---

## §6. Decision rule (LOCKED)

A PRIMARY spec passes only if:

1. **Δ_LPPD_LORO 95% bootstrap CI lower bound > 0** (cross-region positive).
2. **Δ_LPPD_LOO_station 95% bootstrap CI lower bound > 0** (within-region positive).
3. **β posterior 95% credible interval excludes 0** with correct sign (negative for low_prec_freq → μ, since wet regions have higher μ).
4. **NULL spec Δ < PRIMARY Δ with z ≥ 2** (permutation z-score on Δ across the two specs, comparing PRIMARY's distribution of per-catchment LPPD contributions vs NULL's).

SECONDARY supports PRIMARY only if SECONDARY independently passes (1)–(3) (NULL comparison is shared).

If PRIMARY passes (1)–(4) AND SECONDARY supports → `CROSS_DOMAIN_VALIDATED_AT_HYDROLOGY_PERSTATION`.

If PRIMARY passes (1)–(3) but SECONDARY does not → `CROSS_DOMAIN_VALIDATED_AT_HYDROLOGY_PERSTATION_PRIMARY_ONLY` (weaker disposition).

If neither passes → `CROSS_DOMAIN_NULL_AT_HYDROLOGY_PERSTATION`.

---

## §7. Adversarial cascade (LOCKED, all 4 required for VALIDATED)

A. **Permutation null on Δ:** B = 1000 catchment-to-c permutations (already covered by NULL spec; this is the formal cascade check). Required: observed Δ outside 95% percentile of Δ_perm.

B. **Upstream confound:** test whether `log(area_gages2)`, `gauge_lat`, `gauge_lon`, or `elev_mean` (the 4 catchment properties NOT in the candidate set) produce comparable Δ. If any does, the candidate's signal is attributable to upstream covariate.

C. **K-grid stability:** repeat LORO with K = 6 and K = 15 regionalizations from probe 1's `regionalization_K{6,15}.csv`. If disposition flips between K = 6, 10, 15, flag INCONCLUSIVE. (Note: per-station structural model itself does not depend on K; only the baseline-comparator's LORO partition does.)

D. **Per-region heterogeneity in β:** fit a region-specific β_r (one extra region-level coefficient) and test whether Var(β_r) is large relative to global β posterior. If Var(β_r) > β² (signal-to-noise ratio < 1), the global β estimate is masking region-specific structure (Mode C contamination); flag INCONCLUSIVE.

Any failed check → INCONCLUSIVE (null-side).

---

## §8. Adversarial safeguards (LOCKED, all 3 required for positive disposition)

1. **Baseline reproducibility:** refit baseline with seeds 20260512 + {1, 5}. Two-seed Δ on LORO LPPD must be |Δ_seed-pair| < 2 nats.

2. **NULL spec performance:** NULL spec (shuffled c) must produce Δ_LORO with CI containing 0 (NOT positive). If NULL produces positive Δ comparable to PRIMARY, the apparent signal is a regularization artifact (structural prior outperforming partial pool independently of which covariate is used).

3. **Posterior predictive check (PPC):** for held-out catchments, posterior predictive samples of q_ij must reproduce empirical max-quantile (q_{95}, q_{99}) within ±10%. If PPC fails on either spec, the disposition is INCONCLUSIVE regardless of LPPD.

---

## §9. Pre-committed deliverables

| File | Contents |
|---|---|
| `PRE_REGISTRATION_HYDROLOGY_PER_STATION.md` | this document (locked at fire-it) |
| `stan/per_station_gev.stan` | structural-prior model |
| `src/06_per_station_fit.py` | LORO + LOO refit pipeline |
| `src/07_per_station_eval.py` | LPPD + bootstrap + adversarial cascade |
| `results/per_station/` | per-spec fit diagnostics, LPPDs, cascade results |
| `PER_STATION_RESULTS.md` | top-level disposition + summary table |

---

## §10. Lock-in protocol

This pre-registration is **immutable** once committed to disk. Pre-reg violations during compute → `PRE_REG_DEVIATION_LOG.md` per probe 1 convention; the deviation does NOT retroactively change the pre-reg.

**Compute fires only after explicit user "fire it" trigger on this locked pre-registration.**
