# HYDROLOGY_RFA_RESULTS.md

## Disposition (per pre-registered §6)

**CROSS_DOMAIN_NULL_AT_HYDROLOGY**

All 3 pre-registered candidates fail the pre-registered screening criterion (|Pearson r| > 0.50 AND p < 0.05). No validation Stan fits run, no cascade run, no adversarial battery run. Methodology corpus gains a documented substrate-type boundary at the hydrology / regional frequency analysis substrate.

Locked decision rule, executed mechanically, null disposition by default.

---

## Probe summary

- **Date:** 2026-05-11
- **Pre-registration:** [PRE_REGISTRATION_HYDROLOGY.md](PRE_REGISTRATION_HYDROLOGY.md) — locked before any compute
- **Data:** CAMELS-US 671 catchments, AMS 22,346 valid water-years across 671 stations
- **Regionalization:** Ward's hierarchical clustering on 5 z-scored features (lat, lon, log-area, elev_mean, aridity), K=10 primary (locked); seed 20260511. All 10 regions had n ≥ 4 (no singletons dropped at primary K).
- **Baseline model:** Bayesian hierarchical GEV with per-region partial pooling on (μ, log σ, ξ); 4 chains × 2000 warmup × 2000 sample; **converged cleanly (R-hat max 1.0086, ESS bulk min 725)**; 129.6 min wall.

---

## Screening result (the gate)

| Candidate | Best Pearson \|r\| | vs τ\_*\_r parameter | p-value | Pass? |
|---|---|---|---|---|
| PRIMARY aridity range (z-scored) | 0.446 | xi | 0.196 | NO |
| SECONDARY p_seasonality range (z-scored) | 0.139 | xi | 0.702 | NO |
| TERTIARY Köppen main-group count (z-scored) | **0.559** | xi | **0.093** | NO |

Required: |r| > 0.50 AND p < 0.05 on at least one of {τ\_mu\_r, τ\_log\_sigma\_r, τ\_xi\_r}.

**0 / 3 candidates advance.** Probe terminates at the pre-registered §6 gate.

Full pairwise table at [results/screening_summary.csv](results/screening_summary.csv) (9 rows: 3 candidates × 3 τ parameters).

---

## Structural detail (descriptive, not affecting disposition)

### Closest-miss

**TERTIARY Köppen main-group count vs τ\_xi\_r: |r| = 0.559, p = 0.093.**
- Directional sign is consistent with the FkCancer corpus expectation (more Köppen heterogeneity within region → less precision the baseline assigns to within-region pooling of the shape parameter).
- p = 0.093 with n = 10 regions; under standard Pearson, achieving p < 0.05 at n = 10 requires |r| > ~0.63.
- The candidate is **directionally consistent but underpowered at K = 10**.

The PRIMARY aridity range also has the same sign pattern (|r| = 0.45 vs ξ, negative, p = 0.20). Aridity and Köppen-count are correlated by construction (Köppen main groups discriminate B = Arid from C/D/E in part by aridity); these are not independent observations.

### Regional heterogeneity at K=10

| Region | n | H₁ (Hosking-Wallis) | τ_mu_r (mean) | τ_xi_r (mean) |
|---|---|---|---|---|
| 1 | 120 | 17.17 | 42.5 | 15.0 |
| 2 | 33 | 4.86 | 936 | 1.63e6 |
| 3 | 73 | 9.87 | 188 | 1.14e5 |
| 4 | 180 | 16.70 | 385 | **4.54e10** |
| 5 | 30 | 1.75 | 573 | 4.14e6 |
| 6 | 72 | 19.84 | 29.2 | 8.5 |
| 7 | 12 | 1.67 | 70,216 | 7.25e5 |
| 8 | 89 | 13.13 | 6.39e5 | 4.88e5 |
| 9 | 18 | 1.84 | 1.50e7 | 1.51e7 |
| 10 | 44 | 13.90 | 25.3 | 10.2 |

The fitted τ values span 5–10 orders of magnitude across regions. The candidate within-region ranges (z-scored) span ~5× (0.8–5.5 for aridity). With n=10, even at this scale heterogeneity in τ doesn't translate to a screening-passing correlation under the pre-registered |r|>0.50, p<0.05 rule.

### Within-region range × τ scatter (the screening data, descriptive)

```
        τ_mu_r          τ_lsigma_r       τ_xi_r
        ┌──────────     ┌──────────      ┌──────────
        │    *  *       │ *  *           │ *
log τ   │*  *           │  *   *         │  *  *
        │  *            │       *        │    *
        │     *  *      │   *            │*     *
        │ *             │      *  *      │
        │  *            │  *             │   *
        └──────────     └──────────      └──────────
         candidate       candidate         candidate
         (within-region range, z-scored)
```
(scatter intent only — see CSV for actual values)

### What this means for the methodology corpus

The hydrology substrate's L-moments-defined regions:
1. Are produced by Ward clustering on lat/lon/log-area/elev/aridity already — Renard 2011's framework BAKES IN aridity (and the other features) at the regionalization step.
2. After this regionalization, the **within-region range** of aridity (the PRIMARY candidate) is at most weakly informative about the fitted partial-pool precision per region — because Ward's algorithm already partitioned along aridity gradient, the within-region remainder is small.
3. The Köppen tertiary candidate is the closest-miss (|r|=0.56, p=0.09), consistent with Köppen capturing structure orthogonal to the 5 Ward features. At K=20 or K=25 (more regions, more variance in within-region Köppen count), this signal might pass screening — but that's a K-sensitivity question outside the pre-registered scope.

This is the **null-favored design working as intended**: the pre-reg locked a specific bar (|r|>0.50, p<0.05) and the data does not clear it. The closest miss is documented as descriptive structural detail.

---

## Adversarial safeguards: NOT run

Per pre-reg §9, adversarial safeguards (λ=0 sanity, NULL hierarchy, interaction-structure check) run only on validation survivors. With 0 survivors, none are required. The disposition stands without these gates.

---

## Cascade (A-F): NOT run

Per pre-reg §8, cascade runs only on validation survivors. With 0 survivors, no cascade required. Disposition stands without cascade.

---

## What was learned for the methodology corpus

1. **Hydrology/RFA substrate boundary documented.** Single-operator structural-fixed per-region precision derived from candidate covariates (aridity, p_seasonality, Köppen main-group) does NOT correlate strongly enough with the fitted baseline precision at K=10 to clear the screening gate.

2. **The likely mechanism (data-only observation):** Renard 2011's regionalization procedure already incorporates aridity at the clustering step. After clustering, residual within-region variation in aridity has lost most of its informational structure — the per-region precision is driven by other features.

3. **Position relative to the FkCancer corpus:**
   - **Lock 2022 (cancer):** MATCHES — the methodology gave parameter reduction without performance loss. Coarse-resolution structural signal worked.
   - **Sloan (basketball):** VALIDATED — partial pooling of residual classes by structural taxonomy (Center × BLK).
   - **MOFA-FLEX, Paper 2, SP500, HYDROLOGY:** NULL or FALSIFIED — methodology does not transfer to these substrates' specific structural conditions.

4. **The K-sensitivity question is open.** At K > 10 (finer regionalization), Köppen-count variance increases and may clear screening. Pre-reg locked K = 10 primary; this is a stable null, not a K-tuned null. Re-running at K = 20+ would be a *new* pre-registration, not a re-litigation of this one.

---

## Deliverables on disk

- [PRE_REGISTRATION_HYDROLOGY.md](PRE_REGISTRATION_HYDROLOGY.md)
- [results/regionalization_K6.csv](results/regionalization_K6.csv), [K10](results/regionalization_K10.csv), [K15](results/regionalization_K15.csv) — per-catchment region assignment
- [results/regionalization_summary.csv](results/regionalization_summary.csv) — K × region × n × H₁
- [results/q_normalized_K10.csv](results/q_normalized_K10.csv) — index-flood-normalized AMS for Stan
- [results/baseline_stan/](results/baseline_stan/) — 4 chains × ~76 MB each, 8000 post-warmup draws
- [results/baseline_convergence.csv](results/baseline_convergence.csv) — R-hat / ESS per monitored param (all converged)
- [results/baseline_tau_r.csv](results/baseline_tau_r.csv) — per-region posterior summaries
- [results/screening_summary.csv](results/screening_summary.csv) — the 9-row Pearson table
- [stan/baseline_gev_partial_pool.stan](stan/baseline_gev_partial_pool.stan) — Stan model source
- [src/01_regionalize.py](src/01_regionalize.py), [02_baseline_stan.py](src/02_baseline_stan.py), [03_screening.py](src/03_screening.py) — pipeline source

### Sample sizes

| Quantity | n |
|---|---|
| Catchments | 671 |
| Valid AMS water-years | 22,346 |
| Stan total observations | 22,285 (after K=10 region assignment with n≥4) |
| Regions (primary K) | 10 |
| Stan monitored parameters | 120 (per-region × 3 stats + hyperparameters) |
| Stan post-warmup draws | 8,000 (4 chains × 2,000) |

### Compute

| Step | Wall time |
|---|---|
| Regionalization (K=6/10/15 + H₁) | ~3 min |
| Baseline Stan fit (4 chains parallel) | 129.6 min |
| Screening | <1 min |
| **Total** | **~2.2 hours** |

vs. pre-fire estimate of 1–3 days. The null-at-screening short-circuit saved 10–45 hours of validation Stan compute.

---

## Lock-in protocol verification (§11)

The disposition was applied mechanically from the pre-registered rules. No post-hoc adjustment, no re-litigation, no candidate swapping. Closest-miss is descriptive only.

`PRE_REG_DEVIATION_LOG.md` was NOT written because no deviation occurred.
