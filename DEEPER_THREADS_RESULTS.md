# DEEPER_THREADS_RESULTS.md

Follow-up to STATION_LEVEL_RESULTS.md. Five cheap descriptive threads on the existing baseline Stan draws, all run 2026-05-11. No new Stan compute.

---

## Headline findings (most → least surprising)

1. **The L1 sweep is a goldmine.** Across 50 CAMELS attributes × 3 GEV parameters = 150 pairs, **53 pairs pass both raw |r|>0.30 AND within-region partial |r|>0.15.** The first probe tested 3 candidates × 3 = 9 pairs and missed almost all of it. The substrate is richly structured at the per-station level; the first probe's narrow candidate set was the binding constraint, not the substrate.

2. **`low_prec_freq` is STRONGER than aridity.** Frequency of low-precipitation days → μ has raw r=−0.78 (vs aridity's −0.72), and the within-region partial is −0.55 (vs aridity's −0.51). It's the same physical story (dry climates → larger normalized AMS variance) but a cleaner observable.

3. **Posterior uncertainty on ξ is aridity-correlated at r=+0.563 (p<10^-56).** Drier stations have **much wider** posterior CIs on shape. Methodology implication: a structural prior on ξ would help most exactly where the data informs least.

4. **Aridity → μ and ξ are approximately linear.** Quadratic improves MSE by 1-4%; cubic by 3-5%; log-aridity is *worse* than linear. h(aridity) for a future per-station structural prior can be linear.

5. **p_seasonality is NOT flat — it's non-monotone.** Spearman r=+0.29 vs ξ is 2.7× the Pearson r=+0.11. Decile binning shows U-shape: both extreme seasonality deciles have higher ξ (heavier tails). The first probe's linear-Pearson test missed this.

6. **Granularity absorption curve.** At K=6, Renard's clustering absorbs ~19-26% of the aridity-GEV correlation; at K=15, ~50-60%. Per-station structural priors (no regionalization layer) bypass this entirely.

---

## Thread 1: Why is p_seasonality "flat"?

It's not flat — it's non-monotone, which Pearson r systematically underestimates.

**CONUS range:** [−1.435, +0.922], sd=0.527, IQR=[−0.264, +0.224]. Aridity range for comparison: [0.22, 5.21], sd=0.62.

**Pearson vs Spearman comparison** (n=671):

| Target | Pearson r | Spearman r | Ratio |
|---|---|---|---|
| μ_i | −0.155 | **−0.290** | 1.9× |
| log σ_i | +0.239 | +0.297 | 1.2× |
| ξ_i | +0.110 | **+0.294** | 2.7× |

**Decile binning of p_seasonality → ξ_i** (looking for U-shape):

| Decile | mid p_seasonality | n | ξ mean |
|---|---|---|---|
| 0 | −1.13 | 68 | **0.326** |
| 1 | −0.69 | 67 | 0.108 |
| 2 | −0.27 | 67 | 0.258 |
| 3 | −0.06 | 67 | 0.275 |
| 4 | +0.05 | 67 | 0.209 |
| 5 | +0.10 | 67 | 0.222 |
| 6 | +0.15 | 66 | 0.193 |
| 7 | +0.23 | 68 | 0.259 |
| 8 | +0.47 | 67 | 0.353 |
| 9 | +0.75 | 67 | **0.412** |

Both extreme deciles have markedly higher ξ. Middle deciles are flat. Interpretation: catchments with very-unseasonal OR strongly-seasonal precipitation both have heavier-tailed AMS distributions than catchments with intermediate seasonality. The linear Pearson r averages these effects and produces |r|=0.11; Spearman captures the monotone *direction* (which still exists weakly: +0.294) but a quadratic / threshold structural-prior form would capture the U-shape directly.

**Mean-flow check:** p_seasonality vs `mean_flow_cfs` r=−0.180; vs log(mean_flow) r=−0.036. So p_seasonality doesn't drive the index flood either — its effect is specifically on the *normalized* GEV tail behavior.

**Implication for a future pre-reg:** if p_seasonality is included as a candidate, the structural prior form must accommodate non-monotone (e.g., a quadratic in p_seasonality, or piecewise constant by binned seasonality regime).

---

## Thread 2: Aridity → GEV functional form

**Goodness-of-fit (MSE on 671 stations) comparing functional forms:**

| Target | Linear | Quadratic | Cubic | Log-aridity (linear) |
|---|---|---|---|---|
| μ_i | 0.01246 (slope=−0.187) | 0.01197 (−3.9%) | 0.01188 (−4.6%) | 0.01336 (+7.2% **worse**) |
| ξ_i | 0.02910 (slope=+0.282) | 0.02889 (−0.8%) | 0.02806 (−3.6%) | 0.03329 (+14.4% **worse**) |

Quartile-residual check (after linear fit):

| Target | Q1 resid | Q2 | Q3 | Q4 |
|---|---|---|---|---|
| μ_i | +0.015 | −0.002 | +0.007 | −0.020 |
| ξ_i | +0.007 | +0.010 | **−0.040** | +0.022 |

Small but systematic deviations from linearity — ξ_i in particular shows a dip in Q3 (mid-arid stations). But the magnitude is small (max residual 4% of ξ range).

**Implication:** for a future per-station structural prior `h(aridity_i)`, linear h(·) is approximately correct. Quadratic adds marginal improvement (<5% MSE reduction). The first probe's choice of g(c)=1/(1+α·c) at α=1 was overcomplicated for what is essentially a linear relationship — but the issue was the *layer* (within-region range → τ_r), not the functional form.

---

## Thread 3: Posterior uncertainty correlation with aridity

**Aridity → per-station posterior SD / 90%-CI width:**

| Target GEV param | r (aridity vs posterior SD) | p | r (aridity vs 90%-CI width) |
|---|---|---|---|
| μ | +0.172 | 7.3e-6 | +0.169 |
| log σ | **−0.182** | 2.0e-6 | −0.185 |
| ξ | **+0.563** | **2.8e-57** | +0.561 |

**The big one: ξ uncertainty is strongly positively correlated with aridity.**

Physical interpretation: arid catchments produce few but extreme floods (high tail variance, few effective observations of the upper tail), so the shape parameter posterior is much wider for dry stations. Wet catchments produce many roughly-similar-magnitude floods (more upper-tail information per year), so ξ is well-constrained.

**Methodology implication:** a structural prior on ξ_i conditioned on aridity_i provides the most *informative* shrinkage exactly where data informs *least*. The prior would tighten ξ posterior for arid stations to a degree commensurate with the data uncertainty there. This is the textbook case for a structural prior to matter for held-out predictive performance.

The opposite-sign log σ correlation (drier stations have *tighter* log σ posterior) is mild and likely reflects that scale is easier to estimate from few-but-extreme data than shape.

---

## Thread 4: L1 sweep — 50 CAMELS attributes × 3 GEV params = 150 pairs

The first probe tested 3 candidates × 3 GEV params = 9 pairs. The substrate carries many more attribute-parameter pairs with meaningful per-station + within-region signal.

**Sweep summary (n=150 pairs):**
- 62 pairs with raw |r| > 0.30
- 84 pairs with within-region |r| > 0.15
- **53 pairs pass BOTH thresholds**

**Top 20 by within-region partial r (signal that survives Renard K=10 demeaning):**

| Attribute | Target | Raw r | Within-K10 partial r |
|---|---|---|---|
| **low_prec_freq** | μ | −0.782 | **−0.551** |
| runoff_ratio | μ | +0.680 | +0.538 |
| low_prec_freq | log σ | +0.532 | +0.526 |
| aridity | μ | −0.718 | +0.513 (was already known) |
| **aridity** | ξ | +0.712 | +0.461 (was already known) |
| low_prec_dur | μ | −0.663 | +0.459 |
| frac_forest | μ | +0.579 | +0.457 |
| high_prec_freq | log σ | +0.552 | +0.454 |
| low_prec_freq | ξ | +0.717 | +0.440 |
| runoff_ratio | ξ | −0.616 | +0.435 |
| lai_diff | μ | +0.523 | +0.434 |
| high_prec_freq | μ | −0.628 | +0.427 |
| lai_max | μ | +0.531 | +0.427 |
| stream_elas | μ | −0.510 | −0.422 |
| low_prec_dur | ξ | +0.648 | +0.413 |
| runoff_ratio | log σ | −0.477 | −0.411 |
| high_prec_dur | μ | −0.387 | −0.401 |
| gvf_max | μ | +0.595 | +0.396 |
| high_prec_dur | ξ | +0.368 | +0.371 |
| frac_forest | ξ | −0.501 | −0.367 |

**Three families dominate:**

- **Hydroclimatic regime indicators:** `low_prec_freq`, `low_prec_dur`, `high_prec_freq`, `high_prec_dur`, `aridity`, `p_mean` — the dry-vs-wet axis seen from multiple angles.
- **Hydrology signatures:** `runoff_ratio`, `stream_elas`, `slope_fdc`, `q95` — features of the gauge's flow-duration curve.
- **Vegetation:** `frac_forest`, `lai_max`, `lai_diff`, `gvf_max` — surface vegetation cover, which mediates rainfall→runoff transformation.

**Surprise:** `low_prec_freq` is a *better* predictor of μ than aridity itself (raw r=−0.78 vs −0.72; within-region r=−0.55 vs −0.51). For a future structural prior, `low_prec_freq` may be the more informative single covariate. Aridity (PET/P) is a constructed ratio; `low_prec_freq` is a more direct measure of "dry days per year" — physically closer to the AMS-determining process.

Full 150-pair table at [results/deeper_threads/thread4_l1_camels_sweep.csv](results/deeper_threads/thread4_l1_camels_sweep.csv).

**Implication for the methodology corpus:** the substrate is structurally rich. The first probe's narrow 3-candidate test was *minimum-spec* coverage by pre-reg design (3 locked candidates is a reasonable pre-reg discipline). But the L1 sweep shows the substrate has far more candidate operationalizations than the first probe's 3, and many cluster in coherent families. A future pre-reg could lock 4-6 covariates spanning the three families above, all with per-station rather than per-region operationalization.

---

## Thread 5: Granularity-absorption curve

How much of the per-station aridity → GEV signal does Renard's K-region clustering absorb, as a function of K?

| K | Target | Raw r | Within-K partial r | Absorption % |
|---|---|---|---|---|
| 6 | μ | −0.718 | −0.582 | 19% |
| 6 | ξ | +0.712 | +0.524 | 26% |
| **10** | μ | −0.718 | **−0.513** | **29%** |
| **10** | ξ | +0.712 | **+0.461** | **35%** |
| 15 | μ | −0.718 | −0.355 | 51% |
| 15 | ξ | +0.712 | +0.282 | 60% |

(log σ column omitted because raw r is tiny and absorption % is unstable.)

**The absorption curve is monotone and substantial.** Doubling K from ~6 to ~15 roughly doubles the absorption fraction. Extrapolating, at K≈25-30 the within-region aridity-GEV correlation would approach zero — Renard's clustering would functionally eat the signal entirely.

**For the methodology corpus:** this maps the absorption mechanism explicitly. The per-station structural prior approach (no regionalization layer) is the natural fix because it sidesteps the absorption entirely. A hybrid (coarse K + per-station structural prior) could combine pooling for stability with structural-prior signal preservation.

---

## What this changes about the methodology corpus

The first probe's CROSS_DOMAIN_NULL_AT_HYDROLOGY remains a clean disposition on its specific operationalization (within-region range → per-region τ). But the cumulative diagnostic across this and the station-level probe shows:

1. The substrate is **structurally very rich** — 53+ attribute-parameter pairs carry signal that survives within-region demeaning.
2. The standard pipeline (Renard 2011) absorbs 20-60% of the available signal depending on K.
3. The structural-prior methodology has **abundant** operationalization options. The first probe sampled only the corner where the operationalization is mismatched.
4. **The next probe's pre-reg has a natural shape:** per-station structural prior on (μ_i, ξ_i) using the strongest survivors (`low_prec_freq`, `aridity`, `runoff_ratio`, `frac_forest`), held-out predictive log-score vs Renard partial-pool baseline. Linear functional form for h(·) is adequate per Thread 2.

---

## Outputs on disk

- [results/deeper_threads/thread1_pseasonality_decile.csv](results/deeper_threads/thread1_pseasonality_decile.csv)
- [results/deeper_threads/thread4_l1_camels_sweep.csv](results/deeper_threads/thread4_l1_camels_sweep.csv) — the 150-pair sweep table
- [results/deeper_threads/thread5_absorption_curve.csv](results/deeper_threads/thread5_absorption_curve.csv)
- [src/05_deeper_threads.py](src/05_deeper_threads.py) — reusable script

---

## Status

Threads 1-5 complete. **Thread 6** (cross-corpus L1 retro applied to MOFA-FLEX / FkCancer Paper 2 / SP500 NULLs) is a separate medium-effort move that touches three project repos and needs a quick check-in before I dive in.
