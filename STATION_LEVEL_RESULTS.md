# STATION_LEVEL_RESULTS.md

## Disposition (per pre-registered §4)

**HYDROLOGY_PARTIAL_ABSORPTION**

But the qualitative result is **considerably stronger than the label suggests**: the hydrology substrate carries large station-level structural-prior signal that the first probe's specific test missed. Two of three candidates show signal that PARTIALLY SURVIVES within-region demeaning — the regionalization absorbs some, not all.

This finding **does not litigate** the first probe's CROSS_DOMAIN_NULL_AT_HYDROLOGY disposition. The two probes asked different questions:

- **First probe (HYDROLOGY_RFA_RESULTS.md):** Does within-region RANGE of aridity (one value per region, n=10) predict the FITTED partial-pool precision τ_r (one per region, n=10)? **No.**
- **This probe (station-level):** Does per-station aridity (n=671) predict per-station fitted GEV parameter μ_i, log σ_i, ξ_i? **Yes, strongly.**

Both are true. The first probe correctly answered its narrow methodological question (the within-region-range operationalization didn't clear the screening bar). This probe answers a different question: the underlying substrate IS carrying structure.

---

## Probe summary

- **Date:** 2026-05-11 (immediately after first probe's NULL)
- **Pre-registration:** [PRE_REGISTRATION_HYDROLOGY_STATION_LEVEL.md](PRE_REGISTRATION_HYDROLOGY_STATION_LEVEL.md) — locked before correlation analysis
- **Data:** per-station fitted GEV parameter posterior means (μ_i, log σ_i, ξ_i) extracted from the already-converged baseline Stan fit (8000 post-warmup draws). No new Stan compute.
- **Compute:** ~30 seconds wall.

---

## Station-level effect-size results

### Continuous candidates (Pearson r)

| Candidate | Target GEV | Raw r | Raw p | Within-region partial r | Within p |
|---|---|---|---|---|---|
| PRIMARY aridity | μ | **−0.718** | 2.4e-107 | **−0.513** | 2.3e-46 |
| PRIMARY aridity | log σ | +0.127 | 1.0e-3 | +0.221 | 6.8e-9 |
| PRIMARY aridity | ξ | **+0.712** | 6.1e-105 | **+0.461** | 1.5e-36 |
| SECONDARY p_seasonality | μ | −0.155 | 5.5e-5 | −0.197 | 2.5e-7 |
| SECONDARY p_seasonality | log σ | +0.239 | 3.5e-10 | +0.128 | 8.8e-4 |
| SECONDARY p_seasonality | ξ | +0.110 | 4.4e-3 | +0.107 | 5.7e-3 |

Thresholds: raw |r| > 0.30 = "signal present"; within-region |r| > 0.15 = "survives demeaning".

### Categorical candidate (one-way ANOVA η²)

| Candidate | Target GEV | Raw η² | Within-region η² (after region) |
|---|---|---|---|
| TERTIARY Köppen main | μ | **0.309** | 0.052 |
| TERTIARY Köppen main | log σ | 0.112 | 0.040 |
| TERTIARY Köppen main | ξ | **0.351** | 0.069 |

Thresholds: raw η² > 0.10 = "signal present"; within-region η² > 0.05 = "survives".

### Fragility (posterior 5th / 95th vs mean)

All 9 correlations stable under posterior fragility check (max |Δr| ≤ 0.10). No INCONCLUSIVE flags.

---

## Per-candidate dispositions

| Candidate | Best raw signal | Best within-region signal | Sub-disposition |
|---|---|---|---|
| PRIMARY aridity | \|r\|=0.718 (μ) | \|r\|=0.513 (μ) | **SIGNAL_PRESENT_AND_PARTIALLY_SURVIVES** |
| SECONDARY p_seasonality | \|r\|=0.239 (log σ) | \|r\|=0.221 (log σ) | NO_STATION_LEVEL_SIGNAL |
| TERTIARY Köppen main | η²=0.351 (ξ) | η²=0.069 (ξ) | **SIGNAL_PRESENT_AND_PARTIALLY_SURVIVES** |

---

## Structural detail (the substantive finding)

### Aridity is a dominant station-level driver of GEV (μ, ξ)

- **Aridity → μ:** r=−0.718 raw, −0.513 within-region. Per-station log-mean-AMS is strongly anti-correlated with aridity (drier basins → smaller index-flood-normalized μ). After demeaning within-region, half the variance still remains — i.e., even within a Ward-clustered region, intra-region aridity differences predict μ.
- **Aridity → ξ:** r=+0.712 raw, +0.461 within-region. Per-station GEV shape parameter is strongly positively correlated with aridity (drier basins → heavier upper tail). After within-region demeaning, ~65% of the raw correlation magnitude survives.

These are very large effect sizes by social-science standards (Cohen's "large" = 0.5+); the within-region partials remain in the "large effect" range too.

### Why the first probe's screening test missed this

The first probe operationalized the structural-prior hypothesis as: "within-region RANGE of aridity should correlate with the per-region partial-pool PRECISION τ_r." With K=10 regions clustered by Ward on aridity (among other features), within-region aridity range is small by construction. With n=10 the resulting Pearson r needed to clear |r|>0.50 ∧ p<0.05 was a high bar.

What's actually happening: aridity is a per-station effect, not a per-region effect. Each station's μ_i and ξ_i are driven by that station's aridity. Renard 2011's regionalization absorbs the BETWEEN-REGION aridity variance into the per-region pool means (μ_r, ξ_r), but the WITHIN-REGION aridity variance is still informative for the per-station deviations. The first probe's screening tested the wrong layer.

### What this means for the methodology corpus

The corpus methodology — "replace fitted hierarchical layers with structural priors derived from external scientific structure" — has signal in the hydrology substrate. The specific operationalization the first probe tested (replace fitted per-region precision τ_r with f(within-region range)) is not the right fit. A different operationalization in a future pre-registration could plausibly validate.

Candidate operationalizations a future pre-registration could test:
1. **Direct structural prior on per-station GEV mean:** μ_i = h(aridity_i) + ε_i with externally-fixed h(·), replacing the partial-pool-from-region structure entirely.
2. **Structural prior on per-station ξ given aridity:** ξ_i ~ N(g(aridity_i), σ_ξ_global), externally-fixed g(·).
3. **Hybrid: regional partial-pooling on μ AND a structural-prior layer on ξ given aridity.** Tests whether ξ specifically benefits from the structural prior while μ benefits from regional pooling.

None of these are run here. This probe only answered the upstream "is the signal there at all?" question.

### What this means for Renard 2011

Renard's regionalization absorbs some — but not all — of the aridity → GEV signal. Within-region demeaning kills ~30% of the raw aridity-vs-μ correlation. The K=10 clustering captures the between-region structure but leaves substantial within-region structure on the table that a structural prior could productively pool.

---

## Cross-substrate disposition (aggregate)

**HYDROLOGY_PARTIAL_ABSORPTION** per pre-reg §4 because:
- 0 candidates are SIGNAL_EATEN_BY_REGIONALIZATION (raw signal + no within-region signal)
- 2 of 3 candidates show SIGNAL_PRESENT_AND_PARTIALLY_SURVIVES (signal in both layers)
- 1 of 3 is NO_STATION_LEVEL_SIGNAL (p_seasonality is genuinely flat)

Both interpretations are wrong in opposite ways: it's NOT "regionalization eats everything" and it's NOT "substrate has no signal." It's "substrate has plenty of signal; regionalization absorbs some between-region variance; structural-prior methodology has room to work on the within-region remainder."

---

## Outputs on disk

- `results/station_level_summary.csv` — the 9-row effect-size table
- `PRE_REGISTRATION_HYDROLOGY_STATION_LEVEL.md` — locked rules
- `STATION_LEVEL_RESULTS.md` — this report

---

## Status of the corpus

After both hydrology probes:

| Substrate | Disposition | Notes |
|---|---|---|
| Lock 2022 (cancer single-op) | MATCHES | parameter reduction without performance loss |
| Sloan (basketball) | VALIDATED | 11/11 cells across 4 leagues × 2 methods |
| MOFA-FLEX (factor-analysis VI) | FALSIFIED | free-parameter baseline boundary |
| FkCancer Paper 2 (operator composition) | FALSIFIED | multi-hierarchy composition boundary |
| SP500 (options) | FALSIFIED | non-additive interaction boundary |
| **Hydrology probe 1 (region-level τ)** | CROSS_DOMAIN_NULL_AT_HYDROLOGY | within-region range × per-region τ |
| **Hydrology probe 2 (station-level)** | **HYDROLOGY_PARTIAL_ABSORPTION** | strong station-level aridity → GEV signal (\|r\|=0.72 raw, 0.51 within-region) |

Lock-in protocol verified: applied mechanical decision rule from pre-reg §4. No re-litigation of probe 1 — it stands as a clean null on its specific operationalization. This probe sits alongside as descriptive evidence that the substrate has more to give under a different methodological framing.
