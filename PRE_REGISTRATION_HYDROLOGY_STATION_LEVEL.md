# PRE_REGISTRATION_HYDROLOGY_STATION_LEVEL.md

**Locked timestamp:** 2026-05-11 (after first probe's NULL disposition; this is a NEW pre-registration, not litigation of the previous one)
**Question this probe answers:** Does the hydrology / RFA substrate carry **station-level** structural-prior signal that Renard's K=10 regionalization absorbs before partial pooling? Or does the substrate genuinely lack the signal?

This is a different hypothesis than the §6 screening of the first probe. The first probe asked "does the within-region range of a candidate predict the per-region partial-pool precision?" That asked whether the BASELINE's PARTIAL POOLING fixes the right thing. This probe asks an upstream question: does the candidate covariate predict the per-STATION GEV parameter at all, before regionalization gets a chance to absorb anything?

Two clean outcomes inform the methodology corpus differently:
- **Signal present at station level** → substrate has structure; Renard's pipeline absorbs it before partial pooling fires. Methodology corpus stays alive; substrate-pipeline interaction is the limit.
- **No signal at station level** → substrate genuinely lacks structural-prior-friendly variance. Cleaner methodology-corpus boundary.

---

## §1. Data

- **Per-station GEV parameters:** posterior means of `mu_i`, `log_sigma_i`, `xi_i` from the **already-converged baseline Stan fit** (4 chains × 2000+2000, R-hat max 1.0086, n=671 stations). No new Stan compute.
- **Per-station candidate covariates:** as in first probe but at station level (not aggregated to region):
  - PRIMARY: `aridity` (CAMELS PET/P, per station)
  - SECONDARY: `p_seasonality` (per station)
  - TERTIARY: `koppen_main_label` (Beck 2018 main group, per station)
- **Region membership:** K=10 primary regionalization from first probe (used for within-region partialing, NOT for re-fitting).

---

## §2. Statistical tests (LOCKED)

For each candidate covariate c × each fitted GEV parameter θ ∈ {μ, log σ, ξ}:

1. **Raw station-level correlation:** Pearson r(c_i, θ_i) across all stations within the K=10 primary regionalization domain (671 stations; excludes any catchments dropped by the singleton rule at K=10 — there were none at K=10 primary).
   - For continuous c (aridity, p_seasonality): standard Pearson r.
   - For categorical c (Köppen main_label): one-way ANOVA η² (variance explained by category membership).

2. **Within-region partial correlation:** demean both c_i and θ_i within region (subtract per-region mean of each), then compute Pearson r on residuals. This isolates the signal that survives Renard's clustering.
   - For categorical c: two-way ANOVA (Köppen | region), report η² for Köppen *after* accounting for region.

---

## §3. Pre-registered thresholds (LOCKED)

With n=671 stations, statistical power is much higher than the n=10 region case. We require **effect-size** thresholds, not just significance.

| Metric | Threshold for "signal present" |
|---|---|
| Raw \|Pearson r\| (continuous c) | > 0.30 |
| Raw η² (categorical c, one-way ANOVA) | > 0.10 |
| Within-region partial \|r\| (continuous c) | > 0.15 |
| Within-region η² (categorical c, two-way ANOVA) | > 0.05 |

Significance: with n=671, all of these will trivially reach p<0.001 if the effect size is met. Significance threshold is not the binding constraint.

These thresholds are PRE-REGISTERED. No post-hoc adjustment.

---

## §4. Dispositions (LOCKED)

For each candidate, three sub-dispositions:

- **SIGNAL_EATEN_BY_REGIONALIZATION:** raw |r| or η² above the §3 threshold AND within-region partial |r| or η² below the §3 within-region threshold. Methodology corpus prediction: substrate has signal; Renard's clustering absorbs it.
- **SIGNAL_PRESENT_AND_PARTIALLY_SURVIVES:** raw above threshold AND within-region partial also above threshold. Renard's K=10 regionalization is suboptimal for this candidate; finer K might preserve more signal.
- **NO_STATION_LEVEL_SIGNAL:** raw |r| or η² below the §3 threshold. The substrate genuinely lacks station-level structural-prior signal for this candidate.

Cross-substrate disposition (aggregating across the 3 candidates):

- **HYDROLOGY_HAS_SIGNAL_REGIONALIZATION_ABSORBS:** at least one candidate is SIGNAL_EATEN_BY_REGIONALIZATION. The corpus-level boundary documented in the first probe is a substrate-pipeline interaction effect, not a substrate property.
- **HYDROLOGY_GENUINELY_UNSTRUCTURED:** all 3 candidates are NO_STATION_LEVEL_SIGNAL. The corpus-level boundary is a substrate property; Renard's regionalization isn't the absorber, the substrate just doesn't carry the structure the corpus tests.
- **HYDROLOGY_PARTIAL_ABSORPTION:** mixed — some candidates eaten, some absent, possibly some surviving. Most descriptive case.

---

## §5. Adversarial safeguards

This probe is descriptive correlation, not inference of new parameters, so the cascade from the first probe is overspec for what we're computing. Three safeguards still apply:

1. **Posterior-mean fragility check:** repeat the correlation using posterior 5th and 95th percentile of θ_i per station (instead of the mean). If raw |r| changes by more than 0.10 between mean and the percentile bounds, the result is fragile and disposition is INCONCLUSIVE.

2. **Tail-class check (categorical c):** if Köppen one-way η² is driven entirely by one class (e.g., the n=73 Arid stations dominating the variance), report η² with the dominant class excluded. If η² drops below threshold after exclusion, the apparent signal is class-imbalanced.

3. **Cohort-size scaling on within-region partial:** if any region has <10 stations and dominates the within-region demeaning, refit the partial correlation using only regions with n ≥ 20. If the result flips, the within-region partial is small-region-driven.

---

## §6. Pre-committed deliverables

| File | Contents |
|---|---|
| `PRE_REGISTRATION_HYDROLOGY_STATION_LEVEL.md` | this document (locked) |
| `results/station_level_summary.csv` | per (candidate, parameter): raw r, within-region partial r, p, effect size |
| `results/station_level_fragility.csv` | raw r computed at posterior mean / 5th / 95th of θ_i |
| `STATION_LEVEL_RESULTS.md` | top-level disposition + structural details |

---

## §7. Lock-in protocol

This pre-registration is immutable once committed. The disposition is applied mechanically from §4 rules without post-hoc adjustment. If the data produces an ambiguous case not foreseen here, the disposition is the most null-favored interpretation.

**Compute fires immediately** after this pre-registration commits to disk (no Stan refit needed; just correlations on existing posterior means). Pre-reg-clean.
