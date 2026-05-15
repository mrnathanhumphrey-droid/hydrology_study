# PRE_REGISTRATION_HYDROLOGY.md

**Locked timestamp:** 2026-05-11 (committed to disk before any compute fires)
**Scope:** Methodology probe — extend Renard 2011 (WRR) Bayesian regional frequency analysis with structurally-fixed per-region precision derived from an external scientific quantity, rather than the fitted per-region precision the baseline uses.

**Decision favors NULL by default.** This is an adversarial cross-domain probe of the FkCancer methodology corpus. The methodology may or may not transfer to the hydrology/RFA substrate. All decision rules below are null-favored. All adversarial safeguards must clear before any positive disposition is claimed.

---

## §0. Status of expectations

- **Established corpus results:**
  - FkCancer single-operator: MATCHES baseline at 3-cov; +6.26 nats at 4-cov (cov 10.1 disposition resolved to drop in follow-up). Coarse-resolution structural signal only.
  - Basketball (Sloan): BLK × Center coupling validates 11/11 cells across 4 leagues × 2 methods.
  - MOFA-FLEX (factor-analysis VI): FALSIFIED at free-parameter baseline.
  - FkCancer Paper 2 (operator composition): FALSIFIED.
  - SP500 (options): FALSIFIED at non-additive moneyness × DTE interaction.

- **Expected outcome under H_NULL:** CROSS_DOMAIN_NULL_AT_HYDROLOGY or CROSS_DOMAIN_FALSIFIED_AT_HYDROLOGY. The probe terminates with a documented substrate-type boundary if so.

---

## §1. Primary hypothesis

- **H_NULL:** Structural-fixed per-region prior precision derived from external scientific structure does NOT transfer to hydrology RFA substrate at predictive parity or gain over fitted per-region prior precision.
- **H_ALT:** Structural-fixed per-region prior precision matches or outperforms the fitted-per-region baseline on leave-one-region-out (LORO) predictive log-score by Δ ≥ 0 nats, surviving the full adversarial cascade and three safeguards.

**Disposition ladder (already locked per the prompt; restated for the lock-record):**

| Disposition | Criteria |
|---|---|
| VALIDATED | Δ > +2 nats AND CI excludes 0 AND survives all 6 cascade checks AND all 3 safeguards clean |
| MATCHES | \|Δ\| ≤ 2 nats AND CI includes 0 (parameter reduction without performance loss is a real finding) |
| UNDERPERFORMS | Δ < −2 nats OR CI excludes 0 on negative side |
| INCONCLUSIVE | Any cascade check fails |

Cross-substrate dispositions: `CROSS_DOMAIN_VALIDATED_AT_HYDROLOGY` / `CROSS_DOMAIN_MATCHED_AT_HYDROLOGY` / `CROSS_DOMAIN_NULL_AT_HYDROLOGY` / `CROSS_DOMAIN_FALSIFIED_AT_HYDROLOGY`.

---

## §2. Data

- **Catchments:** 671 CAMELS-US minimally-disturbed CONUS basins (HCDN-2009 subset).
- **AMS:** annual maximum daily streamflow, US water year (Oct–Sep). Validity: ≥ 320 valid days per water year. Already extracted at `camels_us/annual_maxima.csv` (23,589 rows; 22,346 valid).
- **Pre-fit per-gauge transformation (LOCKED):** AMS values are pre-normalized by per-gauge mean AMS — the **index flood** form (Hosking & Wallis 1997). Define `q_ij = AMS_ij / mean(AMS_i)` where `i` indexes gauge, `j` water year. Partial pooling is on the GEV parameters of the dimensionless `q_ij`, not on raw cfs. This is Renard 2011's form.
- **External structural quantities:** per-catchment values already joined at `joined/camels_us_full.csv`. Source-of-truth columns:
  - PRIMARY: `aridity` (CAMELS PET/P)
  - SECONDARY: `p_seasonality` (CAMELS within-year precip concentration)
  - TERTIARY: `koppen_main_label` (Beck 2018 5-main groups → 4 attested + 1 Polar singleton)

---

## §3. Regionalization specification (LOCKED before any compute)

**Procedure:** Hosking & Wallis (1997) L-moments regionalization on CAMELS-US catchments.

**Site characteristics for clustering (5 features, all z-scored CONUS-wide):**
1. `gauge_lat`
2. `gauge_lon`
3. `log(area_gages2)`
4. `elev_mean`
5. `aridity` (z-score of PET/P)

These are the standard site characteristics in Hosking & Wallis 1997 §9.2 (lat/lon for spatial homogeneity; log-area + elevation for scale; aridity for climatic regime). **Locked before any compute** — we do NOT choose features based on intermediate results.

**Cluster algorithm:** Ward's hierarchical (minimum within-cluster variance), Euclidean distance on z-scored features.

**Region-count grid (LOCKED):** K ∈ {6, 10, 15}. K = **10** is the PRIMARY regionalization (used for screening + validation); K = 6 and K = 15 are kept for the granularity-nesting cascade (check C). All three K values fixed before compute fires.

**Heterogeneity acceptance:** Compute Hosking-Wallis H₁ statistic per region. Regions with H₁ ≤ 1.0 = "acceptably homogeneous" (H&W 1997). Regions with H₁ > 2.0 = "definitely heterogeneous"; documented but kept in analysis (this is null-favored — failed H doesn't excuse the methodology from the comparison).

**Discordancy check:** Compute discordancy D_i per gauge. D_i > 3.0 flag noted in `regionalization_summary.csv` but no gauges dropped on this basis (null-favored; keep the full sample).

**Singleton handling (LOCKED):** Regions with n_r < 4 catchments are **dropped from the analysis** (not merged). Reason: partial pooling on n=1, 2, or 3 catchments is trivial and the per-region precision the structural prior is supposed to fix has no statistical work to do. Dropped catchments documented in `regionalization_summary.csv`.

**Tie-breaking on K=10 cluster instability:** seed for Ward's algorithm = 20260511. Run once. Do not retry.

---

## §4. Baseline model (LOCKED — Renard 2011 form)

**Bayesian hierarchical GEV on dimensionless quotients `q_ij`:**

```stan
q_ij ~ GEV(μ_i, σ_i, ξ_i)         // per-gauge GEV
μ_i ~ Normal(μ_r, σ_μ_r)           // partial pool within region r
σ_i ~ Lognormal(log(σ_r), σ_σ_r)   // positivity-preserving partial pool
ξ_i ~ Normal(ξ_r, σ_ξ_r)           // partial pool

// Per-region hyperparameters (the partial-pool targets):
μ_r ~ Normal(1.0, 0.5)             // dimensionless, centered on index-flood expectation
σ_r ~ Half-Normal(0, 0.5)
ξ_r ~ Normal(0, 0.3)               // EVT-bounded shape

// The per-region precisions (FITTED in baseline; STRUCTURALLY FIXED in test):
1/σ_μ_r² = τ_μ_r ~ Half-Cauchy(0, 1)
1/σ_σ_r² = τ_σ_r ~ Half-Cauchy(0, 1)
1/σ_ξ_r² = τ_ξ_r ~ Half-Cauchy(0, 1)
```

**Stan sampling:** 4 chains × 2000 warmup × 2000 sample = 8000 post-warmup draws total. Adapt_delta = 0.95 (high — required for GEV's ill-conditioned likelihood near ξ ≈ 0). Max_treedepth = 12.

**Convergence threshold:** R-hat ≤ 1.05 on all monitored parameters (μ_r, σ_r, ξ_r, τ_*_r). R-hat > 1.05 → halt-don't-replace per Paper 2 lesson; report convergence-failed and exclude from validation.

**Random seed:** 20260511 + chain index (4 distinct seeds per fit).

---

## §5. Structural-prior specification (LOCKED — single functional form, no free parameters fit on the same data)

For each candidate covariate c, compute within-region range:

```
c̃_r = (max_{i ∈ r}(c_i) − min_{i ∈ r}(c_i)) / sd_CONUS(c)
```

That is: raw within-region range divided by the CONUS-wide standard deviation of the covariate. Dimensionless, comparable across covariates.

**Structural-fixed per-region precision:**

```
τ_*_r = τ_*_global · g(c̃_r),  where  g(c) = 1 / (1 + α · c)
```

- `τ_*_global` is a single across-region precision hyperparameter, fitted globally (one value per parameter * ∈ {μ, σ, ξ}).
- **α = 1.0** (LOCKED, no free parameter, no post-hoc tuning).
- Intuition: regions with c̃_r = 0 (uniform covariate within region) → g = 1, τ_*_r = τ_*_global (tightest pool). Regions with c̃_r = 1 SD → g = 0.5 → half the pool tightness. The function is monotone decreasing and bounded.

**Three candidates (LOCKED):**

1. **PRIMARY: aridity range** — uses CAMELS `aridity` column.
2. **SECONDARY: p_seasonality range** — uses CAMELS `p_seasonality` column.
3. **TERTIARY: Köppen main-group count** — c̃_r = number of unique Köppen main groups within region. Categorical case; the structural function g(·) is applied to the standardized count instead of a continuous range.

No additional candidates added. No covariate is dropped based on intermediate results.

---

## §6. Screening (LOCKED)

After the baseline Stan fit converges, extract posterior mean `τ_*_r` (the FITTED per-region precision) for each region and each parameter * ∈ {μ, σ, ξ}.

For each candidate covariate c:
1. Compute within-region range `c̃_r` (per §5).
2. Compute Pearson correlation between `c̃_r` and the baseline-fitted log(τ_*_r), separately for each * ∈ {μ, σ, ξ}.
3. Advancement criterion: |r| > 0.50 AND p < 0.05 on at least one of the three parameters.

Candidates failing screening do NOT advance to validation. If all 3 candidates fail screening, the probe terminates at `CROSS_DOMAIN_NULL_AT_HYDROLOGY` without running validation Stan fits.

---

## §7. Validation (LOCKED, screening survivors only)

For each survivor candidate c:

1. **Refit the model** with `τ_*_r = τ_*_global · g(c̃_r)` substituted in (only `τ_*_global` is fitted, not the per-region precisions). Same Stan settings as baseline (4 chains × 2000+2000, seed 20260511 + chain).

2. **Leave-one-region-out (LORO) predictive log-score:**
   - For each region r ∈ {1, ..., K}: refit the model (both baseline and structural) on all regions except r.
   - Compute log p(q_test | params) on the held-out region's AMS.
   - Sum per-catchment per-water-year contributions to total LORO LPPD.

3. **Δ = structural_LPPD − baseline_LPPD.**

4. **Bootstrap 95% CI on Δ:** B = 1000, resampling catchments within the held-out region per LORO iter (catchment-level, NOT water-year-level — to capture the regionalization unit of variance).

---

## §8. Falsification cascade (LOCKED, survivors only, all 6 checks required for VALIDATED)

A. **Permutation null on Δ:** randomly shuffle the gauge-to-region assignment B = 1000 times (preserving K and per-region n distribution). Compute Δ_perm distribution. Required: observed Δ outside 95% percentile of Δ_perm.

B. **Upstream confound:** test whether `log(area_gages2)`, `gauge_lat`, `gauge_lon`, or `elev_mean` (the 4 upstream catchment properties NOT used as structural priors) carry equivalent signal. If any of them produces Δ comparable to the survivor candidate, the candidate's apparent signal is attributable to upstream covariate.

C. **Granularity nesting:** refit at K = 6 and K = 15 (the other two pre-registered grids). If the survivor candidate's disposition changes between K = 6, 10, 15, the result is K-sensitive and flagged INCONCLUSIVE.

D. **High-resolution permutation B = 10000 with Bonferroni:** repeat (A) with B = 10000, applying Bonferroni correction across the surviving candidates (α' = 0.05 / N_survivors). Required: candidate's empirical p < α'.

E. **Cohort-size partialing:** does per-region n (number of catchments per region) explain the apparent signal? Partial-correlation analysis: r(c̃_r, log τ_*_r | n_r). If the partial correlation drops below 0.30, signal is cohort-size-confounded.

F. **Independence across candidates:** if multiple candidates survive, compute partial correlation matrix among c̃_r values. VIF > 5 → candidates are redundant; report Bonferroni-corrected effective N (Galwey-style) rather than nominal.

Any failed check → spec is INCONCLUSIVE. INCONCLUSIVE is null-side (cannot claim VALIDATED).

---

## §9. Adversarial safeguards (LOCKED, all 3 required for positive disposition)

1. **Baseline reproducibility (replaces λ=0 sanity for this no-interpolation setup):** refit the baseline twice with seeds 20260511 + {1, 5} (two different chains'-worth of seeds). Compute Δ_baseline_seed-to-seed on the LORO LPPD. Required: |Δ_baseline_pair| < 2 nats (within MC noise).

2. **NULL hierarchy comparator:** 20 random uniform K-group assignments (preserving K=10 and per-region n distribution by sampling from the multinomial implied by the real region sizes). For each, fit the structural model with the same g(·) + α=1 form using the SAME candidate's c̃ values but the randomized region membership. Compute Δ_NULL per random hierarchy. Required: observed Δ > 90th percentile of Δ_NULL distribution. If NULL produces Δ comparable to the candidate, the apparent signal is a regularization artifact rather than structural.

3. **Interaction structure check (SP500 lesson):** after the PRIMARY structural prior is applied, extract baseline-vs-structural residuals on log(τ_*_r). Fit a 2-way interaction model: residual_r ~ secondary_candidate × tertiary_candidate. Compute η² of the interaction term. Required: η²_interaction ≤ 0.30. If η² > 0.30, the single-operator additive structural form cannot represent the substrate's true structure; flag the disposition `CROSS_DOMAIN_FALSIFIED_AT_HYDROLOGY_INTERACTION_BOUNDARY`.

---

## §10. Pre-committed deliverables

| File | Contents |
|---|---|
| `PRE_REGISTRATION_HYDROLOGY.md` | this document (locked) |
| `regionalization_summary.csv` | K, per-region n_r, H₁, D_i flags, dropped singletons |
| `screening_summary.csv` | per-candidate Pearson r vs each baseline-fitted τ_*_r, advancement flag |
| `validation_summary.csv` | per-survivor: total LORO Δ, CI, per-region breakdown |
| `cascade_battery_results.csv` | cascade checks A-F per survivor with pass/fail |
| `adversarial_safeguards_results.csv` | safeguards 1-3 per survivor |
| `HYDROLOGY_RFA_RESULTS.md` | top-level disposition + summary table + per-spec details |
| `src/*.py` | regionalization, screening, validation, cascade, adversarial pipelines |
| `stan/baseline_gev_partial_pool.stan` | baseline Stan model |
| `stan/structural_gev_partial_pool.stan` | structural-prior Stan model |

---

## §11. Lock-in protocol

This pre-registration is **immutable** once committed to disk. If during compute we discover a pre-registered choice that doesn't work (e.g., regionalization produces all singletons at K=6), the disposition is FALSIFIED-DUE-TO-PRE-REG-CHOICE rather than a re-spec opportunity. Document any unavoidable deviation in a `PRE_REG_DEVIATION_LOG.md` before continuing; the deviation does not retroactively change the pre-reg.

**Compute fires only after explicit user "fire it" trigger** on this locked pre-registration.
