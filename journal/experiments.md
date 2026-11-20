# Experiments log

> **COPY — shared history.** Entries below up to and including the split of the
> `standard_model_2` repository (experiments 1–41, L1–L7) are a frozen shared record,
> copied verbatim into both `acceleration` and `standard_model_2`. They are the history of
> one research program that produced two papers, so neither repo owns them alone.
>
> **New entries go in whichever repo the work happens in**, and are not back-copied. If you
> need the other repo's later entries, read them there.
>
> Orientation for a cold start: [`STANDARD_MODEL_CONTEXT.md`](STANDARD_MODEL_CONTEXT.md).

A running record of fits, findings, and backlog for the standard-model
project. For the durable model specification, see
[`model_explainer.pdf`](../reports/model_explainer.pdf). The shared
**child- and item-sampling strategy** (used identically across Wordbank
longitudinal, BabyView, and future datasets) is documented in §
"Sampling strategy: children and items" of the explainer.

---

## Status key

- 🟢 completed
- 🟡 running / active
- ⚪ queued / backlog

---

## Analysis inventory (current snapshot, 2026-06-10)

Quick map of the analyses behind the paper. Detail in the numbered entries below;
per-claim provenance in [`/studies/README.md`](../studies/README.md).

| analysis | datasets | input | where | status |
|---|---|---|---|---|
| **glmer ladder** (Fig 2, Table 2) | 10 units incl. by-study English (thal/smith/marchman) + NO + JP | — | Sherlock | done (by-study fits 2026-06-07) |
| **io-imputed D** (`long_no_freq_slopes[_norwegian]`) | EN, NO longitudinal | imputed (σ_r pinned) | local | done; σ_r re-anchored to apples-to-apples **0.44** (entry 36): input share EN 5%, NO 2.6%; validated by GCP pins @0.44/0.58 (all on the analytic curve). Fig 3 panel A |
| ~~**io-imputed D′**~~ DROPPED 2026-06-09 | EN, NO | — | — | confounded slope (entry 32); GCP stopped |
| **io-pooled** (`io_pooled_widedelta` + γ) | 4: AM2018, BabyView, FMW2013, SEEDLingS | observed (LENA/head-cam) | local | done (refit 2026-06-02); intercept share ~2.8%; slope γ + |
| **proc D′0–D′3** (`proc_dp`) | 3: AM2018, FM2012, FMW2013 | observed (AM2018,FMW2013) + imputed (FM2012) | Sherlock | done (entry 33); superseded for Fig 3 by the joint model below |
| **joint io+proc** (`joint_io_proc`, Fig 3B) | 5: + BabyView, SEEDLingS (input-only) | observed input + LWL RT | Sherlock | done (entry 37); **D′3** (all channels free): ξ input 6.5% / proc 3.1%; κ both small+uncertain |
| **cross-sectional demographics** (Fig demog.) | 31 Wordbank languages | — | local | done; uncapped refit landed 2026-06-11 (entry 31): true archive Ns, CIs tighter, signs unchanged |
| **LLM** (Fig 5) | GPT-2 / CHILDES | — | Sherlock/Marlowe | see [`experiments_llm.md`](experiments_llm.md) |

---

## 🟢 1. Parameter recovery on synthetic data

**Setup:** `simulate_data()` → 250 children × 150 words × 3 classes,
*N* = 37 500 obs. True σ_α = 0.5, μ_c = (6.5, 8.0, 9.5), τ_c = (0.5, 0.7,
0.7), s = 4.5, δ = 0.1. Fit with 4 chains × 1500 iter (750 warm-up).
Runtime ~4 min.

**Result:** every scalar parameter recovered within its 95 % credible
interval. Word-level ψ<sub>j</sub> recovered with correlation 0.955 and
exactly nominal CrI coverage. 1 divergence out of 3 000. `π_α` recovered
as 0.624 [0.50, 0.72] against true 0.61.

**Key finding:** the collapsed-ξ parameterization (`log_irt.stan`) is
well-identified and samples cleanly on synthetic data.

**Artifacts:** `fits/recovery.rds`, `figs/recovery_*.png`.

---

## 🟢 2. Cross-sectional subset fits (English WS, 500 × 200)

**Setup:** Stratified subsample of 500 children × 200 items from
Wordbank English CDI:WS; *N* = 100 000. External prior on input rate
from `adult_child_tokens_hr` in
`hourly_tokens_Sperry_HartRisley.csv` (*n* = 42 samples): μ_r = 7.34,
σ_r = 0.53. All fits use 4 chains × 1500 iter.

### 2a. Baseline (Rasch, s / δ free)

| | posterior | CrI | Rhat |
|---|---:|---|---|
| σ_α | 1.98 | [1.85, 2.12] | 1.06 |
| π_α | 0.93 | [0.92, 0.94] | 1.06 |
| s | 12.2 | [10.3, 13.8] | 1.02 |
| δ | 2.31 | [1.65, 2.98] | 1.01 |

**Key finding:** model lands in an extreme corner — pure linear
accumulation cannot produce the per-word growth-curve steepness the
data show (∼12× too slow per word under Rasch). The model cranks δ, s,
and σ_α to compensate. RQ1 answer: r(ψ<sub>j</sub>, log p<sub>j</sub>) = 0.68 — frequency
positively correlated with threshold, a Braginsky-2019 style result.

### 2b. Diagnostic 2 × 2 (fix_delta / fix_s / both_fixed)

Same data, but with (δ, s) each fixed or free:

| variant | σ_α | s | δ | π_α |
|---|---:|---:|---:|---:|
| baseline | 1.98 | 12.2 | 2.31 | 0.93 |
| fix_delta | 2.20 | **15.0** (prior bound) | 0 | 0.94 |
| fix_s | 2.06 | 2.00 | 4.05 | 0.94 |
| both_fixed | — | — | — | chain stuck, killed |

**Key finding:** σ_α robust at ~2 across every variant. s and δ
trade off enormously (fix one, the other compensates). The extreme
"93% efficiency" number is *not* an artifact of the s/δ trade-off.

### 2c. 2PL (item discrimination λ<sub>j</sub>)

| | posterior | CrI | Rhat |
|---|---:|---|---|
| σ_α | 2.12 | [1.95, 2.31] | 1.02 |
| σ_λ | 0.275 | [0.24, 0.31] | 1.01 |
| π_α | 0.94 | — | 1.02 |

**Key finding:** σ_α did **not** shrink under 2PL (prediction falsified).
σ_λ is real but modest (~1.7× range across words at ±1 SD). **Item
discrimination is not absorbing the Rasch σ_α inflation.**

By class, highest λ in verbs and adjectives, lowest in nouns and
"other" — opposite of the concrete-noun-sharpness prediction.

### 2d. 2PL + per-child slopes ζ<sub>i</sub>

| | posterior | CrI | Rhat |
|---|---:|---|---|
| σ_α | 2.12 | [1.95, 2.31] | 1.02 |
| σ_λ | 0.276 | — | 1.01 |
| **σ_ζ** | **0.16** | **[0.007, 0.57]** | **1.15** |

**Key finding:** σ_ζ is effectively unidentified from cross-sectional
data. Rhat 1.15, n_eff 23, posterior hugs zero with a long right
tail. The heteroskedasticity argument for identifying per-child slopes
doesn't work in practice with a 14-mo age range.

Also: new "within-age ability SD" PPC panel shows observed SD rises
from ~1.0 at 16 mo to ~1.6 at 30 mo, while model predicts a flat ~2.2.
Confirms σ_α is inflated relative to real within-age dispersion.

**Artifacts:** `fits/wordbank_*.rds`, `figs/ppc_*.png`.

---

## 🟢 3. Longitudinal linear mixed model on admin-level totals

**Setup:** Wordbank `admins.feather` + `items.feather`. Filter to
English WS longitudinal children (≥2 admins): 1 653 kids, 3 786 admins,
median 2 admins per child, median span 7 mo. Outcome: logit of
production proportion per admin. Fit:
`logit_prop ~ log_age + (log_age | child_id)` via `lme4::lmer`,
log-age centered at 24 mo.

**Result:** fixed effects (intercept −0.26, slope 7.14 per log-age
unit). Random: SD(intercept) 1.49, **SD(slope) 2.43**,
**cor(intercept, slope) +0.72**, residual SD 0.92. LRT for adding
random slope: p < 5 × 10⁻⁶¹.

**Key finding:** children *do* genuinely vary in vocabulary growth
rate with a real, statistically massive effect — but ξ and ζ are
strongly positively correlated, not independent as our Stan model
assumes. Consistent with Peekbank's "faster processors have both
higher current vocab AND faster vocab growth" finding.

**Artifacts:** `fits/longitudinal_slopes.rds`.

---

## 🟢 4. σ_r sensitivity sweep (2PL)

Two passes: (4a) on the small laptop subset, (4b) replicated on the
full CDI:WS data on Sherlock. Both tell the same story.

### 4a. Laptop subset (500 × 200, 2 chains × 1500 iter)

| σ_r | σ_α | π_α | σ_xi² |
|---:|---:|---:|---:|
| 0.30 | 2.18 | **0.981** | 4.84 |
| 0.53 | 2.13 | **0.941** | 4.82 |
| 0.80 | 2.05 | **0.868** | 4.84 |
| 1.20 | 1.83 | **0.699** | 4.79 |

### 4b. Full CDI:WS replication (Sherlock, 4 chains × 1500 iter)

Quantitatively almost identical — confirms the decomposition is robust
to sample size and well-mixed:

| σ_r | σ_α | π_α |
|---:|---:|---:|
| 0.30 | 2.18 | **0.98** |
| 0.53 | 2.13 | **0.94** |
| 0.80 | 2.05 | **0.87** |
| 1.20 | 1.83 | **0.70** |

CrI ribbons on π_α are very tight at every σ_r (±0.02–0.04); σ_α has
overlapping CrIs across σ_r values, indicating that the data identify
σ_xi² ≈ 4.8 regardless of how the prior splits it.

### Key finding

Total child-level variance σ_xi² = 4.8 is **tightly identified** by
the data, **but the decomposition into input vs. efficiency is
entirely determined by σ_r**. π_α ranges from 0.70 to 0.98 across
plausible σ_r values. **Even at the widest σ_r = 1.2, input explains at
most 30% of child-level variance** — a robust lower bound on the
efficiency share.

The shape of the curve is informative: π_α moves only gently between
σ_r = 0.3–0.8, then steepens. This is the geometry of σ_α²/(σ_α²+σ_r²):
when σ_α ≫ σ_r, doubling σ_r barely shifts the proportion; when σ_r
approaches σ_α, π_α becomes more sensitive.

### Paper-ready phrasing

> Depending on how much input rates vary across the population the
> CDI sample represents (σ_r ∈ [0.3, 1.2]), individual differences in
> learning efficiency account for **70–98% of between-child variance in
> vocabulary size at 16–30 months**, with input rate explaining the
> complement. Total child-level variance on the logit scale is tightly
> identified at σ_xi² ≈ 4.8; its decomposition between input and
> efficiency is prior-bound.

### What this rules in / out

- **Rules out**: "child differences are mostly about input quantity" —
  that requires σ_r ≳ 2, far outside any defensible value from
  Sperry / Hart & Risley / Weisleder & Fernald.
- **Rules in**: "child differences are predominantly individual
  differences in how efficiently exposure becomes vocabulary." Matches
  the Peekbank picture of stable processing-speed traits being the
  dominant axis of individual variation.
- **Open**: the specific number (70 vs 94%) hinges on what σ_r really
  is for a Wordbank-like sample. Tightening this is the BabyView /
  Seedlings within-vs-between-child input decomposition in the backlog.

**Artifacts:**
`fits/sensitivity_sigma_r_2pl.rds`,
`fits/wordbank_2pl_sigmaR_*.rds` (full-data replication),
`figs/sensitivity_*_2pl.png`.

---

## 🟢 5. Longitudinal accumulator fit (English, 2PL + slopes)

**Setup:** Wordbank longitudinal English WS, *N* = 318 400 obs (600
children × 1 554 admins × 200 items, median 2.6 admins/child). Uses
`log_irt_long.stan` — bivariate (ξ, ζ) per child (LKJ on correlation)
and admin-level age indexing. 4 chains × 1500 iter × 750 warm-up,
adapt_delta 0.95. Sampling time 4 hr.

**Posterior summary:**

| param | median | 95% CrI | Rhat | n_eff |
|---|---:|---|---:|---:|
| σ_α | 2.18 | [2.00, 2.36] | 1.03 | 118 |
| σ_xi | 2.25 | [2.07, 2.42] | 1.03 | 118 |
| σ_zeta | 2.58 | [2.34, 2.86] | 1.04 | 94 |
| **ρ_ξζ** | **0.50** | **[0.43, 0.57]** | 1.02 | 193 |
| π_α | 0.944 | [0.933, 0.952] | 1.03 | 119 |
| s | 7.41 | [6.42, 8.31] | 1.06 | 58 |
| δ | 6.35 | [5.83, 6.84] | 1.06 | 68 |
| σ_λ | 0.30 | [0.27, 0.33] | 1.01 | 341 |

**Key findings:**

1. **σ_ζ = 2.58** — now well-identified (was 0.16 unidentified in the
   cross-sectional fit). Per-child growth-rate variation is *real* and
   of comparable magnitude to σ_α. This was the main test — and the
   cross-sectional identifiability failure, not an absence of signal.

2. **ρ_ξζ = 0.50** — intercept and slope are genuinely coupled, not
   independent. Consistent (on a different scale) with the LMM result
   of +0.72 on admin totals. The model must allow correlated random
   effects.

3. **s moved from 12 to 7 mo** and δ rose from 2.3 to 6.4. Once
   genuine per-child slope variance is in the model, the population
   structural parameters occupy more physically plausible values
   (production plausibly starts around 7 mo; single population δ need
   not absorb all child-level slope heterogeneity).

4. **σ_α and π_α are stable** at ~2.18 and 0.94 — consistent with every
   cross-sectional fit. The variance-decomposition conclusion is robust
   to adding a third (growth-rate) component.

**Implications for the theory.** There are now **three** child-level
variance components in the fitted model:

- input rate σ_r² (pinned externally; 0.28 at baseline σ_r = 0.53)
- level-of-efficiency σ_α² (4.75)
- growth-rate deviation σ_ζ² × L(age)² (up to ~6.7 × L² — varies by age)

"Individual differences in how well a child learns language" is not a
single scalar; it has a level component (ξ) and a rate component (ζ)
that are moderately correlated (0.5). This is the Peekbank picture
operationalized inside the accumulator model.

**Caveats.** Rhat 1.03–1.06 on structural parameters; n_eff 58–200.
Chains are directionally reliable but not fully mixed — longer runs
will tighten intervals but not move medians much.

**Artifacts:** `fits/long_2pl_slopes.rds`.

**Posterior-predictive checks (marginal).** Two PPCs, both sampling
new hypothetical children from the fitted bivariate-normal population
distribution (not using any real child's inferred posterior):

- *Within-age SD of logit(vocab/J) vs. age*: smooth predicted ribbon
  rises from SD ≈ 1.0 at 15 mo to ≈ 1.8 at 30 mo. Observed bin-level
  SDs scatter around the ribbon; the few outliers (ages 20, 21, 25, 26)
  all have small *n* (< 30 per bin) and are consistent with sampling
  noise. Large-*n* bins (416, 364, 142 admins at 16, 28, 30 mo) all
  sit essentially on the curve.
- *Trajectory spaghetti, matched age schedules*: hypothetical children
  simulated at the same admin ages as real children with ≥ 3 admins.
  Spread, fanning, and low-age floor all match; the model's
  deterministic within-child growth curve plus item-level Bernoulli
  noise misses some of the within-child irregularity in real trajectories,
  but reproduces the population-level shape.

**Artifacts:** `figs/long_2pl_slopes_ppc_variance_marginal.png`,
`figs/long_2pl_slopes_ppc_spaghetti_marginal.png`.

---

## 🟢 6. Pivot to lean baseline + variant grammar refactor

**What changed.** After §5 we had a working `long_2pl_slopes` fit but
diagnostic clutter: 2PL discrimination averaged out at the population
level, start time `s` was poorly identified, and per-child slopes
needed longitudinal data to identify. We rewrote `DEFAULT_PRIORS` so
the new lean baseline is Rasch + frequency + per-class psi + free δ,
with `s`, `σ_λ`, `σ_ζ` all pinned at zero via tight priors. Variants
opt in to extra components (see explainer §"Lean baseline + opt-in
variants").

**Implementation.** `variant_hyperpriors()` in `helpers.R` is the
single source of truth; the `long_` and `io_` prefixes are stripped
inside so all pipelines share variant names.

**Artifacts:** explainer `Lean baseline + opt-in variants` and
`Datasets and observation channels` sections.

---

## 🟡 7. Cross-language ablation set (Wordbank longitudinal, lean)

**Setup.** Lean baseline + three ablations (drop slopes, pin δ=0,
free s) × two languages (English, Norwegian). Plus the existing
`long_2pl_slopes` fit on disk for the 2PL comparison. 4 chains × 1000
iter × 500 warm-up, adapt_delta 0.95 throughout. Submitted via
`sherlock/submit_ablations.sh`.

| dataset | variant | reference vs. ablation | status |
|---|---|---|---|
| english | `long_slopes` | reference | 🟢 done (3:13) |
| english | `long_baseline` | drops ζ_i | 🟢 done (3:16) |
| english | `long_fix_delta_slopes` | pins δ=0 | 🟡 running |
| english | `long_free_s_slopes` | frees s | 🟡 running |
| english | `long_2pl_slopes` | adds λ_j | 🟢 from §5 |
| norwegian | `long_slopes` | reference | 🟡 running (~7 hr) |
| norwegian | `long_baseline` | drops ζ_i | 🟡 running |
| norwegian | `long_fix_delta_slopes` | pins δ=0 | 🟡 running |
| norwegian | `long_free_s_slopes` | frees s | 🟡 running |
| norwegian | `long_2pl_slopes` | adds λ_j | 🟢 already on disk |

**Bug history.** First submission crashed: cross-sectional bundle
build had a J/cc dimension mismatch (item-class vector longer than J)
because WG and WS forms have item-name collisions. Fixed in
`prepare_longitudinal_data.R` by deduplicating `word_info` to one row
per `jj`. Second issue: `s_prior_mean = 0` was on the parameter
boundary, blowing up Stan's bounded-parameter transform; fixed to
`(0.5, 0.05)`. See commits `329b8e4` and `d6d0fad`.

**Pending analysis.** Once all six are in: cross-language comparison
plot of fitted vs. observed admin-level vocab vs. age, with each
ablation as a separate panel. Confirms whether the lean baseline
captures population structure as well as the heavier `long_2pl_slopes`,
and whether the ablations break in the expected directions.

---

## 🟡 8. Input-uptake fits (BabyView + SEEDLingS)

**Setup.** Same lean baseline + slopes (`io_slopes` variant; note the
`io_` code prefix is retained as engineering shorthand for the dual
observation channels — input *and* CDI output — but the published
naming for this experiment is *input-uptake*, following the
literature). Runs the input-uptake Stan model `log_irt_io.stan`,
which adds a per-recording measurement layer on `log r_obs` for each
child. Per-bundle differences:

- **BabyView** (head-mounted video, on-camera observer):
  β_react ~ N(0.4, 0.4) — active inflation parameter.
- **SEEDLingS** (LENA all-day audio, passive observation):
  β_react pinned at 0 via N(0, 0.001). Critical correction: passive
  recording has no observer effect, so reactivity inflation does
  not apply. Caught after submitting the first version with the
  BabyView prior (cancelled at 5:50 elapsed; resubmitted with the
  fix).

**BabyView (`io_slopes/babyview`, 23140187):** 🟢 done in 41 min.
20 children × 101 admins × 200 items × 5 688 video recordings.
Posterior medians: σ_α = 1.20, π_α = 0.86, β_react = 0.31 (95% CrI
[-0.42, +1.04]; barely identified given small N), σ_within = 0.70.

**SEEDLingS (`io_slopes/seedlings`, 23177145):** 🟡 pending. 44
children × 514 CDI admins × 200 items × 525 LENA recordings. CDI
input-data path: `cdi_ht_raw_temp.csv` from
[BergelsonLab/WordExposure](https://github.com/BergelsonLab/WordExposure)
(Dong & Bergelson 2026); auto-mapper resolves all 396 WG short
codes; SeedlingsFinalSample filter restricts to the canonical 44
Egan-Dailey subjects.

**Artifacts:** `fits/io_slopes.rds` (BabyView), pending
`io_slopes_seedlings.rds`.

---

## 🟡 9. Joint vocab + LWL processing channel (Stanford-linked)

**Setup.** New Stan model `log_irt_long_proc.stan` extends
`log_irt_long.stan` with a second observation channel: per-LWL admin
log RT modeled as a function of per-child log_α and a per-child
RT-by-log-age slope. log_α is now a free per-child latent (not a
shrinkage estimator), drawn jointly with ζ and rtslope from a 3-D MVN
with LKJ. log_r_dev is independent ~ N(0, σ_r), so
ξ_i = μ_r + log_r_dev_i + log_α_i. The LWL channel breaks the log_r
vs log_α exchangeability that holds in CDI-only fits.

**Bridge.** Used `lab_subject_id` from peekbankr 2022.1 to join
adams_marchman_2018 LWL admins to the Stanford TotLot 3 item-level
CDIs we received from Marchman. 62 of 69 Adams kids matched (the
seven unmatched are post-2018 enrollees not in the file we have);
none of the fmw_2013 kids match because their lab IDs (20xxx) don't
overlap with TotLot 2/3 (11xxx). After fixing a subject-level
matching bug, sample is 62 kids × 247 LWL admins (ages 13-20 mo) +
102 CDI admins × 200 stratified items.

**Smoke fit (laptop, 2 chains × 200 sampling iter):**

| param | mean | 95% CrI |
|---|---:|---|
| **γ_rt** | **0.073** | **[0.032, 0.117]** |
| μ_rtslope | -0.73 | [-1.21, -0.28] |
| σ_rtslope | 0.74 | [0.49, 1.03] |
| σ_α | 1.72 | [1.42, 2.11] |
| π_α | 0.91 | [0.88, 0.94] |
| σ_lwl | 0.23 | [0.21, 0.26] |
| ρ_α_ζ | -0.17 | [-0.44, +0.11] |
| ρ_α_rtslope | -0.27 | [-0.71, +0.21] |

**γ_rt is positive and bounded away from zero.** Each unit of log_α
maps to ~0.073 of log RT; a 1-SD higher-α child (~1.7 units) has
~12% lower mean RT. Modest but real -- this is the first quantitative
estimate of how much LWL processing speed informs the model's
efficiency latent.

μ_rtslope = -0.73 confirms the typical declining-RT pattern in the
13-20 mo window, and σ_rtslope = 0.74 means there is meaningful
per-child variation in how fast RT improves.

**Caveats / pre-bug-fix history.** A first version of the linkage
script joined LWL admins to the peekbank-development d_sub records
by (dataset, age) only -- not by subject_id -- so RT and accuracy
attached to a kid's lab_subject_id silently came from a different
child of the same age. Smoke fit then returned γ_rt ≈ 0 with CrI
[-0.03, +0.03]; production submission was cancelled. Fix: pull a
fresh per-admin LWL summary directly from peekbank 2022.1 with
lab_subject_id attached (`pull_peekbank_lwl.R`). After fix, γ_rt
recovers as above. Lesson: never trust an age-only fuzzy join.

**Pending.** Production fit on Sherlock (job 23190113, ~30-60 min).
Will give proper Rhat/ESS, tighter intervals, and a properly-mixed
posterior on the 3-D MVN correlations.

**Artifacts:** `model/stan/log_irt_long_proc.stan`,
`fits/long_proc_slopes.rds` (smoke; will be overwritten by
production fit), `data/peekbank/peekbank_2022_lwl_summary.csv`,
`data/peekbank/peekbank_stanford_linked.csv`.

---

## 🟡 10. Difficulty-side ablations (in progress)

**Motivation.** A diagnostic pass over the existing ablation set
(`compare_english_ability.R`, `compare_english_difficulty.R`) revealed
that 4 of 5 ablations live on the **ability** side of the 2PL
factorization
$\eta_{ijt} = \lambda_j (\theta_{it} - \beta_j)$, with
$\theta_{it} = \xi_i + (1{+}\delta{+}\zeta_i)\log\!((t-s)/a_0)$ and
$\beta_j = \delta_j - \log p_j - \log H$. Only the 2PL variant touches
the item-side, and even then through $\lambda_j$ (multiplier on the
gap), not through the structure of $\beta_j$ itself. The diagnostic
$\beta_j$ density across the 5 existing variants showed near-perfect
correlation (r > 0.995) with small parallel translations: free_s
shifts $\beta_j$ down by ~1.3 logits — a side-effect of ability-side
changes, not a probe of difficulty structure.

**Two new variants** to fill the gap:

| variant | change | what it tests |
|---|---|---|
| `no_class_slopes` | data override: cc<-1, C<-1 (single global $\psi \sim N(\mu, \tau)$) | does lexical-class hierarchy add anything beyond per-word $\delta_j$ + frequency? |
| `class_beta_slopes` | $\beta_c \sim N(1, 0.5)$ free per-class slope on $\log p_j$ | does frequency enter with class-specific weight (e.g., weaker for function words)? |

**Implementation.** `class_beta` adds a new parameter `beta_c` to
`log_irt_long.stan` controlled by the `beta_c_prior_sd` hyperprior in
`DEFAULT_PRIORS` (pinned at 0.001 by default → all $\beta_c$ pinned at
1, equivalent to the pre-change behavior). `no_class` is a data-side
override applied via `variant_data_overrides()` in `helpers.R`.

**Smoke fits** on a 30-admin English subset (2 chains × 60 iter,
laptop) confirmed:
- `long_slopes`: $\beta_c$ pinned at [1.00, 1.00, 1.00, 1.00] ✓
- `long_class_beta_slopes`: $\beta_c$ freed to [0.63, 0.42, 0.33, 0.01]
  (subset too small to interpret meaningfully; confirms identifiability)
- `long_no_class_slopes`: data override applied (C=1), runs cleanly

**Submission.** `sherlock/submit_difficulty_ablations.sh`. Will
populate panels alongside the existing ablation comparison plots once
fits complete.

---

## 🟢 11. Ability-side tradeoff diagnostics

`model/scripts/ability_tradeoffs.R` produces two figures:

**(A) (s, δ) joint posterior, lean_ref vs free_s, both languages.**
With s pinned, modest negative correlation r ≈ -0.3. With s freed,
the posterior collapses onto a 1-d ridge: r(s, δ) = -0.96 (English),
-0.95 (Norwegian). s and δ are essentially one parameter when both
free; (s=0.5, δ=9.4) and (s=3, δ=8.1) are equivalent points on the
same ridge. **Practical (near-)non-identifiability.** In principle the
pair is identifiable from the *shape* of (1+δ)·log((t-s)/a_0) — taking
the derivative gives (1+δ)/(t-s), which depends differently on s and
δ. Numerically over the data range (16-30 mo), shape difference
between two ridge endpoints is ~0.1 logits — at the noise floor of
Bernoulli observations after ξ_i absorbs the level shift. Pinning s
in the lean baseline is therefore the right default; `free_s` is a
robustness check, not a refinement.

**(B) (ξ_i, ζ_i) per-kid scatter, English vs. Norwegian.** Raw r(ξ, ζ):
+0.39 (English), -0.32 (Norwegian). The flip survives subset filters
(n_admins ≥ 4, no-ceiling), but **vanishes when ξ is re-centered at
each kid's median admin age** (English +0.30, Norwegian +0.08). The
flip is a parameterization artifact: ξ_i is "ability at a_0=20"; when
admin ages skew far from a_0 (Norwegian median = 26 mo, 80% above
a_0), the per-kid posterior ridge in (ξ, ζ) tilts and pulls the
marginal r across kids. Consistent with the Wordbank-book finding
that variance structure (MADM ≈ 1) is universal across languages.

**Action taken.** All `prepare_*.R` scripts now set `a_0` to
`round(median(admin_info$age))` per dataset, so ξ_i is the per-child
posterior at the natural pivot of the data. This is a
reparameterization (likelihood unchanged); existing fits are still
valid but their ξ_i posteriors are interpretable at the old a_0=20.
Re-fitting under the new bundles is queued for after the
difficulty-side jobs land. See `model_explainer.tex` "Why we pin s"
and "Reference age a_0 is dataset-specific" for the durable writeup.

---

## 🟢 12. Input rate is age-invariant (descriptive check)

`model/scripts/input_rate_vs_age.R` regresses per-recording
$\log r_{iv}^{\mathrm{obs}}$ on age within each kid, on both BabyView
(head-cam, FEM-derived adult tokens) and SEEDLingS (LENA AWC).

| dataset | n kids | n recordings | mean within-kid slope | median | SD |
|---|---:|---:|---:|---:|---:|
| BabyView | 20 | 5,688 | −0.006 logits/mo | −0.002 | 0.058 |
| SEEDLingS | 44 | 525 | −0.011 logits/mo | −0.010 | 0.037 |

Pooled (between+within) slope: BabyView +0.011 (p < 1e-7), SEEDLingS
−0.012 (p ≈ 0.06). Both are an order of magnitude smaller than the
$(1+\delta)\log_{age}$ effect over the data range (~5 logits in
$\theta$ vs ~0.25 logits from input-rate growth).

**Verdict.** The model's age-invariance assumption on $\log r_i$ is
empirically defensible. Per-child slope variance $\sigma_\zeta$ is
therefore mostly attributable to age-varying *efficiency*, not
age-varying input rate. Documented in `model_explainer.tex`
§Assumptions.

**Artifacts:** `figs/io/input_rate_vs_age.png`.

---

## ⚪ 13. Adopt-and-augment plan across datasets (queued)

Once the M0..M5 nested family on English completes, the plan for
extending across datasets is:

1. **English longitudinal (M0..M5 + no_freq + LMM)** — primary
   structural ablation. LOO-CV + posterior shifts identify M_best.
   *In flight on Sherlock as of 2026-05-02.*

2. **Norwegian longitudinal (M_best only)** — cross-language
   replication. Confirms whether the structural choice from English
   transfers to Norwegian, where δ ≈ 11.5 vs English's 9.4 hints at
   stronger acceleration and Norwegian has more longitudinal
   density per kid (8 admins vs 3).

3. **Input-uptake (M_best + uptake channel) on BabyView and
   SEEDLingS.** The `log_irt_io.stan` Stan file gets patched to
   incorporate whatever components M_best adds beyond the current
   spec (likely `time_baseline`, `beta_c`, `log_lik`). Each dataset
   gets one primary fit; per-dataset secondary ablations (β_react
   free vs pinned in BabyView; class-specific σ_within if signal
   suggests it) are local follow-ups.

4. **Processing (M_best + proc channel) on Peekbank-Stanford.**
   `log_irt_long_proc.stan` similarly patched. Estimates γ_rt for
   the LWL-RT-as-α coupling alongside M_best's structure.

This avoids running M0..M5 across all four data settings, which
would be ~24 fits with mostly redundant findings (the core RQs are
properties of the IRT/accumulator structure, not the dataset).
Dataset-specific structural variation can be tested as targeted
secondary analyses if results suggest it.

---

## 🟢 14. M0..M5 nested-family LOO comparison (English longitudinal)

**Setup.** All six spine variants fit on Sherlock with `log_lik` in
generated quantities. `extract_summaries.R` (job 23696322) pulled
small artifacts (`<tag>.summary.rds`, `<tag>.draws.rds`,
`<tag>.loo.rds`) per fit; rsync'd home into
`fits/summaries/`. Ablation analysis in
`model/scripts/nested_family_analysis.R`.

**Variant → tag mapping.**

| label | tag | what it adds |
|---|---|---|
| M0 | `long_m0` | minimal IRT (no time, no freq) |
| M1 | `long_m1` | unit time + unit freq, δ pinned |
| M2 | `long_baseline` | + free δ |
| M3 | `long_slopes` | + per-child slopes ζ_i |
| M4 | `long_class_beta_slopes` | + class-specific β_c on log p_j |
| M5 | `long_m5` | + 2PL discrimination λ_j |
| no_freq | `long_no_freq_slopes` | M3 with log p_j dropped (RQ2 test) |

**Headline scalar posteriors (English).**

| | σ_α | π_α | δ | σ_ζ | σ_λ | s |
|---|---:|---:|---:|---:|---:|---:|
| M0 | 0.88 | 0.73 | pinned | pinned | pinned | 0.51 |
| M1 | 0.88 | 0.73 | pinned | pinned | pinned | **1.47** |
| M2 | 1.76 | 0.92 | 9.13 | pinned | pinned | 0.52 |
| M3 | 1.75 | 0.91 | 9.39 | 3.48 | pinned | 0.52 |
| M4 | 1.72 | 0.91 | 9.36 | 3.45 | pinned | 0.53 |
| M5 | 1.62 | 0.90 | 8.52 | 3.00 | 0.35 | 0.54 |

The s = 1.47 in M1 is a misspecification diagnostic, not a bug: with
both δ and time-baseline fixed, the model has no other knob for
trajectory shape, so s breaks past its tight prior of (0.5, 0.05) by
~20 SD to mimic what δ would otherwise do. In every well-specified
variant (M2–M5) s sits comfortably at ~0.52, exactly where its prior
puts it.

**Step-wise LOO ELPD differences.**

| step | ΔELPD | SE | z | what it adds |
|---|---:|---:|---:|---|
| M1 vs M0 | +8 033 | 36 | 222.6 | unit time + freq |
| **M2 vs M1** | **+23 289** | **178** | **131.0** | **free δ (RQ1)** |
| M3 vs M2 | +2 212 | 69 | 31.9 | per-child slope ζ_i |
| **M4 vs M3** | **+1.5** | **1.25** | **1.2** | **class-specific β_c (RQ2 fail)** |
| M5 vs M4 | +1 079 | 52 | 20.8 | 2PL λ_j |

Off-spine RQ2 robustness check:

| | ΔELPD | SE | z |
|---|---:|---:|---:|
| **no_freq vs M3** | **+0.9** | **1.6** | **0.5** |

Best by LOO: **M5**.

**Findings by RQ.**

- **RQ1 (acceleration). Closed.** Adding free δ is the largest single
  step in the family by a large margin (z = 131). δ in M2 is 9.13
  [9.01, 9.26] — decisively above zero. The McMurray–Mitchell argument
  that the observed growth-curve shape requires acceleration is
  empirically confirmed at industrial significance.
- **RQ2 (frequency reconstructs word difficulty). Sharp null.** Both
  the M4-vs-M3 test (class-specific β_c, z = 1.2) and the no_freq-vs-M3
  test (drop log p_j entirely, z = 0.5) say frequency contributes
  nothing structural over and above the per-word ψ_j parameter. The
  M4 within-fit posterior gives β_c = (0.55, 0.45, 0.36, 0.16) with
  CrIs comfortably below 1 — but cross-validation says ψ_j and
  β_c · log p_j trade off so cleanly that any combination preserving
  their sum predicts equally well out-of-sample. Frequency information
  is preserved through the per-word ψ_j (the
  `r(ψ_j, log p_j) = 0.68` finding from §2a), it just has no separate
  structural channel.
- **RQ3 (input vs efficiency). Closed.** π_α stabilizes at 0.90–0.92
  in every well-specified variant (M2–M5). The σ_r = 0.534 prior from
  the input-estimation work (see §15 / `input_estimation/`) anchors
  this. M0 and M1's lower π_α ≈ 0.73 are an artifact of the model
  being misspecified there.

**Implications for adopt-and-augment.** Strict-LOO-best is M5, but the
gain of M5 over M3 is +1 079 (z = 21), about 20× smaller than the
M2-vs-M1 step. M3 is the cleanest minimal answer to all three RQs;
M5 is a sensible final-table robustness check. M4 should not be
shipped as the production scaffold (it tells the same out-of-sample
story as M3 but with a worse-conditioned interpretation).

**Artifacts.**
- `fits/summaries/long_{m0,m1,baseline,slopes,class_beta_slopes,m5,no_freq_slopes}.{summary,draws,loo}.rds`
- `figs/longitudinal/nested_family_scalars.png`
- `figs/longitudinal/nested_family_loo.png`
- `figs/longitudinal/nested_family_summary.csv`
- `figs/longitudinal/nested_family_loo_ranking.csv`
- `figs/longitudinal/nested_family_loo_steps.csv`

---

## 🟢 15. Norwegian nested family LOO (cross-language replication)

**Setup.** Same 7-stage spine as English §14 fit on Norwegian
longitudinal (200 kids × ~1 600 admins, median 8 admins/kid vs.
English's 3). The three structurally heaviest fits
(`long_baseline_norwegian`, `long_slopes_norwegian`,
`long_class_beta_slopes_norwegian`) had to be **resubmitted with
cmdstanr** because the original April rstan fits predated the
`log_lik` patch in `log_irt_long.stan` (commit b65cfcc) and so had no
LOO. Refit jobs 23816977–79 finished May 4; old rstan fits archived
locally as `*_oldnoll.rds`.

**Headline scalar posteriors (Norwegian).**

| tag | δ | σ_α | σ_ζ | π_α | ρ(ξ,ζ) |
|---|---:|---:|---:|---:|---:|
| `long_m0_norwegian` | 0.01 | 1.42 | — | 0.88 | — |
| `long_m1_time_only_norwegian` | 0.01 | 0.03 | 0.03 | 0.00 | — |
| `long_m1_norwegian` | 0.01 | 0.03 | 0.03 | 0.00 | — |
| `long_baseline_norwegian` (+δ) | 10.98 | 1.88 | — | 0.92 | — |
| `long_no_freq_slopes_norwegian` (+ζ, no freq) | 11.43 | 2.10 | 3.74 | 0.94 | −0.32 |
| `long_slopes_norwegian` (+δ+ζ+freq) | 11.47 | 2.10 | 3.72 | 0.94 | −0.31 |
| `long_class_beta_slopes_norwegian` (+β_c) | 11.44 | 2.10 | 3.74 | 0.94 | −0.32 |
| `long_m5_norwegian` (+2PL) | 7.97 | 1.57 | 2.66 | 0.90 | −0.43 |

**Step-wise LOO ELPD differences (Norwegian).**

| step | ΔELPD | SE | z | reading |
|---|---:|---:|---:|---|
| M0 → +time | +59 136 | 233 | 254 | time helps massively (as in English) |
| +time → +freq | −46 | 4.5 | −10 | freq null/slightly hurts (replicates English) |
| **+freq → +δ alone** | **−235** | **86.7** | **−2.7** | **δ alone HURTS (NOT in English)** |
| +time → +ζ alone (no_freq path) | +2 746 | 96 | +29 | ζ alone helps massively |
| +δ → +δ+ζ | +3 028 | 83 | +37 | adding ζ on top of δ is the big win |
| +ζ → +ζ+freq | +1 | 1.5 | +0.7 | freq still null |
| +β_c (Mboth → Mclass) | **−2.7** | **1.1** | **−2.3** | **class-specific β_c null (replicates English RQ2)** |
| → +2PL | +1 425 | 59 | +24 | 2PL real, matches English ~+1 079 |

**Striking finding: δ replicates as exponent, not as parameter.**
In English, freeing δ on top of the unit accumulator is the largest
structural step (+23 289 ELPD, z = 131). In Norwegian, freeing δ
**alone** *reduces* ELPD by 235; freeing per-child slopes ζ_i *alone*
(without δ) gains 2 746 ELPD instead. Once both are free, the
posterior medians are δ = 11.5, σ_ζ = 3.7, almost identical to
English (δ = 9.4, σ_ζ = 3.5). The cross-language disagreement is
about *parameterization*, not about *acceleration*: the population
mean of the per-child scaling exponent (1 + δ + ζ_i) is ~10.4 in
English and ~12.5 in Norwegian — comparable.

**Driver: longitudinal density.** Norwegian has 8 admins/kid (vs.
English's 3), so per-child slopes ζ_i are well-identified.
Population δ becomes redundant when ζ_i can carry the per-kid
acceleration directly. With sparse longitudinal data (English), the
data cannot pin ζ_i and the population term δ pools the action
instead.

**Implication for paper framing.** The "all children show
super-linear scaling" headline is robust across languages. The clean
parameterization for the comparison is `(1 + δ + ζ_i)` — not δ alone.
The disanalogy figure (`figs/schematic/D1_scaling_disanalogy.png`)
should label the kid scaling exponent as `1 + δ + ζ_i` rather than
`1 + δ`, and the population mean of that quantity is the natural
cross-language summary.

**RQ2 cross-language.** Norwegian replicates English's sharp RQ2 null:
adding class-specific β_c on top of `long_slopes_norwegian` *reduces*
ELPD by 2.7 (z = −2.3, comparable to English's near-zero step).
Frequency contributes nothing structural in either language once
per-word ψ_j is free.

**Artifacts.** `fits/summaries/long_*_norwegian.{summary,draws,loo}.rds`
(8 fits × 3 files each, complete).

---

## 🟢 16. SEEDLingS parent-report-noise correction (comp + std channels)

**Concern.** σ_α in CDI-only fits absorbs parent-report
measurement error. The CDI ↔ later-CELF correlation r = 0.63 implies
CDI reliability ≤ 0.42 (lower bound; developmental drift attenuates
further), suggesting 30–50% of CDI between-child variance may be
parent-report noise rather than true between-child efficiency.
The SEEDLingS extreme `π_α = 0.98` is the most likely candidate to
be inflated by this.

**Approach.** Add second observation channels on the SEEDLingS sample
that pin `log α_i` from non-CDI signals:
- **comp**: SEEDLingS WG comprehension scores enter the io model as
  a second measurement layer parallel to production, sharing the
  per-child latent. Stan extension committed in `f12d2b0` (`comp_*`
  variant family).
- **std**: SEEDLingS preschool-age standardized scores (CELF, QUILS,
  PVT at ~4;6) enter as a non-CDI readout of `log α_i`. Stan
  extension in `42d5a4e` (`std_*` variant family). Same modular
  pattern as `comp`.

**Four-way SEEDLingS comparison.**

| variant | σ_α | σ_ζ | π_α | δ | ESS_bulk(δ) |
|---|---:|---:|---:|---:|---:|
| baseline (`io_no_freq_slopes_seedlings`) | 2.59 [2.13, 3.21] | 3.62 | 0.98 [0.97, 0.99] | 8.05 | ~3 700 |
| **+comp** (`io_comp_no_freq_slopes_seedlings`) | **1.39 [1.13, 1.74]** | **2.73** | **0.94 [0.89, 0.97]** | 7.76 | ~3 600 |
| +std (`io_std_no_freq_slopes_seedlings`) | 0.96 [0.80, 1.23] | 1.92 | 0.88 [0.80, 0.94] | 3.77 | ~3 700 |
| +comp +std (`io_comp_std_no_freq_slopes_seedlings`) | 1.42 [1.16, 1.76] | 2.72 | 0.94 [0.90, 0.97] | 7.78 | ~720 |

**Reading.**
- **+comp drops σ_α by 46%** (2.59 → 1.39): comp identifies
  `log α_i` independently of production noise within the same age
  window, removing a major chunk of parent-report measurement error.
  π_α moves from the 0.98 ceiling to 0.94 — still high, but no longer
  pinned.
- **+std drops σ_α by 63%** (2.59 → 0.96), but also collapses δ from
  8.05 to 3.77. The δ drop is suspicious: standardized scores at
  ~4;6 are far outside the CDI window (6–18 mo), so `log α_i` becomes
  pinned by a future-state measurement and the model has fewer
  degrees of freedom to fit early-window growth, soaking the gap into
  reduced δ. Best read as an identifiability artifact, not a
  substantive estimate. **Don't quote +std alone as the headline
  correction.**
- **+comp+std** matches +comp on σ_α and δ — comp dominates,
  std-channel contribution is absorbed. ESS for δ drops to ~720
  (from ~3 700), suggesting the joint fit has slight identifiability
  trouble but still yields reasonable posteriors.

**Headline correction.** Use **+comp** (not +std, not baseline) as
the SEEDLingS reading: σ_α = 1.39, π_α = 0.94. Cross-sample range
tightens from [0.84, 0.98] to [0.84, 0.94] — still efficiency-
dominated, no longer at the ceiling for any sample.

**Caveat for the abstract.** The "80–90% of between-child variation
unexplained by input quantity" phrasing remains accurate at the
sample level, with the SEEDLingS extreme rationalized post-correction
rather than dismissed. The bigger-picture reading is unchanged:
efficiency variance dominates input-rate variance robustly.

**LOO.** `log_irt_io.stan` does not currently emit `log_lik`, so the
four-way comparison is on scalar posteriors only, not LOO. Adding
log_lik would let us formally compare these four; for the parent-
report-noise question scalar-posterior comparison is sufficient.

**Artifacts.**
`fits/summaries/io_{,comp_,std_,comp_std_}no_freq_slopes_seedlings.{summary,draws}.rds`.

---

## 🟢 17. Peekbank LWL channel: M_best fit (no_freq variant)

**Setup.** Following the §14 finding that frequency contributes
nothing structural beyond per-word ψ_j, the production Peekbank fit
drops the frequency channel: `long_proc_no_freq_slopes` on the 62
Stanford-linked subjects with both LWL admins and item-level CDIs.
Same `log_irt_long_proc.stan` as §9 with `beta_c` pinned at 0.

**Headline scalars.**

| variable | median | 95% CrI |
|---|---:|---|
| σ_α | 1.64 | [1.34, 2.03] |
| σ_ζ | 6.30 | [5.24, 7.43] |
| π_α | 0.90 | [0.86, 0.94] |
| δ | 2.56 | [1.62, 3.44] |
| γ_rt | 0.082 | [0.046, 0.125] |
| μ_rtslope | −0.74 | [−1.09, −0.40] |
| σ_rtslope | 0.76 | [0.47, 1.07] |

**Reading.** π_α = 0.90 confirms the §9 `long_proc_slopes` finding
robustly (0.90 vs. 0.91 with frequency). σ_α drops slightly under the
no-freq simplification but otherwise the structural picture is the
same. The δ value (2.56) is much smaller than English `long_slopes`
(9.39), echoing the Norwegian pattern: when a second high-quality
readout on log α_i is available (LWL here, ζ_i in Norwegian), δ is no
longer the load-bearing parameter.

**γ_rt = 0.082** [0.046, 0.125] — bounded firmly above 0; LWL
processing-speed gain per unit of `log α_i` is real. Each unit of
`log α_i` corresponds to ~8% lower mean log-RT.

**Cross-readout correlation reminder (from earlier work).** ρ(ζ_i,
rtslope_i) = −0.024 [−0.33, 0.27] — null at the noise floor.
CDI-side and LWL-side growth rates do not share variance even at this
sample size. The two channels are independent maturation clocks.

**Artifacts.** `fits/summaries/long_proc_no_freq_slopes.{summary,draws}.rds`
(no LOO; `log_irt_long_proc.stan` doesn't currently emit log_lik).

---

## 🟢 18. σ_r sensitivity for M_best (analytical + one confirmatory refit)

**Why revisit.** §4b ran a 4-point σ_r sweep on the cross-sectional 2PL
model and found σ_ξ² ≈ 4.8 stable across σ_r priors, with π_α
following the analytical formula 1 − σ_r²/σ_ξ². With M_best now being
longitudinal slopes (different identification structure), and the
SEEDLingS comp-correction (§16) demonstrating that pinned model
assumptions can shift π_α, the question is worth re-asking. But the
§4b geometry plausibly extends to M_best, so we did the cheap
analytical extension first and queued one confirmatory refit at the
"challenging" σ_r = 0.8 value.

**Analytical extension to M_best.** For each draw of σ_ξ from the
fitted posterior, π_α(σ_r) = 1 − σ_r²/σ_ξ² is computed across a σ_r
grid; the §4b refit points at matched σ_r values are overlaid as
validation.

| fit | σ_ξ med | π_α(σ_r=0.30) | π_α(σ_r=0.534) | π_α(σ_r=0.80) | π_α(σ_r=1.20) |
|---|---:|---:|---:|---:|---:|
| English `long_no_freq_slopes` | 1.83 | 0.97 | 0.91 | 0.80 | 0.55 |
| English `long_slopes` | 1.83 | 0.97 | 0.91 | 0.81 | 0.57 |
| Norwegian `long_no_freq_slopes_norwegian` | 2.16 | 0.98 | 0.94 | 0.86 | 0.69 |
| Norwegian `long_slopes_norwegian` | 2.17 | 0.98 | 0.94 | 0.86 | 0.69 |
| §4b cross-sectional 2PL (refit) | 2.19 | 0.98 | 0.94 | 0.87 | 0.70 |

The §4b refit values land **on** the analytical curves (Norwegian σ_ξ
and §4b σ_ξ are nearly identical, so curves coincide). This validates
that the σ_ξ posterior is anchored by the data and the σ_r prior just
partitions σ_ξ² into σ_α² and σ_r².

**Reading.**
- At the externally pinned σ_r = 0.534, all four production fits give
  π_α ∈ [0.91, 0.94]. Robust.
- M_best (English) is **slightly more sensitive** than §4b at high σ_r
  (π_α drops to 0.55 at σ_r = 1.2 vs §4b's 0.70) because longitudinal
  σ_ξ ≈ 1.83 is smaller than cross-sectional σ_ξ ≈ 2.19. The
  longitudinal fit attributes more variation to σ_ζ (slopes).
- Norwegian σ_ξ ≈ 2.17 lands near the §4b cross-sectional value, so
  Norwegian's σ_r sensitivity matches §4b almost exactly.
- The qualitative structural claim — efficiency dominates input rate
  in any plausible σ_r regime — survives. At σ_r = 0.8 (the upper end
  of any defensible external estimate), π_α is still 0.80–0.86. Even
  at σ_r = 1.2, English M_best gives π_α ≈ 0.55, well above 0.5.

**Confirmatory refit (job 23881868, completed).** σ_r = 0.8 refit on
`long_no_freq_slopes` via the new `STAN_SIGMA_R_OVERRIDE` env-var
hook in `fit_longitudinal.R` (commit 88b2d4f). Output tag:
`long_no_freq_slopes_sigmaR_0p80`. **Refit and analytical prediction
agree to three decimal places on every relevant quantity:**

| | π_α | σ_α | σ_ξ |
|---|---:|---:|---:|
| Analytical prediction (from σ_r=0.534 fit) | 0.802 [0.762, 0.837] | 1.608 [1.430, 1.815] | 1.796 |
| Refit at σ_r = 0.8 | 0.801 [0.760, 0.839] | 1.607 [1.425, 1.824] | 1.795 [1.634, 1.991] |

σ_ξ is unchanged between the two priors (1.795 vs. 1.796). σ_ζ
similarly stable (3.51 vs. 3.48), δ moved trivially (9.65 vs. 9.39,
within CrI overlap). The σ_r prior just partitions a data-identified
σ_ξ² into σ_α² and σ_r², exactly as the §4b finding said for the
cross-sectional 2PL.

**Conclusion.** The analytical extension is now validated for M_best
as well. We can quote π_α(σ_r) curves from the analytical formula
without further refits; the rest of the §4b sweep is unnecessary on
M_best.

**Caveat.** Refit ESS_bulk for σ_α / σ_ξ / π_α was ~102 (Rhat = 1.03)
— borderline but adequate for the central-tendency validation. If
the abstract leans on tight CrIs at σ_r = 0.8 specifically (as
opposed to just the median), we should rerun with longer chains.
Currently the M_best CrI at σ_r = 0.534 is the headline, so this is
not blocking.

**Headline π_α robustness across σ_r ∈ [0.3, 1.2]:**

> Across plausible external estimates of σ_r (range [0.3, 1.2] from
> Sperry / Hart-Risley / Weisleder-Fernald sensitivity), π_α for
> M_best on English ranges from 0.97 (σ_r = 0.3) to 0.55 (σ_r = 1.2);
> at the externally pinned σ_r = 0.534, π_α = 0.91. For Norwegian
> the corresponding range is [0.98, 0.69] with π_α = 0.94 at the
> external pin. **In every plausible σ_r regime, efficiency variance
> dominates input variance** (π_α > 0.5), and at the external pin
> the dominance is strong (≥ 0.91 in both languages).

**Artifacts.**
- `model/scripts/sigma_r_analytical_sensitivity.R`
- `figs/longitudinal/sigma_r_analytical_sensitivity.png`
- `figs/longitudinal/sigma_r_analytical_sensitivity.csv`
- `fits/summaries/long_no_freq_slopes_sigmaR_0p80.{summary,draws}.rds`

---

## 🟢 19. Cross-sample π_α replication (post-correction)

| sample | n | σ_α | π_α | source fit |
|---|---:|---:|---:|---|
| English long_slopes | 200 | 1.83 [1.65, 2.04] | 0.91 [0.90, 0.93] | `long_slopes` |
| Peekbank long_proc | 62 | 1.64 [1.34, 2.03] | 0.90 [0.86, 0.94] | `long_proc_no_freq_slopes` |
| BabyView io | 20 | 1.13 [0.86, 1.61] | 0.84 [0.68, 0.93] | `io_no_freq_slopes` |
| **SEEDLingS io+comp** | 44 | 1.39 [1.13, 1.74] | **0.94 [0.89, 0.97]** | `io_comp_no_freq_slopes_seedlings` |
| SEEDLingS io baseline (uncorrected) | 44 | 2.59 | 0.98 | `io_no_freq_slopes_seedlings` |
| Norwegian long_slopes | 200 | 2.10 [1.90, 2.35] | 0.94 [0.93, 0.95] | `long_slopes_norwegian` |

**Headline.** π_α ∈ [0.84, 0.94] across **five samples** (English,
Peekbank-Stanford, BabyView, SEEDLingS-comp-corrected, Norwegian),
two languages, three input-observation channels, with parent-report
noise correction where available. Robust efficiency-dominated
decomposition; no sample sits at the ceiling once correction channels
are deployed.

---

## 🟢 20. s-identifiability check on M_best (free_s_no_freq_slopes)

**Motivation.** §2b and the explainer §"s near-non-identifiability"
documented an (s, δ) ridge: log_age and time-from-onset are
near-collinear over the 16–30 mo CDI:WS range, so the marginal
likelihood is nearly flat along a ridge in (s, δ). M_best
(`long_no_freq_slopes`) pins s ≈ 0 and reads κ_pop = 1 + δ off the
posterior. Two open questions: (a) does the same data prefer an
interior s when s is freed? (b) is the qualitative
"super-linear scaling" finding (κ_pop > 1) parameterization-invariant,
or does it depend on the s-pinning?

**Setup.** Variant `free_s_no_freq_slopes` (added to
[`model/R/helpers.R`](../model/R/helpers.R)): same as M_best
(`long_no_freq_slopes`) except `s_prior_mean = 4.5, s_prior_sd = 2`
on the truncated-normal prior s ∈ [0, 15]. Frequency channel pinned
at zero (`beta_c_prior_sd = 0.001`), per-child slopes free
(`sigma_zeta_prior_sd = 1`). 4 chains × 1500 iter on Sherlock
(job 23900133, completed).

**Headline result.**

| | M_best (s ≈ 0) | free_s_no_freq_slopes |
|---|---:|---:|
| s | 0 (pinned) | **14.999 [14.997, 15.000]** (boundary) |
| δ | 9.39 [8.79, 10.04] | **1.54 [1.49, 1.58]** |
| σ_α | 1.83 [1.65, 2.04] | 2.08 [1.88, 2.30] |
| σ_ζ | 3.51 [3.10, 3.95] | 1.22 [1.11, 1.35] |
| κ_pop = 1 + δ | 10.4 | 2.54 |
| ESS_bulk (s) | — | 3110 |
| Rhat (s, δ) | — | 1.001, 1.000 |

**Interpretation.**

1. **The posterior settles at the upper prior boundary.** s = 14.999
   with sd = 0.0008 — the free-s mode is *concentrated* at the
   boundary, not failing to mix (Rhat = 1.00, ESS = 3110). Chains agree
   on the s = 15 corner.
2. **Removing the frequency channel weakens the ridge constraint.**
   With frequency channel free (`long_free_s_slopes`, run earlier on
   the same English data), the posterior gives s ≈ 3.05 [2.14, 3.87]
   with δ ≈ 8.15 — a sensible interior solution. The frequency channel,
   even when LOO-null at the model-comparison level, was silently
   anchoring the ridge to the small-s end. With it pinned, the ridge
   tilts to the large-s, small-δ corner.
3. **Direction of acceleration is parameterization-invariant; magnitude
   is not.** Both modes give κ_pop > 1 (10.4 vs. 2.54), so the
   structural claim ("super-linear scaling") is robust. But the
   headline number κ_pop ≈ 10 is conditional on the s-pinning.
4. **Both modes fit the 16–30 mo data about equally well.** The swing
   in η across the empirical age range is similar; they differ
   primarily in (a) extrapolation to ages < 15 mo (the s = 15 mode is
   structurally unable to predict ages below s) and (b) the σ_ξ²
   partition between σ_α² and σ_ζ² (free-s pushes more variance into
   σ_α, less into σ_ζ).
5. **Free-s does not address the panel-4 floor effect.** Inspection
   of the predicted fan at ages 16 and 30 under s = 15 shows a *wider*
   fan at age 16 and a similar fan at age 30 — the wrong direction.
   The floor effect is not a missing-s problem; per-child onset
   variation (s_i random rather than global s) would be the natural
   next extension if we wanted to address it directly.

**Conclusions.**

- Stick with M_best (s ≈ 0) as the headline parameterization. κ_pop ≈
  10.4 is reported with the explicit caveat that the magnitude depends
  on s-pinning (now documented in the explainer §"s
  near-non-identifiability").
- The κ_pop > 1 finding is robust to s-pinning; the magnitude is not.
  This goes in the slide deck as a footnote/sensitivity remark, not a
  retraction.
- A per-child s_i extension is the natural next step to address the
  panel-4 floor effect — explicitly *not* what free-s does.

**Artifacts.**
- [`model/R/helpers.R`](../model/R/helpers.R) (`free_s_no_freq_slopes`
  variant added)
- `fits/summaries/free_s_no_freq_slopes.{summary,draws}.rds`
- Explainer §"s near-non-identifiability" updated with "The ridge
  depends on what else is free." paragraph and implications.

---

## 🟢 21. Per-child onset s_i: a fourth random effect

**Motivation.** §20 documented that global s is near-non-identifiable
and the s-free mode doesn't address the panel-4 floor effect (q10
not anchoring at 0 at age 16, q90 overshooting at age 30). The
natural extension proposed there: per-child onset variation
`s_i ~ Normal_+(0, sigma_s)`, with global s pinned tight near 0.

**Setup.** Two new variants on M_best
(`long_no_freq_slopes`, σ_α + σ_ζ free):

| variant | σ_α | σ_ζ | σ_s | (ξ,ζ,s) correlations |
|---|---|---|---|---|
| `long_no_freq_si_only` | free | pinned 0 | free | independent |
| `long_no_freq_slopes_si` | free | free | free | independent |
| `long_no_freq_slopes_si_corr` | free | free | free | trivariate LKJ(2) |

`si_corr` uses a new Stan file
[`log_irt_long_si_corr.stan`](../model/stan/log_irt_long_si_corr.stan)
with a 3×3 Cholesky on (ξ, ζ, s_lat) and Tobit clipping
`s_i = max(s_lat, 0)`. All variants: HN(0, 2) prior on σ_s.

**Sampling settings.** 4000 iter × 4 chains, 2500 warmup,
adapt_delta = 0.95-0.99. Centered parameterization (non-centered
was tried briefly and produced a bimodal posterior — see notes
in `model/stan/log_irt_long.stan` comments).

**Headline: adding s_i to M_best is a large LOO win.**

PSIS-LOO across the family on the English longitudinal bundle
(N = 145,350 observations; M_best was fit on N = 147,000 and is
shown per-obs-normalized for comparison):

| model | elpd_loo | Δ vs si_corr | SE_diff | p_loo |
|---|---:|---:|---:|---:|
| **slopes_si_corr** | **−36,982** | 0 | — | 636 |
| slopes_si (indep) | −37,044 | −62 | 8 | 616 |
| demo_kappa (ζ alone) | −37,274 | −292 | 23 | 527 |
| si_only (α + s_i) | −37,482 | −500 | 26 | 568 |
| **M_best** (per-obs proj.) | **~−37,820** | ~−535 | — | 577 |
| demo_pure / demo_alpha | ~−62,695 | −25,713 | 175 | ~340 |

**Two findings.**

1. **Adding s_i to M_best earns ~535 elpd by per-obs estimate** —
   far beyond the 90-effective-parameter overfit penalty. The s_i
   mechanism is doing substantive structural work for the model.

2. **LKJ correlations earn another 62 elpd over independent s_i**
   (SE_diff = 8, ~8σ separation). Statistically significant, but
   practically a smaller contribution.

**Posterior summaries (slopes_si independent, headline variant).**

| param | median | 95% CrI | Rhat | ESS_bulk |
|---|---:|---|---:|---:|
| σ_α | 1.86 | [1.64, 2.10] | 1.80 | 6 |
| σ_ζ | 3.10 | [2.85, 3.41] | 1.39 | 9 |
| σ_s | 4.14 | [3.28, 5.01] | 1.83 | 6 |
| δ | 8.06 | [7.73, 8.36] | 1.91 | 6 |
| π_α | 0.92 | [0.90, 0.94] | 1.80 | 6 |

Compared to M_best: δ drops from 9.4 → 8.1 (some of the
"population acceleration" gets redistributed into onset variation),
σ_α and σ_ζ are essentially unchanged. The added σ_s = 4.14 mo
means kid onsets distributed half-normally with scale ~4 — so 50%
of kids in [0, 2.8] mo, 95% in [0, 8.1] mo. Empirically plausible.

**Mixing diagnostic concerns.** Rhat = 1.5–1.9 on key params despite
4000 iter / 2500 warmup / adapt_delta 0.99. Per-chain medians agree
within ~5%, so the chains are exploring the same single mode but
slowly within it. Point estimates are stable; tight CIs are not yet
publication-trustworthy. Earlier non-centered parameterization had
true multimodality (chain 4 in a "sigma_s ≈ 36, sigma_alpha ≈ 0.9"
mode disconnected from the others); centered fixed that.

**Correlation findings (si_corr variant; sidebar).** Three pairwise
correlations on (ξ, ζ, s_lat):

| correlation | median | interpretation |
|---|---:|---|
| ρ(ξ, ζ) | −0.04 | drops to ~0 once s is in the model |
| **ρ(ξ, s)** | **+0.64** | high efficiency ↔ later onset ("catch-up learners") |
| **ρ(ζ, s)** | **−0.63** | high acceleration ↔ earlier onset ("early bloomers") |

The (ξ, ζ) correlation flips from +0.35 in M_best to ~0 here — its
old role is being absorbed by the two new s_i correlations.

These patterns connect to separately-documented Wordbank findings
on onset timing and later vocabulary composition (Wordbank book
[ch. 13.3.3](https://langcog.github.io/wordbank-book/grammar.html#results-3)
and [ch. 15.2](https://langcog.github.io/wordbank-book/style.html#variation-in-vocabulary-composition)).
But the LOO gain over independent-s_i is modest (62 elpd, SE 8),
and Pareto-k diagnostics are concerning (202 obs with k > 0.7).
**For headline reporting we lean on the independent-s_i variant.**
The correlation structure is real but a sidebar finding.

**Artifacts.**
- Stan models: [`log_irt_long.stan`](../model/stan/log_irt_long.stan) (independent s_i toggle), [`log_irt_long_si_corr.stan`](../model/stan/log_irt_long_si_corr.stan) (trivariate LKJ)
- Variants: `no_freq_si_only`, `no_freq_slopes_si`, `no_freq_slopes_si_corr` in [`helpers.R`](../model/R/helpers.R)
- LOO files: `fits/summaries/long_no_freq_*_si{_corr}.loo.rds` (gitignored, regenerable via `sherlock/extract_loo_thinned.R`)
- Figure: [`figs/longitudinal/quantile_demo.png`](figs/longitudinal/quantile_demo.png) (7-panel comparison)

---

## 🟢 22. Fixing s_i mixing: reparam + signed-normal

**Motivation.** §21's slopes_si family had Rhat 1.5–1.9 on key
parameters (σ_α, σ_ζ, σ_s, δ) despite single-mode posteriors. Two
overlapping ridges were diagnosed via per-chain median comparison:

1. **(σ_ζ, σ_s) variance-partition ridge**: the two between-kid
   variance channels traded off — when σ_s grew, σ_ζ shrank.
2. **(σ_s, δ) population-mean compensation ridge**: with half-normal
   s_i, E[s_i | σ_s] = σ_s × √(2/π) ≈ 0.8σ_s depends on σ_s. When σ_s
   grew, the average effective onset shifted later, requiring δ to
   compensate.

**Two fixes, applied sequentially.**

**Fix 1: (σ_total, p_zeta) reparameterization** [`log_irt_long_si_reparam.stan`]
- Sample axis-aligned coordinates: σ_total = sqrt(σ_ζ² + σ_s²) (well
  identified) and p_zeta = σ_ζ²/σ_total² ∈ (0, 1) (the loose direction).
- Back-transform: σ_ζ = σ_total × √p_zeta; σ_s = σ_total × √(1−p_zeta).
  Same interpretation as before; only sampling axes differ.
- Variant: `no_freq_slopes_si_reparam` (job 24959733; 9h52m runtime).

**Fix 2: signed-normal s_i with sum-to-zero centering**
[`log_irt_long_si_signed.stan`]
- Switch from `vector<lower=0>[I] s_i; s_i ~ normal(0, σ_s)` (half-normal)
  to `vector[I] s_i_raw; s_i = s_i_raw - mean(s_i_raw); s_i_raw ~ normal(0, σ_s)`
  (signed, sum-to-zero). Now E[s_i] = 0 by construction, regardless of σ_s.
- Interpretation shifts from "literal delay" to "developmental offset
  around population mean" (kids with s_i < 0 are "ahead" — their
  effective log-age at calendar age t is larger).
- Matches Mike's intuition that the half-normal felt artificial: empirical
  age-of-first-word varies symmetrically around a population mean.
- Variant: `no_freq_slopes_si_signed` (job 25093875; 2h53m runtime).

**Mixing fully solved.**

| param | direct (v2) | reparam only | signed + reparam |
|---|---|---|---|
| σ_α Rhat / ESS | 1.80 / 6 | 1.07 / 62 | **1.00 / 889** ✓ |
| σ_ζ Rhat / ESS | 1.39 / 9 | 1.04 / 59 | **1.00 / 3250** ✓ |
| σ_s Rhat / ESS | 1.83 / 6 | 1.21 / 16 | **1.02 / 295** ✓ |
| δ Rhat / ESS | 1.91 / 6 | 1.28 / 12 | **1.00 / 6590** ✓ |
| π_α Rhat / ESS | 1.80 / 6 | 1.07 / 62 | **1.00 / 889** ✓ |

Chain wall-clock times also collapsed from 9–17h spread (direct) → ~10h
synchronous (reparam) → **2:03–2:30 synchronous (signed + reparam)**.

**Posterior shifts compared to half-normal.**

| param | direct (v2) | reparam only | signed + reparam |
|---|---|---|---|
| σ_α | 1.86 | 1.98 | **1.56 [1.33, 1.79]** |
| σ_ζ | 3.10 | 3.30 | **3.51 [3.14, 3.92]** |
| σ_s | 4.14 | 4.62 | **1.40 [0.88, 1.88]** |
| δ | 8.06 | 7.93 | **9.62 [9.47, 9.79]** |
| π_α | 0.92 | 0.93 | **0.894 [0.862, 0.919]** |
| ρ(ξ,ζ) | +0.35 | +0.29 | **+0.43 [+0.25, +0.59]** |
| κ_pop = 1+δ | 9.06 | 8.93 | **10.62** |

The half-normal model was inflating σ_s because all kids were forced
into a single one-sided distribution; once kids can be signed,
true per-kid onset spread is only ~1.4 mo SD. δ snaps back to near
M_best (κ_pop ≈ 10.6 vs M_best's 10.4). σ_α and σ_ζ near M_best values.

**LOO comparison.**

| model | elpd_loo | bad pareto-k | p_loo | Rhat |
|---|---:|---:|---:|---:|
| slopes_si_corr (LKJ+Tobit) | −36,982 | 202 ⚠ | 636 | 2.5 |
| slopes_si (half-normal) | −37,044 | 3 | 616 | 1.91 |
| **slopes_si_signed** | **−37,123** | **0** ✓ | 577 | **1.02** ✓ |
| demo_kappa (ζ alone) | −37,274 | 0 | 527 | 1.00 |
| si_only (α + s_i) | −37,482 | 2 | 568 | 1.01 |
| M_best (per-obs proj.) | ~−37,820 | — | 577 | 1.04 |

Signed-s_i ranks third on raw elpd but is the **only mixed-cleanly
high-elpd variant**. Half-normal beats it by 79 elpd but has Rhat 1.91 —
those point estimates were not trustworthy. The 697-elpd gain over
M_best per-obs projection is the real bottom line: **adding signed s_i
to M_best is a substantial and well-mixed improvement.**

**Substantive interpretation.**

The signed s_i posterior says per-kid developmental onsets vary by
~1.4 mo SD around population mean. That's modest — about ±2.8 mo for
2 SD. Combined with the (nonlinear) log transform: a kid 2 mo "late"
at calendar age 16 gets log((16-0-2)/19) = -0.169 (vs population
log(16/19) = -0.172), so the log-age effect is small at the
population edges but compounds in the tails.

Most importantly: the signed model **restores the canonical M_best
picture** (κ_pop ≈ 10.6, σ_α ≈ 1.6, σ_ζ ≈ 3.5, π_α ≈ 0.89) with
s_i as a small extra channel. The half-normal had pushed κ_pop down
to 9.1 — that was an artifact of bad parameterization, not a real
finding.

**Artifacts.**
- [`model/stan/log_irt_long_si_reparam.stan`](../model/stan/log_irt_long_si_reparam.stan): (σ_total, p_zeta) reparam only
- [`model/stan/log_irt_long_si_signed.stan`](../model/stan/log_irt_long_si_signed.stan): reparam + signed s_i (headline variant)
- Variants `no_freq_slopes_si_reparam`, `no_freq_slopes_si_signed` in [`helpers.R`](../model/R/helpers.R)
- Figure: [`figs/longitudinal/quantile_demo.png`](figs/longitudinal/quantile_demo.png) (6-panel; panel 6 is signed s_i)

> **Update (2026-05-23).** Sections 23–28 below back out the §22 conclusion.
> After scaling to I=500, signed s_i developed multi-mode posteriors that the
> I=50 pilot had concealed. We excised both `s` and `s_i` from the headline
> model. M_best is now `α + ζ + δ` only.

---

## 🟢 23. Excising `s` and `s_i` from the headline model (2026-05-22)

**TL;DR.** After §22, we tried to scale up the signed-s_i model to I=500. It
broke (multimodal posterior, three chains in different modes). We diagnosed
the failure as a non-smooth boundary in `fmax(t - s - s_i, 0.01)` plus an
unanchored `(s, δ)` ridge, neither of which the smaller pilots had exposed.
Backed out both `s` and `s_i` from the headline model: M_best is now
`α + ζ + δ` only, with `s` pinned tight at 0 (`s_prior_mean=0,
s_prior_sd=0.001` in `DEFAULT_PRIORS`) and `sigma_s_prior_sd=0.001` keeping
`s_i ≈ 0`.

**Why this took so long to surface.** Three separate things lined up at I=500
that didn't at I=50:

1. **(s, δ) ridge re-emerged.** During the s_i campaign we had pivoted
   `s_prior_mean` from 0.5 (historical) to 6 for signed-s_i interpretability
   ("kids with s_i < 0 are ahead of population, kids with s_i > 0 are
   behind"). With `s = 6`, `fmax(t − s − s_i, 0.01)` clamps the youngest
   ~25% of admins (those with age < 6 + s_i). Clamped admins no longer
   inform `s` from the likelihood side, weakening the data's pull. The
   (s, δ) ridge — flat by construction in the model — then has nothing
   anchoring it.

2. **Multimodality only appears at I=500.** Pilot fits at I=50 landed all
   chains in one mode by luck (Bayesian shrinkage was strong enough to
   smooth out the geometry). At I=500 we found **three modes**: σ_s ≈ 55
   (chain 1, all variance in s_i), σ_s ≈ 5 (chains 2+4, the pilot mode),
   σ_s ≈ 2.8 with ρ_xi_zeta = 0.999 (chain 3, LKJ boundary).

3. **The `fmax` floor is the structural problem.** Even with `s = 0.5`
   (historical), adding signed-`s_i ≥ 0` with σ_s ≈ 5 made kids with large
   positive s_i ride the floor individually. The May-16 si_reparam fit at
   `s = 0.5` already showed Rhat 1.28 on δ, ess 12 — the symptom was real
   even before the `s = 6` mistake.

**The fix.** Pin `s` tight at 0 globally, pin `s_i` off (`sigma_s_prior_sd =
0.001`). The (s, δ) ridge disappears by construction; the floor never
activates because `t − 0` is always positive for admins ≥ 12 mo.

**Affected files.**

- [`model/R/config.R`](../model/R/config.R) — `s_prior_mean = 0,
  s_prior_sd = 0.001` in `DEFAULT_PRIORS`.
- [`model/R/helpers.R`](../model/R/helpers.R) — `no_freq_slopes` variant
  comment updated to reflect the new architecture.

**Open thread.** The si_signed family fits in §21–22 are now archival.
Their elpd_loo numbers don't carry over to the new regime: the (s, δ)
freedom they had isn't in M_best anymore, so a direct comparison would
mix model classes.

---

## 🟢 24. EN M_best refit at I=500 (the multimodality discovery)

**Data.** EN longitudinal Wordbank WS, stratified to I=500 kids, J=671
items, A=1829 admins, N=1.1M obs.

**First attempt (broken).** `long_no_freq_slopes_si_signed` at I=500 with
the inherited `s_prior_mean=6, s_prior_sd=0.05` priors and σ_s free. All
four chains finished, but:

- 100% of transitions hit `max_treedepth=10`.
- σ_α Rhat = 2.94, ess = 5.
- σ_s posterior was multimodal: mean 16.9, 95% CI [2.70, 58.2]; per-chain
  medians 54.7 / 5.0 / 2.8 / 5.0.

This was the failure that motivated §23.

**Second attempt (M_best, headline).** `long_no_freq_slopes` with the
s-excised regime, cold start, 4 chains × iter=2000 warmup=1000 ×
threads=16, adapt_delta=0.95, max_treedepth=10.

| param | mean | 95% CI | ess_bulk | Rhat |
|---|---:|---:|---:|---:|
| σ_α | 1.81 | [1.69, 1.94] | 109 | 1.02 |
| σ_xi | 1.89 | [1.78, 2.01] | 109 | 1.02 |
| σ_ζ | 3.81 | [3.58, 4.07] | 218 | 1.01 |
| ρ(ξ,ζ) | **−0.09** | [−0.18, −0.01] | 154 | 1.03 |
| π_α | 0.920 | [0.910, 0.930] | 109 | 1.02 |
| δ | **10.31** | [10.25, 10.37] | 3948 | 1.000 |
| s | 0.0008 | [0.00002, 0.0023] | 3458 | 1.000 |

All chains finished in lockstep (~106 min each, 3% spread) — strong
single-mode evidence. Compare to the prior (broken) si_signed run where
chain 1 finished in 98 min and chains 2-4 took 9+ hr (the "racer vs
laggard" pattern that indicated multimodality).

**δ shifted up vs the s=0.5 historical era** (was 9.36 → now 10.31), as
expected: with `s` pinned at 0 instead of 0.5, the youngest admins'
log-age term is slightly larger in magnitude, and δ has to push harder
to fit the same data. The 10% bump in δ matches the analytical prediction.

**ρ(ξ, ζ) flipped sign** (was +0.35 historical → now −0.09). The bivariate
prior structure changed slightly when `s_i` was excised and `s` was
re-anchored; the new fit reports kid intercept and slope as essentially
uncorrelated.

**Disk-full crash during save_object.** First time the fit landed,
cmdstanr's `read_cmdstan_csv` (called internally by `save_object`) tried
to materialize the 35 GB `log_lik` array, fread spilled to /tmp which
filled, and the R session died before the .rds could be written. **No
output saved.** Lessons (added to skill files):

- cmdstanr's default per-session tempdir gets auto-cleaned on R exit, so
  if `save_object` crashes, the raw draws are also gone.
- Patched [`fit_variant_cmdstanr`](../model/R/helpers.R) to set
  `output_dir = fits/csvs_<tag>/` (persistent) and wrap `save_object` in
  `try()`. Now if it crashes, raw CSVs survive and
  [`sherlock/recover_from_csvs.R`](../sherlock/recover_from_csvs.R) can
  extract scalars + delta_j without the full materialize.
- Freed ~80 GB of disk on the VM (EN CSVs + bad-prior fits) before
  relaunch.

**Tag:** `long_no_freq_slopes` (this overwrites the May-3-era same-named
fit; the I=200 architecture-demo refit goes to
`long_no_freq_slopes_english_I200`).

---

## 🟢 25. NO M_best at I=500 (cold + warm-start)

**Bundle upgrade.** Earlier NO bundle was I=200 J=197 N=310K, sized for
pilots. Wordbank Norwegian has 1676 kids with ≥2 admins available
(median 6 admins/kid — more than EN's 3.7). Regenerated bundle at
I=500 J=674: **A=3222, N=2.06M** — ~1.85× more observations than EN at
the same I. See
[`fits/long_subset_data_nor.rds`](../fits/long_subset_data_nor.rds).

**Cold-start fit.** Same config as EN (iter=2000, warmup=1000, threads=16,
adapt_delta=0.95). All chains finished in lockstep (8305-8754 sec, 5%
spread). But σ_α / σ_xi / π_α showed Rhat = 1.23 and ess = 12 — much
worse than EN's Rhat 1.02 / ess 109. δ and σ_ζ were fine (Rhat 1.005).

**Warm-start refit.** Used STAN_INIT_FROM with posterior medians from the
cold-start as initial values (jittered per chain). Same iter/warmup;
no change to treedepth or adapt_delta. Result:

| param | mean | 95% CI | ess | Rhat |
|---|---:|---:|---:|---:|
| σ_α | 2.05 | [1.93, 2.18] | 29 | **1.11** |
| σ_ζ | 4.79 | [4.49, 5.13] | 102 | 1.03 |
| ρ(ξ,ζ) | −0.13 | [−0.21, −0.04] | 89 | 1.03 |
| π_α | **0.936** | [0.929, 0.944] | 29 | 1.11 |
| δ | **11.47** | [11.40, 11.53] | 1380 | 1.005 |

σ_α / π_α cluster has Rhat 1.11 (improved from 1.23 cold-start) but still
above the 1.05 threshold. **Headline numbers stable** (π_α = 0.94 is the
key replication finding); only the posterior width on σ_α / π_α is
imprecise. Open question: more iterations might resolve it, or it's a
slow-mixing ridge particular to NO's denser longitudinal data.

**Same disk-full incident pattern.** First save_object attempt crashed.
Recovered scalars and delta_j from persistent CSVs via
`recover_from_csvs.R`. Second attempt with disk freed (deleted bad-prior
.rds + old si_signed remnants) succeeded.

**Tag:** `long_no_freq_slopes_norwegian`.

---

## 🟢 26. IO + Peekbank refits with the cleaned priors

**Motivation.** The earlier IO/proc fits (May 3–4 era) had been done with
`s_prior_mean=0.5, s_prior_sd=0.05` (the historical pin near zero —
*not* corrupted by the s=6 disaster). They were substantively correct
but used the pre-cleanup Stan code (β_c, λ_j still in the linear
predictor, even if pinned off). For consistency with the new headline
regime, refit all six.

**Variant list.**

1. `io_no_freq_slopes` — BabyView (I=20 head-mounted video data)
2. `io_no_freq_slopes_seedlings` — SEEDLingS LENA (I=44)
3. `io_comp_no_freq_slopes_seedlings` — + comprehension channel
4. `io_std_no_freq_slopes_seedlings` — + standardized test channel
5. `io_comp_std_no_freq_slopes_seedlings` — + both
6. `long_proc_no_freq_slopes` — Stanford-linked Peekbank LWL (I=62)

**Queued via [`gcp/queue_io_proc.sh`](../gcp/queue_io_proc.sh)** after the
EN fit landed. Each fit ~30-60 min (small bundles).

**Results — all clean:**

| variant | δ | σ_α | π_α | max Rhat | min ess |
|---|---:|---:|---:|---:|---:|
| io_no_freq_slopes (BabyView) | 6.42 [5.98, 6.87] | 1.13 [0.82, 1.56] | 0.83 [0.66, 0.93] | 1.007 | 844 |
| io_no_freq_slopes_seedlings | 8.19 [7.82, 8.57] | 1.39 [1.12, 1.74] | 0.94 [0.89, 0.97] | 1.003 | 710 |
| io_comp_no_freq_slopes_seedlings | 8.01 | 1.39 | 0.938 | 1.012 | 397 |
| io_std_no_freq_slopes_seedlings | 3.97 | 1.39 | 0.885 | 1.008 | 661 |
| io_comp_std_no_freq_slopes_seedlings | 8.01 | 1.39 | 0.939 | 1.005 | 510 |
| long_proc_no_freq_slopes (Peekbank) | 2.51 | 1.67 | 0.904 | 1.002 | 1506 |

**π_α landing 0.83–0.94 across all six datasets** (different N, different
input channels, different ages). The "efficiency dominates kid-level
intercept variance" finding is robust.

**Peekbank-specific extras.** Extracted γ_rt, μ_rt, μ_rtslope, σ_rtslope,
σ_lwl, and the three pairwise correlations (ρ_alpha_zeta,
ρ_alpha_rtslope, ρ_zeta_rtslope) into
`long_proc_no_freq_slopes.draws_full.rds`. Headline:
- γ_rt = **0.084** [0.044, 0.125] — strictly positive, confirming the
  level-coupling between log_α and log_rt-intercept.
- ρ(ζ, rtslope) = **+0.05** [−0.26, +0.34] — vocab acceleration and RT
  maturation are uncoupled.
- **Reframing**: "one clock for the level, separate clocks for the
  maturation rates." Replaces the earlier "two clocks, not one" framing
  which conflated levels and slopes.

---

## 🟢 27. Cross-sectional empirical via `bundle$df` + GAMLSS BEINF

**Two methodology bugs found and fixed** when building the new quantile
plots.

**Bug A: long_items.rds has no admin_id.** Multiple admins for the same
kid at the same age appeared as repeated rows (no way to tell them apart).
`group_by(child_id, age) %>% summarise(vocab = sum(produces))` then
*summed produces across admins*. Some kids had `n_items` = 2007 = 3 × 669
items — three separate admins collapsed. Vocab counts inflated beyond J.

**Fix.** Use the bundle's `$df` slot instead. It carries `admin_key`
which uniquely identifies an admin. Helper
[`build_xsec_empirical`](../model/R/empirical_xsec_helper.R) groups by
`(child_id, age, admin_key)` and then randomly samples one admin per
child for the cross-sectional reduction. Bonus discovery: ~3% of bundle
df rows are exact duplicates (same admin_key, same item, same produces);
`distinct(admin_key, item, .keep_all=TRUE)` handles that.

**Bug B: `quantregGrowth::gcrq()` silently breaks in a wrapper.** The
package's `ps(age, lambda = X)` term reaches back into the calling
environment to resolve `lambda`. When called from inside a function, this
produced "attempt to set an attribute on NULL" deep in gcrq internals
that `tryCatch` swallowed (returning NULL silently). Spent ~30 min
chasing this. Switched the empirical quantile smoother to **GAMLSS**
with `BEINF` family (beta inflated at 0 and 1), `pbm(age, lambda=10000)`
for the mean and `pb(age)` for the variance, per the MB-CDI manual
demo recipe (Mike's `wordbank/demo-vocab/gamlss_demo.R`).

`pbm`/`pb` are well-behaved in wrapper functions; `centiles.pred()`
needs the data exposed via a global symbol (workaround in the helper).
With this in place, the empirical quantile fans on the side-by-side
plots are smooth and stable.

---

## 🟢 28. Plot suite for the slide deck (2026-05-23)

The slide deck now uses the following figures and tables. Each is
generated by a single script reading from `fits/summaries/` and (where
needed) the bundle. Provenance map in [`journal/PROVENANCE.md`](PROVENANCE.md).

**Vocab-space quantile fans (model vs empirical).**
- [`m_best_quantile_I500.png`](figs/longitudinal/m_best_quantile_I500.png)
  — EN single panel (`quantile_demo_mbest_I500.R`)
- [`m_best_quantile_NO.png`](figs/longitudinal/m_best_quantile_NO.png) —
  NO single panel (`quantile_demo_mbest_NO.R`)
- [`m_best_quantile_EN_NO.png`](figs/longitudinal/m_best_quantile_EN_NO.png)
  — EN + NO side-by-side, bundle-internal x-sec
  (`quantile_demo_mbest_EN_NO.R`)
- [`m_best_quantile_EN_NO_wordbank.png`](figs/longitudinal/m_best_quantile_EN_NO_wordbank.png)
  — EN + NO side-by-side, wordbank-wide x-sec (slide 20 in the deck;
  `quantile_demo_mbest_EN_NO_wordbank.R`)
- [`m_best_quantile_io_proc.png`](figs/longitudinal/m_best_quantile_io_proc.png)
  — BabyView | SEEDLingS | Peekbank 3-panel
  (`quantile_demo_io_proc.R`). LOESS empirical median in lieu of full
  fan because N is too small (20/44/62) for stable per-quantile estimates.

**Architecture build-up (4-panel comparisons).**
- [`quantile_demo_4panel_I200.png`](figs/longitudinal/quantile_demo_4panel_I200.png)
  — `pure → +α → +κ → M_best`, vocab-space, English I=200
  (`quantile_demo_4panel_I200.R`). Slide 18.
- [`theta_spaghetti_4panel_I200.png`](figs/longitudinal/theta_spaghetti_4panel_I200.png)
  — same build but in latent-θ space
  (`theta_spaghetti_4panel_I200.R`). Slide 19.

**Input/processing channel plots (IO + Peekbank).**
- [`m_best_input_quartile_io.png`](figs/longitudinal/m_best_input_quartile_io.png)
  — BabyView + SEEDLingS; kids binned by their measured log_r quartile;
  model-predicted trajectory per quartile (`quantile_demo_io_input.R`).
  Slide 29.
- [`m_best_rt_quartile_proc.png`](figs/longitudinal/m_best_rt_quartile_proc.png)
  — Stanford Peekbank; kids binned by their age-adjusted RT intercept
  quartile (`quantile_demo_proc_rt.R`). Slide 31.

**Exposure-to-learn (per-word view).**
- [`exposure_to_learn_EN.png`](figs/longitudinal/exposure_to_learn_EN.png)
  — for each word, predicted age of 50% production and cumulative
  exposures-of-that-word at that age, coloured by lexical class with
  per-class lm fits (`exposure_to_learn.R`). Slide 21.

**Parameter table.**
- [`journal/results/param_table.csv`](param_table.csv) + `.md`, plus the .xlsx
  Mike maintains for the slide (`param_table.R`). Slides 22, 32.

**Supporting infrastructure.**
- [`model/R/empirical_xsec_helper.R`](../model/R/empirical_xsec_helper.R)
  — shared `build_xsec_empirical` + `fit_xsec_quantile_fan` used by all
  the model-vs-data plots.
- [`sherlock/recover_from_csvs.R`](../sherlock/recover_from_csvs.R) —
  scalar + delta_j recovery from persistent cmdstanr CSV output when
  `save_object` crashes.

---

## 🟢 29. glmer model-ladder across longitudinal CDI samples (2026-05-27)

Self-contained frequentist companion to the Bayesian M_best work, in
its own project-root directory [`glmer_ladder/`](../glmer_ladder/) (see
its [README](../glmer_ladder/README.md)). The point: make the §1
("what is the best model for vocabulary growth?") claims with plain
AIC/BIC on `glmer`, on as much longitudinal data as Wordbank has, with
*no* Bayesian machinery and *no* σ_r decomposition (those belong to the
input-share section). This was motivated by §0 of the Kachergis
re-read: M_best is exactly
`glmer(produces ~ 1 + log_age + (1 + log_age | child) + (1 | word),
family = binomial)` + the external σ_r pin (verified earlier: every
glmer point estimate inside the Stan 95% CrI; implied π_α = 0.922 vs
Stan 0.920).

**The ladder (7 nested models per language).** `log_age = log(t/a0)`,
`age_c = t − a0`, `a0` = median admin age. IRT reading:
`logit P = θ_i(t) − δ_j`, δ_j = −(word RE).

| Model | glmer formula | θ_i(t) |
|---|---|---|
| A     | `~ offset(log_age) + (1\|item)` | β₀ + log(t/a₀) (κ≡1) |
| B_log | `~ 1 + log_age + (1\|item)` | β₀ + κ·log(t/a₀) |
| B_lin | `~ 1 + age_c + (1\|item)` | β₀ + β₁·(t−a₀) |
| C_log | `+ (1\|child)` | + ξ_i (random intercept) |
| C_lin | `+ (1\|child)` | + ξ_i |
| D_log | `(1 + log_age\|child)` | β₀ + ξ_i + (κ+ζ_i)·log(t/a₀) = M_best |
| D_lin | `(1 + age_c\|child)` | β₀ + ξ_i + (β₁+ζ_i)·(t−a₀) |

Four design choices, one clean ΔAIC each: A→B (free κ vs unit
accumulator), B_lin↔B_log (exponential vs power-law growth), B→C
(per-kid intercept), C→D (per-kid slope = "is σ_ζ > 0 needed?").

**Data.** Wordbank survey ([`00_survey_languages.R`](../glmer_ladder/00_survey_languages.R)
→ [`fits/glmer_ladder/00_language_survey.csv`](glmer_ladder/00_language_survey.csv))
kept languages with ≥100 kids with ≥2 admins (any form). WG + WS
combined at the item level, production only. 7 languages qualified:
English (American) 1840 kids, Norwegian 1676, Finnish 236, French
(Quebecois) 179, Japanese 178, Spanish (Mexican) 119, French (French)
111. Spanish-MX later dropped from figures (WS-only, narrow 17–30 mo
window → degenerate D fits, σ_slope blew to 43).

**Compute.** 49 cells (7 langs × 7 models) as a Sherlock SLURM array
([`sherlock/glmer_ladder.slurm`](../sherlock/glmer_ladder.slurm), 8
cpus × 64 GB × 12 hr). All `nAGQ=0`. D_log on the big languages is the
bottleneck: EN D_log 10.2 hr (1840 kids, 3.3M obs), NO D_log 6.8 hr
(1676 kids, 4.4M obs); A/B/C cells finish in seconds-to-minutes. glmer
is single-threaded for the IRLS but RcppEigen/BLAS auto-threads the
Cholesky updates (~4.5 cores even at `--cpus-per-task=1`); explicit
8-core pinning did not buy a real speedup, and re-fits are byte-identical
(deterministic). Per-fit RDS + per-kid BLUP CSV (`ranef_*.csv`) saved
for downstream demographic analysis.

**Findings (consistent across all comparable languages).**
- A → B_log: free κ beats the unit accumulator by a huge AIC margin
  (NO: ~940k). κ̂ lands 8.6–12.7 across languages (all ≫ 1).
- B_lin vs B_log: **log wins everywhere** (EN ΔAIC = 585 at matched df,
  N=1.1M). But the two are visually near-identical over the CDI age
  window — log(t) and t are near-affine across a ~2:1 age ratio, so the
  difference is fine-tail-structure, not gross shape. Honest framing:
  you need ~10⁶ observations to distinguish exponential from power-law
  growth over 12–30 months. Prior work using either parameterization
  wasn't making a detectable fit error, just an interpretive one
  (constant-rate accumulation vs efficiency gain).
- B → C: per-kid intercept is the single biggest rung (NO: ~2.2M AIC).
- C → D: per-kid slope adds another large chunk (NO: ~115k). σ_ζ > 0
  is real and needed in every language.

**Pipeline.** `00_survey` → `01_extract_{one,all}` →
`02_fit_one` (Sherlock array) → `03_aggregate` (ΔAIC table + figure) →
`04a_simulate` (BLUP-bootstrap predictions, slow, → `sim_cache.rds`) →
`04b_plot` (cache → figures, ~7 s; iterate here). The 04 split keeps
the 500-kid × 42-fit bootstrap out of the plot-iteration loop.

**Prediction figures** ([`figs/glmer_ladder/`](figs/glmer_ladder/)).
Per (lang, model): bootstrap 500 kids from the fit's *BLUP* distribution
(not MVN(0,Σ̂) — the unshrunken parametric draws produce extreme
intercept/slope combos absent from the data and blow up the upper
quantiles at thin-data ages), compute each kid's `Σ_j inv_logit(η_ij)`
over the main form's items, take 10/25/50/75/90 quantiles. Empirical
shown as per-kid spaghetti, both restricted to the largest form per
language (so the vocab ceiling matches; e.g. Finnish WS=111 not the
201-item WG+WS union).
- `main.png` — 4 well-powered langs (EN, NO, FR-CA, JA) × the log-only
  conceptual ladder (A→B→C→D). Main text.
- `supp_log.png` — 6 langs × log ladder.
- `mega.png` — full 6 langs × 7 models (lin + log).
- `deltaAIC.png` — bar/lollipop ΔAIC summary (`03_aggregate.R`).

Visual signatures: A under-fits; B's median hugs the population mean
(item REs + κ do most of the shape work); C gives parallel quantile
fans (baseline variance); D's fans **open with age** — the σ_ζ
signature.

---

## 🟢 30. Pooled IO κ-deflation diagnostic — the delta prior was the culprit (2026-06-02)

The pooled hierarchical IO model
([`log_irt_io_pooled.stan`](../model/stan/log_irt_io_pooled.stan), fit
via [`fit_io_pooled.R`](../model/scripts/fit_io_pooled.R)) had been
reporting `kappa_pop = 6.42` and wildly heterogeneous `kappa_study`:
**3.4** (BabyView), 6.6 (SEEDLingS), 8.2 (AM2018), 7.5 (FMW2013). That
implied either a real cross-study population difference (especially
BabyView) or a model artifact. Per-study spaghetti looked healthy with
BabyView reaching ~600 items / proportion 0.75+ by 25–30 mo, suggesting
the data wasn't the problem. A systematic diagnostic chain identified
the cause as a **misspecified default prior on `delta`**.

### The chain

1. **glmer C_log per IO dataset** ([`glmer_io_datasets.R`](../model/scripts/glmer_io_datasets.R)):
   κ ∈ [9.6, 11.7] across all four studies — homogeneous, matching
   longitudinal Wordbank's κ ≈ 11.3.
2. **glmer D_log per IO dataset** ([`glmer_io_datasets_Dlog.R`](../model/scripts/glmer_io_datasets_Dlog.R)) —
   the proper apples-to-apples comparison with random slopes — κ ∈
   [10.1, 10.85], same answer.
3. **Hypotheses ruled out**:
   - λ_j is pinned at 1 in no_freq_slopes (σ_λ = 0.001), so the
     multiplicative λ-slope decomposition isn't absorbing slope.
   - δ_j anchor relaxation
     ([`fit_io_pooled_unanchored.R`](../model/scripts/fit_io_pooled_unanchored.R)):
     refit with anchor SD = 5 for all items gave identical kappa_pop
     and kappa_study. Anchor wasn't deflating slope.
   - Input-channel age confound
     ([`plot_io_input_by_age.R`](../model/scripts/plot_io_input_by_age.R)):
     within-study age × log_r_obs correlations were all near zero
     (BabyView +0.08, SEEDLingS −0.08, AM2018 +0.06, FMW2013 NA).
     Input channel isn't pulling age-related variance into ξ.
4. **The smoking gun**: extracting per-kid Stan slope posterior
   medians (slope_i = 1 + δ + study_δ + ζ_i) and averaging across
   kids gave **9.3, 10.0, 10.6, 10.6** per study — matching glmer.
   The model was *correctly fitting* per-kid trajectories; only the
   `kappa_study` summary was misleading.
5. **The mechanism**: `zeta_i` posteriors were averaging **+2.5 to
   +5.9 per study** (systematically positive), violating their prior
   `N(0, σ_ζ)`. The model was compensating for a shrunken `delta`.
6. **The cause**: `DEFAULT_PRIORS$delta_prior = N(0, 0.5)`. This
   prior was set for the cross-sectional reference fit. At full EN
   Wordbank longitudinal (I=500, N=1.1M obs), the data overwhelms
   it (`delta = 10.3`). At pooled IO (I=183, N=404k), the data is
   strong but not strong enough — the prior wins on delta, and zeta
   absorbs the shift.

### The fix

[`fit_io_pooled_widedelta.R`](../model/scripts/fit_io_pooled_widedelta.R)
overrides to `delta_prior = N(0, 10)` (essentially uninformative over
the plausible κ range). Saved as `fits/io_pooled_widedelta.rds`. The
result:

| param           | anchored (old) | wide-delta (corrected) |
|-----------------|----------------|------------------------|
| delta           | 5.40           | **9.63**               |
| kappa_pop       | 6.42           | **10.62**              |
| kappa_study[BV] | 3.40           | **10.46**              |
| kappa_study[SS] | 6.59           | **10.50**              |
| kappa_study[AM] | 8.15           | **10.79**              |
| kappa_study[FMW]| 7.48           | **10.74**              |
| sigma_zeta      | 5.22           | **4.00**               |
| sigma_alpha     | 2.16           | 2.14                   |
| sigma_r         | 0.36           | 0.36                   |
| pi_alpha        | 0.972          | 0.972                  |
| Rhat            | 1.01–1.07      | 1.00–1.01              |

All four IO studies are now homogeneous at κ ≈ 10.5–10.8 (matching
longitudinal). σ_zeta shrunk because zeta no longer needs to carry
the +3 to +6 mean shift. The **intercept partition (`π_α`, `σ_r`,
`σ_α`) is unchanged** — that was correctly identified all along, so
the input-uptake variance partition story stands as previously
characterized.

Gamma variants were similarly refit with widened delta as
[`fit_io_pooled_gamma_widedelta.R`](../model/scripts/fit_io_pooled_gamma_widedelta.R)
→ `fits/io_pooled_gamma_widedelta_{add,mult}.rds`.

### A secondary finding: the multiplicative parameterization is fragile

The wide-delta refit produced a sharp, scientifically interesting
asymmetry between the two γ parameterizations:

|                          | γ-add (wide-delta) | γ-mult (wide-delta) |
|--------------------------|---------------------|----------------------|
| `gamma` Rhat / ess_bulk  | 1.01 / 424          | **1.05 / 68.6**      |
| `delta` Rhat / ess_bulk  | 1.01 / 609          | **1.12 / 515**       |
| `pi_alpha` Rhat          | 1.00                | **1.13**             |
| `sigma_r` ess_bulk       | 1734                | **50**               |
| `sigma_alpha` ess_bulk   | 910                 | **30**               |
| `sigma_zeta` ess_bulk    | 1405                | **31**               |
| `study_input_mean[2,4]`  | clean               | **ess 21–22, Rhat 1.12** |

The multiplicative form is `slope_i = (1 + δ + study_δ + ζ_i)·(1 + γ·log_r_dev_i)`,
so the joint effect of input on slope flows through `γ·A` (where
`A ≈ 1 + δ ≈ κ_pop`). γ and A are jointly identified ONLY via their
PRODUCT — there's a ridge in the posterior along `γ·A = constant`. The
**tight default delta prior was implicitly pinning A** (around 6.4),
which collapsed the ridge to a point and made γ_mult cleanly
identifiable. With wide delta letting A roam 9–11, the ridge stretches
and HMC can't traverse it cleanly.

The additive form `slope_i = (1 + δ + study_δ) + γ·log_r_dev_i + ζ_i`
has no such ridge — γ_add is identified directly as the slope-shift-
per-input. Its posterior is healthy under either prior choice.

**Methodological takeaway:** the additive parameterization is the
robust canonical γ form. The multiplicative form is interesting
conceptually (efficiency × input synergy / "Matthew on top of Matthew")
but is not statistically tractable without an informative prior on the
scale parameter. For analyses that depend on γ, use additive; treat
multiplicative as a sensitivity check only when paired with a
regularized prior on `delta`.

### Reproducibility note

The original `io_pooled.rds` / `io_pooled_gamma_{add,mult}.rds` are
preserved as the as-built reference. Going forward, the
`*_widedelta.rds` files are the production baseline for any analysis
or figure that depends on `delta` / `kappa_pop` / `kappa_study`. The
DEFAULT_PRIORS comment in `model/R/config.R` flags the gotcha for
future users.

---

## 🟢 31. Cross-sectional demographic decomposition: sex & maternal ed across many languages (2026-06-09)

**Motivation.** The longitudinal demographic analysis (paper §"Efficiency
and acceleration relate to separate demographic predictors") only has
maternal ed for ~3 languages (after the by-study split: Marchman + Norwegian,
~2) and sex for ~4. Wordbank has *no* further longitudinal CDI data with
maternal ed (surveyed: Danish has 6,112 kids but **0** with ≥2 admins; same
for German, Italian, etc. — the big norming samples are cross-sectional).
Strategy B: recover the efficiency-vs-acceleration split from **cross-sectional**
data via the population predictor×age interaction, expanding to ~13 languages
(maternal ed) and ~30 (sex), giving a parallel two-axis design (paper finding:
**sex → efficiency**, **maternal ed → acceleration**).

**Model.** Per language, one admin per child, item-level Rasch GLMM:
`produces ~ predictor * log(age/a0) + (1|item) + (1|child)`, `glmer`, `nAGQ=0`,
`a0 = median age`. `predictor`-main = effect on **efficiency** (intercept);
`predictor:log_age` = effect on **acceleration** (slope). Monolingual-TD =
exclude `dataset_origin_name ~ "Bilingual"` + clinical (`Edgin`, `Byers`);
**not** `is_norming` (which is study-membership, stricter than mono-TD — it
drops ~half of monolingual Norwegian). Québec French excluded (bilingual);
English (British) excluded (TEDS twins, short form).

**⚠️ Bug others should know about.** Linking item data to the sampled admin
**by `child_id` silently conflates a longitudinal child's multiple admins**
(item rows summed/duplicated across admins, all mislabeled with one age →
sumscores up to 8× form size; models include the extra rows). **Fix: link by
`data_id` (the admin).** Symptom: Norwegian scatter proportions capped at
~0.25; `max items/admin` ≫ form size. Cross-sectional-only languages (Danish)
are unaffected; heavily-longitudinal ones (Norwegian) were materially biased.

**Validation (Marchman + Norwegian, where we have both methods),** raw
log(age/a0) so coefficients match the longitudinal raw-BLUP regressions
(regress raw ξ_i, ζ_i on scale(matEd)):

| | x-sec eff | long eff | x-sec acc | long acc |
|---|--:|--:|--:|--:|
| Marchman | +0.29 | +0.26 | +0.66 | +0.41 |
| Norwegian | +0.12 | +0.08 | +0.52 | +0.22 |

**→ Efficiency channel validates (x-sec ≈ long); acceleration is
systematically inflated ~1.5–2.3× cross-sectionally** (sign/order right, CIs
overlap because longitudinal acceleration is noisy). Methodological reading:
the predictor×age interaction over-attributes to slope (cf. SI Fig 1 — per-child
slope variance isn't cleanly identified cross-sectionally). **Implication:**
the **sex → efficiency** cross-linguistic analysis is on solid ground;
maternal-ed *acceleration* loadings are directional/upper-bound.
NB: z-scoring ξ and ζ *separately* (sd ζ ≫ sd ξ) makes the longitudinal effect
look efficiency-dominant — an artifact; use raw BLUP units to compare.

**Maternal-ed results (13 languages, corrected, std log-age, per SD matEd).**
Real cross-national structure in *how* SES loads:
efficiency-only (German +0.30, Latvian +0.23, Portuguese +0.11);
acceleration-only (Norwegian +0.21, Spanish-Eur +0.14);
both (English +0.18/+0.36, Mandarin-Tw, Spanish-Arg); null (Danish, Czech,
Spanish-Mex). Anomalies to scrutinize: French-French acc = **−0.28**,
Spanish-Eur/Mex eff < 0.

**Sex result (the validated, headline channel).** Female **efficiency**
advantage in 26/31 languages; meta −0.52 [−0.60,−0.44], ~0 on acceleration.
Matches longitudinal closely: meta −0.52 (x-sec) vs −0.67 (long, k=4);
per-language Norwegian −0.86 (x-sec) vs −0.89 (long). MatEd meta: efficiency
+0.10 vs +0.14 (long); acceleration +0.28 both, but long k=2 (weak check) and
x-sec acceleration is the inflated channel. Spanish/French matEd anomalies =
skewed/ill-mapped education distributions (e.g. Spanish-Eur ~78% high-ed →
unstable efficiency), not data errors; sex (balanced) unaffected.

**Status / reproducibility.** Promoted from `/tmp` to a committed, reproducible
pipeline: [`studies/cross_sectional_demographics/`](../studies/cross_sectional_demographics/)
(`00_build.R` + `cross-sectional_demographics.qmd` + committed `cache/fits.rds`,
`cache/scatter.rds`; per-language frames/fits gitignored + regenerable). The
notebook produces the scatter data-checks, a cross-sectional forest+meta figure
(parallels `fig-demographics`), a combined cross-sectional+longitudinal figure
(paper candidate), and anomaly diagnostics. Wordbank pulls (not glmer) are the
bottleneck; Sherlock not used (compute nodes lack internet for `wordbankr`).

**Update 2026-06-10 — uncap the per-language subsample.** Building the full
Table 1 dataset inventory exposed a "wall of 1,200s" in the cross-sectional Ns.
Verified NOT a collation bug: `00_build.R` capped each language at `n_sub=1200`
children (glmer tractability), and exactly the 17 languages with >1,200 eligible
kids pin at the cap (all sub-cap Ns match the archive to the child, checked via a
full `get_administration_data` pull with the same eligibility filter). Decision
(MCF): **uncap and refit** so Table 1 reports true archive Ns (`n_sub` → `Inf`;
EN 8,685 kids ≈5M rows, NO 7,358; nAGQ=0 bobyqa). Frames + fits cleared for the
17 capped slugs; the 14 sub-cap caches stay valid (cap never bound → identical
frames). Refit running (`logs/xsec_uncapped.log`); on completion: rebuild
`table1_datasets.csv`, re-render Fig 2 composite + Table 1, compare meta estimates
capped vs uncapped (expect tighter CIs, same signs, k unchanged 31/17).

**Update 2026-06-11 — refit complete (`logs/xsec_uncapped.log` EXIT=0, 48 fits,
58,467 kids in `scatter.rds`).** Prediction held: same signs, k unchanged (31 sex /
17 matEd), CIs tighter. Total cross-sectional N 42,971 → 95,781; per-language Ns now
match the archive (EN 8,685, NO 7,358, Danish 6,112, …). Meta capped → uncapped:

| predictor × component | β capped | β uncapped | CI width capped | CI width uncapped |
|---|--:|--:|--:|--:|
| sex × efficiency | 0.52 | 0.51 | 0.16 | 0.14 |
| sex × acceleration | 0.25 | 0.33 | 0.29 | 0.21 |
| matEd × efficiency | 0.10 | 0.10 | 0.13 | 0.11 |
| matEd × acceleration | 0.28 | 0.31 | 0.43 | 0.36 |

(The two acceleration estimates move up modestly — the noisier, inflated channel
per the §31 validation — but the qualitative story is unchanged: **sex → efficiency,
matEd → acceleration**.) `cache/fits.rds` + `cache/scatter.rds` regenerated;
`paper/cache/table1_datasets.csv` rebuilt off the uncapped frames. Remaining
reorg/paper-integration (move `cross_sectional_demographics/` → `studies/`, fix the
2 paper paths, drop the "≤1,200" caption clause) goes via PR — see entry 35.

---

## 🟢 32. Input on the acceleration channel: the D′ confound → use observed IO (2026-06-09)

**Question.** Does language input predict *acceleration* (the κ slope), not just
efficiency (the ξ intercept)? We fit D′ = D + an input→slope coupling `gamma_in`,
on EN and NO longitudinal (`long_no_freq_slopes_dprime`, GCP sm2-fit-01/02, 2000/1000×4).

**Finding — D′'s `gamma_in` is confounded and uninterpretable with *imputed* input.**
With imputed input, `log_r_dev ∝ (ξ − μ_r)`, so `gamma_in = Cov(ξ,κ)/σ_r²` is just the
**intercept–slope coupling** (= D's free ρ_ξζ = −0.137; same Cov(ξ,κ) ≈ −1.2). That
coupling is negative (ceiling / fan-closing) and, since the intercept is ~92% efficiency,
reflects **efficiency**, not input. Imputation can't separate input- from efficiency-driven
slope coupling (both ∝ ξ). EN D′ `gamma_in = −4.26` is this artifact. **Observed** input
(IO pooled) gives the real, **positive** input→slope (γ = +2.1 to +3.4); proc, anchored by
observed LENA in 2/3 datasets, recovers **+0.8** (entry 33), confirming the de-confounding.

**Decisions.** Drop D′; keep D for the intercept share π_α; use **observed IO** for the
slope-input story (Fig 3). GCP stopped.

**Fig 3 input-share inventory (intercept channel).**

| source | input share (1−π_α) | π_α | rhat | status |
|---|---|---|---|---|
| io_pooled_widedelta (OBSERVED) | **2.8%** [2.0, 3.8] | 0.972 | 1.003 | local ✓ |
| EN D imputed (`long_no_freq_slopes`) | 7.7% | 0.923 | 1.09 | local ✓ |
| NO D imputed (`long_no_freq_slopes_norwegian`) | 3.9% | 0.961 | 1.09 | local ✓ |

Convergent: input is a **small** share of intercept variance either way (observed 2.8% vs
imputed 3.9–7.7%). Caveat: imputed D σ_α/π_α rhat ≈ 1.09 (mild; IO clean at 1.003).

## 🟢 33. Processing (LWL reaction-time) regression ladder `proc_dp` D′0–D′3 (2026-06-09)

**Goal.** Add the processing channel as a regression on D′: does processing speed predict
efficiency (ξ) and/or acceleration (κ) beyond input?

**Model** ([`model/stan/log_irt_long_proc_dp.stan`](../model/stan/log_irt_long_proc_dp.stan)),
regression (not indicator) form: `ξ_i = μ_r + σ_r·z_r + β_ξ·rt0 + log_α`;
`κ_i = (1+δ) + γ_in·σ_r·z_r + β_k0·rt0 + β_k1·rt1 + ζ`, with rt0/rt1 the per-child latent
RT level/slope measured by LWL, observed LENA (`z_lena`), σ_r and σ_lena pinned, and the
residuals (log_α, ζ) independent of input & RT → clean input/processing/residual partition.
Ladder via prior-SD toggles: D′0 {γ_in}, D′1 +β_ξ, D′2 +β_k0, D′3 +β_k1.

**Data** (`model/scripts/prepare_proc_dp_bundle.R`): 3 datasets linked via peekbankr 2026.1
lab IDs ↔ Stanford item-level CDI — AM2018 (67 kids, observed LENA), FM2012 (120, imputed),
FMW2013 (42, observed LENA); I=226, N=116,728, N_lwl=952, V=97. ≤30-mo cap, n_trials_rt≥5,
log-RT winsorized. (fernald_totlot/Fernald 2006 dropped: no item-level CDI.)

**Final ladder** (Sherlock 28678043–46, 1000+1000×4, 96G; 0 divergences, rhat ≤ 1.06, LOO valid):

| rung | β_ξ (rt0→ξ) | β_k0 (rt0→κ) | β_k1 (rt1→κ) | γ_in | ΔLOO vs best |
|---|---|---|---|---|---|
| D′0 input-only | — | — | — | +0.82 [−0.31,1.99] | −1.2 (0.6) |
| **D′1 +rt0→ξ** | **−1.88 [−3.01,−0.72]** | — | — | +0.75 | **best** |
| D′2 +rt0→κ | −1.93 | −0.26 [−1.76,1.32] | — | +0.75 | −0.6 (0.5) |
| D′3 +rt1→κ | −1.84 | −0.35 | −0.24 [−1.71,1.32] | +0.71 | −1.1 (0.5) |

**Conclusions.** (1) Processing → **efficiency** is real: β_ξ ≈ −1.9, CI excludes 0, stable
across rungs; D′1 beats input-only by 1.2±0.6 elpd. (2) Processing does **not** predict
acceleration — both κ rungs null. (3) γ_in stays + (de-confounded, consistent with IO).
(4) **ξ-variance partition (D′1): input 10.9% [9.3,12.6], processing 3.1% [0.4,7.3],
residual 86.0%.** (5) σ_ζ=3.7 acceleration heterogeneity unexplained. **Selected: D′1.**
Fixes for the record: init `s=0.01` (not 0, `<lower=0>` boundary); pin σ_lambda=0.001
(no-init bernoulli-NaN); loo(cores=1) + 96G (24G OOM'd at LOO).

## 🟢 34. fig-efficiency: validate `delta_j` against production, not frequency (2026-06-09)

`fig-efficiency` / `fig4_exposure.rds` looked broken (per-word `delta_j` seemed misaligned),
nearly triggering a re-fit. The fit was **fine**: `cor(delta_j, data production rate) = −0.974`
(mommy/ball easy, in/if/would hard). The real bug was `build_cache.R`'s sanity guard testing
`delta_j` vs **frequency** (`cor < −0.2`) — but for CDI words frequency ⊥ difficulty
(high-freq function words are late-learned, cor ≈ 0), so it **false-alarmed on a good fit**.
Fix: guard now checks `delta_j` vs the data's per-item production rate. Rebuilt
`fig4_exposure.rds` (book ≈13k exposures @16mo, country ≈683 @36mo). No re-fit; GCP stayed off.
Lesson: validate `delta_j` against production, not frequency.

(NB: this is the *second* entry numbered 34; the inventory and entry 35 refer to the
io-imputed NO refit below, not this fig-efficiency note.)

**Update 2026-06-10 — committed the guard fix + caught a stale-psi bug.** The guard fix above
was never committed (lost across sessions); re-applied. The actual trigger of the section-5
error was a **stale psi**: `long_no_freq_slopes_psi.csv` on disk was the **May pre-dedup**
extraction (671 items), but the EN fit was re-run post-dedup in June on the 682-item bundle
(`long_subset_data.rds`). The 671-vs-682 count guard was correctly refusing to pair stale
`delta_j` with the current bundle. (A first pass wrongly "fixed" this by reverting to the old
671 bundle — which would have locked Figure 4 to the May fit; MCF caught it by asking whether
the params were from the recent GCP run.) Correct fix: re-pulled the recent **682-item**
`delta_j` from GCP node `sm2-fit-01` (2026-06-08 extraction — the fit CSVs were already gc'd,
but `recover_from_csvs.R` had written the psi), keeping the 682 bundle. Verified:
`cor(delta_j, production) = −0.974`; 606 items after the freq floor; book 13.1k exp @16.1mo,
country 683 @35.8mo; `if`/`would` learned ~35mo despite 35–47k exposures — freq⊥difficulty made vivid.

---

## 🟢 35. NO io-imputed D refit collected from GCP (2026-06-11)

**Context.** The other session left a Norwegian io-imputed D refit
(`long_no_freq_slopes_norwegian`) finished on GCP `sm2-fit-02` but not fully pulled:
the **summary** had been scp'd down (matches remote, π_α 0.961) but the local **draws**
were the stale May-23 file (didn't correspond to the summary). Started the node, pulled
the fresh draws (Jun 9 15:04, 4 chains × 1000), verified `mean(pi_alpha)` from draws ==
summary (0.9612), backed up the stale draws as `.draws.rds.may23bak`, stopped the node.

**Headline posteriors (fresh fit).** δ 12.39, σ_α 2.66, σ_ξ 2.71, σ_ζ 8.35, ρ(ξ,ζ) −0.38,
**π_α 0.961 [0.958, 0.964] → input share 1−π_α = 3.9%** (the provisional panel-E NO value).
Note this differs from the May nested-family NO fit logged in entry 15 (σ_ζ 3.74, π_α 0.94):
the dedup'd refit pushes far more variance onto the per-child acceleration term
(σ_ζ 3.74 → 8.35) and raises π_α (input share 6% → 3.9%).

**Mixing — known and accepted (inventory flags rhat≈1.09).** rhat 1.09 and ess_bulk ≈ 38
on σ_α / σ_ξ / π_α (they're deterministically linked given pinned σ_r, so share diagnostics);
δ and σ_ζ mix fine (ess 947 / 170). Crucially the four chains **agree on location**
(per-chain π_α 0.961–0.962, σ_α 2.65–2.67) — this is slow within-chain mixing on the σ_α
scale, not multimodality, so the point estimate is trustworthy. The CI is likely a hair
optimistic from autocorrelation; a longer run would clean up ess if the paper reports it.
There is **no `_psi.csv`** for this fit and it uses a single pooled δ (not per-word ψ), so
the stale-psi 736-vs-673 concern from the handoff does **not** apply here.

**Artifacts.** `fits/summaries/long_no_freq_slopes_norwegian.{summary,draws}.rds` (consistent),
`.draws.rds.may23bak` (stale backup). Feeds the io-partition section (paper §"Population
input-related variation") and Fig 3 panel-E NO point (entry 35-adjacent: orphaned commit
`ee03396` on branch `fig3-channel-partition`).

---

## 🟢 36. σ_r apples-to-apples anchoring + GCP validation pins (2026-06-11/12)

**Problem.** Fig 3 panel E juxtaposed two different inferences on one axis — the
σ_r-anchored **imputed** EN/NO population estimates (which looked *falsely
precise*: they pin σ_r and propagate only the tiny large-N σ_α uncertainty, so the
EN/NO gap is just the σ_α² ratio) and the noisy **observed** io/proc points. And
the σ_r pin itself (0.53, Sperry) was the **child-directed-speech channel pooled
across sites** — the wrong analogue.

**Apples-to-apples σ_r.** Rebuilt the σ_r evidence to be channel- and
sample-matched (MCF's push):
- **all-adult / AWC channel** (matches the LENA/headcam counts the io model uses),
  not CDS — Sperry's all-adult pooled is 0.43, not the 0.53 CDS value;
- **one σ_r per sample**, not a Sperry-dominated resample of 17 site×channel rows
  (those are within-site SDs from n=3–15 kids, not comparable to a whole-study SD);
- **US/Western English analogue only**, excluding Weisleder (Latino low-SES
  *Spanish*) and Hart & Risley KC (the questioned outlier — also the cross-SES
  extremes that drove a runaway right tail).
Two independent routes converge: **our own io per-child data** (within-study σ_r =
**0.442**; per-sample AM2018 .45 / BabyView .36 / FMW2013 .37 / SEEDLingS .58) and
**channel-matched literature** (median 0.43). → **σ_r ≈ 0.44, range [0.36, 0.58]**,
vs the old 0.53. Marginalized input-efficiency share at 0.44: EN ≈ 5%, NO ≈ 2.5%.
Lesson: the input share is `σ_r²/σ_xi²` *arithmetic* (σ_r pinned, σ_xi data-fixed),
so even the "observed io" share rides on the σ_r pin — only the SHAPE (who is
high/low input) is data-driven, not the SCALE.

**Validation pins (GCP).** Worried the analytic σ_r-sensitivity curve assumed σ_xi²
invariant to the pin (the one pre-dedup anchor at σ_r=0.80 drifted +2.6 pt). Refit
EN + NO at σ_r ∈ {0.44, 0.58} on the dedup bundles (`STAN_SIGMA_R_OVERRIDE`).
**All four land on the analytic curve:**

| | σ_r=0.44 | σ_r=0.58 |
|---|---|---|
| EN | 5.25% (analytic 5.24) | 9.04% (9.11) |
| NO | 2.62% (2.63) | 4.60% (4.58) |

σ_ξ² drift < 1% in-range → the analytic σ_r²/σ_xi² relation is empirically
confirmed for both languages; no refit campaign needed beyond these pins. NO mixing
is the usual rhat ≈ 1.15–1.19 (point estimates stable).

**Compute lessons (cost real time).**
- **NO fits (N=4.37M) OOM in `fit_longitudinal.R`'s post-sampling step** (>128 GB) —
  chains finish, then the in-memory summary/diagnostics step is killed, leaving the
  CSVs orphaned and no `.summary.rds`. Recover offline with
  `sherlock/recover_from_csvs.R` (streams scalar cols with `cut`, low-mem) — but
  give it **no timeout** (a 1200 s cap died mid-scan of the 209 GB; the full pass
  is ~30–40 min). EN (N=2.23M) fits under the RAM ceiling.
- **`cluster/gcp/run_fit_noloo.sh`** (new): fit + recover-from-CSVs, NO LOO
  extraction (`extract_loo_thinned`'s `as_cmdstan_fit` OOMs on big CSVs). EN pins
  used it; the LOO step isn't needed for the variance decomposition.
- **Threading**: `run_fit.sh` defaults to **8** threads/chain (4×8=32 = half the 64
  cores); pass `STAN_THREADS_PER_CHAIN=16`.
- **cmdstan on sm2-fit-01**: `.bashrc` exports `CMDSTAN=/opt/cmdstan/cmdstan-2.36.0`
  which **doesn't exist** (only 2.38.0/2.39.0 installed) — a *bad* CMDSTAN path
  breaks cmdstanr. Export 2.38.0 explicitly in detached launches (non-login
  `bash -c` doesn't source `.bashrc` anyway).
- **Disk**: each NO fit writes ~209 GB of log_lik CSV; resize `sm2-fit-02` to
  500 GB and reclaim a finished fit's CSVs (after recover) before the next pin.
- **`pkill -f`** a fit process drops the SSH session (exit 255) when it walks the
  session's tree — harmless, the kill runs; reconnect to verify + relaunch.

**Artifacts.** `fits/summaries/long_no_freq_slopes[_norwegian]_sigmaR_0p{44,58}.summary.rds`.
Both GCP nodes stopped after.

---

## 🟢 37. Joint input + processing model (`joint_io_proc`) + Fig 3 two-panel revision (2026-06-12)

**Goal.** Replace Fig 3's two *separate, noisy* observed points (io input on 4
datasets; proc RT on 3) with **one joint model** fit on **all** candidate datasets —
for a maximal-precision partition AND the input-vs-processing **separation** (does
input act on efficiency *directly* or *via* processing? — the Weisleder
"rich-get-richer" question the separate models can't answer because input and
processing are correlated).

**Bundle** (`model/scripts/prepare_joint_io_proc_bundle.R` → `joint_io_proc_subset_data.rds`).
The `proc_dp` Stan model already supports **ragged channels** (`lwl_to_child`,
`rec_to_child`), so input-only / RT-only kids are native — no masking change. Built
by extending the validated proc_dp bundle (AM2018, FM2012, FMW2013) with the two
input-only datasets **BabyView + SEEDLingS** (CDI + observed input from
`io_pooled`, NO RT). They're disjoint from proc_dp's datasets → children simply
appended, no ID reconciliation; items restricted to proc_dp's chosen J. Result:
**I=292, S=5, V=163 input (97 both-channel, the separation identifiers), 226 RT**;
σ_r pinned **0.44**; per-study `sigma_lena` (headcam ≠ LENA: BabyView 0.15,
SEEDLingS 0.31, LENA 0.39). One Stan change: `sigma_lena` scalar → `vector[S]`,
indexed by `study_of_child[rec_to_child]` (`log_irt_long_proc_dp_joint.stan`).

**D′1 → D′3 (MCF's catch — important).** First fit D′1 (the proc_dp-selected rung:
rt0→ξ free, rt→κ pinned). But **D′1 *pins* β_k0 = β_k1 = 0 — it ASSUMES
processing→acceleration = 0, doesn't estimate it.** Reporting "processing→accel ≈ 0"
from D′1 is circular (var_proc_k ≈ 0 by construction). And the proc_dp ladder
ΔELPDs were ~1 — the rungs are statistically indistinguishable, so we can't reject
the fuller model. **Fix: fit D′3 (all four coefficients free) and report the
posteriors** — no rung selection, no LOO.

**D′3 partition** (0 divergences, max rhat 1.06):

| channel | Input | Processing |
|---|--:|--:|
| Efficiency (ξ) | 6.5% [5.7, 7.5] | 3.1% [0.3, 8.0] |
| Acceleration (κ) | 1.3% [0.03, 6.1] | 0.4% [0.03, 2.8] |

β_xi (rt0→ξ) = **−1.96 [−3.29, −0.65]** (processing→efficiency real, CI excludes 0,
replicates proc_dp's −1.88); β_k0/β_k1 (rt→κ) CIs span 0 (processing→acceleration
**small & genuinely uncertain, not a forced zero**); γ_in (input→κ) = 0.96 [−0.10,
2.10] (barely includes 0 once the κ-processing channels are free).

**Two diagnostics (MCF asked).**
1. *Does adding processing distort input?* No — input share is **rung-invariant**
   (D′1 6.57% vs D′3 6.54%): it's σ_r²/σ_ξ² with σ_r pinned, so processing carves
   variance out of the **residual**, never the input slab. A pure-io fit lands on
   the same 6.5% by construction.
2. *Is the small processing share an architecture artifact?* No — it matches
   standalone proc_dp (3.1%), and decomposes as β_xi²·σ_rt0²/σ_ξ²: β_xi is **strong**
   (−1.96) but σ_rt0 (true between-child RT SD) is **small (0.142)** and RT is
   **sparsely measured** (median 4 LWL trials/kid → per-child-mean reliability 0.66;
   raw between-child SD 0.203, correctly noise-corrected to 0.142). Strong effect ×
   small, noisy between-child variance = small variance share. Honest paper reading:
   processing has a real, sizeable *effect* on efficiency but a *small variance
   share* because between-child processing differences are modest and noisily measured.

**Fig 3 → two panels** (`paper/build_fig_io_cache.R` → `fig_io_imputed_proc.rds`):
- **(A) io-imputed**: implied input share vs pinned σ_r for EN/NO D fits, with the
  real refit anchors + 95% CI (EN ×3, NO ×3 from entry 36); vertical band =
  apples-to-apples σ_r [0.36, 0.58], dashed at 0.44; horizontal band = Coffey 4–7%.
- **(B) io-proc**: the D′3 partition above.
- The old A–D per-child **fans → Supplement** (`fig-io-fans`).
PRs: **#50** (figure + fans→SI, *merged*), **#51** (NO 0.44/0.58 anchors that landed
after the #50 merge + fill the io-imputed `r XYZ` inline values: EN 5.3%, NO 2.6%).

**Compute.** Sherlock (`sherlock/joint_io_proc_fit.slurm <rung>`); small (N≈186k),
but ~5 h/chain — the 66 input-only kids have unconstrained rt0 latents (ξ splits
between processing and residual with no RT → a mild ridge), so give it the **16 h**
slurm limit (a 6 h cap timed out mid-sample). LOO skipped throughout.

---

## 🟢 38. Bilingual ("bi-lean") io-proc fit + the input→acceleration destabilization (2026-06-28)

**Goal.** First fit of the bilingual extension: English item-level + **Spanish**
item-level (SLENA / WF2013, canonicalized to Wordbank-ES) + the **sumscore count
branch** (ELENA-WS English 2nd timepoints; HABLA Spanish count-only). Tests (a) does
the input→accel / proc→efficiency double dissociation hold bilingually, (b) does
Spanish land on-scale anchor-free (Phase-3).

**Setup.** `prepare_bilingual_bundle.R` augments the full English io-proc MM bundle:
Spanish items = a non-overlapping bank (705 items, one new class `cc=5`; shared
`mu_mu_c` hyperprior softly ties scales), Spanish LWL/input on 2 new studies, count
branch over 3 forms (EN-WS / ES-WG / ES-WS). **I=558 J=1386 C=5 S=8 N=907k n_sum=387.**
Model `log_irt_long_proc_bilingual.stan` (Binomial count branch, held-out validated,
entry-adjacent). Sherlock job 31699524, D'2, 1000/1000, ~4 h, 0 errors.

**Result — mostly a success.**
- **Converged core:** δ, all σ's, ψ, all 8 τ_s have r̂ ≤ 1.02.
- **Spanish on-scale ✓** (Phase-3 worry didn't materialize): Spanish RT levels
  `τ_s[7]=6.83` (WF2013), `τ_s[8]=6.62` (HABLA) sit inside English `τ_s[1–6]=6.47–6.95`;
  shared **δ=9.15** in the English ~9–10 range. The soft scale-tie held anchor-free.
- **proc→efficiency clean + strong:** `eff_proc_xi = −1.03` [−1.31, −0.75], r̂ 1.04.
  proc→accel null (`eff_proc_k = −0.32`, CI ∋ 0) — correct.
- **input→acceleration destabilized:** `eff_input_k = 0.37` [−0.11, 0.89], **r̂ 1.13,
  ess 22** — `gamma_in` did not mix.

**Why a "moderate" data add tipped it over — the channel was already fragile.**
Direct EN-only vs bilingual comparison (same model, same rung):

| estimate | kids | input→accel | r̂ / ess | source |
|---|--:|--:|--:|---|
| glmer "both" | 142 | **0.85** [0.14,1.55] | p=.018 | input **+ longitudinal item-level** only |
| io-proc-lean EN (en_d2) | 403 | **0.62** [0.08,1.11] | 1.03 / 134 | **credible** (CI clears 0) |
| **bilingual** | 558 | 0.37 [−0.11,0.89] | **1.13 / 22** | +count-only (HABLA) kids → **CI ∋ 0** |

(NB an earlier draft of this table mis-used the *pre-Rasch* `lean_t1`=0.40 as the EN
baseline — MCF caught it. The apples-to-apples current English fit is `en_d2`=0.62,
**credible**. So the whole degradation is the bilingual step, not pre-existing.)

The channel is identified ONLY by kids with input AND enough longitudinal vocab to pin
their individual κ. glmer structurally restricts to those 142 → 0.85. The current English
model adds the one-timepoint/input-only kids and attenuates *modestly* (0.85→0.62) but
**stays credible**. The bilingual step then does the damage — and in TWO ways at once:
1. **Further attenuation + loss of credibility (0.62→0.37, CI now ∋ 0).** The count
   cohorts' sumscores are a weak/noisy θ measure; they don't exhibit a strong input–κ
   relationship, so they pull `gamma_in` toward the no-relationship value.
2. **Destabilization (ess 134→22).** A count-only kid's κ is set by the *structural*
   equation κ = 1+δ+`gamma_in`·input_dev+… and only weakly checked by 1–2 sumscores. So
   `gamma_in` partly *predicts* κ for the very kids that can't independently identify κ —
   a feedback that turns an already-shallow ridge (`gamma_in` was the worst-mixing param
   even in EN, ess ~134 vs 1400–4400) into a poorly-mixing one. ~113 count/Spanish kids
   added right where the channel was thinnest, and it tipped over.

**δ also fell 10.09→9.15** (converged, ess 1242) — a real shift worth understanding
(Spanish low-difficulty items + count information re-weighting the acceleration).

**Diagnosis corroborated by the coefficient plot** (`studies/io_proc_glmer/`,
`io_partition_proto` + `bilingual_input_accel_attenuation`): glmer-both (clean 142) →
en_d2 (403, credible) → bilingual (558) shows the input-acceleration estimate attenuating
and its CI widening, while proc→efficiency is stable across all three.

**The quantitative mechanism — σ_ζ inflation (the real culprit).** σ_ζ (per-child
*acceleration* residual SD) rose **4.16 → 5.60** EN→bilingual. The glmer benchmark
(`io_proc_glmer/README`) already established σ_ζ dominates the slope-channel variance, so
ALL slope coefs (incl `gamma_in`) are barely pinned — it's *the* identifiability bottleneck.
The count cohorts, whose κ is loosely constrained by 1–2 sumscores, push σ_ζ up 35%,
drowning the input→accel signal further and collapsing `gamma_in`'s mixing.

**Per-cohort glmer (model-independent, `fit_cohort_glmer.R` + `cohort_input_accel.png`).**
Channel overlap: SLENA has **29 kids with item-level CDI + input** (fittable with the exact
English glmer); HABLA is **103 kids input+RT but sumscore-only**; ELENA 24 sumscore+input.
Input→accel per source:

| source | kids | input→accel | p |
|---|--:|--:|--:|
| English "both" | 142 | **0.85** [0.14, 1.55] | **.018** |
| SLENA-item (clean ES) | 29 | −2.35 [−6.0, 1.3] | .21 |
| HABLA-sum (count ES) | 103 | 0.38 [−0.63, 1.38] | .46 |
| ELENA-sum (count EN) | 24 | 1.55 [−0.64, 3.74] | .17 |

**The refined conclusion: it's not "Spanish vs sumscore" — *no* new cohort individually
identifies the channel.** Even clean Spanish item-level (29 kids, input at one age) is
uninformative (CI [−6, 1.3] overlaps the English 0.85). Only the English data has the
configuration (dense item-level + multi-age input at scale) to pin input→accel.

**Updated overlap (the "142" was stale) + a possible language signal**
(`fit_input_accel_by_dataset.R` + `input_accel_by_dataset.png`). Current English overlap:
**item+input = 219, item+input+RT = 166** (the historical glmer "both"=142 was input∩RT on
an older bundle; SEEDLingS RT etc. added since). Fitting input→accel **per dataset** (input
only needs item+input, not RT):

| dataset | lang | n | input→accel | p |
|---|---|--:|--:|--:|
| AM2018 | EN | 66 | **+1.33** | .023 |
| FMW2013 | EN | 87 | +0.71 | .12 |
| babyview | EN | 22 | +1.06 | .21 |
| seedlings | EN | 44 | +0.50 | .47 |
| **SLENA** | **ES** | 29 | **−2.35** | .21 |

**All four English cohorts point positive** (0.5–1.3, replicated, clustering near the pooled
~0.85) — input→accel is a robust *English* phenomenon. **SLENA Spanish is the lone negative**
(−2.35), which first looked like a possible EN/ES language difference.

**The comprehensive forest settles it — underpower, not language** (`plot_all_estimates.R` →
`all_estimates_forest.png` for the two headline channels; `plot_four_couplings.R` →
`four_couplings_forest.png` for the full 2×2 — input/proc × efficiency/acceleration, every
estimate on shared axes). The 2×2 shows the whole dissociation at once: input→efficiency ~0.35
(the σ_r identity), input→acceleration 0.6–0.9 English-only, proc→efficiency 0.58–1.03 (agreed
everywhere), proc→acceleration null — and SLENA (ES, 29) noisy/null on ALL FOUR couplings
(−0.38, −2.35, −0.20, −1.89). Two facts kill the language-difference reading:
1. **SLENA is the lone negative in BOTH channels.** Its proc→efficiency is −0.20 [−1.07, 0.66]
   p=.64 — just as null/wrong-signed as its input→accel. If Spanish had a *channel-specific*
   input difference, proc→eff should still land ~+0.6 like English. It doesn't — 29 kids with
   input at one age + RT at two can't identify *anything*.
2. **The bilingual model pools proc→efficiency FINE** (en_d2 −0.74 → bi-lean −1.03, tighter):
   the dense, consistent Spanish RT (SLENA + HABLA) strengthens it. Only input→accel
   destabilizes. So the asymmetry is **data density per channel**, not language: proc has dense
   RT that pools cleanly; input→accel needs input×longitudinal-slope, which the sparse Spanish
   input + slope-less count kids can't supply, so they only add noise.

**Conclusion:** input→acceleration is carried by the English both-channel data; the bilingual
additions can't speak to it (and shouldn't be expected to). No evidence for a real EN/ES
difference — the SLENA sign-flip is small-sample noise. proc→efficiency, by contrast, is robust
across every method and language.

**Next.** (1) Report input→accel from the English estimate (glmer ~0.85 / Bayesian en_d2 0.62),
with the bilingual fit's value caveated as English-driven + weakly identified. (2) Re-fit
2000/2000 + `adapt_delta` 0.97 to converge the shared `gamma_in` (confirm weak-not-just-unmixed).
(3) Richer extract (`mu_c[5]`, Spanish per-child ξ/κ) for the full scale check. A language-varying
`gamma_in` would now just return `gamma_in_es` with a huge CI (underpower) — lower priority.

---

## 🟢 39. English+count stability runs — destabilizer isolated to Spanish (2026-06-28)

**Goal (MCF).** Two confirmatory runs to (A) verify English gives stable estimates *including*
the no-item-level sumscore kids, and (B) that stability holds with **no processing** — and
thereby separate the three causes the bilingual fit confounded: Spanish data vs the count
mechanism vs processing competition.

**Setup.** `prepare_english_count_bundle.R` → English mm bundle + the ELENA-WS English sumscore
admins, **no Spanish** (I=413, n_sum=95, one English-WS form). Two fits:
- **+proc:** bi-lean model (`log_irt_long_proc_bilingual.stan`), rung D'2 (job 31764181).
- **no-proc:** new `log_irt_long_io_count.stan` — the bi-lean model with the LWL/`rt0`/`beta_xi`/
  `beta_k0` processing channel stripped = the paper's **step-1 input+vocabulary model** (job 31764182).

**Result — both goals met, and it pins the blame on Spanish.**

| | EN (no count) | EN+count +proc | EN+count no-proc | BILINGUAL |
|---|--:|--:|--:|--:|
| input→accel | 0.62 [.08,1.11] | **0.70 [.05,1.36]** | **0.76 [.08,1.41]** | 0.37 [−.11,.89] |
| ess (γ_in) | 134 | 63 | **88** | **22** |
| max r̂ | 1.034 | 1.067 | **1.033** | 1.125 |
| σ_ζ | 4.16 | 4.31 | 4.31 | **5.60** |
| δ | 10.09 | 10.29 | 10.30 | 9.15 |
| proc→eff | −0.74 | −0.76 | — | −1.03 |

- **(A) English is stable + credible with the count kids.** Adding ELENA *raised* input→accel
  (0.62→0.70), CI still clears 0, σ_ζ barely moved (4.16→4.31), δ steady ~10.3. The count
  *mechanism* is benign — it adds longitudinal signal, doesn't destabilize.
- **(B) No-processing is stable — the best-converged of all four** (0.76 [.08,1.41], ess 88,
  max r̂ 1.033). The input+vocabulary base stands alone cleanly.
- **The destabilizer is specifically the Spanish data.** Bilingual is the *only* fit that breaks
  (ess 22, σ_ζ 5.60, CI ∋ 0). Same count machinery in English is fine → it's SLENA + HABLA
  inflating σ_ζ and collapsing `gamma_in`, exactly as the per-cohort glmer predicted (underpower).
- **Processing is innocent.** ±proc agree on input→accel (0.70 vs 0.76); proc→efficiency clean
  either way (−0.76, ess 347). No processing-competition effect — and the two layers compose
  cleanly, validating the step-1/step-2 paper structure. (`four_couplings_forest.png` updated:
  the three English Bayesian fits cluster tight + credible on input→accel; only bi-lean drops.)

**For the paper:** report the **English io / io-proc** as the main model (input→accel ~0.7
credible, proc→efficiency ~−0.76, reproducing the glmer benchmark); the bilingual extension
contributes Spanish-on-scale + a strengthened proc→efficiency + the validated count branch, with
input→accel honestly caveated as Spanish-underpowered.

**Convergence refit (2026-06-28, Sherlock 31795544, tag `_2k`).** EN+count+proc re-fit at
2000/2000 + `adapt_delta` 0.97 to settle whether `gamma_in` was weakly-identified vs merely
unmixed. Verdict: **weak-but-real, not an artifact** — `gamma_in` ess 63→164, r̂ 1.07→1.03, and
the estimate *held*: eff_input_k 0.70→0.72 [0.13, 1.32], CI still clears 0. Everything else stable
(proc→eff −0.76, eff_proc_k −0.41→−0.38, δ 10.29, σ_ζ 4.30); overall max r̂ 1.033, min ess 163. So
input→acceleration is credibly positive ~0.72 with intrinsically wide uncertainty (the σ_ζ-dominated
channel) — promoted into `fig-io-partition` (both panel A schematic + panel B coefficients now read
the fit from the cache).

---

## Backlog (⚪)

### Data / robustness
- **Stanford TotLot CDI mapping — hand review.** The auto-mapper in
  [`model/scripts/parse_stanford_cdi.R`](../model/scripts/parse_stanford_cdi.R)
  resolves all 1 076 short codes (680 WS + 396 WG) to Wordbank
  `item_definition`s with status `auto_exact` (≈75 %) or
  `manual_disambig` (≈25 %, mostly the deterministic Marchman
  disambiguator suffixes: `chicken1`/`chicken2`, `ifconn`, `withprep`,
  `notquant`, etc.). All entries are used in production. Loose end: a
  ~20-minute eyeball pass over
  [`data/peekbank/cdi_short_code_map_ws.csv`](../data/peekbank/cdi_short_code_map_ws.csv)
  and `cdi_short_code_map_wg.csv` to confirm the manual_disambig rows
  (especially for body-parts compounds, helping verbs with slashed
  forms, and place-names with `*` annotations) match what the form
  actually printed. Replace any wrong mapping in
  `manual_overrides` and rerun.


### Model extensions
- **Correlated (ξ, ζ) prior with LKJ.** Implemented in
  `log_irt_long.stan` already — verify it doesn't collapse under the
  data.
- **Comprehension vs. production joint fit** on the WG form. Bivariate
  (ξ<sup>comp</sup>, ξ<sup>prod</sup>) with estimated correlation; tests
  whether "ability" has modality-specific components.

### Instrumentation
- **Observable.js app** for interactive exploration of the fitted
  model once the posteriors stabilize. Sliders for σ_r, σ_α, σ_ζ, s,
  δ → live growth curves and distributions.

## 🟢 40. Bayesian by-dataset longitudinal ladder (`bayes_long`) — acceleration confirmed; σ_b sparse-data inflation (2026-07-06/07)

**Goal.** Replace the pooled EN+NO Bayesian longitudinal fits with a *by-dataset*
ladder (matching the glmer by-study units), on corrected bundles — the paper's
Bayesian model-comparison table + the Fig 1 fan. Code: `studies/bayes_long/`.

**Ladder = 4 hard-structured models, one component per rung** (NOT prior-toggles —
a near-zero variance component funnels HMC): **M0** pure accumulator (κ=1, no child
variation — the falsifiable null / LLM analog); **M1** + free acceleration
(κ=1+δ); **M2** + per-child efficiency (intercept); **M3** + per-child acceleration
(slope, LKJ-correlated). Headline comparisons: **M0→M1** (acceleration exists) and
**M2→M3** (acceleration varies). Stan `stan/m{0-3}_*.stan`; driver `01_fit.R`;
reduce_sum threading; **LOO reconstructed in R** from `admin_base`+`item_offset`
(per-obs `log_lik` would be ~36 GB for NO M3 — kept out of the CSVs).

**Bundle fixes (`00_prepare_bundles.R`) — both material:**
1. **Child key = `study_internal_id`, not wordbank `child_id`.** child_id fails to
   link a child's WG and WS admins → silently splits cross-form kids into fake
   single-form kids. Recovered ~178 NO cross-form kids AND **Marchman 314→2194 kids
   + its full 8–30 mo WG arm** (child_id had shown Marchman as WS-only 16–30).
2. **WG↔WS items cross-linked by unambiguous `uni_lemma`** (option a): a WG+WS item
   pair sharing a uni_lemma that maps to ≤1 item per form = one latent item
   (`in`/`inside`→`inside/in` merged); homonym senses kept distinct. Essential
   because NO/JP have *disjoint* WG-only vs WS-only children — they only share an
   ability scale through shared items.
   Plus monolingual-TD filters, a0=18 (the "explosion" milestone), full NO.

**Result — thesis confirmed, 4 datasets complete / 3 languages** (Sherlock, 4×1000;
LOO obs-subsampled deterministically per dataset for comparable ELPD):

| dataset | admins/kid | M0→M1 | M1→M2 | M2→M3 | κ | σ_b |
|---|--:|--:|--:|--:|--:|--:|
| Japanese  | 3 | +31 318  | +19 998 | +1 919  | 12.0 | 5.45 |
| Thal      | 3 | +109 390 | +37 890 | +7 722  | 11.5 | 3.19 |
| Smith     | 2 | +44 767  | +68 140 | +7 791  | 12.8 | 8.07 |
| Marchman  | 2 | +52 308  | +51 157 | +21 099 | 9.9  | 8.24 |
| Norwegian | 2 | +54 615  | +69 911 | *(m3 running)* | 12.0\* | — |

**M0→M1 (acceleration exists) is the largest step in every dataset** (+31k to
+109k ELPD) — children decisively reject the pure-accumulator κ=1 null (= what an
LLM instantiates). **M2→M3 (acceleration varies) positive everywhere it finished**
(+1.9k to +21k). κ ≈ 10–13, ~11× the LLM κ=1.

**Key finding — σ_b (acceleration variance) tracks longitudinal density, and it's
likelihood-driven not prior-driven.** Median-2-admin datasets (Smith, Marchman) →
σ_b ≈ 8; median-3 (Thal, Japanese) → 3–5. **Prior-sensitivity test: tightening
σ_b ~ half-N(0,5)→half-N(0,3) barely moved it** (Japanese 5.45→5.40, Smith
8.07→8.04) → the data, not the prior, wants σ_b ≈ 8 on sparse designs. Mechanism:
with only ~2 time points per child, a log-linear per-child slope absorbs
trajectory-shape/misfit as acceleration heterogeneity — the model *confidently*
over-estimates σ_b. **Reverted to half-N(0,5)** (difference negligible). Implication
for the paper: the *direction* (acceleration varies) is robust everywhere; report
the σ_b *magnitude* with the sparse-design caveat and lean on the denser Thal
(σ_b ≈ 3.2). The parametric fan (`03_fan.R`, population-posterior draw — the honest
model-implied object, includes ρ) correspondingly over-disperses on the median-2
datasets; that's a genuine posterior-predictive-check signal, not a rendering
artifact (a BLUP-bootstrap fan would hide it by bounding to the observed children).

**Compute lessons.** Sherlock `normal` QOS caps at **48 h** (the skill wrongly said
"18h"); `--qos=long` → up to 7 d. M3 correlated-slopes on 2.5M/4.5M obs is very slow
(NO M3 ~40 h at 16 cores → requeued 32 cores + `--qos=long`). The overnight 20-fit
sweep depleted fairshare to ~0.0003 → long queue. **Be generous with `--time`** —
short caps silently kill fits (lost several to 12 h); skill + memory updated.

**Status.** 19/20 fits done; NO M3 finishing on Sherlock (32c). Full ladder table +
5-panel fan rebuild when it lands.

### 40.1 The `_a3` (3+-admin) filter and the monotone-vocabulary QC — resolving σ_b and the Marchman pathology (2026-07-08)

Two follow-on data decisions closed out the σ_b story from §40.

**(a) 3+-admin filter (`MIN_ADMINS`, `_a3` bundles).** To test whether σ_b ≈ 8 was
a 2-time-point artifact, `00_prepare_bundles.R` was parametrized on
`MIN_ADMINS` (env), writing `bundle_<slug>_a3.rds` at ≥3 admins/kid. Effect:
**Smith σ_b 8→5, Norwegian M3 converged** (funnel gone; the killed §40 NO M3 was a
stuck-chain casualty of median-2 depth). But median-3 datasets were *unchanged*
(Thal 3.2, Marchman still ≈8 at 3+) → σ_b tracks **age-range/shape**, not just
count. And crucially the 3+ filter *exposed* (did not cause) a Marchman-specific
pathology: with per-child slopes now identifiable, a cluster of impossible
**declining** trajectories became visible.

**(b) Marchman declining-trajectory diagnosis → monotone-vocabulary QC.** A subset
of Marchman WG admins record impossible production: vocabulary **spikes** to 0.3–0.7
at 8–18 mo then **collapses to ~0** (tent shape) — e.g. `Marchman::348` produces
396/396 words at 14 mo then 23 at 22 mo. Not ID collisions (linkage verified in
§40); most consistent with comprehension mis-keyed as production on a subset of WG
forms. These extreme negative slopes were inflating σ_b and blowing out the fan.
Fix = a **dataset-agnostic QC filter** in `00_prepare_bundles.R`: drop any child
whose per-admin proportion-produced ever falls **>20% below an earlier wave** (a
child cannot un-produce words). Threshold vetted visually across TOL 0.10–0.30 on
the by-dataset spaghetti: **0.20 is surgical** — Marchman −21, Norwegian −13
(genuine terminal plunges, not report noise), Thal/Smith/Japanese −0. 0.10
over-flags Norwegian noise; 0.30 lets moderate Marchman declines through. Total
cost 34/1977 kids (~1.7%). Committed `ab8b81c`.

**(c) Full relaunch on cleaned `_a3` bundles.** Rebuilt all five 3+ bundles with QC,
rsynced the two changed ones (Marchman, Norwegian) to Sherlock, and launched the
complete **M0–M3 sweep** (17 jobs): Marchman M3 as the confirmation case, Norwegian
M0–M3 (M3 on `--qos=long`, 3 d), Marchman M0–M2, and Thal/Smith/Japanese M0–M2.
Thal/Smith/Japanese M3 are **not** re-run — QC dropped 0 there, so those bundles and
their §40 M3 fits are unchanged and stand.

**(d) Marchman M3 post-QC result — σ_b did NOT drop; the prediction was wrong (and
informative).** Pre→post-QC: **σ_b 8.31 → 8.39 (flat)**, but **κ 9.37 → 10.66 (+1.3)**.
The 21 tent-shaped decliners were *not* inflating the variance — their spurious
negative slopes were dragging the population *mean* κ down (out of line with the
other datasets' 10–13); removing them corrects κ into line but leaves σ_b put.
**σ_b ≈ 8 is therefore structural** — Marchman's wide 8–30 mo range × median-3
depth, exactly as §40's age-range reading predicted — not a decliner artifact. The
regenerated fan (`fan_m3_a3.png`) confirms it: the empirical overlay is now clean
(all trajectories monotone) but the model-implied 10th percentile still flatlines
near 0 to 30 mo (over-wide low tail), while Thal (σ_b 3.2) hugs its spaghetti.
**Upshot:** the QC is a *data-integrity* fix (removes impossible records, corrects
κ), NOT a σ_b fix. Paper stance unchanged from §40 — acceleration-*varies* direction
is robust everywhere (Marchman's M2→M3 ELPD stands); report the σ_b *magnitude* from
the denser Thal with the sparse/wide-design caveat. (Post-QC M3 mixing is marginal
on the correlation block — rho_ab/tau_delta rhat ≈ 1.04–1.05, ess 77–177 — though
σ_b itself is clean, rhat 1.005 / ess 277; consider more iters or adapt_delta on the
final M3s.)

### 40.2 QC rule v2 — endpoint-relative crater (the absolute rule had a blind spot) (2026-07-08)

MCF caught that the absolute ">20% below an earlier wave" rule (§40.1b) misses the
worst junk: a **low-vocab** kid who peaks at 0.12 and craters to 0 loses only 0.12
*absolute* (under threshold) but **100% of what they had**. An absolute rule
protects high-vocab kids and lets low-vocab craters through — backwards.

Iterated the rule on the by-dataset spaghetti (per-child vocab traces printed as
`age:prop`, red-overlay vet plot):
- **Pure relative** (final/any wave >25% below running peak): over-flags Norwegian
  (84) — a 0.10→0.07 wiggle is a 30% relative drop but noise. → floors needed.
- **Relative + floors, any-wave**: still over-flags Norwegian (23) because
  `cummax` never forgives a **transient mid-trajectory dip** — it flagged kids like
  NO ch384 (…30mo:0.57 33mo:0.60, *ends at its peak, still climbing*). Wrong.
- **Endpoint-based (adopted):** drop a child iff **final vocab > QC_REL_TOL below
  its running peak**, floors `peak>=0.10 & (peak−last)>=0.05`. A crater *ends* low;
  a recoverer ends at its peak. This is the honest reading of "craters to 0 later."
  Catches low-vocab craters (Marchman ch53 0.10→0.01) **and** high tent-spikes
  (ch30 0.05→0.21→0.01) while sparing dip-then-recover kids. Committed `3780fc9`.

**Drops (raw → filtered):** Marchman **35/194**, Norwegian **8/796**, Thal/Smith/
Japanese **0**. (More Marchman than §40.1's 21 because the endpoint rule unions the
high tents *and* the low craters; fewer Norwegian — 8 vs the absolute rule's 13 —
because recoverers are now spared, so it *keeps* more good data.) Rebuilt all five
`_a3` bundles, killed the absolute-rule sweep (barely started), relaunched **just
Marchman M3** as the gate; full sweep to follow if σ_b/κ/fan look right. Honest
prior: κ likely rises again (more negative-slope kids removed) but σ_b may stay ≈8
(structural, per §40.1d) — the win is clean data regardless.

**Gate result (Marchman M3, end-rule): prediction confirmed.** κ **9.37→10.66→11.49**
across raw→absolute→end-rule (now in line with Thal 11.5 / JP 11.6 / Smith 12.9);
σ_b **8.39→8.00** (nudged, still structural). Empirical fan overlay now clean (no
craters); 10th-pct still low-flat = honest σ_b≈8. Headline params clean (κ ess 2052,
σ_b rhat 1.005); only nuisance `tau_delta`/`rho_ab` mix marginally (ess 42/88) — and
that's *systematic* across all five M3s (Thal tau_delta ess 43, etc.), not
Marchman-specific, and irrelevant to κ/σ_b/ELPD. **Full sweep launched** at default
settings for ladder consistency (M0–M2 ×5 + NO M3 on long QOS; Marchman M3 done;
Thal/Smith/JP M3 kept). Optional later polish: bump M3 iters to tighten tau_delta.

**Production exports added to `01_fit.R` (before the sweep started).** These are the
paper's production fits, so save generously. Per fit now also writes:
`<tag>_psi.csv` — per-item difficulty (item, jj, median `delta_j` + q5/q95, rhat/ess,
empirical production rate, n_obs); **required to rebuild the efficiency figure
(Fig 2)** on the new fits. `<tag>_child.csv` — per-child efficiency `xi` and
acceleration (`kappa`; `slope` for m3lin) with intervals + n_admins. Plus a
deterministic per-fit seed (`sum(utf8ToInt(slug_model))`) for reproducibility.
Validated on a throwaway tiny fit: delta_j vs empirical production r = −0.92 (correct
sign/scale). psi written for every model (all expose delta_j); child for m2/m3/m3lin.
Marchman M3 re-queued to pick up the export (it had run under the old code).

### 40.3 Complete 5-dataset ladder (post-QC, seeded, exported) + log-vs-linear age (2026-07-08)

Full production sweep landed — **M0–M3 × 5 datasets on the QC'd `_a3` bundles**, all
new-code (seeded, `_psi.csv`/`_child.csv` exported), LOO on the deterministic
per-slug obs subsample (comparable ELPD within dataset).

| dataset | M0→M1 | M1→M2 | M2→M3 | κ | σ_b |
|---|--:|--:|--:|--:|--:|
| Thal      | +108 463 | +38 335 | +7 880 | 11.5 | 3.2 |
| Smith     | +40 393  | +55 739 | +6 542 | 12.9 | 5.1 |
| Marchman  | +41 653  | +34 633 | +5 354 | 11.5 | 8.0 |
| Norwegian | +59 093  | +64 725 | +5 551 | 13.2 | 5.6 |
| Japanese  | +16 705  | +7 161  | +761   | 11.6 | 5.4 |

**Every rung positive in every dataset.** M0→M1 (acceleration exists) dominant
everywhere; M1→M2 (efficiency varies) large; **M2→M3 (acceleration VARIES — the hard
claim) positive in all five** (+761 to +7 880). κ ≈ 11.5–13.2 (~12× LLM κ=1). σ_b
tracks longitudinal density × age-range as in §40.1: Norwegian widest age (8–36) but
deepest (med 5 admins) → σ_b 5.6; sparse Marchman → 8.0; dense Thal → 3.2. Norwegian
M3 shows strong ρ_ab = −0.61 (weak elsewhere); nuisance tau_delta/rho rhat ≈ 1.05–1.07,
headline params clean.

**Log-vs-linear age (M3 vs M3lin, paired `loo_compare`) — LOG wins, but m3lin had a
convergence bug (found + fixed).** Direction is solid where m3lin converged cleanly:
**Japanese −39.3 (5.1 SE), Marchman −178.7 (6.8 SE)** — log-age the better form, the
Bayesian confirmation of glmer D_log > D_lin (§29). **BUT** the raw linear-age
parameterization funnels: `(age−a0)` spans ±10–18 mo → slope + `sigma_b` forced to
~0.2 scale → non-centered funnel → **Norwegian m3lin failed (rhat 2.5, ess 5)**,
Thal/Smith marginal (rhat 1.17–1.32); Norwegian's dramatic −3306 (60 SE) was a
non-convergence artifact, **retracted**. Two-part fix, both committed:
(1) **scale the predictor** to `(age−a0)/sd` in `m3_full_lin.stan` (unit slope, funnel
relieved; likelihood/elpd invariant, so clean Japanese/Marchman unaffected) — this
alone converged small Smith (rhat 1.17→1.07) but not the bigger datasets; (2) **tighter
init** `STAN_INIT=0.5` (added to `01_fit.R`; `fit.slurm` also fixed to stop
hardcode-clobbering STAN_* overrides) — the residual failure was a *stuck chain* (one
of four trapped at 20% warmup from a pathological default init in [−2,2]), not a
funnel; adapt_delta wouldn't help (slows a stuck chain). init=0.5 fixed it.

**FINAL log-vs-linear — all 5 converged, LOG wins everywhere (5–11 SE):**

| dataset | elpd_diff | SE | max rhat |
|---|--:|--:|--:|
| Japanese  | −39.3  | 5.1  | 1.01 |
| Marchman  | −178.7 | 6.8  | 1.07 |
| Smith     | −248.7 | 10.7 | 1.07 |
| Thal      | −266.8 | 8.7  | 1.09 |
| Norwegian | −295.4 | 7.4  | 1.14† |

†Norwegian's only marginal param is the tau_delta item nuisance; all elpd-relevant
params clean. **Norwegian's converged −295.4 (7.4 SE) replaces the retracted −3306
(60 SE)** — that was pure non-convergence artifact. Magnitudes now sane, scaling with
dataset size. Log-age is the better functional form everywhere — Bayesian
confirmation of glmer D_log > D_lin (§29), the scale on which the accumulator/κ lives.
**Lessons:** (a) runtime + per-chain spread was the *symptom*, not proof of hard
geometry — always check rhat, never quote elpd from an unconverged fit; (b) a large
elpd_diff with a huge SE is a non-convergence smell, not a strong result.

**File hygiene (two generations).** `fits/bayes_long/` now holds a superseded base
(2+-admin, no suffix) generation and the current `_a3` generation. Stale artifacts
moved to `fits/bayes_long/_superseded/` (see its README): all base 2+ bundles+fits,
plus the pre-QC `marchman_a3_m3`/`norwegian_a3_m3` (being overwritten by the
reruns). Current-and-kept: `_a3` bundles + `{thal,smith,japanese}_a3_m3` +
incoming reruns.

## 🟢 41. σ_b decomposition, unified outlier QC, and the move to 2+ (drop the 3+ filter) (2026-07-17)

Triggered by the GAMLSS SI prototype (§ studies/gamlss): the parametric M3 fan matched
the non-parametric beta-regression quantiles well in the median/upper range but ran a
too-wide **low tail**, worst on the sparse datasets. MCF pushed on whether σ_b (the
acceleration-variance) overdispersion was *structural* (sparse-data misfit) or still
*bad data*. It was both — and chasing it apart reshaped the whole pipeline.

**(a) σ_b inflation is driven by the UPPER κ tail, and it's jump-correlated.** Per-child
κ_i correlates 0.5–0.78 with each child's steepest single-month rise. Marchman's κ 99th
pct was **51** (max 63) vs a median of 11 — physically impossible (κ≈63 = producing ~500
words in a month). These are the *same* mis-keyed WG-comprehension records as the craters,
but landing as impossible **jumps** (a spurious high point), which the endpoint crater
filter missed because they *end high*. Norwegian's high-κ kids, by contrast, are mostly
real smooth risers — which is why NO σ_b (5.6) < Marchman (8.0) despite more high-κ kids.

**(b) Jump-rate has a natural ceiling.** Across all clean kids, single-step rise rate
tops out ~0.30/mo (Thal/Japanese never exceed 0.17–0.21; pooled 99.5th = 0.30). Artifacts
sit alone beyond 0.40/mo (Marchman 4 steps up to 0.81, in an empty gap). **All high-rate
steps are 1-month gaps — zero multi-month steps exceed 0.40** (the rate metric already
normalizes gaps, so no hidden 2–3 month pathology).

**(c) Unified local-outlier QC (`clean_child` in 00_prepare_bundles.R).** Replaced the
endpoint-crater rule with one per-child cleaner: a true trajectory is monotone +
rate-bounded, so greedily remove admins that violate either — **craters** (>25% below
running peak, floors 0.10/0.05) or **jumps** (>0.40/mo from base <0.10). **Jumps removed
first** (a spike inflates the running peak, making real later points look like craters).
Removes the outlier **admin**, not the child (child falls out only if left <MIN_ADMINS).
Validated on all verified cases (Marchman end-spikes dropped; Norwegian spike excised
keeping its 8 good waves; **real fast riser spared**; noise dips <25% spared).

**(d) Cross-form confound → proportion over the full checklist J.** WS ⊇ WG, so a WG admin
scored over its ~396 *easy* items inflates vs a WS admin over ~680: real ability growth
reads as a proportion *decline*, over-excluding two-wave WG→WS kids. Fix: QC proportion =
`sum(produces)/J` (full checklist), not per-administered-items. On Marchman the per-admin
metric touched 142 kids; /J touches 88 — **56 were confounded over-exclusions (rescued)**,
86 robustly bad under either denominator (kept). The model itself was always fine (δ_j
handles item difficulty); only the raw-proportion QC needed the fix.

**(e) σ_b test refit (Marchman M3, unified /J filter, 3+ bundle): 8.00 → 4.33.** κ steady
at 10.7. **~Half of Marchman's overdispersion was bad data** — the jump artifacts inflating
the variance through the upper tail. σ_b 4.33 is the structural floor, in line with the
clean datasets (Thal 3.2, JP 5.4, NO 5.6). Confirms MCF's data-quality instinct; the
crater-only filter had left σ_b flat (8.39→8.00) because craters shift the *mean*, jumps
the *variance*.

**(f) The 3+ filter audit → DROPPED; move to 2+.** Checked the log: the 3+ filter (§40.1a)
was adopted *only* to probe the σ_b/convergence mystery (Smith σ_b 8→5, NO convergence,
exposed the Marchman pathology). No data-quality reason. Cost: it discards **63% of all
children** (2+: 4,984 kids → 3+: 1,829), and **93% of Marchman** (2,091 → 151), because
Marchman is a two-wave design (median 2 admins). Every job it did is now done better: bad
data by the jump filter, convergence by the init/scaling fixes (§40.2), sparse-slope
regularization by the coming partial-pooled mega-model. So dropped it. **Rebuilt all five
at 2+** with the unified /J QC: Thal 653, Smith 316, Marchman **2,136**, Norwegian 1,630,
Japanese 187 = **4,922 kids** (QC excludes 62 = 1.24%, concentrated in Marchman 2.6%).

**(g) GAMLSS benchmark validated.** The stub was cross-sectional; applied to longitudinal
data it treats admins as independent. But full-longitudinal vs one-admin-per-child centiles
are identical to ≤0.02 (NO, the deepest repeated-measures case) — the correlation affects
SEs (unused) not the quantile point-estimates. It's a valid *marginal-quantile* benchmark;
frame it as such in the SI.

**Artifacts:** `studies/bayes_long/qc_exclusion_report.R` (spaghetti + count table, saved
`qc_exclusion_{spaghetti.png,table.rds}`); `studies/gamlss/01_gamlss_overlay.R`. Exclusion
numbers destined for a cached methods block + SI spaghetti (PR).

**Status.** 2+ ladder launched (20 fits; NO M3 on `-p mcfrank` owner node, rest on
`-p owners` auto-requeue). Next: by-dataset ladder ELPD at 2+, then the partial-pooled
mega-model (shared/partially-pooled child variance across datasets; items nested within
dataset) as the unified best-estimate model, with the ladder kept as independent
replication. Report σ_b *magnitude* from the mega-model, not per-dataset (2+ per-dataset
σ_b is inflated for sparse data — the motivation for pooling).

---

## 🟢 42. Clean-extraction port: both papers on one Wordbank data standard; wordbankr 2.0 (2026-08-15)

**Goal (MCF).** The acceleration repo's `bayes_long/00_prepare_bundles.R` had fixed three
extraction defects this repo's Wordbank pipeline still had: (1) child key = Wordbank
`child_id`, which fails to link a child's WG and WS admins in some datasets — silently
splitting cross-form kids into fake single-form kids (cost **Marchman's entire WG arm**
and **~178 Norwegian kids**, selectively the long-span slope-informative trajectories);
(2) no uni_lemma cross-form item harmonization; (3) no crater/jump QC (entry 41). Every
Wordbank-longitudinal artifact of the input paper — the imputed EN/NO D fits + σ_r
anchors, and the glmer D_log BLUPs behind the demographics figure — sat on the old
extraction. Companion papers cannot describe the same named datasets with different Ns.

**Setup.** Ported into `pull_longitudinal.R` → `prepare_longitudinal_{data,norwegian}.R`
(shared `harmonize_cdi_items()` / `qc_clean_child()` in `model/R/helpers.R`): key
`dataset::study_internal_id`, uni_lemma option-a harmonization, /J-proportion local-outlier
QC, cross-form ≥2-distinct-age longitudinal rule, TD exclusions upstream. **Wordbank had
moved to Redivis** (old MySQL endpoint gone; wordbankr ≤1.0.3 cannot pull): now wordbankr
2.0.0 + redivis 0.12.12, dataset **v2.0**. Trap: v2.0's instrument `value` column holds raw
responses ("yes"/"never"), so `value == "produces"` silently yields all zeros — use the
logical `produces` column (fixed here; still latent in the precursor_* scripts,
`cross_sectional_demographics/00_build.R`, `paper/build_cache.R`).

**Result — exact match to the acceleration bundles, observation-for-observation.**
Rebuilt EN bundle I 1,281 → **3,105** / A 7,329 / J 681 / N 4,253,076 = thal (653) +
smith (316) + marchman (**2,136**, post-QC; QC removed 90 admins) summed; NO I 1,676 →
**1,630** / N 4,442,722 (QC 50) — the old NO count was *inflated* by double-counting
multi-admin cross-form kids as two people. Norwegian cross-form linkage recovers exactly
178 kids. EN a0 (median admin age) 19 → 18. The v2.0 Redivis release has zero content
drift vs the June MySQL snapshot for these datasets. `long_items.rds` now also carries
Japanese (187 longitudinal kids); `studies/glmer_ladder/01_extract_one.R` rebased onto it
(one extraction feeding both pipelines; supersedes 01b). Full audit + flags:
`journal/paper_models_provenance.md` (08-15 section).

## 🟢 43. Three-arm io / proc factorization on one bundle — the arms compose (2026-08-15/16)

**Goal (MCF).** Separate AND joint input/processing models for the main text, on
identical samples. Stan review vs the acceleration paper's M3 (`m3_full.stan`): the
bi-lean core is identical (η = ξ + log H + κ·log(age/a₀) − δ_j, Rasch, κ = 1+δ centering,
non-centered, reduce_sum) plus the three measurement channels; documented phase-0
removals (λ, onset s, freq term). Two deliberate divergences: no LKJ residual (α,ζ)
correlation (D′ design — the channels carry the ξ–κ covariance) and the lexical-class
δ_j hierarchy (C=1 verified equivalent).

**Setup.** New `log_irt_long_proc_count.stan` = bi-lean minus the input channel, the
mirror of `log_irt_long_io_count.stan` (minus proc; diff shows only proc elements
removed). All three arms fit the `english_count` bundle (I=413). Proc-only: Sherlock
39216615, rung D′2. The io_count (no-proc) summary from entry 39's job 31764182 was
recovered from scratch (it was never extracted).

**Result.**

| | joint (io+proc) `_2k` | io only | proc only |
|---|---|---|---|
| input → acceleration | 0.72 [0.13, 1.32] | 0.76 [0.08, 1.41] | — |
| processing → efficiency | −0.76 [−0.99, −0.51] | — | −0.82 [−1.05, −0.57] |
| processing → acceleration | −0.38 [−0.89, 0.14] | — | −0.50 [−0.99, 0.07] |
| σ_r (observed input) | 0.35 [0.32, 0.39] | 0.35 [0.32, 0.39] | — |
| δ / σ_ξ | 10.29 / 2.02 | 10.30 / 2.02 | 10.28 / 2.02 |

Each channel's marginal barely moves when the other enters; proc→accel null in both arms;
population parameters identical to two decimals. The predictors carry near-orthogonal
information — neither channel is manufactured by the other's presence, and the virtuous
cycle (input → faster processing → cascade) is not the compounding route. Proc-only max
r̂ 1.039, min ESS 112. **For the paper:** report joint as the figure, separates as the
main-text consistency check.

**Addendum (2026-09-04) — intervals switched to 95% throughout (MCF).** The table above
and the first figure versions used CmdStan's default q5/q95 (90%); the demographics and
imputed figures were already 95%. `build_fig_io_cache.R` now takes 2.5/97.5% quantiles
from the draws files (the `_2k` joint draws recovered from Sherlock scratch; draws means
match the summaries exactly), and `fig_ioproc.R` is labelled 95%. Same means, wider CIs:

| | joint (io+proc) `_2k` | io only | proc only |
|---|---|---|---|
| input → efficiency (σ_r) | 0.35 [0.31, 0.40] | 0.35 [0.31, 0.40] | — |
| input → acceleration | 0.72 [**0.02**, 1.42] | 0.76 [**−0.11**, 1.55] | — |
| processing (faster) → efficiency | 0.76 [0.46, 1.04] | — | 0.82 [0.53, 1.09] |
| processing (faster) → acceleration | 0.38 [−0.22, 0.99] | — | 0.50 [−0.21, 1.07] |

Substantively: input → acceleration just excludes zero in the joint model at 95% and
includes it in the io-only arm — the text should describe it as a positive but imprecise
effect (posterior mass above zero ≈ 0.98 joint / 0.96 io-only), not a clean detection.

## 🟢 44. Clean-data glmer ladder refit (35 cells) — Marchman rejoins the κ band (2026-08-15/16)

**Setup.** Full 5-dataset × 7-model array on the entry-42 extraction (Sherlock 39216878,
owners; the slurm/submit paths still pointed at the pre-June-reorg layout — fixed).

**Result.** Clean D_log fixed age-slopes: Thal 11.45 (653 kids), Smith 12.77 (316),
**Marchman 10.26 (2,136; was 8.08 on the broken key, ~314 usable kids)**, Norwegian
12.83 (1,630), Japanese 11.46 (187) — all inside the acceleration paper's κ band
(10.6–13.3); Marchman is no longer the outlier. sd_slope 3.2 (Thal) to 8.1 (Smith);
Marchman D_log took 597 min. Summaries + ranefs committed (`fits/glmer_ladder/`). Next:
`paper/build_cache.R` §3 must join demographics via the saved `ckey_map` (a clean child
key is no longer a Wordbank child_id) + its wordbankr-2.0 pass, then rebuild
`blups_demographics.rds`.

**Addendum (2026-09-04) — demographics BLUP arm + tables rebuilt on the clean data.**
`build_cache.R` §3 now reads the committed ranef CSVs (keyed by the clean child key)
and joins demographics rebuilt from the wordbankr-2.0 admin table with the same key
formula: 4,922 BLUPs; coverage sex / maternal ed = Marchman 2136 / **2135** (was 314 /
313 on the broken key), Norwegian 1630 / 1628, Thal 653 / 0, Japanese 187 / 0, Smith 0 / 0
— Wordbank carries no demographics for Smith and no education for Thal/Japanese (same
as before; not a join failure). Table 1 (`build_table1.R`) now takes its six io/proc
rows straight from the fitted `english_count` bundle (totlot added; FMW 276 admins =
181 item-level + 95 ELENA counts) and its Wordbank rows from the clean extracts; the SI
io data table likewise (413 kids, 166 both-channel). Gotcha fixed on the way: knitr's
`cache=TRUE` keys on chunk code, so rebuilt caches were silently replaying Aug-15
figures — `cache.extra = tools::md5sum(<cache files>)` in the setup chunk now
invalidates chunks whenever a cache file changes. Note for the abstract: the six
io/proc studies span ages 6–32 months (SEEDLingS from 6, BabyView to 32), not 8–30.

**Addendum 2 (2026-09-04) — longitudinal demographic arm recomputed on the clean BLUPs.**
The figure's longitudinal effects (`long`, `long_meta`) are baked into
`studies/cross_sectional_demographics/cache/fits.rds` by `00_build.R` from
`blups_demographics.rds`, so they had to be recomputed (that section run in isolation;
the 31-language cross-sectional fits are untouched). Marchman on 2,136 kids vs the broken
314: sex→efficiency 0.61 → **0.17** (SE 0.22 → 0.08), matEd→efficiency 0.26 → **0.05**
(SE 0.11 → 0.04), matEd→acceleration 0.41 → 0.40 (SE 0.27 → **0.14**) — the old WS-only
16–30-month remnant inflated the level effects. Longitudinal meta (k=4 sex, k=2 matEd):
sex→efficiency 0.67 → 0.55 [0.18, 0.91]; sex→acceleration 0.05 → −0.11 [−0.47, 0.24];
**matEd→efficiency 0.14 [−0.03, 0.32] → 0.07 [−0.00, 0.13]; matEd→acceleration 0.28
[−0.02, 0.58] → 0.33 [0.11, 0.56]**. Clean data sharpen the claim: sex is an efficiency
(stable) effect only; maternal education is predominantly an acceleration (cascading)
effect. Inline main-text β/p values come from the cross-sectional meta and are unchanged;
the figure's longitudinal panel and its meta band move. Chunk cache key now also
covers this cache file.

## 🟢 45. Imputed-panel σ_r anchors on the clean bundles: {0.35, 0.44, 0.58} (2026-08-15 → 09-03)

**Decision (MCF, 08-15).** The old anchors {0.44, 0.53 (Sperry), 0.58} sat entirely to
the right of the direct fits' own σ_r estimate (entry 43: 0.35 [0.32, 0.39], study-centered
→ a population lower bound) and did not span the plotted band. New set: **0.35** (direct
estimate) / **0.44** (channel-matched population re-anchor, main dashed pin) / **0.58**
(literature upper); 0.53 retired; band [0.32, 0.58]. `build_fig_io_cache.R` reads σ_ξ from
the 0.44 fits and asserts all six anchors are present (errors rather than silently reusing
pre-cleanup baselines). Variant `no_freq_slopes` = June's `long_no_freq_slopes`
(`variant_hyperpriors()` strips the prefix).

**Round 1 (1000/500, owners, 08-15).** Sampling 20–32 h per fit; every job then died
OUT_OF_MEMORY at 48G in `save_object()` (the Sherlock slurm lacked the GCP runner's
`STAN_SKIP_SAVE_OBJECT=1`). CSVs intact; recovered by `recover_from_csvs.R`. Norwegian
anchors sit exactly on the analytic curve — σ_ξ ≈ 2.49 in all three, π_α 0.980 / 0.969 /
0.946 at 0.35 / 0.44 / 0.58 — but ESS 11–54, r̂ up to 1.31: **refit needed** (MCF: do it).

**Round 2 (`_2k`: 2000/1000, adapt_delta 0.97, warm-started where a round-1 summary
existed; serial on `-p mcfrank`, 08-17 → 08-20).** All six sampled to completion (EN
~2d16h, NO ~1d14h; 1.2 TB of CSVs with cmdstan footers) — and all six died *again*
post-sampling, this time in `fit_longitudinal.R`'s in-R `summarize_fit()` (loads all
draws incl. log_lik; the skip flag had missed it), with `set -e` aborting the slurm before
its inline recovery. Discovered 09-03. Fixes: the flag now skips `summarize_fit`; the
slurm recovers even on R failure; `recover_from_csvs.R` ignores CSVs without the
"Elapsed Time" footer (cancelled mis-tagged relaunches had left empty partials that broke
the 08-17 auto-recoveries) and picks the latest complete run per dir; new
`recover_csvs.slurm`. **Recovery of all six `_2k` fits running on the owned node
(09-03).** Rule: on these bundles nothing in R may touch the full draws. Then: rebuild
`fig_io_imputed_proc.rds` + §8 `io_partition`, delete ~1.9 TB of scratch CSVs, re-render.

**Result (09-03, all six `_2k` recovered).** Anchors sit exactly on the analytic curve
(1−π_α = σ_r²/σ_ξ² to 4 decimals), so the refits' whole information content is σ_ξ:

| pin σ_r | EN σ_ξ | EN 1−π_α (input share of ξ var) | NO σ_ξ | NO 1−π_α |
|---|---|---|---|---|
| 0.35 | 1.848 | 3.6% | 2.488 | 2.0% |
| 0.44 | 1.850 | 5.7% | 2.494 | 3.1% |
| 0.58 | 1.849 | 9.9% | 2.489 | 5.4% |

Band [0.32, 0.58] → EN 3.0–9.9%, NO 1.7–5.4%, bracketing the meta-analytic 4–7%. Other
population parameters on clean data: EN δ 9.89, σ_ζ 6.23, ρ_ξζ ≈ 0; NO δ 11.80, σ_ζ 7.45,
ρ_ξζ −0.23. Convergence: σ_ξ/π_α r̂ 1.02–1.16, ESS 19–152 (EN 0.44: 1.023/140); the three
pins agree on σ_ξ to 3 decimals within each language, which is the real check. The
alarming whole-summary max r̂ (up to 2.0) is entirely `sigma_s`, the prior-pinned onset
nuisance (mean 0.0008; `s` itself ESS > 3000). Norwegian's σ_ξ mixes slowly (ESS ~20–40,
the (α,ζ) ridge at ρ = −0.23) even at 2000 iters — report ESS honestly in the SI rather
than burn another week. Caches rebuilt: `fig_io_imputed_proc.rds` (six anchors),
`io_partition.rds` (0.44 pins). The 1000-iter CSVs were deleted; the six `_2k` CSV sets
(1.2 TB) kept on scratch for one more pass in case other columns are wanted.

---

## 🟢 46. Free the input coefficient on efficiency (λ_d) in the Fig. 4 io+proc model (2026-10-26)

**Question (GK).** Eqs. 3–4 put the measured input deviation into efficiency with coefficient 1
(footnote †: ξ_i = μ_ξ + d_i + …). The counts pin σ_r, but the input→efficiency effect in
Fig. 4 (σ_r × 1 = 0.35) is then the λ = 1 assumption, not an estimate. Can the CDI trajectories
estimate the coefficient (logits per log-token) themselves?

**Setup.** `log_irt_long_proc_bilingual_free_lambda.stan` = the bi-lean model with one change:
`xi = mu_r + lambda_d * log_r_dev + beta_xi * rt0 + log_alpha`, `lambda_d ~ N(1, 2)`
(`STAN_LAMBDA_D_SD=0.001` pins it at 1). EN+count bundle (I=413, n_sum=95, N=829,018), rung D'2,
priors/inits as `fit_joint_io_proc_lean.R`. Run locally with rstan (4 × 2000/1000, 3 threads,
adapt_delta 0.95), free then pinned; ~3.3 h each. Driver: GK's `standard-model` repo,
`models/sm2_lambda/fit_sm2_free_lambda.R` (rebuilt bundles from `prepare_*` scripts).

**Pinned fit reproduces exp. 39 `_2k`** — validates the rebuilt bundle: input→accel 0.72
[−0.02, 1.44] (journal 0.72 [0.13, 1.32]), δ 10.29, σ_ζ 4.29, proc→eff −0.74; 0 divergences,
max r̂ 1.024.

**Result.**

| | λ_d pinned = 1 | λ_d free |
|---|--:|--:|
| λ_d | 1 | **0.35 [−0.51, 1.22]** (r̂ 1.03, ess 212) |
| input→eff (λ_d σ_r) | 0.35 [0.31, 0.39] | 0.13 [−0.18, 0.42] |
| input→accel (eff_input_k) | 0.72 [−0.02, 1.44] | 0.83 [0.19, 1.53] |
| input share of ξ var | 3.0% [2.3, 3.9] | 1.0% [0.0, 4.5] |
| proc→eff | −0.74 | −0.77 |
| σ_r / δ / σ_ζ | 0.35 / 10.29 / 4.29 | 0.35 / 10.29 / 4.27 |

- **The CDI data barely identify λ_d.** The interval spans 0 to 1.2; P(λ_d < 1) = 0.93,
  P(λ_d > 0) = 0.80. All four chains agree (chain means 0.23–0.44), 0 divergences.
- **So the narrow input→efficiency interval in Fig. 4 is the λ = 1 assumption.** With σ_r 0.35
  and σ_ξ ≈ 2, input explains ~3% of efficiency variance at most; 413 children can't see the slope.
- **Not a trade-off with acceleration:** corr(λ_d, γ_in) = −0.20. Freeing λ_d leaves σ_r, δ, σ_ζ,
  proc→eff unchanged. Input→accel moves from 0.72 to 0.83 and its CI now clears 0, but γ_in mixes
  poorly in every fit of this model (see below), so that shift is not a result.
- **But the data do rule out λ_d ≈ κ.** The interesting alternative to λ = 1 is λ ≈ κ ≈ 11 (ability
  tracks cumulative *tokens*, r·t, rather than age). The posterior SD (0.44) is far below the prior
  SD (2), so the likelihood dominates; removing the prior gives roughly 0.32 ± 0.45, and λ = 11 is
  more than 20 SD away under that (rough, tail) normal approximation. Between children, a log-unit of
  extra input buys about one logit or less, not ~11: acceleration is indexed by age, not by tokens
  heard. Same bound from the fitted σ's: λ ≤ σ_a/σ_r (GK `standard-model/other_investigations.md`).
- **External rulers are needed to pin λ.** The free estimate is consistent with the SEEDLingS
  between-child LENA ruler (λ_c from GK's `comp_prod` model on SEEDLingS, mean 1.16 [0.81, 1.69];
  `standard-model/models/comp_prod/`) and the SEEDLingS within-child lagged noun-exposure ruler
  (0.57 [0.51, 0.63]); it can't discriminate between them. The two rulers do not overlap with each other.
  *(Corrected 2026-11-18: this entry first called the LENA ruler "meta-analytic"; it is a SEEDLingS fit.)*

**Ruler prior (2026-10-27).** Same fit with the LENA ruler as the prior, λ_d ~ N(1.16, 0.22)
(normal approximation to 1.16 [0.81, 1.69]). Posterior **λ_d = 0.99 [0.58, 1.37]** (r̂ 1.001,
ess 1361; chain means 0.98–1.00) — the precision-weighted combination of the ruler and the free
estimate (≈ 1.00 ± 0.20), as expected when the CDI data add little. Input→eff 0.34 [0.20, 0.48]
(vs 0.35 [0.31, 0.39] pinned: same centre, ~3.5× wider); input share of ξ var 3.0% [1.0, 5.7];
input→accel 0.68 [−0.06, 1.44]; δ 10.29, σ_ζ 4.30, proc→eff −0.75 unchanged. 0 divergences.
γ_in mixes slowly as in every fit of this model (ess 69, r̂ 1.095 here; 97 / 1.017 pinned).

**Re-read (2026-11-18): the ruler-prior fit counts SEEDLingS twice.** The LENA ruler was estimated
on SEEDLingS, and SEEDLingS children (LENA input + CDI) are in this bundle
(`prepare_joint_io_proc_bundle_mm.R` adds BabyView + SEEDLingS as studies 5–6). About 80% of the
posterior precision on λ_d comes from the prior (prior precision ≈ 21 vs likelihood ≈ 5), so the
[0.58, 1.37] interval is too narrow by an unknown amount. The ruler is also λ_c from a different
model (`comp_prod`, 142 items, comprehension and production), so its scale may not carry over
exactly to this production-only Rasch model.

**Conclusions (revised 2026-11-18; replaces "λ = 1 is well supported").**
1. **The CDI data don't pin λ_d in the 0–1.2 range and lean below 1** (P(λ_d < 1) = 0.93). λ = 1
   is *consistent with* the data, not supported by them; the ruler-prior posterior near 1 is
   mostly the prior.
2. **The data do rule out λ_d ≈ κ.** This is the strongest thing these fits show: between
   children, input acts on ability at roughly the pure-accumulator rate, not at the age rate.
   This bears on Frank (2026)'s "returns on linguistic experience" framing: κ multiplies log
   *age*, and these fits say extra tokens at a given age are not what carries the acceleration.
3. **Fig. 4's input→efficiency interval is set by the assumption.** Pinned [0.31, 0.39]; data
   alone 0.13 [−0.18, 0.42]. Don't swap in the ruler-prior [0.20, 0.48] as it stands (double
   counting). Either (a) refit with a ruler estimated without SEEDLingS, or refit the ruler prior
   with SEEDLingS dropped from this bundle, or (b) report λ = 1 as an assumption, with the free
   interval beside it.
4. **Fig. 5 depends on λ = 1 too.** Its agreement with the 4–7% meta-analytic range is computed
   at λ = 1; with λ free the input share is 1.0% [0.0, 4.5]. So "this consistency supports the
   model" is assumption-driven (and Fig. 5 compares a latent share with an observed r²; see GK
   `standard-model/models/meta_r2/`).
5. **Input→acceleration (γ_in) doesn't meet the convergence bar** that Frank (2026) uses
   (R̂ < 1.01, bulk ESS > 400): ess 69 / r̂ 1.095 (ruler), 97 / 1.017 (pinned). The draft's
   "input predicts acceleration" rests on this parameter; it needs a longer or reparameterized
   run before it is reported.
6. Scope note: `log_r_dev` is centred within study, so λ_d is a within-study, between-child
   slope; differences in mean input between studies never enter ξ.

**Next:** (i) ruler-prior refit without SEEDLingS in the bundle (or a non-SEEDLingS ruler);
(ii) longer chains or a non-centred γ_in for the input→accel claim. → Both in exp. 48: (i) changes nothing; (ii) marginalizing the unmeasured input did not fix the mixing.

## 🟢 47. CLASSIC chunking vs word difficulty δ_j — exploratory, not in the paper (2026-11-03/04)

**Question.** Rowland et al. (2026, ch. 4, *Language 0–5*) explain vocabulary growth with CLASSIC,
a chunking model of the input: words are learned as phoneme chunks merge into whole-word chunks.
v2's RQ2 null says frequency adds nothing to a word's difficulty once δ_j is free. Does CLASSIC's
per-word learning time predict δ_j **beyond frequency**, i.e. is δ_j partly "how hard the word is to
chunk out of the input"?

**Setup.** `studies/classic_chunking/` (`run_all.sh <cmudict>`; ~1–3 min after a one-off CHILDES pull).
- `classic_fast.py` re-implements the OSF `classic.py` (https://osf.io/9s4d7) rule for rule: access
  probability 1/(1+exp(−(4.5−x−1))), learning rate 0.10, parse order multiword → lexical → sublexical →
  phonemic; a word is known once it is a lexical/multiword chunk. Read, not executed or vendored.
- Input: CHILDES Eng-NA caregiver speech (not the British *Language 0–5* corpus), phonemized with
  CMUdict (91% of utterances kept; 678/681 CDI items have phonemes). Main run = 40 age-ordered streams
  × 60k utterances, ages 10–36 mo. Predictor `log_t` = mean log utterance index at which CLASSIC first
  stores the item as a whole word.
- Targets: `delta198` (named 197-item δ_j fit, 195 heard), `delta681` (all-item δ_j, 677 heard; June fit
  re-keyed, see below), `emp_diff` (−logit production rate 22–28 mo, 676 items). 10-fold CV R² ×30 repeats,
  all models with v2 lexical class. Baseline B = class × log_p + log_p².
- Calibration only (not a replication): median CDI words known 89 / 195 / 392 / 498 at 5 / 15 / 50 /
  100% of the stream, vs Rowland's 104 / 373 / 558 at 5 / 13 / 48%.

**Result (CV R², main run).**

| Model | δ_j (195) | δ_j (677) | empirical (676) |
|---|--:|--:|--:|
| B (best frequency baseline) | 0.398 | 0.362 | 0.373 |
| class × log_t (CLASSIC alone) | 0.427 | 0.406 | 0.419 |
| B + log_t | 0.521 | 0.460 | 0.461 |
| B + features | 0.485 | 0.497 | 0.484 |
| B + features + n_ph + log_t | 0.532 | 0.537 | 0.522 |

- **CLASSIC adds to frequency:** +0.12 / +0.10 / +0.09 CV R²; partial r(log_t, difficulty | class, log_p)
  ≈ +0.6 (δ_j) / +0.5 (empirical). Robust across 15k/120k utterances, ages 10–60 and learning rate 0.2.
  It does **not** replace frequency: CLASSIC alone ≈ the best frequency baseline. Tokens heard before
  learning (`log_tok`) add nothing, so the signal is learning *time*, not exposure count.
- **But most of the increment is cheap distributional structure.** Four features of the same CHILDES
  input — share utterance-final (`p_final`), share alone (`p_alone`), log mean length of the utterances
  containing the word (`log_len`), neighbour entropy (`ctx_ent`) — reproduce ~70% of CLASSIC's gain on
  δ_j-195 and all of it on the other two targets. `log_len` does the work: words heard in longer
  utterances are harder (Spearman with δ_j +0.49 / +0.40).
- **Residual for CLASSIC after features + phoneme count:** +0.03 to +0.05 (+0.008 in the 15k run);
  partial r ≈ +0.46–0.52. Real but small, and not shown to be chunking-specific.

**Reading.** δ_j carries input structure that a frequency count misses — mostly the utterance context
a word arrives in (length, position, diversity). CLASSIC is one way to encode that, not demonstrably a
better one than four summary statistics. This refines rather than overturns the RQ2 null: *frequency*
adds nothing beyond δ_j, but δ_j is partly predictable from *how* words occur in the input.
Caveats: features chosen after seeing the problem; no feature × class interactions; American input
against CDI norms; same corpus for features and CLASSIC.

**Side finding: the all-item δ_j file was misaligned (fixed; shipped results unaffected).**
`fits/summaries/long_no_freq_slopes_psi.csv` was fit on the June bundle (`446820b`) and had no item
column; the 2026-08-15 rebuild (exp. 42) renumbered `jj` and renamed items, so joined by `jj` it has
cor ≈ 0 with production difficulty. `model/scripts/export_psi_aligned.R` now re-keys it by
`item_definition` (681/681 matched; cor 0.984 with production) and writes an `item` column;
`model/R/psi_anchor.R` gives the anchoring scripts (`add_io_anchor.R`, `prepare_io_pooled.R`,
`prepare_io_dataset.R`) a name-keyed loader that stops on a mismatch. The shipped IO bundles were built
before the rebuild and their anchors match the aligned file exactly (Fig 3 pooled/FMW2013); am2018 and
seedlings use an older (May) δ_j vintage — self-consistent, but a re-anchoring decision is open.
The clean-bundle `_2k` refits (exp. 45) hold a true current δ_j, but it is on Sherlock scratch and was
not imported; the per-dataset `bayes_long` fits on clean data rank words like the June-aligned file
(Spearman 0.99 Thal, 0.99 Marchman, 0.96 Smith), so the CLASSIC numbers should not move materially.
Details and the remaining steps: `journal/notes/TODO_psi_681_refit.md` (`--refit` import, am2018/seedlings
re-anchoring, Fig 4 rebuild, stale EN-I200/Norwegian psi copies).

**Not done.** Sub-lexical/phonological structure as the source of the residual; child-level tests
(can CLASSIC produce v2's efficiency/acceleration structure; CLASSIC at σ_r ≈ 0.4 vs v2's 4–7% input
share); rerun on the imported refit δ_j.

## 🟢 48. Ruler prior without double counting, and a marginalized model for γ_in mixing (2026-11-18/19)

**Question.** Two leftovers from exp. 46. (i) The ruler-prior fit used a SEEDLingS-estimated
ruler on a bundle that contains SEEDLingS. What is λ_d once the ruler only meets non-SEEDLingS
children? (ii) γ_in (input→accel) fails the convergence bar (R̂ < 1.01, bulk ESS > 400) in every
fit. Exp. 46 guessed the cause: the 194 children with no input measure each carry a latent d_i
that couples to γ_in. Integrating those out should fix the mixing.

**Setup.** `model/stan/log_irt_long_proc_bilingual_free_lambda_marg.stan`, driver
`model/scripts/fit_free_lambda_marg.R MODE`. Same EN+count bundle as exp. 46 (I=413, 219 with
input; rebuilt with the three `prepare_*` scripts). Two changes from the exp. 46 model:
- **Unmeasured children's input integrated out.** For a child with no input record, d_i enters
  ξ and κ only through (λ_d d_i, γ_in d_i). So the pair (ξ, κ) residual is bivariate normal with
  Σ = diag(σ_α², σ_ζ²) + σ_r² v vᵀ, v = (λ_d, γ_in), drawn non-centred through its 2×2 Cholesky
  factor. Measured children keep the explicit z_r. Same model up to the centring constraints
  (log_r_dev now centred over measured children within study; e_ξ, e_κ centred over all).
- **Optional SEEDLingS split** (`lambda_split_study`). In `lena_split` the 44 SEEDLingS children
  (all measured) get their own λ_s ~ N(1, 2), and the ruler prior N(1.16, 0.22) is on λ_d for
  the other studies only. So the ruler never meets the data it was estimated on.

Modes run: `lena_split` and `fixed` (λ_d pinned at 1, for validation). rstan, 4 × 2000/1000,
2 threads per chain, adapt_delta 0.95, both at once on 14 cores: 5.0 h and 7.9 h. 0 divergences
in both.

**Validation: `fixed` reproduces the exp. 46 pinned fit.**

| | exp. 46 pinned | 48 `fixed` |
|---|--:|--:|
| δ / σ_ζ / σ_α / σ_r | 10.29 / 4.29 / 1.84 / 0.35 | 10.29 / 4.29 / 1.84 / 0.35 |
| proc→eff | −0.74 [−1.02, −0.42] | −0.75 [−1.04, −0.46] |
| input→eff | 0.35 [0.31, 0.39] | 0.35 [0.31, 0.39] |
| input→accel | 0.72 [−0.02, 1.44] | 0.77 [0.03, 1.54] |

**Result 1: removing the double counting changes nothing.**

| | exp. 46 ruler (SEEDLingS in) | 48 `lena_split` |
|---|--:|--:|
| λ_d (prior N(1.16, 0.22)) | 0.99 [0.58, 1.37] | **0.98 [0.58, 1.38]** (bulk ess 1374, r̂ 1.001) |
| λ_s (SEEDLingS, prior N(1, 2)) | — | 1.24 [−0.39, 2.87] (SD 0.83) |
| input→eff, non-SEEDLingS | 0.34 [0.20, 0.48] | 0.34 [0.20, 0.49] |
| input share of ξ var | 3.0% [1.0, 5.7] | 3.0% [1.0, 5.9] |
| input→accel | 0.68 [−0.06, 1.44] | 0.70 [−0.06, 1.44] |

- **Why nothing moves: the 44 SEEDLingS children say little about λ in this model.** λ_s comes
  out with SD 0.83, against the ruler's 0.22. The ruler was estimated on far richer SEEDLingS
  data (`comp_prod`: comprehension and production, 142 items). So the data counted twice in
  exp. 46 were a small part of the likelihood. The exp. 46 worry was right in principle and
  ~zero in size.
- **What the interval now rests on is transport, not double counting.** [0.58, 1.38] is the
  SEEDLingS ruler applied to the other five studies. Those studies' own data lean lower. Backing
  the prior out of the posterior (normal approximation) gives a non-SEEDLingS likelihood of
  about **−0.16 ± 0.56**, 2.2 SD below the ruler. Check: combining that with λ_s's likelihood
  (≈ 1.29 ± 0.92) gives ≈ 0.27 ± 0.48, close to exp. 46's all-studies free fit (0.35 ± 0.43).
  So the pieces are coherent, and there is mild tension between the ruler and the
  non-SEEDLingS CDI data.

**Result 2: integrating out the unmeasured input did not fix the mixing.**

| bulk ESS (r̂) | exp. 46 ruler | 48 `lena_split` | exp. 46 pinned | 48 `fixed` |
|---|--:|--:|--:|--:|
| γ_in | 69 (1.095) | 170 (1.020) | 97 (1.017) | 114 (1.044) |
| β_k0 | 167 (1.017) | 66 (1.067) | 120 (1.024) | 64 (1.052) |
| β_xi | 259 (1.018) | 174 (1.024) | 149 (1.012) | 184 (1.014) |

- γ_in improves a little in `lena_split`, but neither run passes, and β_k0 (proc→accel) gets
  worse. In `fixed`, chain 2 adapted to a step size of 0.0033 (others 0.013) and hit treedepth
  10 on every draw. That chain is the 7.9 h wall time and its γ_in sits high (2.58 vs 2.03–2.11).
  Dropping it, γ_in reaches ess 144 / r̂ 1.008, and β_k0 stays at 59.
- **So the exp. 46 diagnosis was wrong.** The unmeasured children's latent input is not what
  holds γ_in back. The slow parameters are the acceleration and processing coefficients (β_k0,
  β_xi, γ_in at ESS 60–180). Every other scalar mixes fine (λ_d, δ, σ's at 500–4000). The
  scalars barely correlate with each other (|r| ≤ 0.29, except β_xi–σ_α 0.38). So the coupling is
  likely with child-level latents: ζ_raw (σ_ζ = 4.3, wide κ spread) and the latent RT z_rt0
  that β_k0 and β_xi multiply. Not tested.

**Conclusions.**
1. **The double-counting fix doesn't move λ_d.** The corrected ruler-prior result is
   λ_d 0.98 [0.58, 1.38], input→eff 0.34 [0.20, 0.49], input share 3.0% [1.0, 5.9]. This is
   usable as a "SEEDLingS-calibrated" sensitivity analysis next to λ = 1. Say that it
   transports the SEEDLingS ruler, and that the other studies' data alone lean lower
   (≈ −0.2 ± 0.6).
2. **Exp. 46 conclusions 1–4 stand.** λ = 1 is consistent with the data, not estimated by
   them. λ ≈ κ is ruled out. Fig. 4/5's narrow input intervals are the assumption.
3. **Input→accel still isn't reportable.** 0.70 [−0.06, 1.44] (split) and 0.77 [0.03, 1.54]
   (fixed). The interval sits on 0 and mixing is below the bar. Proc→accel (β_k0) is worse.
   The draft's acceleration-pathway claims (input *and* processing → κ) both need a fix to this
   geometry first.
4. The marginalized model is exact (it reproduces the pinned fit), so it can stay as a variant.
   It is not a mixing fix.

**Next.** (i) Find the slow direction. Rerun with z_rt0 / ζ_raw saved, and check β_k0's draws
against them and against the energy/step-size trace. (ii) Candidate fixes: centred κ residuals
for well-observed children, or a QR / standardized rt0 in κ. (iii) Fallback: longer chains.
Reaching ESS 400 on β_k0 needs ~6× the draws (≈ 30 h locally, or Sherlock). → Exp. 49: centring the child traits fixes it.
Fits: `fits/free_lambda_marg/fit_{lena_split,fixed}.rds` (gitignored), summaries
`fits/summaries/free_lambda_marg_{lena_split,fixed}.csv`.

## 🟢 49. Centred child traits fix the γ_in / β_k0 / β_xi mixing (2026-11-19)

**Question.** Exp. 48 showed that integrating out unmeasured input does not fix the slow
acceleration and processing coefficients (bulk ESS 60–180). Where is the slow direction, and
does a reparameterization remove it?

**Hypothesis.** Most children have 2+ CDI admins and ~2000 item responses, so the data pin each
child's (ξ_i, κ_i) much more tightly than σ_α / σ_ζ. In the non-centred model, κ_i = 1 + δ +
γ_in d_i + β_k0 rt0_i + σ_ζ ζ_raw_i. With κ_i fixed by data, a move in β_k0 (or γ_in, β_xi)
needs a coordinated, opposite move in ~400 ζ_raw_i. That is a narrow ridge: small step size,
long trajectories, slow drift. Non-centring is the right choice for weakly identified groups,
and the wrong one here.

**Setup.** Two fits on the exp. 48 bundle, λ_d pinned at 1 (`fixed`), 4 × 2000/1000, 2 threads
per chain, both at once. Driver `model/scripts/fit_free_lambda_marg.R` with `SAVE_LATENT=1`.
- **A (diagnostic):** the exp. 48 non-centred model (`MODEL=marg`), seed 2, saving ξ, κ, rt0,
  ζ_raw.
- **B (candidate fix):** `log_irt_long_proc_bilingual_free_lambda_cent.stan` (`MODEL=cent`).
  ξ_raw_i and κ_raw_i are parameters with the structural regression as their prior mean. The
  same sum-to-zero constraints hold (mean ξ = μ_r, mean κ = 1 + δ). rt0 is also integrated out
  for the 63 children with no LWL data. Unmeasured input stays integrated out as in exp. 48.

**Result.**

| | A: non-centred | B: centred |
|---|--:|--:|
| γ_in bulk / tail ESS (r̂) | 208 / 426 (1.014) | **2165 / 2828 (1.003)** |
| β_k0 | 128 / 255 (1.021) | **1931 / 2558 (1.002)** |
| β_xi | 156 / 353 (1.019) | **1455 / 2090 (1.001)** |
| σ_ζ / σ_α | 517 / 416 | 2811 / 2176 |
| step size | 0.009–0.014 | 0.025–0.029 |
| mean leapfrogs per draw | 317–625 | 127 (all chains) |
| draws at max treedepth | 148 (147 in one chain) | 0 |
| wall time | 6.4 h | **2.65 h** |

0 divergences in both. B passes the bar (R̂ < 1.01, bulk ESS > 400) on every reported scalar.
Its child traits have min bulk ESS 1695 and max r̂ 1.008.

**Diagnosis confirmed.**
- **The data pin the child traits tightly.** Posterior SD(κ_i)/σ_ζ has median 0.13 (IQR
  0.10–0.23); SD(ξ_i)/σ_α has median 0.05. The exception is the 34 single-admin children
  (ratio ≈ 0.97).
- **In A the child traits mix fine; only the coefficients are slow.** κ_i has bulk ESS 3000+
  and a median lag-10 autocorrelation of 0. β_k0 has lag-1 / lag-10 autocorrelation of 0.94 /
  0.71.
- **The slow direction is the coordinated move.** Across draws, β_k0 correlates −0.61 with the
  slope of ζ_raw on rt0. Every move in β_k0 is offset by a shift in the raw residuals that
  keeps κ_i in place.
- **The stuck chain recurs with a fresh seed.** One chain of A adapted to step size 0.009 and
  hit treedepth 10 on 147 draws (exp. 48's `fixed` had the same at 0.0033). Same geometry.

**Estimates (B, λ = 1) reproduce the pinned fit, now converged.**

| | exp. 46/48 pinned | 49 B centred |
|---|--:|--:|
| δ / σ_ζ / σ_α / σ_r | 10.29 / 4.29 / 1.84 / 0.35 | 10.29 / 4.30 / 1.84 / 0.35 |
| input→eff | 0.35 [0.31, 0.39] | 0.35 [0.31, 0.40] |
| proc→eff | −0.75 [−1.04, −0.46] | −0.75 [−1.04, −0.47] |
| **input→accel** | 0.77 [0.03, 1.54] (ess 115) | **0.72 [0.00, 1.46]** (ess 2020) |
| **proc→accel** | −0.39 [−1.01, 0.35] (ess 62) | **−0.40 [−1.03, 0.25]** (ess 1934) |
| proc share of ξ var | 14.3% | 14.3% [5.5, 24.9] |

**Conclusions.**
1. **Use the centred model for this family.** It is the same model, mixes 10–15× better on the
   coefficients and runs 2.4× faster. The non-centred form was wrong for children this
   well-measured.
2. **Input→accel is now a converged estimate,** and at λ = 1 it sits right on the edge of 0:
   0.72 [0.00, 1.46], P(> 0) ≈ 0.975. The draft's "input predicts acceleration" is borderline,
   not a clear effect. **Proc→accel is not distinguishable from 0:** −0.40 [−1.03, 0.25].
   (P(< 0) = 0.89.) Proc→eff (−0.75) is the robust processing effect.
3. B changed two things at once: centring, and integrating out rt0 for 63 children. The
   diagnosis (β_k0 vs ζ_raw at −0.61; tightly pinned κ_i) points at centring. The rt0 change
   touches 63 children and was not tested separately.

**Next.** Rerun `free` and `lena_split` with `MODEL=cent`. That gives a converged free λ_d and a
converged input→accel without the λ = 1 assumption (exp. 46 had γ_in at ess 115 there).
Fits: `fits/free_lambda_marg/fit_fixed{_latent,_cent_latent}.rds` (gitignored), summaries
`fits/summaries/free_lambda_marg_fixed{_latent,_cent_latent}.csv`.

## 🟢 50. Free and SEEDLingS-split λ on the centred model — all three λ settings converged (2026-11-19)

**Question.** Exp. 49 fixed the mixing with λ_d pinned at 1. Do the exp. 46 free-λ fit and the
exp. 48 split ruler-prior fit hold up once they converge? And how does input→accel look when it
does not lean on λ = 1?

**Setup.** `MODEL=cent` (exp. 49) with `free` (λ_d ~ N(1, 2)) and `lena_split` (λ_d ~ N(1.16,
0.22) for non-SEEDLingS children, λ_s ~ N(1, 2) for SEEDLingS). Same bundle, 4 × 2000/1000,
2 threads per chain, both at once: 2.0 h each. 0 divergences, 0 draws at max treedepth,
127 leapfrogs per draw, step size 0.026–0.031. Every reported scalar has R̂ ≤ 1.007 and bulk
ESS ≥ 670 (σ_r lowest).

**Result (centred model; exp. 49 for the pinned column).**

| | λ_d = 1 (exp. 49) | λ_d free | λ_d ruler, SEEDLingS split |
|---|--:|--:|--:|
| λ_d | 1 | **0.37 [−0.51, 1.22]** (ess 3607) | 0.99 [0.58, 1.40] (ess 4977) |
| λ_s (SEEDLingS) | — | — | 1.21 [−0.44, 2.89] |
| input→eff | 0.35 [0.31, 0.40] | 0.13 [−0.18, 0.43] | 0.35 [0.20, 0.49] |
| input share of ξ var | 3.0% [2.3, 4.0] | 1.0% [0.0, 4.5] | 3.1% [1.0, 5.9] |
| **input→accel** | 0.72 [0.00, 1.46] | **0.86 [0.05, 1.62]** | 0.73 [−0.02, 1.48] |
| P(γ_in > 0) | 0.975 | 0.981 | 0.971 |
| proc→eff | −0.75 [−1.04, −0.47] | −0.78 [−1.06, −0.50] | −0.75 [−1.01, −0.47] |
| proc→accel | −0.40 [−1.03, 0.25] | −0.39 [−1.02, 0.24] | −0.39 [−1.02, 0.26] |
| P(β_k0 < 0) | 0.89 | 0.89 | 0.88 |
| γ_in / β_k0 bulk ESS | 2165 / 1931 | 2735 / 2336 | 2437 / 1687 |
| δ / σ_ζ / σ_α / σ_r | 10.29 / 4.30 / 1.84 / 0.35 | 10.29 / 4.26 / 1.84 / 0.35 | 10.29 / 4.30 / 1.84 / 0.35 |

- **The non-centred estimates were right; only their precision claims were shaky.** Free λ_d
  0.37 ± 0.44 vs exp. 46's 0.35 ± 0.43 (ess 212 → 3607). P(λ_d < 1) = 0.92, P(λ_d > 0) = 0.81,
  chain means 0.36–0.39. Split λ_d 0.99 ± 0.21 vs exp. 48's 0.98 ± 0.21. So exp. 46/48's λ
  conclusions now rest on converged fits: λ = 1 is consistent with the data, not estimated by
  them; λ ≈ κ is ruled out (λ = 11 is > 20 posterior SDs away); the ruler-prior interval is the
  transported SEEDLingS ruler.
- **Input→accel does not depend on λ.** 0.72–0.86 across the three settings, P(> 0) 0.97–0.98,
  lower bounds −0.02 to 0.05. corr(λ_d, γ_in) = −0.23 (free), −0.14 (split). With λ free,
  input→accel's interval is wider than exp. 46's poorly mixed [0.19, 1.53]: that interval was
  too narrow. The interval for the slope itself (γ_in, κ units per log-unit of input) is wide:
  2.4 [0.1, 4.5] (free).
- **Proc→accel is −0.39 in every setting with P(< 0) ≈ 0.88.** Not distinguishable from 0.
  Proc→eff (−0.75 to −0.78) is the robust processing effect and is also λ-independent.

**Conclusions (supersede exp. 46/48's input→accel and proc→accel notes).**
1. **All three λ settings now meet the convergence bar,** so the λ question and the
   acceleration pathway are separate: one doesn't drive the other.
2. **Input→acceleration is a consistent but borderline positive effect.** About 0.7–0.9 units
   of κ per SD of input (σ_ζ ≈ 4.3), with the 95% interval touching 0 in two of three settings. Report it
   as a lean (P ≈ 0.97–0.98), not a finding. Note that it holds whether or not λ = 1.
3. **Processing→acceleration is not supported** (P ≈ 0.88). Processing acts on efficiency.
4. **λ:** report λ = 1 as an assumption. Give the free (0.37 [−0.51, 1.22]) and SEEDLingS-split
   ruler (0.99 [0.58, 1.40]) fits beside it. The free fit's input→eff interval [−0.18, 0.43]
   is what the CDI data alone say.
5. **Method:** use the centred model (`MODEL=cent`) for this model family; the non-centred
   fits' point estimates hold, but their ESS (60–200) does not support reporting intervals.

**Next.** Refit the paper's three Fig 4 arms (joint / io-only / proc-only) centred: exp. 51.

Fits: `fits/free_lambda_marg/fit_{free,lena_split}_cent.rds` (gitignored), summaries
`fits/summaries/free_lambda_marg_{free,lena_split}_cent.csv`.

## 🟢 51. The paper's three Fig 4 arms, centred — Fig 4 holds; the separate models move slightly (2026-11-20)

**Question.** Fig 4 B compares the joint io+proc model against two separate models (io-only,
proc-only). Those three fits are non-centred, the parameterization exp. 49 showed mixes badly
for the acceleration coefficients. Do the published numbers survive a converged refit?

**Setup.** One file, `log_irt_long_proc_bilingual_free_lambda_cent.stan`, with data switches
`use_input` / `use_proc` (3ee3051). Arms: joint (1/1) ↔ `joint_io_proc_lean_d2_enct`;
io-only (1/0) ↔ `_io_d0_enct` (`log_irt_long_io_count.stan`); proc-only (0/1) ↔ `_proc_d2_enct`
(`log_irt_long_proc_count.stan`). A switched-off channel is absent, not integrated out. λ_d = 1
(mode `fixed`), priors as `fit_joint_io_proc_lean.R` rung 2, τ = 1. rstan, 4 × 2000/1000,
1 thread per chain, three arms at once: 3.9 h (joint), 4.6 h (io), 3.9 h (proc).
All three arms: 0 divergences, 0 draws at max treedepth, max R̂ 1.004, min bulk ESS 831
(joint σ_r), 1107 (io), 1562 (proc).

**Result.** Faster processing is sign-flipped to positive, as in the figure. Published = values
in the committed `paper/cache/fig_io_imputed_proc.rds`.

| | Joint, published | Joint, centred | Separate, published | Separate, centred |
|---|--:|--:|--:|--:|
| Input → efficiency | 0.35 [0.31, 0.40] | 0.35 [0.31, 0.40] | 0.35 [0.31, 0.40] | 0.35 [0.31, 0.40] |
| Processing → efficiency | 0.76 [0.46, 1.04] | 0.75 [0.46, 1.02] | 0.82 [0.53, 1.09] | 0.80 [0.52, 1.07] |
| Input → acceleration | 0.73 [0.02, 1.42] | 0.73 [−0.00, 1.47] | 0.76 [−0.11, 1.55] | **0.84 [0.12, 1.54]** |
| Processing → acceleration | 0.38 [−0.22, 0.99] | 0.40 [−0.25, 1.06] | 0.50 [−0.21, 1.07] | 0.52 [−0.10, 1.15] |

- P(input → accel > 0): 0.975 joint, 0.990 io-only. P(processing → accel > 0): 0.884 joint,
  0.946 proc-only. Processing → efficiency > 0 in every draw of both arms.
- Schematic inputs match the published ones: κ_pop = 1 + δ = 11.29 (11.3), σ_ξ 2.02 (2.02),
  σ_κ 4.40 (4.4).
- **Joint:** every published mean is reproduced to ±0.02. The acceleration intervals widen by
  0.05–0.07 and input → accel's lower bound moves from 0.02 to −0.003. That matches the joint
  λ = 1 fit in exp. 49 (0.72 [0.00, 1.46]).
- **io-only:** input → accel rises 0.08 and its interval narrows, so it now excludes 0
  ([0.12, 1.54] vs [−0.11, 1.55]). The published io-only summary is on Sherlock, so its ESS
  can't be checked here; the shift is within what exp. 49's poorly mixed non-centred fits
  showed (bulk ESS 128–208 for γ_in, β_k0, β_xi).
- **Joint vs separate:** each acceleration effect is ~0.1 smaller in the joint model (input
  0.73 vs 0.84; processing 0.40 vs 0.52), as in the published figure. The efficiency
  effects barely move. Each separate arm lets its one predictor absorb some of what the
  other explains; the factorization story in Fig 4 is unchanged.
- **Exp. 49 caveat 3, partly answered:** the io-only arm has no processing channel and so no
  rt0 to integrate out. Centring alone gives it γ_in bulk ESS 3099 and no treedepth hits.
  There is no local non-centred io-only rstan fit to compare against, so this shows centring
  alone suffices, not that rt0 marginalization had no effect in the joint model.

**Conclusions.**
1. **Fig 4 B's joint arm needs no substantive change.** Swap in the centred numbers; the only
   visible differences are slightly wider acceleration intervals.
2. **Input → acceleration stays borderline in the joint model** (P 0.975, lower bound ≈ 0) and is
   clearer in the io-only model (P 0.99). The text should lead with the joint estimate.
3. **Processing → acceleration is not supported** in either arm (P 0.88 joint, 0.95 proc-only).
   Processing → efficiency is robust.
4. The rebuild can't run locally: `paper/build_fig_io_cache.R` also needs panel A's six
   imputed `_2k` anchor summaries, which are on Sherlock.

**Next.** Point `build_fig_io_cache.R` at the `_cent` arm summaries (a tag-suffix option) and
rebuild the cache where the panel A anchors exist. Then draft the Fig 4 / acceleration text
changes for Mike.

Fits: `fits/free_lambda_marg/fit_fixed{,_io,_proc}_cent.rds`; paper-format exports
`fits/summaries/joint_io_proc_lean{,_io,_proc}_d{2,0,2}_enct_cent.{summary,draws}.rds` (all
gitignored); summaries `fits/summaries/free_lambda_marg_fixed{,_io,_proc}_cent.csv`.
