# Recommended edits to the input paper (input section)

GK, 2026-12-05. Suggestions for `paper/input_paper.qmd`, based on journal entries 46–51. Nothing
in the paper has been changed. Line numbers refer to the file at commit 5a4d78d.

All numbers below are posterior means [95% CI] from the converged, centred fits (journal 49–51).
Fig 4's cache still holds the earlier non-centred fits. Rebuilding it from the
`joint_io_proc_lean{,_io,_proc}_d{2,0,2}_enct_cent` summaries needs the panel A anchors on Sherlock.
After that rebuild, the figure and these numbers agree.

## Why these edits

1. **Input → efficiency is fixed by an assumption.** The model sets input's coefficient on
   efficiency (λ) to 1. Fig 4 B's 0.35 [0.31, 0.40] is therefore σ_r, the SD of input, not an
   estimated effect. Estimated from the data, λ = 0.37 [−0.51, 1.22] and input → efficiency is
   0.13 [−0.18, 0.43] (journal 46, 50).
2. **The data rule out λ ≈ κ.** λ = 11 is more than 20 posterior SDs away. Between children,
   extra input buys at most roughly the pure-accumulator return, not the return that acceleration
   with age would suggest (journal 46, 50).
3. **Input → acceleration is borderline.** Converged, the joint model gives 0.73 [−0.00, 1.47],
   P(> 0) = 0.975. The earlier "credibly positive" readings came from fits below the convergence
   bar (bulk ESS 60–200). The estimate holds across λ settings: 0.72–0.86 (journal 49–51).
4. **Processing → acceleration is not supported:** 0.40 [−0.25, 1.06], P(> 0) = 0.88. The draft
   already says this; the converged fits confirm it (journal 49–51).
5. **The panel C meta-analysis agreement also assumes λ = 1.** The imputed model uses
   ξ_i = log(r_i) + log(α_i). With λ estimated, the input share of efficiency variance is
   1.0% [0.0, 4.5] (journal 46).

## What is fitted and what is fixed

The SEEDLingS data are used to fit σ_r, the SD of input. They are not used to fit the
coefficient. Checked 2026-12-05 in the published models and the SI:

- **The coefficient is fixed at 1 in every published model.** Each one writes
  `xi = mu_r + log_r_dev + ... + log_alpha`, and its generated `var_input_xi` is `square(sigma_r)`:
  - `log_irt_long_proc_dp_joint_lean.stan`
  - `log_irt_long_proc_bilingual.stan`
  - `log_irt_long_io_count.stan`
  - the pooled `log_irt_io_pooled.stan`
  - the imputed models: ξ_i = log r_i + log α_i
- **The SI says so too.** The graphical-model caption in `full_supplemental.qmd` (line 179) says
  input "loads on both efficiency (coefficient 1) and acceleration (γ_in)".
- **σ_r is fitted.** In the joint and pooled models it is estimated from the observed LENA and
  head-camera input. SEEDLingS matters here: in `log_irt_io_pooled.stan`, its ~13 daylong
  recordings per child pin the LENA measurement noise, which identifies σ_r for the sparser AM2018
  and FMW2013 samples. Bergelson 2018 (SEEDLingS) is also one of the σ_r anchors in the SI input
  rate table (σ_r 0.36), used for the imputed models.
- **γ_in (input → acceleration) is fitted.**
- **The only SEEDLingS-fitted input coefficient is GK's.** λ_c = 1.16 [0.81, 1.69] comes from the
  `comp_prod` model in GK's `standard-model` repo. Journal 46/48 used it as the "ruler" prior.

So Fig 4 B's input → efficiency (0.35) is a fitted σ_r times an assumed coefficient of 1. The
edits below keep that distinction.

## Edits

### 1. Model section footnote (line 199)

**Current:**
> There is no coefficient on $d_i$ as this term enters the accumulator model directly as part of
> the overall rate of language accumulation.

**Suggested:**
> The coefficient on $d_i$ in the efficiency equation is fixed at 1, because in the accumulator
> model input enters directly as part of the overall rate of language accumulation. This is an
> assumption rather than an estimate: when we let the coefficient ($\lambda$) be estimated, the
> vocabulary data constrain it only weakly ($\lambda$ = 0.37 [−0.51, 1.22]; SI: Sensitivity to the
> Input Coefficient). They are consistent with $\lambda = 1$, but they do rule out much larger
> values such as $\lambda \approx \kappa$, which would hold if ability tracked the cumulative number
> of words heard rather than age.

**Reason:** the current wording implies there is nothing to estimate. Points 1–2 above.

### 2. Results heading (line 221)

**Current:** "Input predicts both efficiency and acceleration, while processing speed relates
only to efficiency"

**Suggested:** "Processing speed relates to efficiency; input relates tentatively to acceleration"

**Reason:** input → efficiency is the λ = 1 assumption, and input → acceleration's interval
reaches zero (points 1 and 3).

### 3. Fig 4 B paragraph (line 344)

**Current:**
> … The model shows a strong relationship between observed word recognition speed and
> efficiency, but a much smaller, non-significant relationship to acceleration. In contrast,
> input was more balanced between channels.

**Suggested:**
> … The model shows a strong relationship between observed word recognition speed and efficiency
> (0.75 [0.46, 1.02] logits per SD of faster processing), but a much smaller relationship to
> acceleration whose interval includes zero (0.40 [−0.25, 1.06] in units of $\kappa$). Input's
> estimated relationship to acceleration was larger than processing's, 0.73 [−0.00, 1.47] units of
> $\kappa$ per SD of input, but the lower end of its interval lies near zero, so we treat it as
> suggestive rather than established. For scale, the between-child SD of acceleration is about
> 4.4. Fitting input-only and processing-only models separately gave the same pattern
> (@fig-io-partition B), so the two predictors are not simply trading off against each other.
>
> Input's relationship to efficiency (0.35 [0.31, 0.40]) needs a different reading. Because the
> coefficient on $d_i$ is fixed at 1, this value is the estimated SD of input ($\sigma_r$) rather
> than an estimated effect, and its narrow interval reflects the assumption. When the coefficient
> is estimated from the data, input's relationship to efficiency is 0.13 [−0.18, 0.43]; anchoring
> the coefficient to an external estimate from SEEDLingS home recordings gives 0.35 [0.20, 0.49]
> (SI: Sensitivity to the Input Coefficient). The relationship of input to acceleration is
> essentially unchanged across these choices.

**Reason:** "more balanced between channels" doesn't say what the input estimates are or how
certain they are. Points 1, 3 and 4.

**Notes:**
- Fig 4 B rescales acceleration by log(30/21) = 0.357 for plotting. The values above are raw, in
  κ units per SD, so the text should name the units, or the figure caption should mention the
  rescale.
- The separate models: input-only gives input → acceleration 0.84 [0.12, 1.54];
  processing-only gives processing → acceleration 0.52 [−0.10, 1.15] (journal 51).
- The "anchoring" value uses the SEEDLingS LENA ruler as a prior on λ for the other five studies
  only, so SEEDLingS isn't counted twice (journal 48, 50). Those studies' own data lean lower,
  about −0.2 ± 0.6.

### 4. Panel C heading (line 347)

**Current:** "Population input-related variation corresponds to meta-analytic estimates"

**Suggested:** "Population input-related variation is consistent with meta-analytic estimates"

### 5. Panel C closing sentence (line 357)

**Current:**
> This consistency both supports the overall plausibility of the model and provides a second route
> for estimating the significant but modest contribution of input quantity to variation in
> children's outcomes.

**Suggested:**
> This agreement should be read with two caveats. First, it depends on the same assumption as the
> model above, that input enters efficiency with a coefficient of 1; with the coefficient
> estimated, the input share of efficiency variance in the joint model is 1.0% [0.0, 4.5].
> Second, the model's share is the variance of a latent trait, whereas the meta-analytic value is
> the variance explained in an observed vocabulary measure. With those caveats, the agreement shows
> that the model is consistent with a modest contribution of input quantity to variation in
> children's outcomes, and it gives a second route to estimating that contribution.

**Reason:** the agreement is partly built in by λ = 1 (point 5). Also, "significant" has no
test behind it here.

### 6. Discussion (line 374)

**Current:**
> Evidence about language input and processing suggest that while language processing relates
> primarily to differences in efficiency, language input variation appears to affect both Thus,
> our model identifies a channel by which experience might compound across development.

**Suggested:**
> Evidence about language input and processing suggests that language processing relates
> primarily to differences in efficiency. Input variation may relate to acceleration as well,
> though that estimate is uncertain. If it holds, our model identifies a channel by which
> experience might compound across development. Our data also constrain how input enters
> efficiency: a given amount of extra input appears to buy at most roughly what a pure accumulator
> would predict, not the much larger return that acceleration with age would suggest.

**Reason:** makes the compounding claim conditional (point 3), adds the λ ≈ κ result (point 2),
and fixes the run-on "affect both Thus".

### 7. Methods, "Input and processing models" (line 380): add an estimation paragraph

**Suggested:**
> Because most children contribute several CDI administrations (and thousands of item responses),
> the data determine each child's efficiency and acceleration far more precisely than the
> population SDs do. We therefore parameterized each child's efficiency and acceleration directly
> (a centred parameterization), with the regression on input and processing as their prior mean;
> children's unmeasured input or processing was integrated out analytically. The more common
> non-centred form produced slow mixing for the acceleration coefficients in these data. All
> reported parameters met $\hat{R} < 1.01$ and bulk effective sample size $> 400$.

**Reason:** journal 49. This is accurate only once Fig 4 is rebuilt from the centred fits.

## Also needed

- **SI section "Sensitivity to the Input Coefficient":** edits 1 and 3 point to it. Its content
  is in journal 46, 48 and 50:
  - λ free: 0.37 [−0.51, 1.22];
  - λ with the SEEDLingS ruler, SEEDLingS split out: 0.99 [0.58, 1.40];
  - the λ ≈ κ bound;
  - input → acceleration across the three λ settings.
- **Fig 4 caption:** it is currently empty. It should state that input's efficiency coefficient is
  fixed at 1, and mention the acceleration rescale.
- **Optional, inline values:** the paper could read these numbers instead of hard-coding them.
  Fig 4 values come from `io_fig$panelB_arms`, which has medians. The λ sensitivity values come
  from the committed `fits/summaries/free_lambda_marg_{free,lena_split}_cent.csv`.
