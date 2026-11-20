// CENTRED variant of log_irt_long_proc_bilingual_free_lambda_marg.stan (journal 49).
// Same generative model as the _marg variant (input integrated out for unmeasured children,
// optional lambda split), with two changes aimed at the slow mixing of gamma_in / beta_k0 / beta_xi:
//
// 1. CENTRED child traits. xi_raw_i and kappa_raw_i are parameters with the structural regression
//    as their prior mean; the non-centred _marg model writes them as mean + sigma * raw. Most
//    children have 2+ CDI admins and ~2000 item responses, so each child's (xi, kappa) is pinned by
//    its data far more tightly than sigma_alpha / sigma_zeta (4.3). Non-centred, a move in a
//    regression coefficient then needs a coordinated move in ~400 tightly constrained raw effects;
//    centred, the coefficients are a regression on the child traits. Centring constraints as before:
//      xi    = xi_raw    - mean(xi_raw)    + mu_r        (so mean(xi) = mu_r)
//      kappa = kappa_raw - mean(kappa_raw) + 1 + delta   (so mean(kappa) = 1 + delta)
//    (the common shift of xi_raw / kappa_raw is set by the prior alone).
// 2. Processing RT (rt0) also integrated out for children with no LWL data, as input is: their
//    (xi, kappa) prior covariance gains sigma_rt0^2 * w w', w = (beta_xi, beta_k0). rt0 is explicit
//    (non-centred; weakly identified per child) and centred over LWL children only.
// Per child: (xi_raw, kappa_raw) ~ N2(m_i, Sigma_i),
//   m_i     = (mu_r + [inp] lam d_i + [lwl] beta_xi rt0_i,  1 + delta + [inp] gamma_in d_i + [lwl] beta_k0 rt0_i)
//   Sigma_i = diag(sigma_alpha^2, sigma_zeta^2) + [!inp] sigma_r^2 v v' + [!lwl] sigma_rt0^2 w w',
//   v = (lambda_d, gamma_in).
//
// 3. Channel switches use_input / use_proc (data, 0/1) give the paper's three factorization arms
//    from this one file: joint (1/1), io-only (1/0; = log_irt_long_io_count.stan) and proc-only
//    (0/1; = log_irt_long_proc_count.stan). A switched-off channel is absent, not integrated out:
//    its likelihood is skipped, no child counts as measured on it, it adds nothing to Sigma_i, and
//    its parameters (sigma_r, gamma_in, ... or sigma_rt0, beta_xi, ...) sample their priors and are
//    zeroed in the generated variance shares. Run the io-only arm with lambda_d pinned at 1.
//
// Driver: model/scripts/fit_free_lambda_marg.R (MODEL=cent, ARM=joint|io|proc)
//
// ---- description of the parent (_marg) model follows ----
// MARGINALIZED FREE-LAMBDA variant of log_irt_long_proc_bilingual_free_lambda.stan (journal 48).
// Same generative model; two changes:
//
// 1. Unmeasured children's input deviation is integrated out (exact). For a child with no
//    recordings, d_i ~ N(0, sigma_r) enters only through (lambda*d_i + log_alpha_i,
//    gamma_in*d_i + zeta_i), so their joint child effect is bivariate normal with
//      Sigma = diag(sigma_alpha^2, sigma_zeta^2) + sigma_r^2 * [lambda, gamma_in]' [lambda, gamma_in]
//    and is drawn non-centred as cholesky(Sigma) * (log_alpha_raw_i, zeta_raw_i)'. This removes the
//    ~194 latent d_i that the parent model infers only from those children's own CDI curves, which
//    couple to gamma_in and make it mix slowly (ess 69-115 at 4000 draws). Measured children keep an
//    explicit d_i (centred within study over measured children). Centring: the parent centres d
//    within study (over all children) and log_alpha, zeta over all children; here the total child
//    deviations of xi and kappa are centred over all children. Same sum-to-zero on the totals; the
//    within-study constraint now applies to measured children only.
// 2. Optional separate lambda for one study (lambda_split_study > 0): children of that study get
//    lambda_s ~ N(1, 2) instead of lambda_d. Used to keep SEEDLingS out of a lambda_d prior that was
//    itself estimated on SEEDLingS (the LENA ruler). 0 = one shared lambda_d (parent model).
//    Every child of the split study must have recordings (true for SEEDLingS, study 6).
//
// Driver: model/scripts/fit_free_lambda_marg.R
//
// Longitudinal log-linear IRT + LWL ladder -- the "BILINGUAL lean" (bi-lean) model.
//
// = the io-proc lean model + a SUMSCORE count branch (Spanish + sumscore extension).
// Bilingual item difficulties need NO model change: English and Spanish items just get
// distinct lexical-class groups (cc / C set by the bundle), so each language's delta_j forms
// its own hierarchy while the population geometry (mu_r, kappa_pop, gamma_in, beta_xi, sigmas)
// is SHARED across languages. The only addition: a sumscore admin (k of n produced on a form)
// enters as a Normal-approx Poisson-binomial over that form's items --
//   k ~ Normal( sum_j p_j, sqrt(sum_j p_j(1-p_j)) ),  p_j = inv_logit(theta_i(age) - delta_j).
// (Lean model description follows.)
//
// Measurement core is a RASCH accumulator (common item discrimination). Three latent child
// traits, each with its own measurement model:
//   vocabulary (CDI):  y ~ Bernoulli_logit( xi_i + log_H + kappa_i*log(age/a0) - delta_j )
//   processing (LWL):  log_rt ~ N( tau_s[study] + rt0_i + psi*log(age/a0), sigma_lwl )   [level-only]
//   input (recordings): log_input ~ N( mu_r_s[study] + d_i, sigma_meas[instr] )
// Structural model linking the traits (RAW coefficients; driver sets per-SD prior SDs):
//   xi_i    = mu_r + d_i + beta_xi*rt0_i + log_alpha_i
//   kappa_i = (1+delta) + gamma_in*d_i + beta_k0*rt0_i + zeta_i
//
// Phase-0 verified (50x50 subsample, 21/21 scalars match the prior _mm lean): item
// discrimination lambda removed (was pinned ~1 -> exact Rasch), developmental start time s
// removed (was pinned ~0; the (s,delta) ridge is gone), word-frequency offset log_p removed
// (item_offset = -delta_j). delta (acceleration) prior widened by the driver. Lexical-class
// difficulty hierarchy (mu_c/tau_c, C from bundle) retained; C=1 collapse verified-equivalent
// but not adopted.

functions {
  real partial_sum_lpmf(array[] int y_slice, int start, int end,
                        array[] int aa, array[] int jj,
                        vector admin_base, vector item_offset) {
    int ns = end - start + 1;
    vector[ns] eta;
    for (i in 1:ns) {
      int o = start + i - 1;
      eta[i] = admin_base[aa[o]] + item_offset[jj[o]];   // Rasch: no lambda
    }
    return bernoulli_logit_lpmf(y_slice | eta);
  }
}

data {
  int<lower=1> N;
  int<lower=1> grainsize;
  int<lower=1> A;
  int<lower=1> I;
  int<lower=1> J;
  int<lower=1> C;
  int<lower=1> S;

  array[N] int<lower=1, upper=A> aa;
  array[N] int<lower=1, upper=J> jj;
  array[A] int<lower=1, upper=I> admin_to_child;
  array[J] int<lower=1, upper=C> cc;
  array[N] int<lower=0, upper=1> y;
  array[I] int<lower=1, upper=S> study_of_child;

  vector[A] admin_age;

  real log_H;
  real<lower=0> a0;

  real mu_r;
  real mu_mu_c;
  real<lower=0> sigma_mu_c;

  real delta_prior_mean;
  real<lower=0> delta_prior_sd;
  real<lower=0> sigma_zeta_prior_sd;
  real<lower=0> sigma_alpha_prior_sd;

  // ---- LWL processing side (LEVEL-ONLY: rt0 + global psi) ---- //
  int<lower=0> N_lwl;
  array[N_lwl] int<lower=1, upper=I> lwl_to_child;
  vector[N_lwl] lwl_log_age;
  vector[N_lwl] lwl_log_rt;

  real mu_rt_prior_mean;
  real<lower=0> mu_rt_prior_sd;
  real psi_prior_mean;
  real<lower=0> mu_rtslope_prior_sd;
  real sigma_rt0_prior_mean;
  real<lower=0> sigma_rt0_prior_sd;
  real sigma_lwl_prior_mean;
  real<lower=0> sigma_lwl_prior_sd;

  // ---- Observed-input measurement model ---- //
  int<lower=0> V_obs;
  array[V_obs] int<lower=1, upper=I> rec_to_child;
  vector[V_obs] log_input_obs;
  int<lower=1> n_instr;
  array[V_obs] int<lower=1, upper=n_instr> instr_of_rec;
  real sigma_r_prior_mean;
  real<lower=0> sigma_r_prior_sd;
  vector[S] mu_r_s_prior_mean;
  real<lower=0> mu_r_s_prior_sd;
  real<lower=0> sigma_meas_prior_sd;

  // ---- Ladder regression coefficient prior SDs (driver sets tau/sigma_ref) ---- //
  real<lower=0> gamma_in_prior_sd;
  real<lower=0> beta_xi_prior_sd;
  real<lower=0> beta_k0_prior_sd;
  real lambda_d_prior_mean;
  real<lower=0> lambda_d_prior_sd;
  int<lower=0, upper=S> lambda_split_study;            // 0 = shared lambda_d
  int<lower=0, upper=1> use_input;                     // 0 = no input channel (proc-only arm)
  int<lower=0, upper=1> use_proc;                      // 0 = no processing channel (io-only arm)

  // ---- Sumscore count likelihood (Poisson-binomial, Normal-approx over a form's items) ---- //
  int<lower=0> n_sum;                                  // sumscore admins (ELENA-WS, HABLA, ...)
  array[n_sum] int<lower=1, upper=I> sum_child;
  vector[n_sum] sum_log_age;                           // log(age / a0)
  array[n_sum] int<lower=0> sum_k;                     // observed words produced
  array[n_sum] int<lower=1> sum_form;                  // index into the form item-sets
  int<lower=0> n_forms;
  int<lower=0> n_form_items;                           // flattened (form -> item) membership
  array[n_form_items] int<lower=1, upper=J> form_item;
  array[n_forms] int<lower=1> form_start;              // 1-based start of each form's block
  array[n_forms] int<lower=0> form_len;                // n items on each form
}

transformed data {
  array[I] int has_input = rep_array(0, I);
  if (use_input == 1) for (v in 1:V_obs) has_input[rec_to_child[v]] = 1;
  int I_m = sum(has_input);
  array[I_m] int meas_idx;
  {
    int k = 0;
    for (i in 1:I) if (has_input[i] == 1) { k += 1; meas_idx[k] = i; }
  }
  array[I] int has_lwl = rep_array(0, I);
  if (use_proc == 1) for (n in 1:N_lwl) has_lwl[lwl_to_child[n]] = 1;
  int I_l = sum(has_lwl);
  array[I] int lwl_pos = rep_array(0, I);           // position in z_rt0, 0 if no LWL
  {
    int k = 0;
    for (i in 1:I) if (has_lwl[i] == 1) { k += 1; lwl_pos[i] = k; }
  }
  if (lambda_split_study > 0)
    for (i in 1:I)
      if (study_of_child[i] == lambda_split_study && has_input[i] == 0)
        reject("lambda_split_study has a child without recordings; the marginal branch assumes lambda_d");
}

parameters {
  vector[I_l] z_rt0;                   // LWL children only
  real<lower=0> sigma_rt0;

  vector[I] xi_raw;                    // centred child traits
  vector[I] kappa_raw;
  real<lower=0> sigma_alpha;
  real<lower=0> sigma_zeta;

  vector[I_m] z_r;                     // measured children only
  real<lower=0> sigma_r;
  vector[S] mu_r_s;
  vector<lower=0>[n_instr] sigma_meas;

  vector[S] tau_s;
  real psi;

  vector[J] delta_j_raw;
  vector[C] mu_c;
  vector<lower=0>[C] tau_c;

  real delta;
  real<lower=0> sigma_lwl;

  real gamma_in;
  real beta_xi;
  real beta_k0;
  real lambda_d;
  real lambda_s;                       // split study's lambda (samples its prior when unused)
}

transformed parameters {
  vector[I] rt0 = rep_vector(0, I);                // 0 (unused) for children without LWL
  if (I_l > 0) {
    vector[I_l] r = sigma_rt0 * z_rt0;
    r = r - mean(r);
    for (i in 1:I) if (has_lwl[i] == 1) rt0[i] = r[lwl_pos[i]];
  }

  // measured children: explicit input deviation, centred within study over measured children
  vector[I] log_r_dev = rep_vector(0, I);          // 0 (unused) for unmeasured children
  {
    vector[S] ssum = rep_vector(0, S);
    vector[S] scnt = rep_vector(0, S);
    for (k in 1:I_m) { int s = study_of_child[meas_idx[k]]; ssum[s] += z_r[k]; scnt[s] += 1; }
    for (k in 1:I_m) {
      int s = study_of_child[meas_idx[k]];
      log_r_dev[meas_idx[k]] = sigma_r * (z_r[k] - ssum[s] / scnt[s]);
    }
  }

  vector[I] xi    = xi_raw - mean(xi_raw) + mu_r;
  vector[I] kappa = kappa_raw - mean(kappa_raw) + 1 + delta;

  vector[J] delta_j;
  for (j in 1:J) delta_j[j] = mu_c[cc[j]] + tau_c[cc[j]] * delta_j_raw[j];

  vector[A] admin_base;
  for (a in 1:A) {
    int ch = admin_to_child[a];
    admin_base[a] = xi[ch] + log_H + kappa[ch] * log(fmax(admin_age[a], 0.01) / a0);
  }
  vector[J] item_offset;
  for (j in 1:J) item_offset[j] = -delta_j[j];          // no frequency term
}

model {
  z_rt0     ~ std_normal();
  sigma_rt0 ~ normal(sigma_rt0_prior_mean, sigma_rt0_prior_sd);

  // child traits: bivariate normal per child, covariance by which latents are integrated out
  {
    real va = square(sigma_alpha);
    real vz = square(sigma_zeta);
    real vr = square(sigma_r);
    real vt = square(sigma_rt0);
    real lp = 0;
    for (i in 1:I) {
      int inp = has_input[i];
      int lw  = has_lwl[i];
      real lam = (lambda_split_study > 0 && study_of_child[i] == lambda_split_study)
                 ? lambda_s : lambda_d;
      real m1 = mu_r + (inp == 1 ? lam * log_r_dev[i] : 0) + (lw == 1 ? beta_xi * rt0[i] : 0);
      real m2 = 1 + delta + (inp == 1 ? gamma_in * log_r_dev[i] : 0) + (lw == 1 ? beta_k0 * rt0[i] : 0);
      int mi = (inp == 0 && use_input == 1);         // input integrated out for this child
      int ml = (lw == 0 && use_proc == 1);           // rt0 integrated out for this child
      real s11 = va + (mi == 1 ? square(lambda_d) * vr : 0) + (ml == 1 ? square(beta_xi) * vt : 0);
      real s21 =      (mi == 1 ? lambda_d * gamma_in * vr : 0) + (ml == 1 ? beta_xi * beta_k0 * vt : 0);
      real s22 = vz + (mi == 1 ? square(gamma_in) * vr : 0) + (ml == 1 ? square(beta_k0) * vt : 0);
      real L11 = sqrt(s11);
      real L21 = s21 / L11;
      real L22 = sqrt(s22 - square(L21));
      real r1 = (xi_raw[i] - m1) / L11;
      real r2 = (kappa_raw[i] - m2 - L21 * r1) / L22;
      lp += -0.5 * (square(r1) + square(r2)) - log(L11) - log(L22);
    }
    target += lp;
  }
  sigma_alpha   ~ normal(0, sigma_alpha_prior_sd);
  sigma_zeta    ~ normal(0, sigma_zeta_prior_sd);

  z_r        ~ std_normal();
  sigma_r    ~ normal(sigma_r_prior_mean, sigma_r_prior_sd);
  mu_r_s     ~ normal(mu_r_s_prior_mean, mu_r_s_prior_sd);
  sigma_meas ~ normal(0, sigma_meas_prior_sd);

  tau_s ~ normal(mu_rt_prior_mean, mu_rt_prior_sd);
  psi   ~ normal(psi_prior_mean, mu_rtslope_prior_sd);

  delta_j_raw ~ std_normal();
  mu_c  ~ normal(mu_mu_c, sigma_mu_c);
  tau_c ~ normal(0, 1);

  delta     ~ normal(delta_prior_mean, delta_prior_sd);
  sigma_lwl ~ normal(sigma_lwl_prior_mean, sigma_lwl_prior_sd);

  gamma_in ~ normal(0, gamma_in_prior_sd);
  beta_xi  ~ normal(0, beta_xi_prior_sd);
  beta_k0  ~ normal(0, beta_k0_prior_sd);
  lambda_d ~ normal(lambda_d_prior_mean, lambda_d_prior_sd);
  lambda_s ~ normal(1, 2);

  target += reduce_sum(partial_sum_lpmf, y, grainsize,
                       aa, jj, admin_base, item_offset);

  if (N_lwl > 0 && use_proc == 1) {
    vector[N_lwl] lwl_mean;
    for (n in 1:N_lwl) {
      int ch = lwl_to_child[n];
      int st = study_of_child[ch];
      lwl_mean[n] = tau_s[st] + rt0[ch] + psi * lwl_log_age[n];
    }
    lwl_log_rt ~ normal(lwl_mean, sigma_lwl);
  }

  if (V_obs > 0 && use_input == 1) {
    vector[V_obs] in_mean;
    vector[V_obs] in_sd;
    for (v in 1:V_obs) {
      int ch = rec_to_child[v];
      in_mean[v] = mu_r_s[study_of_child[ch]] + log_r_dev[ch];
      in_sd[v]   = sigma_meas[instr_of_rec[v]];
    }
    log_input_obs ~ normal(in_mean, in_sd);
  }

  // ---- Sumscore count likelihood: k ~ Binomial(n, mean produced rate over the form's items) ---- //
  // Binomial(n, sum_j p_j / n) has the right [0,n] support + small-count skew and pins theta via
  // the mean (E[k] = sum_j p_j); avoids the Normal-approx's toxic theta-dependent variance, which
  // biased acceleration for small counts (e.g. HABLA-WG ~9%). p_j = inv_logit(theta - delta_j), Rasch.
  if (n_sum > 0) {
    for (a in 1:n_sum) {
      int ch = sum_child[a];
      int nf = form_len[sum_form[a]];
      real th = xi[ch] + log_H + kappa[ch] * sum_log_age[a];   // latent ability at this admin's age
      real mu_k = 0;
      for (m in 1:nf) {
        int j = form_item[form_start[sum_form[a]] + m - 1];
        mu_k += inv_logit(th - delta_j[j]);
      }
      sum_k[a] ~ binomial(nf, mu_k / nf);
    }
  }
}

generated quantities {
  real var_input_xi = use_input * square(lambda_d * sigma_r);
  real var_proc_xi  = use_proc * square(beta_xi) * square(sigma_rt0);
  real var_resid_xi = square(sigma_alpha);
  real sigma_xi = sqrt(var_input_xi + var_proc_xi + var_resid_xi);
  real share_input_xi = var_input_xi / square(sigma_xi);
  real share_proc_xi  = var_proc_xi  / square(sigma_xi);
  real share_resid_xi = var_resid_xi / square(sigma_xi);

  real var_input_k = use_input * square(gamma_in) * square(sigma_r);
  real var_proc_k  = use_proc * square(beta_k0) * square(sigma_rt0);
  real var_resid_k = square(sigma_zeta);
  real sigma_kappa = sqrt(var_input_k + var_proc_k + var_resid_k);

  real eff_input_xi = lambda_d * sigma_r;
  real eff_input_xi_s = lambda_s * sigma_r;        // split study (meaningless when split = 0)
  real eff_input_k = gamma_in * sigma_r;
  real eff_proc_xi = beta_xi  * sigma_rt0;
  real eff_proc_k  = beta_k0  * sigma_rt0;
}
