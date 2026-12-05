## Fit the Fig. 4 io+proc model with lambda_d free and unmeasured children's input integrated
## out (model/stan/log_irt_long_proc_bilingual_free_lambda_marg.stan; journal 48). rstan, local.
##
## Bundle (gitignored; rebuild with):
##   Rscript model/scripts/prepare_proc_dp_bundle.R
##   Rscript model/scripts/prepare_joint_io_proc_bundle_mm.R
##   Rscript model/scripts/prepare_english_count_bundle.R
##
## Usage: Rscript model/scripts/fit_free_lambda_marg.R MODE
##   free        lambda_d ~ N(1, 2), shared by all children
##   fixed       lambda_d pinned at 1 (prior SD 0.001) = the published Fig. 4 model
##   lena        lambda_d ~ N(1.16, 0.22) (SEEDLingS LENA ruler), shared -- double-counts SEEDLingS
##   lena_split  lambda_d ~ N(1.16, 0.22) for non-SEEDLingS children; SEEDLingS gets its own
##               lambda_s ~ N(1, 2), so the ruler and the SEEDLingS input-vocab slope don't meet
## Env: CHAINS (4), THREADS (3, per chain), ITER (2000; warmup = ITER/2), SEED (1)
##      MODEL  marg (default; non-centred child traits, journal 48) | cent (centred xi/kappa and
##             rt0 integrated out for no-LWL children: ..._free_lambda_cent.stan, journal 49)
##      SAVE_LATENT=1 also keeps xi, kappa, rt0 (and marg's raw child effects) for diagnostics
##      ARM    joint (default) | io | proc -- the paper's factorization arms (MODEL=cent only):
##             io = no processing channel (= log_irt_long_io_count.stan), proc = no input channel
##             (= log_irt_long_proc_count.stan). With mode fixed, also exports cmdstanr-style
##             fits/summaries/joint_io_proc_lean{,_io,_proc}_d{2,0,2}_enct_cent.{summary,draws}.rds
##             for paper/build_fig_io_cache.R (journal 51)
## Out: fits/free_lambda_marg/fit_<mode><tag>.rds (gitignored), fits/summaries/free_lambda_marg_<mode><tag>.csv
##      tag = "" for MODEL=marg, "_cent" for MODEL=cent; "_latent" appended with SAVE_LATENT=1
suppressPackageStartupMessages({ library(rstan) })
rstan_options(auto_write = TRUE)

mode <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(mode)) mode <- "free"
stopifnot(mode %in% c("free", "fixed", "lena", "lena_split"))
model  <- Sys.getenv("MODEL", "marg")
stopifnot(model %in% c("marg", "cent"))
latent <- Sys.getenv("SAVE_LATENT", "0") == "1"
arm    <- Sys.getenv("ARM", "joint")
stopifnot(arm %in% c("joint", "io", "proc"), arm == "joint" || model == "cent")
tag    <- paste0(if (arm != "joint") paste0("_", arm) else "",
                 if (model == "cent") "_cent" else "", if (latent) "_latent" else "")

b  <- readRDS("fits/joint_io_proc_english_count_subset_data.rds")
sd <- b$stan_data
sd$form_start <- as.array(sd$form_start); sd$form_len <- as.array(sd$form_len)  # rstan: length-1 arrays

## SEEDLingS study index, from the bundle (expected 6)
seed_s <- unique(sd$study_of_child[b$child_info$dataset_name %in% c("SEEDLingS", "seedlings")])
if (length(seed_s) != 1) {
  seed_s <- 6L
  message("SEEDLingS study index not found in child_info; using 6 (prepare_joint_io_proc_bundle_mm.R)")
}

## priors as fit_joint_io_proc_lean.R, rung 2, tau 1 (and GK's standard-model fit_sm2_free_lambda.R)
sd$gamma_in_prior_sd <- 1 / sd$sigma_r_prior_mean
sd$beta_xi_prior_sd  <- 1 / sd$sigma_rt0_prior_mean
sd$beta_k0_prior_sd  <- 1 / sd$sigma_rt0_prior_mean
sd$delta_prior_sd    <- 10
sd$lambda_d_prior_mean <- c(free = 1, fixed = 1,     lena = 1.16, lena_split = 1.16)[[mode]]
sd$lambda_d_prior_sd   <- c(free = 2, fixed = 0.001, lena = 0.22, lena_split = 0.22)[[mode]]
sd$lambda_split_study  <- if (mode == "lena_split") as.integer(seed_s) else 0L
sd$use_input <- as.integer(arm != "proc")
sd$use_proc  <- as.integer(arm != "io")

chains  <- as.integer(Sys.getenv("CHAINS", "4"))
threads <- as.integer(Sys.getenv("THREADS", "3"))
iter    <- as.integer(Sys.getenv("ITER", "2000"))
seed    <- as.integer(Sys.getenv("SEED", "1"))
sd$grainsize <- max(1L, as.integer(floor(sd$N / (2 * threads))))
rstan_options(threads_per_chain = threads)
I_m <- length(unique(sd$rec_to_child))
cat(sprintf("model=%s tag='%s'\n", model, tag))
cat(sprintf("mode=%s I=%d (measured input %d, integrated out %d) N=%d split_study=%d; %d chains x %d threads, iter %d\n",
            mode, sd$I, I_m, sd$I - I_m, sd$N, sd$lambda_split_study, chains, threads, iter))

mod  <- stan_model(sprintf("model/stan/log_irt_long_proc_bilingual_free_lambda_%s.stan", model))
init <- function() list(tau_s = rep(6.84, sd$S), psi = -0.35, delta = 7,
                        sigma_alpha = 1, sigma_zeta = 1, sigma_rt0 = 0.143, sigma_lwl = 0.24,
                        mu_c = rep(8, sd$C), tau_c = rep(1, sd$C),
                        gamma_in = 0, beta_xi = 0, beta_k0 = 0, lambda_d = 1, lambda_s = 1,
                        sigma_r = 0.44, mu_r_s = sd$mu_r_s_prior_mean, sigma_meas = rep(0.3, sd$n_instr),
                        xi_raw = sd$mu_r + rnorm(sd$I, 0, 0.5), kappa_raw = 8 + rnorm(sd$I, 0, 0.5))  # cent only
pars <- c("lambda_d", "eff_input_xi", "lambda_s", "eff_input_xi_s", "gamma_in", "eff_input_k",
          "beta_xi", "eff_proc_xi", "beta_k0", "eff_proc_k", "delta", "sigma_r", "sigma_alpha",
          "sigma_zeta", "sigma_rt0", "sigma_xi", "share_input_xi", "share_proc_xi", "share_resid_xi",
          "sigma_meas", "sigma_kappa", "var_input_k", "var_proc_k", "var_resid_k",
          "psi", "sigma_lwl", "tau_s")
## parameters of a switched-off channel only sample their priors: keep them out of the outputs
off <- switch(arm, joint = character(0),
              io   = c("beta_xi", "eff_proc_xi", "beta_k0", "eff_proc_k", "sigma_rt0",
                       "share_proc_xi", "var_proc_k", "psi", "sigma_lwl", "tau_s"),
              proc = c("lambda_d", "eff_input_xi", "lambda_s", "eff_input_xi_s", "gamma_in",
                       "eff_input_k", "sigma_r", "share_input_xi", "var_input_k", "sigma_meas"))
pars <- setdiff(pars, off)
summ_pars <- pars
if (latent) pars <- c(pars, "xi", "kappa", "rt0",
                      if (model == "marg") c("zeta_raw", "log_alpha_raw", "z_rt0") else "z_rt0")
t0  <- Sys.time()
fit <- sampling(mod, data = sd, chains = chains, cores = chains, iter = iter, warmup = iter / 2,
                seed = seed, refresh = 50, init = init, pars = pars,
                control = list(adapt_delta = 0.95, max_treedepth = 10))
cat(sprintf("wall time %.2f h\n", as.numeric(difftime(Sys.time(), t0, units = "hours"))))

dir.create("fits/free_lambda_marg", showWarnings = FALSE)
saveRDS(fit, sprintf("fits/free_lambda_marg/fit_%s%s.rds", mode, tag))
summ <- summary(fit, pars = summ_pars)$summary
print(round(summ[, c("mean", "2.5%", "50%", "97.5%", "n_eff", "Rhat")], 3))
write.csv(summ, sprintf("fits/summaries/free_lambda_marg_%s%s.csv", mode, tag))
check_hmc_diagnostics(fit)

## cmdstanr-style outputs for paper/build_fig_io_cache.R (the paper's three arms, lambda = 1)
if (model == "cent" && mode == "fixed") {
  suppressPackageStartupMessages(library(posterior))
  ptag <- sprintf("joint_io_proc_lean%s_d%d_enct_cent",
                  switch(arm, joint = "", io = "_io", proc = "_proc"), if (arm == "io") 0L else 2L)
  dr <- as_draws_df(as.array(fit, pars = summ_pars))
  ps <- summarise_draws(dr, mean, median, stats::sd, mad, ~quantile2(.x, probs = c(0.025, 0.05, 0.95, 0.975)),
                        default_convergence_measures())
  names(ps)[names(ps) == "stats::sd"] <- "sd"           # `sd` is the data list here
  saveRDS(ps, sprintf("fits/summaries/%s.summary.rds", ptag))
  saveRDS(dr, sprintf("fits/summaries/%s.draws.rds", ptag))
  cat("exported", ptag, "\n")
}
