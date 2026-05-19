## ══ POMP: PARTICLE MCMC FOR VC-DRIVEN SIR MODEL (FULL CORRECTED) ═════════════

library(pomp)
library(tidyverse)

## ── 1. Prepare observed data (positivity rate, pre-IRS 2015-2016) ─────────────

df_pomp <- df_positivity %>%
  mutate(time = time + burn_in) %>%
  filter(time >= burn_in & time < burn_in + 2) %>%
  arrange(time) %>%
  rename(positivity = positivity_rate) %>%
  select(time, positivity)

print(paste("Observations:", nrow(df_pomp)))
print(range(df_pomp$time))

## ── 2. Covariate table ────────────────────────────────────────────────────────

t0_val      <- burn_in - dt
covar_times <- seq(t0_val, burn_in + 2 + dt, by = dt)

vc_covar <- data.frame(
  time = covar_times,
  vc   = sapply(covar_times, function(t) {
    t_mod <- t %% 1
    scaling_factor * vc_df$vc[which.min(abs(vc_df$time - t_mod))]
  }),
  irs_decay = sapply(covar_times, function(t) {
    idx <- which.min(abs(time - t))
    vc_exp_decay(idx, time = time, interv = IRScampaigns_shifted)
  })
)

## ── 3. Parameters ─────────────────────────────────────────────────────────────

fixed_params <- c(
  Lambda = 1.0182e7,
  mu     = 9.125,
  lambda = 5.9869e5,
  delta  = 0.00645,
  gamma  = 0.20064,
  k      = 3,
  d      = 0.0336,
  sigma1 = 0.32*2,
  sigma2 = 0.23*2,
  sigma3 = 0.15,
  sigma4 = 0.21,
  sigma5 = 0.32,
  Sv0    = 4.5e6,
  Iv0    = 4.7e3,
  Sh0    = 4.4e7,
  Ih0    = 1.3144e4,
  Rh0    = 1e4
)

start_params <- c(
  alpha = 1.3499e-3,
  beta  = 4.761e-9
)

all_params <- c(start_params, fixed_params)

## ── 4. rinit: initial state (Csnippet) ───────────────────────────────────────

rinit_fn <- Csnippet("
  Sv = Sv0;
  Iv = Iv0;
  Sh = Sh0;
  Ih = Ih0;
  Rh = Rh0;
")

## ── 5. rprocess: Milstein SDE step ───────────────────────────────────────────

rprocess_fn <- function(Sv, Iv, Sh, Ih, Rh,
                        alpha, beta, Lambda, mu, lambda,
                        delta, gamma, k, d,
                        sigma1, sigma2, sigma3, sigma4, sigma5,
                        vc, irs_decay, t, ...) {
  
  step <- 1/120
  
  dB  <- rnorm(5, mean = 0, sd = sqrt(step))
  dB2 <- dB^2 - step
  
  mu_eff <- mu + mu * irs_decay
  
  Sv_new <- Sv + (vc * Lambda
                  - alpha * Sv * Ih
                  - mu_eff * Sv) * step +
    sigma1 * Sv * dB[1] + 0.5 * sigma1^2 * Sv * dB2[1]
  
  Iv_new <- Iv + (alpha * Sv * Ih
                  - mu_eff * Iv) * step +
    sigma2 * Iv * dB[2] + 0.5 * sigma2^2 * Iv * dB2[2]
  
  Sh_new <- Sh + (lambda
                  - beta * Sh * Iv
                  - delta * Sh
                  + gamma * Rh) * step +
    sigma3 * Sh * dB[3] + 0.5 * sigma3^2 * Sh * dB2[3]
  
  Ih_new <- Ih + (beta * Sh * Iv
                  - (delta + k + d) * Ih) * step +
    sigma4 * Ih * dB[4] + 0.5 * sigma4^2 * Ih * dB2[4]
  
  Rh_new <- Rh + (k * Ih
                  - (delta + gamma) * Rh) * step +
    sigma5 * Rh * dB[5] + 0.5 * sigma5^2 * Rh * dB2[5]
  
  c(Sv = max(0, Sv_new),
    Iv = max(0, Iv_new),
    Sh = max(0, Sh_new),
    Ih = max(0, Ih_new),
    Rh = max(0, Rh_new))
}

## ── 6. dmeasure: Normal likelihood ───────────────────────────────────────────

dmeasure_fn <- function(positivity, Sv, Iv, Sh, Ih, Rh,
                        params, log, ...) {
  Nh     <- Sh + Ih + Rh
  prev_h <- Ih / Nh
  prev_h <- pmin(pmax(prev_h, 1e-6), 1 - 1e-6)
  dnorm(positivity,
        mean = prev_h,
        sd   = 0.05,
        log  = log)
}

## ── 7. Build pomp object ──────────────────────────────────────────────────────

mal_pomp <- pomp(
  data       = df_pomp,
  times      = "time",
  t0         = t0_val,
  rinit      = rinit_fn,
  rprocess   = discrete_time(rprocess_fn, delta.t = dt),
  dmeasure   = dmeasure_fn,
  covar      = covariate_table(vc_covar, times = "time"),
  statenames = c("Sv","Iv","Sh","Ih","Rh"),
  paramnames = names(all_params),
  params     = all_params
)

print(mal_pomp)

## ── 8. Test particle filter ───────────────────────────────────────────────────

set.seed(123)
pf <- pfilter(mal_pomp, Np = 500)
print(paste("Log-likelihood:", round(logLik(pf), 4)))

## ── 9. PMCMC ─────────────────────────────────────────────────────────────────

proposal_sd <- c(
  alpha = 1e-4,
  beta  = 1e-10
)

set.seed(123)
pmcmc_out <- pmcmc(
  mal_pomp,
  Nmcmc    = 1000,
  Np       = 500,
  proposal = mvn_diag_rw(proposal_sd)
)

## ── 10. Diagnostics — suppress interactive prompt ────────────────────────────

par(ask = FALSE)   # disable "Hit Return" prompt
plot(pmcmc_out)
par(ask = TRUE)    # restore default after plotting

## ── 11. Extract chains and discard burn-in ────────────────────────────────────

chains    <- as.data.frame(pmcmc_out@traces)
print(head(chains))

burnin    <- 500
posterior <- chains[burnin:nrow(chains), ]  # rows burnin to end

print(paste("alpha posterior mean:", round(mean(posterior$alpha), 6)))
print(paste("alpha posterior sd:",   round(sd(posterior$alpha),   6)))
print(paste("beta posterior mean:",  round(mean(posterior$beta),  10)))
print(paste("beta posterior sd:",    round(sd(posterior$beta),    10)))

## ── 12. Posterior density plots ───────────────────────────────────────────────

posterior %>%
  pivot_longer(cols      = c(alpha, beta),
               names_to  = "parameter",
               values_to = "value") %>%
  ggplot(aes(x = value)) +
  geom_density(fill = "steelblue", alpha = 0.5) +
  geom_vline(
    data = data.frame(
      parameter = c("alpha", "beta"),
      value     = c(1.3499e-3, 4.761e-9)),
    aes(xintercept = value),
    color = "red", linetype = "dashed") +
  facet_wrap(~parameter, scales = "free") +
  labs(title    = "Posterior distributions: alpha and beta",
       subtitle = "Red dashed: initial parameter values",
       x = "Parameter value", y = "Density") +
  theme_bw()





















## ══ STAGE 2: IRS EFFICACY ESTIMATION VIA PMCMC ══════════════════════════════
##
## Fixed from Stage 1:
##   alpha = 0.00175    (posterior mean)
##   beta  = 4.761e-9   (prior mean — better visual fit)
##   k     = 2          (decay rate, fixed for all campaigns)
##
## Estimating:
##   a1 — peak efficacy of IRS campaign 1 (2017)
##   a2 — peak efficacy of IRS campaign 2 (2018)
##   a3 — peak efficacy of IRS campaign 3 (2019)
##
## Data: full df_prev post-2017 (IRS period)
## ─────────────────────────────────────────────────────────────────────────────

library(pomp)
library(tidyverse)
library(doParallel)
library(foreach)

## ── 0. Parallel setup ─────────────────────────────────────────────────────────
n_cores <- parallel::detectCores() - 1
cl      <- makeCluster(n_cores)
registerDoParallel(cl)
message("Registered ", n_cores, " cores")

## ── 1. IRS campaign times (on burn_in-shifted scale) ─────────────────────────
## These are fixed — only a1, a2, a3 are estimated
## k is fixed at 2 for all campaigns
k_decay <- 2

t_irs1 <- burn_in + 2 + 30/120   # 2017 campaign
t_irs2 <- burn_in + 3 + 30/120   # 2018 campaign
t_irs3 <- burn_in + 4 + 30/120   # 2019 campaign

## ── 2. Observed data — full IRS period (2017 onwards) ────────────────────────
df_pomp2 <- df_prev %>%
  mutate(time = time + burn_in) %>%
  filter(time >= burn_in + 2) %>%          # from 2017 onwards
  arrange(time) %>%
  rename(prev_obs = prevalence_under5) %>%
  select(time, prev_obs)

n_obs2 <- nrow(df_pomp2)
message("IRS-period observations: ", n_obs2)
message("Time range: ", round(min(df_pomp2$time), 3),
        " to ", round(max(df_pomp2$time), 3))

## ── 3. Covariate table — must cover full time range ──────────────────────────
t0_val2     <- burn_in - dt
covar_end2  <- max(df_pomp2$time) + dt
covar_times2 <- seq(t0_val2, covar_end2, by = dt)

vc_covar2 <- data.frame(
  time = covar_times2,
  vc   = sapply(covar_times2, function(t) {
    t_mod <- t %% 1
    scaling_factor * vc_df$vc[which.min(abs(vc_df$time - t_mod))]
  })
)
## NOTE: irs_decay is now handled INSIDE rprocess using estimated a1,a2,a3
## so we do NOT put it in the covariate table for Stage 2

## ── 4. Parameters ─────────────────────────────────────────────────────────────
fixed_params2 <- c(
  ## Transmission — fixed from Stage 1
  alpha  = 0.00175,
  beta   = 4.761e-9,
  ## Population dynamics
  Lambda = 1.0182e7,
  mu     = 9.125,
  lambda = 5.9869e5,
  delta  = 0.00645,
  gamma  = 0.20064,
  k      = 3,           # recovery stages (NOT decay rate)
  d      = 0.0336,
  ## Noise
  sigma1 = 0.32 * 2,
  sigma2 = 0.23 * 2,
  sigma3 = 0.15,
  sigma4 = 0.21,
  sigma5 = 0.32,
  ## Initial conditions
  Sv0    = 4.5e6,
  Iv0    = 4.7e3,
  Sh0    = 4.4e7,
  Ih0    = 1.3144e4,
  Rh0    = 1e4,
  ## IRS campaign times (fixed)
  t_irs1 = t_irs1,
  t_irs2 = t_irs2,
  t_irs3 = t_irs3,
  k_decay = k_decay
)

## Parameters to estimate — starting values from current IRScampaigns
start_params2 <- c(
  a1 = 1.0,   # 2017 efficacy — start at current value
  a2 = 0.4,   # 2018 efficacy
  a3 = 0.8    # 2019 efficacy
)

all_params2 <- c(start_params2, fixed_params2)

## ── 5. rinit — start from end of pre-intervention burn-in ────────────────────
rinit_fn2 <- Csnippet("
  Sv = Sv0;
  Iv = Iv0;
  Sh = Sh0;
  Ih = Ih0;
  Rh = Rh0;
")

## ── 6. rprocess — IRS decay computed inline from a1,a2,a3 ───────────────────
rprocess_fn2 <- function(Sv, Iv, Sh, Ih, Rh,
                         alpha, beta, Lambda, mu, lambda,
                         delta, gamma, k, d,
                         sigma1, sigma2, sigma3, sigma4, sigma5,
                         a1, a2, a3, t_irs1, t_irs2, t_irs3, k_decay,
                         vc, t, ...) {
  step <- 1 / 120
  
  ## IRS-induced additional mortality — sum of 3 decaying campaigns
  irs_effect <- 0
  if (t > t_irs1) irs_effect <- irs_effect + a1 * exp(-k_decay * (t - t_irs1))
  if (t > t_irs2) irs_effect <- irs_effect + a2 * exp(-k_decay * (t - t_irs2))
  if (t > t_irs3) irs_effect <- irs_effect + a3 * exp(-k_decay * (t - t_irs3))
  
  mu_eff <- mu + mu * irs_effect
  
  dB  <- rnorm(5, mean = 0, sd = sqrt(step))
  dB2 <- dB^2 - step
  
  Sv_new <- Sv + (vc * Lambda
                  - alpha * Sv * Ih
                  - mu_eff * Sv) * step +
    sigma1 * Sv * dB[1] + 0.5 * sigma1^2 * Sv * dB2[1]
  
  Iv_new <- Iv + (alpha * Sv * Ih
                  - mu_eff * Iv) * step +
    sigma2 * Iv * dB[2] + 0.5 * sigma2^2 * Iv * dB2[2]
  
  Sh_new <- Sh + (lambda
                  - beta * Sh * Iv
                  - delta * Sh
                  + gamma * Rh) * step +
    sigma3 * Sh * dB[3] + 0.5 * sigma3^2 * Sh * dB2[3]
  
  Ih_new <- Ih + (beta * Sh * Iv
                  - (delta + k + d) * Ih) * step +
    sigma4 * Ih * dB[4] + 0.5 * sigma4^2 * Ih * dB2[4]
  
  Rh_new <- Rh + (k * Ih
                  - (delta + gamma) * Rh) * step +
    sigma5 * Rh * dB[5] + 0.5 * sigma5^2 * Rh * dB2[5]
  
  c(Sv = max(0, Sv_new),
    Iv = max(0, Iv_new),
    Sh = max(0, Sh_new),
    Ih = max(0, Ih_new),
    Rh = max(0, Rh_new))
}

## ── 7. dmeasure — likelihood + priors on a1, a2, a3 ─────────────────────────
dmeasure_fn2 <- function(prev_obs, Sv, Iv, Sh, Ih, Rh,
                         alpha, beta, a1, a2, a3,
                         Lambda, mu, lambda, delta, gamma, k, d,
                         sigma1, sigma2, sigma3, sigma4, sigma5,
                         Sv0, Iv0, Sh0, Ih0, Rh0,
                         t_irs1, t_irs2, t_irs3, k_decay,
                         log, ...) {
  
  ## Hard bounds on efficacy — must be positive, cap at 5 (500% mortality increase)
  if (a1 <= 0 || a1 > 5) return(if (log) -Inf else 0)
  if (a2 <= 0 || a2 > 5) return(if (log) -Inf else 0)
  if (a3 <= 0 || a3 > 5) return(if (log) -Inf else 0)
  
  ## Predicted prevalence
  Nh     <- Sh + Ih + Rh
  prev_h <- 500 * Ih / Nh
  prev_h <- pmin(pmax(prev_h, 1e-6), 1 - 1e-6)
  
  ## Observation likelihood
  ll <- dnorm(prev_obs, mean = prev_h, sd = 0.05, log = TRUE)
  
  ## Priors on efficacy parameters
  ## Half-normal (truncated at 0) — efficacy must be positive
  ## Centred on current values, moderate uncertainty
  lp_a1 <- dnorm(a1, mean = 1.0, sd = 0.5, log = TRUE) / n_obs2
  lp_a2 <- dnorm(a2, mean = 0.4, sd = 0.3, log = TRUE) / n_obs2
  lp_a3 <- dnorm(a3, mean = 0.8, sd = 0.4, log = TRUE) / n_obs2
  
  log_result <- ll + lp_a1 + lp_a2 + lp_a3
  if (log) log_result else exp(log_result)
}

## ── 8. Build pomp object ──────────────────────────────────────────────────────
mal_pomp_B <- pomp(
  data       = df_pomp2,
  times      = "time",
  t0         = t0_val2,
  rinit      = rinit_fn2,
  rprocess   = discrete_time(rprocess_fn2, delta.t = dt),
  dmeasure   = dmeasure_fn2,
  covar      = covariate_table(vc_covar2, times = "time"),
  statenames = c("Sv", "Iv", "Sh", "Ih", "Rh"),
  paramnames = names(all_params2),
  params     = all_params2
)

print(mal_pomp_B)

## ── 9. Baseline particle filter check ────────────────────────────────────────
set.seed(123)
pf_B <- pfilter(mal_pomp_B, Np = 500)
message("Stage 2 baseline log-likelihood: ", round(logLik(pf_B), 4))
## If -Inf or very negative, check initial conditions and covariate coverage

## ── 10. Proposal variances for a1, a2, a3 ────────────────────────────────────
## Start with ~5% of prior SD — tune based on acceptance rate
proposal_B <- c(
  a1 = 0.05,
  a2 = 0.02,
  a3 = 0.04
)

## ── 11. DIAGNOSTIC RUN: 1000 iterations ──────────────────────────────────────
message("\n--- STAGE 2 DIAGNOSTIC RUN (1000 iter, Np=2000) ---")
set.seed(42)
pmcmc_B_diag <- bake(file = "pmcmc_B_diag.rds", {
  pmcmc(
    mal_pomp_B,
    Nmcmc    = 1000,
    Np       = 500,
    proposal = mvn_diag_rw(proposal_B)
  )
})

## ── 12. Assess diagnostic ─────────────────────────────────────────────────────
chains_B_diag <- as.data.frame(pmcmc_B_diag@traces)
n_acc_B       <- sum(diff(chains_B_diag$a1) != 0)
accept_B      <- n_acc_B / (nrow(chains_B_diag) - 1)
message("Diagnostic acceptance rate: ", round(accept_B * 100, 2), "%")
message("Target: 10-20%")

par(mfrow = c(4, 1), mar = c(3, 4, 2, 1))
plot(chains_B_diag$loglik, type = "l", col = "steelblue", main = "loglik")
plot(chains_B_diag$a1,     type = "l", col = "darkgreen", main = "a1 (2017 efficacy)")
plot(chains_B_diag$a2,     type = "l", col = "firebrick", main = "a2 (2018 efficacy)")
plot(chains_B_diag$a3,     type = "l", col = "purple",    main = "a3 (2019 efficacy)")
par(mfrow = c(1, 1))

message("\n>>> STOP HERE. Check traces and acceptance rate.")
message("    If acceptance > 30%: increase proposal variances")
message("    If acceptance < 5%:  decrease proposal variances")
message("    If traces flat/stuck: check pfilter baseline loglik")







## After rebuilding mal_pomp_B, reload the cached diagnostic
pmcmc_B_diag <- readRDS("pmcmc_B_diag.rds")
message("Loaded OK — iterations: ", nrow(as.data.frame(pmcmc_B_diag@traces)))

## Continue from current chain — do NOT delete the cache
set.seed(303)
pmcmc_B_night1 <- bake(file = "pmcmc_B_night1.rds", {
  pmcmc(
    pmcmc_B_diag,     # continue from 1000-iter chain
    Nmcmc    = 3000,
    Np       = 2000,
    proposal = mvn_diag_rw(proposal_B)
  )
})

chains_B_n1 <- as.data.frame(pmcmc_B_night1@traces)
n_acc  <- sum(diff(chains_B_n1$a1) != 0)
accept <- n_acc / (nrow(chains_B_n1) - 1)
message("Acceptance rate: ", round(accept * 100, 2), "%")

par(mfrow = c(4,1), mar = c(3,4,2,1))
plot(chains_B_n1$loglik, type="l", col="steelblue", main="loglik")
plot(chains_B_n1$a1,     type="l", col="darkgreen", main="a1 (2017)")
plot(chains_B_n1$a2,     type="l", col="firebrick", main="a2 (2018)")
plot(chains_B_n1$a3,     type="l", col="purple",    main="a3 (2019)")
par(mfrow = c(1,1))

