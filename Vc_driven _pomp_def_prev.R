## ══ EXTENDED MODEL: FULL CORRECTIONS ════════════════════════════════════════
##
## Fixes applied:
##   1. burn_in extended to 10 years (2005-2014) — better endemic equilibrium
##   2. Observable uses monthly testing volume (not mean) — restores seasonality
##   3. VC amplitude boosted via scaling_factor multiplier
##   4. beta restored to 1.104e-7 (gamma=2.0 now handles equilibrium correctly)
##   5. Nh-conserving projection retained
##   6. IRScampaigns_shifted updated for new burn_in
## ─────────────────────────────────────────────────────────────────────────────

library(tidyverse)

## ── Simulation settings ───────────────────────────────────────────────────────
## Ensure positivity column always exists
New_Prev <- New_Prev %>%
  mutate(
    positivity = Uncomplicated.Malaria.Tested.Positive /
      Uncomplicated.Malaria.Suspected.Tested
  )
burn_in <- 10              # FIX 1: extended from 5 to 10 years (2005-2014)
TT      <- 8               # data period (2015-2022)
TT_full <- burn_in + TT    # = 18 years total

dt   <- 1/120
N    <- TT_full / dt
time <- round(seq(0, TT_full, by = dt), 8)

## ── Mosquito demography ───────────────────────────────────────────────────────
Lambda <- 1.0182e7
mu     <- 9.125

## ── Human demography ─────────────────────────────────────────────────────────
delta  <- 0.00645
gamma  <- 2.0              # fast waning immunity ~6 months

## ── Infection parameters ─────────────────────────────────────────────────────
kappa  <- 0.60
rho    <- 0.730
tau    <- 0.05
d      <- 0.00325
nu     <- 1.417
rho_A  <- 0.33

## ── Transmission parameters ───────────────────────────────────────────────────
alpha  <- 0.000682
beta   <- 1.104e-7         # restored full value — gamma=2.0 prevents overload

## ── Initial conditions ────────────────────────────────────────────────────────
Sv0 <- 4.5e6
Iv0 <- 4.7e3
Sh0 <- 4.4e7
Ih0 <- 1.3144e4

ratio_AhIh <- 1.565
Ah0 <- ratio_AhIh * Ih0
Tt0 <- rho / (delta + nu) * Ih0
Rh0 <- 1e4

Nh_init <- Sh0 + Ih0 + Ah0 + Tt0 + Rh0
lambda  <- delta * Nh_init

message("lambda   = ", round(lambda, 2))
message("Nh_init  = ", round(Nh_init, 0))
message("burn_in  = ", burn_in, " years (model starts 2005)")

## ── Noise intensities ────────────────────────────────────────────────────────
sigma1 <- 0.32 * 2
sigma2 <- 0.23 * 2
sigma3 <- 0.15
sigma4 <- 0.21
sigma5 <- 0.15
sigma6 <- 0.21
sigma7 <- 0.32

## ── R0 ────────────────────────────────────────────────────────────────────────
R0 <- sqrt(Lambda * lambda * alpha * beta /
             ((mu + sigma1^2/2) * (mu + sigma2^2/2) *
                (delta + sigma3^2/2) *
                (delta + rho + tau + d + sigma4^2/2)))
message("R0 = ", round(R0, 4))

## ── FIX: Rebuild covariate table for new burn_in ─────────────────────────────
## vc_period uses time %% 1 so it repeats annually — works for any burn_in
## BUT covar_times must cover full new time range
t0_val      <- burn_in - dt
covar_times <- seq(t0_val, burn_in + TT + dt, by = dt)

vc_covar <- data.frame(
  time = covar_times,
  vc   = sapply(covar_times, function(t) {
    t_mod <- t %% 1
    scaling_factor * vc_df$vc[which.min(abs(vc_df$time - t_mod))]
  })
)

## ── FIX: Shift IRS campaigns by new burn_in ──────────────────────────────────
IRScampaigns_shifted <- IRScampaigns
for (j in seq_along(IRScampaigns_shifted)) {
  IRScampaigns_shifted[[j]]["t"] <- IRScampaigns[[j]]["t"] + burn_in
}
message("IRS campaign times (shifted): ",
        paste(sapply(IRScampaigns_shifted, function(x) round(x["t"], 3)),
              collapse = ", "))

## ── FIX 2: Monthly testing lookup for seasonal observable ────────────────────
monthly_testing <- New_Prev %>%
  mutate(
    date      = as.Date(paste("01", periodname), format = "%d %B %Y"),
    month_num = as.numeric(format(date, "%m"))
  ) %>%
  group_by(month_num) %>%
  summarise(
    mean_tested   = mean(Uncomplicated.Malaria.Suspected.Tested, na.rm = TRUE),
    .groups = "drop"
  )

positivity <- mean(New_Prev$positivity, na.rm = TRUE)
message("Positivity rate: ", round(positivity, 3))

## ── Milstein simulation ───────────────────────────────────────────────────────
n_reps  <- 20
results <- list()
set.seed(123)

for (rep in 1:n_reps) {
  
  Sv <- numeric(length(time));  Sv[1] <- Sv0
  Iv <- numeric(length(time));  Iv[1] <- Iv0
  Sh <- numeric(length(time));  Sh[1] <- Sh0
  Ih <- numeric(length(time));  Ih[1] <- Ih0
  Ah <- numeric(length(time));  Ah[1] <- Ah0
  Tt <- numeric(length(time));  Tt[1] <- Tt0
  Rh <- numeric(length(time));  Rh[1] <- Rh0
  Nh <- numeric(length(time));  Nh[1] <- Nh_init
  
  for (i in 1:N) {
    
    dB  <- rnorm(7, mean = 0, sd = sqrt(dt))
    dB2 <- dB^2 - dt
    
    irs    <- vc_exp_decay(i, time = time, interv = IRScampaigns_shifted)
    mu_eff <- mu + mu * irs
    vc_t   <- vc_period(i)
    
    ## ── Vector equations ──────────────────────────────────────────────────
    Sv_new <- Sv[i] + (vc_t * Lambda
                       - alpha * Sv[i] * (Ih[i] + Ah[i])
                       - mu_eff * Sv[i]) * dt +
      sigma1 * Sv[i] * dB[1] + 0.5 * sigma1^2 * Sv[i] * dB2[1]
    
    Iv_new <- Iv[i] + (alpha * Sv[i] * (Ih[i] + Ah[i])
                       - mu_eff * Iv[i]) * dt +
      sigma2 * Iv[i] * dB[2] + 0.5 * sigma2^2 * Iv[i] * dB2[2]
    
    ## ── Human equations ───────────────────────────────────────────────────
    Sh_new <- Sh[i] + (lambda
                       - beta * Sh[i] * Iv[i]
                       - delta * Sh[i]
                       + gamma * Rh[i]) * dt +
      sigma3 * Sh[i] * dB[3] + 0.5 * sigma3^2 * Sh[i] * dB2[3]
    
    Ih_new <- Ih[i] + (kappa * beta * Sh[i] * Iv[i]
                       - (delta + d + rho + tau) * Ih[i]) * dt +
      sigma4 * Ih[i] * dB[4] + 0.5 * sigma4^2 * Ih[i] * dB2[4]
    
    Ah_new <- Ah[i] + ((1 - kappa) * beta * Sh[i] * Iv[i]
                       - (delta + rho_A) * Ah[i]) * dt +
      sigma5 * Ah[i] * dB[5] + 0.5 * sigma5^2 * Ah[i] * dB2[5]
    
    Tt_new <- Tt[i] + (rho * Ih[i]
                       - (delta + nu) * Tt[i]) * dt +
      sigma6 * Tt[i] * dB[6] + 0.5 * sigma6^2 * Tt[i] * dB2[6]
    
    Rh_new <- Rh[i] + (tau * Ih[i] + nu * Tt[i] + rho_A * Ah[i]
                       - (delta + gamma) * Rh[i]) * dt +
      sigma7 * Rh[i] * dB[7] + 0.5 * sigma7^2 * Rh[i] * dB2[7]
    
    ## ── Positivity ────────────────────────────────────────────────────────
    Sv_new <- max(0, Sv_new)
    Iv_new <- max(0, Iv_new)
    Sh_new <- max(0, Sh_new)
    Ih_new <- max(0, Ih_new)
    Ah_new <- max(0, Ah_new)
    Tt_new <- max(0, Tt_new)
    Rh_new <- max(0, Rh_new)
    
    ## ── Nh-conserving projection ──────────────────────────────────────────
    Nh_target_step <- Nh[i] + (lambda - delta * Nh[i]) * dt
    Nh_after       <- Sh_new + Ih_new + Ah_new + Tt_new + Rh_new
    
    if (Nh_after > 0) {
      scale  <- Nh_target_step / Nh_after
      Sh_new <- Sh_new * scale
      Ih_new <- Ih_new * scale
      Ah_new <- Ah_new * scale
      Tt_new <- Tt_new * scale
      Rh_new <- Rh_new * scale
    }
    
    Sv[i+1] <- Sv_new
    Iv[i+1] <- Iv_new
    Sh[i+1] <- Sh_new
    Ih[i+1] <- Ih_new
    Ah[i+1] <- Ah_new
    Tt[i+1] <- Tt_new
    Rh[i+1] <- Rh_new
    Nh[i+1] <- Sh_new + Ih_new + Ah_new + Tt_new + Rh_new
  }
  
  results[[rep]] <- data.frame(
    time      = rep(time, 7),
    value     = c(Sv, Iv, Sh, Ih, Ah, Tt, Rh),
    variable  = factor(rep(c("S_v","I_v","S_h","I_h","A_h","T","R_h"),
                           each = length(time))),
    replicate = rep(rep, length(time) * 7)
  )
}

## ── Combine results ───────────────────────────────────────────────────────────
all_data <- do.call(rbind, results)

all_data %>%
  pivot_wider(id_cols    = c("time", "replicate"),
              names_from  = variable,
              values_from = value) %>%
  mutate(
    N_h    = S_h + I_h + A_h + T + R_h,
    prev_h = (I_h + 0.3 * A_h) / N_h,
    ## FIX 2: month-specific testing volume for seasonal observable
    month_num = as.integer(((time - burn_in) %% 1) * 12) + 1,
    month_num = ifelse(month_num > 12, 12, month_num)
  ) %>%
  left_join(monthly_testing, by = "month_num") %>%
  mutate(
    cases_h = (I_h + 0.3 * A_h) / N_h * mean_tested * positivity
  ) %>%
  group_by(time) %>%
  mutate(
    prev_mean  = mean(prev_h),
    cases_mean = mean(cases_h)
  ) -> df_vc_ext

## ── Observed data ─────────────────────────────────────────────────────────────
case_data <- New_Prev %>%
  mutate(
    date      = as.Date(paste("01", periodname), format = "%d %B %Y"),
    year      = as.numeric(format(date, "%Y")),
    month_num = as.numeric(format(date, "%m")),
    time      = burn_in + (year - 2015) + (month_num - 1) / 12,
    cases_obs = Uncomplicated.Malaria.Tested.Positive
  ) %>%
  filter(time >= burn_in) %>%
  select(time, cases_obs)

prev_data <- df_prev %>%
  mutate(time = time + burn_in) %>%
  filter(time >= burn_in)

start_year <- 2005     # updated for new burn_in

## ── Plot 1: Cases ─────────────────────────────────────────────────────────────
p_cases <- ggplot() +
  annotate("rect", xmin = 0, xmax = burn_in,
           ymin = -Inf, ymax = Inf,
           fill = "lightblue", alpha = 0.2) +
  annotate("text",
           x = burn_in / 2,
           y = max(c(df_vc_ext$cases_h,
                     case_data$cases_obs), na.rm = TRUE) * 0.95,
           label = "Burn-in\n(2005-2014)",
           size = 3.5, color = "steelblue") +
  geom_line(data = df_vc_ext,
            aes(x = time, y = cases_h, group = replicate),
            color = "grey", alpha = 0.5, linewidth = 0.3) +
  geom_line(data = df_vc_ext,
            aes(x = time, y = cases_mean),
            color = "black", linewidth = 0.8) +
  geom_point(data = case_data,
             aes(x = time, y = cases_obs),
             color = "red", size = 2) +
  geom_vline(xintercept = c(IRScampaigns_shifted[[1]]["t"],
                            IRScampaigns_shifted[[2]]["t"],
                            IRScampaigns_shifted[[3]]["t"]),
             linetype = "dashed", color = "orange") +
  scale_x_continuous(breaks = 0:TT_full,
                     labels = start_year:(start_year + TT_full)) +
  labs(title    = "Extended Model: Simulated vs Observed Cases",
       subtitle = "Red: Tested Positive | Black: Mean | Grey: Replicates | Orange: IRS",
       x = "Year", y = "Cases") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1))

print(p_cases)

## ── Plot 2: Prevalence ────────────────────────────────────────────────────────
p_prev <- ggplot() +
  annotate("rect", xmin = 0, xmax = burn_in,
           ymin = -Inf, ymax = Inf,
           fill = "lightblue", alpha = 0.2) +
  annotate("text",
           x = burn_in / 2, y = 0.95,
           label = "Burn-in\n(2005-2014)",
           size = 3.5, color = "steelblue") +
  geom_line(data = df_vc_ext,
            aes(x = time, y = prev_h, group = replicate),
            color = "grey", alpha = 0.5, linewidth = 0.3) +
  geom_line(data = df_vc_ext,
            aes(x = time, y = prev_mean),
            color = "black", linewidth = 0.8) +
  geom_point(data = prev_data,
             aes(x = time, y = prevalence_under5),
             color = "blue", size = 2) +
  geom_vline(xintercept = c(IRScampaigns_shifted[[1]]["t"],
                            IRScampaigns_shifted[[2]]["t"],
                            IRScampaigns_shifted[[3]]["t"]),
             linetype = "dashed", color = "orange") +
  scale_x_continuous(breaks = 0:TT_full,
                     labels = start_year:(start_year + TT_full)) +
  labs(title    = "Extended Model: Prevalence (Ih / Nh)",
       subtitle = "Blue: Observed (df_prev) | Black: Mean | Grey: Replicates | Orange: IRS",
       x = "Year", y = "Prevalence") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1))

print(p_prev)

## ── Plot 3: Nh stability ─────────────────────────────────────────────────────
nh_check <- all_data %>%
  filter(replicate == 1) %>%
  pivot_wider(id_cols    = c("time", "replicate"),
              names_from  = variable,
              values_from = value) %>%
  mutate(N_h = S_h + I_h + A_h + T + R_h)

p_nh <- ggplot(nh_check, aes(x = time, y = N_h)) +
  geom_line(color = "steelblue") +
  geom_hline(yintercept = Nh_init,
             color = "red", linetype = "dashed") +
  scale_x_continuous(breaks = 0:TT_full,
                     labels = start_year:(start_year + TT_full)) +
  labs(title    = "Population stability: Nh over time",
       subtitle = "Red dashed: initial Nh",
       x = "Year", y = "Nh") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_nh)

## ── Save ─────────────────────────────────────────────────────────────────────
ggsave("ext_v7_cases.png",    plot = p_cases, width = 10, height = 5)
ggsave("ext_v7_prev.png",     plot = p_prev,  width = 10, height = 5)
ggsave("ext_v7_nh_check.png", plot = p_nh,    width = 10, height = 4)

message("R0      = ", round(R0, 4))
message("lambda  = ", round(lambda, 2))
message("burn_in = ", burn_in, " years")
message("Done.")

