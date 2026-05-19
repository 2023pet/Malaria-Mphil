
# Cases data

New_Prev <-read.csv("DHIS2_Gushegu.csv") 

## load and prepare rainfall data
#read.csv("/content/drive/MyDrive/Peter_MSc_AIMS/precipitation_northGhana_average_across_years.csv")->rain_data
read.csv("precipitation_northGhana_average_across_years.csv")->rain_data


##load and prepare prevalence and treatment coverage data
#read.csv("/content/drive/MyDrive/Peter_MSc_AIMS/GHA-NorthernRegionIRS-MAP_HBHI-2015_2022.csv")->map_data
read.csv("GHA-NorthernRegionIRS-MAP_HBHI-2015_2022.csv")->map_data
#read.csv("/content/drive/MyDrive/Peter_MSc_AIMS/precipitation_northGhana_average_across_years.csv")->rain_data
TemData<- read.csv("monthly_temperature_Gushiegu.csv")



library(tidyverse)
library(ggplot2)

# Simulation settings
TT <- 7        # total time, 1 time unit is year
dt <- 1/120      # time step
N <- TT / dt     # number of steps
time <- round(seq(0, TT, by = dt),TT)

# Set model parameters, yearly rates
##vector
Lambda <- 1.0182*10^7
alpha <- 1.3499*10^-3
#alpha<- 0.0017089
mu <- 9.125
k<-3
#k<-6
##host
lambda <- 5.9869*10^5
beta <- 4.761*10^-9
#beta<-4.299*10^-9
delta <- 0.00645
gamma <- 0.20064
rho <- 5
d <- 0.0336
##vector to host
M <- 10 ##vector to host ratio
Lambda <- M*mu*lambda/delta



sigma1 <- 0.32*1
sigma2 <- 0.23*1
sigma3 <- 0.15
sigma4 <- 0.21
sigma5 <- 0.32

# Vector control, impulse increase in vector mortality, then exponential decay
IRScampaigns=list("interv1"=c(t=2+30/120,a=1,k=2),"interv2"=c(t=3+30/120,a=0.4,k=2),"interv3"=c(t=4+30/120,a=0.8,k=2))

vc_exp_decay<-function(i,time,interv=IRScampaigns){
  
  if(i==0){
    result<-0
  }else{
    sapply(interv,
           function(x){
             x[2]*exp(-x[3]*pmax(0,time[i]-time[which(time==x[1])]))
           }) -> df
    df * (time[i]>sapply(interv,function(y)y[1])) -> df
    result<-sum(df)
  }
  return(result)
}

data.frame(time=time)%>%
  mutate(mu_vc=sapply(c(0:N),function(x)vc_exp_decay(x,time)))%>%
  ggplot()+
  geom_line(aes(x=time,y=mu_vc),color="orange")+
  scale_y_continuous(name="fold increase in mortality")+
  scale_x_continuous(name="years",breaks=c(0:7))+
  ggtitle("exponential decay of vector control")+
  theme_bw()


## Prevalence clean up 

map_data%>%
  filter(district=="gushegu")%>%
  mutate(date=as.Date(paste(YEAR,str_pad(MONTH, 2, pad = "0"),"01",sep ="-")))%>%
  select(district,date,prevalence_under5)->df_prev

df_prev%>%
  mutate(time=row_number()-1)%>%
  right_join(data.frame(time=seq(0,1-1/120,1/120)))%>%
  arrange(time)%>%
  fill(prevalence_under5)%>%
  select(time,prevalence_under5)->df_prev_filled

df_prev%>%
  mutate(time=seq(0,nrow(df_prev)-1)/12)->df_prev

map_data%>%
  filter(district=="gushegu")%>%
  mutate(date=as.Date(paste(YEAR,str_pad(MONTH, 2, pad = "0"),"01",sep ="-")))%>%
  select(district,date,proba_treatment_seekingALL_effective_treatment_under5)->df_treat

df_treat%>%
  mutate(time=(row_number()-1)/12)%>%
  right_join(data.frame(time=seq(0,7-1/120,1/120)))%>%
  arrange(time)%>%
  fill(proba_treatment_seekingALL_effective_treatment_under5)%>%
  select(time,proba_treatment_seekingALL_effective_treatment_under5)->df_treat_filled

##treatment access
f_treat<-function(i){
  df_treat_filled$proba_treatment_seekingALL_effective_treatment_under5[which(abs(df_treat_filled$time-time[i])<10^-5)]
}

map_data%>%
  mutate(date=as.Date(paste(YEAR,str_pad(MONTH, 2, pad = "0"),"01",sep ="-")))%>%
  select(district,date,proba_treatment_seekingDHIS2_effective_treatment_under5)%>%
  ggplot()+
  geom_line(aes(x=date,y=proba_treatment_seekingDHIS2_effective_treatment_under5,color=district))+
  scale_y_continuous(name="effective treatment")+
  theme_bw()






## Rainfall data

rain_data%>%
  filter(district=="gushegu"&month==1)%>%
  pull(relative_total_precipitation_mean_month)->precip_jan

rain_data%>%
  filter(district=="gushegu"&month<13)%>%
  mutate(relative_total_precipitation_mean_month_lag=lead(relative_total_precipitation_mean_month,default=precip_jan))%>%
  mutate(time=(month-1)/12)%>%
  right_join(data.frame(time=seq(0,1-1/120,1/120)))%>%
  arrange(time)%>%
  fill(relative_total_precipitation_mean_month_lag)%>%
  mutate(relative_total_precipitation_mean_month_lag=relative_total_precipitation_mean_month_lag/100)->df_period

##periodic force of infection
f_period<-function(i){
  df_period$relative_total_precipitation_mean_month_lag[which(abs(df_period$time-(time[i]%%1))<10^-5)]
}

rain_data%>%
  filter(district=="gushegu"&month<13)%>%
  select(district,month,relative_total_precipitation_mean_month)%>%
  rename(original=relative_total_precipitation_mean_month)%>%
  mutate(lag=lead(original,default=precip_jan))%>%
  pivot_longer(cols = -c(district,month))%>%
  ggplot()+
  geom_line(aes(x=month,y=value,color=name))+
  scale_x_continuous(breaks=c(1:12))+
  scale_color_manual(name="precipitation",values=c("blue","black"))+
  scale_y_continuous(name="relative precipitation\n (2015-2022 average)")+
  theme_bw()







## loading and preparing temperature data

# Using temp_celsius from your TemData structure
ggplot(TemData, aes(x = month, y = temp_celsius)) +
  # Adds a line showing the temperature trend
  geom_line(color = "red", linewidth = 1) +
  # Adds individual points for each data entry
  geom_point(color = "darkred") +
  # Formats the x-axis to show month abbreviations
  scale_x_continuous(breaks = 1:12, labels = month.abb) +
  theme_minimal() +
  labs(
    title = "Monthly Temperature Profile: Gushegu District",
    subtitle = "Surface Air Temperature from ERA5",
    x = "Month",
    y = "Temperature (°C)"
  )


## ══ VC-DRIVEN SIMULATION: Option 1 (integral scaling) + Option 2 (linear interp) ═══

## ── 1. Model parameters ───────────────────────────────────────────────────────

Lambda <- 1.0182*10^7
alpha  <- 1.3499*10^-3
mu     <- 9.125
lambda <- 5.9869*10^5
beta   <- 4.761*10^-9
delta  <- 0.00645
gamma  <- 0.20064
k      <- 3
d      <- 0.0336

sigma1 <- 0.32*2
sigma2 <- 0.23*2
sigma3 <- 0.15
sigma4 <- 0.21
sigma5 <- 0.32

n_reps <- 20

Sv0 <- 4.5*10^6;  Iv0 <- 4.7*10^3
Sh0 <- 4.4*10^7;  Ih0 <- 1.3144*10^4;  Rh0 <- 10000

## ── 2. Build T_vec and P_vec ──────────────────────────────────────────────────

T_vec <- TemData %>%
  group_by(month) %>%
  summarise(temp = mean(temp_celsius, na.rm = TRUE)) %>%
  arrange(month) %>%
  pull(temp)

P_vec_raw <- rain_data %>%
  filter(district == "gushegu" & month >= 1 & month <= 12) %>%
  group_by(month) %>%
  summarise(precip = mean(relative_total_precipitation_mean_month, na.rm = TRUE)) %>%
  arrange(month) %>%
  pull(precip)

P_vec <- c(P_vec_raw[2:12], P_vec_raw[1]) / 100

## ── 3. VC component functions ─────────────────────────────────────────────────

m_P <- function(P) pmax(0, 0.01 * P)
a_T <- function(T) pmax(0, 0.000202 * T * (T - 12.3) * sqrt(pmax(0, 40 - T)))
p_T <- function(T) exp(-(T - 25)^2 / (2 * 10^2))
n_T <- function(T) 111 / (T - 16)

## ── 4. Compute V_CAP monthly & normalize ─────────────────────────────────────

V_CAP_monthly <- numeric(12)
for (j in 1:12) {
  p  <- p_T(T_vec[j])
  lp <- -log(p)
  if (lp <= 0 || is.nan(lp) || is.infinite(lp)) {
    V_CAP_monthly[j] <- 0
  } else {
    V_CAP_monthly[j] <- m_P(P_vec[j]) * a_T(T_vec[j])^2 * p^n_T(T_vec[j]) / lp
  }
}

V_CAP_norm <- V_CAP_monthly / max(V_CAP_monthly, na.rm = TRUE)

## ── 5. OPTION 2: Linear interpolation onto 120-point grid ────────────────────

monthly_times   <- seq(0, 11/12, 1/12)
fine_time_local <- seq(0, 1 - 1/120, 1/120)

vc_vals <- approx(
  x      = c(monthly_times, 1),
  y      = c(V_CAP_norm, V_CAP_norm[1]),  # wrap Jan back at end
  xout    = fine_time_local,
  method = "linear",                       # OPTIONS 2: smooth the spike
  rule   = 2
)$y

vc_df <- data.frame(time = fine_time_local, vc = vc_vals)

## ── 6. OPTION 1: Match annual integral of f_period ───────────────────────────

f_integral  <- mean(600 * df_period$relative_total_precipitation_mean_month_lag)
vc_integral <- mean(vc_df$vc)
scaling_factor <- f_integral / vc_integral

print(paste("f_period annual mean:", round(f_integral, 4)))
print(paste("vc_period annual mean:", round(vc_integral, 4)))
print(paste("scaling factor applied:", round(scaling_factor, 4)))

## ── 7. vc_period with both fixes applied ─────────────────────────────────────

vc_period <- function(i) {
  scaling_factor * vc_df$vc[which(abs(vc_df$time - (time[i] %% 1)) < 10^-5)]
}

## ── 8. Diagnostic: compare f_period vs fixed vc_period shape ─────────────────


f_vals <- sapply(seq_along(fine_time_local), function(i) {
  600 * df_period$relative_total_precipitation_mean_month_lag[
    which.min(abs(df_period$time - fine_time_local[i]))
  ]
})

diag_df <- data.frame(
  time      = fine_time_local,
  f_period  = f_vals,
  vc_period = scaling_factor * vc_df$vc
) %>%
  pivot_longer(-time, names_to = "forcing", values_to = "value")

p_diag <- ggplot(diag_df, aes(x = time, y = value, color = forcing)) +
  geom_line(linewidth = 1) +
  scale_x_continuous(breaks = monthly_times, labels = month.abb) +  # fix: 12 breaks = 12 labels
  scale_color_manual(values = c("f_period" = "steelblue", "vc_period" = "firebrick")) +
  labs(title = "Forcing comparison after Option 1+2 fix",
       x = "Month", y = "Scaled forcing") +
  theme_bw()

print(p_diag)

## ── Milstein SDE ──────────────────────────────────────────────────────────────

results_vc <- list()
set.seed(123)

for (rep in 1:n_reps) {
  Sv <- numeric(length(time)); Iv <- numeric(length(time))
  Sh <- numeric(length(time)); Ih <- numeric(length(time))
  Rh <- numeric(length(time)); Nh <- numeric(length(time))
  
  Sv[1] <- Sv0; Iv[1] <- Iv0; Sh[1] <- Sh0
  Ih[1] <- Ih0; Rh[1] <- Rh0
  Nh[1] <- Sh0 + Ih0 + Rh0
  
  for (i in 1:N) {
    dB  <- rnorm(5, mean = 0, sd = sqrt(dt))
    dB2 <- dB^2 - dt
    
    Sv[i+1] <- Sv[i] + (vc_period(i)*Lambda - alpha*Sv[i]*Ih[i] - (mu + mu*vc_exp_decay(i,time=time,interv=IRScampaigns))*Sv[i])*dt + sigma1*Sv[i]*dB[1] + 0.5*sigma1^2*Sv[i]*dB2[1]
    Iv[i+1] <- Iv[i] + (alpha*Sv[i]*Ih[i]   - (mu + mu*vc_exp_decay(i,time=time,interv=IRScampaigns))*Iv[i])*dt + sigma2*Iv[i]*dB[2] + 0.5*sigma2^2*Iv[i]*dB2[2]
    Sh[i+1] <- Sh[i] + (lambda - beta*Sh[i]*Iv[i] - delta*Sh[i] + gamma*Rh[i])*dt + sigma3*Sh[i]*dB[3] + 0.5*sigma3^2*Sh[i]*dB2[3]
    Ih[i+1] <- Ih[i] + (beta*Sh[i]*Iv[i] - (delta+k+d)*Ih[i])*dt + sigma4*Ih[i]*dB[4] + 0.5*sigma4^2*Ih[i]*dB2[4]
    Rh[i+1] <- Rh[i] + (k*Ih[i] - (delta+gamma)*Rh[i])*dt + sigma5*Rh[i]*dB[5] + 0.5*sigma5^2*Rh[i]*dB2[5]
    Nh[i+1] <- Sh[i+1] + Ih[i+1] + Rh[i+1]
  }
  
  results_vc[[rep]] <- data.frame(
    time      = rep(time, 5),
    value     = c(Sv, Iv, Sh, Ih, Rh),
    variable  = factor(rep(c("S_v","I_v","S_h","I_h","R_h"), each=length(time))),
    replicate = rep(rep, length(time)*5)
  )
}

## ── Plot simulation ───────────────────────────────────────────────────────────

do.call(rbind, results_vc) %>%
  pivot_wider(id_cols=c("time","replicate"), names_from=variable, values_from=value) %>%
  mutate(N_h=S_h+I_h+R_h, prev_h=500*I_h/N_h) %>%
  group_by(time) %>%
  mutate(prev_h_mean=mean(prev_h)) -> df_vc

ggplot() +
  geom_line(data=df_vc, aes(x=time, y=prev_h, group=replicate), color="grey", alpha=0.6) +
  geom_line(data=df_vc, aes(x=time, y=prev_h_mean), color="black") +
  geom_vline(xintercept=c(IRScampaigns[[1]]["t"], IRScampaigns[[2]]["t"], IRScampaigns[[3]]["t"]),
             linetype="dashed", color="black") +
  geom_point(data=df_prev, aes(x=time, y=prevalence_under5), color="blue") +
  scale_x_continuous(labels=2015:2023, breaks=0:8) +
  labs(title="VC-driven Milstein: Option 1+2 fix", x="Time", y="Prevalence") +
  theme_minimal() +
  theme(legend.position="none") +
  annotate("text", x=1, y=0.9,
           label="Grey: Simulations   |   Black: Mean   |   Dashed: IRS   |   Blue: Observed",
           size=4, hjust=0, fontface="italic")










## ══ VC-DRIVEN SIMULATION WITH 5-YEAR BURN-IN (2010-2022) ═════════════════



## ── Simulation settings ───────────────────────────────────────────────────────
burn_in <- 5        # burn-in years (2010-2014)
TT      <- 8        # data period (2015-2022)
TT_full <- burn_in + TT   # total = 13 years

dt      <- 1/120
N       <- TT_full / dt
time    <- round(seq(0, TT_full, by = dt), 8)

## ── Model parameters ─────────────────────────────────────────────────────────
Lambda <- 1.0182*10^7
#alpha  <- 1.3499*10^-3
alpha  <- 0.00175
mu     <- 9.125
lambda <- 5.9869*10^5
#beta   <- 4.761*10^-9
beta   <- 4.0*10^-9
delta  <- 0.00645
gamma  <- 0.20064
k      <- 3
d      <- 0.0336

sigma1 <- 0.32*2
sigma2 <- 0.23*2
sigma3 <- 0.15
sigma4 <- 0.21
sigma5 <- 0.32

## ── R0 ────────────────────────────────────────────────────────────────────────
R0 <- sqrt(Lambda * lambda * alpha * beta /
             ((mu + sigma1^2/2) * (mu + sigma2^2/2) *
                (delta + sigma3^2/2) *
                (delta + k + d + sigma4^2/2)))
print(paste("R0 =", round(R0, 4)))

## ── Build T_vec and P_vec ─────────────────────────────────────────────────────
T_vec <- TemData %>%
  group_by(month) %>%
  summarise(temp = mean(temp_celsius, na.rm = TRUE)) %>%
  arrange(month) %>%
  pull(temp)

P_vec_raw <- rain_data %>%
  filter(district == "gushegu" & month >= 1 & month <= 12) %>%
  group_by(month) %>%
  summarise(precip = mean(relative_total_precipitation_mean_month,
                          na.rm = TRUE)) %>%
  arrange(month) %>%
  pull(precip)

P_vec <- c(P_vec_raw[2:12], P_vec_raw[1]) / 100

## ── VC component functions ────────────────────────────────────────────────────
m_P <- function(P) pmax(0, 0.01 * P)
a_T <- function(T) pmax(0, 0.000202 * T * (T - 12.3) * sqrt(pmax(0, 40 - T)))
p_T <- function(T) exp(-(T - 25)^2 / (2 * 10^2))
n_T <- function(T) 111 / (T - 16)

## ── Compute V_CAP monthly and normalize ──────────────────────────────────────
V_CAP_monthly <- numeric(12)
for (j in 1:12) {
  p  <- p_T(T_vec[j])
  lp <- -log(p)
  if (lp <= 0 || is.nan(lp) || is.infinite(lp)) {
    V_CAP_monthly[j] <- 0
  } else {
    V_CAP_monthly[j] <- m_P(P_vec[j]) * a_T(T_vec[j])^2 * p^n_T(T_vec[j]) / lp
  }
}

V_CAP_norm <- V_CAP_monthly / max(V_CAP_monthly, na.rm = TRUE)

## ── Option 2: Linear interpolation onto 120-point fine grid ──────────────────
monthly_times   <- seq(0, 11/12, 1/12)
fine_time_local <- seq(0, 1 - 1/120, 1/120)

vc_vals <- approx(
  x      = c(monthly_times, 1),
  y      = c(V_CAP_norm, V_CAP_norm[1]),
  xout   = fine_time_local,
  method = "linear",
  rule   = 2
)$y

vc_df <- data.frame(time = fine_time_local, vc = vc_vals)

## ── Option 1: Match annual integral of f_period ───────────────────────────────
f_integral     <- mean(600 * df_period$relative_total_precipitation_mean_month_lag)
vc_integral    <- mean(vc_df$vc)
scaling_factor <- f_integral / vc_integral

print(paste("f_period annual mean:", round(f_integral, 4)))
print(paste("vc_period annual mean:", round(vc_integral, 4)))
print(paste("scaling factor applied:", round(scaling_factor, 4)))

## ── vc_period function (works on full 0-13 time grid via %% 1) ───────────────
vc_period <- function(i) {
  scaling_factor * vc_df$vc[which(abs(vc_df$time - (time[i] %% 1)) < 10^-5)]
}

## ── Shift IRS campaigns by burn_in ───────────────────────────────────────────
IRScampaigns_shifted <- IRScampaigns
for(j in seq_along(IRScampaigns_shifted)){
  IRScampaigns_shifted[[j]]["t"] <- IRScampaigns[[j]]["t"] + burn_in
}

## ── Initial conditions ────────────────────────────────────────────────────────
Sv0 <- 4.5*10^6
Iv0 <- 4.7*10^3
Sh0 <- 4.4*10^7
Ih0 <- 1.3144*10^4
Rh0 <- 10000

n_reps <- 20

## ── Milstein simulation ───────────────────────────────────────────────────────
results <- list()
set.seed(123)

for (rep in 1:n_reps) {
  
  Sv <- numeric(length(time))
  Iv <- numeric(length(time))
  Sh <- numeric(length(time))
  Ih <- numeric(length(time))
  Rh <- numeric(length(time))
  Nh <- numeric(length(time))
  
  Sv[1] <- Sv0;  Iv[1] <- Iv0
  Sh[1] <- Sh0;  Ih[1] <- Ih0
  Rh[1] <- Rh0
  Nh[1] <- Sh0 + Ih0 + Rh0
  
  for (i in 1:N) {
    dB  <- rnorm(5, mean = 0, sd = sqrt(dt))
    dB2 <- dB^2 - dt
    
    ## ── Vector equations ─────────────────────────────────────────────────────
    Sv[i+1] <- Sv[i] + (vc_period(i) * Lambda
                        - alpha * Sv[i] * Ih[i]
                        - (mu + mu * vc_exp_decay(i, time = time,
                                                  interv = IRScampaigns_shifted)) * Sv[i]) * dt +
      sigma1 * Sv[i] * dB[1] + 0.5 * sigma1^2 * Sv[i] * dB2[1]
    
    Iv[i+1] <- Iv[i] + (alpha * Sv[i] * Ih[i]
                        - (mu + mu * vc_exp_decay(i, time = time,
                                                  interv = IRScampaigns_shifted)) * Iv[i]) * dt +
      sigma2 * Iv[i] * dB[2] + 0.5 * sigma2^2 * Iv[i] * dB2[2]
    
    ## ── Human equations ──────────────────────────────────────────────────────
    Sh[i+1] <- Sh[i] + (lambda
                        - beta * Sh[i] * Iv[i]
                        - delta * Sh[i]
                        + gamma * Rh[i]) * dt +
      sigma3 * Sh[i] * dB[3] + 0.5 * sigma3^2 * Sh[i] * dB2[3]
    
    Ih[i+1] <- Ih[i] + (beta * Sh[i] * Iv[i]
                        - (delta + k + d) * Ih[i]) * dt +
      sigma4 * Ih[i] * dB[4] + 0.5 * sigma4^2 * Ih[i] * dB2[4]
    
    Rh[i+1] <- Rh[i] + (k * Ih[i]
                        - (delta + gamma) * Rh[i]) * dt +
      sigma5 * Rh[i] * dB[5] + 0.5 * sigma5^2 * Rh[i] * dB2[5]
    
    Nh[i+1] <- Sh[i+1] + Ih[i+1] + Rh[i+1]
  }
  
  results[[rep]] <- data.frame(
    time      = rep(time, 5),
    value     = c(Sv, Iv, Sh, Ih, Rh),
    variable  = factor(rep(c("S_v","I_v","S_h","I_h","R_h"),
                           each = length(time))),
    replicate = rep(rep, length(time) * 5)
  )
}

## ── Combine and compute prevalence ───────────────────────────────────────────
all_data <- do.call(rbind, results)

all_data %>%
  pivot_wider(id_cols  = c("time","replicate"),
              names_from  = variable,
              values_from = value) %>%
  mutate(N_h    = S_h + I_h + R_h,
         prev_h = 500 * I_h / N_h) %>%
  group_by(time) %>%
  mutate(prev_h_mean = mean(prev_h)) -> df_vc

## ── Plot ─────────────────────────────────────────────────────────────────────
start_year <- 2010

ggplot() +
  ## burn-in shading
  annotate("rect",
           xmin = 0, xmax = burn_in,
           ymin = -Inf, ymax = Inf,
           fill = "lightblue", alpha = 0.2) +
  annotate("text",
           x    = burn_in / 2, y = 0.95,
           label = "Burn-in\n(2010-2014)",
           size = 3.5, color = "steelblue") +
  ## simulation lines
  geom_line(data = df_vc,
            aes(x = time, y = prev_h, group = replicate),
            color = "grey", alpha = 0.6) +
  geom_line(data = df_vc,
            aes(x = time, y = prev_h_mean),
            color = "black") +
  ## IRS lines
  geom_vline(xintercept = c(IRScampaigns_shifted[[1]]["t"],
                            IRScampaigns_shifted[[2]]["t"],
                            IRScampaigns_shifted[[3]]["t"]),
             linetype = "dashed", color = "orange") +
  ## observed data shifted to new time scale
  geom_point(data = df_prev %>%
               mutate(time = time + burn_in),
             aes(x = time, y = prevalence_under5),
             color = "blue", size = 2) +
  ## x-axis calendar years
  scale_x_continuous(
    breaks = 0:TT_full,
    labels = start_year:(start_year + TT_full)
  ) +
  labs(title = "VC-driven Milstein Simulation with 5-Year Burn-in (2010-2022)",
       x = "Year", y = "Prevalence") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  annotate("text", x = burn_in + 0.2, y = 0.88,
           label = "Grey: Replicates  |  Black: Mean  |  Orange: IRS  |  Blue: Observed",
           size = 3.5, hjust = 0, fontface = "italic")



## ── Prepare rates ─────────────────────────────────────────────────────────────
New_Prev %>%
  filter(organisationunitname == "Gushiegu") %>%
  mutate(
    date           = as.Date(paste(
      sub(".* ", "", periodname),
      match(sub(" .*", "", periodname), month.name),
      "01", sep = "-")),
    month          = match(sub(" .*", "", periodname), month.name),
    year           = as.numeric(sub(".* ", "", periodname)),
    time           = (year - 2015) + (month - 1) / 12,
    testing_rate   = Uncomplicated.Malaria.Suspected.Tested /
      Uncomplicated.Malaria.suspected,
    testing_scaled = (testing_rate - min(testing_rate, na.rm = TRUE)) /
      (max(testing_rate, na.rm = TRUE) -
         min(testing_rate, na.rm = TRUE))
  ) %>%
  select(time, date, testing_rate, testing_scaled) -> df_testing

## ── Plot 1: Testing rate rescaled ─────────────────────────────────────────────
start_year <- 2010

ggplot() +
  annotate("rect",
           xmin = 0, xmax = burn_in,
           ymin = -Inf, ymax = Inf,
           fill = "lightblue", alpha = 0.2) +
  annotate("text",
           x = burn_in / 2, y = 0.95,
           label = "Burn-in\n(2010-2014)",
           size = 3.5, color = "steelblue") +
  geom_line(data = df_vc,
            aes(x = time, y = prev_h, group = replicate),
            color = "grey", alpha = 0.6) +
  geom_line(data = df_vc,
            aes(x = time, y = prev_h_mean),
            color = "black") +
  geom_vline(xintercept = c(IRScampaigns_shifted[[1]]["t"],
                            IRScampaigns_shifted[[2]]["t"],
                            IRScampaigns_shifted[[3]]["t"]),
             linetype = "dashed", color = "orange") +
  geom_point(data = df_testing %>%
               mutate(time = time + burn_in),
             aes(x = time, y = testing_scaled),
             color = "darkgreen", size = 2) +
  scale_x_continuous(breaks = 0:TT_full,
                     labels = start_year:(start_year + TT_full)) +
  scale_y_continuous(
    name = "Model Prevalence",
    sec.axis = sec_axis(
      ~ . * (max(df_testing$testing_rate, na.rm = TRUE) -
               min(df_testing$testing_rate, na.rm = TRUE)) +
        min(df_testing$testing_rate, na.rm = TRUE),
      name   = "Testing Rate",
      labels = scales::percent_format()
    )
  ) +
  labs(title = "VC-driven Model vs Testing Rate (rescaled)",
       x = "Year") +
  theme_minimal() +
  theme(legend.position     = "none",
        axis.text.x         = element_text(angle = 45, hjust = 1),
        axis.title.y.right  = element_text(color = "darkgreen"),
        axis.text.y.right   = element_text(color = "darkgreen")) +
  annotate("text", x = burn_in + 0.2, y = 0.88,
           label = "Grey: Replicates  |  Black: Mean  |  Orange: IRS  |  Green: Testing Rate",
           size = 3.5, hjust = 0, fontface = "italic")




## ── Prepare positivity rate ───────────────────────────────────────────────────
New_Prev %>%
  filter(organisationunitname == "Gushiegu") %>%
  mutate(
    date            = as.Date(paste(
      sub(".* ", "", periodname),
      match(sub(" .*", "", periodname), month.name),
      "01", sep = "-")),
    month           = match(sub(" .*", "", periodname), month.name),
    year            = as.numeric(sub(".* ", "", periodname)),
    time            = (year - 2015) + (month - 1) / 12,
    positivity_rate = Uncomplicated.Malaria.Tested.Positive /
      Uncomplicated.Malaria.Suspected.Tested
  ) %>%
  select(time, date, positivity_rate) -> df_positivity

## ── Plot 2: Positivity rate ───────────────────────────────────────────────────
start_year <- 2010

ggplot() +
  annotate("rect",
           xmin = 0, xmax = burn_in,
           ymin = -Inf, ymax = Inf,
           fill = "lightblue", alpha = 0.2) +
  annotate("text",
           x = burn_in / 2, y = 0.95,
           label = "Burn-in\n(2010-2014)",
           size = 3.5, color = "steelblue") +
  geom_line(data = df_vc,
            aes(x = time, y = prev_h, group = replicate),
            color = "grey", alpha = 0.6) +
  geom_line(data = df_vc,
            aes(x = time, y = prev_h_mean),
            color = "black") +
  geom_vline(xintercept = c(IRScampaigns_shifted[[1]]["t"],
                            IRScampaigns_shifted[[2]]["t"],
                            IRScampaigns_shifted[[3]]["t"]),
             linetype = "dashed", color = "orange") +
  geom_point(data = df_positivity %>%
               mutate(time = time + burn_in),
             aes(x = time, y = positivity_rate),
             color = "red", size = 2) +
  scale_x_continuous(breaks = 0:TT_full,
                     labels = start_year:(start_year + TT_full)) +
  labs(title = "VC-driven Model vs Positivity Rate",
       x = "Year", y = "Prevalence / Positivity Rate") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text.x     = element_text(angle = 45, hjust = 1)) +
  annotate("text", x = burn_in + 0.2, y = 0.88,
           label = "Grey: Replicates  |  Black: Mean  |  Orange: IRS  |  Red: Positivity Rate",
           size = 3.5, hjust = 0, fontface = "italic")











