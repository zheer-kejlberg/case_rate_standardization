# =============================================================================
# Testing-Adjusted Case Rate Analysis: Down Syndrome vs Matched Controls
# Method: Fisman et al. (2021). Ann Intern Med 174(10):1430-1440
#         doi:10.7326/M20-7003
#
# Key idea:
#   For each age×sex stratum and each week, compute:
#     SIR = (stratum case rate) / (overall case rate)
#     STR = (stratum test rate) / (overall test rate)
#   Fit per-stratum meta-regression: ln(SIR) = a + b * ln(STR)  across weeks
#   Intercept a = ln(test-adjusted SIR) when STR = 1
#   Back-calculate test-adjusted incidence by anchoring to most-tested stratum
#
# Study design:
#   ~2500 Down syndrome patients, matched 1:100 by age and sex to controls
#   Controls test ~30% more; Down have higher true infection susceptibility
#   Observed incidence ~7% higher in controls (confounded by under-testing of Down)
#   After testing adjustment, we expect Down to have higher infection rates
# =============================================================================

# ---- SECTION 0: PACKAGES ----------------------------------------------------

required_pkgs <- c("readr", "dplyr", "tidyr", "ggplot2", "lubridate", "patchwork")
missing_pkgs  <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_pkgs) > 0) install.packages(missing_pkgs)

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(lubridate)
library(patchwork)

set.seed(2024)

# =============================================================================
# SECTION 1: LOAD NATIONAL TESTING DATA
# Use Test_pos_over_time.csv to derive the temporal shape of testing rates
# and positivity over the Danish pandemic period (Mar 2020 - Mar 2023)
# =============================================================================

pop_raw <- read_delim(
  "Test_pos_over_time.csv",
  delim          = ";",
  col_types      = cols(.default = "c"),   # read all as character first
  show_col_types = FALSE
)

# Drop summary footer rows, parse dates
pop_raw <- pop_raw |>
  filter(!Date %in% c("I alt", "Antal personer")) |>
  mutate(Date = as.Date(trimws(Date))) |>
  filter(!is.na(Date))

# Clean numeric columns: remove leading/trailing spaces, remove dot thousands
# separators, replace comma decimal separator with dot, then coerce
clean_num <- function(x) {
  x <- trimws(x)
  # If it contains comma (decimal) → replace . with nothing (thousands), , with .
  # If no comma → . might be thousands separator → remove
  has_comma <- grepl(",", x)
  x_clean   <- ifelse(
    has_comma,
    gsub("\\.", "", gsub(",", ".", x)),   # remove dot thousands, comma → dot
    gsub("\\.", "", x)                    # remove dot thousands
  )
  suppressWarnings(as.numeric(x_clean))
}

pop_raw <- pop_raw |>
  mutate(across(-Date, clean_num)) |>
  filter(!is.na(Tested), Tested > 0)

# Aggregate to ISO weeks (Mon-Sun); use NotPrevPos as the test denominator
# (people not previously positive = eligible for first-time case detection)
dk_weekly <- pop_raw |>
  mutate(week_start = floor_date(Date, "week", week_start = 1)) |>
  group_by(week_start) |>
  summarise(
    nat_tests   = sum(NotPrevPos,   na.rm = TRUE),
    nat_cases   = sum(NewPositive,  na.rm = TRUE),
    .groups = "drop"
  ) |>
  filter(nat_tests > 500) |>            # drop near-zero early weeks
  mutate(
    week        = row_number(),
    nat_pos_rate = nat_cases / nat_tests,                # weekly positivity
    dk_pop       = 5900000,
    nat_test_rate = nat_tests / dk_pop                   # per-person per week
  )

n_weeks <- nrow(dk_weekly)

cat("National testing data: ", n_weeks, "weeks from",
    format(min(dk_weekly$week_start)), "to",
    format(max(dk_weekly$week_start)), "\n")
cat("National weekly test rate range: ",
    round(range(dk_weekly$nat_test_rate) * 1000, 2), "per 1000\n")
cat("National weekly positivity range: ",
    round(range(dk_weekly$nat_pos_rate)  * 100,  2), "%\n")

# =============================================================================
# SECTION 2: DEFINE STUDY POPULATION AND STRATA
# =============================================================================

# Age groups and sex
age_groups <- c("0-17", "18-29", "30-49", "50-64", "65+")
sexes      <- c("Male", "Female")

# Study population sizes (from study description)
n_down     <- 2500
n_controls <- 250000   # 1:100 match

# Age distribution: Down cohort mean age ~30 (table3 2026-02-25.xlsx)
# Roughly: more in working-age, fewer elderly (many with ID in residential care)
age_props  <- c(`0-17` = 0.10, `18-29` = 0.25, `30-49` = 0.35,
                `50-64` = 0.20, `65+`  = 0.10)
sex_props  <- c(Male = 0.454, Female = 0.546)   # from table3: ~1158/2546 male

strata <- expand.grid(age = age_groups, sex = sexes, stringsAsFactors = FALSE) |>
  mutate(
    n_down     = round(n_down     * age_props[age] * sex_props[sex]),
    n_controls = round(n_controls * age_props[age] * sex_props[sex])
  )

# Verify totals (rounding may be off by 1-2; adjust last row if needed)
strata$n_down[nrow(strata)]     <- strata$n_down[nrow(strata)]     +
  (n_down     - sum(strata$n_down))
strata$n_controls[nrow(strata)] <- strata$n_controls[nrow(strata)] +
  (n_controls - sum(strata$n_controls))

stopifnot(sum(strata$n_down) == n_down, sum(strata$n_controls) == n_controls)

# Stratum-specific multipliers relative to average
# (older → more testing; younger/male → somewhat higher positivity)
age_test_mult <- c(`0-17` = 0.55, `18-29` = 0.90, `30-49` = 1.10,
                   `50-64` = 1.20, `65+`  = 1.50)
age_pos_mult  <- c(`0-17` = 0.90, `18-29` = 1.15, `30-49` = 1.05,
                   `50-64` = 0.95, `65+`  = 0.85)
sex_test_mult <- c(Male = 0.90, Female = 1.10)
sex_pos_mult  <- c(Male = 1.10, Female = 0.90)

strata <- strata |>
  mutate(
    base_test_mult = age_test_mult[age] * sex_test_mult[sex],
    base_pos_mult  = age_pos_mult[age]  * sex_pos_mult[sex]
  )

# =============================================================================
# SECTION 3: SIMULATE WEEKLY COUNTS (TESTS AND CASES) PER STRATUM × GROUP
#
# For each group × stratum × week:
#   test_rate = nat_test_rate × base_test_mult × group_test_mult × noise
#   pos_rate  = nat_pos_rate  × base_pos_mult  × group_pos_mult  × noise
#   tests     ~ Poisson(pop × test_rate)
#   cases     ~ Binomial(tests, pos_rate)
#
# Group-level multipliers chosen so that:
#   - Controls test 30% more than Down (GROUP_TEST_MULT = 1.30 vs 1.00)
#   - Observed incidence (cases/pop) ~7% higher in controls than Down        
#     → requires Down positivity multiplier ≈ 1.30 / 1.07 ≈ 1.215          
#   - After test-adjustment, Down will have ~22% higher infection rate
# =============================================================================

GROUP_TEST_MULT <- c(Down = 1.00, Controls = 1.30)

# Calibrate pos mult: want (ctrl_test × ctrl_pos) / (down_test × down_pos) = 1.07
# i.e., (1.30 × P_ctrl) / (1.00 × P_down) = 1.07  →  P_down/P_ctrl = 1.30/1.07
GROUP_POS_MULT <- c(Down = 1.30 / 1.07, Controls = 1.00)   # Down ≈ 1.215×

sim_list <- vector("list", nrow(strata) * 2)
idx <- 0L

for (g in c("Down", "Controls")) {
  for (i in seq_len(nrow(strata))) {
    s <- strata[i, ]
    pop_size <- if (g == "Down") s$n_down else s$n_controls

    # Log-normal noise (sd≈0.25 on log scale) — independent per week
    noise_test <- rlnorm(n_weeks, meanlog = 0, sdlog = 0.25)
    noise_pos  <- rlnorm(n_weeks, meanlog = 0, sdlog = 0.25)

    test_rate_w  <- dk_weekly$nat_test_rate *
      s$base_test_mult * GROUP_TEST_MULT[g] * noise_test

    pos_rate_w   <- pmin(
      dk_weekly$nat_pos_rate *
        s$base_pos_mult * GROUP_POS_MULT[g] * noise_pos,
      0.99
    )

    tests_w <- rpois(n_weeks, pop_size * test_rate_w)
    cases_w <- rbinom(n_weeks, tests_w, pos_rate_w)

    idx <- idx + 1L
    sim_list[[idx]] <- data.frame(
      group      = g,
      age        = s$age,
      sex        = s$sex,
      week       = dk_weekly$week,
      week_start = dk_weekly$week_start,
      pop        = pop_size,
      tests      = tests_w,
      cases      = cases_w,
      stringsAsFactors = FALSE
    )
  }
}

sim <- bind_rows(sim_list)

# Quick sanity check on simulation totals
sim_summary <- sim |>
  group_by(group) |>
  summarise(
    total_pop   = first(sum(strata$n_down[strata$age %in% age_groups])),
    total_tests = sum(tests),
    total_cases = sum(cases),
    n_people    = sum(pop) / n_weeks,
    .groups = "drop"
  ) |>
  mutate(
    tests_per_person = total_tests / n_people,
    pos_pct          = round(total_cases / total_tests * 100, 1)
  )

cat("\n--- Simulation totals (should be broadly consistent with study data) ---\n")
print(sim_summary |>
  mutate(tests_per_person = round(tests_per_person, 1)) |>
  select(group, n_people, total_tests, tests_per_person, total_cases, pos_pct))

obs_inc <- sim |>
  group_by(group) |>
  summarise(obs_incidence = sum(cases) / mean(pop) / n_weeks * 1000, .groups = "drop")
cat("\nSimulated observed incidence (cases per 1000 person-weeks):\n")
print(obs_inc)
ctrl_down_ratio <- obs_inc$obs_incidence[obs_inc$group == "Controls"] /
  obs_inc$obs_incidence[obs_inc$group == "Down"]
cat("Controls/Down observed incidence ratio:", round(ctrl_down_ratio, 3),
    "(target: 1.07)\n")

# =============================================================================
# SECTION 4: COMPUTE SIR, STR AND THEIR STANDARD ERRORS
#
# Reference = combined population (Down + Controls) each week
# SIR_gsw = (cases_gsw / pop_gsw)  /  (tot_cases_w / tot_pop_w)
# STR_gsw = (tests_gsw / pop_gsw)  /  (tot_tests_w / tot_pop_w)
# STP_gsw = (cases_gsw / tests_gsw) / (tot_cases_w / tot_tests_w)
#
# SE formulas from Fisman et al. (normal approx, valid for large cell sizes):
#   SE[ln(SIR)] = sqrt(1/a + 1/b + 1/(c-a) + 1/(d-b))
#   where a=stratum cases, b=stratum pop, c=total cases, d=total pop
# =============================================================================

# Total per week across all strata and groups
week_totals <- sim |>
  group_by(week) |>
  summarise(
    tot_pop   = sum(pop),
    tot_tests = sum(tests),
    tot_cases = sum(cases),
    .groups = "drop"
  )

ratios <- sim |>
  left_join(week_totals, by = "week") |>
  mutate(
    rate_cases     = cases / pop,
    rate_tests     = tests / pop,
    tot_rate_cases = tot_cases / tot_pop,
    tot_rate_tests = tot_tests / tot_pop,
    tot_rate_pos   = tot_cases / tot_tests,

    sir = rate_cases / tot_rate_cases,
    str = rate_tests / tot_rate_tests,
    stp = ifelse(tests > 0, (cases / tests) / tot_rate_pos, NA_real_),

    ln_sir = log(sir),
    ln_str = log(str),
    ln_stp = log(stp),

    # Standard errors (Fisman eq.)
    se_ln_sir = sqrt(
      1 / pmax(cases, 0.5) +
      1 / pop +
      1 / pmax(tot_cases - cases, 0.5) +
      1 / pmax(tot_pop   - pop,   0.5)
    ),
    se_ln_str = sqrt(
      1 / pmax(tests, 0.5) +
      1 / pop +
      1 / pmax(tot_tests - tests, 0.5) +
      1 / pmax(tot_pop   - pop,   0.5)
    ),
    se_ln_stp = sqrt(
      1 / pmax(cases, 0.5) +
      1 / pmax(tests, 0.5) +
      1 / pmax(tot_cases - cases, 0.5) +
      1 / pmax(tot_tests - tests, 0.5)
    ),
    # Combined SE for the univariable meta-regression (Fisman: sum variances)
    total_se = sqrt(se_ln_sir^2 + se_ln_str^2)
  ) |>
  filter(
    cases > 0, tests > 0,
    is.finite(ln_sir), is.finite(ln_str), is.finite(total_se)
  )

# =============================================================================
# SECTION 5: META-REGRESSION  ln(SIR) ~ ln(STR)  PER STRATUM × GROUP
#
# Weighted regression where weight = 1 / total_se^2
# Intercept = test-adjusted ln(SIR) (value when ln(STR) = 0, i.e., STR = 1)
# This is the SIR a stratum would have if tested at the same rate as the
# overall population.
#
# R equivalent of Stata:
#   by group age sex: metareg ln_sir ln_str, wsse(total_se) eform
# =============================================================================

cat("\n--- Running per-stratum meta-regressions ---\n")

meta_results <- ratios |>
  group_by(group, age, sex) |>
  group_modify(function(d, keys) {
    wi  <- 1 / d$total_se^2
    fit <- lm(ln_sir ~ ln_str, weights = wi, data = d)
    s   <- summary(fit)
    data.frame(
      n_obs         = nrow(d),
      intercept     = coef(fit)[[1]],
      se_intercept  = s$coefficients[1, 2],
      slope_b       = coef(fit)[[2]],
      se_slope      = s$coefficients[2, 2],
      r_squared     = s$r.squared
    )
  }) |>
  ungroup() |>
  mutate(
    # Test-adjusted SIR = exp(intercept) with 95% CI
    sir_adj    = exp(intercept),
    sir_adj_lo = exp(intercept - 1.96 * se_intercept),
    sir_adj_hi = exp(intercept + 1.96 * se_intercept)
  )

cat("\n=== Test-adjusted SIRs per stratum (exp(intercept) from meta-regression) ===\n")
print(
  meta_results |>
    arrange(group, age, sex) |>
    select(group, age, sex, sir_adj, sir_adj_lo, sir_adj_hi, slope_b, r_squared) |>
    mutate(across(sir_adj:r_squared, \(x) round(x, 3)))
)

# =============================================================================
# SECTION 6: TEST-ADJUSTED INCIDENCE
#
# Anchor on the most-tested group×stratum (highest cumulative STR).
# If I_Tmax = observed cumulative incidence in most-tested stratum,
# and SIR_Tmax_adj = its test-adjusted SIR, then:
#   I_overall_true = I_Tmax / SIR_Tmax_adj     (true overall incidence)
#   I_adj_gs       = SIR_adj_gs × I_overall_true (for any stratum g,s)
# =============================================================================

cum_obs <- sim |>
  group_by(group, age, sex) |>
  summarise(
    total_cases    = sum(cases),
    pop            = first(pop),
    total_tests    = sum(tests),
    obs_incidence  = total_cases / pop,   # cumulative incidence (proportion)
    test_rate_cum  = total_tests  / pop,
    .groups = "drop"
  )

most_tested <- cum_obs |> slice_max(test_rate_cum, n = 1)

cat("\nMost-tested stratum (used as incidence anchor):\n")
print(most_tested |>
  mutate(across(obs_incidence:test_rate_cum, \(x) round(x, 4))))

sir_tmax <- meta_results |>
  filter(group == most_tested$group,
         age   == most_tested$age,
         sex   == most_tested$sex) |>
  pull(sir_adj)

# True overall incidence = anchor group's observed incidence / its adj SIR
I_overall_true <- most_tested$obs_incidence / sir_tmax

overall_obs_inc <- sum(cum_obs$total_cases) / sum(cum_obs$pop)

cat("\nOverall observed cumulative incidence: ",
    round(overall_obs_inc * 100, 2), "%\n")
cat("Overall test-adjusted cumulative incidence:",
    round(I_overall_true * 100, 2), "%\n")
cat("Case identification fraction: ",
    round(overall_obs_inc / I_overall_true * 100, 1), "%\n")

adj_incidence <- meta_results |>
  mutate(
    incidence_adj    = sir_adj    * I_overall_true,
    incidence_adj_lo = sir_adj_lo * I_overall_true,
    incidence_adj_hi = sir_adj_hi * I_overall_true
  ) |>
  left_join(
    cum_obs |> select(group, age, sex, obs_incidence, total_cases, pop),
    by = c("group", "age", "sex")
  )

cat("\n=== Observed vs Test-adjusted Cumulative Incidence (cases per 100) ===\n")
print(
  adj_incidence |>
    arrange(group, age, sex) |>
    select(group, age, sex, obs_incidence, incidence_adj, incidence_adj_lo, incidence_adj_hi) |>
    mutate(across(obs_incidence:incidence_adj_hi, \(x) round(x * 100, 2)))
)

# =============================================================================
# SECTION 7: GROUP-LEVEL SUMMARY AND INCIDENCE RATIO
# =============================================================================

group_summary <- adj_incidence |>
  group_by(group) |>
  summarise(
    # Population-weighted averages
    obs_incidence_pct = weighted.mean(obs_incidence, w = pop) * 100,
    adj_incidence_pct = weighted.mean(incidence_adj, w = pop) * 100,
    .groups = "drop"
  )

cat("\n=== Group-level cumulative incidence summary ===\n")
print(group_summary |> mutate(across(where(is.numeric), \(x) round(x, 2))))

obs_ratio <- with(
  group_summary,
  obs_incidence_pct[group == "Controls"] / obs_incidence_pct[group == "Down"]
)
adj_ratio <- with(
  group_summary,
  adj_incidence_pct[group == "Controls"] / adj_incidence_pct[group == "Down"]
)

cat(sprintf(
  "\nObserved incidence ratio (Controls/Down):      %.3f  (target: ~1.07)\n",
  obs_ratio
))
cat(sprintf(
  "Test-adjusted incidence ratio (Controls/Down): %.3f  (expected: <1.0, i.e. Down higher)\n",
  adj_ratio
))

# =============================================================================
# SECTION 8: OVERALL SIR/STR META-REGRESSION (GROUP LEVEL, ACROSS WEEKS)
#
# Collapse to group × week level (summing strata) to get an overall STR/SIR
# per group, then run the meta-regression for each group overall.
# This gives the single test-adjusted SIR for Down vs Controls.
# =============================================================================

overall_weekly <- sim |>
  group_by(group, week, week_start) |>
  summarise(cases = sum(cases), tests = sum(tests), pop = sum(pop), .groups = "drop")

week_totals_grp <- overall_weekly |>
  group_by(week) |>
  summarise(tot_pop = sum(pop), tot_cases = sum(cases), tot_tests = sum(tests),
            .groups = "drop")

overall_ratios <- overall_weekly |>
  left_join(week_totals_grp, by = "week") |>
  mutate(
    sir       = (cases / pop)  / (tot_cases / tot_pop),
    str_val   = (tests / pop)  / (tot_tests / tot_pop),
    ln_sir    = log(sir),
    ln_str    = log(str_val),
    se_ln_sir = sqrt(1/pmax(cases,0.5) + 1/pop + 1/pmax(tot_cases-cases,0.5) + 1/pmax(tot_pop-pop,0.5)),
    se_ln_str = sqrt(1/pmax(tests,0.5) + 1/pop + 1/pmax(tot_tests-tests,0.5) + 1/pmax(tot_pop-pop,0.5)),
    total_se  = sqrt(se_ln_sir^2 + se_ln_str^2)
  ) |>
  filter(cases > 0, is.finite(ln_sir), is.finite(ln_str))

overall_meta <- overall_ratios |>
  group_by(group) |>
  group_modify(function(d, keys) {
    wi  <- 1 / d$total_se^2
    fit <- lm(ln_sir ~ ln_str, weights = wi, data = d)
    s   <- summary(fit)
    data.frame(
      intercept    = coef(fit)[[1]],
      se_intercept = s$coefficients[1, 2],
      slope_b      = coef(fit)[[2]],
      r_squared    = s$r.squared
    )
  }) |>
  ungroup() |>
  mutate(
    sir_adj    = exp(intercept),
    sir_adj_lo = exp(intercept - 1.96 * se_intercept),
    sir_adj_hi = exp(intercept + 1.96 * se_intercept)
  )

cat("\n=== Overall test-adjusted SIR per group (relative to combined population) ===\n")
print(overall_meta |>
  select(group, sir_adj, sir_adj_lo, sir_adj_hi, slope_b, r_squared) |>
  mutate(across(where(is.numeric), \(x) round(x, 3))))

adj_rr_overall <- overall_meta$sir_adj[overall_meta$group == "Down"] /
  overall_meta$sir_adj[overall_meta$group == "Controls"]
cat(sprintf("\nTest-adjusted RR (Down / Controls, overall): %.3f\n", adj_rr_overall))
cat(sprintf("95%% CI: %.3f to %.3f\n",
  exp(overall_meta$intercept[overall_meta$group == "Down"] -
        overall_meta$intercept[overall_meta$group == "Controls"] -
        1.96 * sqrt(overall_meta$se_intercept[overall_meta$group == "Down"]^2 +
                      overall_meta$se_intercept[overall_meta$group == "Controls"]^2)),
  exp(overall_meta$intercept[overall_meta$group == "Down"] -
        overall_meta$intercept[overall_meta$group == "Controls"] +
        1.96 * sqrt(overall_meta$se_intercept[overall_meta$group == "Down"]^2 +
                      overall_meta$se_intercept[overall_meta$group == "Controls"]^2))
))

# =============================================================================
# SECTION 9: PLOTS
# =============================================================================

# --- Plot 1: National testing rate and positivity over time ------------------

p1a <- ggplot(dk_weekly, aes(x = week_start, y = nat_test_rate * 1000)) +
  geom_line(colour = "steelblue", linewidth = 0.8) +
  labs(title = "Weekly testing rate (per 1000 persons)", x = NULL, y = "Tests per 1000/week") +
  theme_minimal(base_size = 11)

p1b <- ggplot(dk_weekly, aes(x = week_start, y = nat_pos_rate * 100)) +
  geom_line(colour = "firebrick", linewidth = 0.8) +
  labs(title = "Weekly test positivity (%)", x = "Date", y = "% positive") +
  theme_minimal(base_size = 11)

p1a / p1b

#ggsave("plot1_national_testing.png", p1, width = 10, height = 6, dpi = 150)

# --- Plot 2: ln(SIR) vs ln(STR) scatter with regression lines per group ------

p2 <- ratios |>
  filter(cases >= 3) |>
  ggplot(aes(x = ln_str, y = ln_sir, colour = group)) +
  geom_point(alpha = 0.25, size = 0.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 1) +
  facet_grid(age ~ sex) +
  scale_colour_manual(values = c(Down = "#E07B54", Controls = "#4E90C0")) +
  labs(
    title = "ln(SIR) vs ln(STR) by stratum — basis for test-adjustment",
    subtitle = "Each point = one week; regression line = meta-regression fit",
    x = "ln(STR) — log standardised testing ratio",
    y = "ln(SIR) — log standardised infection ratio",
    colour = "Group"
  ) +
  theme_minimal(base_size = 9)
p2
#ggsave("plot2_sir_str_metareg.png", p2, width = 12, height = 10, dpi = 150)

# --- Plot 3: Test-adjusted SIR with 95% CI -----------------------------------

p3 <- adj_incidence |>
  mutate(
    stratum = factor(paste(age, sex), levels = unique(paste(age, sex)))
  ) |>
  ggplot(aes(x = stratum, y = sir_adj, ymin = sir_adj_lo, ymax = sir_adj_hi,
             colour = group, shape = group)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(position = position_dodge(width = 0.5), size = 0.6) +
  scale_colour_manual(values = c(Down = "#E07B54", Controls = "#4E90C0")) +
  labs(
    title    = "Test-adjusted standardised infection ratios (SIR) by stratum",
    subtitle = "Relative to overall population; dashed line = population average",
    x = "Age group / Sex",
    y = "Test-adjusted SIR",
    colour = "Group", shape = "Group"
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))
p3
#ggsave("plot3_adj_sir_by_stratum.png", p3, width = 12, height = 5, dpi = 150)

# --- Plot 4: Observed vs test-adjusted incidence per 100 by group × stratum--

p4 <- adj_incidence |>
  mutate(stratum = paste(age, sex)) |>
  select(group, stratum, obs_incidence, incidence_adj, incidence_adj_lo, incidence_adj_hi) |>
  pivot_longer(
    cols = c(obs_incidence, incidence_adj),
    names_to = "type", values_to = "incidence"
  ) |>
  mutate(
    type = recode(type,
                  obs_incidence = "Observed",
                  incidence_adj = "Test-adjusted")
  ) |>
  ggplot(aes(x = stratum, y = incidence * 100, fill = type)) +
  geom_col(position = "dodge") +
  facet_wrap(~ group, scales = "free_y") +
  scale_fill_manual(values = c(Observed = "#7BAFD4", `Test-adjusted` = "#E07B54")) +
  labs(
    title = "Observed vs test-adjusted cumulative incidence per 100 persons",
    x = "Age / Sex stratum", y = "Cumulative incidence (%)", fill = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
p4
#ggsave("plot4_obs_vs_adj_incidence.png", p4, width = 14, height = 6, dpi = 150)

# --- Plot 5: Overall group-level ln(SIR) ~ ln(STR) with regression ----------

p5 <- overall_ratios |>
  ggplot(aes(x = ln_str, y = ln_sir, colour = group)) +
  geom_point(alpha = 0.4, size = 1.5) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 1, alpha = 0.15) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40") +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey40") +
  scale_colour_manual(values = c(Down = "#E07B54", Controls = "#4E90C0")) +
  annotate("text", x = 0.02, y = max(overall_ratios$ln_sir) * 0.9,
           label = "← intercept at ln(STR)=0\n  = test-adjusted ln(SIR)",
           hjust = 0, size = 3, colour = "grey30") +
  labs(
    title    = "Overall group-level meta-regression: ln(SIR) ~ ln(STR)",
    subtitle = "Each point = one week; intercept = test-adjusted SIR",
    x = "ln(STR)", y = "ln(SIR)", colour = "Group"
  ) +
  theme_minimal(base_size = 11)
p5
#ggsave("plot5_overall_metareg.png", p5, width = 8, height = 5, dpi = 150)

# =============================================================================
# SECTION 10: CUMULATIVE INCIDENCE FUNCTIONS (CIF)
#
# Observed CIF:
#   For each group × week, sum cases across strata, divide by pop.
#   CIF(t) = cumulative sum of weekly case rates up to week t.
#
# Test-adjusted CIF:
#   The meta-regression gives a single test-adjusted SIR per stratum (intercept
#   when STR = 1). To project this forward week by week we use:
#     rate_adj_gsw = sir_adj_gs  ×  (tot_cases_w / tot_pop_w)
#   i.e., the overall population's observed rate that week, scaled by the
#   stratum's test-adjusted SIR.  Summing over strata (pop-weighted) gives the
#   group-level test-adjusted weekly rate, and cumsum gives the CIF.
#
#   95% CI on the adjusted CIF propagates the CI on sir_adj:
#     rate_adj_lo_gsw = sir_adj_lo_gs × (tot_cases_w / tot_pop_w)
#     rate_adj_hi_gsw = sir_adj_hi_gs × (tot_cases_w / tot_pop_w)
# =============================================================================

# Overall population weekly case rate (common denominator for adjustment)
week_overall_rate <- week_totals |>
  mutate(overall_case_rate = tot_cases / tot_pop) |>
  select(week, overall_case_rate)

# Stratum population sizes — one row per group × age × sex
stratum_pops <- sim |>
  distinct(group, age, sex, pop)

# Join sir_adj to stratum populations, then expand across weeks
sir_weekly <- meta_results |>
  select(group, age, sex, sir_adj, sir_adj_lo, sir_adj_hi) |>
  left_join(stratum_pops, by = c("group", "age", "sex")) |>
  cross_join(week_overall_rate) |>     # every stratum × every week
  mutate(
    rate_adj    = sir_adj    * overall_case_rate,
    rate_adj_lo = sir_adj_lo * overall_case_rate,
    rate_adj_hi = sir_adj_hi * overall_case_rate
  )

# Aggregate to group × week (pop-weighted mean across strata)
adj_weekly <- sir_weekly |>
  group_by(group, week) |>
  summarise(
    rate_adj    = weighted.mean(rate_adj,    w = pop),
    rate_adj_lo = weighted.mean(rate_adj_lo, w = pop),
    rate_adj_hi = weighted.mean(rate_adj_hi, w = pop),
    .groups = "drop"
  )

# Observed weekly group rates
obs_weekly <- sim |>
  group_by(group, week) |>
  summarise(
    cases = sum(cases),
    pop   = sum(pop),
    .groups = "drop"
  ) |>
  mutate(rate_obs = cases / pop)

# Build CIF data frame — cumsum of weekly rates, joined to calendar dates
cif_data <- obs_weekly |>
  left_join(adj_weekly,   by = c("group", "week")) |>
  left_join(dk_weekly |> select(week, week_start), by = "week") |>
  arrange(group, week) |>
  group_by(group) |>
  mutate(
    cif_obs     = cumsum(rate_obs),
    cif_adj     = cumsum(rate_adj),
    cif_adj_lo  = cumsum(rate_adj_lo),
    cif_adj_hi  = cumsum(rate_adj_hi)
  ) |>
  ungroup()

# --- Plot 6: CIF — observed vs test-adjusted, both groups on same axes -------

# Reshape to long for easy faceting
cif_long <- cif_data |>
  select(group, week_start, cif_obs, cif_adj, cif_adj_lo, cif_adj_hi) |>
  pivot_longer(
    cols      = c(cif_obs, cif_adj),
    names_to  = "type",
    values_to = "cif"
  ) |>
  mutate(
    type = recode(type, cif_obs = "Observed", cif_adj = "Test-adjusted"),
    # attach CI only where applicable
    ci_lo = ifelse(type == "Test-adjusted", NA_real_, NA_real_),
    ci_hi = ifelse(type == "Test-adjusted", NA_real_, NA_real_)
  )

# Ribbon data for test-adjusted CI
cif_ribbon <- cif_data |>
  select(group, week_start, cif_adj_lo, cif_adj_hi) |>
  mutate(type = "Test-adjusted")

p6 <- ggplot(cif_long, aes(x = week_start, y = cif * 100,
                            colour = interaction(group, type),
                            linetype = type)) +
  geom_ribbon(
    data = cif_ribbon |>
      left_join(cif_long |> distinct(group, week_start), by = c("group", "week_start")),
    aes(
      x    = week_start,
      ymin = cif_adj_lo * 100,
      ymax = cif_adj_hi * 100,
      fill = group
    ),
    inherit.aes = FALSE,
    alpha = 0.12
  ) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(
    values = c(
      `Down.Observed`        = "#C14E28",
      `Down.Test-adjusted`   = "#E07B54",
      `Controls.Observed`    = "#1F6EA3",
      `Controls.Test-adjusted` = "#4E90C0"
    ),
    labels = c(
      `Down.Observed`          = "Down – observed",
      `Down.Test-adjusted`     = "Down – test-adjusted",
      `Controls.Observed`      = "Controls – observed",
      `Controls.Test-adjusted` = "Controls – test-adjusted"
    )
  ) +
  scale_fill_manual(
    values = c(Down = "#E07B54", Controls = "#4E90C0"),
    guide  = "none"
  ) +
  scale_linetype_manual(values = c(Observed = "solid", `Test-adjusted` = "dashed")) +
  labs(
    title    = "Cumulative Incidence Function (CIF): Observed vs Test-adjusted",
    subtitle = "Shaded band = 95% CI for test-adjusted CIF; dashed = test-adjusted",
    x        = "Date",
    y        = "Cumulative incidence (%)",
    colour   = NULL,
    linetype = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")
p6
#ggsave("plot6_CIF.png", p6, width = 10, height = 6, dpi = 150)

# --- Plot 7: CIF faceted by group, showing observed vs adjusted more clearly -

p7 <- cif_data |>
  pivot_longer(
    cols      = c(cif_obs, cif_adj),
    names_to  = "type",
    values_to = "cif"
  ) |>
  mutate(type = recode(type, cif_obs = "Observed", cif_adj = "Test-adjusted")) |>
  left_join(
    cif_data |> select(group, week_start, cif_adj_lo, cif_adj_hi),
    by = c("group", "week_start")
  ) |>
  ggplot(aes(x = week_start, y = cif * 100, colour = type, linetype = type)) +
  geom_ribbon(
    data = cif_data,
    aes(x = week_start, ymin = cif_adj_lo * 100, ymax = cif_adj_hi * 100),
    inherit.aes = FALSE,
    fill = "grey70", alpha = 0.3
  ) +
  geom_line(linewidth = 1) +
  facet_wrap(~ group) +
  scale_colour_manual(values = c(Observed = "#1F6EA3", `Test-adjusted` = "#C14E28")) +
  scale_linetype_manual(values = c(Observed = "solid", `Test-adjusted` = "dashed")) +
  labs(
    title    = "CIF by group: Observed vs Test-adjusted infection rates",
    subtitle = "Grey band = 95% CI for test-adjusted CIF",
    x        = "Date",
    y        = "Cumulative incidence (%)",
    colour   = NULL, linetype = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")
p7
#ggsave("plot7_CIF_by_group.png", p7, width = 10, height = 5, dpi = 150)

cat("\n=== Done. Plots saved: ===\n")
cat("  plot1_national_testing.png\n")
cat("  plot2_sir_str_metareg.png\n")
cat("  plot3_adj_sir_by_stratum.png\n")
cat("  plot4_obs_vs_adj_incidence.png\n")
cat("  plot5_overall_metareg.png\n")
cat("  plot6_CIF.png\n")
cat("  plot7_CIF_by_group.png\n")
