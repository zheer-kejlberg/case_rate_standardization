required_pkgs <- c("readr", "dplyr", "tidyr", "ggplot2", "lubridate", "patchwork")
missing_pkgs  <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]
#if (length(missing_pkgs) > 0) install.packages(missing_pkgs)

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(lubridate)
library(patchwork)

set.seed(2024)


standardize_rates <- function(pop) {
  weekly <- pop |>
    mutate(week_start = floor_date(Date, "week", week_start = 1)) |>
    group_by(Down) |>
    mutate(n_tot = n()) |>
    group_by(week_start, age, sex, .add = T) |>
    summarise(
      tests = sum(num_tests, na.rm = TRUE),
      cases = sum(Event, na.rm = TRUE),
      pop_tot = first(n_tot),
      pop = n(),
      .groups = "drop"
    ) |>
    group_by(age, sex) |>
    mutate(
      week = row_number(),
      group = paste0("Age: ", age, "; Sex: ", sex, " --- Down: ", Down)
    ) |>
    ungroup() |>
    mutate(
      Down = factor(Down, levels = 0:1, labels = c("Comparators", "Down syndrome")),
    )
  
  
  weekly |> ggplot(aes(x = week, y = tests, color = (Down))) + geom_line(alpha = 0.3)
  
  # =============================================================================
  # COMPUTE SIR + STR AND THEIR STANDARD ERRORS
  # =============================================================================
  
  # Total per week across all strata and groups
  week_totals <- weekly |>
    group_by(week) |>
    summarise(
      tot_pop   = sum(pop),
      tot_tests = sum(tests),
      tot_cases = sum(cases),
      .groups = "drop"
    )
  
  ratios <- weekly |>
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
  # META-REGRESSION  ln(SIR) ~ ln(STR)  PER STRATUM × GROUP
  # =============================================================================
  
  meta_results <- ratios |>
    group_by(Down, age, sex) |>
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
  
  # =============================================================================
  # TEST-ADJUSTED INCIDENCE
  # =============================================================================
  
  cum_obs <- weekly |>
    group_by(Down, age, sex) |>
    summarise(
      total_cases    = sum(cases),
      pop            = first(pop),
      total_tests    = sum(tests),
      obs_incidence  = total_cases / pop,   # cumulative incidence (proportion)
      test_rate_cum  = total_tests  / pop,
      .groups = "drop"
    )
  
  most_tested <- cum_obs |> slice_max(test_rate_cum, n = 1)
  sir_tmax <- meta_results |>
    filter(Down == most_tested$Down,
           age   == most_tested$age,
           sex   == most_tested$sex) |>
    pull(sir_adj)
  
  # True overall incidence = anchor group's observed incidence / its adj SIR
  I_overall_true <- most_tested$obs_incidence / sir_tmax
  overall_obs_inc <- sum(cum_obs$total_cases) / sum(cum_obs$pop)
  
  adj_incidence <- meta_results |>
    mutate(
      incidence_adj = sir_adj * I_overall_true,
      incidence_adj_lo = sir_adj_lo * I_overall_true,
      incidence_adj_hi = sir_adj_hi * I_overall_true
    ) |>
    left_join(
      cum_obs |> select(Down, age, sex, obs_incidence, total_cases, pop),
      by = c("Down", "age", "sex")
    ) |>
    mutate(
      stratum = factor(paste(age, sex), levels = unique(paste(age, sex)))
    )
  
  # =============================================================================
  # GROUP-LEVEL SUMMARY AND INCIDENCE RATIO
  # =============================================================================
  
  group_summary <- adj_incidence |>
    group_by(Down) |>
    summarise(
      # Population-weighted averages
      obs_incidence_pct = weighted.mean(obs_incidence, w = pop) * 100,
      adj_incidence_pct = weighted.mean(incidence_adj, w = pop) * 100,
      .groups = "drop"
    )
  
  obs_ratio <- with(
    group_summary,
    obs_incidence_pct[Down == 0] / obs_incidence_pct[Down == 1]
  )
  adj_ratio <- with(
    group_summary,
    adj_incidence_pct[Down == 0] / adj_incidence_pct[Down == 1]
  )
  
  # =============================================================================
  # OVERALL SIR/STR META-REGRESSION (GROUP LEVEL, ACROSS WEEKS)
  # =============================================================================
  
  overall_weekly <- weekly |>
    group_by(Down, week, week_start) |>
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
  
  return(list(weekly, ratios, adj_incidence, overall_ratios))
}

results <- pop_sample |> standardize_rates()

# =============================================================================
# PLOTS
# =============================================================================

# --- Plot 1: National testing rate and positivity over time ------------------

p1a <- results[[1]] |> mutate(test_pct = tests / pop_tot * 1000) |> ggplot(aes(x = week_start, y = test_pct)) +
  geom_smooth(method = lm, formula = y ~ splines::bs(x,100), colour = "steelblue", linewidth = 0.8) +
  labs(title = "Weekly testing rate (per 1000 persons)", x = NULL, y = "Tests/1000 persons") +
  theme_minimal(base_size = 11)

p1b <- results[[1]]   |> mutate(case_pct = cases / tests * 100) |> ggplot(aes(x = week_start, y = case_pct)) +
  geom_smooth(method = lm, formula = y ~ splines::bs(x,100), colour = "firebrick", linewidth = 0.8) +
  labs(title = "Weekly test positivity (%)", x = "Date", y = "% positive") +
  theme_minimal(base_size = 11)

p1c <- results[[1]]   |> mutate(case_pct = cases / pop_tot * 100) |> ggplot(aes(x = week_start, y = case_pct)) +
  geom_smooth(method = lm, formula = y ~ splines::bs(x,100), colour = "firebrick", linewidth = 0.8) +
  labs(title = "Weekly incidence (%)", x = "Date", y = "% of population") +
  theme_minimal(base_size = 11)

p1a / p1b / p1c

# --- Plot 2: ln(SIR) vs ln(STR) scatter with regression lines per group ------

p2 <- results[[2]]  |>
  filter(cases >= 3) |>
  ggplot(aes(x = ln_str, y = ln_sir, colour = Down)) +
  geom_point(alpha = 0.25, size = 0.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 1) +
  facet_grid(age ~ sex) +
  scale_colour_manual(values = c(Comparators = "#E07B54", `Down syndrome` = "#4E90C0")) +
  labs(
    title = "ln(SIR) vs ln(STR) by stratum — basis for test-adjustment",
    subtitle = "Each point = one week; regression line = meta-regression fit",
    x = "ln(STR) — log standardised testing ratio",
    y = "ln(SIR) — log standardised infection ratio",
    colour = "Group"
  ) +
  theme_minimal(base_size = 9)
p2


# --- Plot 3: Test-adjusted SIR with 95% CI -----------------------------------

p3a <- results[[3]]  |>
  ggplot(aes(x = stratum, y = sir_adj, ymin = sir_adj_lo, ymax = sir_adj_hi,
             colour = Down, shape = Down)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(position = position_dodge(width = 0.5), size = 0.6) +
  scale_colour_manual(values = c(Comparators = "#E07B54", `Down syndrome` = "#4E90C0")) +
  labs(
    title    = "Test-adjusted standardised infection ratios (SIR) by stratum",
    subtitle = "Relative to overall population; dashed line = population average",
    x = "Age group / Sex",
    y = "Test-adjusted SIR",
    colour = "Group", shape = "Group"
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))
p3a

# --- Plot 4: Overall group-level ln(SIR) ~ ln(STR) with regression ----------

p4 <- results[[4]]  |>
  ggplot(aes(x = ln_str, y = ln_sir, colour = Down)) +
  geom_point(alpha = 0.4, size = 1.5) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 1, alpha = 0.15) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40") +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey40") +
  scale_colour_manual(values = c(Comparators = "#E07B54", `Down syndrome` = "#4E90C0")) +
  annotate("text", x = 0.02, y = max(overall_ratios$ln_sir) * 0.9,
           label = "← intercept at ln(STR)=0\n  = test-adjusted ln(SIR)",
           hjust = 0, size = 3, colour = "grey30") +
  labs(
    title    = "Overall group-level meta-regression: ln(SIR) ~ ln(STR)",
    subtitle = "Each point = one week; intercept = test-adjusted SIR",
    x = "ln(STR)", y = "ln(SIR)", colour = "Group"
  ) +
  theme_minimal(base_size = 11)
p4
