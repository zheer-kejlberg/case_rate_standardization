library(patchwork)

date_null <- as.Date("2020-01-01")
date_start <- as.Date("2020-04-01")
date_end <- as.Date("2023-01-01")

main_KM <- function(pop) {
  km_estimate <- survfit2(
    Surv(
      as.numeric(Date-as.numeric(date_null)), Event
    ) ~ Down, 
    data=pop
  )
}

create_CIF <- function(km_tidy, conf.int = T, ylim = c(0,1), title = "Simulated Cumulative Incidence Curve", x.axis = T) {
  cif <- km_tidy |> 
    mutate(time = as.Date(time + date_null)) |> 
    ggplot(aes(x = time, y = estimate, color = strata )) + 
    geom_line() + 
    scale_x_date(
      limits = c(date_start, date_end), 
      breaks = break_times,
      expand = expansion(add = c(40,40))
    ) + 
    scale_y_continuous(
      breaks = seq(0,1,0.1), 
      minor_breaks = seq(0,1,0.05), 
      expand = expansion(add = c(0,0)),
      limits = ylim,
      labels = scales::percent
    ) +
    labs(title=title, x="Date", y="Cumulative incidence") +
    scale_color_manual(
      name="Group", 
      values=rev(wesanderson::wes_palette("Darjeeling2", 2)), 
      labels=c("Comparators", "Down syndrome")
    ) +
    scale_fill_manual(
      name="Group", 
      values=rev(wesanderson::wes_palette("Darjeeling2", 2)), 
      labels=c("Comparators", "Down syndrome")
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5)
    )
  if (conf.int) {
    cif <- cif + geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = strata), alpha = 0.4, color=NA)
  } else {
    cif <- cif + geom_ribbon(aes(ymin = NA, ymax = NA, fill = strata), alpha = 0.4, color=NA)
  }
  
  if (x.axis) {
    cif <- cif + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  } else {
    cif <- cif + theme(axis.text.x = element_blank(), 
                       axis.title.x = element_blank())
  }
  
  return(cif)
}


create_risktable <- function(km_fit) {
  km_fit |> tidy_survfit(
    type = "risk", 
    times = (break_times - date_null) |> as.numeric()
  ) |> mutate(
    time = as.Date(time + date_null)
  ) |> ggplot() + 
    scale_x_date(
      limits = c(date_start, date_end), 
      #breaks = break_times,
      breaks = break_times,
      expand = expansion(add = c(40,40))
    ) +
    scale_y_discrete(
      labels = c("Comparators", "Down syndrome"),
      expand = expansion(add = c(0.5, 0.5))
    ) +
    geom_text(
      aes(
        x = time, 
        y = strata, 
        label = n.risk
      ), 
      size = 2.5
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5),
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),#element_text(angle = 45, hjust = 1)
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank(),
      panel.grid.major.x = element_blank()
    ) + 
    labs(x = "Date", y = "Number at risk")
}

adjust_fit <- function(pop, km_fit) {
  monthly_pos <- pop |>
    mutate(month_start = lubridate::floor_date(Date, "month")) |>
    group_by(Down) |>
    mutate(n_tot = n()) |>
    ungroup() |>
    summarise(num_tests = sum(num_tests), 
              Event = sum(Event),
              month_start = month_start[1],
              n = n(),
              n_tot = n_tot[1],
              .by = c(month_start, Down)) |>
    group_by(Down) |>
    mutate(
      at_risk = purrr::map_int(month_start, ~ sum((month_start >= .x)*n)),
      pos_rate = Event / num_tests,
      case_rate = Event / at_risk,
      test_rate = num_tests / at_risk
    ) |> 
    group_by(month_start) |>
    arrange(month_start, desc(Down)) |>
    mutate(
      sir = case_when(Down == 0 ~ 1, 
                      case_rate[1] == 0 ~ 0,
                      case_rate[2] == 0 ~ NA,
                      T ~ case_rate[1] / case_rate[2]),
      str = case_when(Down == 0 ~ 1, 
                      test_rate[1] == 0 ~ 0,
                      test_rate[2] == 0 ~ NA,
                      T ~ test_rate[1] / test_rate[2]),
      ln_sir = log(sir),
      ln_str = log(str)
    ) |>
    group_by(Down) |>
    group_modify(function(d, keys) {
      d <- d |> filter(sir != 0, str != 0, !is.na(ln_sir), !is.na(ln_str))
      fit <- lm(ln_sir ~ ln_str, data = d)
      s <- summary(fit)
      d |> mutate(intercept = coef(fit)[[1]], sir_adj = exp(intercept)) 
    }
    ) |>
    group_by(month_start) |>
    arrange(month_start, desc(Down)) |>
    mutate(
      case_rate_adj = case_rate[2] * sir_adj,
      cases_adj = (case_rate_adj * at_risk) |> round() |> as.integer()
    ) |>
    ungroup() |>
    mutate(
      adjustment_factor = case_when(Down == 0 ~ 1,
                                    Event == 0 ~ 1, 
                                    T ~ cases_adj / Event), 
      adj_fct2 = sir_adj / sir, 
      cases_adj2 = Event * adj_fct2
    ) |>
    filter(month_start > date_start & month_start < date_end)
  
  km_adjusted <- km_fit |> 
    tidy_survfit(
      type = "risk", 
      times = seq(0, as.numeric(date_end - date_null), 10)
    ) |>
    mutate(month_start = as.Date(time + date_null) |> lubridate::floor_date("month")) |>
    filter(
      month_start > date_start & month_start < date_end
    ) |>
    left_join(
      monthly_pos |> 
        select(month_start, Down, adjustment_factor, adj_fct2) |> 
        mutate(Down = factor(Down))
      , by = c("month_start", "strata" = "Down")
    ) |>
    group_by(strata) |>
    mutate(
      adj_fct2 = case_when(is.na(adj_fct2) ~ 1, T ~ adj_fct2),
      adjustment_factor = case_when(is.na(adjustment_factor) ~ 1, T ~ adjustment_factor),
      diff = estimate - lag(estimate, default = 0),
      diff_adj = diff * adj_fct2,
      estimate = pmin(1, cumsum(diff_adj))
    ) |>
    ungroup()
  
  return(km_adjusted)
}




#### Run it all for the main analysis 
km_estimate <- pop_sample |> main_KM()

break_times <- expand.grid(c("01","04","07","10"), c("2020","2021","2022", "2023", "2024"))
break_times <- paste0(break_times$Var2, "-", break_times$Var1, "-01") |> as.Date()

break_times_minor <- break_times + 45

survplot_naive <- km_estimate |> 
  tidy_survfit(
    type = "risk",
    times = seq(0, as.numeric(date_end - date_null), 10)
  ) |> 
  create_CIF()
survplot_naive

risktable <- km_estimate |> create_risktable()
risktable

km_adjusted <- pop_sample |> adjust_fit(km_estimate)

cif_adjusted <- km_adjusted |> create_CIF(conf.int=F)
cif_adjusted

design <- "
A#C
B#D"

wrap_plots(
  survplot_naive, risktable, cif_adjusted, risktable, 
  design = design, widths = c(10,1,10), heights = c(10,1),
  guides = "collect", axes = "collect"
) & theme(legend.position = "top")


### Start bootstrapping shenanigans (no {boot} package here, just OG Efron boot)
single_resample <- function(i, pop, adjust_function) {
  resampled_pop <- slice_sample(pop, n = length(unique(pop$id)), replace=T)
  
  km_fit <- resampled_pop |> main_KM()
  km_adjusted <- adjust_function(pop, km_fit) |>
    filter(strata == 1)
  
  message(paste0("Bootstrap iteration ", i, " completed."))
  return(km_adjusted |> select(c(time, estimate)))
}

bootstrap <- function(pop, adjust_function = adjust_fit, iter = 999) {
  outputs <- lapply(1:iter, single_resample, pop, adjust_function)
  return((outputs))
}

conf.int_adj <- pop_sample |> bootstrap(iter = 999) |>
  Reduce(
    function(...) merge(..., all = T, by = "time"), 
    x = _
  ) |>
  as.matrix() |>
  subset(select = -time) |>
  apply(1, \(x) {quantile(x, probs=c(0.025,0.975), names = F)}) |>
  t()


# Add confidence bands to data + plot
km_adjusted <- rbind(
  km_adjusted |> filter(strata == 0),
  km_adjusted |> filter(strata == 1) |> mutate(
    conf.low = conf.int_adj[,1],
    conf.high = conf.int_adj[,2]
  )
)

cif_adjusted <- km_adjusted |> create_CIF(title = "Testing-adjusted CIF", x.axis = T)
cif_adjusted

design <- "
A#C
B##"

wrap_plots(
  survplot_naive, risktable, free(cif_adjusted, type = "space", side = "b"), 
  design = design, widths = c(10,1,10), heights = c(10,1),
  guides = "collect", axes = "collect"
) & theme(legend.position = "top")



############# adjust down
adjust_fit_down <- function(pop, km_fit) {
  monthly_pos <- pop |>
    mutate(month_start = lubridate::floor_date(Date, "month")) |>
    group_by(Down) |>
    mutate(n_tot = n()) |>
    ungroup() |>
    summarise(num_tests = sum(num_tests), 
              Event = sum(Event),
              month_start = month_start[1],
              n = n(),
              n_tot = n_tot[1],
              .by = c(month_start, Down)) |>
    group_by(Down) |>
    mutate(
      at_risk = purrr::map_int(month_start, ~ sum((month_start >= .x)*n)),
      pos_rate = Event / num_tests,
      case_rate = Event / at_risk,
      test_rate = num_tests / at_risk
    ) |> 
    group_by(month_start) |>
    arrange(month_start, Down) |>
    mutate(
      sir = case_when(Down == 1 ~ 1, 
                      case_rate[1] == 0 ~ 0,
                      case_rate[2] == 0 ~ NA,
                      T ~ case_rate[1] / case_rate[2]),
      str = case_when(Down == 1 ~ 1, 
                      test_rate[1] == 0 ~ 0,
                      test_rate[2] == 0 ~ NA,
                      T ~ test_rate[1] / test_rate[2]),
      ln_sir = log(sir),
      ln_str = log(str)
    ) |>
    group_by(Down) |>
    group_modify(function(d, keys) {
      d <- d |> filter(sir != 0, str != 0, !is.na(ln_sir), !is.na(ln_str))
      fit <- lm(ln_sir ~ ln_str, data = d)
      s <- summary(fit)
      d |> mutate(intercept = coef(fit)[[1]], sir_adj = exp(intercept)) 
    }
    ) |>
    group_by(month_start) |>
    arrange(month_start, Down) |>
    mutate(
      case_rate_adj = case_rate[2] * sir_adj,
      cases_adj = (case_rate_adj * at_risk) |> round() |> as.integer()
    ) |>
    ungroup() |>
    mutate(
      adjustment_factor = case_when(Down == 1 ~ 1,
                                    Event == 0 ~ 1, 
                                    T ~ cases_adj / Event), 
      adj_fct2 = sir_adj / sir, 
      cases_adj2 = Event * adj_fct2
    ) |>
    filter(month_start > date_start & month_start < date_end)
  
  km_adjusted <- km_fit |> 
    tidy_survfit(
      type = "risk", 
      times = seq(0, as.numeric(date_end - date_null), 10)
    ) |>
    mutate(month_start = as.Date(time + date_null) |> lubridate::floor_date("month")) |>
    filter(
      month_start > date_start & month_start < date_end
    ) |>
    left_join(
      monthly_pos |> 
        select(month_start, Down, adjustment_factor, adj_fct2) |> 
        mutate(Down = factor(Down))
      , by = c("month_start", "strata" = "Down")
    ) |>
    group_by(strata) |>
    mutate(
      adj_fct2 = case_when(is.na(adj_fct2) ~ 1, T ~ adj_fct2),
      adjustment_factor = case_when(is.na(adjustment_factor) ~ 1, T ~ adjustment_factor),
      diff = estimate - lag(estimate, default = 0),
      diff_adj = diff * adj_fct2,
      estimate = pmin(1, cumsum(diff_adj))
    ) |>
    ungroup()
  
  return(km_adjusted)
}


km_adjusted_down <- pop_sample |> adjust_fit_down(km_estimate)

conf.int_adj_down <- pop_sample |> bootstrap(adjust_function = adjust_fit_down, iter = 999) |>
  Reduce(
    function(...) merge(..., all = T, by = "time"), 
    x = _
  ) |>
  as.matrix() |>
  subset(select = -time) |>
  apply(1, \(x) {quantile(x, probs=c(0.025,0.975), names = F)}) |>
  t()


# Add confidence bands to data + plot
km_adjusted_down <- rbind(
  km_adjusted_down |> filter(strata == 1),
  km_adjusted_down |> filter(strata == 0) |> mutate(
    conf.low = conf.int_adj_down[,1],
    conf.high = conf.int_adj_down[,2]
  )
)

cif_adjusted_down <- km_adjusted_down |> create_CIF(title = "Testing-adjusted CIF (downward)", x.axis = T)
cif_adjusted_down

design <- "
ACD
B##"

wrap_plots(
  A = survplot_naive, 
  B = risktable, 
  C = cif_adjusted,
  D = cif_adjusted_down,
  #C = free(cif_adjusted, type = "space", side = "b"), 
  #D = free(cif_adjusted_down, type = "space", side = "b"), 
  design = design, heights = c(10,2),
  guides = "collect", axes = "collect"
) & theme(legend.position = "top")

