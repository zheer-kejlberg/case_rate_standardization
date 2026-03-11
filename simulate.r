library(readr)
library(dplyr)
library(ggsurvfit)
library(wesanderson)

set.seed(12345)

n_Down <- 2454
n_Control <- 245400
num_tests_Down <- 25879
num_tests_Control <- 3187704

pop_raw <- read_delim(
  "Test_pos_over_time.csv",
  delim          = ";",
  col_types      = cols(.default = "c"),   # read all as character first
  show_col_types = FALSE
) |>
  mutate(Date = as.Date(Date)) |>
  filter(!is.na(Date)) |>
  mutate(across(-Date, ~ readr::parse_number(.x, locale = locale(decimal_mark = ",", grouping_mark = "."))))

pop_person <- pop_raw |>
  group_by(Date) |>
  group_modify(~ {
    val = ifelse(.x$NewPositive > 0, 1L, NA_integer_)
    data.frame(
      Event = rep(val, max(1,.x$NewPositive))
    )
  }) |>
  ungroup()

set.seed(1234)
simulate_group <- function(pop, Down, popSize, cumProb, num_tests, censProb = 0.25) {
  pop |>
    select(c(Date)) |>
    slice_sample(
      n = round(popSize * cumProb), 
      replace = TRUE
    ) |>
    mutate(Event = 1) |>
    add_row(
      Event = rep(0, round(popSize * (1-cumProb))) # add non-infected or censured individuals up to population size
    ) |>
    mutate(
      Down = Down,
      Event = case_when(
        Event == 1 ~ rbinom(n(), 1, 1-censProb), # censor (Event 1 => 0) with probability censProb
        .default = Event),
      Date = case_when(
        is.na(Date) ~ max(Date, na.rm=T) + 40 + Down*10, # move non-infected/non-censured to end-of-study period
        Event == 0 ~ runif(n(), min(Date, na.rm=T), Date + Down*10) |> as.Date(), # move censoring condition to some random time before (now latent) infection event
        .default = Date + Down*10
      ),
      num_tests = pmax(Event, rpois(n(), num_tests / n())),
      age = sample(c("18-36", "37-55", "56-74", "75+"), n(), replace = T, prob = c(0.15,0.3,0.35,0.2)),
      sex = sample(c("Male", "Female"), n(), replace = T)
    )
}


pop_Down <- pop_person |> simulate_group(Down = 1, popSize = 2454, cumProb = 0.635, num_tests = num_tests_Down)
pop_Control <- pop_person |> simulate_group(Down = 0, popSize = 245400, cumProb = 0.67, num_tests = num_tests_Control)
pop_sample <- rbind(pop_Down, pop_Control) |>
  mutate(id = rep(1:nrow(pop_Down), 101))


ggplot2::ggplot(pop_sample, aes(x=Date, fill=factor(Down))) +
  geom_histogram(position="dodge", bins=30) +
  scale_fill_manual(values = wesanderson::wes_palette("Zissou1")[c(2,4)], name = "Group", labels = c("Control", "Down")) +
  labs(title = "Simulated Event Dates by Group", x = "Date", y = "Count") +
  theme_minimal() +
  theme(
    legend.position = "top",
    plot.title = element_text(hjust = 0.5)
  )
