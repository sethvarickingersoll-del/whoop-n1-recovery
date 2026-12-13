library(readr)
library(dplyr)
library(tidyr)
library(lubridate)
library(janitor)
library(ggplot2)

# 1. Load data
folder   <- "~/Downloads/my_whoop_data_2026_12_13"
cycles   <- read_csv(file.path(folder, "physiological_cycles.csv"), show_col_types = FALSE) |> clean_names()
workouts <- read_csv(file.path(folder, "workouts.csv"), show_col_types = FALSE) |> clean_names()
journal  <- read_csv(file.path(folder, "journal_entries.csv"), show_col_types = FALSE) |> clean_names()

# 2. Aggregate workouts per cycle start date
workouts_daily <- workouts |>
  mutate(cycle_date = as_date(cycle_start_time)) |>
  group_by(cycle_date) |>
  summarise(
    n_workouts = n(),
    workout_strain_sum = sum(activity_strain, na.rm = TRUE),
    workout_min_sum = sum(duration_min, na.rm = TRUE),
    .groups = "drop"
  )

# 3. Pivot journal habits wide (one row per cycle_date)
journal_wide <- journal |>
  mutate(
    cycle_date = as_date(cycle_start_time),
    habit_col = make_clean_names(question_text),
    yes_flag = case_when(
      is.logical(answered_yes) ~ as.integer(answered_yes),
      tolower(as.character(answered_yes)) %in% c("true", "yes", "1") ~ 1L,
      tolower(as.character(answered_yes)) %in% c("false", "no", "0") ~ 0L,
      TRUE ~ NA_integer_
    )
  ) |>
  filter(!is.na(habit_col), !is.na(yes_flag)) |>
  group_by(cycle_date, habit_col) |>
  summarise(yes_flag = max(yes_flag, na.rm = TRUE), .groups = "drop") |>
  pivot_wider(names_from = habit_col, values_from = yes_flag)

# 4. Join into daily panel & add prior-day (lag 1) predictors
df <- cycles |>
  mutate(cycle_date = as_date(cycle_start_time)) |>
  arrange(cycle_date) |>
  left_join(workouts_daily, by = "cycle_date") |>
  left_join(journal_wide, by = "cycle_date") |>
  mutate(
    across(c(n_workouts, workout_strain_sum, workout_min_sum), ~replace_na(.x, 0)),
    hrv = heart_rate_variability_ms,
    rhr = resting_heart_rate_bpm,
    rec = recovery_score_percent,
    strain = day_strain,
    lag1_strain = lag(strain, 1),
    lag1_hrv = lag(hrv, 1),
    hrv_7d_roll = zoo::rollmean(hrv, k = 7, fill = NA, align = "right")
  )

# 5. Quick regression: next-day log(HRV) on prior-day strain & prior-day HRV
model_hrv <- lm(log(hrv) ~ lag1_strain + lag1_hrv, data = df)
cat("\n--- Regression: log(HRV) on Prior-Day Strain & Prior HRV ---\n")
print(summary(model_hrv))

# 6. Compare mean HRV & Recovery on prior-day habit Yes vs No (adjust names if needed)
habit_cols <- intersect(
  names(df),
  c("used_a_sauna", "spend_time_outdoors", "ate_food_close_to_bedtime",
    "consumed_caffeine", "meditated", "read_non_screened_device_while_in_bed")
)

habit_summary <- purrr::map_dfr(habit_cols, function(h) {
  lag_h <- lag(df[[h]], 1)
  tmp <- df |>
    mutate(prev_day_yes = lag_h) |>
    filter(!is.na(prev_day_yes), !is.na(hrv)) |>
    group_by(prev_day_yes) |>
    summarise(
      n = n(),
      mean_hrv = mean(hrv, na.rm = TRUE),
      mean_rec = mean(rec, na.rm = TRUE),
      .groups = "drop"
    ) |>
    mutate(habit = h)
  tmp
})

cat("\n--- Prior-Day Habit (Yes=1 vs No=0) -> Next-Day HRV & Recovery ---\n")
print(habit_summary)

# 7. Save two clean plots to figures/
dir.create("figures", showWarnings = FALSE)

p1 <- ggplot(df |> filter(!is.na(hrv)), aes(x = cycle_date, y = hrv)) +
  geom_line(alpha = 0.45, linewidth = 0.7) +
  geom_line(aes(y = hrv_7d_roll), linewidth = 1.1) +
  labs(
    title = "Daily HRV Trajectory with 7-Day Rolling Mean",
    subtitle = "N-of-1 longitudinal wearable record",
    x = NULL, y = "HRV (ms)"
  ) +
  theme_minimal(base_size = 12)

ggsave("figures/hrv_trajectory.png", p1, width = 8, height = 4.5, dpi = 300)

plot_df <- habit_summary |>
  mutate(status = ifelse(prev_day_yes == 1, "Prior Day: Yes", "Prior Day: No"))

p2 <- ggplot(plot_df, aes(x = reorder(habit, mean_hrv), y = mean_hrv, fill = status)) +
  geom_col(position = "dodge") +
  coord_flip() +
  labs(
    title = "Next-Day HRV by Prior-Day Journal Habit",
    x = NULL, y = "Mean HRV (ms)", fill = NULL
  ) +
  theme_minimal(base_size = 12)

ggsave("figures/habit_recovery_effect.png", p2, width = 8, height = 4.5, dpi = 300)
cat("\nSaved plots to figures/hrv_trajectory.png and figures/habit_recovery_effect.png\n")
library(ggplot2)
library(dplyr)

label_map <- c(
  used_a_sauna = "Used a Sauna",
  meditated = "Meditated",
  consumed_caffeine = "Consumed Caffeine",
  ate_food_close_to_bedtime = "Ate Close to Bedtime",
  spend_time_outdoors = "Spent Time Outdoors",
  read_non_screened_device_while_in_bed = "Read Non-Screen in Bed"
)

# Keep only habit rows with at least 10 observations so small-n bars don't distort the chart
plot_df <- habit_summary |>
  filter(n >= 10) |>
  mutate(
    habit_clean = recode(habit, !!!label_map),
    status = ifelse(prev_day_yes == 1, "Prior Day: Yes", "Prior Day: No")
  )

p2_clean <- ggplot(plot_df, aes(x = reorder(habit_clean, mean_hrv), y = mean_hrv, fill = status)) +
  geom_col(position = "dodge", width = 0.7) +
  coord_flip() +
  labs(
    title = "Next-Day Mean HRV by Prior-Day Habit (n >= 10)",
    subtitle = "Unadjusted observational comparison; confounding possible",
    x = NULL, y = "Mean HRV (ms)", fill = NULL
  ) +
  theme_minimal(base_size = 12)

ggsave("figures/habit_recovery_effect.png", p2_clean, width = 8, height = 4.5, dpi = 300)

p3 <- ggplot(df |> filter(!is.na(lag1_strain), !is.na(hrv)), aes(x = lag1_strain, y = hrv)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    title = "Prior-Day Strain vs. Next-Day HRV",
    subtitle = "Linear trend across N-of-1 longitudinal cycles",
    x = "Prior-Day Strain", y = "Next-Day HRV (ms)"
  ) +
  theme_minimal(base_size = 12)

ggsave("figures/strain_vs_next_hrv.png", p3, width = 8, height = 4.5, dpi = 300)
p3 <- ggplot(df |> filter(!is.na(lag1_strain), !is.na(hrv)), aes(x = lag1_strain, y = hrv)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    title = "Prior-Day Strain vs. Next-Day HRV",
    subtitle = "Linear trend across N-of-1 longitudinal cycles",
    x = "Prior-Day Strain", y = "Next-Day HRV (ms)"
  ) +
  theme_minimal(base_size = 12)

ggsave("figures/strain_vs_next_hrv.png", p3, width = 8, height = 4.5, dpi = 300)

