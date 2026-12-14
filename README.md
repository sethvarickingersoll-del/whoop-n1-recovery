# ==============================================================================
# N-of-1 Circadian & Recovery Analysis (WHOOP wearable data)
#
# Question 1: Does prior-day strain predict next-day HRV, after accounting
#             for prior-day HRV?
# Question 2: Are prior-day journal habits associated with next-day HRV?
#             (exploratory; unadjusted)
#
# Design notes
#   * Predictors are lagged by CALENDAR DAY (not by row), so missing days in
#     the export never get silently treated as "yesterday".
#   * Standard errors use Newey-West (HAC) because daily wearable data is
#     serially correlated.
#   * Results are descriptive/associational, not causal.
# ==============================================================================

library(readr)
library(dplyr)
library(tidyr)
library(lubridate)
library(janitor)
library(purrr)
library(ggplot2)
library(zoo)       # rolling mean
library(sandwich)  # Newey-West covariance
library(lmtest)    # coeftest / coefci

# ---- 0. Configuration --------------------------------------------------------

# Set once per machine, e.g. Sys.setenv(WHOOP_DATA_DIR = "~/Downloads/my_whoop_data")
# or just edit the fallback path. Raw exports are git-ignored.
data_dir <- Sys.getenv("WHOOP_DATA_DIR", unset = "~/Downloads/my_whoop_data_2026_12_13")

# How many days to shift journal habits before comparing with HRV.
# 1 = a habit logged on cycle date D is compared with HRV on cycle D+1.
# VERIFY this against how WHOOP timestamps journal entries (they are usually
# answered in the morning about the previous day) and document the result in
# the README. If a habit logged on cycle D already describes the day BEFORE D,
# the correct shift may be 0.
habit_lag <- 1

# Where figures are saved. "." = the project/working folder (matches the repo
# layout on GitHub). Use e.g. "figures" to write into a subfolder instead.
fig_dir <- "."

min_n_per_group <- 10  # require at least this many Yes AND No days per habit
nw_lag          <- 3   # Newey-West truncation lag (days)

expected_habits <- c(
  "used_a_sauna", "spend_time_outdoors", "ate_food_close_to_bedtime",
  "consumed_caffeine", "meditated", "read_non_screened_device_while_in_bed"
)

habit_labels <- c(
  used_a_sauna                          = "Used a Sauna",
  meditated                             = "Meditated",
  consumed_caffeine                     = "Consumed Caffeine",
  ate_food_close_to_bedtime             = "Ate Close to Bedtime",
  spend_time_outdoors                   = "Spent Time Outdoors",
  read_non_screened_device_while_in_bed = "Read Non-Screen in Bed"
)

nw <- function(m) NeweyWest(m, lag = nw_lag, prewhite = FALSE)

# ---- 1. Load data ------------------------------------------------------------

needed <- c("physiological_cycles.csv", "workouts.csv", "journal_entries.csv")
missing_files <- needed[!file.exists(file.path(data_dir, needed))]
if (length(missing_files) > 0) {
  stop("Missing in '", data_dir, "': ", paste(missing_files, collapse = ", "),
       "\nSet WHOOP_DATA_DIR or edit `data_dir` at the top of the script.")
}

cycles   <- read_csv(file.path(data_dir, "physiological_cycles.csv"), show_col_types = FALSE) |> clean_names()
workouts <- read_csv(file.path(data_dir, "workouts.csv"),             show_col_types = FALSE) |> clean_names()
journal  <- read_csv(file.path(data_dir, "journal_entries.csv"),      show_col_types = FALSE) |> clean_names()

# ---- 2. Aggregate workouts per cycle date -----------------------------------

workouts_daily <- workouts |>
  mutate(cycle_date = as_date(cycle_start_time)) |>
  group_by(cycle_date) |>
  summarise(
    n_workouts         = n(),
    workout_strain_sum = sum(activity_strain, na.rm = TRUE),
    workout_min_sum    = sum(duration_min,    na.rm = TRUE),
    .groups = "drop"
  )

# ---- 3. Pivot journal habits wide (one row per cycle date) -------------------

# make_clean_names() de-duplicates when given a whole column, which would turn
# every repeated question into its own numbered column (consumed_caffeine_186,
# ...). Clean each DISTINCT question once, then join the names back on.
question_lookup <- tibble(question_text = unique(journal$question_text)) |>
  mutate(habit_col = make_clean_names(question_text))

journal_wide <- journal |>
  left_join(question_lookup, by = "question_text") |>
  mutate(
    cycle_date = as_date(cycle_start_time),
    yes_flag   = case_when(
      tolower(as.character(answered_yes)) %in% c("true", "yes", "1")  ~ 1L,
      tolower(as.character(answered_yes)) %in% c("false", "no", "0") ~ 0L,
      TRUE ~ NA_integer_
    )
  ) |>
  filter(!is.na(habit_col), !is.na(yes_flag)) |>
  group_by(cycle_date, habit_col) |>
  summarise(yes_flag = max(yes_flag), .groups = "drop") |>
  pivot_wider(names_from = habit_col, values_from = yes_flag)

# Sanity check: expect one column per journal question (roughly 10-30), not hundreds
if (ncol(journal_wide) > 100) {
  warning("journal_wide has ", ncol(journal_wide),
          " columns; question names are probably not being de-duplicated correctly.")
}
message("Journal questions found: ", ncol(journal_wide) - 1)

# ---- 4. Build a complete daily panel, THEN lag ------------------------------

df <- cycles |>
  mutate(cycle_date = as_date(cycle_start_time)) |>
  distinct(cycle_date, .keep_all = TRUE) |>
  left_join(workouts_daily, by = "cycle_date") |>
  left_join(journal_wide,   by = "cycle_date") |>
  # Days WITH a cycle but no workout = 0 workouts. Done before completing the
  # calendar so that days missing from the export stay NA instead of becoming 0.
  mutate(across(c(n_workouts, workout_strain_sum, workout_min_sum),
                ~ replace_na(.x, 0))) |>
  mutate(
    hrv    = heart_rate_variability_ms,
    rhr    = resting_heart_rate_bpm,
    rec    = recovery_score_percent,
    strain = day_strain
  ) |>
  complete(cycle_date = seq(min(cycle_date), max(cycle_date), by = "day")) |>
  arrange(cycle_date) |>
  mutate(
    lag1_strain = lag(strain, 1),
    lag1_hrv    = lag(hrv, 1),
    # 7-day rolling mean; needs at least 4 observed days in the window
    hrv_7d_roll = rollapply(
      hrv, width = 7, align = "right", fill = NA,
      FUN = function(x) if (sum(!is.na(x)) >= 4) mean(x, na.rm = TRUE) else NA_real_
    )
  )

n_calendar_days <- nrow(df)
n_observed_days <- sum(!is.na(df$hrv))
message(sprintf("Calendar span: %d days | days with HRV: %d | missing days: %d",
                n_calendar_days, n_observed_days, n_calendar_days - n_observed_days))

# ---- 5. Model: log(HRV) ~ prior-day strain + prior-day HRV -------------------

model_hrv <- lm(log(hrv) ~ lag1_strain + lag1_hrv, data = df)

cat("\n--- OLS summary (naive SEs) ---\n")
print(summary(model_hrv))

cat("\n--- Coefficients with Newey-West SEs (lag =", nw_lag, ") ---\n")
print(coeftest(model_hrv, vcov. = nw(model_hrv)))

cat("\n--- 95% CIs (Newey-West) ---\n")
ci_hrv <- coefci(model_hrv, vcov. = nw(model_hrv))
print(ci_hrv)

# Interpretation helper: percent change in next-day HRV per +1 strain unit
b  <- coef(model_hrv)["lag1_strain"]
lo <- ci_hrv["lag1_strain", 1]
hi <- ci_hrv["lag1_strain", 2]
cat(sprintf(
  "\nEach +1 prior-day strain unit: %+.1f%% next-day HRV (95%% CI %+.1f%% to %+.1f%%), n = %d days\n",
  100 * (exp(b) - 1), 100 * (exp(lo) - 1), 100 * (exp(hi) - 1), nobs(model_hrv)
))

# Residual autocorrelation check (informs why Newey-West is used)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
png(file.path(fig_dir, "residual_acf.png"), width = 1600, height = 900, res = 200)
acf(resid(model_hrv), na.action = na.pass, main = "ACF of model residuals (log HRV)")
dev.off()

# ---- 6. Prior-day habit -> next-day HRV (exploratory) ------------------------

missing_habits <- setdiff(expected_habits, names(df))
if (length(missing_habits) > 0) {
  warning("Expected habit columns not found (check journal question names): ",
          paste(missing_habits, collapse = ", "))
}
habit_cols <- intersect(expected_habits, names(df))

# Diagnostic: how many days have a recorded Yes/No for each habit (before lagging)?
# If these are ~0, the journal didn't join onto the daily panel; see
# `table(journal$answered_yes, useNA = "ifany")` and `head(journal_wide)`.
habit_coverage <- tibble(
  habit  = habit_cols,
  n_yes  = map_int(habit_cols, ~ sum(df[[.x]] == 1, na.rm = TRUE)),
  n_no   = map_int(habit_cols, ~ sum(df[[.x]] == 0, na.rm = TRUE))
)
cat("\n--- Journal coverage per habit (days with a recorded answer) ---\n")
print(habit_coverage)
cat("Journal rows:", nrow(journal), "| journal_wide rows:", nrow(journal_wide), "\n")

habit_results <- map_dfr(habit_cols, function(h) {
  tmp <- df |>
    mutate(prev_day_yes = lag(.data[[h]], habit_lag)) |>
    filter(!is.na(prev_day_yes), !is.na(hrv))

  n_yes <- sum(tmp$prev_day_yes == 1)
  n_no  <- sum(tmp$prev_day_yes == 0)

  # Keep a habit only if BOTH groups are large enough
  if (n_yes < min_n_per_group || n_no < min_n_per_group) {
    message(sprintf("Skipping '%s': n_yes = %d, n_no = %d (< %d)",
                    h, n_yes, n_no, min_n_per_group))
    return(NULL)
  }

  m  <- lm(hrv ~ prev_day_yes, data = tmp)
  ci <- coefci(m, parm = "prev_day_yes", vcov. = nw(m))
  ct <- coeftest(m, vcov. = nw(m))

  tibble(
    habit    = h,
    n_yes    = n_yes,
    n_no     = n_no,
    mean_yes = mean(tmp$hrv[tmp$prev_day_yes == 1]),
    mean_no  = mean(tmp$hrv[tmp$prev_day_yes == 0]),
    diff_ms  = unname(coef(m)["prev_day_yes"]),   # Yes minus No
    ci_low   = ci[1, 1],
    ci_high  = ci[1, 2],
    p_value  = ct["prev_day_yes", "Pr(>|t|)"]
  )
})

have_habits <- nrow(habit_results) > 0

if (have_habits) {
  habit_results <- habit_results |>
    mutate(p_holm = p.adjust(p_value, method = "holm"))

  cat("\n--- Prior-day habit (Yes minus No) -> next-day HRV, Newey-West CIs ---\n")
  print(habit_results, width = Inf)
  cat("\nNote: exploratory, unadjusted for training load or other confounders.",
      "p_holm adjusts for the", nrow(habit_results), "habits tested.\n")
} else {
  warning("No habit had >= ", min_n_per_group,
          " Yes AND No days after lagging; skipping the habit analysis and forest plot.")
}

# ---- 7. Figures --------------------------------------------------------------

# 7a. HRV trajectory with 7-day rolling mean
p1 <- ggplot(df |> filter(!is.na(hrv)), aes(x = cycle_date, y = hrv)) +
  geom_line(alpha = 0.45, linewidth = 0.7) +
  geom_line(data = df |> filter(!is.na(hrv_7d_roll)),
            aes(y = hrv_7d_roll), linewidth = 1.1) +
  labs(
    title    = "Daily HRV Trajectory with 7-Day Rolling Mean",
    subtitle = "N-of-1 longitudinal wearable record",
    x = NULL, y = "HRV (ms)"
  ) +
  theme_minimal(base_size = 12)

ggsave(file.path(fig_dir, "hrv_trajectory.png"), p1, width = 8, height = 4.5, dpi = 300)

# 7b. Habit effects as a forest plot (difference in HRV, Yes minus No)
if (have_habits) {
  p2 <- habit_results |>
    mutate(habit_clean = recode(habit, !!!habit_labels, .default = habit)) |>
    ggplot(aes(x = reorder(habit_clean, diff_ms), y = diff_ms)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(ymin = ci_low, ymax = ci_high), linewidth = 0.8) +
    coord_flip() +
    labs(
      title    = "Next-Day HRV Difference by Prior-Day Habit",
      subtitle = paste0("Yes minus No, 95% CI (Newey-West); each group n >= ",
                        min_n_per_group, ". Exploratory, unadjusted."),
      x = NULL, y = "Difference in mean HRV (ms)"
    ) +
    theme_minimal(base_size = 12)

  ggsave(file.path(fig_dir, "habit_recovery_effect.png"), p2, width = 8, height = 4.5, dpi = 300)
}

# 7c. Prior-day strain vs next-day HRV (log scale, matching the model)
p3 <- ggplot(df |> filter(!is.na(lag1_strain), !is.na(hrv)),
             aes(x = lag1_strain, y = hrv)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm", se = TRUE, formula = y ~ x) +
  scale_y_log10() +
  labs(
    title    = "Prior-Day Strain vs. Next-Day HRV",
    subtitle = "Log-scaled HRV, linear fit (matches the log(HRV) model)",
    x = "Prior-Day Strain", y = "Next-Day HRV (ms, log scale)"
  ) +
  theme_minimal(base_size = 12)

ggsave(file.path(fig_dir, "strain_vs_next_hrv.png"), p3, width = 8, height = 4.5, dpi = 300)

cat("\nSaved to", normalizePath(fig_dir), ": hrv_trajectory, habit_recovery_effect, strain_vs_next_hrv, residual_acf\n")
