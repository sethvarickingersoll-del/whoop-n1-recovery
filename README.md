# whoop-n1-recovery

Exploratory N-of-1 time-series analysis of my own WHOOP data in R: does prior-day training strain predict next-day heart rate variability (HRV), and are prior-day journal habits associated with next-day HRV?

> **Results are descriptive and associational, not causal.** This is one person's observational wearable log. Training load, sleep timing, alcohol, illness, and travel all co-vary with the behaviors studied here and are not controlled for.

## Summary of findings

- **Prior-day strain showed no detectable association with next-day HRV** after accounting for prior-day HRV. Each additional strain unit was associated with a +0.03% change in next-day HRV (95% CI −0.41% to +0.48%, Newey-West). The interval is tight around zero.
- **Prior-day caffeine was the one suggestive habit signal:** next-day HRV was about 8 ms lower after caffeine days (95% CI −14.5 to −1.6 ms; unadjusted p = 0.015). It does not survive correction for testing four habits (Holm p = 0.06), so I treat it as a hypothesis, not a finding.
- Sauna and meditation pointed in the expected direction (higher HRV), and eating close to bedtime pointed the other way, but all three intervals include zero.

## Data

Personal WHOOP export (`physiological_cycles.csv`, `workouts.csv`, `journal_entries.csv`), one row per daily physiological cycle (196 cycles at the time of export, December 2026). **Raw data are not included in this repository** because they are personal health records.

| Variable | Definition |
|---|---|
| HRV | WHOOP heart rate variability (RMSSD, ms) for the cycle |
| Strain | WHOOP day strain (0-21 scale) |
| Journal habits | Yes/No daily answers (sauna, caffeine, meditation, eating close to bedtime, etc.) |

## Methods

All analysis is in [`WhoopDataAnalysis.R`](WhoopDataAnalysis.R).

1. **Build a complete daily panel.** Cycles, workouts, and journal answers are joined by cycle date, then the calendar is completed so that days missing from the export stay `NA`. Predictors are lagged by calendar day, not by row, so a gap in the data never silently turns "two days ago" into "yesterday."
2. **Strain model.** `log(HRV_t) ~ strain_(t-1) + HRV_(t-1)`, estimated by OLS. HRV is log-transformed because it is right-skewed; the effect is reported as a percent change per strain unit.
3. **Habit comparisons.** For each journal habit, next-day HRV is compared between prior-day Yes and No days (`HRV ~ habit_(t-1)`). A habit is analyzed only if it has at least 10 Yes **and** 10 No days. Holm-adjusted p-values account for the number of habits tested.
4. **Inference.** Daily wearable data are serially correlated, so standard errors and confidence intervals use Newey-West (HAC) estimators (lag = 3 days). Residual autocorrelation is plotted in `residual_acf.png`.

Journal alignment assumption: a habit logged on cycle date *D* is compared with HRV on cycle *D + 1* (`habit_lag = 1` in the script).

## Results

### HRV over time

![Daily HRV with 7-day rolling mean](hrv_trajectory.png)

### Prior-day strain vs. next-day HRV

![Prior-day strain vs. next-day HRV](strain_vs_next_hrv.png)

The fitted line is essentially flat, consistent with the null estimate above (n = 187 days with both strain and HRV observed).

### Prior-day habits and next-day HRV

Difference in mean next-day HRV, prior-day Yes minus No. Confidence intervals are Newey-West; Holm p-values adjust for 4 habits.

| Habit | Yes / No days | Mean HRV (Yes / No) | Difference (ms) | 95% CI | p | Holm p |
|---|---|---|---|---|---|---|
| Consumed caffeine | 40 / 140 | 119 / 127 | −8.0 | −14.5 to −1.6 | 0.015 | 0.060 |
| Ate close to bedtime | 11 / 169 | 118 / 126 | −8.0 | −20.3 to +4.3 | 0.200 | 0.255 |
| Used a sauna | 15 / 161 | 130 / 125 | +4.9 | −0.2 to +10.1 | 0.061 | 0.183 |
| Meditated | 63 / 109 | 127 / 124 | +3.2 | −0.9 to +7.3 | 0.127 | 0.255 |

![Next-day HRV difference by prior-day habit](habit_recovery_effect.png)

Two other journal habits (time outdoors; reading a non-screen device in bed) did not meet the 10 Yes / 10 No minimum and were excluded.

## Limitations

- **One person, observational.** Findings describe my own data and say nothing about causal effects or other people.
- **Unadjusted habit comparisons.** They do not control for training load, sleep timing, alcohol, illness, or day of week. Habits also cluster (for example, caffeine and heavy training days), so differences may reflect something else.
- **Multiple comparisons.** Four habits were tested; the habit analysis is exploratory.
- **Small groups.** Some Yes groups have only 11-15 days, which gives wide intervals.
- **Self-reported journal.** Answers depend on consistent daily logging, and the alignment between a journal entry and the physiological cycle it describes is an assumption.
- **Measurement error.** Wrist-based HRV is noisier than lab-grade measurement, and WHOOP's HRV is a single nightly summary.
- **Serial correlation.** Newey-West errors correct standard errors for it but do not remove other time-varying confounding.

## Reproducing the analysis

Requires R and these packages:

```r
install.packages(c("readr", "dplyr", "tidyr", "lubridate", "janitor", "purrr",
                   "ggplot2", "zoo", "sandwich", "lmtest"))
```

1. Request your own export from WHOOP and unzip it.
2. Point the script at the folder (or edit `data_dir` at the top of the script):
   ```r
   Sys.setenv(WHOOP_DATA_DIR = "~/path/to/your_whoop_export")
   ```
3. Source the whole script (`source("WhoopDataAnalysis.R")`). Figures are written to the working folder (change `fig_dir` at the top of the script to use a subfolder).

## Repository contents

```
WhoopDataAnalysis.R        full analysis script
hrv_trajectory.png         HRV over time
strain_vs_next_hrv.png     prior-day strain vs. next-day HRV
habit_recovery_effect.png  habit comparisons (forest plot)
residual_acf.png           residual autocorrelation check
README.md
```

Raw WHOOP exports are intentionally not tracked.
