# N-of-1 Circadian & Recovery Analysis (WHOOP Wearable Data)

Longitudinal analysis of daily autonomic recovery (HRV, resting heart rate, and recovery score), prior-day training strain, and self-reported behavioral/circadian habits using personal WHOOP data in R.

## Visualizations
![Daily HRV Trajectory](hrv_trajectory.png)
![Prior-Day Habit Effects](habit_recovery_effect.png)
![Prior-Day Strain vs. Next-Day HRV](strain_vs_next_hrv.png)

## Repository Structure
- `WhoopDataAnalysis.R` — Data cleaning, cycle-date joins, lagged (`t-1`) predictors, linear modeling, and `ggplot2` figure generation
- `hrv_trajectory.png`, `habit_recovery_effect.png`, `strain_vs_next_hrv.png` — Exported visualizations
- `.gitignore` — Excludes raw health exports and local RStudio session artifacts

## Methods & Key Takeaways
- **Data Pipeline:** Joins `physiological_cycles.csv`, `workouts.csv`, and `journal_entries.csv` by cycle date (`196` cycles across ~6.5 months), aggregating multi-workout days and engineering prior-day (`lag 1`) exposures to prevent look-ahead leakage.
- **Modeling & Contrasts:** Evaluates next-day HRV against prior-day strain and prior HRV alongside habit-level recovery comparisons on prior-day habits (`n >= 10` cycles).
- **Limitations:** Observational N-of-1 wearable data is subject to confounding (e.g., higher strain or sauna days coinciding with heavier training blocks), serial autocorrelation, and device/self-report measurement error; findings are descriptive rather than causal.
