# whoop-xt-recovery

Exploratory time-series analysis of personal **WHOOP** physiological recovery, HRV (`hrv_rmssd`), strain, workout timing, and daily journal habits in **R**, built around continuous calendar-day alignment and autocorrelation-consistent inference.

> **Note:** Results from this analysis are **descriptive and associational**, not causal. Observational wearable logs reflect co-occurring behaviors, sleep/schedule shifts, and training load.

---

## Overview

`WhoopDataAnalysis.R` processes exported WHOOP CSV tables and evaluates:

1. **Daily Time-Series Alignment:** Constructs an explicit daily calendar grid (`seq(..., by = "1 day")`) so missing days do not silently distort lagged comparisons.
2. **Lag & Autocorrelation Modeling:** Models next-day log-transformed HRV (`log(hrv)`) as a function of prior-day strain (`lag_strain`) and prior-day HRV (`lag_hrv`), using **Newey–West (HAC) standard errors** (`sandwich` and `lmtest`) to account for serial correlation across consecutive days.
3. **Exploratory Habit Comparisons:** Evaluates daily journal habit indicators (such as `read_a_book`, `meditated`, `consumed_caffeine`, `spent_time_outdoors`, and `spent_time_while_in_bed`) subject to a minimum group-size threshold (`min_n_per_group <- 30`).
4. **Diagnostic & Summary Plots:** Generates visual outputs including `hrv_trajectory.png`, `habit_recovery_effect.png`, and `strain_vs_next_hrv_resid.png` (residual ACF check).

---

## Expected Data & Privacy

This repository **does not** include raw WHOOP exports or personal health data.

* Expected input directory: set via the `WHOOP_DATA_DIR` environment variable (defaults to `~/Downloads/my_whoop_data`).
* Expected CSV files in that directory:
  * `physiological_cycles.csv`
  * `workouts.csv`
  * `journal_entries.csv`

Keep raw CSV exports and any charts containing personal metadata out of version control.

---

## Running the Script

1. Place your WHOOP export CSVs in `~/Downloads/my_whoop_data` (or set `WHOOP_DATA_DIR` to your local folder path).
2. Install required R packages (such as `tidyverse`, `lubridate`, `sandwich`, and `lmtest`) if not already installed.
3. Run `WhoopDataAnalysis.R` in RStudio, VS Code, or via:

```r
source("WhoopDataAnalysis.R")
