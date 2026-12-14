# comp0212-ciprofloxacin

Does ciprofloxacin XR 1000 mg once daily fail less often than IR 500 mg twice daily when patients miss or delay doses? A 12-day course for acute pyelonephritis (kidney infection), simulated in MATLAB.

## Layout

```
code/
  drug_model/       drug levels and kill curve, fitted to the label and time-kill data (fit_params)
  infection_model/  bacteria during treatment: sensitive, resistant, persisters (simulate)
  patients/         simulated patients and the doses they actually take
  stats/            paired runs, Wilson intervals, McNemar test
  experiments/      the runs that make the results and figures
tests/              checks against known numbers
data/               input data (sources below)
results/            result tables (CSV)
figures/            figures (PNG)
```

## Running

From the repo root in MATLAB (R2025b or later, no toolboxes):

```matlab
addpath(genpath('code'), 'tests')
```

Then run any script by name. The experiments use 10,000 paired patients (1,000 for `trial_check` and `scan_wP`) with seed 2026 and save a table in `results/`; `make_figures` turns the tables into `figures/`.

| Script | What it does | Saves |
|---|---|---|
| `step2_fit_pk`, `step3_kill_curve` | fit the drug-level and kill-curve models (numbers in `fit_params`) | - |
| `trial_check` | both schedules at perfect adherence, against the CIPRO XR label trial | `trial_check.csv` |
| `scan_wP` | the persister wake-up rate against the same trial | `scan_wP.csv` |
| `exp1_ir_vs_xr` | main comparison: IR at adherence 0.813 against XR at 0.937 | `exp1.csv` |
| `breakeven` | XR adherence from 0.813 to 1 against IR at 0.813 | `breakeven.csv` |
| `late_doses` | take a late dose or skip it, for each schedule | `late_doses_BID.csv`, `late_doses_QD.csv` |
| `groups` | the main comparison within sex and age groups | `groups.csv` |
| `infection_size` | the main comparison at three starting infection sizes | `infection_size.csv` |
| `sensitivity` | the main comparison with one assumption changed per row | `sensitivity.csv` |
| `simplify` | the main comparison with one part of the model removed (resistant strain, crowding limit, late doses) | `simplify.csv` |
| `make_figures` | figures from the tables above | `fig_*.png` |

Checks: `test_streamB` (infection model), `check_data`, `check_patients`, `check_doses`, `check_stats`. Each prints its result next to the expected value in brackets.

## Who did what

Kaya: `drug_model/`. Bo Wen: `infection_model/`, `scan_wP`. Krishnan: `patients/`, `stats/`, the other experiments and the checks.

## Data

| File | Source | Licence |
|---|---|---|
| `pk_targets.csv`, `CIPRO_XR_label_2016.pdf` | CIPRO XR FDA label | US FDA public document |
| `CIPCST_clean.csv` | E. coli time-kill counts, Zhao et al., Sci Rep 2024, doi:10.1038/s41598-024-61518-0 | CC BY 4.0 |

`patients.mat` holds the five patient tables, cleaned from these sources:

| Table | Source | Licence |
|---|---|---|
| `bands`, `sex` | NHS England, Hospital Admitted Patient Care Activity 2024-25, diagnosis N10 | Open Government Licence v3.0 |
| `nhanes` | CDC NHANES 2017-March 2020 (demographics, body measures, biochemistry) | public use |
| `dev`, `transitions` | electronic pill-bottle monitoring of hydroxyurea, PLOS One 2026, doi:10.1371/journal.pone.0358450, file S1 | CC BY 4.0 as part of the article (the paper says its full data are available on request) |
