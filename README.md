# Once or twice a day? Missed ciprofloxacin doses

Does ciprofloxacin XR, 1000 mg once a day, fail less often than IR, 500 mg twice a day, when patients miss or delay doses? We simulate a 12-day course for a kidney infection (acute pyelonephritis, *E. coli*) in MATLAB. This is the code for our COMP0212 Modelling and Simulation group project at UCL.

## Main results

All numbers are from simulated patients, not from a clinical trial. Each one comes from a table in `results/`.

- **XR fails less often with realistic adherence.** With IR taken at adherence 0.813 and XR at 0.937 (the share of doses taken, from a trial of once- and twice-daily antibiotics), IR failed in 14.5% of 10,000 paired patients and XR in 9.6%. XR fails 4.9 points less often (95% CI 4.1 to 5.7, McNemar p = 2e-32). See `exp1.csv`.
- **The advantage comes only from XR being taken more reliably.** At the same adherence of 0.813, XR fails 11.5 points more often. The two are level when XR's adherence is 0.90. See `breakeven.csv`.
- **A late dose should always be taken.** Skipping late doses never helped. Skipping every late dose raised failure by 4.8 points on IR and 10.2 on XR. See `late_doses_BID.csv` and `late_doses_QD.csv`.
- **XR wins in every patient group and at every infection size**, but its lead depends on missed doses coming in runs. If misses were independent, IR would be 0.8 points better. See `groups.csv`, `infection_size.csv` and `sensitivity.csv`.
- **Resistance almost never caused failure** (3 of 2,406 failures). Treatment failed because dormant persister bacteria survived the course.

## How the model works

One simulated patient goes through four parts, each feeding the next:

1. **Patient** (`code/patients/`).
   - Age band and sex are drawn from English hospital admissions for kidney infection.
   - Kidney function comes from a real US adult of that age and sex (NHANES).
   - Each dose is taken or missed by a two-state Markov chain. Taken doses can be late, using real dose timings.
2. **Drug level** (fitted in `code/drug_model/`, used in the simulator by `code/infection_model/pk_conc.m`).
   - A two-compartment ODE model, fitted to the steady-state values on the FDA CIPRO XR label.
   - Clearance is scaled by the patient's kidney function.
3. **Drug killing** (`code/drug_model/step3_kill_curve.m`).
   - The Regoes kill curve, fitted to *E. coli* time-kill counts for a sensitive and a resistant strain.
4. **Bacteria** (`code/infection_model/`).
   - Sensitive, resistant and dormant persister bacteria, plus immune killing.
   - Random births, deaths, mutations and switches every 0.05 h (tau-leaping, Poisson counts).
   - The patient is cured if fewer than 10^3 bacteria are left 7 days after the course.

Every patient takes both regimens, with the same random numbers (`run_pair.m`, `mrg32k3a` streams, seed 2026). So the comparison is paired: a 95% CI on the difference and an exact McNemar test. The bacteria parameters that have no data are fixed and varied in `sensitivity.m`, and the persister wake-up rate is calibrated to the label's trial in `scan_wP.m`.

## Running

Requirements: MATLAB, base functions only, no toolboxes. Tested on R2026b.

Start MATLAB in the repo root, because the scripts use paths relative to it, and add the code to the path:

```matlab
addpath(genpath('code'), 'tests')
```

Then run a script by typing its name, for example `exp1_ir_vs_xr`. Don't use `run('code/...')`: it changes folder and the data paths break.

- Each experiment uses 10,000 paired patients with seed 2026 (1,000 for `trial_check` and `scan_wP`) and saves a table in `results/`.
- One experiment of 10,000 paired patients takes about 4 minutes on an Apple M4 Pro laptop. `sensitivity` runs 23 of them, so it takes about 1.5 hours.
- Re-running gives the same tables, because every patient has fixed random streams.

| Script | What it does | Saves in `results/` |
|---|---|---|
| `step0_look_at_data` | shows the label targets and plots the raw time-kill counts | - |
| `step1_drug_model` | the drug-level model with starting guesses | - |
| `step2_fit_pk` | fits the drug-level model to the label | - |
| `step3_kill_curve` | fits the kill curves and checks them on the 1 to 4 h data left out of the fit | - |
| `step5_check` | checks the fitted numbers in `fit_params` still give the label values | - |
| `trial_check` | both regimens at perfect adherence, against the CIPRO XR label trial | `trial_check.csv` |
| `scan_wP` | the persister wake-up rate against the same trial | `scan_wP.csv` |
| `exp1_ir_vs_xr` | main comparison: IR at adherence 0.813 against XR at 0.937 | `exp1.csv` |
| `breakeven` | XR adherence from 0.813 to 1 against IR at 0.813 | `breakeven.csv` |
| `late_doses` | take a late dose or skip it, for each regimen | `late_doses_BID.csv`, `late_doses_QD.csv` |
| `groups` | the main comparison within sex and age groups | `groups.csv` |
| `infection_size` | the main comparison at three starting infection sizes | `infection_size.csv` |
| `sensitivity` | the main comparison with one assumption or coefficient changed per row | `sensitivity.csv` |
| `simplify` | the main comparison with one part of the model removed (resistant strain, crowding limit, late doses) | `simplify.csv` |
| `make_figures` | draws `figures/` from the tables above and from `step2_fit_pk` and `step3_kill_curve` | `fig_*.png` |

`fig_1cpt.png`, the one-compartment model, was exported by hand. The code that made it is not in the repo.

## Checks

Each check prints its result next to the expected value in brackets. All five pass on R2026b, and each takes about 10 to 20 seconds.

| Check | What it checks |
|---|---|
| `check_data` | the cleaned patient data: admission counts, the sex split, the adults kept, late-dose and missed-dose counts |
| `check_patients` | sampled patients: sex split, age bands, kidney function, clearance, infection size, repeatability |
| `check_doses` | the missed-dose chain over 1,000,000 doses (t-tests on adherence and stickiness), late doses, the skip rule |
| `check_stats` | Wilson intervals, the paired difference and McNemar against worked numbers |
| `test_streamB` | 11 checks of the drug level and bacteria model, for example that an untreated infection fails and that the same seed repeats exactly |

## Layout

```
code/
  drug_model/       drug level and kill curves, fitted to the label and time-kill data (numbers in fit_params)
  infection_model/  bacteria during treatment: sensitive, resistant, persisters (simulate)
  patients/         simulated patients and the doses they actually take
  stats/            paired runs, Wilson intervals, McNemar test
  experiments/      the runs that make the results and figures
tests/              the checks above
data/               input data (sources below)
results/            result tables (CSV)
figures/            figures (PNG)
```

## Who did what

Kaya: `drug_model/`. Bo Wen: `infection_model/`, `scan_wP`. Krishnan: `patients/`, `stats/`, the other experiments and the checks.

## Data

| File | Source | Licence |
|---|---|---|
| `pk_targets.csv`, `CIPRO_XR_label_2016.pdf` | CIPRO XR FDA label (Table 5, steady state) | US FDA public document |
| `CIPCST_clean.csv` | *E. coli* time-kill counts, Zhao et al., Sci Rep 2024, doi:10.1038/s41598-024-61518-0 | CC BY 4.0 |

`patients.mat` holds the five patient tables, cleaned from these sources:

| Table | Source | Licence |
|---|---|---|
| `bands`, `sex` | NHS England, Hospital Admitted Patient Care Activity 2024-25, diagnosis N10 | Open Government Licence v3.0 |
| `nhanes` | CDC NHANES 2017-March 2020 (demographics, body measures, biochemistry) | public use |
| `dev`, `transitions` | electronic dose-monitor records of young people taking hydroxyurea, PLOS One 2026, doi:10.1371/journal.pone.0358450, file S1 | CC BY 4.0 as part of the article (the paper says its full data are available on request) |
