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

From the repo root in MATLAB:

```matlab
addpath(genpath('code'), 'tests')
test_streamB       % infection model checks
check_stats        % stats checks
exp1_ir_vs_xr      % main comparison, about 3 minutes
make_figures
```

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
| `dev`, `transitions` | electronic pill-bottle monitoring of hydroxyurea, PLOS One 2026, doi:10.1371/journal.pone.0358450 | CC BY 4.0 |
