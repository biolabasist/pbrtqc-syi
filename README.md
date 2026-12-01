# pbrtqc-syi

R code for the analyses reported in

> Şara B, Pınar A. *No one rule fits all: Youden index heatmaps for analyte-specific patient-based real-time quality control parameter selection in 23 routine chemistry tests using biological variation.*

The code selects exponentially weighted moving average (EWMA) and moving average (MA) settings for patient-based real-time quality control (PBRTQC) from a laboratory's own chronologically ordered patient results. Truncation limits are derived from biological variation, systematic errors are introduced into the result stream before truncation, and each configuration is scored with the per-result Youden index summed over errors within the allowable total error (Summed Youden Index, SYI).

## Contents

```
config/analytes.csv           biological variation, CLIA 2024 criteria, working and SI units
R/pbrtqc.R                    truncation, transformation, charts, error simulation
R/analysis.R                  stream analysis, Youden index, SYI with bootstrap, detection delay
R/setup.R                     paths and allowable total error rules
R/plots.R                     plotting helpers
scripts/01_prepare_data.R     builds de-identified analysis files from LIS exports
scripts/02_iqc.R              imprecision, sigma metrics, results between IQC events
scripts/03_run_scenarios.R    simulations (primary and sensitivity analyses)
scripts/03b_direction.R       detection counted only in the direction of the error; chance signals
scripts/sim_direction.R       error simulation recording upward and downward signals
scripts/03c_recalibration.R   temporal validation with monthly re-estimation of mu0 and sigma0
scripts/03d_exclusion_monitor.R  moving count of results outside the truncation limits
scripts/03e_grid_extension.R  configurations beyond the edges of the grid
scripts/04_summaries.R        summary tables
scripts/04b_direction_summary.R  summary of the direction-specific analysis and chance signals
scripts/04c_additional_summaries.R  alarm-limit, re-estimation and grid-extension summaries
scripts/04d_chance_corrected.R  chance level of the Youden index and chance-corrected SYI
scripts/05_real_world.R       alarm burden and agreement with the IQC record
scripts/06_workflow_figure.R  Figure 1
scripts/07_figures.R          Figures 3-5 and supplementary figures S1-S23
scripts/08_control_charts.R   Figure 2
scripts/08b_interactive_data.R  daily aggregates for the interactive charts (scripts/interactive/study_*.json)
scripts/09_interactive_html.py  assembles the self-contained interactive HTML files
scripts/interactive/          HTML template, plotly.js 4.0.0 (MIT licence) and the two study_*.json files
```

## Requirements

Tested with R 4.6.1 and openxlsx 4.2.8.1, ggplot2 4.0.3, patchwork 1.3.2, scales 1.4.0, viridisLite 0.4.3 and jsonlite 2.0.0. `scripts/09_interactive_html.py` needs only the Python (≥ 3.10) standard library; plotly.js is bundled.

## Data

Patient-level data are not included. The scripts expect two files in the data directory:

`stream_2023.rds`, one row per patient result:

| column | content |
|---|---|
| `analyte` | analyte code as in `config/analytes.csv` |
| `time` | result time (POSIXct) |
| `value` | result in the working unit of `config/analytes.csv` (column `unit`) |
| `analyzer` | analyzer identifier (integer) |

`iqc_2023.rds`, one row per internal quality control result, with columns `iqc_name`, `analyzer`, `module`, `level`, `time`, `value`, `westgard` and `lot`.

`scripts/01_prepare_data.R` shows how these files were built from the laboratory information system (LIS) exports. The restriction to patients older than 18 years and to the central laboratory was applied in the LIS query; the script removes requests from emergency, intensive care, dialysis and oncology units. Other laboratories only need to produce the two files above.

The interactive charts contain only daily aggregates of the control statistic (days with fewer than 10 monitored results are omitted), the shape of the control limits and summary detection results; no individual patient result is exported.

## Running

From the repository root:

```sh
export PBRTQC_DATA=/path/to/data      # default ../data
export PBRTQC_OUT=/path/to/output     # default ../output

Rscript scripts/02_iqc.R
for s in primary stream_a1 stream_a2 derivation validation cva_measured median logsym \
         tea_greater tea_eflm permuted; do
  Rscript scripts/03_run_scenarios.R $s
done
Rscript scripts/03_run_scenarios.R analyzer1   # uses the onsets of the primary analysis
Rscript scripts/03b_direction.R
Rscript scripts/03c_recalibration.R
Rscript scripts/04_summaries.R
Rscript scripts/04b_direction_summary.R
Rscript scripts/03d_exclusion_monitor.R          # needs recommended.csv from 04_summaries.R
Rscript scripts/03e_grid_extension.R
Rscript scripts/04c_additional_summaries.R
Rscript scripts/04d_chance_corrected.R
Rscript scripts/05_real_world.R
Rscript scripts/06_workflow_figure.R
Rscript scripts/07_figures.R
Rscript scripts/08_control_charts.R
Rscript scripts/08b_interactive_data.R
python scripts/09_interactive_html.py "$PBRTQC_OUT/interactive"
```

Each scenario takes roughly 20–80 minutes for 23 analytes on a desktop computer; scenarios are independent and can be run in parallel. Random onsets and bootstrap samples use fixed seeds.

## Method in brief

- Truncation: RCVg = √2 × 1.96 × √(CVg² + CVi² + CVa²), CVa = 0.5·CVi, applied around the annual mean; natural logarithm of the retained results (ln(x + 1) for creatinine and total bilirubin, whose working-unit values are largely below 1).
- Charts: EWMA with λ ∈ {0.02, 0.05, 0.10, 0.20} and L ∈ {2.5, 2.7, 3.0, 3.5, 4.0, 4.5, 5.0}, z0 = μ0 and exact time-varying limits; MA with w ∈ {10, 25, 50, 75, 100} and k ∈ {3.0, 3.5, 4.0, 4.5, 5.0}, averaging the min(i, w) available results with limits μ0 ± kσ0/√min(i, w). Results outside the truncation limits do not update the statistic; charts are not reset after a signal.
- In-control performance: each chart is run over the whole year; specificity is one minus the proportion of results at which the chart is out of control; alarm episodes per day are counted.
- Error simulation: 100 onset positions, one drawn from each of 100 consecutive groups of the positions at which all configurations are in control; the same onsets for all configurations; proportional errors of ±0.25 to ±3 × TEa applied to raw results before truncation; the chart continues from its in-control state; follow-up of B results.
- Scoring: Se = (B − d + 1)/B for a first signal (either direction) at result d; J = Se + Sp − 1; SYI = sum of J over |bias| ≤ TEa, with paired bootstrap confidence intervals over onsets. Sensitivity analysis: J0 = Se0 + Sp − 1 at the same onsets without an error, and a chance-corrected SYI, the sum of (Se − Se0).
- Selection: highest SYI among configurations with at most one alarm episode per day.
- Large errors: a moving count of results outside the truncation limits among the last 50 results, with a limit allowing at most 0.1 alarm episodes per day, complements the chart.

## License

MIT, see `LICENSE`.
