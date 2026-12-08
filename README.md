# Two-Stage TMLE vs Multiple Imputation for Cascading Missingness in Cluster Randomized Trials

Simulation code for comparing **Two-Stage Targeted Maximum Likelihood Estimation (TMLE)** with **multiple imputation by chained equations (MICE) + standardized GEE** when outcomes in a cluster randomized HIV prevention trial have *cascading* missingness.

**Authors:** Joy Nakato (jznakato@berkeley.edu) & Laura B. Balzer (laura.balzer@berkeley.edu)

---

## Background

In the HIV prevention continuum, each step (risk screening → uptake of biomedical prevention) depends on the step before it, and each step can be missing. For example, prevention uptake is only defined for participants who screened at risk. Standard imputation can introduce bias when it ignores this structure.

The **target estimand** is the mean of the prevention outcome (Y2) among participants at risk (Y1 = 1), under intervention and under control. It is estimated on the **risk difference (RD)** and **risk ratio (RR)** scales, at both the **individual level** (size-weighted) and the **cluster level** (equal-weighted). The arm-specific means are also reported.

MICE is implemented in up to four ways, crossing two choices:

| MICE implementation | Time-ordering respected | Structural knowledge used* |
|---|:---:|:---:|
| `mi_fcs_nopassive` | ✗ | ✗ |
| `mi_to_nopassive` | ✓ | ✗ |
| `mi_fcs_passive` | ✗ | ✓ |
| `mi_to_passive` | ✓ | ✓ |

\*Y2 = 0 whenever Y1 = 0. This is encoded through passive imputation (`Y2 := ifelse(Y1 == 0, 0, Y2_star)`).

Two-Stage TMLE accounts for time-ordering and structural dependence by design. In Stage 1, `ltmle` estimates each cluster's outcome, with censoring nodes for each missingness step and a deterministic Q-function for Y1 = 0. In Stage 2, a cluster-level TMLE with adaptive prespecification estimates the effect.

---

## Data-generating processes

| | DGP 1 | DGP 2 |
|---|---|---|
| Missingness | Screening only (Y1 observed only if screened, `Delta = 1`) | Screening **and** follow-up (Y2 observed only if `Delta2 = 1`) |
| Time-varying covariate | none | L, affected by treatment and risk status, and a predictor of Y2 and of follow-up |
| Estimators compared | Two-Stage TMLE; MI time-ordered; MI FCS | Two-Stage TMLE; all four MI implementations above |
| Pipeline | One script (data generated inside the run) | Four scripts (data generated and saved first) |

In both DGPs, `b0` and `bA` are the intercept and treatment coefficient of the **screening** model (`get_delta()`). They control the missingness, not the true estimands. Each DGP can be run with an effect (`dgp = "main"`) or under the null (`dgp = "null"`).

---

## Repository structure

```
.
├── R/                          # Shared functions (used by both DGPs)
│   ├── stage2.R                #   Two-Stage TMLE, stage 2: estimation and inference
│   ├── tmle.R                  #   TMLE point estimation (initial fit, clever covariate, targeting)
│   ├── aps.update.R            #   Adaptive prespecification, with CV SEs for the arm-specific means
│   └── MRStdCRT_fix.R          #   MRStdCRT_point()/MRStdCRT_fit() modified to return the arm-specific means
│
├── dgp1/
│   ├── R/
│   │   ├── generate_data.R     #   DGP 1 data generation and get_truth()
│   │   ├── do_stage1.R         #   Two-Stage TMLE, stage 1 (cluster-level outcomes)
│   │   ├── do_mi.R             #   MICE spec, imputation, Rubin's rules
│   │   ├── std_gee.R           #   Standardized GEE
│   │   └── estimators.R        #   looper(): one simulated trial, all estimators
│   └── scripts/
│       └── run_sims.R          #   Truth → R trials in parallel → performance summary
│
├── dgp2/
│   ├── R/
│   │   ├── generate_data.R     #   DGP 2 data generation, get_truth(), gen_data_until_valid()
│   │   ├── do_stage1.R         #   Two-Stage TMLE, stage 1, with L and two censoring nodes
│   │   ├── do_mi.R             #   make_mi_spec(), make_mi_spec_passive(), imputation, Rubin's rules
│   │   └── estimators.R        #   run_tmle(), run_mi(), run_all_estimators()
│   └── scripts/
│       ├── 01_generate_data.R      # Save R simulated trials (+ truth)
│       ├── 02_run_sims.R           # Run all 5 estimators on each trial
│       ├── 03_summarize.R          # Performance metrics + computation times
│       └── 04_timing_benchmark.R   # Timing with the off-the-shelf MRStdCRT package
│
└── output/                     # Created when you run the scripts (not tracked by git)
```

The `R/` folders contain functions only, and the files in `scripts/` are the ones you run. All paths are built with `here::here()`, so the scripts run from any working directory inside the repo.

---

## Requirements

R (≥ 4.2 recommended) and the following packages:

```r
install.packages(c("here", "dplyr", "tidyverse", "MASS", "ltmle", "mice", "miceadds",
                   "lme4", "geepack", "SuperLearner", "earth", "gam", "future.apply"))
```

**`MRStdCRT`** is also required for the standardized GEE. Install it from its source repository. `R/MRStdCRT_fix.R` overrides two of its functions so they also return the arm-specific means. `04_timing_benchmark.R` deliberately uses the package's original `MRStdCRT_fit()`.

---

## How to run

### DGP 1

Open `dgp1/scripts/run_sims.R`, check the settings at the top (`dgp`, `J`, `R`, `N_mean`, `N_sd`, `b0`, `bA`, `m`, `SL.library`, number of workers), and run it. It computes or loads the truth, runs `R` trials in parallel, saves one `.rds` per trial, and saves the performance summary.

### DGP 2

Run the scripts in order:

```r
source(here::here("dgp2", "scripts", "01_generate_data.R"))   # simulated trials + truth
source(here::here("dgp2", "scripts", "02_run_sims.R"))        # all estimators, one file per trial
source(here::here("dgp2", "scripts", "03_summarize.R"))       # performance + timing tables
source(here::here("dgp2", "scripts", "04_timing_benchmark.R"))# optional: package-GEE timings
```

Main settings:

| Setting | Where | Default |
|---|---|---|
| `dgp`, `J`, `R`, `N_mean`, `N_sd`, `b0`, `bA` | `01_generate_data.R` | `"main"`, 100, 500, 200, 10, −1, 1.5 |
| `SL.library` | `02_run_sims.R` (`s`) | `SL.glm`, `SL.earth`, `SL.mean`, `SL.gam` |
| `m`, `maxit_fcs` | `02_run_sims.R` (`s`) | 5, 10 (time-ordered MI uses a single pass) |
| `run_label` | `02_run_sims.R`, `03_summarize.R` | Name of the results folder (must match in both) |
| `workers` | `plan(multicore, workers = ...)` | 100 |

`02_run_sims.R` can be **resumed**: trials whose result file already exists are skipped. Trials that fail write an `ERROR_XXX.rds` file. To test the setup, uncomment the sequential two-trial block (section A) before running the full simulation.

> **Note:** `plan(multicore)` uses forked processes, which are not available on Windows or inside RStudio. Run the full simulation from a terminal (`Rscript`) on macOS or Linux, or switch to `plan(multisession)`.

### Runtime

Two-Stage TMLE takes about a few seconds per trial depending on if you are using a full superlearner library or the default "SL.glm". MICE that respects both time-ordering and structural knowledge takes about **27 minutes** per trial. Plan compute resources accordingly.

---

## Output

| Location | Contents |
|---|---|
| `output/dgp1/` | One `.rds` per trial; `.Rdata` with `results`, `sim_results`, `truth` |
| `output/dgp2/sim_data/<scenario>/` | `rep_XXX.rds` (one per trial), `truth.rds`, `manifest.csv` (seeds) |
| `output/dgp2/sim_results/<scenario>/<run_label>/` | `res_XXX.rds` (estimates + timings), `estimator_settings.rds` |
| `.../<run_label>/summary/` | `performance.csv`, `timings.csv`, `stacked_results.rds` |

**Performance metrics** (by estimator × estimand): mean estimate, bias, empirical SE, mean estimated SE, SE ratio, RMSE, 95% CI coverage, power, and Monte Carlo SEs for bias and coverage.

---

## Reproducibility

- DGP 2 trials are generated with seed `423 + r` and saved, so every estimator analyses exactly the same data.
- Within a trial, each estimator gets its own seed (`seed + k`). Adding or removing an estimator doesn't change the others' results.
- Parallel runs use `future.seed = TRUE`.
- Each worker runs single-threaded BLAS (`OMP_NUM_THREADS = 1`), so the timings aren't distorted.

---

## Citation

*TODO: add the paper citation once available.*
