# Zhejiang RSV BASS-CE Modelling Pipeline (`final_code`)

Modular R + Stan implementation of the Bayesian age-structured SEIRS counterfactual evaluation (BASS-CE) framework for RSV immunisation strategies in Zhejiang Province, China.

---

## Figure numbering in the manuscript

Figure 1 is the model schematic supplied separately with the manuscript. The four plots use the following filenames in the R workflow.

| Manuscript | R output | Content |
| --- | --- | --- |
| Figure 2 | `Figure_1.svg` | Calibration and epidemiological characteristics |
| Figure 3 | `Figure_2.svg` | Age-specific health outcomes |
| Figure 4 | `Figure_3.svg` | Programme doses needed to avert one event |
| Figure 5 | `Figure_4.svg` | Costs per dose, rankings and sensitivity analyses |

Supplementary Figures 1–7 in Additional file 1 correspond to `Supplementary_Figure_1.svg` through `Supplementary_Figure_7.svg`. The supplementary document provides extra right margin for the last axis label of Supplementary Figure 7.

## 1. Directory Structure

- `config/config.R` — Central configuration (paths, age bands, 180-day protection waning, 3-tier VE, scenario grids, seeds, decoupled plotting options).
- `stan/bass_ce_seirs.stan` — Stan transmission & negative-binomial observation model.
- `R/` — Decoupled function modules:
  - `01_data_prep.R`: surveillance validation, population/contact matrix construction, 2024→2025 demographic carry-forward, HIS cost summaries, model/code signature hashing.
  - `02_stan_fit.R`: Stan data builder, CmdStan sampling / ASCII-safe CSV recovery via `tempdir()`, convergence & residual diagnostics.
  - `03_seirs_sim.R`: conditional VE mapping, scenario dose schedules, tau-leap chain-binomial SEIRS simulator, transmission attribution.
  - `04_metrics_sensitivity.R`: 100-draw PSA, NNV & per-dose gross cost metrics, strategy ranking, coverage/timing/infant-$VE_s$ scenarios, deterministic tornado DSA.
  - `05_plots_tables.R`: main figures (`Figure_1`–`Figure_4`) and supplementary figures (`Supplementary_Figure_1`–`7`).
  - `06_demo_synthetic.R`: isolated synthetic smoke-test runner (excluded from model cache signature).
- `scripts/` — Five pipeline stage scripts (`01_prepare_inputs.R`–`05_export_figures.R`) plus the strict whitelist exporter `export_public_release.R`.
- `data/raw_restricted/` — Restricted surveillance and HIS cost workbooks (**never publish**; excluded via `.gitignore` and omitted by `export-public`).
- `data/derived/` — Local aggregate intermediates written by Stage 01 (ignored via `.gitignore` by default; **do not publish externally without explicit approval from the data custodians**).
- `outputs/` — Generated caches (`cache/`), layered tables (`tables/main|supp|audit/`), and figures (`figures/main|supp|audit/`).

---

## 2. Installation & Dependencies

1. **R environment (`>= 4.4.1`)**: restore exact locked package versions from `renv.lock` into the project library:

   ```r
   install.packages("renv") # if not already installed
   renv::activate()         # creates project .Rprofile so R/Rscript loads renv/library
   renv::restore()
   ```

   > **Important (`renv` vs. `--vanilla`):** Do **not** pass `--vanilla` when using the `renv` project library — `Rscript --vanilla` skips `.Rprofile` and falls back to the system R library, so restored packages will not be found. Use `Rscript run.R <stage>` after `renv::activate(); renv::restore()`. Only use `Rscript --vanilla run.R <stage>` if all required packages are already installed in your global/user R library.

   Required CRAN/R packages checked by `run.R`: `openxlsx`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `scales`, `svglite`, `posterior`, `cmdstanr`, `contactdata`, `jsonlite`.

2. **CmdStan (required only for Stage 02 MCMC fitting)**:
   - Install a working C++ toolchain (RTools on Windows) and `cmdstanr::install_cmdstan()`.
   - Verify with `Rscript run.R check`. Note that `check` and `demo` run cleanly even when CmdStan is not configured locally.

---

## 3. Data Access Restrictions & Safe Public Export

The individual-level sentinel surveillance records and hospital encounter cost records originate from the Zhejiang Provincial Center for Disease Control and Prevention (CDC) and participating sentinel/HIS sites under institutional governance agreements and are **not publicly redistributed**.

- **Do NOT upload, zip, or drag-and-drop the entire local `final_code/` folder** into GitHub web UI, Zenodo, or any external repository when `data/raw_restricted/` or `data/derived/` is populated (`.gitignore` protects only `git` commands, not manual uploads).
- Outputs written to `data/derived/` (`surveillance_by_age.csv`, `surveillance_weekly_audit.csv`, `cost_hospital.csv`, `cost_outpatient.csv`, etc.) are treated as **restricted local intermediates by default** until explicit disclosure approval is granted by the data custodians.
- Always generate a clean shareable copy into a **new, non-existent** directory using the whitelist exporter (the exporter intentionally refuses to overwrite an existing non-empty folder to prevent accidental deletion):

  ```powershell
  Rscript run.R export-public ./public_release
  ```

  This copies only code, Stan source, `config/config.R`, `renv.lock`, and documentation, asserts zero `.xlsx`/`.xls`/`.csv`/`.rds` files exist under `public_release/data/`, and writes `data/raw_restricted/README.txt` in place of private workbooks. When uploading to GitHub or Zenodo, upload only the **files and subdirectories inside `public_release/`**.

---

## 4. Required Input Schema (`data/raw_restricted/`)

To reproduce manuscript estimates after obtaining institutional data access, place the following five Excel workbooks inside `data/raw_restricted/`:

| File name | Sheet(s) | Required columns / structure | Expected values & notes |
| :--- | :--- | :--- | :--- |
| `SARI_ILI_data.xlsx` | `Sheet1` | `周次`, `标本来源`, `综合年龄`, `呼吸道合胞病毒通用型` | Integer `YYYYWW` (`202501`–`202552`); sentinel SARI/ILI labels (`国家级/非国家级住院SARI病例监测`, `国家级/非国家级流感样病例监测哨点医院`); non-negative numeric age; test result `阳性`, `阴性`, or missing (missing excluded from denominators). |
| `浙江省人口-年龄数据.xlsx` | `2025_group`, `2025_5yrs`, `2017_group` | Col 1 = age label, Col 2 = population (`*_group`); Col 1 = 16 × 5-yr counts (`2025_5yrs`) | Group labels must match `<1`, `1~4`, `5~19`, `20~64`, `>=65`; strictly positive counts. |
| `年出生死亡率.xlsx` | First sheet | First 5 columns: `Year`, `Pop_10k`, `Birth_Rate`, `Death_Rate`, `Nat_Growth` | Annual numeric vital rates for `2017–2024` (or through `2025`; if `2025` is absent, `2024` rates are carried forward with `2025_group` population). |
| `RSV住院费用.xlsx` | `Sheet1` | `Age_group`, `住院费用` | Non-negative hospitalisation costs tagged to the 5 age groups (`<1`, `1~4`, `5~19`, `20~64`, `>=65`). |
| `RSV门诊费用.xlsx` | `Sheet1` | `Age_group`, `费用` | Non-negative outpatient encounter costs tagged to the 5 age groups. |

---

## 5. Verification, Synthetic Demo, and Execution

Run from the project root directory (add `--vanilla` only if using pre-installed global libraries instead of `renv`):

```powershell
# 1. Check packages, CmdStan status, code/Stan integrity, and raw-input availability
#    (Exits 0 even when restricted inputs are absent.)
Rscript run.R check

# 2. End-to-end synthetic smoke test in an isolated temp directory (no restricted data needed)
Rscript run.R demo

# 3. Export a clean public copy into a non-existent directory (no restricted or derived data)
Rscript run.R export-public ./public_release

# 4. Full reproduction pipeline (requires restricted inputs in data/raw_restricted/ + CmdStan)
Rscript run.R all

# 5. Post-fit simulation, tables, and figures reusing cached fit_bundle.rds
Rscript run.R postfit

# 6. Re-render figures only (does not invalidate upstream model caches)
Rscript run.R figures
```

> **Important disclaimer for `run.R demo`:** `demo` generates synthetic Excel inputs and synthetic posterior draws inside a temporary folder solely to verify that Stages 01–05 execute cleanly end-to-end without missing dependencies or tidy-eval/plotting errors. **A passing `demo` run verifies software executability only and does NOT reproduce the manuscript's epidemiological or economic results.**

To recover an existing 4-chain CmdStan fit without resampling, set `RECOVER_CSV_FILES` to the 4 CSV paths before running stage `fit`:

```r
RECOVER_CSV_FILES <- list.files("../Model_output/chains_1014", pattern = "4b62be\\.csv$", full.names = TRUE)
RUN_STAGES <- "fit"; source("run.R", encoding = "UTF-8")
```

## Notes on Cache Decoupling

`compute_model_signature()` hashes `config/config.R`, `stan/bass_ce_seirs.stan`, `R/01_data_prep.R`–`R/04_metrics_sensitivity.R`, and the 5 input files in `data/raw_restricted/`. Editing `R/05_plots_tables.R`, `R/06_demo_synthetic.R`, or plotting options in `config/config.R` does **not** invalidate upstream calibration or simulation caches.
