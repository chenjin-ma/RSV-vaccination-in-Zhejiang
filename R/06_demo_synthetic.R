# Module 06: Self-contained synthetic smoke-test demo (excluded from model cache signature).
# Verifies end-to-end executability of Stages 01-05 without restricted surveillance/cost inputs.
# IMPORTANT: Passing this demo checks software wiring only and DOES NOT reproduce manuscript numbers.

build_synthetic_raw_inputs <- function(cfg, seed = 9901L) {
  set.seed(seed)
  dir.create(cfg$paths$raw_dir, recursive = TRUE, showWarnings = FALSE)

  age_groups <- cfg$age_groups
  time_codes <- cfg$evaluation_year * 100L + seq_len(cfg$T_eval)
  sources_in <- c("国家级住院SARI病例监测", "非国家级住院SARI病例监测")
  sources_out <- c("国家级流感样病例监测哨点医院", "非国家级流感样病例监测哨点医院")

  # 1. Synthetic SARI/ILI surveillance sheet (52 evaluation weeks x 5 age bands, plus NA audit rows)
  age_samples <- c(0.4, 2.5, 11.0, 42.0, 73.0)
  n_records <- 1560L
  wk_idx <- rep(seq_len(cfg$T_eval), length.out = n_records)
  seasonal_prob <- 0.08 + 0.14 * 0.5 * (1 + cos(2 * pi * (wk_idx - 44) / 52))
  is_inpatient <- rep(c(TRUE, FALSE), length.out = n_records)
  pos_draw <- stats::rbinom(n_records, size = 1L, prob = pmin(0.45, seasonal_prob))
  result_vec <- ifelse(pos_draw == 1L, "阳性", "阴性")
  result_vec[sample.int(n_records, 18L)] <- NA_character_

  surv_df <- data.frame(
    `周次` = time_codes[wk_idx],
    `标本来源` = ifelse(
      is_inpatient,
      sample(sources_in, n_records, replace = TRUE),
      sample(sources_out, n_records, replace = TRUE)
    ),
    `综合年龄` = age_samples[rep(seq_along(age_groups), length.out = n_records)],
    `呼吸道合胞病毒通用型` = result_vec,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  openxlsx::write.xlsx(
    list(Sheet1 = surv_df),
    cfg$paths$surveillance_file,
    overwrite = TRUE
  )

  # 2. Synthetic Zhejiang-scale age-structured population workbook (three required sheets)
  pop_2025_vec <- c(410000, 1850000, 9200000, 43500000, 10800000)
  pop_2017_vec <- round(pop_2025_vec * 0.94)
  pop_5yr_vec <- c(
    2260000, 2950000, 3100000, 3150000,
    4100000, 4600000, 5200000, 5300000,
    4800000, 4700000, 5100000, 4900000,
    4800000, 4100000, 3200000, 3500000
  )
  openxlsx::write.xlsx(
    list(
      `2025_group` = data.frame(Age_group = age_groups, Population = pop_2025_vec, stringsAsFactors = FALSE),
      `2025_5yrs`  = data.frame(Population = pop_5yr_vec),
      `2017_group` = data.frame(Age_group = age_groups, Population = pop_2017_vec, stringsAsFactors = FALSE)
    ),
    cfg$paths$population_file,
    overwrite = TRUE
  )

  # 3. Synthetic vital rates (2017-2024; 2025 intentionally omitted to exercise 2024->2025 carry-forward)
  yrs <- 2017:2024
  pop10k <- seq(6150, 6670, length.out = length(yrs))
  brate  <- seq(10.5, 6.2, length.out = length(yrs))
  drate  <- seq(6.1, 6.6, length.out = length(yrs))
  bd_df <- data.frame(
    Year       = yrs,
    Pop_10k    = round(pop10k, 1),
    Birth_Rate = round(brate, 2),
    Death_Rate = round(drate, 2),
    Nat_Growth = round(brate - drate, 2)
  )
  openxlsx::write.xlsx(bd_df, cfg$paths$birth_death_file, overwrite = TRUE)

  # 4 & 5. Synthetic hospitalisation and outpatient encounter costs across all 5 age bands
  hosp_medians <- c(6200, 5400, 4900, 7800, 12500)
  out_medians  <- c(320, 290, 260, 350, 480)
  hosp_df <- do.call(rbind, lapply(seq_along(age_groups), function(i) {
    data.frame(
      Age_group = rep(age_groups[i], 25L),
      `住院费用` = round(hosp_medians[i] * stats::rlnorm(25L, 0, 0.25), 2),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }))
  out_df <- do.call(rbind, lapply(seq_along(age_groups), function(i) {
    data.frame(
      Age_group = rep(age_groups[i], 25L),
      `费用`    = round(out_medians[i] * stats::rlnorm(25L, 0, 0.25), 2),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }))
  openxlsx::write.xlsx(list(Sheet1 = hosp_df), cfg$paths$cost_hosp_file, overwrite = TRUE)
  openxlsx::write.xlsx(list(Sheet1 = out_df),  cfg$paths$cost_out_file,  overwrite = TRUE)
  invisible(TRUE)
}

build_synthetic_fit_bundle <- function(inputs, cfg, seed = 9902L) {
  set.seed(seed)
  n_chains <- 2L
  n_iter   <- 10L
  n_draws  <- n_chains * n_iter
  A_groups <- length(cfg$age_groups)
  total_weeks <- cfg$T_burn + cfg$T_eval

  jit <- function(center, sd_val) {
    pmax(1e-5, center + stats::rnorm(n_draws, 0, sd_val))
  }

  ihr_centers <- c(0.020, 0.015, 0.0008, 0.0008, 0.0035)
  oar_centers <- c(0.30, 0.22, 0.10, 0.07, 0.10)
  rho_in_c    <- c(0.004, 0.016, 0.004, 0.003, 0.002)
  rho_out_c   <- c(0.0013, 0.0015, 0.0003, 0.0006, 0.0009)

  draws_df <- data.frame(
    .chain     = rep(seq_len(n_chains), each = n_iter),
    .iteration = rep(seq_len(n_iter), times = n_chains),
    .draw      = seq_len(n_draws),
    beta_mean  = pmin(0.095, pmax(0.025, jit(0.044, 0.002))),
    beta_amp   = pmin(0.39,  pmax(0.11,  jit(0.24,  0.02))),
    t_peak     = pmin(49.0,  pmax(38.5,  jit(43.0,  0.5))),
    phi_in     = jit(4.2, 0.4),
    phi_out    = jit(4.5, 0.4),
    check.names = FALSE
  )
  for (a in seq_len(A_groups)) {
    draws_df[[paste0("IHR_a[", a, "]")]]   <- pmin(0.95, jit(ihr_centers[a], ihr_centers[a] * 0.08))
    draws_df[[paste0("OAR_a[", a, "]")]]   <- pmin(0.95, jit(oar_centers[a], oar_centers[a] * 0.08))
    draws_df[[paste0("rho_in[", a, "]")]]  <- pmin(0.95, jit(rho_in_c[a],    rho_in_c[a] * 0.08))
    draws_df[[paste0("rho_out[", a, "]")]] <- pmin(0.95, jit(rho_out_c[a],   rho_out_c[a] * 0.08))
  }

  build_week_age_mat <- function(prefix, base_mat) {
    cols <- character(cfg$T_eval * A_groups)
    vals <- matrix(0, nrow = n_draws, ncol = length(cols))
    idx <- 0L
    for (a in seq_len(A_groups)) {
      for (w in seq_len(cfg$T_eval)) {
        idx <- idx + 1L
        cols[idx] <- paste0(prefix, "[", w, ",", a, "]")
        vals[, idx] <- pmax(0.2, base_mat[w, a] + 0.5 + stats::rnorm(n_draws, 0, 0.25))
      }
    }
    colnames(vals) <- cols
    vals
  }

  build_trace_mat <- function(prefix, base_prop) {
    cols <- character(total_weeks * A_groups)
    vals <- matrix(0, nrow = n_draws, ncol = length(cols))
    idx <- 0L
    for (a in seq_len(A_groups)) {
      for (t in seq_len(total_weeks)) {
        idx <- idx + 1L
        cols[idx] <- paste0(prefix, "[", t, ",", a, "]")
        vals[, idx] <- pmax(0, pmin(1, base_prop + stats::rnorm(n_draws, 0, 0.005)))
      }
    }
    colnames(vals) <- cols
    vals
  }

  predictions <- list(
    mu_hosp       = build_week_age_mat("mu_hosp",       inputs$obs_in_data),
    mu_out        = build_week_age_mat("mu_out",        inputs$obs_out_data),
    pred_obs_hosp = build_week_age_mat("pred_obs_hosp", inputs$obs_in_data),
    pred_obs_out  = build_week_age_mat("pred_obs_out",  inputs$obs_out_data),
    S_trace       = build_trace_mat("S_trace", 0.55),
    E_trace       = build_trace_mat("E_trace", 0.02),
    I_trace       = build_trace_mat("I_trace", 0.03),
    H_trace       = build_trace_mat("H_trace", 0.01),
    R_trace       = build_trace_mat("R_trace", 0.39)
  )

  param_vars <- c(
    "beta_mean", "beta_amp", "t_peak",
    paste0("IHR_a[", seq_len(A_groups), "]"),
    paste0("OAR_a[", seq_len(A_groups), "]"),
    "phi_in", "phi_out",
    paste0("rho_in[", seq_len(A_groups), "]"),
    paste0("rho_out[", seq_len(A_groups), "]")
  )
  diagnostics <- data.frame(
    variable = param_vars,
    rhat     = rep(1.00, length(param_vars)),
    ess_bulk = rep(1000, length(param_vars)),
    ess_tail = rep(1000, length(param_vars)),
    stringsAsFactors = FALSE
  )
  sampler_diagnostics <- data.frame(
    chain             = seq_len(n_chains),
    num_divergent     = rep(0L, n_chains),
    num_max_treedepth = rep(0L, n_chains)
  )

  list(
    signature           = compute_model_signature(cfg),
    stan_source_md5     = unname(tools::md5sum(cfg$paths$stan_file)),
    stan_data           = build_stan_data(inputs, cfg),
    draws               = draws_df,
    predictions         = predictions,
    diagnostics         = diagnostics,
    sampler_diagnostics = sampler_diagnostics,
    csv_files           = character(0),
    mode                = "synthetic_demo",
    fitted_at           = as.character(Sys.time())
  )
}

run_synthetic_demo <- function(keep_dir = FALSE) {
  message("==================================================================")
  message("[demo] SYNTHETIC SMOKE TEST (isolated temp dir; non-reproductive)")
  message("[demo] Verifies code execution across Stages 01-05 without")
  message("[demo] restricted data. Passing DOES NOT reproduce paper numbers.")
  message("==================================================================")

  check_required_packages()
  src_root <- getwd()
  tmp_dir <- tempfile("bassce_demo_")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  if (!isTRUE(keep_dir)) {
    on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)
  }

  # Mirror code & Stan source into temp root so compute_model_signature(demo_cfg) runs verbatim
  copy_rel <- c(
    file.path("config", "config.R"),
    file.path("stan", "bass_ce_seirs.stan"),
    file.path("R", c("01_data_prep.R", "02_stan_fit.R", "03_seirs_sim.R", "04_metrics_sensitivity.R", "05_plots_tables.R"))
  )
  for (rel in copy_rel) {
    dst <- file.path(tmp_dir, rel)
    dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
    ok <- file.copy(file.path(src_root, rel), dst, overwrite = TRUE)
    if (!ok) stop("[demo] Failed to stage ", rel)
  }

  demo_cfg <- load_config(root_dir = tmp_dir)
  demo_cfg$psa_draws <- 4L
  ensure_project_dirs(demo_cfg)

  message("[demo] Step 1/5: Generating synthetic Excel inputs & running Stage 01...")
  build_synthetic_raw_inputs(demo_cfg)
  inputs <- prepare_all_inputs(demo_cfg, export_derived = TRUE)
  saveRDS(inputs, file.path(demo_cfg$paths$cache_dir, "inputs.rds"))

  message("[demo] Step 2/5: Validating Stan data assembly & diagnostic plots...")
  stan_path_ok <- !is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(...) NULL))
  if (stan_path_ok) {
    syn_ok <- tryCatch({
      cmdstanr::cmdstan_model(demo_cfg$paths$stan_file, compile = FALSE)$check_syntax()
      TRUE
    }, error = function(e) {
      message("[demo] Stan syntax check note: ", conditionMessage(e))
      FALSE
    })
    if (isTRUE(syn_ok)) message("[demo] Stan syntax check via CmdStan: PASS")
  } else {
    message("[demo] CmdStan not configured locally; skipping Stan syntax check.")
  }

  fit_bundle    <- build_synthetic_fit_bundle(inputs, demo_cfg)
  saveRDS(fit_bundle, file.path(demo_cfg$paths$cache_dir, "fit_bundle.rds"))
  residuals_df  <- compute_predictive_residuals(fit_bundle, inputs, demo_cfg)
  prior_post_df <- compute_prior_posterior_densities(fit_bundle)
  burnin_df     <- compute_burnin_state_summary(fit_bundle, demo_cfg)
  plot_supp_fig1_trace(fit_bundle, demo_cfg)
  plot_supp_fig2_prior_post(prior_post_df, demo_cfg)
  plot_supp_fig3_residuals(residuals_df, demo_cfg)
  plot_supp_fig4_burnin(burnin_df, demo_cfg)

  message("[demo] Step 3/5: Running synthetic 4-draw PSA, sensitivity scenarios, & DSA...")
  main_res     <- run_main_psa(fit_bundle, inputs, demo_cfg)
  sens_res     <- run_scenarios_and_sensitivity(main_res, fit_bundle, inputs, demo_cfg)
  paper_bundle <- assemble_paper_values(main_res, sens_res, inputs, demo_cfg)

  message("[demo] Step 4/5: Exporting synthetic summary tables & markdown...")
  pv <- paper_bundle$values
  save_xlsx_to(pv, demo_cfg$paths$tables_main, "paper_values.xlsx")
  md_lines <- build_manuscript_results_md(paper_bundle, inputs, demo_cfg)
  writeLines(enc2utf8(md_lines), file.path(demo_cfg$paths$tables_main, "manuscript_results.md"), useBytes = TRUE)

  message("[demo] Step 5/5: Rendering Main Figures 1-4 & Supplementary Figures 5-7...")
  plot_main_fig1_calibration(fit_bundle, main_res, inputs, demo_cfg)
  three_group_draws <- build_three_group_draws(main_res)
  plot_main_fig2_burden(three_group_draws, demo_cfg)
  plot_main_fig3_nnv(three_group_draws, demo_cfg)
  plot_main_fig4_economic_sensitivity(paper_bundle, demo_cfg)
  plot_supp_results_figures(paper_bundle, main_res, demo_cfg)

  expected_outputs <- c(
    file.path(demo_cfg$paths$tables_main, "paper_values.xlsx"),
    file.path(demo_cfg$paths$tables_main, "manuscript_results.md"),
    file.path(demo_cfg$paths$figs_main, paste0("Figure_", 1:4, ".svg")),
    file.path(demo_cfg$paths$figs_supp, paste0("Supplementary_Figure_", 1:7, ".svg"))
  )
  missing_out <- expected_outputs[!file.exists(expected_outputs)]
  if (length(missing_out)) {
    stop("[demo] Missing expected synthetic outputs: ", paste(missing_out, collapse = ", "))
  }

  message("==================================================================")
  message("[demo] PASS: All 5 stages completed cleanly on synthetic data.")
  message("[demo] Verified 11 SVG figures + tables + markdown generated without error.")
  message("[demo] REMINDER: Synthetic smoke test ONLY - NOT a reproduction of")
  message("[demo] manuscript estimates (which require full Stan MCMC + real data).")
  if (isTRUE(keep_dir)) message("[demo] Kept temp outputs at: ", tmp_dir)
  message("==================================================================")
  invisible(TRUE)
}
