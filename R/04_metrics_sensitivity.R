# Module 04: Main PSA, scenario & sensitivity analyses, NNV/economic summaries,
# and automated manuscript results table/markdown assembly.

nnv_summary <- function(data, groups, dose_col, event_col) {
  data |>
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
    dplyr::group_modify(function(df, ...) {
      d <- df[[dose_col]]
      h <- df[[event_col]]
      eligible <- is.finite(d) & d > 0
      positive <- eligible & is.finite(h) & h > 0
      ratio <- q_summary(d[positive] / h[positive])
      data.frame(
        NNV_median                  = ratio[["median"]],
        NNV_lo                      = ratio[["lo"]],
        NNV_hi                      = ratio[["hi"]],
        NNV_valid_draws             = sum(positive),
        Dose_positive_draws         = sum(eligible),
        Nonpositive_effect_draws    = sum(eligible & is.finite(h) & h <= 0),
        Probability_positive_effect = if (sum(eligible)) mean(h[eligible] > 0) else NA_real_,
        Status = if (!any(eligible)) {
          "No intervention: NNV undefined"
        } else if (!any(positive)) {
          "No positive effect: finite NNV undefined"
        } else if (any(eligible & is.finite(h) & h <= 0)) {
          "NNV conditional on positive averted events"
        } else {
          "All draws have positive averted events"
        }
      )
    }) |>
    dplyr::ungroup()
}

rank_perdose <- function(raw) {
  z <- summarise_metrics(raw, c("Analysis", "Scenario"), "PerDose_MedExp_Averted")
  z |>
    dplyr::group_by(dplyr::across(dplyr::all_of("Analysis"))) |>
    dplyr::mutate(
      Rank = if (all(!is.finite(.data[["PerDose_MedExp_Averted_median"]]))) {
        NA_integer_
      } else {
        as.integer(rank(-.data[["PerDose_MedExp_Averted_median"]],
                        ties.method = "min", na.last = "keep"))
      }
    ) |>
    dplyr::ungroup() |>
    dplyr::rename(
      PerDose_Median = "PerDose_MedExp_Averted_median",
      PerDose_Lo     = "PerDose_MedExp_Averted_lo",
      PerDose_Hi     = "PerDose_MedExp_Averted_hi"
    )
}

run_main_psa <- function(fit_bundle, inputs, cfg) {
  draws_df <- fit_bundle$draws
  set.seed(cfg$psa_seed)
  psa_rows <- sample.int(nrow(draws_df), cfg$psa_draws, replace = TRUE)
  peak_median <- stats::median(draws_df$t_peak)
  periods <- cfg$T_burn + seq_len(cfg$T_eval)
  A_groups <- length(cfg$age_groups)

  burden_rows <- weekly_rows <- transmission_rows <- matrix_rows <- dose_rows <- list()
  baseline_cache <- vector("list", length(psa_rows))

  for (i in seq_along(psa_rows)) {
    params_i <- get_psa_params(draws_df, psa_rows[i], inputs, cfg)
    baseline <- simulate_baseline(params_i, cfg$simulation_seed + i, inputs, cfg)
    baseline_cache[[i]] <- baseline

    pop_weekly <- baseline$N_src[, periods, drop = FALSE]
    schedules <- build_scenario_V_list(
      inputs             = inputs,
      cfg                = cfg,
      t_peak_med         = peak_median,
      population_by_week = pop_weekly
    )
    vacc_week <- attr(schedules, "vacc_week")

    weekly_rows[[i]] <- data.frame(
      PSA_draw   = i,
      Week       = rep(seq_len(cfg$T_eval), each = A_groups),
      Age_group  = rep(seq_len(A_groups), cfg$T_eval),
      Age_label  = rep(cfg$age_groups, cfg$T_eval),
      Base_Hosp  = as.vector(baseline$inc_Hosp[, periods]),
      Base_Outp  = as.vector(baseline$inc_Outp[, periods]),
      Population = as.vector(pop_weekly)
    )

    attribution <- transmission_attribution(baseline, periods)
    transmission_rows[[i]] <- data.frame(
      PSA_draw         = i,
      Age_group        = seq_len(A_groups),
      Age_label        = cfg$age_groups,
      Contribution_pct = attribution$source_pct
    )
    matrix_rows[[i]] <- data.frame(
      PSA_draw            = i,
      Source              = rep(seq_len(A_groups), A_groups),
      Source_label        = rep(cfg$age_groups, A_groups),
      Recipient           = rep(seq_len(A_groups), each = A_groups),
      Recipient_label     = rep(cfg$age_groups, each = A_groups),
      Attributed_Infections = as.vector(attribution$counts),
      Contribution_pct    = as.vector(attribution$cell_pct)
    )

    for (sn in c("S0_Baseline", cfg$scenario_names)) {
      z <- analyse_intervention(params_i, baseline, schedules[[sn]], inputs, cfg)
      z$Scenario           <- sn
      z$PSA_draw           <- i
      z$Vaccination_week   <- vacc_week
      z$Requested_Coverage <- if (sn == "S0_Baseline") 0 else cfg$main_coverage
      burden_rows[[length(burden_rows) + 1L]] <- z

      dose_rows[[length(dose_rows) + 1L]] <- data.frame(
        Scenario        = sn,
        PSA_draw        = i,
        Week            = rep(seq_len(cfg$T_eval), each = A_groups),
        Age_group       = rep(seq_len(A_groups), cfg$T_eval),
        Programme_Doses = as.vector(t(schedules[[sn]]))
      )
    }
    if (i %% 10L == 0L) message("Main PSA progress: ", i, "/", length(psa_rows))
  }

  burden              <- dplyr::bind_rows(burden_rows)
  weekly              <- dplyr::bind_rows(weekly_rows)
  transmission        <- dplyr::bind_rows(transmission_rows)
  transmission_matrix <- dplyr::bind_rows(matrix_rows)
  dose_detail         <- dplyr::bind_rows(dose_rows)
  totals              <- totals_from_burden(burden)

  stopifnot(
    all(totals$Averted_Hosp[totals$Scenario == "S0_Baseline"] == 0),
    all(totals$Averted_Outp[totals$Scenario == "S0_Baseline"] == 0)
  )

  list(
    signature           = compute_model_signature(cfg),
    psa_rows            = psa_rows,
    peak_median         = peak_median,
    burden              = burden,
    totals              = totals,
    weekly              = weekly,
    transmission        = transmission,
    transmission_matrix = transmission_matrix,
    dose_detail         = dose_detail,
    baseline_cache      = baseline_cache
  )
}

run_scenarios_and_sensitivity <- function(main_res, fit_bundle, inputs, cfg) {
  draws_df <- fit_bundle$draws
  psa_rows <- main_res$psa_rows
  periods <- cfg$T_burn + seq_len(cfg$T_eval)
  base_consts <- model_constants(cfg)

  sensitivity_rows <- coverage_rows <- infant_ve_s_rows <- list()
  sensitivity_rows[[1L]] <- main_res$totals |>
    dplyr::filter(.data[["Scenario"]] != "S0_Baseline") |>
    dplyr::mutate(Analysis = "Tier1_PSA_main")

  run_variant <- function(tag, coverage = cfg$main_coverage,
                          lead = cfg$main_peak_lead, infant_ve_s = NULL,
                          ve_shift = 0, cost_stat = "Median_Cost") {
    ch <- inputs$hosp_expenses_summary[[cost_stat]]
    co <- inputs$out_expenses_summary[[cost_stat]]
    if (any(!is.finite(c(ch, co)))) stop("Missing unit cost values for statistic: ", cost_stat)

    rows <- list()
    for (i in seq_along(psa_rows)) {
      p <- get_psa_params(draws_df, psa_rows[i], inputs, cfg)
      recompute_base <- FALSE
      if (!is.null(infant_ve_s)) {
        p$VE_s[1L] <- infant_ve_s
        p$VE_o <- compute_conditional_ve(p$VE_s, p$VE_out_total)
        p$VE_h <- compute_conditional_ve(p$VE_s, p$VE_hosp_total)
        recompute_base <- TRUE
      }
      if (ve_shift != 0) {
        targets <- c(1L, 5L)
        p$VE_s[targets]          <- pmin(1, pmax(0, p$VE_s[targets] + ve_shift))
        p$VE_out_total[targets]  <- pmin(1, pmax(0, p$VE_out_total[targets] + ve_shift))
        p$VE_hosp_total[targets] <- pmin(1, pmax(0, p$VE_hosp_total[targets] + ve_shift))
        p$VE_o <- compute_conditional_ve(p$VE_s, p$VE_out_total)
        p$VE_h <- compute_conditional_ve(p$VE_s, p$VE_hosp_total)
        recompute_base <- TRUE
      }
      baseline <- if (recompute_base) {
        simulate_baseline(p, cfg$simulation_seed + i, inputs, cfg)
      } else {
        main_res$baseline_cache[[i]]
      }
      schedules <- build_scenario_V_list(
        inputs             = inputs,
        cfg                = cfg,
        cov_infant         = coverage,
        cov_elderly        = coverage,
        peak_lead          = lead,
        t_peak_med         = main_res$peak_median,
        population_by_week = baseline$N_src[, periods, drop = FALSE]
      )
      for (sn in cfg$scenario_names) {
        z <- analyse_intervention(p, baseline, schedules[[sn]], inputs, cfg, ch, co)
        z$Scenario  <- sn
        z$PSA_draw  <- i
        z$Analysis  <- tag
        z$Coverage  <- coverage
        z$Peak_Lead <- lead
        rows[[length(rows) + 1L]] <- z
      }
    }
    b <- dplyr::bind_rows(rows)
    total <- totals_from_burden(b, c("Analysis", "Scenario", "PSA_draw"))
    list(burden = b, total = total)
  }

  # 1. Coverage gradient (20%, 40%, 60%)
  for (cv in cfg$coverage_grid) {
    tag <- paste0("Tier2_Cov_", round(cv * 100), "pct")
    if (isTRUE(all.equal(cv, cfg$main_coverage))) {
      b <- main_res$burden |>
        dplyr::filter(.data[["Scenario"]] != "S0_Baseline") |>
        dplyr::mutate(Analysis = tag, Coverage = cv, Peak_Lead = cfg$main_peak_lead)
      v <- list(burden = b, total = totals_from_burden(b, c("Analysis", "Scenario", "PSA_draw")))
    } else {
      v <- run_variant(tag, coverage = cv)
    }
    coverage_rows[[length(coverage_rows) + 1L]]       <- v$burden
    sensitivity_rows[[length(sensitivity_rows) + 1L]] <- v$total
    message("Completed coverage scenario: ", cv * 100, "%")
  }

  # 2. Seasonal lead time (2, 4, 6, 8 weeks)
  for (lead in cfg$lead_grid) {
    tag <- paste0("Tier2_Lead_", lead, "w")
    v <- if (lead == cfg$main_peak_lead) {
      list(
        total = main_res$totals |>
          dplyr::filter(.data[["Scenario"]] != "S0_Baseline") |>
          dplyr::mutate(Analysis = tag)
      )
    } else {
      run_variant(tag, lead = lead)
    }
    sensitivity_rows[[length(sensitivity_rows) + 1L]] <- v$total
  }

  # 3. Infant mAb infection-blocking scenarios (0%, 10%, 20%)
  for (ves_inf in cfg$infant_ve_s_grid) {
    tag <- paste0("Tier2_InfantVEs_", round(ves_inf * 100), "pct")
    if (isTRUE(all.equal(ves_inf, base_consts$VE_s[1L]))) {
      b <- main_res$burden |>
        dplyr::filter(.data[["Scenario"]] != "S0_Baseline") |>
        dplyr::mutate(
          Analysis   = tag,
          Coverage   = cfg$main_coverage,
          Peak_Lead  = cfg$main_peak_lead,
          Infant_VEs = ves_inf
        )
      v <- list(burden = b, total = totals_from_burden(b, c("Analysis", "Scenario", "PSA_draw")))
    } else {
      v <- run_variant(tag, infant_ve_s = ves_inf)
      v$burden$Infant_VEs <- ves_inf
    }
    infant_ve_s_rows[[length(infant_ve_s_rows) + 1L]] <- v$burden
    sensitivity_rows[[length(sensitivity_rows) + 1L]]   <- v$total
    message("Completed infant VE_s scenario: ", round(ves_inf * 100), "%")
  }

  # 4. Joint efficacy shift (+/- 10 percentage points)
  for (delta in c(-0.10, 0, 0.10)) {
    tag <- paste0("Tier2_VE_", if (delta < 0) "Low" else if (delta > 0) "High" else "Base")
    v <- if (delta == 0) {
      list(
        total = main_res$totals |>
          dplyr::filter(.data[["Scenario"]] != "S0_Baseline") |>
          dplyr::mutate(Analysis = tag)
      )
    } else {
      run_variant(tag, ve_shift = delta)
    }
    sensitivity_rows[[length(sensitivity_rows) + 1L]] <- v$total
  }

  # 5. Unit cost distributions (Q1, Median, Q3, Mean) reusing main event counts
  for (stat in c("Q1_Cost", "Median_Cost", "Q3_Cost", "Mean_Cost")) {
    tag <- paste0("Tier3_Cost_", sub("_Cost$", "", stat))
    ch_vec <- inputs$hosp_expenses_summary[[stat]]
    co_vec <- inputs$out_expenses_summary[[stat]]
    b <- main_res$burden |>
      dplyr::filter(.data[["Scenario"]] != "S0_Baseline") |>
      dplyr::mutate(
        Averted_Medical_Cost = .data[["Averted_Hosp"]] * ch_vec[.data[["Age_group"]]] +
          .data[["Averted_Outp"]] * co_vec[.data[["Age_group"]]],
        Base_Medical_Cost = .data[["Base_Hosp"]] * ch_vec[.data[["Age_group"]]] +
          .data[["Base_Outp"]] * co_vec[.data[["Age_group"]]],
        Analysis = tag
      )
    sensitivity_rows[[length(sensitivity_rows) + 1L]] <- totals_from_burden(b, c("Analysis", "Scenario", "PSA_draw"))
  }

  raw                <- dplyr::bind_rows(sensitivity_rows)
  coverage_burden    <- dplyr::bind_rows(coverage_rows)
  infant_ve_s_burden <- dplyr::bind_rows(infant_ve_s_rows)
  ranking <- rank_perdose(raw) |>
    dplyr::mutate(
      Category = dplyr::if_else(
        grepl("^(Tier1_PSA_main|Tier2_Cov_|Tier2_Lead_|Tier2_InfantVEs_)", .data[["Analysis"]]),
        "Scenario analysis",
        "Sensitivity analysis"
      )
    )

  # 6. One-way deterministic tornado DSA on S2 total gross medical cost averted
  n_age <- length(cfg$age_groups)
  p_med <- build_params(
    beta_mean = stats::median(draws_df$beta_mean),
    beta_amp  = stats::median(draws_df$beta_amp),
    t_peak    = stats::median(draws_df$t_peak),
    IHR_a     = get_median_vec("IHR_a", draws_df, n_age),
    OAR_a     = get_median_vec("OAR_a", draws_df, n_age),
    inputs    = inputs,
    cfg       = cfg
  )
  dsa_eval <- function(p, ch = inputs$cost_hosp, co = inputs$cost_out) {
    base <- simulate_baseline(p, cfg$simulation_seed, inputs, cfg)
    schedules <- build_scenario_V_list(
      inputs             = inputs,
      cfg                = cfg,
      t_peak_med         = main_res$peak_median,
      population_by_week = base$N_src[, periods, drop = FALSE]
    )
    sum(analyse_intervention(p, base, schedules$S2_InfantCatchup, inputs, cfg, ch, co)$Averted_Medical_Cost)
  }

  dsa_base <- dsa_eval(p_med)
  dsa_rows <- list()
  add_dsa <- function(name, label, family, low_params, high_params) {
    data.frame(
      Parameter = name,
      Label     = label,
      Family    = family,
      Low       = dsa_eval(low_params),
      High      = dsa_eval(high_params),
      Base      = dsa_base
    )
  }

  for (nm in c("beta_mean", "beta_amp", "t_peak")) {
    lo <- hi <- p_med
    lo[[nm]] <- unname(stats::quantile(draws_df[[nm]], 0.025))
    hi[[nm]] <- unname(stats::quantile(draws_df[[nm]], 0.975))
    dsa_rows[[length(dsa_rows) + 1L]] <- add_dsa(nm, nm, "Posterior bounds", lo, hi)
  }
  for (nm in c("IHR_a", "OAR_a")) {
    lo <- hi <- p_med
    cols <- paste0(nm, "[", seq_len(n_age), "]")
    lo[[nm]] <- vapply(draws_df[, cols, drop = FALSE], stats::quantile, numeric(1), probs = 0.025)
    hi[[nm]] <- vapply(draws_df[, cols, drop = FALSE], stats::quantile, numeric(1), probs = 0.975)
    dsa_rows[[length(dsa_rows) + 1L]] <- add_dsa(nm, nm, "Posterior bounds", lo, hi)
  }

  lo <- hi <- p_med
  lo$VE_s[c(1L, 5L)]          <- pmax(0, lo$VE_s[c(1L, 5L)] - 0.10)
  lo$VE_out_total[c(1L, 5L)]  <- pmax(0, lo$VE_out_total[c(1L, 5L)] - 0.10)
  lo$VE_hosp_total[c(1L, 5L)] <- pmax(0, lo$VE_hosp_total[c(1L, 5L)] - 0.10)
  lo$VE_o <- compute_conditional_ve(lo$VE_s, lo$VE_out_total)
  lo$VE_h <- compute_conditional_ve(lo$VE_s, lo$VE_hosp_total)

  hi$VE_s[c(1L, 5L)]          <- pmin(1, hi$VE_s[c(1L, 5L)] + 0.10)
  hi$VE_out_total[c(1L, 5L)]  <- pmin(1, hi$VE_out_total[c(1L, 5L)] + 0.10)
  hi$VE_hosp_total[c(1L, 5L)] <- pmin(1, hi$VE_hosp_total[c(1L, 5L)] + 0.10)
  hi$VE_o <- compute_conditional_ve(hi$VE_s, hi$VE_out_total)
  hi$VE_h <- compute_conditional_ve(hi$VE_s, hi$VE_hosp_total)
  dsa_rows[[length(dsa_rows) + 1L]] <- add_dsa("VE", "Protection efficacy", "Assumption", lo, hi)

  lo <- hi <- p_med
  lo$phi_matrix[5L, 1L] <- lo$phi_matrix[5L, 1L] * 0.75
  hi$phi_matrix[5L, 1L] <- hi$phi_matrix[5L, 1L] * 1.25
  dsa_rows[[length(dsa_rows) + 1L]] <- add_dsa(
    "infant_to_older_contact", "Infant-to-older-adult contact", "Assumption", lo, hi
  )

  dsa_rows[[length(dsa_rows) + 1L]] <- data.frame(
    Parameter = "Unit_cost",
    Label     = "Medical costs (Q1/Q3)",
    Family    = "Empirical",
    Low       = dsa_eval(p_med, inputs$hosp_expenses_summary$Q1_Cost, inputs$out_expenses_summary$Q1_Cost),
    High      = dsa_eval(p_med, inputs$hosp_expenses_summary$Q3_Cost, inputs$out_expenses_summary$Q3_Cost),
    Base      = dsa_base
  )

  dsa <- dplyr::bind_rows(dsa_rows) |>
    dplyr::mutate(Swing = abs(.data[["High"]] - .data[["Low"]])) |>
    dplyr::arrange(dplyr::desc(.data[["Swing"]]))

  list(
    signature          = compute_model_signature(cfg),
    raw                = raw,
    coverage_burden    = coverage_burden,
    infant_ve_s_burden = infant_ve_s_burden,
    ranking            = ranking,
    dsa                = dsa
  )
}

assemble_paper_values <- function(main_res, sens_res, inputs, cfg) {
  metrics <- c(
    "Base_Hosp", "Base_Outp", "Int_Hosp", "Int_Outp",
    "Averted_Hosp", "Averted_Outp", "Pct_Hosp", "Pct_Outp",
    "Base_Medical_Cost", "Averted_Medical_Cost",
    "Programme_Doses_ByAge", "Susceptible_Protection_Entries"
  )
  byage <- summarise_metrics(main_res$burden, c("Scenario", "Age_group", "Age_label"), metrics)
  totals <- summarise_metrics(
    main_res$totals,
    "Scenario",
    c(
      "Base_Hosp", "Base_Outp", "Averted_Hosp", "Averted_Outp",
      "Pct_Hosp", "Pct_Outp", "Base_Medical_Cost", "Averted_Medical_Cost",
      "Programme_Doses", "Susceptible_Protection_Entries", "PerDose_MedExp_Averted"
    )
  )

  baseline_age   <- byage[byage$Scenario == "S0_Baseline", , drop = FALSE]
  baseline_total <- totals[totals$Scenario == "S0_Baseline", , drop = FALSE]

  group_draws <- main_res$burden |>
    dplyr::filter(.data[["Scenario"]] != "S0_Baseline") |>
    dplyr::mutate(
      Group = dplyr::if_else(
        is_target_age(.data[["Scenario"]], .data[["Age_group"]]),
        "Target ages",
        "Non-target ages"
      )
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("Scenario", "PSA_draw", "Group")))) |>
    dplyr::summarise(
      Base_Hosp    = sum(.data[["Base_Hosp"]]),
      Base_Outp    = sum(.data[["Base_Outp"]]),
      Averted_Hosp = sum(.data[["Averted_Hosp"]]),
      Averted_Outp = sum(.data[["Averted_Outp"]]),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      Pct_Hosp = safe_ratio(.data[["Averted_Hosp"]], .data[["Base_Hosp"]]) * 100,
      Pct_Outp = safe_ratio(.data[["Averted_Outp"]], .data[["Base_Outp"]]) * 100
    )

  group_summary <- summarise_metrics(
    group_draws,
    c("Scenario", "Group"),
    c("Base_Hosp", "Base_Outp", "Averted_Hosp", "Averted_Outp", "Pct_Hosp", "Pct_Outp")
  )

  table1_strategies <- totals |>
    dplyr::filter(.data[["Scenario"]] != "S0_Baseline") |>
    dplyr::mutate(
      Strategy = unname(cfg$scenario_label[.data[["Scenario"]]]),
      Coverage = "20%",
      Timing   = dplyr::if_else(
        .data[["Scenario"]] == "S1_InfantRoutine",
        "At birth throughout 52 weeks",
        "Seasonal components start 6 weeks before fitted transmission peak"
      ),
      Cost_Interpretation = "Gross medical costs averted; intervention acquisition costs excluded"
    )

  dose_weekly_summary <- summarise_metrics(
    main_res$dose_detail, c("Scenario", "Week", "Age_group"), "Programme_Doses"
  )
  dose_audit_df <- main_res$burden |>
    dplyr::filter(
      .data[["Scenario"]] != "S0_Baseline",
      is_target_age(.data[["Scenario"]], .data[["Age_group"]])
    ) |>
    dplyr::mutate(
      Protection_Entry_Fraction = safe_ratio(
        .data[["Susceptible_Protection_Entries"]],
        .data[["Programme_Doses_ByAge"]]
      )
    )
  dose_protection_audit <- summarise_metrics(
    dose_audit_df,
    c("Scenario", "Age_label"),
    c("Programme_Doses_ByAge", "Susceptible_Protection_Entries", "Protection_Entry_Fraction")
  )

  nnv_total <- dplyr::bind_rows(
    nnv_summary(main_res$totals, "Scenario", "Programme_Doses", "Averted_Hosp") |>
      dplyr::mutate(Outcome = "Hospitalisation"),
    nnv_summary(main_res$totals, "Scenario", "Programme_Doses", "Averted_Outp") |>
      dplyr::mutate(Outcome = "Outpatient/emergency")
  )

  nnv_age <- dplyr::bind_rows(
    nnv_summary(main_res$burden, c("Scenario", "Age_group", "Age_label"), "Total_Doses", "Averted_Hosp") |>
      dplyr::mutate(Outcome = "Hospitalisation"),
    nnv_summary(main_res$burden, c("Scenario", "Age_group", "Age_label"), "Total_Doses", "Averted_Outp") |>
      dplyr::mutate(Outcome = "Outpatient/emergency")
  ) |>
    dplyr::mutate(Dose_basis = "All programme doses / averted events in the stated age group")

  nnv_target_df <- main_res$burden |>
    dplyr::filter(
      .data[["Scenario"]] %in% c("S1_InfantRoutine", "S2_InfantCatchup", "S3_Elderly"),
      is_target_age(.data[["Scenario"]], .data[["Age_group"]])
    )
  nnv_single_target <- dplyr::bind_rows(
    nnv_summary(nnv_target_df, c("Scenario", "Age_label"), "Programme_Doses_ByAge", "Averted_Hosp") |>
      dplyr::mutate(Outcome = "Hospitalisation"),
    nnv_summary(nnv_target_df, c("Scenario", "Age_label"), "Programme_Doses_ByAge", "Averted_Outp") |>
      dplyr::mutate(Outcome = "Outpatient/emergency")
  )

  transmission_summary <- summarise_metrics(
    main_res$transmission, c("Age_group", "Age_label"), "Contribution_pct"
  )
  transmission_matrix_summary <- summarise_metrics(
    main_res$transmission_matrix,
    c("Source", "Source_label", "Recipient", "Recipient_label"),
    c("Attributed_Infections", "Contribution_pct")
  )

  coverage_totals <- sens_res$raw[grepl("^Tier2_Cov_", sens_res$raw$Analysis), , drop = FALSE]
  coverage_summary <- summarise_metrics(
    coverage_totals,
    c("Analysis", "Scenario"),
    c(
      "Base_Hosp", "Base_Outp", "Averted_Hosp", "Averted_Outp",
      "Pct_Hosp", "Pct_Outp", "Averted_Medical_Cost",
      "Programme_Doses", "PerDose_MedExp_Averted"
    )
  )
  coverage_summary$Coverage <- as.numeric(sub("pct$", "", sub("^Tier2_Cov_", "", coverage_summary$Analysis))) / 100

  coverage_byage <- summarise_metrics(
    sens_res$coverage_burden,
    c("Analysis", "Scenario", "Age_group", "Age_label", "Coverage"),
    c("Averted_Hosp", "Averted_Outp", "Pct_Hosp", "Pct_Outp",
      "Programme_Doses_ByAge", "Susceptible_Protection_Entries")
  )
  nnv_cov <- dplyr::bind_rows(
    nnv_summary(coverage_totals, c("Analysis", "Scenario"), "Programme_Doses", "Averted_Hosp") |>
      dplyr::mutate(Outcome = "Hospitalisation"),
    nnv_summary(coverage_totals, c("Analysis", "Scenario"), "Programme_Doses", "Averted_Outp") |>
      dplyr::mutate(Outcome = "Outpatient/emergency")
  )

  infant_ve_s_totals <- sens_res$raw[grepl("^Tier2_InfantVEs_", sens_res$raw$Analysis), , drop = FALSE]
  infant_ve_s_summary <- summarise_metrics(
    infant_ve_s_totals,
    c("Analysis", "Scenario"),
    c(
      "Base_Hosp", "Base_Outp", "Averted_Hosp", "Averted_Outp",
      "Pct_Hosp", "Pct_Outp", "Averted_Medical_Cost",
      "Programme_Doses", "PerDose_MedExp_Averted"
    )
  )
  infant_ve_s_summary$Infant_VEs <- as.numeric(
    sub("pct$", "", sub("^Tier2_InfantVEs_", "", infant_ve_s_summary$Analysis))
  ) / 100

  infant_ve_s_byage <- summarise_metrics(
    sens_res$infant_ve_s_burden,
    c("Analysis", "Scenario", "Age_group", "Age_label", "Infant_VEs"),
    c("Averted_Hosp", "Averted_Outp", "Pct_Hosp", "Pct_Outp",
      "Programme_Doses_ByAge", "Susceptible_Protection_Entries")
  )

  paper_values <- list(
    main_byage                  = byage,
    main_total                  = totals,
    baseline_age                = baseline_age,
    baseline_total              = baseline_total,
    target_nontarget            = group_summary,
    table1_strategies           = table1_strategies,
    coverage_total              = coverage_summary,
    coverage_byage              = coverage_byage,
    infant_ve_s_total           = infant_ve_s_summary,
    infant_ve_s_byage           = infant_ve_s_byage,
    nnv_total                   = nnv_total,
    nnv_byage                   = nnv_age,
    nnv_single_target           = nnv_single_target,
    nnv_coverage                = nnv_cov,
    transmission_summary        = transmission_summary,
    transmission_matrix_summary = transmission_matrix_summary,
    dose_weekly_summary         = dose_weekly_summary,
    dose_protection_audit       = dose_protection_audit,
    ranking                     = sens_res$ranking,
    dsa                         = sens_res$dsa,
    observed_byage              = inputs$surveillance_summary,
    test_result_audit           = inputs$test_result_audit
  )

  list(
    signature = compute_model_signature(cfg),
    values    = paper_values
  )
}

build_manuscript_results_md <- function(paper_bundle, inputs, cfg) {
  pv <- paper_bundle$values
  baseline_total <- pv$baseline_total
  totals <- pv$main_total

  fmt <- function(m, lo, hi, digits = 0L) {
    paste0(
      formatC(m, format = "f", digits = digits, big.mark = ","),
      " (95% simulation interval ",
      formatC(lo, format = "f", digits = digits, big.mark = ","), "-",
      formatC(hi, format = "f", digits = digits, big.mark = ","), ")"
    )
  }

  lines <- c(
    "# Results generated from the current analysis",
    "",
    "Use these numbers only after checking model diagnostics and assumptions.",
    paste0(
      "Over 52 weeks, the no-intervention counterfactual projected ",
      fmt(baseline_total$Base_Hosp_median, baseline_total$Base_Hosp_lo, baseline_total$Base_Hosp_hi),
      " hospitalisations and ",
      fmt(baseline_total$Base_Outp_median, baseline_total$Base_Outp_lo, baseline_total$Base_Outp_hi),
      " outpatient/emergency visits."
    ),
    "",
    "## Strategy effects"
  )

  for (sn in cfg$scenario_names) {
    z <- totals[totals$Scenario == sn, , drop = FALSE]
    lines <- c(
      lines,
      paste0(
        cfg$scenario_label[sn], " averted ",
        fmt(z$Averted_Hosp_median, z$Averted_Hosp_lo, z$Averted_Hosp_hi),
        " hospitalisations and ",
        fmt(z$Averted_Outp_median, z$Averted_Outp_lo, z$Averted_Outp_hi),
        " outpatient/emergency visits. Gross medical costs averted per scheduled programme dose were CNY ",
        fmt(z$PerDose_MedExp_Averted_median, z$PerDose_MedExp_Averted_lo, z$PerDose_MedExp_Averted_hi, 1L), "."
      )
    )
  }

  c(
    lines,
    "",
    "## Interpretation constraints",
    "- Target-age reductions combine direct and indirect effects; recipient-specific direct effects were not separately identified.",
    "- Programme doses assume the planned schedule is fully administered. Susceptible protection-chain entries are reported separately.",
    "- NNV is doses per averted event, not a mixed sum of hospital and outpatient events. Undefined values at 0% coverage are retained as NA.",
    "- Costs are gross direct medical costs averted, excluding intervention acquisition and delivery costs; these results do not establish net cost-effectiveness.",
    if (isTRUE(inputs$has_negative_tests)) {
      paste0(
        "- Sheet1 includes positive and negative results. Sample positivity uses valid positive/negative results only; ",
        inputs$missing_result_count,
        " records with missing results were excluded from positive counts and testing denominators. Complete testing coverage is unverified; these rates are not population infection rates."
      )
    } else {
      "- Sheet1 contains positive records only. Testing denominators and positivity rates cannot be calculated."
    },
    "- The analysis uses the 2025 series to describe within-year activity. Cross-year differences in onset, season length and peak height have not been evaluated.",
    "- Baseline burden is a modelled 2025 no-intervention counterfactual, not the total observed provincial hospital activity.",
    "- Read the coverage tables and NNV status fields before interpreting high-coverage or nonpositive-effect draws."
  )
}
