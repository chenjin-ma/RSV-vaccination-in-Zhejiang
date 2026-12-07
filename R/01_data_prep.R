# Module 01: Data preparation, validation, summary helpers, and model cache signatures.

safe_ratio <- function(numerator, denominator) {
  out <- rep(NA_real_, length(numerator))
  ok <- is.finite(numerator) & is.finite(denominator) & denominator > 0
  out[ok] <- numerator[ok] / denominator[ok]
  out
}

q_summary <- function(x) {
  vals <- x[is.finite(x)]
  if (!length(vals)) {
    return(c(median = NA_real_, lo = NA_real_, hi = NA_real_))
  }
  c(
    median = stats::median(vals),
    lo     = unname(stats::quantile(vals, 0.025)),
    hi     = unname(stats::quantile(vals, 0.975))
  )
}

summarise_metrics <- function(data, groups, metrics) {
  data |>
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(metrics),
        list(
          median = function(x) q_summary(x)[["median"]],
          lo     = function(x) q_summary(x)[["lo"]],
          hi     = function(x) q_summary(x)[["hi"]]
        ),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    )
}

save_xlsx_to <- function(x, out_dir, name) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(out_dir, name)
  openxlsx::write.xlsx(x, path, overwrite = TRUE, keepNA = TRUE)
  invisible(path)
}

check_raw_inputs_status <- function(cfg) {
  raw_files <- c(
    surveillance = cfg$paths$surveillance_file,
    population   = cfg$paths$population_file,
    birth_death  = cfg$paths$birth_death_file,
    cost_hosp    = cfg$paths$cost_hosp_file,
    cost_out     = cfg$paths$cost_out_file
  )
  exists_flag <- file.exists(unname(raw_files))
  list(
    all_present = all(exists_flag),
    present     = raw_files[exists_flag],
    missing     = raw_files[!exists_flag],
    files       = raw_files
  )
}

compute_code_signature <- function(cfg) {
  r_core <- file.path(
    cfg$root_dir, "R",
    c("01_data_prep.R", "02_stan_fit.R", "03_seirs_sim.R", "04_metrics_sensitivity.R")
  )
  files <- sort(unique(c(
    file.path(cfg$root_dir, "config", "config.R"),
    cfg$paths$stan_file,
    r_core
  )))
  if (any(!file.exists(files))) {
    stop("Missing required model/code file(s): ", paste(files[!file.exists(files)], collapse = ", "))
  }
  list(
    version = cfg$schema_version,
    hashes  = unname(tools::md5sum(files)),
    files   = files
  )
}

compute_model_signature <- function(cfg) {
  # Model signature covers configuration, Stan source, core R modules 01-04,
  # and the 5 raw input files. Plotting/table/demo scripts are intentionally
  # excluded so visual/formatting revisions never invalidate model caches.
  r_core <- file.path(
    cfg$root_dir, "R",
    c("01_data_prep.R", "02_stan_fit.R", "03_seirs_sim.R", "04_metrics_sensitivity.R")
  )
  files <- c(
    file.path(cfg$root_dir, "config", "config.R"),
    cfg$paths$stan_file,
    r_core,
    cfg$paths$surveillance_file,
    cfg$paths$population_file,
    cfg$paths$birth_death_file,
    cfg$paths$cost_hosp_file,
    cfg$paths$cost_out_file
  )
  files <- sort(unique(files))
  if (any(!file.exists(files))) {
    stop("Missing required model/input file(s): ", paste(files[!file.exists(files)], collapse = ", "))
  }
  list(
    version = cfg$schema_version,
    hashes  = unname(tools::md5sum(files)),
    files   = files
  )
}

assert_cache_signature <- function(bundle, cfg, label = "cache") {
  if (!identical(bundle$signature, compute_model_signature(cfg))) {
    stop(
      label, " signature does not match current config/Stan/inputs/core R code. ",
      "Re-run upstream stage(s) via run.R."
    )
  }
  invisible(bundle)
}

load_cache_bundle <- function(path, cfg, label = basename(path), verify_signature = TRUE) {
  if (!file.exists(path)) {
    stop("Missing cache file (", label, "): ", path)
  }
  b <- readRDS(path)
  if (verify_signature) {
    assert_cache_signature(b, cfg, label = label)
  }
  b
}

prepare_surveillance_data <- function(cfg) {
  raw_df <- openxlsx::read.xlsx(cfg$paths$surveillance_file, sheet = cfg$surveillance_sheet)
  required_columns <- c("周次", "标本来源", "综合年龄", "呼吸道合胞病毒通用型")
  if (!all(required_columns %in% names(raw_df))) {
    stop("Surveillance Sheet1 is missing required columns.")
  }

  raw_df[["周次"]] <- suppressWarnings(as.integer(raw_df[["周次"]]))
  raw_df[["综合年龄"]] <- suppressWarnings(as.numeric(raw_df[["综合年龄"]]))
  raw_df[["呼吸道合胞病毒通用型"]] <- trimws(as.character(raw_df[["呼吸道合胞病毒通用型"]]))

  age_groups <- cfg$age_groups
  A_groups <- length(age_groups)
  time_labels <- cfg$evaluation_year * 100L + seq_len(cfg$T_eval)

  sources_out <- c("国家级流感样病例监测哨点医院", "非国家级流感样病例监测哨点医院")
  sources_in  <- c("国家级住院SARI病例监测", "非国家级住院SARI病例监测")

  surv <- raw_df[raw_df[["周次"]] %in% time_labels, , drop = FALSE]
  if (!nrow(surv)) {
    stop("No observation records found for evaluation year ", cfg$evaluation_year, ".")
  }
  if (any(!is.finite(surv[["综合年龄"]]) | surv[["综合年龄"]] < 0)) {
    stop("Missing or negative age values detected in surveillance data.")
  }
  if (any(!surv[["标本来源"]] %in% c(sources_in, sources_out))) {
    stop("Unrecognised specimen source values detected; cannot silently discard.")
  }

  test_result <- surv[["呼吸道合胞病毒通用型"]]
  missing_result <- is.na(test_result) | test_result == ""
  unknown_result <- !missing_result & !test_result %in% c("阳性", "阴性")
  if (any(unknown_result)) {
    unknown_counts <- table(test_result[unknown_result])
    stop(
      "Unrecognised non-empty test results in Sheet1: ",
      paste(names(unknown_counts), as.integer(unknown_counts), sep = " x ", collapse = "; ")
    )
  }

  surv$Age_group <- as.integer(cut(surv[["综合年龄"]], cfg$age_breaks, right = FALSE))
  surv$Week      <- match(surv[["周次"]], time_labels)
  surv$Setting   <- ifelse(surv[["标本来源"]] %in% sources_in, "Hospitalisation", "Outpatient/emergency")
  surv$Positive  <- ifelse(missing_result, NA_integer_, as.integer(test_result == "阳性"))

  test_result_audit <- surv |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("Week", "Age_group", "Setting")))) |>
    dplyr::summarise(
      Listed_Records       = dplyr::n(),
      Positive_Count       = sum(.data[["Positive"]] == 1L, na.rm = TRUE),
      Negative_Count       = sum(.data[["Positive"]] == 0L, na.rm = TRUE),
      Missing_Result_Count = sum(is.na(.data[["Positive"]])),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      Age_label             = age_groups[.data[["Age_group"]]],
      Week_Code             = time_labels[.data[["Week"]]],
      Missing_Result_Policy = "Exclude from positive counts and valid-result testing denominators; never impute negative"
    )

  missing_count <- sum(missing_result)
  if (missing_count > 0L) {
    warning(
      sprintf(
        "Evaluation year has %d missing test results in Sheet1; excluded from positives and denominators (not treated as negative).",
        missing_count
      ),
      call. = FALSE
    )
  }

  valid_surv <- surv[!is.na(surv$Positive), , drop = FALSE]
  if (!nrow(valid_surv)) {
    stop("No valid (non-missing) surveillance records in evaluation year.")
  }

  pos_by_cell <- valid_surv |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("Week", "Age_group", "Setting")))) |>
    dplyr::summarise(Positive_Count = sum(.data[["Positive"]]), .groups = "drop")

  observed <- tidyr::expand_grid(
    Week      = seq_len(cfg$T_eval),
    Age_group = seq_len(A_groups),
    Setting   = c("Hospitalisation", "Outpatient/emergency")
  ) |>
    dplyr::left_join(pos_by_cell, by = c("Week", "Age_group", "Setting")) |>
    dplyr::mutate(
      Positive_Count = tidyr::replace_na(.data[["Positive_Count"]], 0L),
      Age_label      = age_groups[.data[["Age_group"]]]
    )

  obs_in_data <- obs_out_data <- matrix(0L, cfg$T_eval, A_groups)
  for (a in seq_len(A_groups)) {
    in_sub <- observed[observed$Age_group == a & observed$Setting == "Hospitalisation", ]
    in_sub <- in_sub[order(in_sub$Week), ]
    obs_in_data[, a] <- in_sub$Positive_Count

    out_sub <- observed[observed$Age_group == a & observed$Setting == "Outpatient/emergency", ]
    out_sub <- out_sub[order(out_sub$Week), ]
    obs_out_data[, a] <- out_sub$Positive_Count
  }
  colnames(obs_in_data) <- colnames(obs_out_data) <- age_groups
  rownames(obs_in_data) <- rownames(obs_out_data) <- time_labels

  has_negative_tests <- any(valid_surv$Positive == 0L)
  surveillance_summary <- surv |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("Age_group", "Setting")))) |>
    dplyr::summarise(
      Positive_Count       = sum(.data[["Positive"]] == 1L, na.rm = TRUE),
      Listed_Records       = dplyr::n(),
      Negative_Count       = sum(.data[["Positive"]] == 0L, na.rm = TRUE),
      Missing_Result_Count = sum(is.na(.data[["Positive"]])),
      Valid_Result_Count   = sum(!is.na(.data[["Positive"]])),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      Age_label = age_groups[.data[["Age_group"]]],
      Tested_Count = if (has_negative_tests) .data[["Valid_Result_Count"]] else NA_integer_,
      Positivity = if (has_negative_tests) {
        safe_ratio(.data[["Positive_Count"]], .data[["Valid_Result_Count"]])
      } else {
        NA_real_
      },
      Denominator_Status = if (has_negative_tests) {
        "Sheet1 valid results only; missing results excluded; complete testing coverage unverified"
      } else {
        "Unavailable: Sheet1 contains positive cases only"
      }
    )

  observed_seasonality <- observed |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("Week", "Setting")))) |>
    dplyr::summarise(Positive_Count = sum(.data[["Positive_Count"]]), .groups = "drop")

  observed_peak <- observed_seasonality |>
    dplyr::group_by(dplyr::across(dplyr::all_of("Setting"))) |>
    dplyr::filter(.data[["Positive_Count"]] == max(.data[["Positive_Count"]])) |>
    dplyr::ungroup() |>
    dplyr::mutate(Interpretation = "Within-2025 observed peak; not a cross-year comparison")

  list(
    obs_in_data          = obs_in_data,
    obs_out_data         = obs_out_data,
    observed             = observed,
    test_result_audit    = test_result_audit,
    surveillance_summary = surveillance_summary,
    observed_seasonality = observed_seasonality,
    observed_peak        = observed_peak,
    has_negative_tests   = has_negative_tests,
    missing_result_count = missing_count
  )
}

prepare_population_and_contacts <- function(cfg) {
  age_groups <- cfg$age_groups
  A_groups <- length(age_groups)

  pop_2025_grp <- openxlsx::read.xlsx(cfg$paths$population_file, sheet = "2025_group")
  pop_2025_5yr <- openxlsx::read.xlsx(cfg$paths$population_file, sheet = "2025_5yrs")
  pop_2017_grp <- openxlsx::read.xlsx(cfg$paths$population_file, sheet = "2017_group")

  extract_pop <- function(df) {
    idx <- match(age_groups, trimws(as.character(df[[1L]])))
    if (anyNA(idx)) stop("Population table age groups do not match cfg$age_groups.")
    x <- as.numeric(df[[2L]][idx])
    if (any(!is.finite(x) | x <= 0)) stop("Population table contains non-positive or invalid counts.")
    x
  }

  N_initial <- extract_pop(pop_2017_grp)
  N_eval    <- extract_pop(pop_2025_grp)

  raw_C <- contactdata::contact_matrix("China", location = "all")
  pop_5yr <- as.numeric(pop_2025_5yr[[1L]])
  if (!identical(dim(raw_C), c(16L, 16L)) || length(pop_5yr) != 16L) {
    stop("Contact matrix or 5-year population vector has invalid dimensions.")
  }
  if (any(!is.finite(pop_5yr) | pop_5yr <= 0) || any(!is.finite(raw_C) | raw_C < 0)) {
    stop("Contact matrix or 5-year population vector contains invalid values.")
  }

  pop_1yr <- c(rep(pop_5yr[1:15] / 5, each = 5), pop_5yr[16L])
  get_raw_idx <- function(age) min(floor(age / 5) + 1L, 16L)
  C_1yr <- matrix(0, 76L, 76L)
  for (u in 0:75) {
    for (v in 0:75) {
      i <- get_raw_idx(u)
      j <- get_raw_idx(v)
      C_1yr[u + 1L, v + 1L] <- raw_C[i, j] * pop_1yr[v + 1L] / pop_5yr[j]
    }
  }

  group_map <- as.integer(cut(0:75, cfg$age_breaks, right = FALSE))
  pop_new <- vapply(seq_len(A_groups), function(a) sum(pop_1yr[group_map == a]), numeric(1))
  C_new <- matrix(0, A_groups, A_groups)
  for (i in seq_len(A_groups)) {
    for (j in seq_len(A_groups)) {
      ii <- which(group_map == i)
      jj <- which(group_map == j)
      C_new[i, j] <- sum(pop_1yr[ii] * rowSums(C_1yr[ii, jj, drop = FALSE])) / pop_new[i]
    }
  }

  C_final <- matrix(0, A_groups, A_groups)
  for (i in seq_len(A_groups)) {
    for (j in seq_len(A_groups)) {
      C_final[i, j] <- (C_new[i, j] * pop_new[i] + C_new[j, i] * pop_new[j]) / (2 * pop_new[i])
    }
  }
  dimnames(C_final) <- list(age_groups, age_groups)
  phi_mat <- t(C_final) * 7

  list(
    N_initial = N_initial,
    N_eval    = N_eval,
    C_final   = C_final,
    phi_mat   = phi_mat
  )
}

prepare_birth_death_series <- function(cfg, N_eval) {
  bd <- openxlsx::read.xlsx(cfg$paths$birth_death_file)
  names(bd)[1:5] <- c("Year", "Pop_10k", "Birth_Rate", "Death_Rate", "Nat_Growth")
  bd <- dplyr::mutate(bd, dplyr::across(dplyr::everything(), as.numeric))

  target_years <- 2017:cfg$evaluation_year
  analysis_df <- dplyr::left_join(data.frame(Year = target_years), bd, by = "Year")
  analysis_df$Imputed <- FALSE

  if (anyNA(analysis_df$Pop_10k)) {
    missing_years <- analysis_df$Year[is.na(analysis_df$Pop_10k)]
    if (length(missing_years) != 1L || missing_years != cfg$evaluation_year) {
      stop("Missing vital rate records for non-evaluation year(s): ", paste(missing_years, collapse = ", "))
    }
    latest <- bd[bd$Year == (cfg$evaluation_year - 1L), , drop = FALSE]
    if (nrow(latest) != 1L) stop("Need prior-year (2024) birth and death rates for carry-forward.")
    idx <- analysis_df$Year == cfg$evaluation_year
    analysis_df[idx, c("Pop_10k", "Birth_Rate", "Death_Rate", "Nat_Growth")] <-
      latest[, c("Pop_10k", "Birth_Rate", "Death_Rate", "Nat_Growth")]
    analysis_df$Pop_10k[idx] <- sum(N_eval) / 10000
    analysis_df$Imputed[idx] <- TRUE
    warning("2025 birth and death rates carried forward from 2024 using 2025_group total population.", call. = FALSE)
  }

  if (any(!is.finite(as.matrix(analysis_df[, c("Pop_10k", "Birth_Rate", "Death_Rate")])))) {
    stop("Vital rate table contains non-finite values.")
  }

  analysis_df <- dplyr::mutate(
    analysis_df,
    Annual_Births = .data[["Pop_10k"]] * 10000 * .data[["Birth_Rate"]] / 1000,
    Annual_Deaths = .data[["Pop_10k"]] * 10000 * .data[["Death_Rate"]] / 1000
  )

  list(
    demographic_assumptions = analysis_df,
    weekly_births           = rep(analysis_df$Annual_Births / 52, each = 52L),
    weekly_deaths           = rep(analysis_df$Annual_Deaths / 52, each = 52L)
  )
}

prepare_cost_summaries <- function(cfg) {
  age_groups <- cfg$age_groups
  read_costs <- function(file_path, cost_column) {
    df <- openxlsx::read.xlsx(file_path, sheet = "Sheet1")
    df$Age_group <- gsub("&lt;", "<", gsub("&gt;", ">", as.character(df$Age_group)))
    df[[cost_column]] <- suppressWarnings(as.numeric(df[[cost_column]]))
    if (any(!df$Age_group %in% age_groups) || any(!is.finite(df[[cost_column]]) | df[[cost_column]] < 0)) {
      stop("Invalid age group or cost value in: ", file_path)
    }
    df
  }

  summarise_cost_df <- function(df, col) {
    out <- df |>
      dplyr::group_by(dplyr::across(dplyr::all_of("Age_group"))) |>
      dplyr::summarise(
        Count       = dplyr::n(),
        Median_Cost = stats::median(.data[[col]]),
        Mean_Cost   = mean(.data[[col]]),
        Q1_Cost     = unname(stats::quantile(.data[[col]], 0.25)),
        Q3_Cost     = unname(stats::quantile(.data[[col]], 0.75)),
        .groups = "drop"
      )
    out[match(age_groups, out$Age_group), , drop = FALSE]
  }

  hosp_raw <- read_costs(cfg$paths$cost_hosp_file, "住院费用")
  out_raw  <- read_costs(cfg$paths$cost_out_file, "费用")
  hosp_sum <- summarise_cost_df(hosp_raw, "住院费用")
  out_sum  <- summarise_cost_df(out_raw, "费用")

  list(
    hosp_expenses_summary = hosp_sum,
    out_expenses_summary  = out_sum,
    cost_hosp             = hosp_sum$Median_Cost,
    cost_out              = out_sum$Median_Cost
  )
}

build_historical_vaccine_matrix <- function(cfg) {
  A_groups <- length(cfg$age_groups)
  bell <- stats::dnorm(seq_len(52L), cfg$historical_vaccination_week, cfg$historical_vaccination_sd)
  weekly_infant_doses <- floor(bell / sum(bell) * cfg$historical_infant_doses_per_year)
  real_vaccine_data <- matrix(0L, cfg$T_burn + cfg$T_eval, A_groups)
  real_vaccine_data[(cfg$T_burn - 51L):cfg$T_burn, 1L] <- weekly_infant_doses
  real_vaccine_data[cfg$T_burn + seq_len(52L), 1L] <- weekly_infant_doses
  V_warmup <- real_vaccine_data[seq_len(cfg$T_burn), , drop = FALSE]
  list(
    real_vaccine_data = real_vaccine_data,
    V_warmup          = V_warmup
  )
}

prepare_all_inputs <- function(cfg, export_derived = TRUE) {
  surv <- prepare_surveillance_data(cfg)
  pop  <- prepare_population_and_contacts(cfg)
  bd   <- prepare_birth_death_series(cfg, pop$N_eval)
  cost <- prepare_cost_summaries(cfg)
  hist <- build_historical_vaccine_matrix(cfg)

  inputs <- c(
    list(signature = compute_model_signature(cfg)),
    surv, pop, bd, cost, hist
  )

  # Outputs written to data/derived/ are local aggregate intermediates and MUST NOT
  # be published externally without explicit approval from the data custodians.
  if (export_derived) {
    dir.create(cfg$paths$derived_dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(surv$observed, file.path(cfg$paths$derived_dir, "surveillance_by_age.csv"), row.names = FALSE)
    utils::write.csv(surv$test_result_audit, file.path(cfg$paths$derived_dir, "surveillance_weekly_audit.csv"), row.names = FALSE)
    utils::write.csv(bd$demographic_assumptions, file.path(cfg$paths$derived_dir, "demographic_assumptions.csv"), row.names = FALSE)
    utils::write.csv(cost$hosp_expenses_summary, file.path(cfg$paths$derived_dir, "cost_hospital.csv"), row.names = FALSE)
    utils::write.csv(cost$out_expenses_summary, file.path(cfg$paths$derived_dir, "cost_outpatient.csv"), row.names = FALSE)
    saveRDS(
      list(hosp_expenses_summary = cost$hosp_expenses_summary, out_expenses_summary = cost$out_expenses_summary),
      file.path(cfg$paths$derived_dir, "cost_summaries.rds")
    )
  }

  inputs
}
