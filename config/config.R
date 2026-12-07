# Central configuration for the BASS-CE Zhejiang RSV modelling pipeline.
# Model schema: 180-day protection waning, 3-tier VE, 20/40/60% coverage, 0/10/20% infant VE_s.

load_config <- function(root_dir = ".") {
  p <- function(...) file.path(root_dir, ...)

  scenario_names <- c(
    "S1_InfantRoutine",
    "S2_InfantCatchup",
    "S3_Elderly",
    "S4_CombinedRoutine",
    "S5_CombinedCatchup"
  )

  scenario_label <- c(
    S0_Baseline        = "No intervention",
    S1_InfantRoutine   = "Infant routine",
    S2_InfantCatchup   = "Infant catch-up",
    S3_Elderly         = "Older adults only",
    S4_CombinedRoutine = "Combined routine",
    S5_CombinedCatchup = "Combined catch-up"
  )

  scenario_colors <- c(
    S0_Baseline        = "#777777",
    S1_InfantRoutine   = "#f1a340",
    S2_InfantCatchup   = "#d95f02",
    S3_Elderly         = "#3182bd",
    S4_CombinedRoutine = "#74c476",
    S5_CombinedCatchup = "#006837"
  )

  list(
    schema_version = "1118-v2-clean",
    root_dir = root_dir,
    paths = list(
      raw_dir          = p("data", "raw_restricted"),
      derived_dir      = p("data", "derived"),
      surveillance_file = p("data", "raw_restricted", "SARI_ILI_data.xlsx"),
      population_file  = p("data", "raw_restricted", "浙江省人口-年龄数据.xlsx"),
      birth_death_file = p("data", "raw_restricted", "年出生死亡率.xlsx"),
      cost_hosp_file   = p("data", "raw_restricted", "RSV住院费用.xlsx"),
      cost_out_file    = p("data", "raw_restricted", "RSV门诊费用.xlsx"),
      stan_file        = p("stan", "bass_ce_seirs.stan"),
      cache_dir        = p("outputs", "cache"),
      chain_dir        = p("outputs", "cache", "chains"),
      tables_main      = p("outputs", "tables", "main"),
      tables_supp      = p("outputs", "tables", "supp"),
      tables_audit     = p("outputs", "tables", "audit"),
      figs_main        = p("outputs", "figures", "main"),
      figs_supp        = p("outputs", "figures", "supp"),
      figs_audit       = p("outputs", "figures", "audit")
    ),

    # Data & demographic settings
    surveillance_sheet = "Sheet1",
    evaluation_year    = 2025L,
    age_breaks         = c(0, 1, 5, 20, 65, Inf),
    age_groups         = c("<1", "1~4", "5~19", "20~64", ">=65"),
    age_labels         = c("<1 year", "1-4 years", "5-19 years", "20-64 years", ">=65 years"),

    # Model horizon & historical pre-evaluation reconstruction
    T_burn = 416L,
    T_eval = 52L,
    historical_infant_doses_per_year = 10000,
    historical_vaccination_week      = 38,
    historical_vaccination_sd        = 1.5,

    # MCMC calibration settings
    chains        = 4L,
    iter_warmup   = 2000L,
    iter_sampling = 8000L,
    thin          = 10L,
    fit_seed      = 143L,

    # Policy & biological assumptions
    main_coverage            = 0.20,
    main_peak_lead           = 6L,
    coverage_grid            = c(0.20, 0.40, 0.60),
    lead_grid                = c(2L, 4L, 6L, 8L),
    infant_ve_s_grid         = c(0.00, 0.10, 0.20),
    protection_duration_days = 180,

    # Counterfactual simulation & PSA seeds
    psa_draws       = 100L,
    psa_seed        = 202605L,
    simulation_seed = 610140L,

    # Scenario metadata
    scenario_names  = scenario_names,
    scenario_label  = scenario_label,
    scenario_colors = scenario_colors,

    # Decoupled plotting settings (changing these does not invalidate model caches)
    fig_font_family      = "sans",
    panel_label_style    = "upper",   # "upper" (A, B, ...) or "lower_paren" (a), b), ...)
    export_audit_figures = FALSE
  )
}

ensure_project_dirs <- function(cfg) {
  dirs <- c(
    cfg$paths$derived_dir,
    cfg$paths$cache_dir,
    cfg$paths$chain_dir,
    cfg$paths$tables_main,
    cfg$paths$tables_supp,
    cfg$paths$tables_audit,
    cfg$paths$figs_main,
    cfg$paths$figs_supp,
    cfg$paths$figs_audit
  )
  for (d in dirs) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(dirs)
}

check_required_packages <- function() {
  required_packages <- c(
    "openxlsx", "dplyr", "tidyr", "ggplot2", "patchwork",
    "scales", "svglite", "posterior", "cmdstanr", "contactdata", "jsonlite"
  )
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages)) {
    stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
  }
  invisible(required_packages)
}
