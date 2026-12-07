# Stage 01: Prepare, validate, and cache all surveillance, demographic, contact, and cost inputs.

if (!exists("cfg", inherits = FALSE)) {
  source(file.path("config", "config.R"), encoding = "UTF-8")
  source(file.path("R", "01_data_prep.R"), encoding = "UTF-8")
  cfg <- load_config()
  ensure_project_dirs(cfg)
}

inputs <- prepare_all_inputs(cfg, export_derived = TRUE)
saveRDS(inputs, file.path(cfg$paths$cache_dir, "inputs.rds"))

# Export audit summaries from Stage 01
save_xlsx_to(inputs$test_result_audit,    cfg$paths$tables_audit, "observed_test_result_audit.xlsx")
save_xlsx_to(inputs$observed,             cfg$paths$tables_audit, "observed_positive_weekly_byage.xlsx")
save_xlsx_to(inputs$surveillance_summary, cfg$paths$tables_supp,  "SuppTable_observed_positive_byage.xlsx")
save_xlsx_to(inputs$observed_seasonality, cfg$paths$tables_audit, "observed_seasonality_2025.xlsx")
save_xlsx_to(inputs$observed_peak,        cfg$paths$tables_audit, "observed_peak_weeks_2025.xlsx")
save_xlsx_to(inputs$demographic_assumptions, cfg$paths$tables_audit, "demographic_assumptions.xlsx")

message("Stage 01 complete: inputs.rds saved.")
