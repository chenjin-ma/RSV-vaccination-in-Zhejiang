# Stage 04: Export cleanly layered manuscript tables (main/, supp/, audit/) and summary markdown.

if (!exists("cfg", inherits = FALSE)) {
  source(file.path("config", "config.R"), encoding = "UTF-8")
  for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f, encoding = "UTF-8")
  cfg <- load_config()
  ensure_project_dirs(cfg)
}

inputs       <- load_cache_bundle(file.path(cfg$paths$cache_dir, "inputs.rds"),              cfg, "inputs.rds")
main_res     <- load_cache_bundle(file.path(cfg$paths$cache_dir, "main_results.rds"),        cfg, "main_results.rds")
sens_res     <- load_cache_bundle(file.path(cfg$paths$cache_dir, "sensitivity_results.rds"), cfg, "sensitivity_results.rds")
paper_bundle <- load_cache_bundle(file.path(cfg$paths$cache_dir, "paper_values.rds"),        cfg, "paper_values.rds")

pv <- paper_bundle$values

# ---- Main Tables ----
save_xlsx_to(pv,                  cfg$paths$tables_main, "paper_values.xlsx")
save_xlsx_to(pv$baseline_age,     cfg$paths$tables_main, "Table1A_baseline_burden_byage.xlsx")
save_xlsx_to(
  list(Hospital_Cost = inputs$hosp_expenses_summary, Outpatient_Cost = inputs$out_expenses_summary),
  cfg$paths$tables_main,
  "Table1B_encounter_costs.xlsx"
)
save_xlsx_to(pv$table1_strategies, cfg$paths$tables_main, "Table1C_strategies_costs_averted.xlsx")
save_xlsx_to(pv$main_total,        cfg$paths$tables_main, "results_main_summary.xlsx")

md_lines <- build_manuscript_results_md(paper_bundle, inputs, cfg)
writeLines(md_lines, file.path(cfg$paths$tables_main, "manuscript_results.md"), useBytes = TRUE)

# ---- Supplementary Tables ----
save_xlsx_to(pv$target_nontarget,           cfg$paths$tables_supp, "SuppTable_three_group_effects.xlsx")
save_xlsx_to(pv$transmission_summary,       cfg$paths$tables_supp, "SuppTable_transmission_contribution.xlsx")
save_xlsx_to(pv$coverage_total,             cfg$paths$tables_supp, "SuppTable_coverage_total.xlsx")
save_xlsx_to(pv$coverage_byage,             cfg$paths$tables_supp, "SuppTable_coverage_byage.xlsx")
save_xlsx_to(
  pv$ranking[grepl("^Tier2_Lead_", pv$ranking$Analysis), , drop = FALSE],
  cfg$paths$tables_supp, "SuppTable_leadtime_ranking.xlsx"
)
save_xlsx_to(
  pv$ranking[grepl("^Tier2_VE_", pv$ranking$Analysis), , drop = FALSE],
  cfg$paths$tables_supp, "SuppTable_efficacy_ranking.xlsx"
)
save_xlsx_to(
  pv$ranking[grepl("^Tier3_Cost_", pv$ranking$Analysis), , drop = FALSE],
  cfg$paths$tables_supp, "SuppTable_cost_ranking.xlsx"
)
save_xlsx_to(pv$ranking,                    cfg$paths$tables_supp, "SuppTable_ranking_robustness.xlsx")
save_xlsx_to(pv$dsa,                        cfg$paths$tables_supp, "SuppTable_DSA_tornado.xlsx")
save_xlsx_to(pv$baseline_total,             cfg$paths$tables_supp, "SuppTable_baseline_total.xlsx")
save_xlsx_to(pv$nnv_byage,                  cfg$paths$tables_supp, "SuppTable_NNV_byage.xlsx")
save_xlsx_to(pv$nnv_total,                  cfg$paths$tables_supp, "SuppTable_NNV_total.xlsx")
save_xlsx_to(pv$nnv_coverage,               cfg$paths$tables_supp, "SuppTable_NNV_coverage.xlsx")
save_xlsx_to(pv$nnv_single_target,          cfg$paths$tables_supp, "SuppTable_NNV_single_target.xlsx")
save_xlsx_to(pv$main_byage,                 cfg$paths$tables_supp, "SuppTable_five_age_effects.xlsx")
save_xlsx_to(pv$infant_ve_s_total,          cfg$paths$tables_supp, "SuppTable_infant_VEs_total.xlsx")
save_xlsx_to(pv$infant_ve_s_byage,          cfg$paths$tables_supp, "SuppTable_infant_VEs_byage.xlsx")

# ---- Internal Audit Tables ----
save_xlsx_to(main_res$burden,               cfg$paths$tables_audit, "results_PSA_burden_byage.xlsx")
save_xlsx_to(main_res$weekly,               cfg$paths$tables_audit, "results_PSA_baseline_weekly.xlsx")
save_xlsx_to(main_res$totals,               cfg$paths$tables_audit, "results_main_scenarios.xlsx")
save_xlsx_to(main_res$dose_detail,          cfg$paths$tables_audit, "V_dose_matrix_weekly.xlsx")
save_xlsx_to(pv$dose_weekly_summary,        cfg$paths$tables_audit, "V_dose_matrix_weekly_summary.xlsx")
save_xlsx_to(pv$dose_protection_audit,      cfg$paths$tables_audit, "dose_protection_audit.xlsx")
save_xlsx_to(pv$transmission_matrix_summary, cfg$paths$tables_audit, "transmission_matrix_summary.xlsx")
save_xlsx_to(sens_res$raw,                  cfg$paths$tables_audit, "results_sensitivity_draws.xlsx")
save_xlsx_to(sens_res$coverage_burden,      cfg$paths$tables_audit, "results_coverage_burden_byage.xlsx")
save_xlsx_to(sens_res$infant_ve_s_burden,   cfg$paths$tables_audit, "results_infant_VEs_burden_byage.xlsx")

message("Stage 04 complete: tables exported to main/, supp/, and audit/.")
