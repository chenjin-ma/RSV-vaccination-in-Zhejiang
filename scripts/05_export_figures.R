# Stage 05: Render Main Figures 1-4 and Supplementary Figures 5-7 from cached results.
# Editing R/05_plots_tables.R or plotting options in config/config.R does not invalidate upstream model caches.

if (!exists("cfg", inherits = FALSE)) {
  source(file.path("config", "config.R"), encoding = "UTF-8")
  for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f, encoding = "UTF-8")
  cfg <- load_config()
  ensure_project_dirs(cfg)
}

inputs       <- load_cache_bundle(file.path(cfg$paths$cache_dir, "inputs.rds"),       cfg, "inputs.rds")
fit_bundle   <- load_cache_bundle(file.path(cfg$paths$cache_dir, "fit_bundle.rds"),   cfg, "fit_bundle.rds")
main_res     <- load_cache_bundle(file.path(cfg$paths$cache_dir, "main_results.rds"), cfg, "main_results.rds")
paper_bundle <- load_cache_bundle(file.path(cfg$paths$cache_dir, "paper_values.rds"), cfg, "paper_values.rds")

fig1_out <- plot_main_fig1_calibration(fit_bundle, main_res, inputs, cfg)
save_xlsx_to(fig1_out$fit_byage,      cfg$paths$tables_audit, "model_fit_weekly_byage.xlsx")
save_xlsx_to(fig1_out$param_age,      cfg$paths$tables_supp,  "SuppTable_IHR_OAR_byage.xlsx")
save_xlsx_to(fig1_out$scalar_summary, cfg$paths$tables_supp,  "SuppTable_fit_parameter_estimates.xlsx")

three_group_draws <- build_three_group_draws(main_res)
plot_main_fig2_burden(three_group_draws, cfg)
plot_main_fig3_nnv(three_group_draws, cfg)
plot_main_fig4_economic_sensitivity(paper_bundle, cfg)
plot_supp_results_figures(paper_bundle, main_res, cfg)

message("Stage 05 complete: Figure_1-4 and Supplementary_Figure_5-7 saved.")
