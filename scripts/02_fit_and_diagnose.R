# Stage 02: Calibrate Stan model (or recover CmdStan CSVs), compute diagnostics, and plot Supp Figs 1-4.

if (!exists("cfg", inherits = FALSE)) {
  source(file.path("config", "config.R"), encoding = "UTF-8")
  for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f, encoding = "UTF-8")
  cfg <- load_config()
  ensure_project_dirs(cfg)
}

inputs <- load_cache_bundle(file.path(cfg$paths$cache_dir, "inputs.rds"), cfg, "inputs.rds")
recover_files <- if (exists("RECOVER_CSV_FILES", inherits = FALSE)) {
  get("RECOVER_CSV_FILES", inherits = FALSE)
} else {
  NULL
}

fit_bundle <- fit_or_recover_stan_model(inputs, cfg, recover_csv_files = recover_files)
saveRDS(fit_bundle, file.path(cfg$paths$cache_dir, "fit_bundle.rds"))

# Convergence, residuals, prior/posterior densities, and warm-up trajectories
residuals_df  <- compute_predictive_residuals(fit_bundle, inputs, cfg)
prior_post_df <- compute_prior_posterior_densities(fit_bundle)
burnin_df     <- compute_burnin_state_summary(fit_bundle, cfg)

save_xlsx_to(fit_bundle$diagnostics,         cfg$paths$tables_supp,  "SuppTable_convergence_diagnostics.xlsx")
save_xlsx_to(fit_bundle$sampler_diagnostics, cfg$paths$tables_audit, "sampler_diagnostics.xlsx")
save_xlsx_to(residuals_df,                   cfg$paths$tables_audit, "PPC_residuals_diagnostics.xlsx")
save_xlsx_to(burnin_df,                      cfg$paths$tables_audit, "burnin_state_summary.xlsx")

plot_supp_fig1_trace(fit_bundle, cfg)
plot_supp_fig2_prior_post(prior_post_df, cfg)
plot_supp_fig3_residuals(residuals_df, cfg)
plot_supp_fig4_burnin(burnin_df, cfg)

message("Stage 02 complete: fit_bundle.rds and Supplementary Figures 1-4 saved.")
