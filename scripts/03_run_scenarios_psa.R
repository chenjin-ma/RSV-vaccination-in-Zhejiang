# Stage 03: Run 100-draw main PSA, policy scenario variants, parameter sensitivity, and DSA.

if (!exists("cfg", inherits = FALSE)) {
  source(file.path("config", "config.R"), encoding = "UTF-8")
  for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f, encoding = "UTF-8")
  cfg <- load_config()
  ensure_project_dirs(cfg)
}

inputs     <- load_cache_bundle(file.path(cfg$paths$cache_dir, "inputs.rds"),     cfg, "inputs.rds")
fit_bundle <- load_cache_bundle(file.path(cfg$paths$cache_dir, "fit_bundle.rds"), cfg, "fit_bundle.rds")

main_res <- run_main_psa(fit_bundle, inputs, cfg)
saveRDS(main_res, file.path(cfg$paths$cache_dir, "main_results.rds"))

sens_res <- run_scenarios_and_sensitivity(main_res, fit_bundle, inputs, cfg)
saveRDS(sens_res, file.path(cfg$paths$cache_dir, "sensitivity_results.rds"))

paper_bundle <- assemble_paper_values(main_res, sens_res, inputs, cfg)
saveRDS(paper_bundle, file.path(cfg$paths$cache_dir, "paper_values.rds"))

message("Stage 03 complete: main_results.rds, sensitivity_results.rds, and paper_values.rds saved.")
