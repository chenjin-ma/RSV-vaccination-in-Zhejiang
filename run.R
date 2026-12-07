# Unified entry point for the Zhejiang RSV BASS-CE analysis pipeline.
# Usage from R_stan_results/final_code/ (omit --vanilla when using an renv library):
#   Rscript run.R check
#   Rscript run.R demo
#   Rscript run.R export-public <new_target_dir>
#   Rscript run.R all
#   Rscript run.R postfit
#   Rscript run.R figures
# Or interactively:
#   RUN_STAGES <- c("tables", "figures"); source("run.R", encoding = "UTF-8")

source(file.path("config", "config.R"), encoding = "UTF-8")
for (mod_file in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) {
  source(mod_file, encoding = "UTF-8")
}

parse_run_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args)) {
    stage <- args[1L]
    extra <- args[-1L]
  } else if (exists("RUN_STAGES", inherits = FALSE)) {
    stage <- get("RUN_STAGES", inherits = FALSE)
    extra <- character(0)
  } else {
    stage <- "check"
    extra <- character(0)
  }

  if (identical(stage, "export-public")) {
    return(list(stages = "export-public", extra = extra))
  }
  if (identical(stage, "demo")) {
    return(list(stages = "demo", extra = extra))
  }
  if (identical(stage, "all")) {
    return(list(stages = c("inputs", "fit", "sim", "tables", "figures"), extra = extra))
  }
  if (identical(stage, "postfit")) {
    return(list(stages = c("sim", "tables", "figures"), extra = extra))
  }
  valid <- c("check", "demo", "export-public", "inputs", "fit", "sim", "tables", "figures")
  bad <- setdiff(stage, valid)
  if (length(bad)) {
    stop("Invalid stage(s): ", paste(bad, collapse = ", "),
         ". Valid options: ", paste(c(valid, "postfit", "all"), collapse = ", "))
  }
  list(stages = stage, extra = extra)
}

run_static_check <- function(cfg) {
  message("[check] Checking R packages, CmdStan toolchain, Stan source, and input boundary...")
  check_required_packages()
  message("[check] Required R packages: PASS")

  cmdstan_ver <- tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(...) NULL)
  if (!is.null(cmdstan_ver) && nzchar(as.character(cmdstan_ver))) {
    message("[check] CmdStan toolchain: AVAILABLE (", cmdstan_ver, ")")
  } else {
    message("[check] CmdStan toolchain: NOT CONFIGURED (required only for Stage 02 MCMC fitting; check/demo work without it)")
  }

  code_sig <- compute_code_signature(cfg)
  message("[check] Code & Stan signature: PASS (", length(code_sig$files), " files, schema ", code_sig$version, ")")

  raw_status <- check_raw_inputs_status(cfg)
  if (!raw_status$all_present) {
    message("[check] RESTRICTED RAW INPUTS: ABSENT (", length(raw_status$missing), " of ", length(raw_status$files), " missing)")
    for (f in unname(raw_status$missing)) {
      message("  - Missing: ", f)
    }
    message("[check] Full reproduction requires restricted Zhejiang surveillance/cost workbooks.")
    message("[check] Without restricted data, run `Rscript --vanilla run.R demo` for an end-to-end synthetic smoke test.")
    return(invisible(list(code_ok = TRUE, raw_inputs_present = FALSE)))
  }

  sig <- compute_model_signature(cfg)
  message("[check] RESTRICTED RAW INPUTS: PRESENT (model signature verified across ", length(sig$files), " files)")
  caches <- c(
    inputs       = file.path(cfg$paths$cache_dir, "inputs.rds"),
    fit_bundle   = file.path(cfg$paths$cache_dir, "fit_bundle.rds"),
    main_res     = file.path(cfg$paths$cache_dir, "main_results.rds"),
    sens_res     = file.path(cfg$paths$cache_dir, "sensitivity_results.rds"),
    paper_values = file.path(cfg$paths$cache_dir, "paper_values.rds")
  )
  for (nm in names(caches)) {
    f <- caches[[nm]]
    if (!file.exists(f)) {
      message(sprintf("  - %-13s : MISSING (%s)", nm, f))
    } else {
      b <- readRDS(f)
      ok <- identical(b$signature, sig)
      message(sprintf("  - %-13s : PRESENT (%s)", nm, if (ok) "signature MATCH" else "signature STALE"))
    }
  }
  invisible(list(code_ok = TRUE, raw_inputs_present = TRUE))
}

run_pipeline <- function(parsed = parse_run_args(), cfg = load_config()) {
  parsed_arg <- if (is.character(parsed)) list(stages = parsed, extra = character(0)) else parsed
  active_stages <- parsed_arg$stages

  if ("check" %in% active_stages) {
    run_static_check(cfg)
    active_stages <- setdiff(active_stages, "check")
  }
  if ("demo" %in% active_stages) {
    run_synthetic_demo(keep_dir = any(parsed_arg$extra == "--keep"))
    active_stages <- setdiff(active_stages, "demo")
  }
  if ("export-public" %in% active_stages) {
    extra <- parsed_arg$extra
    if (length(extra) != 1L || startsWith(extra[1L], "-")) {
      stop("Usage: Rscript run.R export-public <new_target_dir>")
    }
    source(file.path("scripts", "export_public_release.R"), encoding = "UTF-8")
    export_public_release(extra[1L], src_dir = cfg$root_dir)
    active_stages <- setdiff(active_stages, "export-public")
  }
  if (!length(active_stages)) {
    return(invisible(NULL))
  }

  check_required_packages()
  ensure_project_dirs(cfg)

  stage_map <- c(
    inputs  = file.path("scripts", "01_prepare_inputs.R"),
    fit     = file.path("scripts", "02_fit_and_diagnose.R"),
    sim     = file.path("scripts", "03_run_scenarios_psa.R"),
    tables  = file.path("scripts", "04_export_tables.R"),
    figures = file.path("scripts", "05_export_figures.R")
  )

  for (st in active_stages) {
    message("=== Running stage: ", st, " ===")
    stage_env <- new.env(parent = .GlobalEnv)
    stage_env$cfg <- cfg
    if (exists("RECOVER_CSV_FILES", inherits = FALSE)) {
      stage_env$RECOVER_CSV_FILES <- get("RECOVER_CSV_FILES", inherits = FALSE)
    }
    source(stage_map[[st]], local = stage_env, encoding = "UTF-8")
  }
  message("=== Completed stage(s): ", paste(active_stages, collapse = ", "), " ===")
  invisible(TRUE)
}

if (!isTRUE(getOption("bassce.skip_autorun", FALSE))) {
  run_pipeline()
}
