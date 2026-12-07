# Module 02: Stan data assembly, MCMC calibration, ASCII-safe CSV recovery, and diagnostics.

build_stan_data <- function(inputs, cfg) {
  A_groups <- length(cfg$age_groups)
  fixed <- model_constants(cfg)

  I_init <- inputs$N_initial * 0.005
  E_init <- I_init * 1.2
  H_init <- R_init <- rep(0, A_groups)
  S_init <- inputs$N_initial - I_init - E_init

  prior_IHR_mean <- c(0.02, 0.015, 0.0007, 0.0007, 0.003)
  prior_OAR_mean <- c(0.30, 0.22, 0.10, 0.07, 0.10)
  rho_out_alpha  <- c(5, 15, 6, 5, 2)
  rho_out_beta   <- c(3800, 10000, 25000, 8000, 2200)
  rho_in_alpha   <- c(3, 13, 3, 0.5, 2)
  rho_in_beta    <- c(780, 770, 750, 150, 940)

  c(
    list(
      T_obs         = cfg$T_eval,
      T_burn        = cfg$T_burn,
      A             = A_groups,
      phi_matrix    = inputs$phi_mat,
      N             = inputs$N_initial,
      N_eval        = inputs$N_eval,
      obs_hosp      = inputs$obs_in_data,
      obs_out       = inputs$obs_out_data,
      V             = inputs$real_vaccine_data,
      weekly_births = inputs$weekly_births,
      weekly_deaths = inputs$weekly_deaths,
      IHR_alpha     = prior_IHR_mean * 500,
      IHR_beta      = (1 - prior_IHR_mean) * 500,
      OAR_alpha     = prior_OAR_mean * 500,
      OAR_beta      = (1 - prior_OAR_mean) * 500,
      rho_in_alpha  = rho_in_alpha,
      rho_in_beta   = rho_in_beta,
      rho_out_alpha = rho_out_alpha,
      rho_out_beta  = rho_out_beta,
      I_init        = I_init,
      E_init        = E_init,
      H_init        = H_init,
      R_init        = R_init,
      S_init        = S_init,
      M_U_I_init    = rep(0, A_groups),
      M_U_H_init    = rep(0, A_groups)
    ),
    fixed[setdiff(names(fixed), c("A", "alpha_aging", "VE_out_total", "VE_hosp_total"))]
  )
}

prepare_ascii_csv_copies <- function(files, out_dir = tempfile("cmdstan_ascii_")) {
  if (!length(files) || any(!file.exists(files))) {
    stop("Missing chain CSV file(s) for ASCII copy.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  copy_one <- function(src) {
    dst <- file.path(out_dir, basename(src))
    if (identical(
      normalizePath(src, winslash = "/"),
      normalizePath(dst, winslash = "/", mustWork = FALSE)
    )) {
      stop("ASCII reading copy cannot overwrite original chain CSV.")
    }
    input <- file(src, "rb")
    output <- file(dst, "wb")
    on.exit({ close(input); close(output) }, add = TRUE)

    carry <- raw(0)
    rows <- 0L
    repaired <- 0L
    emit <- function(raw_line) {
      out_line <- raw_line
      if (length(out_line) && as.integer(out_line[1L]) == 35L) {
        b <- as.integer(out_line)
        if (any(b >= 128L)) {
          out_line <- charToRaw(paste0(vapply(b, function(x) {
            if (x < 128L) rawToChar(as.raw(x)) else sprintf("\\x%02X", x)
          }, character(1)), collapse = ""))
          repaired <<- repaired + 1L
        }
      } else if (length(out_line) && as.integer(out_line[1L]) %in% c(45L, 48:57)) {
        rows <<- rows + 1L
      }
      writeBin(out_line, output)
    }

    repeat {
      block <- readBin(input, "raw", n = 1024L * 1024L)
      if (!length(block)) break
      block <- c(carry, block)
      ends <- which(block == as.raw(10L))
      start <- 1L
      for (end in ends) {
        emit(block[start:end])
        start <- end + 1L
      }
      carry <- if (start <= length(block)) block[start:length(block)] else raw(0)
    }
    if (length(carry)) emit(carry)

    list(
      file                   = normalizePath(dst, winslash = "/"),
      sample_rows            = rows,
      repaired_comment_lines = repaired
    )
  }

  result <- lapply(files, copy_one)
  audit <- data.frame(
    original_file          = normalizePath(files, winslash = "/"),
    original_md5           = unname(tools::md5sum(files)),
    reading_copy           = vapply(result, `[[`, character(1), "file"),
    sample_rows            = vapply(result, `[[`, integer(1), "sample_rows"),
    repaired_comment_lines = vapply(result, `[[`, integer(1), "repaired_comment_lines")
  )
  attr(audit, "temp_dir") <- out_dir
  audit
}

validate_recovery_csv_inputs <- function(original_files, stan_data, cfg) {
  if (length(original_files) != cfg$chains ||
      anyDuplicated(normalizePath(original_files, mustWork = TRUE))) {
    stop("Must provide ", cfg$chains, " distinct chain CSV files.")
  }

  data_paths <- vapply(original_files, function(f) {
    con <- file(f, "rb")
    on.exit(close(con), add = TRUE)
    lines <- readLines(con, n = 45L, warn = FALSE, encoding = "bytes")
    starts <- which(lines == "# data")
    if (length(starts) != 1L) stop("Unable to locate '# data' header in chain CSV: ", f)
    path <- sub("^#   file = ", "", lines[starts + 1L], useBytes = TRUE)
    if (any(as.integer(charToRaw(path)) >= 128L)) {
      stop("Recorded JSON path contains non-ASCII bytes; cannot auto-verify without manifest.")
    }
    path
  }, character(1))

  if (length(unique(data_paths)) != 1L) stop("Chains reference different sampling input JSON files.")
  data_path <- data_paths[1L]
  if (file.exists(data_path)) {
    sampled_data <- jsonlite::read_json(data_path, simplifyVector = TRUE)
    if (!setequal(names(sampled_data), names(stan_data))) {
      stop("Sampling JSON keys do not match current stan_data.")
    }
    mismatches <- names(stan_data)[!vapply(names(stan_data), function(nm) {
      isTRUE(all.equal(sampled_data[[nm]], stan_data[[nm]], tolerance = 1e-10, check.attributes = FALSE))
    }, logical(1))]
    if (length(mismatches)) {
      stop("Sampling JSON differs from current stan_data on: ", paste(mismatches, collapse = ", "))
    }
  }
  invisible(data_path)
}

read_cmdstan_fit_safely <- function(original_files, stan_data, cfg, validate_input = FALSE) {
  if (validate_input) {
    validate_recovery_csv_inputs(original_files, stan_data, cfg)
  }
  tmp_dir <- tempfile("cmdstan_ascii_")
  on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

  audit <- prepare_ascii_csv_copies(original_files, out_dir = tmp_dir)
  expected_rows <- ceiling(cfg$iter_sampling / cfg$thin)
  if (any(audit$sample_rows != expected_rows)) {
    stop("Chain CSV row count (", paste(audit$sample_rows, collapse = ","), ") != expected ", expected_rows)
  }

  fit <- cmdstanr::as_cmdstan_fit(audit$reading_copy, check_diagnostics = FALSE)
  metadata <- fit$metadata()
  allowed_model_names <- c(
    paste0(tools::file_path_sans_ext(basename(cfg$paths$stan_file)), "_model"),
    "stan_model_model"
  )
  if (!identical(metadata$method, "sample") ||
      !(metadata$model_name %in% allowed_model_names) ||
      !identical(sort(as.integer(metadata$id)), seq_len(cfg$chains)) ||
      any(metadata$iter_sampling != cfg$iter_sampling) ||
      any(metadata$iter_warmup != cfg$iter_warmup) ||
      any(metadata$thin != cfg$thin) ||
      any(metadata$seed != cfg$fit_seed)) {
    stop("Chain metadata (method/model/id/iter/thin/seed) does not match config.")
  }
  if (is.null(metadata$time) || nrow(metadata$time) != cfg$chains ||
      any(!is.finite(metadata$time$sampling) | metadata$time$sampling <= 0)) {
    stop("Chain CSV files lack complete sampling timing metadata.")
  }

  # Extract posterior objects immediately before tmp_dir is unlinked
  parameter_names <- c(
    "beta_mean", "beta_amp", "t_peak", "IHR_a", "OAR_a",
    "phi_in", "phi_out", "rho_in", "rho_out"
  )
  pred_names <- c(
    "mu_hosp", "mu_out", "pred_obs_hosp", "pred_obs_out",
    "exp_inc_H", "exp_inc_O", "N_final",
    "S_trace", "E_trace", "I_trace", "H_trace", "R_trace"
  )
  draws_df <- posterior::as_draws_df(fit$draws(parameter_names))
  predictions <- stats::setNames(
    lapply(pred_names, function(nm) fit$draws(nm, format = "matrix")),
    pred_names
  )
  diagnostics <- fit$summary(variables = parameter_names)
  sampler_diagnostics <- fit$diagnostic_summary()

  list(
    draws               = draws_df,
    predictions         = predictions,
    diagnostics         = diagnostics,
    sampler_diagnostics = sampler_diagnostics,
    audit               = audit
  )
}

fit_or_recover_stan_model <- function(inputs, cfg, recover_csv_files = NULL) {
  stan_data <- build_stan_data(inputs, cfg)
  dir.create(cfg$paths$chain_dir, recursive = TRUE, showWarnings = FALSE)
  stan_md5 <- unname(tools::md5sum(cfg$paths$stan_file))

  if (!is.null(recover_csv_files)) {
    csv_files <- recover_csv_files
    recovered <- read_cmdstan_fit_safely(csv_files, stan_data, cfg, validate_input = TRUE)
    mode_tag <- "recovered_from_csv"
  } else {
    model <- cmdstanr::cmdstan_model(cfg$paths$stan_file)
    fit_obj <- model$sample(
      data            = stan_data,
      seed            = cfg$fit_seed,
      init            = 0.1,
      chains          = cfg$chains,
      parallel_chains = cfg$chains,
      iter_warmup     = cfg$iter_warmup,
      iter_sampling   = cfg$iter_sampling,
      thin            = cfg$thin,
      refresh         = 100,
      output_dir      = normalizePath(cfg$paths$chain_dir, winslash = "/"),
      diagnostics     = NULL
    )
    csv_files <- fit_obj$output_files()
    recovered <- read_cmdstan_fit_safely(csv_files, stan_data, cfg, validate_input = FALSE)
    mode_tag <- "sampled"
  }

  diag <- recovered$diagnostics
  sdiag <- recovered$sampler_diagnostics
  if (any(!is.finite(diag$rhat)) || any(diag$rhat > 1.01, na.rm = TRUE)) {
    warning("Some parameters have Rhat > 1.01 or non-finite Rhat; check convergence.", call. = FALSE)
  }
  if (any(diag$ess_bulk < 400 | diag$ess_tail < 400, na.rm = TRUE)) {
    warning("Some parameters have bulk/tail ESS < 400; check diagnostics.", call. = FALSE)
  }
  if (any(sdiag$num_divergent > 0)) {
    warning("Divergent transitions detected; inspect sampler diagnostics.", call. = FALSE)
  }

  list(
    signature           = compute_model_signature(cfg),
    stan_source_md5     = stan_md5,
    stan_data           = stan_data,
    draws               = recovered$draws,
    predictions         = recovered$predictions,
    diagnostics         = diag,
    sampler_diagnostics = sdiag,
    csv_files           = normalizePath(csv_files, winslash = "/"),
    csv_reading_audit   = recovered$audit,
    mode                = mode_tag,
    fitted_at           = as.character(Sys.time())
  )
}

compute_predictive_residuals <- function(fit_bundle, inputs, cfg) {
  A_groups <- length(cfg$age_groups)
  residual_rows <- list()
  idx <- 0L

  for (setting in c("Hospitalisation", "Outpatient/emergency")) {
    hosp <- setting == "Hospitalisation"
    mu_name <- if (hosp) "mu_hosp" else "mu_out"
    mu <- fit_bundle$predictions[[mu_name]]
    phi <- as.numeric(fit_bundle$draws[[if (hosp) "phi_in" else "phi_out"]])
    obs_mat <- if (hosp) inputs$obs_in_data else inputs$obs_out_data

    for (a in seq_len(A_groups)) {
      for (w in seq_len(cfg$T_eval)) {
        col_name <- paste0(mu_name, "[", w, ",", a, "]")
        x <- as.numeric(mu[, col_name])
        if (length(x) != length(phi) || any(!is.finite(x)) || any(!is.finite(phi) | phi <= 0)) {
          stop("Invalid prediction/overdispersion draws for residual calculation at ", col_name)
        }
        m <- mean(x)
        variance <- mean(x + x^2 / phi) + stats::var(x)
        if (!is.finite(variance) || variance <= 0) {
          stop("Invalid predictive variance at ", col_name)
        }
        idx <- idx + 1L
        residual_rows[[idx]] <- data.frame(
          Setting             = setting,
          Week                = w,
          Age_group           = a,
          Age_label           = cfg$age_groups[a],
          Observed            = obs_mat[w, a],
          Expected            = m,
          Predictive_Variance = variance,
          Residual            = (obs_mat[w, a] - m) / sqrt(variance)
        )
      }
    }
  }

  residuals <- dplyr::bind_rows(residual_rows)
  if (nrow(residuals) != 2L * A_groups * cfg$T_eval) {
    stop("Residual table row count mismatch.")
  }
  residuals
}

compute_prior_posterior_densities <- function(fit_bundle) {
  prior_density <- function(name, x) {
    lower <- 1e-5
    upper <- 0.9999
    if (name == "beta_mean") {
      lower <- 0.02; upper <- 0.10
      f <- function(z) stats::dnorm(z, 0.04, 0.008)
      F_cdf <- function(z) stats::pnorm(z, 0.04, 0.008)
    } else if (name == "beta_amp") {
      lower <- 0.10; upper <- 0.40
      f <- function(z) stats::dbeta(z, 7, 13)
      F_cdf <- function(z) stats::pbeta(z, 7, 13)
    } else if (name == "t_peak") {
      lower <- 38; upper <- 50
      f <- function(z) stats::dnorm(z, 40, 1.5)
      F_cdf <- function(z) stats::pnorm(z, 40, 1.5)
    } else if (name %in% c("phi_in", "phi_out")) {
      lower <- 0.05; upper <- Inf
      f <- function(z) stats::dnorm(z, 4, 2)
      F_cdf <- function(z) stats::pnorm(z, 4, 2)
    } else {
      index <- as.integer(gsub("[^0-9]", "", name))
      prefix <- sub("\\[.*", "", name)
      alpha_name <- switch(
        prefix,
        IHR_a   = "IHR_alpha",
        OAR_a   = "OAR_alpha",
        rho_in  = "rho_in_alpha",
        rho_out = "rho_out_alpha"
      )
      beta_name <- switch(
        prefix,
        IHR_a   = "IHR_beta",
        OAR_a   = "OAR_beta",
        rho_in  = "rho_in_beta",
        rho_out = "rho_out_beta"
      )
      alpha <- fit_bundle$stan_data[[alpha_name]][index]
      beta  <- fit_bundle$stan_data[[beta_name]][index]
      f <- function(z) stats::dbeta(z, alpha, beta)
      F_cdf <- function(z) stats::pbeta(z, alpha, beta)
    }
    ifelse(x >= lower & x <= upper, f(x) / (F_cdf(upper) - F_cdf(lower)), 0)
  }

  rows <- list()
  for (name in fit_bundle$diagnostics$variable) {
    x <- fit_bundle$draws[[name]]
    if (is.null(x) || length(unique(x)) < 2L) next
    d <- stats::density(x, n = 512L)
    rows[[length(rows) + 1L]] <- data.frame(
      Parameter = name, Value = d$x, Density = d$y, Distribution = "Posterior"
    )
    rows[[length(rows) + 1L]] <- data.frame(
      Parameter = name, Value = d$x, Density = prior_density(name, d$x), Distribution = "Prior"
    )
  }
  dplyr::bind_rows(rows)
}

compute_burnin_state_summary <- function(fit_bundle, cfg) {
  A_groups <- length(cfg$age_groups)
  total_weeks <- cfg$T_burn + cfg$T_eval
  state_rows <- list()

  for (name in c("S_trace", "E_trace", "I_trace", "H_trace", "R_trace")) {
    mat <- fit_bundle$predictions[[name]]
    state_label <- sub("_trace$", "", name)
    for (a in seq_len(A_groups)) {
      for (t in seq_len(total_weeks)) {
        q <- q_summary(mat[, paste0(name, "[", t, ",", a, "]")])
        state_rows[[length(state_rows) + 1L]] <- data.frame(
          Week      = t,
          Age_label = cfg$age_groups[a],
          State     = state_label,
          Median    = q[["median"]],
          Lower     = q[["lo"]],
          Upper     = q[["hi"]]
        )
      }
    }
  }
  dplyr::bind_rows(state_rows)
}
