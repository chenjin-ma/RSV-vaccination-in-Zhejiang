# Module 03: Clinical efficacy mapping, SEIRS parameter/schedule builders,
# stochastic tau-leap chain-binomial simulator, and transmission attribution.

compute_conditional_ve <- function(ve_s, ve_total) {
  out <- numeric(length(ve_s))
  active <- ve_total > 0 | ve_s > 0
  denom <- pmax(1e-6, 1 - ve_s[active])
  out[active] <- pmin(1, pmax(0, 1 - (1 - ve_total[active]) / denom))
  out
}

model_constants <- function(cfg = NULL) {
  dur_days <- if (!is.null(cfg)) cfg$protection_duration_days else 180
  ve_s <- c(0.20, 0, 0, 0, 0.35)
  ve_out_total <- c(0.78, 0, 0, 0, 0.65)
  ve_hosp_total <- c(0.85, 0, 0, 0, 0.75)

  list(
    A             = 5L,
    sigma         = 1.5,
    gamma         = 1,
    gamma_H       = 1.40,
    eta           = 0.02,
    alpha_aging   = c(1 / 52, 1 / 208, 1 / 780, 1 / 2340, 0),
    K_U           = matrix(c(0.45, 0.5, 0.4, 0.4, 0.3, 0.7, 0.8, 0.85, 0.85, 0.65), ncol = 2L),
    k_U_I         = 1,
    k_U_H         = 1,
    omega_U_I     = 0.0526,
    omega_U_H     = 0.0526,
    omega_P       = 0.333,
    K_P_I         = 0.5,
    K_P_H         = 0.5,
    K_s           = 1.2,
    r_P           = 0.125,
    VE_s          = ve_s,
    VE_out_total  = ve_out_total,
    VE_hosp_total = ve_hosp_total,
    VE_o          = compute_conditional_ve(ve_s, ve_out_total),
    VE_h          = compute_conditional_ve(ve_s, ve_hosp_total),
    omega_V       = 7 / dur_days,
    tau_V         = c(0L, 0L, 0L, 0L, 3L)
  )
}

get_draw_vec <- function(prefix, draws_df, row, n_age = 5L) {
  cols <- paste0(prefix, "[", seq_len(n_age), "]")
  if (!all(cols %in% names(draws_df))) {
    stop("Missing posterior columns for prefix: ", prefix)
  }
  as.numeric(unlist(draws_df[row, cols, drop = FALSE], use.names = FALSE))
}

get_median_vec <- function(prefix, draws_df, n_age = 5L) {
  cols <- paste0(prefix, "[", seq_len(n_age), "]")
  if (!all(cols %in% names(draws_df))) {
    stop("Missing posterior columns for prefix: ", prefix)
  }
  vapply(draws_df[, cols, drop = FALSE], stats::median, numeric(1))
}

build_params <- function(beta_mean, beta_amp, t_peak, IHR_a, OAR_a, inputs, cfg,
                         VE_s = NULL, VE_o = NULL, VE_h = NULL,
                         omega_V = NULL, phi_matrix = NULL) {
  p <- model_constants(cfg)
  p$beta_mean <- beta_mean
  p$beta_amp  <- beta_amp
  p$t_peak    <- t_peak
  p$IHR_a     <- IHR_a
  p$OAR_a     <- OAR_a
  if (!is.null(VE_s))    p$VE_s    <- VE_s
  if (!is.null(VE_o))    p$VE_o    <- VE_o
  if (!is.null(VE_h))    p$VE_h    <- VE_h
  if (!is.null(omega_V)) p$omega_V <- omega_V
  p$phi_matrix    <- if (!is.null(phi_matrix)) phi_matrix else inputs$phi_mat
  p$weekly_births <- inputs$weekly_births
  p$weekly_deaths <- inputs$weekly_deaths
  p$T_burn        <- cfg$T_burn
  p$N_eval        <- inputs$N_eval
  p
}

get_psa_params <- function(draws_df, row, inputs, cfg) {
  n_age <- length(cfg$age_groups)
  build_params(
    beta_mean = draws_df$beta_mean[row],
    beta_amp  = draws_df$beta_amp[row],
    t_peak    = draws_df$t_peak[row],
    IHR_a     = get_draw_vec("IHR_a", draws_df, row, n_age),
    OAR_a     = get_draw_vec("OAR_a", draws_df, row, n_age),
    inputs    = inputs,
    cfg       = cfg
  )
}

init_simulation_states <- function(inputs, cfg) {
  A <- length(cfg$age_groups)
  I_init <- inputs$N_initial * 0.005
  E_init <- I_init * 1.2
  H_init <- R_init <- rep(0, A)
  S_init <- inputs$N_initial - I_init - E_init

  list(
    S     = S_init,
    E     = E_init,
    I     = I_init,
    H     = H_init,
    R     = R_init,
    M_U_I = rep(0, A),
    M_U_H = rep(0, A),
    M_P   = 0.5
  )
}

build_scenario_V_list <- function(inputs, cfg,
                                  cov_infant = cfg$main_coverage,
                                  cov_elderly = cfg$main_coverage,
                                  peak_lead = cfg$main_peak_lead,
                                  t_peak_med,
                                  population_by_week = NULL) {
  T_eval <- cfg$T_eval
  if (any(!is.finite(c(cov_infant, cov_elderly))) ||
      any(c(cov_infant, cov_elderly) < 0 | c(cov_infant, cov_elderly) > 1)) {
    stop("Coverage must lie within [0, 1].")
  }
  vacc_week <- max(1L, min(T_eval, as.integer(round(t_peak_med)) - as.integer(peak_lead)))
  births <- utils::tail(inputs$weekly_births, T_eval)
  pop_mat <- if (is.null(population_by_week)) {
    matrix(rep(inputs$N_eval, T_eval), nrow = 5L)
  } else {
    population_by_week
  }
  if (!identical(dim(pop_mat), c(5L, as.integer(T_eval)))) {
    stop("population_by_week must be a 5 x T_eval matrix.")
  }

  routine <- matrix(0, T_eval, 5L)
  catchup <- routine
  elderly <- routine

  routine[, 1L] <- births * cov_infant
  catchup[vacc_week, 1L] <- pop_mat[1L, vacc_week] * cov_infant
  catchup[vacc_week:T_eval, 1L] <- catchup[vacc_week:T_eval, 1L] + births[vacc_week:T_eval] * cov_infant
  elderly[vacc_week, 5L] <- pop_mat[5L, vacc_week] * cov_elderly

  out <- list(
    S0_Baseline        = matrix(0, T_eval, 5L),
    S1_InfantRoutine   = routine,
    S2_InfantCatchup   = catchup,
    S3_Elderly         = elderly,
    S4_CombinedRoutine = routine + elderly,
    S5_CombinedCatchup = catchup + elderly
  )
  attr(out, "vacc_week") <- vacc_week
  out
}

# Dual-chain tau-leap SEIRS simulator. Preserves exact RNG call ordering for
# paired common random numbers between baseline and counterfactual runs.
simulate_counterfactual_SEIRS <- function(T_total, init_states, params, V_matrix,
                                         return_transmission = FALSE, warm_start = NULL) {
  A <- params$A
  if (A != 5L || !identical(dim(V_matrix), c(as.integer(T_total), A))) {
    stop("Simulator requires 5 age groups and T_total x 5 V_matrix.")
  }
  if (any(!is.finite(V_matrix) | V_matrix < 0)) {
    stop("Invalid negative or non-finite vaccination schedule.")
  }

  # Row order: Su, Sv, Eu, Ev, Iu, Iv, H, R; columns: 5 age groups
  X <- rbind(
    init_states$S, rep(0, A),
    init_states$E, rep(0, A),
    init_states$I, rep(0, A),
    init_states$H,
    init_states$R
  )
  M_I <- init_states$M_U_I
  M_H <- init_states$M_U_H
  M_P <- init_states$M_P
  if (length(M_I) != A || length(M_H) != A) {
    stop("Missing initial natural-immunity vectors.")
  }

  inc_Hosp <- inc_Outp <- protection_entries <- newInf <- N_src <- I_tot_src <-
    matrix(0, A, T_total)
  N_end <- matrix(0, A, T_total)
  beta_vec <- numeric(T_total)
  N_end[, 1L] <- colSums(X)
  first_step <- 2L

  if (!is.null(warm_start)) {
    X   <- warm_start$X
    M_I <- warm_start$M_I
    M_H <- warm_start$M_H
    M_P <- warm_start$M_P
    assign(".Random.seed", warm_start$rng_state, envir = .GlobalEnv)
    first_step <- params$T_burn + 1L
  }
  warmup_cache <- warm_start

  qb <- function(size, prob) {
    stats::qbinom(stats::runif(1L), size = max(0, floor(size)), prob = min(1, max(0, prob)))
  }

  for (t in first_step:T_total) {
    if (t == params$T_burn + 1L) {
      X <- sweep(X, 2L, params$N_eval / colSums(X), "*")
    }
    N <- colSums(X)
    if (any(!is.finite(N) | N <= 0) || any(!is.finite(X) | X < -1e-7)) {
      stop("Invalid model state at week ", t)
    }

    N_src[, t]     <- N
    I_tot_src[, t] <- X[5L, ] + X[6L, ]
    beta <- params$beta_mean * (1 + params$beta_amp *
      cos(2 * pi / 52 * (((t - 1) %% 52 + 1) - params$t_peak)))
    beta_vec[t] <- beta
    births <- params$weekly_births[t]
    p_out <- c(1 - exp(-params$alpha_aging[1:4]), 1 - exp(-params$weekly_deaths[t] / N[5L]))
    M_P_next <- M_P + births / N[1L] * params$r_P * M_I[4L] -
      params$omega_P * M_P - params$alpha_aging[1L] * M_P

    X_next <- X
    aging <- matrix(0, 8L, A)
    M_I_next <- M_H_next <- numeric(A)

    for (a in seq_len(A)) {
      inflow <- if (a == 1L) c(births, rep(0, 7L)) else aging[, a - 1L]
      m_i <- M_I[a] * params$K_U[a, 1L] + if (a == 1L) params$K_P_I * M_P else 0
      m_h <- M_H[a] * params$K_U[a, 2L] + if (a == 1L) params$K_P_H * M_P else 0
      lambda <- sum(beta * params$phi_matrix[a, ] * I_tot_src[, t] / (N * (1 + m_i)))

      aging[1L, a] <- qb(X[1L, a], p_out[a])
      aging[2L, a] <- qb(X[2L, a], p_out[a])
      su <- X[1L, a] + inflow[1L] - aging[1L, a]
      sv <- X[2L, a] + inflow[2L] - aging[2L, a]

      dose_t <- t - params$tau_V[a]
      scheduled <- if (dose_t >= 1L) V_matrix[dose_t, a] else 0
      entered <- min(scheduled, max(su, 0))
      protection_entries[a, t] <- entered
      su <- su - entered
      sv <- sv + entered

      se_u <- qb(su, 1 - exp(-lambda))
      se_v <- qb(sv, 1 - exp(-lambda * (1 - params$VE_s[a])))
      wane_v <- qb(sv - se_v, 1 - exp(-params$omega_V))

      ei_u <- qb(X[3L, a], 1 - exp(-params$sigma))
      aging[3L, a] <- qb(X[3L, a] - ei_u, p_out[a])
      ei_v <- qb(X[4L, a], 1 - exp(-params$sigma))
      aging[4L, a] <- qb(X[4L, a] - ei_v, p_out[a])

      hu <- params$IHR_a[a] / (1 - params$IHR_a[a]) * params$gamma / (1 + m_h)
      hv <- hu * (1 - params$VE_h[a])
      leave_u <- qb(X[5L, a], 1 - exp(-(params$gamma + hu)))
      aging[5L, a] <- qb(X[5L, a] - leave_u, p_out[a])
      ih_u <- qb(leave_u, hu / (params$gamma + hu))

      leave_v <- qb(X[6L, a], 1 - exp(-(params$gamma + hv)))
      aging[6L, a] <- qb(X[6L, a] - leave_v, p_out[a])
      ih_v <- qb(leave_v, hv / (params$gamma + hv))

      hr <- qb(X[7L, a], 1 - exp(-params$gamma_H))
      aging[7L, a] <- qb(X[7L, a] - hr, p_out[a])
      rs <- qb(X[8L, a], 1 - exp(-params$eta))
      aging[8L, a] <- qb(X[8L, a] - rs, p_out[a])

      X_next[, a] <- c(
        su - se_u + rs + wane_v,
        sv - se_v - wane_v,
        X[3L, a] + se_u - ei_u + inflow[3L] - aging[3L, a],
        X[4L, a] + se_v - ei_v + inflow[4L] - aging[4L, a],
        X[5L, a] + ei_u - leave_u + inflow[5L] - aging[5L, a],
        X[6L, a] + ei_v - leave_v + inflow[6L] - aging[6L, a],
        X[7L, a] + ih_u + ih_v - hr + inflow[7L] - aging[7L, a],
        X[8L, a] + leave_u + leave_v - ih_u - ih_v + hr - rs + inflow[8L] - aging[8L, a]
      )

      recovered <- leave_u + leave_v - ih_u - ih_v + hr
      M_I_next[a] <- M_I[a] + params$k_U_I * recovered / (N[a] * (1 + params$K_s * M_I[a])) -
        params$omega_U_I * M_I[a]
      M_H_next[a] <- M_H[a] + params$k_U_H * recovered / (N[a] * (1 + params$K_s * M_H[a])) -
        params$omega_U_H * M_H[a]

      inc_Hosp[a, t] <- ih_u + ih_v
      inc_Outp[a, t] <- (ei_u + ei_v * (1 - params$VE_o[a])) * params$OAR_a[a]
      newInf[a, t]   <- se_u + se_v
    }

    X   <- X_next
    M_I <- M_I_next
    M_H <- M_H_next
    M_P <- M_P_next
    N_end[, t] <- colSums(X)

    if (t == params$T_burn) {
      warmup_cache <- list(
        X         = X,
        M_I       = M_I,
        M_H       = M_H,
        M_P       = M_P,
        rng_state = get(".Random.seed", envir = .GlobalEnv)
      )
    }
  }

  out <- list(
    inc_Hosp           = inc_Hosp,
    inc_Outp           = inc_Outp,
    protection_entries = protection_entries,
    N_src              = N_src,
    N_end              = N_end,
    warmup_cache       = warmup_cache
  )
  if (return_transmission) {
    out$newInf     <- newInf
    out$I_tot_src  <- I_tot_src
    out$beta_vec   <- beta_vec
    out$phi_matrix <- params$phi_matrix
  }
  out
}

simulate_baseline <- function(params, seed, inputs, cfg) {
  set.seed(seed)
  A <- length(cfg$age_groups)
  simulate_counterfactual_SEIRS(
    T_total             = cfg$T_burn + cfg$T_eval,
    init_states         = init_simulation_states(inputs, cfg),
    params              = params,
    V_matrix            = rbind(inputs$V_warmup, matrix(0, cfg$T_eval, A)),
    return_transmission = TRUE
  )
}

analyse_intervention <- function(params, baseline, V_eval, inputs, cfg,
                                 cost_h = inputs$cost_hosp, cost_o = inputs$cost_out) {
  periods <- cfg$T_burn + seq_len(cfg$T_eval)
  result <- simulate_counterfactual_SEIRS(
    T_total     = cfg$T_burn + cfg$T_eval,
    init_states = init_simulation_states(inputs, cfg),
    params      = params,
    V_matrix    = rbind(inputs$V_warmup, V_eval),
    warm_start  = baseline$warmup_cache
  )

  base_h <- rowSums(baseline$inc_Hosp[, periods, drop = FALSE])
  base_o <- rowSums(baseline$inc_Outp[, periods, drop = FALSE])
  int_h  <- rowSums(result$inc_Hosp[, periods, drop = FALSE])
  int_o  <- rowSums(result$inc_Outp[, periods, drop = FALSE])
  dose   <- colSums(V_eval)
  entries <- rowSums(result$protection_entries[, periods, drop = FALSE])

  data.frame(
    Age_group                                 = seq_along(cfg$age_groups),
    Age_label                                 = cfg$age_groups,
    Base_Hosp                                 = base_h,
    Base_Outp                                 = base_o,
    Int_Hosp                                  = int_h,
    Int_Outp                                  = int_o,
    Averted_Hosp                              = base_h - int_h,
    Averted_Outp                              = base_o - int_o,
    Base_Medical_Cost                         = base_h * cost_h + base_o * cost_o,
    Averted_Medical_Cost                      = (base_h - int_h) * cost_h + (base_o - int_o) * cost_o,
    Programme_Doses_ByAge                     = dose,
    Total_Doses                               = sum(dose),
    Susceptible_Protection_Entries            = entries,
    Programme_Doses_not_entering_Sv_in_window = dose - entries,
    Pct_Hosp                                  = safe_ratio(base_h - int_h, base_h) * 100,
    Pct_Outp                                  = safe_ratio(base_o - int_o, base_o) * 100
  )
}

totals_from_burden <- function(burden, groups = c("Scenario", "PSA_draw")) {
  burden |>
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
    dplyr::summarise(
      Base_Hosp                      = sum(.data[["Base_Hosp"]]),
      Base_Outp                      = sum(.data[["Base_Outp"]]),
      Int_Hosp                       = sum(.data[["Int_Hosp"]]),
      Int_Outp                       = sum(.data[["Int_Outp"]]),
      Averted_Hosp                   = sum(.data[["Averted_Hosp"]]),
      Averted_Outp                   = sum(.data[["Averted_Outp"]]),
      Base_Medical_Cost              = sum(.data[["Base_Medical_Cost"]]),
      Averted_Medical_Cost           = sum(.data[["Averted_Medical_Cost"]]),
      Programme_Doses                = sum(.data[["Programme_Doses_ByAge"]]),
      Susceptible_Protection_Entries = sum(.data[["Susceptible_Protection_Entries"]]),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      Pct_Hosp               = safe_ratio(.data[["Averted_Hosp"]], .data[["Base_Hosp"]]) * 100,
      Pct_Outp               = safe_ratio(.data[["Averted_Outp"]], .data[["Base_Outp"]]) * 100,
      PerDose_MedExp_Averted = safe_ratio(.data[["Averted_Medical_Cost"]], .data[["Programme_Doses"]])
    )
}

transmission_attribution <- function(res, periods) {
  A <- nrow(res$newInf)
  mat <- matrix(0, A, A)
  for (t in periods) {
    for (recipient in seq_len(A)) {
      weights <- res$phi_matrix[recipient, ] * safe_ratio(res$I_tot_src[, t], res$N_src[, t])
      weights[!is.finite(weights)] <- 0
      if (sum(weights) > 0) {
        mat[, recipient] <- mat[, recipient] + res$newInf[recipient, t] * weights / sum(weights)
      }
    }
  }
  total_inf <- sum(mat)
  list(
    counts     = mat,
    source_pct = if (total_inf > 0) rowSums(mat) / total_inf * 100 else rep(NA_real_, A),
    cell_pct   = if (total_inf > 0) mat / total_inf * 100 else mat * NA_real_
  )
}

is_target_age <- function(scenario, age) {
  (scenario %in% c("S1_InfantRoutine", "S2_InfantCatchup") & age == 1L) |
    (scenario == "S3_Elderly" & age == 5L) |
    (scenario %in% c("S4_CombinedRoutine", "S5_CombinedCatchup") & age %in% c(1L, 5L))
}
