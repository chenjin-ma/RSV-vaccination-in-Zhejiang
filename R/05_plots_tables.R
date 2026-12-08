# Module 05: Publication and diagnostic figure generation (decoupled from model signature).
# Supports configurable font family (cfg$fig_font_family) and panel label style (cfg$panel_label_style).

make_panel_label <- function(index, style = "lower_paren") {
  if (identical(style, "lower_paren")) {
    paste0(letters[index], ")")
  } else if (identical(style, "lower")) {
    letters[index]
  } else {
    LETTERS[index]
  }
}

make_paper_theme <- function(cfg, base_size = 15) {
  ggplot2::theme_classic(base_size = base_size, base_family = cfg$fig_font_family) +
    ggplot2::theme(
      plot.title      = ggplot2::element_text(size = 15, face = "bold", margin = ggplot2::margin(b = 3)),
      axis.title      = ggplot2::element_text(size = 14),
      axis.text       = ggplot2::element_text(size = 13, colour = "black"),
      axis.title.x    = ggplot2::element_text(margin = ggplot2::margin(t = 5)),
      axis.title.y    = ggplot2::element_text(margin = ggplot2::margin(r = 5)),
      strip.text      = ggplot2::element_text(size = 14),
      legend.position = "bottom",
      legend.text     = ggplot2::element_text(size = 12.5),
      legend.title    = ggplot2::element_text(size = 13),
      legend.key.size = grid::unit(0.4, "cm"),
      legend.margin   = ggplot2::margin(0, 0, 0, 0),
      legend.box.margin = ggplot2::margin(0, 0, 0, 0),
      legend.spacing.y  = grid::unit(0, "pt"),
      plot.caption    = ggplot2::element_text(size = 10.5, hjust = 0, margin = ggplot2::margin(t = 3)),
      panel.spacing   = grid::unit(0.2, "lines"),
      plot.margin     = ggplot2::margin(3, 3, 3, 3)
    )
}

# ---- Supplementary Figures 1-4: Diagnostics ----

plot_supp_fig1_trace <- function(fit_bundle, cfg) {
  trace_data <- as.data.frame(fit_bundle$draws) |>
    dplyr::select(
      dplyr::all_of(c(".chain", ".iteration", "beta_mean", "beta_amp", "t_peak")),
      dplyr::starts_with("IHR_a"),
      dplyr::starts_with("rho_in")
    ) |>
    tidyr::pivot_longer(
      cols      = -dplyr::all_of(c(".chain", ".iteration")),
      names_to  = "Parameter",
      values_to = "Value"
    )
  p <- ggplot2::ggplot(
    trace_data,
    ggplot2::aes(.data[[".iteration"]], .data[["Value"]],
                 colour = factor(.data[[".chain"]]))
  ) +
    ggplot2::geom_line(linewidth = 0.25, alpha = 0.7) +
    ggplot2::facet_wrap(~Parameter, scales = "free_y", ncol = 4L) +
    ggplot2::theme_classic(base_family = cfg$fig_font_family) +
    ggplot2::labs(x = "Saved iteration", colour = "Chain")
  ggplot2::ggsave(file.path(cfg$paths$figs_supp, "Supplementary_Figure_1.svg"), p, width = 14, height = 10)
  invisible(p)
}

plot_supp_fig2_prior_post <- function(prior_post_df, cfg) {
  p <- ggplot2::ggplot(
    prior_post_df,
    ggplot2::aes(.data[["Value"]], .data[["Density"]],
                 colour = .data[["Distribution"]])
  ) +
    ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::facet_wrap(~Parameter, scales = "free", ncol = 5L) +
    ggplot2::theme_classic(base_family = cfg$fig_font_family) +
    ggplot2::theme(legend.position = "bottom")
  ggplot2::ggsave(file.path(cfg$paths$figs_supp, "Supplementary_Figure_2.svg"), p, width = 14, height = 11)
  invisible(p)
}

plot_supp_fig3_residuals <- function(residuals_df, cfg) {
  p <- ggplot2::ggplot(
    residuals_df,
    ggplot2::aes(.data[["Week"]], .data[["Residual"]])
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_point(size = 1) +
    ggplot2::facet_grid(Setting ~ Age_label) +
    ggplot2::theme_classic(base_family = cfg$fig_font_family) +
    ggplot2::labs(x = "Week of 2025", y = "Predictive standardised residual")
  ggplot2::ggsave(file.path(cfg$paths$figs_supp, "Supplementary_Figure_3.svg"), p, width = 14, height = 6)
  invisible(p)
}

plot_supp_fig4_burnin <- function(states_df, cfg) {
  p <- ggplot2::ggplot(
    states_df,
    ggplot2::aes(.data[["Week"]], .data[["Median"]], colour = .data[["State"]])
  ) +
    ggplot2::geom_line(linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = cfg$T_burn + 1L, linetype = "dashed") +
    ggplot2::facet_wrap(~Age_label, ncol = 1L) +
    ggplot2::theme_classic(base_family = cfg$fig_font_family) +
    ggplot2::labs(x = "Model week (dashed line: start of 2025)", y = "Compartment proportion")
  ggplot2::ggsave(file.path(cfg$paths$figs_supp, "Supplementary_Figure_4.svg"), p, width = 10, height = 11)
  invisible(p)
}

# ---- Main Figure 1: Calibration & Epidemiological Characteristics ----

plot_main_fig1_calibration <- function(fit_bundle, main_res, inputs, cfg) {
  paper_theme <- make_paper_theme(cfg, base_size = 15) +
    ggplot2::theme(panel.spacing = grid::unit(0.25, "lines"))
  lbl <- function(idx) make_panel_label(idx, cfg$panel_label_style)
  A_groups <- length(cfg$age_groups)

  plot_rows <- list()
  for (setting in c("Hospitalisation", "Outpatient/emergency")) {
    hosp <- setting == "Hospitalisation"
    prefix <- if (hosp) "pred_obs_hosp" else "pred_obs_out"
    mat <- fit_bundle$predictions[[prefix]]
    obs <- if (hosp) inputs$obs_in_data else inputs$obs_out_data
    for (a in seq_len(A_groups)) {
      for (w in seq_len(cfg$T_eval)) {
        q <- q_summary(mat[, paste0(prefix, "[", w, ",", a, "]")])
        plot_rows[[length(plot_rows) + 1L]] <- data.frame(
          Setting   = setting,
          Week      = w,
          Age_group = a,
          Age_label = cfg$age_labels[a],
          Observed  = obs[w, a],
          Median    = q[["median"]],
          Lower     = q[["lo"]],
          Upper     = q[["hi"]]
        )
      }
    }
  }
  fit_byage <- dplyr::bind_rows(plot_rows)

  age_colors <- c("#d95f02", "#e6ab02", "#1b9e77", "#7570b3", "#1f78b4")
  fit_byage$Age_label <- factor(fit_byage$Age_label, levels = cfg$age_labels)

  pA <- ggplot2::ggplot(
    fit_byage,
    ggplot2::aes(
      .data[["Week"]],
      .data[["Median"]],
      colour = .data[["Age_label"]],
      fill   = .data[["Age_label"]]
    )
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data[["Lower"]], ymax = .data[["Upper"]]),
      colour = NA, alpha = 0.08
    ) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(ggplot2::aes(y = .data[["Observed"]]), size = 0.8, alpha = 0.8) +
    ggplot2::facet_wrap(~Setting, scales = "free_y") +
    ggplot2::scale_colour_manual(values = age_colors) +
    ggplot2::scale_fill_manual(values = age_colors) +
    paper_theme +
    ggplot2::labs(
      title = lbl(1L), x = "Week of 2025", y = "RSV-positive detections",
      colour = "Age group", fill = "Age group"
    )

  param_age <- dplyr::bind_rows(lapply(c("IHR_a", "OAR_a"), function(prefix) {
    dplyr::bind_rows(lapply(seq_len(A_groups), function(a) {
      q <- q_summary(fit_bundle$draws[[paste0(prefix, "[", a, "]")]])
      data.frame(
        Parameter = prefix,
        Age_group = a,
        Age_label = cfg$age_labels[a],
        Median    = q[["median"]],
        Lower     = q[["lo"]],
        Upper     = q[["hi"]]
      )
    }))
  }))

  plot_age_parameter <- function(name, title_txt) {
    sub_df <- param_age[param_age$Parameter == name, , drop = FALSE]
    ggplot2::ggplot(
      sub_df,
      ggplot2::aes(
        factor(.data[["Age_label"]], levels = cfg$age_labels),
        .data[["Median"]]
      )
    ) +
      ggplot2::geom_pointrange(
        ggplot2::aes(ymin = .data[["Lower"]], ymax = .data[["Upper"]]),
        colour = "#3182bd"
      ) +
      paper_theme +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1)) +
      ggplot2::labs(title = title_txt, x = "Age group", y = name)
  }

  pB <- plot_age_parameter("IHR_a", lbl(2L))
  pC <- plot_age_parameter("OAR_a", lbl(3L))

  beta_summary <- dplyr::bind_rows(lapply(seq_len(cfg$T_eval), function(w) {
    q <- q_summary(
      fit_bundle$draws$beta_mean *
        (1 + fit_bundle$draws$beta_amp * cos(2 * pi * (w - fit_bundle$draws$t_peak) / 52))
    )
    data.frame(Week = w, Median = q[["median"]], Lower = q[["lo"]], Upper = q[["hi"]])
  }))
  pD <- ggplot2::ggplot(beta_summary, ggplot2::aes(.data[["Week"]], .data[["Median"]])) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data[["Lower"]], ymax = .data[["Upper"]]),
      fill = "#3182bd", alpha = 0.2
    ) +
    ggplot2::geom_line(colour = "#3182bd") +
    paper_theme +
    ggplot2::labs(title = lbl(4L), x = "Week", y = "Seasonal\ntransmission rate")

  scalar_summary <- dplyr::bind_rows(lapply(c("beta_mean", "beta_amp", "t_peak"), function(name) {
    q <- q_summary(fit_bundle$draws[[name]])
    data.frame(Parameter = name, Median = q[["median"]], Lower = q[["lo"]], Upper = q[["hi"]])
  }))
  pE <- ggplot2::ggplot(scalar_summary, ggplot2::aes(.data[["Parameter"]], .data[["Median"]])) +
    ggplot2::geom_pointrange(
      ggplot2::aes(ymin = .data[["Lower"]], ymax = .data[["Upper"]]),
      colour = "#3182bd"
    ) +
    ggplot2::facet_wrap(~Parameter, scales = "free") +
    paper_theme +
    ggplot2::theme(
      strip.text   = ggplot2::element_text(size = 12.5),
      axis.text.x  = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank()
    ) +
    ggplot2::labs(title = lbl(5L), x = NULL, y = "Posterior parameter")

  transmission <- summarise_metrics(main_res$transmission, c("Age_group", "Age_label"), "Contribution_pct")
  pF <- ggplot2::ggplot(
    transmission,
    ggplot2::aes(
      factor(.data[["Age_label"]], levels = cfg$age_groups),
      .data[["Contribution_pct_median"]]
    )
  ) +
    ggplot2::geom_col(fill = "#3182bd", width = 0.6) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = .data[["Contribution_pct_lo"]], ymax = .data[["Contribution_pct_hi"]]),
      width = 0.2
    ) +
    paper_theme +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1)) +
    ggplot2::labs(title = lbl(6L), x = "Source age group", y = "Onward\ntransmission (%)")

  fig1 <- patchwork::wrap_plots(
    A = pA + ggplot2::theme(plot.margin = ggplot2::margin(3, 3, 13, 3)),
    B = pB, C = pC, D = pD, E = pE, F = pF,
    design  = "AA\nBC\nDE\nF#",
    widths  = c(1, 1),
    heights = c(1.25, 1, 0.95, 0.95)
  )
  ggplot2::ggsave(file.path(cfg$paths$figs_main, "Figure_1.svg"), fig1, width = 12, height = 12.5)

  if (isTRUE(cfg$export_audit_figures)) {
    ggplot2::ggsave(file.path(cfg$paths$figs_audit, "fig1A_fit_five_ages.svg"), pA, width = 12, height = 5)
    pA_detail <- pA + ggplot2::facet_grid(Setting ~ Age_label, scales = "free_y") +
      ggplot2::theme(legend.position = "none")
    ggplot2::ggsave(file.path(cfg$paths$figs_audit, "fig1A_fit_five_ages_faceted.svg"), pA_detail, width = 15, height = 6)

    obs_age <- inputs$observed |>
      dplyr::group_by(dplyr::across(dplyr::all_of(c("Age_label", "Setting")))) |>
      dplyr::summarise(Positive_Count = sum(.data[["Positive_Count"]]), .groups = "drop")
    cap_txt <- if (isTRUE(inputs$has_negative_tests)) {
      "Recorded RSV-positive cases in Sheet1 (valid negative tests also recorded; complete testing coverage unverified)."
    } else {
      "Sheet1 contains positive records only; testing denominators are unavailable."
    }
    p_obs <- ggplot2::ggplot(
      obs_age,
      ggplot2::aes(
        factor(.data[["Age_label"]], levels = cfg$age_groups),
        .data[["Positive_Count"]],
        fill = .data[["Setting"]]
      )
    ) +
      ggplot2::geom_col(position = "dodge") +
      ggplot2::theme_classic(base_size = 12, base_family = cfg$fig_font_family) +
      ggplot2::theme(legend.position = "bottom") +
      ggplot2::labs(x = "Age group", y = "Recorded RSV-positive cases", fill = NULL, caption = cap_txt)
    ggplot2::ggsave(file.path(cfg$paths$figs_audit, "fig_observed_positive_byage.svg"), p_obs, width = 9, height = 5)
  }

  list(
    fig1           = fig1,
    fit_byage      = fit_byage,
    param_age      = param_age,
    scalar_summary = scalar_summary
  )
}

build_three_group_draws <- function(main_res) {
  raw_paper_burden <- main_res$burden[main_res$burden$Scenario != "S0_Baseline", , drop = FALSE]
  draw_checks <- raw_paper_burden |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("Scenario", "PSA_draw")))) |>
    dplyr::summarise(
      Ages        = dplyr::n_distinct(.data[["Age_group"]]),
      Dose_values = dplyr::n_distinct(.data[["Total_Doses"]]),
      .groups     = "drop"
    )
  if (any(draw_checks$Ages != 5L | draw_checks$Dose_values != 1L) ||
      any(!raw_paper_burden$Age_group %in% 1:5)) {
    stop("Three-group plotting requires complete 5-age-group rows and uniform Total_Doses per draw.")
  }

  raw_paper_burden |>
    dplyr::mutate(
      Paper_age = dplyr::case_when(
        .data[["Age_group"]] == 1L ~ 1L,
        .data[["Age_group"]] %in% 2:4 ~ 2L,
        .data[["Age_group"]] == 5L ~ 3L
      )
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("Scenario", "PSA_draw", "Paper_age")))) |>
    dplyr::summarise(
      Base_Hosp    = sum(.data[["Base_Hosp"]]),
      Base_Outp    = sum(.data[["Base_Outp"]]),
      Int_Hosp     = sum(.data[["Int_Hosp"]]),
      Int_Outp     = sum(.data[["Int_Outp"]]),
      Averted_Hosp = sum(.data[["Averted_Hosp"]]),
      Averted_Outp = sum(.data[["Averted_Outp"]]),
      Total_Doses  = dplyr::first(.data[["Total_Doses"]]),
      .groups      = "drop"
    ) |>
    dplyr::mutate(
      Pct_Hosp = safe_ratio(.data[["Averted_Hosp"]], .data[["Base_Hosp"]]) * 100,
      Pct_Outp = safe_ratio(.data[["Averted_Outp"]], .data[["Base_Outp"]]) * 100
    )
}

# ---- Main Figure 2: Age-Group-Specific Epidemiological Impact ----

plot_main_fig2_burden <- function(paper_group_draws, cfg) {
  base_theme <- make_paper_theme(cfg, base_size = 15)
  lbl <- function(idx) make_panel_label(idx, cfg$panel_label_style)
  strategy_codes <- stats::setNames(paste0("S", seq_along(cfg$scenario_names)), cfg$scenario_names)
  paper_age_labels <- c("Infants (<1 yr)", "Non-target (1 - 64 yrs)", "Older adults (\u2265 65 yrs)")
  age_colours <- stats::setNames(c("#fd8d3c", "#74c476", "#3182bd"), paper_age_labels)

  burden <- summarise_metrics(
    paper_group_draws, c("Scenario", "Paper_age"),
    c("Averted_Hosp", "Averted_Outp", "Pct_Hosp", "Pct_Outp")
  ) |>
    dplyr::mutate(
      Strategy = factor(unname(strategy_codes[.data[["Scenario"]]]), levels = rev(unname(strategy_codes))),
      Age      = factor(paper_age_labels[.data[["Paper_age"]]], levels = paper_age_labels)
    )

  plot_burden <- function(metric, title_txt, xlab, show_y = TRUE) {
    d <- burden |>
      dplyr::mutate(
        Median = .data[[paste0(metric, "_median")]],
        Lower  = .data[[paste0(metric, "_lo")]],
        Upper  = .data[[paste0(metric, "_hi")]]
      )
    is_percent <- startsWith(metric, "Pct_")
    span <- max(c(d$Upper, d$Median, 0)) - min(c(d$Lower, 0))
    if (!is.finite(span) || span <= 0) stop("Invalid x-axis span in Figure 2.")
    d <- d |>
      dplyr::mutate(
        Label_x = pmax(.data[["Upper"]], .data[["Median"]]) + span * 0.012,
        Label = if (is_percent) {
          paste0(formatC(.data[["Median"]], format = "f", digits = 1L), "%")
        } else {
          scales::label_number(accuracy = 1, big.mark = ",")(.data[["Median"]])
        }
      )
    dodge <- ggplot2::position_dodge(width = 0.84, reverse = TRUE)
    ggplot2::ggplot(
      d,
      ggplot2::aes(
        .data[["Median"]], .data[["Strategy"]],
        fill = .data[["Age"]], group = .data[["Age"]]
      )
    ) +
      ggplot2::geom_col(position = dodge, width = 0.78, orientation = "y", colour = "white", linewidth = 0.15) +
      ggplot2::geom_errorbar(
        ggplot2::aes(xmin = .data[["Lower"]], xmax = .data[["Upper"]]),
        orientation = "y", position = dodge, width = 0.34, linewidth = 0.35, colour = "grey20"
      ) +
      ggplot2::geom_text(
        ggplot2::aes(x = .data[["Label_x"]], label = .data[["Label"]]),
        position = dodge, hjust = 0, size = 3.8, family = cfg$fig_font_family, colour = "black"
      ) +
      ggplot2::scale_fill_manual(values = age_colours, drop = FALSE) +
      ggplot2::scale_x_continuous(
        labels = scales::label_number(big.mark = ","),
        limits = c(min(c(d$Lower, 0)) - span * 0.012, max(d$Label_x) + span * 0.18),
        expand = ggplot2::expansion(mult = 0)
      ) +
      base_theme +
      ggplot2::theme(
        axis.text.y  = if (show_y) ggplot2::element_text(size = 15) else ggplot2::element_blank(),
        axis.ticks.y = if (show_y) ggplot2::element_line() else ggplot2::element_blank(),
        plot.margin  = ggplot2::margin(3, if (show_y) 8 else 4, 3, if (show_y) 4 else 8),
        legend.position = "bottom"
      ) +
      ggplot2::labs(title = title_txt, x = xlab, y = NULL, fill = NULL)
  }

  fig2 <- patchwork::wrap_plots(
    A = plot_burden("Averted_Hosp", lbl(1L), "Hospitalisations averted"),
    B = plot_burden("Averted_Outp", lbl(2L), "Outpatient/emergency visits averted", show_y = FALSE),
    C = plot_burden("Pct_Hosp",     lbl(3L), "Hospitalisation reduction (%)"),
    D = plot_burden("Pct_Outp",     lbl(4L), "Outpatient/emergency reduction (%)", show_y = FALSE),
    L = patchwork::guide_area(),
    design  = "AB\nCD\nLL",
    guides  = "collect",
    heights = c(1, 1, 0.11)
  ) +
    patchwork::plot_annotation(
      caption = paste0(
        "Labels show medians; error bars show 95% simulation intervals.\n",
        "Non-target denotes ages 1-64 years."
      ),
      theme = base_theme
    )
  ggplot2::ggsave(file.path(cfg$paths$figs_main, "Figure_2.svg"), fig2, width = 12, height = 8)
  invisible(fig2)
}

# ---- Main Figure 3: Age-Group NNV ----

plot_main_fig3_nnv <- function(paper_group_draws, cfg) {
  base_theme <- make_paper_theme(cfg, base_size = 15)
  strategy_order <- unname(cfg$scenario_label[cfg$scenario_names])
  paper_age_labels <- c("Infants (<1 yr)", "Non-target (1 - 64 yrs)", "Older adults (\u2265 65 yrs)")
  paper_age_strip_labels <- stats::setNames(
    c("Infants\n(<1 yr)", "Non-target\n(1 - 64 yrs)", "Older adults\n(\u2265 65 yrs)"),
    paper_age_labels
  )

  nnv_three_groups <- dplyr::bind_rows(
    nnv_summary(paper_group_draws, c("Scenario", "Paper_age"), "Total_Doses", "Averted_Hosp") |>
      dplyr::mutate(Outcome = "Hospitalisation"),
    nnv_summary(paper_group_draws, c("Scenario", "Paper_age"), "Total_Doses", "Averted_Outp") |>
      dplyr::mutate(Outcome = "Outpatient/emergency")
  )

  nnv <- nnv_three_groups |>
    dplyr::filter(is.finite(.data[["NNV_median"]])) |>
    dplyr::mutate(
      Scenario     = factor(.data[["Scenario"]], levels = cfg$scenario_names),
      Strategy_row = 6L - match(as.character(.data[["Scenario"]]), cfg$scenario_names),
      Age_label    = factor(paper_age_labels[.data[["Paper_age"]]], levels = paper_age_labels),
      Outcome      = factor(
        dplyr::if_else(.data[["Outcome"]] == "Hospitalisation", "Hospitalisation", "Outpatient/Emergency"),
        levels = c("Hospitalisation", "Outpatient/Emergency")
      ),
      Label_x = pmax(.data[["NNV_hi"]], .data[["NNV_median"]]) * 1.16,
      Label   = dplyr::if_else(
        .data[["NNV_median"]] >= 100,
        scales::label_number(accuracy = 1, big.mark = ",")(.data[["NNV_median"]]),
        scales::label_number(accuracy = 0.1, big.mark = ",")(.data[["NNV_median"]])
      )
    )

  if (nrow(nnv) != 30L || any(!is.finite(nnv$NNV_lo) | !is.finite(nnv$NNV_hi)) ||
      any(nnv$NNV_lo < 1 | nnv$NNV_median < 1)) {
    stop("Figure 3 NNV requires 30 valid positive estimates (>= 1) across 3 age groups x 5 strategies x 2 outcomes.")
  }

  fig3 <- ggplot2::ggplot(
    nnv,
    ggplot2::aes(y = .data[["Strategy_row"]], fill = .data[["Scenario"]])
  ) +
    ggplot2::geom_rect(
      ggplot2::aes(
        xmin = 1,
        xmax = .data[["NNV_median"]],
        ymin = .data[["Strategy_row"]] - 0.34,
        ymax = .data[["Strategy_row"]] + 0.34
      ),
      colour = NA
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = .data[["NNV_lo"]], xmax = .data[["NNV_hi"]]),
      orientation = "y", width = 0.24, linewidth = 0.4, colour = "grey15"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = .data[["Label_x"]], label = .data[["Label"]]),
      hjust = 0, size = 3.8, family = cfg$fig_font_family, colour = "black"
    ) +
    ggplot2::facet_grid(
      Age_label ~ Outcome,
      scales   = "free_x",
      switch   = "y",
      labeller = ggplot2::labeller(Age_label = ggplot2::as_labeller(paper_age_strip_labels))
    ) +
    ggplot2::scale_x_log10(
      labels = scales::label_number(big.mark = ","),
      breaks = function(lims) 10^seq(ceiling(log10(max(lims[1L], 1))), floor(log10(lims[2L]))),
      expand = ggplot2::expansion(mult = c(0.015, 0.12))
    ) +
    ggplot2::scale_y_continuous(
      breaks = 1:5, labels = rev(paste0("S", 1:5)),
      limits = c(0.45, 5.55), expand = ggplot2::expansion(mult = 0)
    ) +
    ggplot2::scale_fill_manual(
      values = cfg$scenario_colors[cfg$scenario_names],
      labels = paste0("S", 1:5, ": ", strategy_order),
      drop   = FALSE
    ) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2L, byrow = TRUE)) +
    base_theme +
    ggplot2::theme(
      panel.border       = ggplot2::element_rect(colour = "grey45", fill = NA, linewidth = 0.45),
      panel.spacing.y    = grid::unit(0.16, "lines"),
      panel.spacing.x    = grid::unit(0.28, "lines"),
      strip.placement    = "outside",
      strip.background   = ggplot2::element_rect(fill = "grey95", colour = "grey45"),
      strip.text.y.left  = ggplot2::element_text(angle = 0, size = 12, face = "bold"),
      strip.text.x       = ggplot2::element_text(size = 15, face = "bold"),
      axis.line          = ggplot2::element_blank(),
      axis.ticks.y       = ggplot2::element_blank(),
      axis.text.y        = ggplot2::element_text(size = 15),
      legend.position    = "bottom",
      plot.caption       = ggplot2::element_text(hjust = 0, size = 10.5)
    ) +
    ggplot2::labs(
      x       = "Programme doses per averted age-specific event (log10 scale)",
      y       = NULL,
      fill    = NULL,
      caption = paste0(
        "Bars start at 1 on the log10 axis. Labels: median; error bars: 95% intervals.\n",
        "All displayed estimates use positive averted events. Non-target denotes ages 1-64 years."
      )
    )

  ggplot2::ggsave(file.path(cfg$paths$figs_main, "Figure_3.svg"), fig3, width = 12.8, height = 7.8)
  invisible(fig3)
}

# ---- Main Figure 4: Economic Efficiency, Rankings, and One-Way Tornado ----

plot_main_fig4_economic_sensitivity <- function(paper_bundle, cfg) {
  pv <- paper_bundle$values
  base_theme <- make_paper_theme(cfg, base_size = 15)
  lbl <- function(idx) make_panel_label(idx, cfg$panel_label_style)
  strategy_order <- unname(cfg$scenario_label[cfg$scenario_names])

  eff <- pv$main_total |>
    dplyr::filter(.data[["Scenario"]] != "S0_Baseline") |>
    dplyr::mutate(
      Strategy = factor(unname(cfg$scenario_label[.data[["Scenario"]]]), levels = rev(strategy_order))
    )
  p_eff <- ggplot2::ggplot(
    eff,
    ggplot2::aes(
      .data[["PerDose_MedExp_Averted_median"]],
      .data[["Strategy"]],
      colour = .data[["Scenario"]]
    )
  ) +
    ggplot2::geom_pointrange(
      ggplot2::aes(
        xmin = .data[["PerDose_MedExp_Averted_lo"]],
        xmax = .data[["PerDose_MedExp_Averted_hi"]]
      ),
      orientation = "y"
    ) +
    ggplot2::scale_colour_manual(values = cfg$scenario_colors[cfg$scenario_names], guide = "none") +
    base_theme +
    ggplot2::labs(title = lbl(1L), x = "Gross medical costs averted per programme dose (CNY)", y = NULL)

  ranks <- pv$ranking |>
    dplyr::filter(!is.na(.data[["Rank"]])) |>
    dplyr::mutate(
      Strategy = factor(unname(cfg$scenario_label[.data[["Scenario"]]]), levels = rev(strategy_order)),
      Analysis = factor(.data[["Analysis"]], levels = unique(.data[["Analysis"]]))
    )
  analysis_labels <- c(
    Tier1_PSA_main       = "Main PSA",
    Tier2_Cov_20pct      = "Coverage 20%",
    Tier2_Cov_40pct      = "Coverage 40%",
    Tier2_Cov_60pct      = "Coverage 60%",
    Tier2_Lead_2w        = "Lead 2 wk",
    Tier2_Lead_4w        = "Lead 4 wk",
    Tier2_Lead_6w        = "Lead 6 wk",
    Tier2_Lead_8w        = "Lead 8 wk",
    Tier2_InfantVEs_0pct = "Infant VEs: 0%",
    Tier2_InfantVEs_10pct = "Infant VEs: 10%",
    Tier2_InfantVEs_20pct = "Infant VEs: 20%",
    Tier2_VE_Base        = "VE: base",
    Tier2_VE_High        = "VE: +10 pp",
    Tier2_VE_Low         = "VE: -10 pp",
    Tier3_Cost_Mean      = "Cost: mean",
    Tier3_Cost_Median    = "Cost: median",
    Tier3_Cost_Q1        = "Cost: Q1",
    Tier3_Cost_Q3        = "Cost: Q3"
  )
  rank_colours <- c("1" = "#d73027", "2" = "#f46d43", "3" = "#fdae61", "4" = "#abd9e9", "5" = "#4575b4")

  p_rank <- ggplot2::ggplot(
    ranks,
    ggplot2::aes(.data[["Analysis"]], .data[["Strategy"]], fill = factor(.data[["Rank"]]))
  ) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(
      ggplot2::aes(
        label  = .data[["Rank"]],
        colour = dplyr::if_else(.data[["Rank"]] %in% c(3L, 4L), "#252525", "#FFFFFF")
      ),
      size = 4.1, family = cfg$fig_font_family
    ) +
    ggplot2::scale_fill_manual(values = rank_colours, guide = "none") +
    ggplot2::scale_colour_identity(guide = "none") +
    ggplot2::scale_x_discrete(labels = function(x) unname(analysis_labels[x])) +
    base_theme +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_text(angle = 45, hjust = 1, size = 12),
      axis.text.y  = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      plot.margin  = ggplot2::margin(3, 3, 3, 14)
    ) +
    ggplot2::labs(title = lbl(2L), x = "Scenario and sensitivity analyses", y = NULL)

  dsa <- pv$dsa |>
    dplyr::mutate(
      Label = factor(.data[["Label"]], levels = rev(.data[["Label"]])),
      Family_style = dplyr::if_else(
        .data[["Family"]] == "Posterior bounds",
        "Posterior (95% CrI)",
        "Assumption / empirical"
      ),
      Min = pmin(.data[["Low"]], .data[["High"]]) / 1e6,
      Max = pmax(.data[["Low"]], .data[["High"]]) / 1e6
    )
  family_colours <- c("Posterior (95% CrI)" = "#4d72b0", "Assumption / empirical" = "#c65d3b")
  p_tornado <- ggplot2::ggplot(dsa, ggplot2::aes(y = .data[["Label"]])) +
    ggplot2::geom_segment(
      ggplot2::aes(
        x      = .data[["Min"]],
        xend   = .data[["Max"]],
        yend   = .data[["Label"]],
        colour = .data[["Family_style"]]
      ),
      linewidth = 7
    ) +
    ggplot2::geom_vline(xintercept = unique(dsa$Base) / 1e6, linetype = "dashed") +
    ggplot2::scale_colour_manual(values = family_colours, drop = FALSE) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1L)) +
    base_theme +
    ggplot2::labs(title = lbl(3L), x = "S2 total medical costs averted\n(million CNY)", y = NULL, colour = NULL)

  fig4 <- patchwork::wrap_plots(
    A = p_eff, B = p_rank, C = p_tornado,
    design = "AB\nC#", widths = c(3, 5), heights = c(1.1, 1)
  )
  ggplot2::ggsave(file.path(cfg$paths$figs_main, "Figure_4.svg"), fig4, width = 14.2, height = 8.5)
  invisible(fig4)
}

# ---- Supplementary Figures 5-7: Additional Results ----

plot_supp_results_figures <- function(paper_bundle, main_res, cfg) {
  pv <- paper_bundle$values
  base_theme <- make_paper_theme(cfg, base_size = 15)
  strategy_order <- unname(cfg$scenario_label[cfg$scenario_names])

  weekly <- summarise_metrics(main_res$weekly, c("Week", "Age_label"), c("Base_Hosp", "Base_Outp"))
  p_weekly <- ggplot2::ggplot(
    weekly,
    ggplot2::aes(
      .data[["Week"]],
      .data[["Base_Hosp_median"]],
      colour = factor(.data[["Age_label"]], levels = cfg$age_groups)
    )
  ) +
    ggplot2::geom_line() +
    base_theme +
    ggplot2::labs(x = "Week of 2025", y = "No-intervention hospitalisations", colour = "Age group")
  ggplot2::ggsave(file.path(cfg$paths$figs_supp, "Supplementary_Figure_5.svg"), p_weekly, width = 10, height = 5)

  coverage <- pv$coverage_total |>
    dplyr::mutate(Strategy = unname(cfg$scenario_label[.data[["Scenario"]]]))
  coverage_long <- dplyr::bind_rows(
    dplyr::transmute(
      coverage,
      Coverage = .data[["Coverage"]],
      Strategy = .data[["Strategy"]],
      Outcome  = "Hospitalisations",
      Median   = .data[["Averted_Hosp_median"]],
      Lower    = .data[["Averted_Hosp_lo"]],
      Upper    = .data[["Averted_Hosp_hi"]]
    ),
    dplyr::transmute(
      coverage,
      Coverage = .data[["Coverage"]],
      Strategy = .data[["Strategy"]],
      Outcome  = "Outpatient/emergency",
      Median   = .data[["Averted_Outp_median"]],
      Lower    = .data[["Averted_Outp_lo"]],
      Upper    = .data[["Averted_Outp_hi"]]
    )
  )
  p_cov <- ggplot2::ggplot(
    coverage_long,
    ggplot2::aes(.data[["Coverage"]], .data[["Median"]], colour = .data[["Strategy"]])
  ) +
    ggplot2::geom_line() +
    ggplot2::geom_point() +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = .data[["Lower"]], ymax = .data[["Upper"]]),
      width = 0.015
    ) +
    ggplot2::facet_wrap(~Outcome, scales = "free_y") +
    ggplot2::scale_x_continuous(
      breaks = cfg$coverage_grid,
      labels = scales::label_percent(accuracy = 1)
    ) +
    ggplot2::scale_y_continuous(labels = scales::label_number(big.mark = ",")) +
    base_theme +
    ggplot2::labs(x = "Requested programme coverage", y = "Events averted", colour = NULL)
  ggplot2::ggsave(file.path(cfg$paths$figs_supp, "Supplementary_Figure_6.svg"), p_cov, width = 12, height = 6)

  nnv_total <- pv$nnv_total |>
    dplyr::filter(.data[["Scenario"]] != "S0_Baseline", is.finite(.data[["NNV_median"]])) |>
    dplyr::mutate(
      Strategy = factor(unname(cfg$scenario_label[.data[["Scenario"]]]), levels = strategy_order)
    )
  p_nnv_total <- ggplot2::ggplot(
    nnv_total,
    ggplot2::aes(.data[["NNV_median"]], .data[["Strategy"]])
  ) +
    ggplot2::geom_pointrange(
      ggplot2::aes(xmin = .data[["NNV_lo"]], xmax = .data[["NNV_hi"]]),
      orientation = "y"
    ) +
    ggplot2::facet_wrap(~Outcome, scales = "free_x") +
    base_theme +
    ggplot2::labs(x = "Programme doses per averted event", y = NULL)
  ggplot2::ggsave(file.path(cfg$paths$figs_supp, "Supplementary_Figure_7.svg"), p_nnv_total, width = 12, height = 5)

  if (isTRUE(cfg$export_audit_figures)) {
    baseline_age <- pv$main_byage[pv$main_byage$Scenario == "S0_Baseline", , drop = FALSE]
    baseline_long <- dplyr::bind_rows(
      dplyr::transmute(
        baseline_age,
        Age_label = .data[["Age_label"]],
        Outcome   = "Hospitalisations",
        Median    = .data[["Base_Hosp_median"]],
        Lower     = .data[["Base_Hosp_lo"]],
        Upper     = .data[["Base_Hosp_hi"]]
      ),
      dplyr::transmute(
        baseline_age,
        Age_label = .data[["Age_label"]],
        Outcome   = "Outpatient/emergency",
        Median    = .data[["Base_Outp_median"]],
        Lower     = .data[["Base_Outp_lo"]],
        Upper     = .data[["Base_Outp_hi"]]
      )
    )
    p_base <- ggplot2::ggplot(
      baseline_long,
      ggplot2::aes(factor(.data[["Age_label"]], levels = cfg$age_groups), .data[["Median"]])
    ) +
      ggplot2::geom_col(fill = "#3182bd") +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = .data[["Lower"]], ymax = .data[["Upper"]]),
        width = 0.2
      ) +
      ggplot2::facet_wrap(~Outcome, scales = "free_y") +
      ggplot2::scale_y_continuous(labels = scales::label_number(big.mark = ",")) +
      base_theme +
      ggplot2::labs(x = "Age group", y = "Modelled baseline events over 52 weeks")
    ggplot2::ggsave(file.path(cfg$paths$figs_audit, "fig_baseline_burden_byage.svg"), p_base, width = 11, height = 5)
  }

  invisible(list(supp5 = p_weekly, supp6 = p_cov, supp7 = p_nnv_total))
}
