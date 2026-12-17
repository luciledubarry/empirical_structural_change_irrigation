# //////////////////////////////////////////////////////////////////////
# Functions for DiD regressions ----------------------------------------
# //////////////////////////////////////////////////////////////////////

# /////////////////////////////////////////////////////////////
# Baseline: without spatial heterogeneity ---------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Descriptive statistics---------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ~~~~ Tables ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Functions for parameters
stars_p <- function(p) {
  case_when(
    is.na(p) ~ "",
    p < 0.01 ~ "***",
    p < 0.05 ~ "**",
    p < 0.10 ~ "*",
    TRUE     ~ ""
  )
}

calc_pval <- function(x, g, var_equal = FALSE) {
  ok <- !is.na(x) & !is.na(g)
  x <- x[ok]; g <- g[ok]
  if (length(unique(g)) < 2L) return(NA_real_)
  tryCatch(t.test(x ~ g, var.equal = var_equal)$p.value,
           error = function(e) NA_real_)
}

safe_mean <- function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}


# Fonction pour calculer la table par année (niveaux ou IHS)
make_year_diff_table <- function(df, vars_named) {
  df |>
    select(zone_stable, annee_num, groupe, all_of(names(vars_named))) |>
    pivot_longer(
      cols      = all_of(names(vars_named)),
      names_to  = "var_code",
      values_to = "val"
    ) |>
    mutate(secteur = factor(vars_named[var_code], levels = unname(vars_named))) |>
    group_by(secteur, annee_num) |>
    summarise(
      n_ctrl    = sum(groupe == "Controls" & !is.na(val)),
      moy_ctrl  = mean(val[groupe == "Controls"], na.rm = TRUE),
      sd_ctrl   = sd(val[groupe == "Controls"],   na.rm = TRUE),
      n_treat   = sum(groupe == "Treated" & !is.na(val)),
      moy_treat = mean(val[groupe == "Treated"],   na.rm = TRUE),
      sd_treat  = sd(val[groupe == "Treated"],     na.rm = TRUE),
      diff      = moy_treat - moy_ctrl,
      # Différence normalisée (Imbens & Wooldridge) : insensible à la taille d'échantillon
      diff_norm = (moy_treat - moy_ctrl) / sqrt((sd_treat^2 + sd_ctrl^2) / 2),
      p_val     = calc_pval(val, groupe),
      signif    = stars_p(p_val),
      .groups   = "drop"
    )
}


# Mise en forme pour la moyenne par année et par secteur 
# (1 ligne = 1 année x 1 secteur)
fmt_year_table <- function(tab, digits = 1) {
  fmt <- paste0("%.", digits, "f")
  tab |>
    transmute(
      Secteur   = secteur,
      Annee     = annee_num,
      Controles = sprintf(paste0(fmt, " (", fmt, ")"), moy_ctrl, sd_ctrl),
      Traites   = sprintf(paste0(fmt, " (", fmt, ")"), moy_treat, sd_treat),
      Diff      = sprintf(paste0("%+.", digits, "f%s"), diff, signif),
      Diff_norm = sprintf("%+.2f", diff_norm),
      p_val     = if_else(is.na(p_val), "",
                          if_else(p_val < 0.001, "<0.001", sprintf("%.3f", p_val)))
    )
}

# Fonction pour construire le tableau de comparaison entre contrôles et traités
# au niveau communal (1 ligne par commune)

# init_vars : variables évaluées à year_init
# mean_vars : variables moyennées sur toute la période (optionnel)
make_balance_table <- function(df,
                               init_vars,
                               mean_vars = NULL,
                               year_init = 1968,
                               digits    = 2,
                               csv_path  = NULL,
                               tex_path  = NULL,
                               tex_label = "tab:desc_balance_ctrl") {
  all_labels <- c(init_vars, mean_vars)
  init_cols  <- names(init_vars)
  mean_cols  <- if (length(mean_vars) > 0) names(mean_vars) else character(0)
  
  # 1) Base communale (1 ligne / commune) : garantit la valeur exacte de year_init
  comm <- df |>
    summarise(
      across(all_of(init_cols), ~ .x[annee_num == year_init][1]),
      across(all_of(mean_cols), safe_mean),
      .by = c(zone_stable, groupe)
    )
  
  # 2) Calcul des moyennes, différences normalisées (Imbens-Wooldridge) et p-values
  tab_raw <- comm |>
    pivot_longer(all_of(names(all_labels)), names_to = "var_code", values_to = "val") |>
    mutate(variable = factor(all_labels[var_code], levels = unname(all_labels))) |>
    summarise(
      n_ctrl    = sum(groupe == "Controls" & !is.na(val)),
      moy_ctrl  = mean(val[groupe == "Controls"], na.rm = TRUE),
      sd_ctrl   = sd(val[groupe == "Controls"],   na.rm = TRUE),
      n_treat   = sum(groupe == "Treated" & !is.na(val)),
      moy_treat = mean(val[groupe == "Treated"],   na.rm = TRUE),
      sd_treat  = sd(val[groupe == "Treated"],     na.rm = TRUE),
      diff      = moy_treat - moy_ctrl,
      diff_norm = (moy_treat - moy_ctrl) / sqrt((sd_treat^2 + sd_ctrl^2) / 2),
      p_val     = calc_pval(val, groupe),
      signif    = stars_p(p_val),
      .by       = variable
    ) |>
    arrange(variable)
  
  fmt <- paste0("%.", digits, "f")
  tab_fmt <- tab_raw |>
    transmute(
      Variable  = variable,
      Controles = sprintf(paste0(fmt, " (", fmt, ")"), moy_ctrl, sd_ctrl),
      Traites   = sprintf(paste0(fmt, " (", fmt, ")"), moy_treat, sd_treat),
      Diff      = sprintf(paste0("%+.", digits, "f%s"), diff, signif),
      Diff_norm = sprintf("%+.2f", diff_norm),
      p_val     = if_else(is.na(p_val), "",
                          if_else(p_val < 0.001, "<0.001", sprintf("%.3f", p_val)))
    )
  
  n_c <- sum(comm$groupe == "Controls")
  n_t <- sum(comm$groupe == "Treated")
  
  cat(sprintf("\n--- TABLEAU D'ÉQUILIBRE DES CONTRÔLES (%d Contrôles vs %d Traités) ---\n", n_c, n_t))
  print(knitr::kable(tab_fmt, align = "lrrrrr"))
  
  # 3) Exports (ignorés si NULL)
  if (!is.null(csv_path)) {
    write.csv(tab_raw, csv_path, row.names = FALSE)
  }
  if (!is.null(tex_path)) {
    writeLines(
      as.character(knitr::kable(
        tab_fmt,
        format    = "latex",
        booktabs  = TRUE,
        col.names = c("Variable", "Contrôles : Moy. (ET)", "Traités : Moy. (ET)",
                      "Diff. (T - C)", "Diff. norm.", "p-val"),
        caption   = sprintf("Comparaison des caractéristiques initiales et contrôles (%d contrôles vs %d traités)", n_c, n_t),
        label     = tex_label
      )),
      tex_path
    )
  }
  
  invisible(list(comm = comm, raw = tab_raw, fmt = tab_fmt, n_ctrl = n_c, n_treat = n_t))
}

# Tableau descriptif par panels : Contrôles vs Traités, à l'année year_init
# panels     : liste nommée de vecteurs nommés (code_variable = "libellé"), 1 élément par panel
# digits     : décimales (scalaire, ou un par panel)
# digits_var : surcharge des décimales pour certaines variables (c(code = n))
# var_equal  : FALSE = test de Welch (défaut de t.test), TRUE = Student classique
make_desc_table <- function(df,
                            panels,
                            year_init  = 1968,
                            digits     = 2,
                            digits_var = numeric(0),
                            var_equal  = FALSE,
                            csv_path   = NULL,
                            tex_path   = NULL,
                            caption    = NULL,
                            tex_label  = "tab:desc_baseline") {
  
  digits     <- rep_len(digits, length(panels))
  all_labels <- unlist(unname(panels))                       # code -> libellé
  panel_id   <- setNames(rep(seq_along(panels), lengths(panels)), names(all_labels))
  col_names  <- c("Variable", "Controls: Mean (SD)", "Treated: Mean (SD)",
                  "Diff. (T - C)", "Norm. diff.", "p-value")
  
  # 1) Une ligne par commune, valeur à l'année de référence
  comm <- df |>
    summarise(
      across(all_of(names(all_labels)), ~ .x[annee_num == year_init][1]),
      .by = c(zone_stable, groupe)
    )
  
  # 2) Moyennes, ET, différence normalisée et p-value
  tab_raw <- comm |>
    pivot_longer(all_of(names(all_labels)), names_to = "var_code", values_to = "val") |>
    summarise(
      n_ctrl    = sum(groupe == "Controls" & !is.na(val)),
      moy_ctrl  = mean(val[groupe == "Controls"], na.rm = TRUE),
      sd_ctrl   = sd(val[groupe == "Controls"],   na.rm = TRUE),
      n_treat   = sum(groupe == "Treated" & !is.na(val)),
      moy_treat = mean(val[groupe == "Treated"],  na.rm = TRUE),
      sd_treat  = sd(val[groupe == "Treated"],    na.rm = TRUE),
      diff      = moy_treat - moy_ctrl,
      diff_norm = diff / sqrt((sd_treat^2 + sd_ctrl^2) / 2),
      p_val     = calc_pval(val, groupe, var_equal = var_equal),
      .by       = var_code
    ) |>
    mutate(
      panel    = names(panels)[panel_id[var_code]],
      variable = unname(all_labels[var_code]),
      signif   = stars_p(p_val)
    ) |>
    arrange(match(var_code, names(all_labels)))
  
  # 3) Mise en forme (décimales par panel, avec surcharge possible par variable)
  d    <- digits[panel_id[tab_raw$var_code]]
  d_ov <- digits_var[tab_raw$var_code]
  d    <- unname(ifelse(is.na(d_ov), d, d_ov))
  
  tab_fmt <- tab_raw |>
    transmute(
      panel,
      Variable  = variable,
      Controls  = sprintf("%.*f (%.*f)", d, moy_ctrl,  d, sd_ctrl),
      Treated   = sprintf("%.*f (%.*f)", d, moy_treat, d, sd_treat),
      Diff      = sprintf("%+.*f%s", d, diff, signif),
      Norm_diff = sprintf("%+.2f", diff_norm),
      p_value   = if_else(is.na(p_val), "",
                          if_else(p_val < 0.001, "<0.001", sprintf("%.3f", p_val)))
    )
  
  # Lignes d'en-tête de panel
  blank <- \(p) tibble::tibble(Variable = p, Controls = "", Treated = "",
                               Diff = "", Norm_diff = "", p_value = "")
  tab_out <- bind_rows(lapply(names(panels), \(p) {
    bind_rows(blank(p), tab_fmt |> filter(panel == p) |> select(-panel))
  }))
  
  n_c <- sum(comm$groupe == "Controls")
  n_t <- sum(comm$groupe == "Treated")
  
  cat(sprintf("\n--- DESCRIPTIVE STATISTICS %d (%d Controls vs %d Treated) ---\n",
              year_init, n_c, n_t))
  print(knitr::kable(tab_out, align = "lrrrrr", col.names = col_names))
  
  # 4) Exports
  if (!is.null(csv_path)) write.csv(tab_raw, csv_path, row.names = FALSE)
  
  if (!is.null(tex_path)) {
    if (is.null(caption)) {
      caption <- sprintf(
        paste0("Descriptive statistics in %d: never-irrigated communes (%d) versus treated communes (%d). ",
               "Standard deviations in parentheses. The p-value comes from a two-sample t-test (%s). ",
               "Norm. diff. is the normalized difference of Imbens and Wooldridge. ",
               "Stars: * p below 0.10, ** p below 0.05, *** p below 0.01."),
        year_init, n_c, n_t, if (var_equal) "Student" else "Welch")
    }
    writeLines(
      as.character(knitr::kable(
        tab_out, format = "latex", booktabs = TRUE, linesep = "",
        align = "lrrrrr", col.names = col_names,
        caption = caption, label = tex_label
      )),
      tex_path
    )
  }
  
  invisible(list(comm = comm, raw = tab_raw, fmt = tab_out, n_ctrl = n_c, n_treat = n_t))
}

# ~~~~ Figures ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

save_trend_plot <- function(df, y_var, title, y_lab, filename,
                            hline = NULL, y_labels = NULL) {
  p <- ggplot(df, aes(x = annee_num, y = .data[[y_var]], color = cohorte_grp))
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dotted", color = "grey55")
  p <- p +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2) +
    facet_wrap(~ secteur, scales = "free_y", ncol = 2) +
    scale_color_manual(values = pal_cohort) +
    labs(title = title, x = "Year", y = y_lab, color = NULL) +
    theme_did
  if (!is.null(y_labels)) p <- p + scale_y_continuous(labels = y_labels)
  
  print(p)
  ggsave(file.path(folder_graph, filename), p, width = 9.5, height = 6.5, dpi = 300, bg = "white")
  invisible(p)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Verify parallel trend assumption ----------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ~~~~ Tables ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Run DiD regressions with already defined parameters (setFixest_fml)
run_did <- function(data = panel_did,
                    treat_var = "treat_period",
                    ref_p = -1,
                    cond = TRUE,
                    ...) {
  
  # Formula set with setFixest_fml(): conditional on controls (cond = TRUE) or not
  fml_str <- if (cond) {
    sprintf("..y ~ sunab(%s, year_id, ref.p = %d) + ..meteo | ..fe_cond", treat_var, ref_p)
  } else {
    sprintf("..y ~ sunab(%s, year_id, ref.p = %d) | ..fe_base", treat_var, ref_p)
  }
  
  feols(as.formula(fml_str), data = data, cluster = ~DEP, ...)
}

check_bal <- function(df, label) {
  df |>
    summarise(
      echantillon = label,
      across(
        c(population_totale_1968, log_employment, agriculture_share_1968, log_agriculture),
        ~ {
          m1 <- mean(.x[is_treated], na.rm = TRUE)
          m0 <- mean(.x[!is_treated], na.rm = TRUE)
          s1 <- sd(.x[is_treated], na.rm = TRUE)
          s0 <- sd(.x[!is_treated], na.rm = TRUE)
          (m1 - m0) / sqrt((s1^2 + s0^2) / 2)
        }
      )
    )
}

print_wald_pre <- function(mod_list, label = NULL, ...) {
  if (!is.null(label)) cat(sprintf("\n--- Test F pré-tendances : %s ---\n", label))
  for (m in mod_list) {
    dv  <- as.character(m$fml)[2]
    res <- wald_sunab_pre(m, ...)
    cat(sprintf("%-16s | F(%d, %d) = %5.2f | p = %.4f\n",
                dv, res$df1, res$df2, res$F_stat, res$p_val))
  }
}

# ~~~~ Figures ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

plot_did_event_study <- function(mod_list,
                                 outcome_labels = c(
                                   log_employment  = "Total employment",
                                   log_agriculture = "Agriculture",
                                   log_industry    = "Industry",
                                   log_services    = "Services"
                                 ),
                                 f_tests   = NULL,
                                 auto_wald = TRUE,
                                 ref_p     = -1,
                                 y_lab     = "Estimated effect on employment (IHS)",
                                 x_lab     = sprintf("Census waves relative to first irrigation point (ref. = %d)", ref_p),
                                 scales    = "free_y",
                                 ncol      = 2,
                                 save_path = NULL,
                                 width     = 10,
                                 height    = 7,
                                 dpi       = 300) {
  
  # Gérer le cas d'un modèle unique vs fixest_multi
  if (inherits(mod_list, "fixest")) mod_list <- list(mod_list)
  
  # Extraction des coefficients agrégés et IC à 95 %
  es_df <- dplyr::bind_rows(lapply(seq_along(mod_list), function(i) {
    mod     <- mod_list[[i]]
    dep_var <- as.character(mod$fml)[2]
    
    ct      <- as.data.frame(summary(mod, agg = "period")$coeftable)
    ct$term <- rownames(ct)
    
    df_t   <- fixest::degrees_freedom(mod, type = "t")
    t_crit <- stats::qt(0.975, df = df_t)
    
    df_i <- ct |>
      dplyr::filter(grepl("::-?[0-9]+$", term)) |>
      dplyr::transmute(
        dep_var    = dep_var,
        rel_period = as.numeric(sub(".*::", "", term)),
        estimate   = Estimate,
        se         = `Std. Error`,
        ci_low     = estimate - t_crit * se,
        ci_high    = estimate + t_crit * se,
        is_ref     = FALSE
      )
    
    dplyr::bind_rows(
      df_i,
      tibble::tibble(
        dep_var = dep_var, rel_period = ref_p,
        estimate = 0, se = 0, ci_low = 0, ci_high = 0, is_ref = TRUE
      )
    )
  }))
  
  # Ordonner les panneaux selon outcome_labels
  es_df <- es_df |>
    dplyr::mutate(
      outcome = factor(
        ifelse(dep_var %in% names(outcome_labels), outcome_labels[dep_var], dep_var),
        levels = unname(outcome_labels)
      )
    )
  
  # Calcul automatique des tests F si non fournis manuellement
  if (is.null(f_tests) && auto_wald) {
    f_tests <- dplyr::bind_rows(lapply(seq_along(mod_list), function(i) {
      mod <- mod_list[[i]]
      dv  <- as.character(mod$fml)[2]
      res <- wald_sunab_pre(mod, ref_p = ref_p)
      tibble::tibble(dep_var = dv, F_stat = res$F_stat, p_val = res$p_val)
    }))
  }
  
  # Construction du graphique
  p <- ggplot2::ggplot(es_df, ggplot2::aes(x = rel_period, y = estimate)) +
    ggplot2::geom_hline(yintercept = 0, color = "grey40", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = -0.5, linetype = "dashed", color = "grey50", linewidth = 0.5) +
    ggplot2::geom_errorbar(
      data = es_df |> dplyr::filter(!is_ref),
      ggplot2::aes(ymin = ci_low, ymax = ci_high),
      width = 0.22, linewidth = 0.45, color = "#1f4e79"
    ) +
    ggplot2::geom_point(
      ggplot2::aes(shape = is_ref, fill = is_ref),
      size = 2.1, color = "#1f4e79", stroke = 0.7
    ) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), guide = "none") +
    ggplot2::scale_fill_manual(values = c(`FALSE` = "#1f4e79", `TRUE` = "white"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(min(es_df$rel_period), max(es_df$rel_period), by = 1)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.06, 0.16))) +
    ggplot2::facet_wrap(~ outcome, ncol = ncol, scales = scales) +
    ggplot2::labs(x = x_lab, y = y_lab) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      strip.background   = ggplot2::element_rect(fill = "grey95", color = "grey70"),
      strip.text         = ggplot2::element_text(face = "bold", size = 10.5),
      axis.title         = ggplot2::element_text(size = 10.5),
      axis.text          = ggplot2::element_text(size = 9)
    )
  
  # Ajout des étiquettes de test F (si présentes)
  if (!is.null(f_tests)) {
    f_tests_clean <- f_tests |>
      dplyr::mutate(
        outcome = factor(
          ifelse(dep_var %in% names(outcome_labels), outcome_labels[dep_var], dep_var),
          levels = unname(outcome_labels)
        ),
        p_txt = ifelse(p_val < 0.001, "p < 0.001", sprintf("p = %.3f", p_val)),
        label = sprintf("Pre-trend F = %.2f (%s)", F_stat, p_txt)
      )
    
    p <- p + ggplot2::geom_label(
      data = f_tests_clean,
      ggplot2::aes(x = -Inf, y = Inf, label = label),
      hjust = -0.05, vjust = 1.35, size = 3.0,
      fill = "white", alpha = 0.85, label.size = 0.25,
      color = "grey20", inherit.aes = FALSE
    )
  }
  
  # Export automatique si un chemin est précisé
  if (!is.null(save_path)) {
    ggplot2::ggsave(filename = save_path, plot = p, width = width, height = height, dpi = dpi)
  }
  
  return(p)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- Results with treatment intensity ----------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Compares municipalities that reach >= k irrigation points against never-treated units
run_intensity_did <- function(df, k_thresh, outcomes, cond = FALSE) {
  
  # 1. Identify when municipalities exceed k irrigation points
  treat_k <- df |>
    filter(!is.na(nb_points_IRR) & nb_points_IRR >= k_thresh) |>
    summarise(treat_period_k = min(year_id), .by = zone_stable)
  
  df_k <- df |>
    select(-any_of("treat_period_k")) |>
    left_join(treat_k, by = "zone_stable") |>
    # Keep municipalities with >=k irrigation points and never-treated
    filter((!is.na(treat_period_k) & treat_period_k > 1L) | !is_treated) |>
    mutate(treat_period_k = coalesce(as.integer(treat_period_k), 10000L))
  
  # 2. Select dependent variables
  lhs <- if (length(outcomes) > 1) {
    paste0("c(", paste(outcomes, collapse = ", "), ")")
  } else {
    outcomes
  }
  
  # 3. Formula with setFixest_fml(): without controls per default, or conditional to controls (cond = TRUE)
  rhs <- if (cond) {
    "sunab(treat_period_k, year_id, ref.p = -1) + ..meteo | ..fe_cond"
  } else {
    "sunab(treat_period_k, year_id, ref.p = -1) | ..fe_base"
  }
  
  fml <- as.formula(paste(lhs, "~", rhs))
  environment(fml) <- globalenv()
  
  feols(fml, data = df_k, cluster = ~DEP, mem.clean = TRUE)
}

# /////////////////////////////////////////////////////////////
# Honest DiD + Test F joint for pre-trends --------------------
# /////////////////////////////////////////////////////////////

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 1. Extraire les coefficients agrégés sunab() ----------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Renvoie les coefficients agrégés par période sur la fenêtre [t_win, t_max]

# Remarque : passer `data = panel_did` si `mod` a été rechargé via readRDS()
#            dans une nouvelle session (requis par model.matrix()).

# 1. Extraction exacte des coefficients (A b) et VCOV agrégée (A V A')
extract_sunab <- function(mod, ref_p = -1, t_min = -Inf, t_max = Inf,
                          data = NULL, check_grid = FALSE) {
  b_raw <- mod$coefficients
  V_raw <- as.matrix(stats::vcov(mod))
  
  sunab_agg <- mod$model_matrix_info$sunab$agg_period
  if (is.null(sunab_agg)) {
    stop("Ce modèle ne contient pas de terme sunab().", call. = FALSE)
  }
  
  sunab_names <- names(b_raw)[grepl(sunab_agg, names(b_raw), perl = TRUE)]
  sunab_names <- intersect(sunab_names, rownames(V_raw))
  sunab_names <- sunab_names[!is.na(b_raw[sunab_names])]
  if (length(sunab_names) == 0) {
    stop("Aucun terme cohorte x période trouvé dans mod$coefficients.", call. = FALSE)
  }
  
  b_s   <- b_raw[sunab_names]
  V_s   <- V_raw[sunab_names, sunab_names, drop = FALSE]
  rel_p <- as.numeric(sub("^[^:]+::(-?[0-9]+):.*$", "\\1", sunab_names))
  
  X_s <- if (is.null(data)) {
    stats::model.matrix(mod)[, sunab_names, drop = FALSE]
  } else {
    stats::model.matrix(mod, data = data)[, sunab_names, drop = FALSE]
  }
  w_raw <- if (is.null(mod$weights)) {
    colSums(X_s != 0)
  } else {
    colSums(mod$weights * (X_s != 0))
  }
  
  periods <- sort(unique(rel_p[rel_p != ref_p & rel_p >= t_min & rel_p <= t_max]))
  if (length(periods) == 0) {
    stop("Aucune période dynamique trouvée dans la fenêtre demandée.", call. = FALSE)
  }
  
  pre  <- periods[periods < 0]
  post <- periods[periods >= 0]
  
  if (check_grid) {
    if (ref_p != -1) {
      stop("HonestDiD exige ref_p = -1.", call. = FALSE)
    }
    if (length(pre) == 0 || length(post) == 0) {
      stop("La fenêtre doit contenir au moins une période pré et une période post.", call. = FALSE)
    }
    if (max(pre) != -2 || min(post) != 0) {
      stop("La fenêtre doit inclure t = -2 (avant ref_p = -1) et commencer à t = 0 en post.", call. = FALSE)
    }
    if (any(diff(pre) != 1) || any(diff(post) != 1)) {
      stop("Périodes non consécutives dans la fenêtre : HonestDiD exige une grille régulière.", call. = FALSE)
    }
  }
  
  A <- matrix(0, nrow = length(periods), ncol = length(sunab_names))
  for (k in seq_along(periods)) {
    idx_k <- which(rel_p == periods[k])
    A[k, idx_k] <- w_raw[idx_k] / sum(w_raw[idx_k])
  }
  
  list(
    periods = periods,
    betahat = stats::setNames(as.vector(A %*% b_s), paste0("t=", periods)),
    sigma   = A %*% V_s %*% t(A),
    n_pre   = length(pre),
    n_post  = length(post),
    df2     = fixest::degrees_freedom(mod, type = "t")
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 2. Compute aggregated F joint test --------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# H0 : tous les coefficients pré sont nuls.
# (df1 = nb de périodes pré)

wald_sunab_pre <- function(mod, ref_p = -1, t_min = -Inf, t_max = Inf, data = NULL) {
  es <- extract_sunab(
    mod, ref_p = ref_p, t_min = t_min, t_max = t_max,
    data = data, check_grid = FALSE
  )
  
  i <- which(es$periods < 0)
  if (length(i) == 0) {
    stop("Aucune période pré-traitement dans la fenêtre demandée.", call. = FALSE)
  }
  
  b <- es$betahat[i]
  V <- es$sigma[i, i, drop = FALSE]
  
  W <- tryCatch(
    as.numeric(crossprod(b, solve(V, b))),
    error = function(e) {
      stop("VCOV des leads agrégés singulière : test F impossible.", call. = FALSE)
    }
  )
  
  df1    <- length(i)
  F_stat <- W / df1
  p_val  <- stats::pf(F_stat, df1 = df1, df2 = es$df2, lower.tail = FALSE)
  
  list(
    F_stat = F_stat,
    df1    = df1,
    df2    = es$df2,
    p_val  = p_val,
    b_agg  = b,
    se_agg = stats::setNames(sqrt(diag(V)), names(b))
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## ---- 3. Honest DiD -----------------------------------------
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Helpers (formatage IC et breakdown sur grille)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

fmt_ci <- function(lb, ub) sprintf("[%.3f, %.3f]", lb, ub)

ci_at <- function(res, col, value) {
  r <- res[abs(res[[col]] - value) < 1e-8, , drop = FALSE]
  if (nrow(r) == 0) {
    warning(sprintf("%s = %g absent de la grille.", col, value), call. = FALSE)
    return(NA_character_)
  }
  fmt_ci(r$lb[1], r$ub[1])
}

breakdown_label <- function(res, col, orig = NULL) {
  if (!is.null(orig) && orig$lb[1] <= 0 && orig$ub[1] >= 0) {
    return("non signif. (base)")
  }
  
  grid  <- sort(unique(res[[col]]))
  has0  <- res$lb <= 0 & res$ub >= 0
  first <- if (any(has0)) min(res[[col]][has0]) else NA_real_
  
  if (is.na(first)) return(sprintf("> %g", max(grid)))
  if (first == min(grid)) {
    if (!is.null(orig) && min(grid) > 0) return(sprintf("(0, %g]", first))
    return(sprintf("IC contient 0 dès %s = %g", col, first))
  }
  sprintf("(%g, %g]", max(grid[grid < first]), first)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Honest DiD sur une fenêtre précise
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_honest_target <- function(mod,
                              outcome_label,
                              target_label,
                              post_weights,
                              t_min = -5,
                              t_max = 3,
                              Mbar_grid = c(0.1, 0.2, 0.3, 0.5, 1),
                              M_grid    = c(0, 0.005, 0.01, 0.02),
                              Mbar_ref  = 0.5,
                              gridPoints = 500,
                              data = NULL) {
  
  es <- extract_sunab(
    mod, ref_p = -1, t_min = t_min, t_max = t_max,
    data = data, check_grid = TRUE
  )
  stopifnot(length(post_weights) == es$n_post)
  
  b_w <- unname(es$betahat)
  V_w <- es$sigma
  
  # IC original (tendances parallèles exactes)
  orig <- HonestDiD::constructOriginalCS(
    betahat        = b_w,
    sigma          = V_w,
    numPrePeriods  = es$n_pre,
    numPostPeriods = es$n_post,
    l_vec          = post_weights
  )
  
  # Relative Magnitudes (Delta^RM)
  res_rm <- HonestDiD::createSensitivityResults_relativeMagnitudes(
    betahat        = b_w,
    sigma          = V_w,
    numPrePeriods  = es$n_pre,
    numPostPeriods = es$n_post,
    Mbarvec        = Mbar_grid,
    l_vec          = post_weights,
    gridPoints     = gridPoints
  )
  
  # Smoothness (Delta^SD, FLCI)
  res_sd <- HonestDiD::createSensitivityResults(
    betahat        = b_w,
    sigma          = V_w,
    numPrePeriods  = es$n_pre,
    numPostPeriods = es$n_post,
    Mvec           = M_grid,
    l_vec          = post_weights
  )
  
  post_idx <- es$n_pre + seq_len(es$n_post)
  
  list(
    summary = tibble::tibble(
      outcome    = outcome_label,
      target     = target_label,
      est        = sum(post_weights * b_w[post_idx]),
      ci_base    = fmt_ci(orig$lb, orig$ub),
      ci_rm_ref  = ci_at(res_rm, "Mbar", Mbar_ref),
      mbar_break = breakdown_label(res_rm, "Mbar", orig = orig),
      ci_sd_0    = ci_at(res_sd, "M", 0),
      m_break    = breakdown_label(res_sd, "M")
    ),
    orig = orig,
    rm   = res_rm,
    sd   = res_sd
  )
}

# /////////////////////////////////////////////////////////////
# Entropy balancing -------------------------------------------
# /////////////////////////////////////////////////////////////

check_bal_weighted <- function(df, vars, w_col = NULL, label = "") {
  df |>
    summarise(
      echantillon = label,
      across(all_of(vars), ~ {
        w <- if (is.null(w_col)) rep(1, length(.x)) else df[[w_col]]
        t_idx <- is_treated & !is.na(.x)
        c_idx <- !is_treated & !is.na(.x)
        
        m1 <- stats::weighted.mean(.x[t_idx], w[t_idx])
        m0 <- stats::weighted.mean(.x[c_idx], w[c_idx])
        v1 <- sum(w[t_idx] * (.x[t_idx] - m1)^2) / sum(w[t_idx])
        v0 <- sum(w[c_idx] * (.x[c_idx] - m0)^2) / sum(w[c_idx])
        (m1 - m0) / sqrt((v1 + v0) / 2)
      })
    )
}
