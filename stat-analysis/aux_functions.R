# Load required packages for functions
library(brms)
library(dplyr)
library(tidyr)
library(knitr)
library(patchwork)
library(ggplot2)
library(tidybayes)
library(tibble)
library(stringr)
library(scales)
library(ggrepel) # Formats text labels cleanly without overlapping
#library(corrplot)
#library(readr)
#library(VIM)
#library(kableExtra)
#library(purrr)
#library(tibble)

# VARIABLES

var_labels <- c(
  "mean_typ_person_z" = "Person\ntypicality",
  "mean_typ_scene_z"  = "Scene\ntypicality",
  "mean_typ_person_z:mean_typ_scene_z"  = "Scene:Person typicality",
  "rn_log_freq_z"     = "Role noun\nlog frequency",
  "is_role_noun"      = "Is role noun"
)

model_meta <- tibble::tribble(
  ~model,                ~label,                    ~freq, ~typT, ~typS, ~fam,
  "excluding_freq_famSize",    "excluding freq (famTy)",   FALSE, TRUE,  TRUE,  "Type",
  "only_typ",             "only typicality",         FALSE, TRUE,  TRUE,  NA,
  "excluding_freq_famHAL",    "excluding freq (famTo)",   FALSE, TRUE,  TRUE,  "Token",
  "excluding_fam",            "excluding family size",   TRUE,  TRUE,  TRUE,  NA,
  "all_famSize",        "all predictors (famTy)",   TRUE,  TRUE,  TRUE,  "Type",
  "all_famHAL",         "all predictors (famTo)",   TRUE,  TRUE,  TRUE,  "Token",
  "intrcpt_only",     "intercept-only",          FALSE, FALSE, FALSE, NA,
  "only_famHAL",        "only family size",        FALSE, FALSE, FALSE, "Token",
  "only_famSize",       "only family size",        FALSE, FALSE, FALSE, "Type",
  "only_freq",         "only frequency",          TRUE,  FALSE, FALSE, NA
)

relabel_models <- function(df, model_meta, col = "model", keep_unmatched = TRUE) {
  lookup <- stats::setNames(model_meta$label, model_meta$model)
  matched <- lookup[df[[col]]]
  
  if (keep_unmatched) {
    df[[col]] <- ifelse(is.na(matched), df[[col]], unname(matched))
  } else {
    df[[col]] <- unname(matched)
  }
  
  df
}

# 1. load_model_list
load_model_list <- function(folder = "models") {
  files <- list.files(path = folder, pattern = paste0("^.*\\.rds$"), full.names = TRUE)
  if (length(files) == 0) stop(paste0("No .rds files found in folder ", folder))
  model_list <- lapply(files, readRDS)
  names(model_list) <- sub("\\.rds$", "", basename(files))
  message(paste("Successfully loaded", length(model_list), "models"))
  return(model_list)
}

# 2. get_fixef
get_fixef <- function(model) {
  feff <- as.data.frame(fixef(model)) %>% round(digits=2)
  return(feff)
}

# 3. check_kfold_status
check_kfold_status <- function(model_list) {
  mod_names <- names(model_list)
  if (is.null(mod_names)) {
    stop("no model names given")
  } else {
    mod_names <- tools::file_path_sans_ext(basename(mod_names))
  }
  status <- data.frame(
    model_name = mod_names,
    has_kfold  = vapply(model_list, function(m) !is.null(m$criteria$kfold), logical(1)),
    row.names  = NULL,
    stringsAsFactors = FALSE
  )
  n_ready <- sum(status$has_kfold)
  n_total <- nrow(status)
  message(sprintf("Check complete: %d/%d models have K-fold criterion attached", n_ready, n_total))
  return(status)
}

# 4. check_mcmc_diagnostics
check_mcmc_diagnostics <- function(model, model_name = NULL, min_bfmi = 0.2, max_rhat = 1.05, min_ess = 400) {
  if (is.null(model_name)) model_name <- deparse(substitute(model))
  bfmi_vec <- if (inherits(model$fit, "stanfit")) {
    rstan::get_bfmi(model$fit)
  } else if (inherits(model$fit, "CmdStanMCMC")) {
    model$fit$diagnostic_summary()$bfmi
  } else {
    numeric(0)
  }
  
  min_bfmi_val <- if (length(bfmi_vec) > 0 && !all(is.na(bfmi_vec))) min(bfmi_vec, na.rm = TRUE) else NA_real_
  bfmi_ok      <- if (!is.na(min_bfmi_val)) all(bfmi_vec > min_bfmi, na.rm = TRUE) else FALSE
  
  draw_summary     <- posterior::summarise_draws(model)
  max_rhat_val     <- if (length(draw_summary$rhat) > 0 && !all(is.na(draw_summary$rhat))) max(draw_summary$rhat, na.rm = TRUE) else NA_real_
  rhat_ok          <- if (!is.na(max_rhat_val)) max_rhat_val < max_rhat else FALSE
  
  min_ess_bulk_val <- if (length(draw_summary$ess_bulk) > 0 && !all(is.na(draw_summary$ess_bulk))) min(draw_summary$ess_bulk, na.rm = TRUE) else NA_real_
  min_ess_tail_val <- if (length(draw_summary$ess_tail) > 0 && !all(is.na(draw_summary$ess_tail))) min(draw_summary$ess_tail, na.rm = TRUE) else NA_real_
  min_ess_val      <- min(min_ess_bulk_val, min_ess_tail_val, na.rm = TRUE)
  if (is.infinite(min_ess_val)) min_ess_val <- NA_real_
  ess_ok           <- if (!is.na(min_ess_val)) min_ess_val >= min_ess else FALSE
  
  all_passed <- isTRUE(bfmi_ok && rhat_ok && ess_ok)
  
  status_df <- data.frame(
    model       = model_name,
    diagnostic  = c(
      sprintf("BFMI (> %.2f)", min_bfmi),
      sprintf("Split-Rhat (< %.2f)", max_rhat),
      sprintf("Min ESS (>= %d)", min_ess)
    ),
    worst_value = round(c(min_bfmi_val, max_rhat_val, min_ess_val), 3),
    status      = c(
      ifelse(isTRUE(bfmi_ok), "PASS", "FAIL"),
      ifelse(isTRUE(rhat_ok), "PASS", "FAIL"),
      ifelse(isTRUE(ess_ok),  "PASS", "FAIL")
    ),
    stringsAsFactors = FALSE
  )
  
  cat(sprintf("\n=== MCMC Diagnostics: %s ===\n", model_name))
  if (all_passed) {
    cat("✔ All convergence diagnostics PASSED.\n")
  } else {
    cat("✖ One or more convergence diagnostics FAILED.\n")
  }
  
  return(status_df)
}

# 5. compare_models_kfold
compare_models_kfold <- function(model_list, folder4results) {
  if (!dir.exists(folder4results)) dir.create(folder4results, recursive = TRUE)
  
  if (is.null(names(model_list))) {
    names(model_list) <- paste0("model_", seq_along(model_list))
  } else {
    names(model_list) <- tools::file_path_sans_ext(basename(names(model_list)))
  }
  
  kfold_list <- lapply(model_list, function(x) x$criteria$kfold)
  comp_top <- loo_compare(kfold_list)
  comp_df <- as.data.frame(comp_top)
  comp_df$model <- rownames(comp_df)
  
  n_models <- nrow(comp_df)
  comp_df$elpd_diff_vs_prev <- 0
  comp_df$se_diff_vs_prev   <- 0
  comp_df$z_ratio_vs_prev  <- 0
  comp_df$compare2prev     <- NA_character_
  comp_df$compare2prev[1]  <- "top model"
  
  if (n_models > 1) {
    for (i in 2:n_models) {
      curr_name <- comp_df$model[i]
      prev_name <- comp_df$model[i - 1]
      pair_comp <- loo_compare(kfold_list[c(curr_name, prev_name)])
      diff_val <- pair_comp[2, "elpd_diff"]
      se_val   <- pair_comp[2, "se_diff"]
      comp_df$elpd_diff_vs_prev[i] <- diff_val
      comp_df$se_diff_vs_prev[i]   <- se_val
      z_val <- ifelse(se_val == 0, 0, abs(diff_val) / se_val)
      comp_df$z_ratio_vs_prev[i] <- z_val
      comp_df$compare2prev[i] <- ifelse(z_val < 2, "plausibly tied", "significantly worse")
    }
  }
  
  comp_df$z_ratio_top <- ifelse(
    comp_df$elpd_diff == 0 | comp_df$se_diff == 0, 0, abs(comp_df$elpd_diff) / comp_df$se_diff
  )
  
  comp_df$compare2top <- ifelse(
    comp_df$elpd_diff == 0, "top model",
    ifelse(comp_df$z_ratio_top < 2, "plausibly tied", "significantly worse")
  )
  
  colnames(comp_df)[colnames(comp_df) == "elpd_diff"] <- "elpd_diff_top"
  colnames(comp_df)[colnames(comp_df) == "se_diff"]   <- "se_diff_top"
  rownames(comp_df) <- NULL
  
  front_cols <- c(
    "model", "elpd_diff_vs_prev", "se_diff_vs_prev", "z_ratio_vs_prev", "compare2prev",
    "elpd_diff_top", "se_diff_top", "z_ratio_top", "compare2top"
  )
  other_cols <- setdiff(names(comp_df), front_cols)
  comp_df <- comp_df[, c(front_cols, other_cols)]
  
  # filename <- "kfold_comparison.rds"
  # file_path <- file.path(folder4results, filename)
  # saveRDS(comp_df, file = file_path)
  
  return(comp_df)
}

###

# Helper function for standardized numeric summaries
summarize_numeric <- function(data, cols) {
  data %>%
    select(all_of(cols)) %>%
    pivot_longer(everything(), names_to = "variable", values_to = "value") %>%
    group_by(variable) %>%
    summarise(
      n      = sum(!is.na(value)),
      n_miss = sum(is.na(value)),
      mean   = mean(value, na.rm = TRUE),
      sd     = sd(value, na.rm = TRUE),
      median = median(value, na.rm = TRUE),
      iqr    = IQR(value, na.rm = TRUE),
      min    = min(value, na.rm = TRUE),
      max    = max(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(variable = factor(variable, levels = cols)) %>%
    arrange(variable)
}


# TABLES AND PLOTS

# function to draw boxplots with the typicality data + save them
boxplot_typicality <- function(dataf, which_typ, p_fold = resultsfolder, show_y_title = TRUE) {
  if (which_typ == "target") {
    my_y <- "mean_typ_person"
  } else {
    my_y <- "mean_typ_scene"
  }
  
  dataf <- dataf %>%
    distinct(image_id, condition, mean_typ_person, mean_typ_scene) # One datapoint per image
  
  p <- ggplot(dataf, aes(x = condition, y = .data[[my_y]])) +
    # outlier.shape = NA prevents duplicate dots with geom_jitter()
    geom_boxplot(outlier.shape = NA, fill = "lightgray", alpha = 0.5) +
    geom_jitter(width = 0.2, height = 0, alpha = 0.6, color = "steelblue") +
    labs(
      title = paste("Mean typicality ratings by condition:", which_typ),
      x     = "Condition",
      y     = if (show_y_title) "Typicality rating" else NULL
    )
  
  plot_path <- file.path(p_fold, paste0("boxplot_typicality_", which_typ, ".png"))
  ggsave(plot_path, plot = p, width = 7, height = 5, dpi = 300)
  message("\nSaved plot ", plot_path)
  return(p)
}

kfold_to_tex <- function(comp_df,
                         model_meta,
                         tex_file,
                         caption = "Model comparison",
                         label = "tab:model_comparison",
                         digits = 1,
                         tie_se_mult = 2) {
  
  # Preserve comp_df row order while attaching display metadata
  df <- merge(comp_df, model_meta, by = "model", all.x = TRUE, sort = FALSE)
  df <- df[match(comp_df$model, df$model), ]
  
  if (any(is.na(df$label))) {
    missing <- df$model[is.na(df$label)]
    stop("Missing entries in model_meta for: ", paste(missing, collapse = ", "))
  }
  
  # Helper to format numbers with LaTeX en-dash for negatives (e.g. --5.1)
  fmt_num <- function(x) {
    s <- sprintf(paste0("%.", digits, "f"), x)
    sub("^-", "--", s)
  }
  
  # Helper for predictor checkmarks and fam column
  chk <- function(x) ifelse(x, "\\checkmark", "")
  fam_fmt <- function(x) ifelse(is.na(x) | x == "" | x == "--", "--", paste0("\\texttt{", x, "}"))
  
  # Check if row i (for i > 1) is plausibly tied with row i - 1
  is_tied_with_prev <- function(i) {
    if (i <= 1) return(FALSE)
    if ("compare2prev" %in% names(df)) {
      return(isTRUE(df$compare2prev[i] == "plausibly tied"))
    }
    if (all(c("elpd_kfold", "se_diff_top") %in% names(df))) {
      diff_prev <- abs(df$elpd_kfold[i] - df$elpd_kfold[i - 1])
      se_ref <- df$se_diff_top[i]
      return(!is.na(diff_prev) && !is.na(se_ref) && diff_prev < tie_se_mult * se_ref)
    }
    FALSE
  }
  
  # Build each table row
  rows <- vapply(seq_len(nrow(df)), function(i) {
    row_color <- ""
    if (df$compare2top[i] %in% c("top model", "plausibly tied")) {
      row_color <- "\\rowcolor{mint_wash} "
    } else if (!df$typT[i] && !df$typS[i]) {
      # Highlights baseline/no-typicality models in gray
      row_color <- "\\rowcolor{gray!20} "
    }
    
    model_name <- df$label[i]
    if (is_tied_with_prev(i)) {
      model_name <- paste0(model_name, "$^t$")
    }
    
    sprintf(
      "    %s%s & %s & %s & %s & %s & %s & %s & %s \\\\",
      row_color,
      model_name,
      chk(df$freq[i]),
      chk(df$typT[i]),
      chk(df$typS[i]),
      fam_fmt(df$fam[i]),
      fmt_num(df$elpd_diff_top[i]),
      fmt_num(df$se_diff_top[i]),
      fmt_num(df$elpd_kfold[i])
    )
  }, character(1))
  
  tex_lines <- c(
    "\\begin{table}[htbp]",
    "  \\centering",
    "  \\begin{tabular}{l ccc c rrr}",
    "    \\toprule",
    "    \\textbf{Model} & \\texttt{freq} & \\texttt{typT} & \\texttt{typS} & \\texttt{fam} & \\textbf{elpd$\\Delta_{top}$} & \\textbf{SE$\\Delta_{top}$} & \\textbf{elpd\\_kfold} \\\\",
    "    \\midrule",
    rows,
    "    \\bottomrule",
    "  \\end{tabular}",
    sprintf("  \\caption{%s}", caption),
    sprintf("  \\label{%s}", label),
    "\\end{table}"
  )
  
  dir.create(dirname(tex_file), recursive = TRUE, showWarnings = FALSE)
  writeLines(tex_lines, con = tex_file)
  cat("Saved LaTeX table to:", tex_file, "\n")
  
  invisible(tex_lines)
}

# compare models with and without interactions
summarize_int_pair <- function(comp_df) {
  # 1. Check row count
  if (nrow(comp_df) != 2) {
    stop("Input data frame must have exactly 2 rows.")
  }
  
  models <- comp_df$model
  is_int <- grepl("_with_int$", models)

  # Check that exactly one model has the "_with_int" suffix and base names match
  if (sum(is_int) != 1) {
    stop("Exactly one model must end with '_with_int'.")
  }
  
  base_idx <- which(!is_int)
  int_idx  <- which(is_int)
  
  base_name <- models[base_idx]
  int_name  <- models[int_idx]
  
  if (int_name != paste0(base_name, "_with_int")) {
    stop(sprintf(
      "Model names do not form a valid pair: '%s' and '%s'.",
      base_name, int_name
    ))
  }
  
  # 2. ELPD difference: elpd(no_int) - elpd(with_int)
  elpd_base <- comp_df$elpd_kfold[base_idx]
  elpd_int  <- comp_df$elpd_kfold[int_idx]
  elpd_diff <- elpd_base - elpd_int
  
  # 3. Paired SE of the difference from loo_compare() (always on row 2)
  se_diff <- comp_df$se_diff_top[2]
  
  # 4. Return 1-row summary data frame
  data.frame(
    model                    = base_name,
    elpd_diff_model_with_int = elpd_diff,
    elpd_sd_model_with_int   = se_diff,
    elpd_kfold_model         = elpd_base,
    stringsAsFactors         = FALSE
  )
}

# 6. plot_posterior_effects
plot_posterior_effects <- function(model, 
                                   title = "Posterior distributions of fixed effects", 
                                   var_labels = NULL,
                                   file_name = NULL, 
                                   width = 8, 
                                   height = 5, 
                                   dpi = 300) {
  draws_df <- model %>%
    gather_draws(`^b_.*`, regex = TRUE) %>%
    mutate(.variable = gsub("^b_", "", .variable))
  
  if (!is.null(var_labels)) {
    draws_df <- draws_df %>%
      mutate(
        .variable = unname(ifelse(.variable %in% names(var_labels), var_labels[.variable], .variable)),
        # Order y-axis top-to-bottom matching the order in var_labels
        .variable = factor(.variable, levels = rev(unique(c(unname(var_labels), .variable))))
      )
  }
  
  p <- draws_df %>%
    ggplot(aes(x = .value, y = .variable)) +
    stat_halfeye(
      point_interval = median_qi,
      .width = c(0.89, 0.95), 
      fill = "steelblue", 
      alpha = 0.7
    ) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
    theme_minimal() +
    labs(
      title = title,
      x = "Estimate (Log-Odds)",
      y = "Predictor"
    )
  
  if (!is.null(file_name)) {
    dir.create(dirname(file_name), recursive = TRUE, showWarnings = FALSE)
    ggsave(filename = file_name, plot = p, width = width, height = height, dpi = dpi, bg = "white")
    message("Saved plot to: ", file_name)
  }
  
  return(p)
}

# 7. plot_conditional_effects
plot_conditional_effects <- function(model, 
                                     title = "Conditional effects of predictors", 
                                     var_labels = NULL,
                                     file_name = NULL, 
                                     width = 15, 
                                     height = 5, 
                                     dpi = 300) {
  ce_plots <- plot(conditional_effects(model), plot = FALSE)
  
  if (!is.null(var_labels)) {
    ce_plots <- lapply(ce_plots, function(p) {
      # Relabel x-axis predictor
      if (!is.null(p$labels$x) && p$labels$x %in% names(var_labels)) {
        p <- p + labs(x = var_labels[[p$labels$x]])
      }
      # Relabel legend predictor if an interaction plot is present
      if (!is.null(p$labels$colour) && p$labels$colour %in% names(var_labels)) {
        p <- p + labs(colour = var_labels[[p$labels$colour]], fill = var_labels[[p$labels$colour]])
      }
      return(p)
    })
  }
  
  combined_plot <- wrap_plots(ce_plots) + 
    plot_annotation(title = title)
  
  if (!is.null(file_name)) {
    dir.create(dirname(file_name), recursive = TRUE, showWarnings = FALSE)
    ggsave(filename = file_name, plot = combined_plot, width = width, height = height, dpi = dpi, bg = "white")
    message("Saved plot to: ", file_name)
  }
  
  return(combined_plot)
}


summarize_brms_model <- function(fit,
                                 tex_file,
                                 caption = "Fixed-effects posterior summary.",
                                 label = "model-summary",
                                 term_labels = NULL,
                                 digits = 2) {
  
  # 1. Extract fixed-effects estimates and MCMC diagnostics from the brmsfit object
  fixed_df <- as.data.frame(summary(fit)$fixed) %>%
    tibble::rownames_to_column(var = "Term")
  
  # Optionally replace raw parameter names with publication-ready labels
  if (!is.null(term_labels)) {
    fixed_df <- fixed_df %>%
      mutate(Term = dplyr::recode(Term, !!!term_labels))
  }
  
  # 2. Format estimates, 95% credible intervals, R-hat, and Bulk ESS
  fmt <- paste0("%.", digits, "f")
  
  base_tbl <- fixed_df %>%
    transmute(
      Term     = Term,
      Estimate = sprintf(fmt, Estimate),
      SE       = sprintf(fmt, Est.Error),
      CrI      = sprintf(paste0("[", fmt, ", ", fmt, "]"), `l-95% CI`, `u-95% CI`) #,
      #Rhat     = sprintf("%.2f", Rhat),
      #Bulk_ESS = format(round(Bulk_ESS), big.mark = ",")
    )
  
  # 3. Output 1: Write publication-ready booktabs table to a .tex file
  tex_tbl <- base_tbl %>%
    mutate(
      # Escape underscores in any unmapped variable names so LaTeX compiles cleanly
      Term = gsub("_", "\\\\_", Term)
    ) %>%
    rename(
      `Est. Error` = SE,
      `95\\% CrI`  = CrI,
      #`$\\hat{R}$` = Rhat,
      #`Bulk ESS`   = Bulk_ESS
    )
  
  tex_code <- knitr::kable(
    tex_tbl,
    format   = "latex",
    booktabs = TRUE,
    escape   = FALSE, # Preserves 95\% and $\hat{R}$ math formatting
    align    = c("l", "r", "r", "r"), #, "r", "r"),
    caption  = caption,
    label    = label  # Produces \label{tab:model-summary} in LaTeX
  )
  
  writeLines(as.character(tex_code), con = tex_file)
  
  # 4. Output 2: Render formatted table directly inside the RStudio notebook
  nb_tbl <- base_tbl %>%
    rename(
      `Est. Error` = SE,
      `95% CrI`    = CrI#,
      #`R-hat`      = Rhat,
      #`Bulk ESS`   = Bulk_ESS
    )
  
  knitr::kable(
    nb_tbl,
    align   = c("l", "r", "r", "r"), #, "r", "r"),
    caption = caption
  )
}

theme_glossa <- function(title_size = 9.5, axis_title_size = 8.5, axis_text_size = 7.5, aspect_ratio = 1) {
  theme_minimal(base_size = axis_title_size) +
    theme(
      aspect.ratio = aspect_ratio,
      plot.title   = element_text(size = title_size, face = "bold", hjust = 0.5, margin = margin(b = 6)),
      axis.title   = element_text(size = axis_title_size),
      axis.text    = element_text(size = axis_text_size),
      legend.title = element_text(size = axis_title_size),
      legend.text  = element_text(size = axis_text_size),
      plot.margin  = margin(t = 4, r = 6, b = 4, l = 4)
    )
}

plot_posterior_effects <- function(model,
                               title = "Posterior distributions of fixed effects",
                               var_labels = NULL,
                               drop_intercept = FALSE,
                               file_name = NULL,
                               width = 3.25, # Half of \textwidth if saved alone
                               height = 3.5,
                               dpi = 300) {
  draws_df <- model %>%
    gather_draws(`^b_.*`, regex = TRUE) %>%
    mutate(.variable = gsub("^b_", "", .variable))
  
  if (isTRUE(drop_intercept)) {
    draws_df <- draws_df %>%
      dplyr::filter(!.variable %in% c("Intercept", "b_Intercept"))
  }
  
  if (!is.null(var_labels)) {
    draws_df <- draws_df %>%
      mutate(
        .variable = unname(ifelse(.variable %in% names(var_labels), var_labels[.variable], .variable)),
        .variable = factor(.variable, levels = rev(unique(c(unname(var_labels), .variable))))
      )
  }
  
  p <- draws_df %>%
    ggplot(aes(x = .value, y = .variable)) +
    stat_halfeye(
      point_interval = median_qi,
      .width = c(0.89, 0.95),
      fill = "steelblue",
      alpha = 0.7,
      point_size = 1.5, # Scaled down for 6.5-inch print width
      slab_linewidth = 0.4
    ) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red", linewidth = 0.4) +
    theme_glossa() +
    labs(
      title = title,
      x = "Estimate (Log-Odds)",
      y = "Predictor"
    )
  
  if (!is.null(file_name)) {
    dir.create(dirname(file_name), recursive = TRUE, showWarnings = FALSE)
    ggsave(filename = file_name, plot = p, width = width, height = height, dpi = dpi, bg = "white")
    message("Saved plot to: ", file_name)
  }
  
  return(p)
}

# 7. plot_conditional_effects
plot_conditional_effects <- function(model, 
                                     title = "Conditional effects of predictors", 
                                     var_labels = NULL,
                                     file_name = NULL, 
                                     width = 6.5, # Full \textwidth
                                     height = 3.2, 
                                     dpi = 300) {
  ce_plots <- plot(conditional_effects(model), plot = FALSE)
  
  ce_plots <- lapply(ce_plots, function(p) {
    if (!is.null(var_labels)) {
      if (!is.null(p$labels$x) && p$labels$x %in% names(var_labels)) {
        p <- p + labs(x = var_labels[[p$labels$x]])
      }
      if (!is.null(p$labels$colour) && p$labels$colour %in% names(var_labels)) {
        p <- p + labs(colour = var_labels[[p$labels$colour]], fill = var_labels[[p$labels$colour]])
      }
    }
    p + theme_glossa()
  })
  
  combined_plot <- wrap_plots(ce_plots) + 
    plot_annotation(
      title = title,
      theme = theme(
        plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5)
      )
    )
  
  if (!is.null(file_name)) {
    dir.create(dirname(file_name), recursive = TRUE, showWarnings = FALSE)
    ggsave(filename = file_name, plot = combined_plot, width = width, height = height, dpi = dpi, bg = "white")
    message("Saved plot to: ", file_name)
  }
  
  return(combined_plot)
}

save_fig2file <- function(plot, base_path, width = 6.5, height = 3.8, dpi = 300) {
  dir.create(dirname(base_path), recursive = TRUE, showWarnings = FALSE)
  pdf_file <- paste0(base_path, ".pdf")
  png_file <- paste0(base_path, ".png")
  ggsave(pdf_file, plot = plot, width = width, height = height, bg = "white")
  ggsave(png_file, plot = plot, width = width, height = height, dpi = dpi, bg = "white")
  cat("Saved plots to:\n  -", pdf_file, "\n  -", png_file, "\n")
}

df_to_tex <- function(df, tex_file = NULL, caption = NULL, label = NULL, digits = 2) {
  out <- kable(
    df,
    format   = "latex",
    booktabs = TRUE,
    digits   = digits,
    caption  = caption,
    label    = label
  )
  
  if (!is.null(tex_file)) {
    dir.create(dirname(tex_file), recursive = TRUE, showWarnings = FALSE)
    writeLines(as.character(out), tex_file)
    cat("Saved table to:", tex_file, "\n")
  }
  return(out)
}
