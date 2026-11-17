# rm(list = ls())
source("./LoadPackages/RDependPackages.R")
load("./data/Kenya_Score_Data_r.RData")
load("./data/Tanzania_Score_Data_r.RData")
source(normalizePath("./JSTVC/R/util.R"))
standard_treatment_vars <- c(
  "Intercept",
  paste0("CWT_", 1:4),
  paste0("SBT_", 1:4),
  "IEt.CWT",
  "IEt.SBT"
)

inverse_cloglog <- function(eta) {
  1 - exp(-exp(eta))
}

cloglog_transform <- function(x) {
  log(-log(1 - x))
}

fit_competing_inla_models <- function(score_data,
                                      transform_fn = cloglog_transform,
                                      enable_posterior_sampling = TRUE) {
  score_data <- as.data.frame(score_data)
  score_data$Prevalence <- transform_fn(score_data$Prevalence)
  x_terms <- paste(standard_treatment_vars, collapse = " + ")
  formulas <- list(
    JSTVC_xi.fit = stats::as.formula(paste0("Prevalence ~ -1 + ", x_terms)),
    Sub_AR1.fit = stats::as.formula(paste0(
      "Prevalence ~ -1 + f(Year, model = 'ar1') + f(flag, model = 'iid') + ", x_terms
    )),
    Arm_AR1.fit = stats::as.formula(paste0(
      "Prevalence ~ -1 + f(Year, model = 'ar1') + f(Study_Arm, model = 'iid') + ", x_terms
    ))
  )

  lapply(formulas, function(model_formula) {
    INLA::inla(
      model_formula,
      family = "gaussian",
      data = score_data,
      verbose = FALSE,
      control.predictor = list(compute = TRUE),
      control.compute = list(config = enable_posterior_sampling)
    )
  })
}

compute_spatiotemporal_ate_draws <- function(score_data,
                                             fit_object,
                                             treatment_names = standard_treatment_vars,
                                             transform_fn = inverse_cloglog,
                                             beta_sampler = c("vb", "mcmc"),
                                             n_draws) {
  beta_sampler <- match.arg(beta_sampler)
  arm_profiles <- extract_arm_profiles(score_data, treatment_names)
  year_values <- sort(unique(arm_profiles$Year))
  arm_ids <- sort(unique(arm_profiles$Study_Arm))
  reference_profile <- make_reference_regime(year_values, treatment_names)
  random_effect_draw_indices <- NULL
  random_effect_draws_override <- NULL
  obs_sigma_sq_draws <- NULL

  beta_draws <- switch(
    beta_sampler,
    vb = {
      random_effect_draw_indices <- sample_random_effect_draw_indices(fit_object, n_draws = n_draws)
      obs_sigma_sq_draws <- sample_obs_sigma_sq_draws_vb(fit_object, n_draws = n_draws)
      sample_beta_draws_vb(fit_object, n_draws = n_draws)
    },
    mcmc = {
      random_effect_draws_override <- extract_random_effect_draws_mcmc(fit_object, n_draws = n_draws)
      obs_sigma_sq_draws <- sample_obs_sigma_sq_draws_mcmc(fit_object, n_draws = n_draws)
      sample_beta_draws_mcmc(fit_object, n_draws = n_draws)
    }
  )

  reference_site_outcomes <- compute_regime_site_outcomes(
    regime_profile = reference_profile,
    fit_object = fit_object,
    beta_draws = beta_draws,
    obs_sigma_sq_draws = obs_sigma_sq_draws,
    treatment_names = treatment_names,
    transform_fn = transform_fn,
    random_effect_draw_indices = random_effect_draw_indices,
    random_effect_draws_override = random_effect_draws_override
  )
  reference_mean <- average_site_outcomes(reference_site_outcomes)

  ate_draws <- array(
    0,
    dim = c(length(year_values), length(arm_ids), nrow(beta_draws)),
    dimnames = list(as.character(year_values), paste0("Arm_", arm_ids), paste0("Draw_", seq_len(nrow(beta_draws))))
  )

  for (arm_index in seq_along(arm_ids)) {
    arm_profile <- arm_profiles[arm_profiles$Study_Arm == arm_ids[arm_index], c("Year", treatment_names), drop = FALSE]
    arm_site_outcomes <- compute_regime_site_outcomes(
      regime_profile = arm_profile,
      fit_object = fit_object,
      beta_draws = beta_draws,
      obs_sigma_sq_draws = obs_sigma_sq_draws,
      treatment_names = treatment_names,
      transform_fn = transform_fn,
      random_effect_draw_indices = random_effect_draw_indices,
      random_effect_draws_override = random_effect_draws_override
    )
    arm_mean <- average_site_outcomes(arm_site_outcomes)
    ate_draws[, arm_index, ] <- arm_mean - reference_mean
  }

  ate_draws
}

compute_fixed_only_ate_draws <- function(score_data,
                                         beta_draws,
                                         treatment_names = standard_treatment_vars,
                                         transform_fn = inverse_cloglog) {
  arm_profiles <- extract_arm_profiles(score_data, treatment_names)
  year_values <- sort(unique(arm_profiles$Year))
  arm_ids <- sort(unique(arm_profiles$Study_Arm))
  reference_profile <- make_reference_regime(year_values, treatment_names)

  ate_draws <- array(
    0,
    dim = c(length(year_values), length(arm_ids), nrow(beta_draws)),
    dimnames = list(as.character(year_values), paste0("Arm_", arm_ids), paste0("Draw_", seq_len(nrow(beta_draws))))
  )

  for (arm_index in seq_along(arm_ids)) {
    arm_profile <- arm_profiles[arm_profiles$Study_Arm == arm_ids[arm_index], c("Year", treatment_names), drop = FALSE]
    for (year_index in seq_along(year_values)) {
      year_value <- year_values[year_index]
      arm_x <- as.numeric(arm_profile[arm_profile$Year == year_value, treatment_names, drop = FALSE][1, ])
      ref_x <- as.numeric(reference_profile[reference_profile$Year == year_value, treatment_names, drop = FALSE][1, ])
      eta_arm <- as.vector(beta_draws %*% arm_x)
      eta_ref <- as.vector(beta_draws %*% ref_x)
      ate_draws[year_index, arm_index, ] <- transform_fn(eta_arm) - transform_fn(eta_ref)
    }
  }

  ate_draws
}

# Draw ATEs from an INLA fit.  Unlike compute_fixed_only_ate_draws(), this
# retains posterior uncertainty in the fitted latent field (e.g. Year and
# flag effects) and its posterior dependence with the fixed effects.
compute_inla_spatiotemporal_ate_draws <- function(score_data,
                                                   fit_object,
                                                   treatment_names = standard_treatment_vars,
                                                   transform_fn = inverse_cloglog,
                                                   n_draws = 5000L,
                                                   seed = NULL,
                                                   posterior_samples = NULL) {
  score_data <- as.data.frame(score_data)
  n_draws <- as.integer(n_draws)
  if (n_draws < 1L) stop("n_draws must be a positive integer.")
  if (!is.null(seed)) set.seed(seed)

  missing_beta <- setdiff(treatment_names, rownames(fit_object$summary.fixed))
  if (length(missing_beta)) {
    stop("INLA fit is missing fixed effects: ", paste(missing_beta, collapse = ", "))
  }
  if (is.null(posterior_samples)) {
    posterior_samples <- INLA::inla.posterior.sample(n_draws, fit_object)
  } else {
    n_draws <- length(posterior_samples)
  }
  if (!n_draws) stop("No INLA posterior samples were supplied.")

  latent_names <- rownames(posterior_samples[[1L]]$latent)
  predictor_index <- grep("^Predictor", latent_names)
  predictor_number <- suppressWarnings(as.integer(sub(".*?([0-9]+)$", "\\1", latent_names[predictor_index])))
  if (length(predictor_index) != nrow(score_data) || anyNA(predictor_number)) {
    stop("Could not match INLA Predictor entries to the rows of score_data.")
  }
  predictor_index <- predictor_index[order(predictor_number)]
  predictor_draws <- vapply(
    posterior_samples,
    function(sample) as.numeric(sample$latent[predictor_index]),
    numeric(nrow(score_data))
  )

  fixed_index <- match(paste0(treatment_names, ":1"), latent_names)
  if (anyNA(fixed_index)) fixed_index <- match(treatment_names, latent_names)
  if (anyNA(fixed_index)) {
    stop("Could not match fixed effects in the INLA latent posterior samples.")
  }
  beta_draws <- t(vapply(
    posterior_samples,
    function(sample) as.numeric(sample$latent[fixed_index]),
    numeric(length(treatment_names))
  ))
  colnames(beta_draws) <- treatment_names

  # The Arm-AR1 model contains an observational arm random intercept.  It is
  # removed before assigning a counterfactual treatment profile, matching the
  # estimand used by compute_inla_identity_ate().  Other random effects remain
  # in the baseline latent predictor and cancel appropriately within a site.
  observed_arm_draws <- matrix(0, nrow(score_data), n_draws)
  arm_index <- grep("^Study_Arm:", latent_names)
  if (length(arm_index)) {
    arm_labels <- sub("^Study_Arm:", "", latent_names[arm_index])
    arm_match <- match(as.character(score_data$Study_Arm), arm_labels)
    if (anyNA(arm_match)) stop("Could not match Study_Arm random effects to score_data.")
    observed_arm_draws <- vapply(
      posterior_samples,
      function(sample) as.numeric(sample$latent[arm_index[arm_match]]),
      numeric(nrow(score_data))
    )
  }

  current_x <- as.matrix(score_data[, treatment_names, drop = FALSE])
  baseline_draws <- predictor_draws - current_x %*% t(beta_draws) - observed_arm_draws
  arm_profiles <- extract_arm_profiles(score_data, treatment_names)
  year_values <- sort(unique(arm_profiles$Year))
  arm_ids <- sort(unique(arm_profiles$Study_Arm))
  reference_profile <- make_reference_regime(year_values, treatment_names)
  ate_draws <- array(
    NA_real_,
    dim = c(length(year_values), length(arm_ids), n_draws),
    dimnames = list(as.character(year_values), paste0("Arm_", arm_ids), paste0("Draw_", seq_len(n_draws)))
  )

  for (year_index in seq_along(year_values)) {
    year_value <- year_values[year_index]
    data_index <- which(score_data$Year == year_value)
    ref_x <- as.numeric(reference_profile[
      reference_profile$Year == year_value, treatment_names, drop = FALSE
    ][1L, ])
    eta_ref <- sweep(baseline_draws[data_index, , drop = FALSE], 2L,
                     as.vector(beta_draws %*% ref_x), "+")
    outcome_ref <- transform_fn(eta_ref)

    for (arm_index_i in seq_along(arm_ids)) {
      arm_x <- as.numeric(arm_profiles[
        arm_profiles$Study_Arm == arm_ids[arm_index_i] & arm_profiles$Year == year_value,
        treatment_names, drop = FALSE
      ][1L, ])
      eta_arm <- sweep(baseline_draws[data_index, , drop = FALSE], 2L,
                       as.vector(beta_draws %*% arm_x), "+")
      ate_draws[year_index, arm_index_i, ] <- colMeans(
        transform_fn(eta_arm) - outcome_ref,
        na.rm = TRUE
      )
    }
  }

  ate_draws
}

# Point-estimate calculation retained verbatim in estimand from
# Ranking/0_all_ATE_orginal_scale.R.  It is used below as an explicit
# compatibility check for the posterior-draw implementation.
compute_inla_identity_ate <- function(score_data,
                                      fit_object,
                                      treatment_names = standard_treatment_vars,
                                      transform_fn = inverse_cloglog) {
  score_data <- as.data.frame(score_data)
  extract_random_effect_mean <- function(effect_name, ids) {
    if (!effect_name %in% names(fit_object$summary.random)) {
      return(rep(0, length(ids)))
    }
    random_summary <- fit_object$summary.random[[effect_name]]
    ans <- random_summary$mean[match(ids, random_summary[[1L]])]
    ans[is.na(ans)] <- 0
    ans
  }

  arm_profiles <- extract_arm_profiles(score_data, treatment_names)
  year_values <- sort(unique(arm_profiles$Year))
  arm_ids <- sort(unique(arm_profiles$Study_Arm))
  reference_profile <- make_reference_regime(year_values, treatment_names)
  fixed_effects <- stats::setNames(
    fit_object$summary.fixed$mean,
    rownames(fit_object$summary.fixed)
  )[treatment_names]
  current_design <- as.matrix(score_data[, treatment_names, drop = FALSE])
  observed_arm_effect <- extract_random_effect_mean("Study_Arm", score_data$Study_Arm)
  baseline_eta <- fit_object$summary.fitted.values$mean -
    as.vector(current_design %*% fixed_effects) - observed_arm_effect
  ate_matrix <- matrix(
    0,
    nrow = length(year_values),
    ncol = length(arm_ids),
    dimnames = list(as.character(year_values), paste0("Arm_", arm_ids))
  )

  for (arm_index in seq_along(arm_ids)) {
    arm_profile <- arm_profiles[
      arm_profiles$Study_Arm == arm_ids[arm_index],
      c("Year", treatment_names), drop = FALSE
    ]
    for (year_index in seq_along(year_values)) {
      year_value <- year_values[year_index]
      row_index <- score_data$Year == year_value
      arm_x <- as.numeric(arm_profile[
        arm_profile$Year == year_value, treatment_names, drop = FALSE
      ][1L, ])
      ref_x <- as.numeric(reference_profile[
        reference_profile$Year == year_value, treatment_names, drop = FALSE
      ][1L, ])
      ate_matrix[year_index, arm_index] <- mean(
        transform_fn(baseline_eta[row_index] + as.vector(crossprod(arm_x, fixed_effects))) -
          transform_fn(baseline_eta[row_index] + as.vector(crossprod(ref_x, fixed_effects))),
        na.rm = TRUE
      )
    }
  }

  list(arm_profiles = arm_profiles, reference_profile = reference_profile, ATE = ate_matrix)
}

check_inla_ate_consistency <- function(score_data,
                                       fit_object,
                                       ate_draws,
                                       treatment_names = standard_treatment_vars,
                                       transform_fn = inverse_cloglog,
                                       interval = 0.95) {
  point_ate <- compute_inla_identity_ate(
    score_data, fit_object, treatment_names, transform_fn
  )$ATE
  alpha <- (1 - interval) / 2
  draw_mean <- apply(ate_draws, c(1, 2), mean)
  draw_median <- apply(ate_draws, c(1, 2), stats::median)
  draw_lower <- apply(ate_draws, c(1, 2), stats::quantile, probs = alpha)
  draw_upper <- apply(ate_draws, c(1, 2), stats::quantile, probs = 1 - alpha)
  comparison <- data.frame(
    Year = rep(rownames(point_ate), times = ncol(point_ate)),
    Arm = rep(colnames(point_ate), each = nrow(point_ate)),
    original_scale_point = as.vector(point_ate),
    posterior_mean = as.vector(draw_mean),
    posterior_median = as.vector(draw_median),
    posterior_lower = as.vector(draw_lower),
    posterior_upper = as.vector(draw_upper)
  )
  comparison$point_in_interval <- with(
    comparison,
    original_scale_point >= posterior_lower & original_scale_point <= posterior_upper
  )
  attr(comparison, "max_abs_mean_difference") <- max(
    abs(comparison$posterior_mean - comparison$original_scale_point), na.rm = TRUE
  )
  comparison
}

summarise_pairwise_ate_differences <- function(ate_draws) {
  cumulative_ate <- apply(ate_draws, c(2, 3), sum)
  out <- NULL
  n_arms <- nrow(cumulative_ate)

  for (i in seq_len(n_arms - 1)) {
    for (j in seq.int(i + 1, n_arms)) {
      diff_draws <- cumulative_ate[i, ] - cumulative_ate[j, ]
      out <- rbind(out, data.frame(k1 = i, k2 = j, mu = mean(diff_draws), sigma.sq = stats::var(diff_draws)))
    }
  }

  out
}

summarise_pairwise_ate_differences_with_samples <- function(ate_draws) {
  cumulative_ate <- apply(ate_draws, c(2, 3), sum)
  out <- NULL
  n_arms <- nrow(cumulative_ate)
  pair_draws <- list()

  for (i in seq_len(n_arms - 1)) {
    for (j in seq.int(i + 1, n_arms)) {
      diff_draws <- cumulative_ate[i, ] - cumulative_ate[j, ]
      pair_draws[[paste0(i, "_", j)]] <- diff_draws
      out <- rbind(
        out,
        data.frame(
          k1 = i,
          k2 = j,
          mu = mean(diff_draws),
          sigma.sq = stats::var(diff_draws),
          q025 = as.numeric(stats::quantile(diff_draws, 0.025)),
          q975 = as.numeric(stats::quantile(diff_draws, 0.975))
        )
      )
    }
  }

  attr(out, "draws") <- cumulative_ate
  attr(out, "pair_draws") <- pair_draws
  out
}

attach_between_method_quantiles <- function(df_ref, df_cmp) {
  pair_draws_ref <- attr(df_ref, "pair_draws")
  pair_draws_cmp <- attr(df_cmp, "pair_draws")

  if (is.null(pair_draws_ref) || is.null(pair_draws_cmp)) {
    stop("Pairwise summaries must carry paired draws for empirical interval comparison.")
  }

  between_q025 <- numeric(nrow(df_ref))
  between_q975 <- numeric(nrow(df_ref))
  for (row_index in seq_len(nrow(df_ref))) {
    pair_key <- paste0(df_ref$k1[row_index], "_", df_ref$k2[row_index])
    diff_draws <- pair_draws_ref[[pair_key]] - pair_draws_cmp[[pair_key]]
    between_q025[row_index] <- as.numeric(stats::quantile(diff_draws, 0.025))
    between_q975[row_index] <- as.numeric(stats::quantile(diff_draws, 0.975))
  }

  df_ref$between.q025 <- between_q025
  df_ref$between.q975 <- between_q975
  df_cmp$between.q025 <- between_q025
  df_cmp$between.q975 <- between_q975

  list(df_ref = df_ref, df_cmp = df_cmp)
}


#--------------------------------------------------------------------
#--------------------------------------------------------------------
N <- 5e3
Score_Data <- rbind(Kenya_Score_Data, Tanzania_Score_Data)
set.seed(12345)
#3 Competing methods
competing_fits <- fit_competing_inla_models(
  Score_Data,
  transform_fn = cloglog_transform,
  enable_posterior_sampling = TRUE
)

# INLA: posterior distributions of cumulative ATE differences between arms.
# The same summariser used for VB can be used once the ATE draw array exists.
inla_fit_names <- c("JSTVC_xi.fit", "Sub_AR1.fit", "Arm_AR1.fit")
INLA.ATE <- lapply(competing_fits[inla_fit_names], function(fit) {
  compute_inla_spatiotemporal_ate_draws(
    score_data = Score_Data,
    fit_object = fit,
    treatment_names = standard_treatment_vars,
    transform_fn = inverse_cloglog,
    n_draws = N,
    seed = 1234
  )
})
INLA.DI <- lapply(INLA.ATE, summarise_pairwise_ate_differences_with_samples)
INLA.ATE.point <- lapply(competing_fits[inla_fit_names], function(fit) {
  compute_inla_identity_ate(
    score_data = Score_Data,
    fit_object = fit,
    treatment_names = standard_treatment_vars,
    transform_fn = inverse_cloglog
  )$ATE
})
INLA.consistency <- Map(
  function(fit, draws) check_inla_ate_consistency(Score_Data, fit, draws),
  competing_fits[inla_fit_names],
  INLA.ATE
)
INLA.consistency.summary <- do.call(rbind, lapply(names(INLA.consistency), function(model_name) {
  check <- INLA.consistency[[model_name]]
  data.frame(
    model = model_name,
    max_abs_mean_difference = attr(check, "max_abs_mean_difference"),
    point_estimates_inside_95_interval = sum(check$point_in_interval),
    total_year_arm_cells = nrow(check)
  )
}))
if (any(INLA.consistency.summary$point_estimates_inside_95_interval <
        INLA.consistency.summary$total_year_arm_cells)) {
  warning("At least one original-scale INLA point estimate is outside its posterior 95% interval; inspect INLA.consistency.")
}

# Examples:
# INLA.DI$JSTVC_xi.fit             # means, variances, and 95% intervals
# attr(INLA.DI$Sub_AR1.fit, "pair_draws")[["1_2"]] # full Arm 1 - Arm 2 draws
# INLA.ATE.point$Sub_AR1.fit       # exact 0_all_ATE_orginal_scale.R estimand
# INLA.consistency$Sub_AR1.fit     # point-vs-posterior validation table
# INLA.consistency.summary         # compact validation for all three models
INLA.DI
