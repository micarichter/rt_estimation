# MLE in stan to improve behavior & speed 
# script to accompany rt_window.stan 
# last edited 12.10.2026

library(cmdstanr)
library(ggplot2)
source("localDSA_functions.R")
set.seed(918)

# number of human sensors 
n_sens <- 2000

# read in true data
true_sim <- read.csv("eon_simulations/true_deg20_r02.csv")
true_sim <- true_sim[!duplicated(round(true_sim$time, 1)), ] # thin to ~1,700 rows for plotting

# input and format data
eon_dsa <- read.csv("eon_simulations/dat_deg20_r02.csv")

# tidy the data:
# fix initial cases: etimes = 0
eon_dsa$etime[eon_dsa$itime == 0] <- 0
start <- 0
begin <- 0
end <- ceiling(max(eon_dsa$rtime, na.rm = TRUE))
n_tot <- dim(eon_dsa)[1]

# everyone else with etime = NA is censored; they stayed in S forever
# these people should Inf event times
eon_dsa$etime <- ifelse(is.na(eon_dsa$etime), Inf, eon_dsa$etime)
eon_dsa$itime <- ifelse(eon_dsa$etime == Inf, Inf, eon_dsa$itime)
eon_dsa$rtime <- ifelse(eon_dsa$etime == Inf, Inf, eon_dsa$rtime)

# add indicators
eon_dsa$estat <- ifelse(eon_dsa$etime < end, 1, 0)
eon_dsa$istat <- ifelse(eon_dsa$itime < end, 1, 0)
eon_dsa$rtstat <- ifelse(eon_dsa$rtime < end, 1, 0)

names(eon_dsa) <- c("X", "id", "eTime", "iTime", "rTime", "estat", "istat", "rstat")

# take a sample of size = n_sens (or read in previously selected sample)
eon_sample <- eon_dsa[sample(nrow(eon_dsa), n_sens), ]

# compile the stan model
mod <- cmdstan_model("rt_window.stan")

# nh_lookback: how far back (in days) to pool data for delta and gamma.
#   Inf = all data since day 0; e.g. 30 = only the last 30 days.
#   beta and the rhos always use only the window.
eon_est_stan <- function(dat, begin, end, width, step, level = 0.95,
                         nh_lookback = Inf) {

  full_dat <- EPIdat(dat, begin, end)
  nh_dat <- EPIdat(dat, 0, end) # from day 0, for pooled delta/gamma
  tstarts <- seq(begin, end - width, by = step)
  n_times <- length(tstarts)

  Rt_out <- data.frame(
    time = numeric(n_times),
    estimate = numeric(n_times),
    lowerRt = numeric(n_times),
    upperRt = numeric(n_times),
    beta = numeric(n_times),
    gamma = numeric(n_times),
    S_est = numeric(n_times),
    rt_var = numeric(n_times),
    prop_na_rt = numeric(n_times),
    prop_na_S = numeric(n_times),
    from_mode = numeric(n_times) # 1 = point estimates from optimizer, 0 = medians of draws (fallback)
  )
  
  Rt_draws <- vector("list", n_times)
  
  for (i in seq_along(tstarts)) {
    tstart <- tstarts[i]
    dat_i <- HSsubset(full_dat, tstart = tstart, tstop = tstart + width)
    
    t0 <- tstart - 0.001
    times <- sort(unique(dat_i$Etime))
    times <- times[is.finite(times) & times > t0]
    times <- sort(unique(c(times, tstart + width)))
    
    Etime_idx <- sapply(dat_i$Etime, function(x) {
      if (is.na(x) || is.infinite(x)) return(length(times))
      if (x <= t0) return(1)
      idx <- which.min(abs(times - x))
      if (length(idx) == 0) return(length(times)) 
      return(idx)
    })

    stan_data <- list(
      n_sens = nrow(dat_i),
      t0 = t0,
      ltimes = length(times),
      times = times,
      Etime = dat_i$Etime, Itime = dat_i$Itime, Rtime = dat_i$Rtime,
      Estat = dat_i$Estat, Istat = dat_i$Istat, Rstat = dat_i$Rstat,
      Erisk = dat_i$Erisk, Irisk = dat_i$Irisk, Rrisk = dat_i$Rrisk,
      Etime_idx = Etime_idx
    )

    # pooled natural history totals over [nh_start, window end]
    nh_start <- max(0, tstart + width - nh_lookback)
    nh_i <- HSsubset(nh_dat, tstart = nh_start, tstop = tstart + width)
    stan_data$infected <- sum(nh_i$Irisk & nh_i$Istat)
    stan_data$time_in_E <- sum(nh_i$Itime - nh_i$Etime)
    stan_data$recovered <- sum(nh_i$Rrisk & nh_i$Rstat)
    stan_data$time_in_I <- sum(nh_i$Rtime - nh_i$Itime)
    
#Stan optimizer + Laplace approximation
    fit_mle <- NULL # reset each window so a previous window's fit is never reused
    fit_draws <- tryCatch({
      # step a: MLE
      fit_mle <- mod$optimize(
        data = stan_data,
        seed = 123,
        jacobian = TRUE,
        algorithm = "lbfgs",
        refresh = 0 # suppresses terminal output
      )
      # step b: Laplace approx
      lap <- mod$laplace(
        data = stan_data,
        mode = fit_mle,
        draws = 4000, # Number of draws to estimate variance/CIs
        refresh = 0
      )
      dummy_check <- lap$draws("Rt_end")
      lap # return laplace object if successful
      #print("lap")
    }, error = function(e) {
      cat("going to pf \n")

    # step c: if laplace fails use pathfinder (variational inference)
    tryCatch({
      pf <- mod$pathfinder(
        data = stan_data,
        draws = 4000,
        seed = 123,
        refresh = 0
      )
      return(pf)
    }, error = function(e) {
    return(NULL)
  })
})
    if (!is.null(fit_draws)) {
      # laplace object supports the exact same $summary() calls as MCMC
      # extract raw draws first to check for nas
      raw_rt <- as.numeric(fit_draws$draws("Rt_end"))
      raw_S <- as.numeric(fit_draws$draws("S_end")) 
      
      # prop of draws thrown out
      prop_na_rt <- mean(!is.finite(raw_rt))
      prop_na_S <- mean(!is.finite(raw_S))
      
      sum_rt <- fit_draws$summary("Rt_end", .args = list(na.rm = TRUE))
      sum_beta <- fit_draws$summary("beta")
      sum_gamma <- fit_draws$summary("gamma")
      sum_S <- fit_draws$summary("S_end", .args = list(na.rm = TRUE))
      
      # interval (same level as adaptive_smooth_stan) and variance
      ci_rt <- quantile(raw_rt[is.finite(raw_rt)], c((1 - level) / 2, (1 + level) / 2),
                        names = FALSE)
      rt_var <- (sum_rt$sd)^2

      # point estimates: values computed at the optimizer's mode
      # (draws are only used for the intervals and variance)
      mode_est <- if (!is.null(fit_mle)) tryCatch(
        fit_mle$mle(c("Rt_end", "beta", "gamma", "S_end")),
        error = function(e) NULL
      ) else NULL

      if (!is.null(mode_est) && all(is.finite(mode_est))) {
        est_rt <- mode_est[["Rt_end"]]
        est_beta <- mode_est[["beta"]]
        est_gamma <- mode_est[["gamma"]]
        est_S <- mode_est[["S_end"]]
        from_mode <- 1
      } else {
        # optimizer failed: fall back to medians of the pathfinder draws
        est_rt <- sum_rt$median
        est_beta <- sum_beta$median
        est_gamma <- sum_gamma$median
        est_S <- sum_S$median
        from_mode <- 0
      }

      Rt_out[i, ] <- c(
        time = tstart + width,
        estimate = est_rt,
        lowerRt = ci_rt[1],
        upperRt = ci_rt[2],
        beta = est_beta,
        gamma = est_gamma,
        S_est = est_S,
        rt_var = rt_var,
        prop_na_rt = prop_na_rt,
        prop_na_S = prop_na_S,
        from_mode = from_mode
      )

      Rt_draws[[i]] <- raw_rt
    } else {
      Rt_out[i, ] <- c(tstart + width, rep(NA, 10))
      Rt_draws[[i]] <- rep(NA, 4000)
    }
  }
  names(Rt_draws) <- as.character(Rt_out$time)
  return(list(summary = Rt_out, draws = Rt_draws))
}

res10a <- eon_est_stan(eon_sample, 0, end, 10, 1, nh_lookback = 10)

widths <- c(4, 6, 8, 10, 12)
results <- lapply(widths, function(w) eon_est_stan(
  eon_sample, 0, end, width = w, step = 1))


# plot(res1$time, res1$estimate, type = "l", ylim = c(0, 2))
# lines(true_sim$time, true_sim$true_rt, col = "red")
# grid()

ggplot(data = res10a[[1]]) +
  geom_line(aes(x = time, y = estimate), color = "#DA8210") +
  geom_ribbon(aes(x = time, ymin = lowerRt, ymax = upperRt), fill = "#FFDBB5", alpha = 0.4) +
  geom_line(data = true_sim, aes(x = time, y = true_rt), color = "black", linetype = "dashed") +
  theme_minimal() +
  coord_cartesian(ylim = c(0, 3), xlim = c(0, end))

# combine different widths 
# estimates are combined on the log scale with inverse-variance weights
# (weights = 1 / var(log Rt) from each window's draws), and the same weights
# are used to mix the windows' draws for the interval
adaptive_smooth_stan <- function(eon_res_list, windows_vec = c(2, 4, 6, 8, 10, 12),
                                 CIs = TRUE, level = 0.95) {
  
  # sort the widths and the results list together so labels stay matched
  ord <- order(windows_vec)
  windows_vec <- windows_vec[ord]
  eon_res_list <- eon_res_list[ord]
  
  # variance of log(Rt) from a window's draws, one value per time
  log_var <- function(draws) {
    sapply(draws, function(z) {
      z <- z[is.finite(z) & z > 0]
      if (length(z) < 2) NA else var(log(z))
    })
  }
  
  # select and rename columns for each window's output
  window_list <- lapply(seq_along(windows_vec), function(i) {
    x <- windows_vec[i]
    res <- eon_res_list[[i]]$summary
    res$lvar <- log_var(eon_res_list[[i]]$draws)[as.character(res$time)]
    res <- res |>
      dplyr::select(time, estimate, beta, gamma, rt_var, lvar) |>
      dplyr::rename(!!paste0("rt", x) := estimate,
                    !!paste0("beta", x) := beta,
                    !!paste0("gamma", x) := gamma,
                    !!paste0("var", x) := rt_var,
                    !!paste0("lvar", x) := lvar)
    return(res)
  })
  
  # housekeeping
  rt_all <- Reduce(function(x, y) {
    dplyr::left_join(x, y, by = "time", na_matches = "never")
  }, window_list)
  
  rt_cols <- grep("^rt", names(rt_all), value = TRUE)
  lvar_cols <- grep("^lvar", names(rt_all), value = TRUE)
  
  # a window is usable at a time if it has a positive estimate and log variance
  rt_mat <- as.matrix(rt_all[, rt_cols])
  lvar_mat <- as.matrix(rt_all[, lvar_cols])
  stable_mat <- is.finite(rt_mat) & rt_mat > 0 & is.finite(lvar_mat) & lvar_mat > 0
  
  # keep rows with at least one usable window
  stable_rows <- rowSums(stable_mat) > 0
  rt_trim <- rt_all[stable_rows, ]
  rt_mat <- rt_mat[stable_rows, , drop = FALSE]
  lvar_mat <- lvar_mat[stable_rows, , drop = FALSE]
  stable_mat <- stable_mat[stable_rows, , drop = FALSE]
  
  # inverse variance weights on the log scale (0 for unusable windows)
  w_mat <- ifelse(stable_mat, 1 / lvar_mat, 0)
  log_rt <- ifelse(stable_mat, log(rt_mat), 0)
  rt_comb <- exp(rowSums(w_mat * log_rt) / rowSums(w_mat))
  
  res_df <- data.frame(
    time = rt_trim$time,
    estimate = rt_comb
  )
  
  # CIs
  if (CIs == TRUE) {
    ntimes <- nrow(rt_trim)
    lower <- numeric(ntimes)
    upper <- numeric(ntimes)
    probs <- c((1 - level) / 2, (1 + level) / 2)
    
    for(i in seq_len(ntimes)){
      t_val <- as.character(rt_trim$time[i]) # look up draws
      
      # usable windows at this time and their weights
      stable_idx <- which(stable_mat[i, ])
      
      # no usable window at this time: leave the interval NA instead of crashing
      if (length(stable_idx) == 0) {
        lower[i] <- NA
        upper[i] <- NA
        next
      }
      
      weights <- w_mat[i, stable_idx]
      weights <- weights / sum(weights)
      
      # collect finite draws for only usable windows 
      all_draws <- lapply(stable_idx, function(w_idx) {
        z <- eon_res_list[[w_idx]]$draws[[t_val]]
        z[is.finite(z)]
      })
      
      # if there is only one usable window, take the draws directly
      if(length(stable_idx) == 1) {
        rt_sim <- all_draws[[1]]
      } else {
        # sample mixture component indices based on window weights  
        window_idx <- sample(seq_along(stable_idx), size = 4000, 
                             replace = TRUE, prob = weights)
        rt_sim <- numeric(4000)
        # get specific number of draws needed from each window's posterior pool
        for (j in seq_along(stable_idx)) {
          mask <- window_idx == j
          n_j <- sum(mask)
          if (n_j > 0) {
            # sample from the specific window's stan draws
            rt_sim[mask] <- sample(all_draws[[j]], size = n_j, replace = TRUE)
          }
        }
      }
      # no exp needed since stan draws on the natural scale
      lower[i] <- quantile(rt_sim, probs[1], na.rm = TRUE, names = FALSE)
      upper[i] <- quantile(rt_sim, probs[2], na.rm = TRUE, names = FALSE)
    }
    res_df$lower <- lower
    res_df$upper <- upper
  }
  
  # keep only times covered by every window: the widest window starts latest
  first_full <- min(eon_res_list[[length(eon_res_list)]]$summary$time)
  res_df <- subset(res_df, time >= first_full)
  
  return(list(rt_trim, rt_all, res_df))
}

final_results <- adaptive_smooth_stan(results, widths,
  CIs = TRUE
)

adaptive_smooth_plot1(DSAsmooth = final_results[[3]], Cori = cori_chrono,
                      truth = true_sim, ymax = 3)

