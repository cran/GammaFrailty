#' @title Residuals vs Fitted Values Plot
#' @description Plots deviance residuals against fitted survival probabilities
#'   with a LOWESS smoother to assess linearity and heteroscedasticity.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param ... additional graphical parameters passed to \code{plot}.
#' @return No return value, called for side effects (plotting).
#' @export
plot_residuals_fitted <- function(fit, ...) {
  res  <- residuals_frailty(fit)
  fv   <- res$fitted_S
  rv   <- res$deviance
  plot(fv, rv, pch = 20, col = "steelblue",
       main = "Residuals vs Fitted", xlab = "Fitted S(t)",
       ylab = "Deviance Residuals", ...)
  graphics::abline(h = 0, lty = 2, col = "grey50")
  graphics::lines(stats::lowess(fv, rv), col = "firebrick", lwd = 2)
}

#' @title Q-Q Plot of Cox-Snell Residuals
#' @description Compares sorted Cox-Snell residuals against theoretical
#'   quantiles of the standard exponential distribution. Deviations from the
#'   diagonal indicate model misfit.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param ... additional graphical parameters.
#' @return No return value, called for side effects (plotting).
#' @export
plot_qq_residuals <- function(fit, ...) {
  cs   <- residuals_frailty(fit)$cox_snell
  n    <- length(cs)
  theo <- stats::qexp(stats::ppoints(n))
  plot(sort(theo), sort(cs), pch = 20, col = "steelblue",
       main = "Q-Q Plot (Cox-Snell vs Exp(1))",
       xlab = "Theoretical Quantiles Exp(1)",
       ylab = "Sample Quantiles (Cox-Snell)", ...)
  graphics::abline(0, 1, col = "firebrick", lwd = 2)
}

#' @title Scale-Location Plot
#' @description Plots the square root of absolute deviance residuals against
#'   fitted survival probabilities to detect heteroscedasticity.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param ... additional graphical parameters.
#' @return No return value, called for side effects (plotting).
#' @export
plot_scale_location <- function(fit, ...) {
  res  <- residuals_frailty(fit)
  fv   <- res$fitted_S
  y    <- sqrt(abs(res$deviance))
  plot(fv, y, pch = 20, col = "steelblue",
       main = "Scale-Location Plot",
       xlab = "Fitted S(t)",
       ylab = expression(sqrt("|Deviance Residuals|")), ...)
  graphics::lines(stats::lowess(fv, y), col = "firebrick", lwd = 2)
}

#' @title Residuals vs Leverage Plot
#' @description Plots deviance residuals against leverage values with Cook's
#'   distance contours (D = 0.5 and D = 1) to identify influential points.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param ... additional graphical parameters.
#' @return No return value, called for side effects (plotting).
#' @export
plot_residuals_leverage <- function(fit, ...) {
  inf  <- influence_frailty(fit)
  res  <- residuals_frailty(fit)
  lev  <- inf$leverage
  dev  <- res$deviance
  p    <- max(fit$n_cov, 1)

  plot(lev, dev, pch = 20, col = "steelblue",
       main = "Residuals vs Leverage",
       xlab = "Leverage", ylab = "Deviance Residuals", ...)
  graphics::abline(h = 0, lty = 2, col = "grey50")
  graphics::lines(stats::lowess(lev, dev), col = "firebrick", lwd = 2)

  # Cook's D contours
  x_grid <- seq(min(lev) + 1e-6, max(lev) - 1e-6, length.out = 200)
  for (D in c(0.5, 1.0)) {
    y_pos <-  sqrt(D * p * (1 - x_grid) / pmax(x_grid, .Machine$double.eps))
    graphics::lines(x_grid,  y_pos, col = "coral", lty = 2)
    graphics::lines(x_grid, -y_pos, col = "coral", lty = 2)
  }
  graphics::legend("bottomleft",
                   legend = c("Cook's D = 0.5", "Cook's D = 1.0"),
                   col = "coral", lty = 2, bty = "n", cex = 0.8)
}

#' @title Kaplan-Meier vs Model-Based Survival Plot
#' @description Overlays the Kaplan-Meier curve (empirical) with the
#'   model-based survival curve evaluated at the mean covariate vector.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param ... additional graphical parameters.
#' @return No return value, called for side effects (plotting).
#' @export
plot_survival_km <- function(fit, ...) {
  time      <- fit$time
  status_km <- as.integer(fit$status == 1L)

  km <- survival::survfit(survival::Surv(time, status_km) ~ 1)

  if (fit$n_cov > 0) {
    mean_x <- t(colMeans(fit$x))
  } else {
    mean_x <- matrix(nrow = 1, ncol = 0)
  }

  t_seq <- seq(min(time), max(time), length.out = 200)
  pred  <- predict_frailty(fit, newdata = mean_x, newtime = t_seq,
                            type = "survival")

  plot(km, conf.int = TRUE, col = c("black", "grey70", "grey70"),
       main = "Kaplan-Meier vs Model-Based Survival",
       xlab = "Time", ylab = "Survival Probability", ...)
  graphics::lines(t_seq, pred$survival[1, ], col = "firebrick", lwd = 2)
  graphics::legend("topright",
                   legend = c("Kaplan-Meier", "95% CI", "Model (mean X)"),
                   col    = c("black", "grey70", "firebrick"),
                   lty    = c(1, 2, 1), lwd = c(1, 1, 2),
                   bty    = "n", cex = 0.85)
}

#' @title Coefficient Forest Plot
#' @description Displays all parameter estimates with 95% confidence intervals
#'   as a horizontal forest (dot-and-whisker) plot.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param ... additional graphical parameters.
#' @return No return value, called for side effects (plotting).
#' @export
plot_coef_forest <- function(fit, ...) {
  ct     <- fit$coefficients
  est    <- ct$Estimate
  lo     <- ct$CI_lower
  hi     <- ct$CI_upper
  nms    <- rownames(ct)
  k      <- length(est)

  xlim   <- range(c(lo, hi), na.rm = TRUE)
  xlim   <- xlim + diff(xlim) * c(-0.1, 0.1)

  oldpar <- graphics::par(mar = c(4, max(nchar(nms)) * 0.55, 2, 1))
  on.exit(graphics::par(oldpar))
  plot(est, seq_len(k), xlim = xlim, yaxt = "n",
       ylab = "", xlab = "Estimate",
       main = "Coefficient Plot (Forest)", pch = 18,
       col  = "steelblue", cex = 1.4, ...)
  graphics::axis(2, at = seq_len(k), labels = nms, las = 1, cex.axis = 0.85)
  for (i in seq_len(k)) {
    graphics::lines(c(lo[i], hi[i]), c(i, i), col = "steelblue", lwd = 2)
    graphics::points(est[i], i, pch = 18, col = "steelblue", cex = 1.4)
  }
  graphics::abline(v = 0, lty = 2, col = "grey50")
  invisible(NULL)
}

#' @title DFBETAS Dot Plot
#' @description Plots DFBETAS values as a stem plot for each covariate,
#'   highlighting observations that exceed the \eqn{2/\sqrt{n}} threshold in red.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param ... additional graphical parameters.
#' @return No return value, called for side effects (plotting).
#' @export
plot_dfbetas <- function(fit, ...) {
  inf <- influence_frailty(fit)
  dfb <- inf$DFBETAS
  n   <- fit$n
  p   <- ncol(dfb)

  if (is.null(dfb) || p == 0) {
    message("No covariates - DFBETAS plot not available.")
    return(invisible(NULL))
  }

  thr <- 2 / sqrt(n)
  nr  <- ceiling(sqrt(p))
  nc  <- ceiling(p / nr)
  oldpar <- graphics::par(mfrow = c(nr, nc))
  on.exit(graphics::par(oldpar))

  for (j in seq_len(p)) {
    yv <- dfb[, j]
    col_v <- ifelse(abs(yv) > thr, "firebrick", "steelblue")
    plot(seq_len(n), yv, type = "h", col = col_v,
         main = paste("DFBETAS:", colnames(dfb)[j]),
         xlab = "Observation", ylab = "DFBETAS", ...)
    graphics::points(seq_len(n), yv, pch = 20, col = col_v, cex = 0.7)
    graphics::abline(h = c(-thr, thr), col = "orange", lty = 2)
  }
  invisible(NULL)
}

#' @title Leverage Histogram
#' @description Displays a histogram of leverage values with a threshold line
#'   at \eqn{2(p+1)/n}.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param ... additional graphical parameters.
#' @return No return value, called for side effects (plotting).
#' @export
plot_leverage <- function(fit, ...) {
  inf <- influence_frailty(fit)
  lev <- inf$leverage
  p   <- fit$n_cov
  n   <- fit$n
  thr <- 2 * (p + 1) / n

  graphics::hist(lev, breaks = "Sturges", col = "lightsteelblue",
                 border = "white",
                 main = "Histogram of Leverage Values",
                 xlab = "Leverage h_ii", ...)
  graphics::abline(v = thr, col = "firebrick", lty = 2, lwd = 2)
  graphics::legend("topright",
                   legend = paste0("Threshold 2(p+1)/n = ", round(thr, 3)),
                   col = "firebrick", lty = 2, bty = "n", cex = 0.85)
}

#' @title Plot Baseline Distribution Functions
#' @description Plots the PDF, CDF, survival function, and hazard function
#'   for a specified baseline distribution over a time grid.
#'
#' @param baseline character; baseline distribution name.
#' @param par numeric vector of baseline parameters.
#' @param t_range numeric vector of length 2 giving the time range.
#' @param n_grid integer; number of grid points (default 300).
#' @return Invisibly returns a list with components \code{t} (time grid),
#'   \code{f} (PDF), \code{F} (CDF), \code{S} (survival), and \code{h}
#'   (hazard) evaluated over the time grid.
#' @examples
#' plot_baseline("arvind", par = 0.5, t_range = c(0.01, 3))
#' @export
plot_baseline <- function(baseline, par, t_range = c(0.01, 3), n_grid = 300) {
  t <- seq(t_range[1], t_range[2], length.out = n_grid)
  b <- baseline_hazard(t, baseline, par)
  H0 <- b$H0
  h0 <- b$h0
  S0 <- exp(-H0)
  f0 <- h0 * S0
  F0 <- 1 - S0

  oldpar <- graphics::par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  on.exit(graphics::par(oldpar))
  lbl <- .base_label(baseline)

  graphics::plot(t, f0, type = "l", lwd = 2, col = "steelblue",
                 main = paste("PDF -", lbl), xlab = "t", ylab = "f(t)")
  graphics::plot(t, F0, type = "l", lwd = 2, col = "darkgreen",
                 main = paste("CDF -", lbl), xlab = "t", ylab = "F(t)")
  graphics::plot(t, S0, type = "l", lwd = 2, col = "firebrick",
                 main = paste("Survival -", lbl), xlab = "t", ylab = "S(t)")
  graphics::plot(t, h0, type = "l", lwd = 2, col = "darkorange",
                 main = paste("Hazard -", lbl), xlab = "t", ylab = "h(t)")
  invisible(list(t = t, f = f0, F = F0, S = S0, h = h0))
}

#' @title Plot All Diagnostics
#' @description Generates all 8 diagnostic plots for a fitted gamma frailty
#'   model and displays them in the **active R graphics device** (e.g., the
#'   RStudio Plots pane).  Plots are **never** saved to a file automatically.
#'   To save, wrap the call in \code{pdf()} / \code{dev.off()} yourself, or
#'   use the \code{save_to_file} argument.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param ask logical; if \code{TRUE} (the default in interactive sessions)
#'   R pauses and waits for the user to press Enter before drawing each new
#'   plot.  Set \code{ask = FALSE} to cycle through all plots without pausing.
#' @param save_to_file character or \code{NULL} (default).  If a file path
#'   is supplied (e.g., \code{"diagnostics.pdf"} or \code{"plot.png"}), the
#'   8 plots are written to that file instead of the screen.  The file type
#'   is detected from the extension (\code{.pdf}, \code{.png}, \code{.svg},
#'   \code{.jpeg} / \code{.jpg}).  When \code{NULL} (default) the plots go
#'   to the active device only.
#' @note This function **never** saves plots automatically.  The
#'   \code{save_to_file} argument exists purely for user convenience and is
#'   \code{NULL} by default.
#' @return Invisibly returns \code{fit}.
#' @examples
#' set.seed(1)
#' dat <- r_gamma_frailty(80, "arvind", par = 0.5, theta = 0.3,
#'                         cen_type = "right", cen_rate = 0.2)
#' fit <- fit_gamma_frailty(dat$time, dat$status, baseline = "arvind")
#' # Display all 8 plots in the R graphics window (no file saved):
#' \donttest{ plot_all(fit, ask = FALSE) }
#' @export
plot_all <- function(fit, ask = grDevices::dev.interactive(),
                     save_to_file = NULL) {

  # --- Optional: open an explicit file device only when requested ----------
  if (!is.null(save_to_file)) {
    ext <- tolower(tools::file_ext(save_to_file))
    switch(ext,
      pdf  = grDevices::pdf(save_to_file, width = 9, height = 7),
      png  = grDevices::png(save_to_file, width = 900, height = 700),
      svg  = grDevices::svg(save_to_file, width = 9, height = 7),
      jpeg = ,
      jpg  = grDevices::jpeg(save_to_file, width = 900, height = 700),
      stop("Unsupported file extension: ", ext,
           ". Use .pdf, .png, .svg, .jpeg, or .jpg.")
    )
    on.exit(grDevices::dev.off(), add = TRUE)
    # In file mode paginate automatically; no user prompt needed
    ask <- FALSE
  }

  # --- Preserve and restore par() settings --------------------------------
  old_par <- graphics::par(ask = ask)
  on.exit(graphics::par(old_par), add = TRUE)

  # --- Draw each plot to the active (or file) device ----------------------
  message("Plot 1/8: Residuals vs Fitted")
  plot_residuals_fitted(fit)

  message("Plot 2/8: Q-Q Plot (Cox-Snell)")
  plot_qq_residuals(fit)

  message("Plot 3/8: Scale-Location")
  plot_scale_location(fit)

  message("Plot 4/8: Residuals vs Leverage")
  plot_residuals_leverage(fit)

  message("Plot 5/8: Kaplan-Meier vs Model")
  plot_survival_km(fit)

  message("Plot 6/8: Coefficient Forest Plot")
  plot_coef_forest(fit)

  message("Plot 7/8: DFBETAS Dot Plot")
  plot_dfbetas(fit)

  message("Plot 8/8: Leverage Histogram")
  plot_leverage(fit)

  if (!is.null(save_to_file))
    message("Plots saved to: ", save_to_file)

  invisible(fit)
}
