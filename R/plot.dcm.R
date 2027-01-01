#' @title Plot Data from a Deterministic Compartmental Epidemic Model
#'
#' @description Plots epidemiological data from a deterministic compartment
#'              epidemic model solved with [dcm()].
#'
#' @param x An `EpiModel` object of class `dcm`.
#' @param y Output compartments or flows from `dcm` object to plot.
#' @param popfrac If `TRUE`, plot prevalence of values rather than numbers
#'        (see details).
#' @param run Run number to plot, for models with multiple runs
#'        (default is run 1).
#' @param col Color for lines, either specified as a single color in a standard
#'        R color format, or alternatively as a color palette from
#'        [RColorBrewer::RColorBrewer] (see details).
#' @param lwd Line width for output lines.
#' @param lty Line type for output lines.
#' @param alpha Transparency level for lines, where 0 = transparent and
#'        1 = opaque (see `adjustcolor` function).
#' @param legend Type of legend to plot. Values are `"n"` for no legend,
#'        `"full"` for full legend, and `"lim"` for limited legend
#'        (see details).
#' @param leg.name Character string to use for legend, with the default
#'        determined automatically based on the `y` input.
#' @param leg.cex Legend scale size.
#' @param add If `TRUE`, new plot window is not called and lines are added
#'        to existing plot window.
#' @param ... Additional arguments to pass to main plot window (see
#'        [plot.default()]).
#'
#' @inheritParams plot.netsim
#' @inheritParams graphics::plot
#'
#' @details
#' This function plots epidemiological outcomes from a deterministic
#' compartmental model solved with [dcm()]. The default plot
#' is the size of each compartment over time, or of the infected compartments
#' when the model has several runs (sensitivity analyses). The
#' specific compartments or flows to plot may be set using the `y`
#' parameter, and in multiple run models the specific run may also be specified.
#' New models written by hand have no default, so `y` is required.
#'
#' @section The `popfrac` Argument:
#' Compartment prevalence is the size of a compartment over some denominator.
#' To plot the raw numbers from any compartment, use `popfrac=FALSE`; this
#' is the default. The `popfrac` parameter calculates
#' and plots the denominators of all specified compartments using these rules:
#' 1) for one-group models, the prevalence of any compartment is the compartment
#' size divided by the total population size; 2) for two-group models, the
#' prevalence of any compartment is the compartment size divided by the group
#' size.
#'
#' @section Color Palettes:
#' The default colors of compartments are those of [epi_colors()]. The default
#' colors of the runs of a sensitivity analysis go from dark to light as the
#' value of the parameter that varies goes up. For other colors with
#' `plot.dcm`, one may either specify a brewer color palette listed in
#' [`RColorBrewer::brewer.pal.info`], or, alternatively, a vector of standard R
#' colors (named, hexidecimal, or positive integers; see [col2rgb()]).
#'
#' @section Plot Legends:
#' There are three automatic legend types available, and the legend is
#' added by default for plots. To turn off the legend, use `legend="n"`. To
#' plot a legend with values for every line in a sensitivity analysis, use
#' `legend="full"`. With models with many runs, this may be visually
#' overwhelming. In those cases, use `legend="lim"` to plot a legend
#' limited to the highest and lowest values of the varying parameter in the
#' model. In cases where the default legend names are not helpful, one may
#' override those names with the `leg.name` argument.
#'
#' @method plot dcm
#' @export
#'
#' @keywords plot
#' @seealso [dcm()], [plot.list()], [`RColorBrewer::brewer.pal.info`]
#'
#' @examples
#' # Deterministic SIR model with varying act rate
#' param <- param.dcm(inf.prob = 0.2, act.rate = 1:10,
#'                    rec.rate = 1/3, a.rate = 0.011, ds.rate = 0.01,
#'                    di.rate = 0.03, dr.rate = 0.01)
#' init <- init.dcm(s.num = 1000, i.num = 1, r.num = 0)
#' control <- control.dcm(type = "SIR", nsteps = 100, dt = 0.25)
#' mod <- dcm(param, init, control)
#'
#' # Plot the number infected by default
#' plot(mod)
#'
#' # Plot prevalence of susceptibles
#' plot(mod, y = "s.num", popfrac = TRUE, col = "Greys")
#'
#' # Plot number of susceptibles
#' plot(mod, y = "s.num", popfrac = FALSE, col = "Greys", grid = TRUE)
#'
#' # Plot multiple runs of multiple compartments together
#' plot(mod, y = c("s.num", "i.num"),
#'      run = 5, xlim = c(0, 50), grid = TRUE)
#' plot(mod, y = c("s.num", "i.num"),
#'      run = 10, lty = 2, legend = "n", add = TRUE)
#'
plot.dcm <- function(x, y = NULL, popfrac = FALSE, run = NULL, col = NULL,
                     lwd = NULL, lty = NULL, alpha = 0.9, legend = NULL,
                     leg.name = NULL, leg.cex = 0.8, grid = NULL, add = FALSE,
                     main = "", xlim = NULL, ylim = NULL, xlab = "Time", ylab = NULL,
                     ...) {

  ## Set missing flags
  noy <- is.null(y)
  default.y <- noy
  norun <- is.null(run)
  nocol <- is.null(col)
  nolwd <- is.null(lwd)
  nolty <- is.null(lty)
  noleg <- is.null(legend)

  ## Model dimensions
  nruns <- x$control$nruns
  if (norun == FALSE && any(run > nruns)) {
    stop("Specify run between 1 and", nruns)
  }

  if (!is.null(x$control$new.mod) && noy == TRUE) {
    if (inherits(x$control$new.mod, "dcm_transitions")) {
      y <- attr(x$control$new.mod, "compartments")
    }
    if (nruns > 1) {
      y <- intersect(y, "i.num")
    }
    if (length(y) == 0) {
      stop("Specify y when simulating a new model type in dcm")
    }
    noy <- FALSE
  }

  groups <- x$param$groups
  dis.type <- x$control$type

  ## Defaults for missing y
  if (noy == TRUE && nruns == 1) {
    y <- grep(".num", names(x$epi), value = TRUE)
  }
  if (noy == TRUE && nruns > 1) {
    y <- grep("i.num", names(x$epi), value = TRUE)
  }
  if (all(y %in% names(x$epi)) == FALSE) {
    stop("Specified y is unavailable")
  }
  lcomp <- length(y)


  ## Prevalence calculations
  x <- denom(x, y, popfrac)


  ## Compartment limits
  log <- NVL(dot_values("log", ...)$log, "")
  runs <- if (lcomp > 1) NVL(run, 1) else NVL(run, seq_len(nruns))
  if (is.null(ylim)) {
    # every run, so that another one can be added with `add = TRUE`
    drawn <- unlist(x$epi[y])
    ylim <- if (popfrac) c(0, 1) else range(0, drawn, na.rm = TRUE, finite = TRUE)
    ylim <- log_limits(ylim, drawn, log, "y")
  }

  if (is.null(xlim)) {
    xlim <- log_limits(default_dcm_xlim(x$control$timesteps), x$control$timesteps, log, "x")
  }

  ## Defaults for lwd
  if (nolwd == FALSE && lcomp > 1 && length(lwd) < lcomp) {
    lwd <- rep(lwd, lcomp)
  }
  if (nolwd == FALSE && lcomp == 1 && length(lwd) < nruns) {
    lwd <- rep(lwd, nruns)
  }
  if (nolwd == TRUE) {
    lwd <- rep(2.5, lcomp * nruns)
  }


  ## Defaults for lty
  if (nolty == FALSE && lcomp > 1 && length(lty) < lcomp) {
    lty <- rep(lty, lcomp)
  }
  if (nolty == FALSE && lcomp == 1 && length(lty) < nruns) {
    lty <- rep(lty, nruns)
  }
  if (nolty == TRUE) {
    lty <- rep(1, lcomp * nruns)
    if (noy == TRUE && groups == 2) {
      lty <- rep(1:2, each = lcomp / 2)
    }
  }

  ## Defaults for ylab
  if (is.null(ylab)) {
    if (popfrac == FALSE) {
      ylab <- "Number"
    } else {
      ylab <- "Prevalence"
    }
  }

  ## Main plot window
  if (add == FALSE) {
    plot_frame(xlim, ylim, xlab, ylab, main, grid, ...)
  } else if (isTRUE(grid)) {
    plot_grid(grid)
  }


  ## Default line colors
  pal <- NULL
  # Missing col
  if (nocol == TRUE) {
    if (lcomp == 1) {
      if (nruns == 1) {
        col <- "black"
      }
      if (nruns > 1) {
        # from dark to light with the value of the parameter that varies
        ranks <- rank(NVL(dcm_varying(x), seq_len(nruns)), ties.method = "first")
        col <- hcl.colors(nruns + 1, "viridis")[ranks]
      }
      if (norun == FALSE && length(run) == 1) {
        col <- "black"
      }
    }
    if (lcomp > 1) {
      col <- epi_colors(lcomp)
      if (noy == TRUE && groups == 2) {
        col <- epi_colors(lcomp / 2)
      }
    }
  }


  # Test if using a RColorBrewer palette
  if (length(col) == 1 && col %in% row.names(brewer.pal.info)) {
    use.brewer <- TRUE
  } else {
    use.brewer <- FALSE
  }

  # Set color palette
  if (is.null(pal)) {
    if (lcomp == 1) {
      if (use.brewer == TRUE) {
        if (nruns < 6) {
          pal <- adjustcolor(brewer.pal(5, col)[1:nruns], alpha)
        } else {
          pal <- adjustcolor(brewer_ramp(nruns, col), alpha)
        }
      }
      if (use.brewer == FALSE) {
        pal <- adjustcolor(rep(col, nruns), alpha)
      }
    }
    if (lcomp > 1) {
      if (use.brewer == TRUE) {
        if (lcomp > 4) {
          pal <- adjustcolor(brewer_ramp(lcomp, col), alpha)
        } else {
          pal <- adjustcolor(brewer.pal(max(c(lcomp, 4)), col), alpha)
          fixpal <- pal
          fixpal[1] <- pal[2]
          fixpal[2] <- pal[1]
          pal <- fixpal
        }
        if (noy == TRUE && groups == 2) {
          pal <- adjustcolor(brewer.pal(3, col), alpha)
          fixpal <- pal
          fixpal[1] <- pal[2]
          fixpal[2] <- pal[1]
          pal <- fixpal
          if (dis.type != "SIR") {
            pal <- pal[1:2]
          }
          pal <- rep(pal, times = lcomp / 2)
        }
      }
      if (use.brewer == FALSE) {
        pal <- adjustcolor(rep(col, length.out = lcomp), alpha)
      }
    }
  }


  ## Plot lines
  draw_run <- function(y, ...) {
    lines(x$control$timesteps, y, type = line_type(y), pch = 16, ...)
  }
  if (lcomp == 1) {
    if (nruns == 1) {
      draw_run(x$epi[[y]][, 1],
               lwd = lwd[1], lty = lty[1], col = pal[1])
    }
    if (nruns > 1) {
      if (norun == TRUE) {
        for (i in 1:nruns) {
          draw_run(x$epi[[y]][, i],
                   lwd = lwd[i], lty = lty[i], col = pal[i])
        }
      } else {
        if (length(run) == 1) {
          draw_run(x$epi[[y]][, run],
                   lwd = lwd[1], lty = lty[1], col = pal[1])
        }
        if (length(run) > 1) {
          for (i in seq_along(run)) {
            draw_run(x$epi[[y]][, run[i]],
                     lwd = lwd[i], lty = lty[i], col = pal[i])
          }
        }
      }
    }
  }
  if (lcomp > 1) {
    if (nruns == 1) {
      for (i in 1:lcomp) {
        draw_run(x$epi[[y[i]]][, 1],
                 lwd = lwd[i], lty = lty[i], col = pal[i])
      }
    }
    if (nruns > 1) {
      if (norun == TRUE) {
        for (i in 1:lcomp) {
          run <- 1
          draw_run(x$epi[[y[i]]][, run],
                   lwd = lwd[i], lty = lty[i], col = pal[i])
        }
      }
      if (norun == FALSE) {
        if (length(run) > 1) {
          stop("Plotting multiple runs of multiple y is not supported")
        }
        for (i in 1:lcomp) {
          draw_run(x$epi[[y[i]]][, run],
                   lwd = lwd[i], lty = lty[i], col = pal[i])
        }
      }
    }
  }

  ## Legend

  # Default legend type
  if (isFALSE(legend)) {
    legend <- "n"
  } else if (isTRUE(legend)) {
    legend <- if (lcomp == 1 && nruns >= 3) "lim" else "full"
  }
  if (noleg == TRUE) {
    legend <- "n"
    if (lcomp == 1 && nruns < 3) {
      legend <- "full"
    }
    if (lcomp == 1 && nruns >= 3) {
      legend <- "lim"
    }
    if (lcomp > 1) {
      legend <- "full"
    }
    if (default.y == FALSE) {
      legend <- "n"
    }
  } else {
    if (legend == "lim" && nruns < 3) {
      legend <- "full"
    }
    if (legend == "lim" && lcomp >= 2) {
      legend <- "full"
    }
  }

  # Default legend names
  if (is.null(leg.name)) {
    if (nruns == 1) {
      leg.names <- y
    }
    if (nruns > 1) {
      if (norun == TRUE && lcomp == 1) {
        leg.names <- dcm_run_names(x, y[1])
      }
      if (norun == FALSE && lcomp == 1) {
        if (length(run) == 1) {
          leg.names <- y
        }
        if (length(run) > 1) {
          leg.names <- dcm_run_names(x, y[1])[run]
        }
      }
      if (lcomp > 1) {
        leg.names <- y
      }
    }
  } else {
    if (nruns == 1) {
      leg.names <- leg.name
    }
    if (nruns > 1) {
      if (lcomp == 1) {
        leg.names <- paste(leg.name, NVL(run, 1:nruns))
      }
      if (lcomp > 1) {
        leg.names <- y
        warning("Legend names ignored for multiple y plots of multiple run models")
      }
    }
  }

  # Legend
  if (legend != "n") {
    shown <- if (norun == FALSE || lcomp > 1) seq_along(leg.names) else seq_len(nruns)
    leg <- list(legend = leg.names, lty = lty[shown], lwd = lwd[shown], col = pal[shown])
    if (legend == "lim" && norun == TRUE) {
      # the lowest and highest values of the parameter that varies
      value <- NVL(dcm_varying(x), seq_len(nruns))
      ends <- c(which.min(value), which.max(value))
      leg <- list(legend = c(leg.names[ends[1]], "...", leg.names[ends[2]]),
                  lty = c(lty[ends[1]], 0, lty[ends[2]]), lwd = lwd[ends[c(1, 1, 2)]],
                  col = pal[ends[c(1, 1, 2)]])
    }
    drawn <- lapply(y, function(nm) {
      lapply(runs, function(r) list(x = x$control$timesteps, y = x$epi[[nm]][, r]))
    })
    do.call(place_legend, c(list(unlist(drawn, recursive = FALSE), cex = leg.cex), leg))
  }

}

## The values of the one parameter or initial condition that differs between the
## runs of a sensitivity analysis, as a list with its name, or NULL when none or
## more than one does
dcm_varying_arg <- function(x) {
  nruns <- x$control$nruns
  vary <- Filter(function(v) is.numeric(v) && length(v) == nruns && length(unique(v)) > 1,
                 unclass(c(x$param, x$init)))
  if (length(vary) == 1) vary
}

dcm_varying <- function(x) {
  dcm_varying_arg(x)[[1]]
}

## Names for the runs of a sensitivity analysis: the value that differs between
## them, with enough digits to tell them apart, or else run1, run2.
dcm_run_names <- function(x, y) {
  vary <- dcm_varying_arg(x)
  if (is.null(vary)) {
    return(names(x$epi[[y]]))
  }
  value <- vary[[1]]
  for (digits in 3:15) {
    shown <- format(value, trim = TRUE, digits = digits)
    if (length(unique(shown)) == length(unique(value))) break
  }
  paste(names(vary), "=", shown)
}

## Default x-axis limits for a solved `dcm` model. `nsteps` may hold the full
## time vector rather than a maximum, so the limits come from the times the
## model was solved over. The lower bound keeps the origin of the standard
## case, where times start at 1, but not of times that start later, such as
## calendar years.
default_dcm_xlim <- function(timesteps) {
  xlim <- range(timesteps)
  if (xlim[1] > 0 && xlim[1] <= 1) {
    xlim[1] <- 0
  }
  return(xlim)
}
