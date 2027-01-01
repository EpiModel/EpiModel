validate_stats_selection <- function(stats_table, data, stats,
                                     obj_type = "object") {
  sts <- which(!is.na(stats_table[, "Sim Mean"]))
  nmstats <- rownames(stats_table)[sts]

  stats <- if (is.null(stats)) nmstats else stats
  if (!all(stats %in% nmstats)) {
    stop("One or more requested stats not contained in ", obj_type)
  }
  outsts <- which(nmstats %in% stats)
  nmstats <- nmstats[outsts]

  data <- data[, sts[outsts], , drop = FALSE]
  targets <- stats_table$Target[sts][outsts]

  list(data = data, nmstats = nmstats, targets = targets)
}

## Axis label defaults for `plot_stats_table`.
##
## Line plots are drawn over time (or over simulation number, when static), and
## when `plots.joined` is FALSE each statistic gets its own panel titled with
## the statistic name, so the shared axis labels are dropped.
##
## Box plots differ on both counts. Their x axis is categorical, with one box
## per statistic, so labeling it "time" would be wrong. They are also always a
## single panel, so `plots.joined` does not apply to them and must not blank out
## a caller-supplied label.
stats_plot_labs <- function(method, plots.joined, dynamic, nstats, nmstats,
                            xlab = NULL, ylab = NULL) {
  default.ylab <- if (nstats == 1) nmstats else "Statistic"

  if (method == "b") {
    return(list(xlab = NVL(xlab, ""), ylab = NVL(ylab, default.ylab)))
  }

  default.xlab <- if (isTRUE(dynamic)) "Time" else "Simulation Number"

  list(
    xlab = NVL(xlab, if (isFALSE(plots.joined)) "" else default.xlab),
    ylab = NVL(ylab, if (isFALSE(plots.joined)) "" else default.ylab)
  )
}

plot_stats_table <- function(data, nmstats, method,
                             sim.lines,
                             sim.col = NULL, sim.lwd = NULL, mean.line,
                             mean.smooth, mean.col = NULL,
                             mean.lwd, mean.lty, qnts, qnts.col = NULL,
                             qnts.alpha,
                             qnts.smooth, targ.line, targ.col = NULL, targ.lwd,
                             targ.lty, plots.joined = NULL, draw_legend = NULL,
                             grid, targets,
                             dynamic,
                             xlim = NULL, ylim = NULL,
                             xlab = NULL, ylab = NULL,
                             time.offset = 0,
                             main = NULL, ...) {
  nstats <- length(nmstats)

  if (is.null(plots.joined)) {
    plots.joined <- nstats <= 3
  }

  if (nstats == 1) {
    plots.joined <- TRUE
  }

  # rows are drawn at 1, 2, ... plus `time.offset`, which labels the rows of
  # an object truncated without resetting time from its first kept step
  xlim.arg <- xlim
  xlim <- NVL(xlim, c(1, dim(data)[1]) + time.offset)

  labs <- stats_plot_labs(method, plots.joined, dynamic, nstats, nmstats,
                          xlab, ylab)
  xlab <- labs$xlab
  ylab <- labs$ylab

  if (is.null(sim.lwd)) {
    if (dim(data)[3] > 1) {
      sim.lwd <- max(c(1 - (dim(data)[3] * 0.05), 0.5))
    } else {
      sim.lwd <- 1
    }
  }

  ## Color Vector Validation
  # 1. Sim.col, mean.col, qnts.col, targ.col must be missing or a vector of
  #    length 1 or nstats
  # 2. If sim.col, mean.col, qnts.col, or targ.col is not missing
  #    but is a vector of length 1 and nstats is greater than 1,
  #    then replicate the color vector nstats times to achieve a vector of
  #    size nstats.
  check_len_rep <- function(object, default, name) {
    if (!is.null(object)) {
      if (length(object) %in% c(1, nstats)) {
        rep(object, length.out = nstats)
      } else {
        stop(paste0(name, " must be either missing or a vector of length 1 or nstats (", nstats, ")"))
      }
    } else {
      rep(default, length.out = nstats)
    }
  }

  sim.col <- check_len_rep(
    sim.col,
    if (isFALSE(plots.joined)) epi_colors(1) else epi_colors(nstats),
    "sim.col"
  )

  mean.col <- check_len_rep(
    mean.col,
    if (isFALSE(plots.joined) || nstats == 1) "black" else sim.col,
    "mean.col"
  )

  qnts.col <- check_len_rep(qnts.col, sim.col, "qnts.col")

  targ.col <- check_len_rep(
    targ.col,
    if (isFALSE(plots.joined) || nstats == 1) "black" else sim.col,
    "targ.col"
  )

  # the axis title already names a single statistic
  draw_legend <- isTRUE(plots.joined) && isTRUE(NVL(draw_legend, nstats > 1))

  qnts <- if (isTRUE(dynamic) && is.numeric(qnts)) check_qnts(qnts)

  mains <- if (isTRUE(plots.joined)) rep(NVL(main, ""), nstats) else nmstats

  if (method == "l") {
    # line plots ignored `...` before 2.7.1, so arguments that `plot` does not
    # know are still dropped rather than passed on to draw a warning
    known <- setdiff(c(names(formals(plot.default)), names(par(no.readonly = TRUE))),
                     c("panel.first", "panel.last", "..."))


    time <- seq_len(dim(data)[1]) + time.offset
    dats <- lapply(seq_len(nstats), function(j) matrix(data[, j, ], nrow = dim(data)[1]))
    bands <- lapply(dats, get_bands, qnts, qnts.smooth, time)
    means <- if (isTRUE(mean.line)) {
      lapply(dats, function(dat) {
        # the line runs through time steps with no data
        obs <- rowSums(!is.na(dat)) > 0
        get_means(dat[obs, , drop = FALSE], mean.smooth, time[obs])
      })
    }

    ## with one panel for all of the statistics, the limits cover all of them
    ylims <- lapply(seq_len(nstats), function(j) {
      if (!is.null(ylim)) {
        return(ylim)
      }
      shown <- if (isTRUE(plots.joined)) seq_len(nstats) else j
      drawn <- c(
        if (isTRUE(sim.lines)) unlist(dats[shown]),
        unlist(lapply(means[shown], `[[`, "y")),
        band_values(bands[shown]),
        if (isTRUE(targ.line)) targets[shown]
      )
      if (all(is.na(drawn))) {
        return(c(0, 0))
      }
      pad_range(min(drawn, na.rm = TRUE), max(drawn, na.rm = TRUE))
    })

    if (isFALSE(plots.joined)) {
      dimens <- panel_dims(nstats)

      # Pull graphical parameters
      # Register restore handler BEFORE mutating par() so user state is
      # restored on both normal and error exit (CRAN policy).
      ops <- panel_pars()
      on.exit(par(ops))
      # the margins widen only for axis titles that the caller asks for
      par(mar = c(if (nzchar(xlab)) 3.2 else 2.2, if (nzchar(ylab)) 3.4 else 2.6, 2, 0.8),
          mgp = c(2, 0.6, 0), mfrow = dimens,
          oma = if (is.null(main)) ops$oma else pmax(ops$oma, c(0, 0, 2, 0)))
    }

    ## do actual plotting
    for (j in seq_len(nstats)) {
      if (j == 1 || isFALSE(plots.joined)) {
        do.call(plot_frame, c(list(xlim, ylims[[j]], xlab, ylab, mains[j], grid), dot_values(known, ...)),
                quote = TRUE)
      }
      draw_bands(bands[[j]], qnts.col[j], qnts.alpha)

      if (isTRUE(sim.lines)) {
        apply(dats[[j]],
              2,
              function(y) {
                lines(which(!is.na(y)) + time.offset, y[!is.na(y)], type = line_type(y), pch = 16,
                      lwd = sim.lwd, col = sim.col[j])
              })
      }

      if (isTRUE(mean.line)) {
        lines(means[[j]]$x,
              means[[j]]$y,
              type = line_type(means[[j]]$y),
              pch = 16,
              lwd = mean.lwd,
              col = mean.col[j],
              lty = mean.lty)
      }

      if (isTRUE(targ.line)) {
        abline(h = targets[j],
               lty = targ.lty,
               lwd = targ.lwd,
               col = targ.col[j])
      }
    }

    if (isFALSE(plots.joined) && !is.null(main)) {
      mtext(main, side = 3, outer = TRUE, font = 2, line = 0.4)
    }

    if (isTRUE(draw_legend)) {
      place_legend(c(means, unlist(bands, recursive = FALSE)), legend = nmstats, lwd = 2,
                   col = if (isTRUE(mean.line)) mean.col else sim.col, cex = 0.8)
    }
  }

  if (method == "b") {

    data <- matrix(aperm(data, c(1, 3, 2)), nrow = dim(data)[1] * dim(data)[3])
    colnames(data) <- nmstats

    dots <- list(...)
    own <- own_axes(names(dots)) || par("las") > 1 ||
      any(c("at", "horizontal", "show.names") %in% names(dots))
    box.args <- modifyList(
      list(xlab = xlab, ylab = ylab, main = NVL(main, ""), frame.plot = FALSE, axes = own,
           col = "#B2D5E8", border = "grey30", lty = 1, pch = 16,
           outcol = adjustcolor("grey30", 0.3), outcex = 0.5, boxwex = 0.5),
      dots
    )
    box.args$ylim <- NVL(ylim, range(data, targets, na.rm = TRUE))
    box.args$xlim <- xlim.arg

    ## the window first, then the grid, then the boxes on top of it
    add <- isTRUE(dots$add)
    if (!add) {
      inks <- c("col", "border", "boxcol", "boxfill", "medcol", "medbg", "whiskcol", "staplecol", "outcol", "outbg")
      unseen <- setNames(rep(list("transparent"), length(inks)), inks)
      do.call(boxplot, c(list(data), modifyList(box.args, unseen)), quote = TRUE)
    }
    if (!add && !own) {
      draw_axis(2, dots[names(dots) %in% axis_args])
      ## the labels shrink so that every statistic is named
      labels <- NVL(dots$names, nmstats)
      room <- 0.95 * par("pin")[1] / (diff(par("usr")[1:2]))
      cex <- min(NVL(dots$cex.axis, par("cex.axis")), room / max(strwidth(labels, units = "inches")))
      axis(1, at = seq_len(nstats), labels = FALSE, lwd = 0, lwd.ticks = 0.8, col.ticks = "grey60", tcl = -0.3)
      mtext(labels, side = 1, at = seq_len(nstats), line = 0.8, cex = cex * par("cex"),
            col = NVL(dots$col.axis, par("col.axis")), font = NVL(dots$font.axis, par("font.axis")))
    }
    if (!add) {
      plot_grid(grid)
    }
    do.call(boxplot, c(list(data), modifyList(box.args, list(add = TRUE, axes = FALSE))), quote = TRUE)
    at <- NVL(dots$at, seq_len(nstats))
    horiz <- isTRUE(dots$horizontal)
    points(x = if (horiz) targets else at, y = if (horiz) at else targets,
           pch = 18, cex = 1.6, col = epi_colors(2)[2])
  }
}

## The settings to restore after a layout with several panels. Restoring `mfrow`
## resets `cex` and `mex`, so they come after it.
panel_pars <- function() {
  par(c("mfrow", "cex", "mex", "mar", "mgp", "oma"))
}

## Rows and columns of a layout with `n` panels
panel_dims <- function(n) {
  if (n <= 3) return(c(1, n))
  if (n == 4) return(c(2, 2))
  if (n <= 6) return(c(2, 3))
  if (n <= 9) return(c(3, 3))
  if (n <= 12) return(c(4, 3))
  rep(ceiling(sqrt(n)), 2)
}
