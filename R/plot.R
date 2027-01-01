## Helper utilities ------------------------------------------------------------

## Restrict the epidemic output of a stochastic model to a subset of its
## simulations, so that everything drawn from it afterwards (the individual
## simulation lines, the mean line, and the quantile bands) describes the same
## set of simulations. `control$nsims` is updated to match, since it drives the
## quantile band and transparency defaults downstream. Selecting every
## simulation leaves the object untouched.
subset_epi_sims <- function(x, sims) {
  if (length(sims) == x$control$nsims && all(sims == seq_len(x$control$nsims))) {
    return(x)
  }

  x$epi <- lapply(x$epi, function(comp) {
    if (is.null(dim(comp))) comp else comp[, sims, drop = FALSE]
  })
  x$control$nsims <- length(sims)

  return(x)
}

## A line through a single time step draws nothing, so a variable recorded at
## only one step is drawn as a point
line_type <- function(y) {
  if (sum(!is.na(y)) == 1) "p" else "l"
}

#' @title Colors of the Built-In Plots
#'
#' @description Returns the default colors of the lines in the plots of `EpiModel`
#'   models, so that added lines and legends can match them.
#'
#' @param n Number of colors. More than eight reuse the colors from the start.
#'
#' @details
#' The first three are the blue, red, and green of the susceptible, infected, and
#' recovered compartments. The first four can be told apart in any combination
#' by readers with red-green color blindness, and the others from the colors
#' next to them.
#'
#' @return A character vector of `n` colors in hexadecimal format.
#'
#' @export
#' @keywords colorUtils
#'
#' @examples
#' param <- param.icm(inf.prob = 0.2, act.rate = 0.25)
#' init <- init.icm(s.num = 500, i.num = 10)
#' control <- control.icm(type = "SI", nsteps = 100, nsims = 3, verbose = FALSE)
#' mod <- icm(param, init, control)
#'
#' # A legend with other labels
#' plot(mod, legend = FALSE)
#' legend("right", legend = c("Susceptible", "Infected"), col = epi_colors(2),
#'        lwd = 2, bty = "n")
epi_colors <- function(n = 8) {
  pal <- c("#0072B2", "#CC3311", "#009E73", "#E69F00",
           "#7B4FA0", "#56B4E9", "#CC79A7", "#8A5A00")
  rep(pal, length.out = n)
}

## Quantiles of each row of a matrix, as a (probs x rows) matrix. Same values as
## `apply(m, 1, quantile, probs, na.rm = TRUE)` from one sort of the matrix
## rather than one call per row, since a plot needs them at every time step.
row_quantiles <- function(m, probs) {
  m <- as.matrix(m)
  nr <- nrow(m)
  sorted <- matrix(m[order(row(m), m, method = "radix")], nrow = ncol(m))
  n.obs <- rowSums(!is.na(m))
  col.start <- (seq_len(nr) - 1L) * ncol(m)
  fuzz <- 4 * .Machine$double.eps

  out <- vapply(probs, function(p) {
    index <- 1 + pmax(n.obs - 1, 0) * p
    lo <- floor(index + fuzz)
    h <- index - lo
    h[abs(h) < fuzz] <- 0
    hi <- pmin(lo + 1, pmax(n.obs, 1))
    x.lo <- sorted[col.start + lo]
    x.hi <- sorted[col.start + hi]
    # as in quantile(), so that an infinite neighbor with no weight has no effect
    between <- which(h > 0 & x.lo != x.hi)
    x.lo[between] <- ((1 - h) * x.lo + h * x.hi)[between]
    x.lo
  }, numeric(nr))

  matrix(out, nrow = length(probs), byrow = TRUE)
}

## Smooth a line with Friedman's super smoother. It can overshoot near the ends
## of a line, for example below zero people, so the smoothed values are kept
## within the range of the data.
smooth_line <- function(x, y) {
  ss <- suppressWarnings(supsmu(x = x, y = y))
  ss$y <- pmin(pmax(ss$y, min(y, na.rm = TRUE)), max(y, na.rm = TRUE))
  ss
}

## The ranges given in `qnts`, widest first so that narrower bands are drawn on
## top of it. `FALSE` and 0 are no band.
check_qnts <- function(qnts) {
  qnts <- as.numeric(qnts)
  if (anyNA(qnts) || any(qnts < 0 | qnts > 1)) {
    stop("qnts must be between 0 and 1", call. = FALSE)
  }
  sort(unique(qnts[qnts > 0]), decreasing = TRUE)
}

## Mean of a (time x simulation) matrix at each time step
get_means <- function(data, mean.smooth, time = seq_len(nrow(data))) {
  avg <- unname(rowMeans(data, na.rm = TRUE))
  if (mean.smooth && !all(is.na(avg))) {
    return(smooth_line(time, avg))
  }
  list(x = time, y = avg)
}

## Quantile bands of a (time x simulation) matrix, one for each of `qnts`. Time
## steps with no data, or with an infinite bound, are dropped. Each smoothed band holds the narrower ones, as
## the unsmoothed bands do.
get_bands <- function(data, qnts, qnts.smooth, time = seq_len(nrow(data))) {
  bands <- lapply(qnts, function(q) {
    band <- row_quantiles(data, c((1 - q) / 2, 1 - (1 - q) / 2))
    steps <- which(is.finite(band[1, ]) & is.finite(band[2, ]))
    lower <- band[1, steps]
    upper <- band[2, steps]
    if (qnts.smooth && length(steps) > 0) {
      lower <- smooth_line(time[steps], lower)$y
      upper <- pmax(smooth_line(time[steps], upper)$y, lower)
    }
    list(x = time[steps], lower = lower, upper = upper)
  })
  for (i in rev(seq_along(bands))[-1]) {
    bands[[i]]$lower <- pmin(bands[[i]]$lower, bands[[i + 1]]$lower)
    bands[[i]]$upper <- pmax(bands[[i]]$upper, bands[[i + 1]]$upper)
  }
  bands
}

## Every value of a list of bands, for the axis limits
band_values <- function(bands) {
  unlist(lapply(unlist(bands, recursive = FALSE), `[`, c("lower", "upper")))
}

## Draw the bands of one line. With several, each one is lighter, and they add up
## to about `alpha` where they overlap.
draw_bands <- function(bands, col, alpha) {
  col <- adjustcolor(col, alpha / max(length(bands), 1))
  for (band in bands) {
    if (length(band$x) > 0) {
      # a band at a single time step has no area, so its border is drawn
      polygon(c(band$x, rev(band$x)), c(band$lower, rev(band$upper)), col = col,
              border = if (length(band$x) == 1) col else NA)
    }
  }
}

## Limits 10% beyond the smallest and largest values, for values of either sign
pad_range <- function(lower, upper) {
  c(lower - 0.1 * abs(lower), upper + 0.1 * abs(upper))
}

## Default y-axis limits: the range of the values drawn plus 10%. The axis starts
## at 0 when the lowest value is small relative to the highest, so that the
## height of a curve can be read from it, unless the axis is logged.
default_ylim <- function(values, log = "") {
  values <- values[is.finite(values)]
  if (length(values) == 0) {
    return(c(0, 1))
  }
  lims <- pad_range(min(values), max(values))
  if (lims[1] > 0 && lims[1] < lims[2] / 4 && !grepl("y", log)) {
    lims[1] <- 0
  }
  if (lims[1] == lims[2]) {
    lims <- lims + c(-1, 1)
  }
  lims
}

## Light grid lines, drawn under the data. The default, `NULL`, draws horizontal
## lines only; `TRUE` draws both directions and `FALSE` none.
plot_grid <- function(grid) {
  if (is.null(grid)) {
    grid(nx = NA, ny = NULL, lty = 1, lwd = 0.75, col = "grey92")
  } else if (isTRUE(as.logical(grid))) {
    grid(lty = 1, lwd = 0.75, col = "grey90")
  }
}

## The arguments in `...` that are among `names`. The others are not evaluated,
## because `panel.first` has to wait for the plot window.
dot_values <- function(names, ...) {
  given <- which(...names() %in% names)
  setNames(lapply(given, function(i) ...elt(i)), ...names()[given])
}

## Limits for a log axis start at the smallest positive value
log_limits <- function(lims, values, log, axis) {
  if (grepl(axis, log) && lims[1] <= 0 && any(values > 0, na.rm = TRUE)) {
    lims[1] <- min(values[which(values > 0)])
  }
  lims
}

## Whether the caller sets the axes, through `...` or `par()`, in which case they
## are left to the plotting function
own_axes <- function(dot.names) {
  any(c("axes", "xaxt", "yaxt", "xaxp", "yaxp", "lab", "las", "ann") %in% dot.names) ||
    par("xaxt") == "n" || par("yaxt") == "n"
}

axis_args <- c("cex.axis", "col.axis", "font.axis", "tck", "tcl", "mgp")

## Gray axes, with settings from `args` or else from `par()`. The labels of the
## y-axis are horizontal when they fit between the axis and its title, which
## depends on the margins set by the caller.
draw_axis <- function(side, args = list(), ...) {
  if (side == 2 && par("las") == 0) {
    mgp <- NVL(args$mgp, par("mgp"))
    room <- (mgp[1] - mgp[2]) * par("cin")[2] * par("cex") * par("mex")
    width <- max(strwidth(format(axTicks(2)), units = "inches",
                          cex = NVL(args$cex.axis, par("cex.axis"))))
    args$las <- if (width < room - 0.015) 1 else 0
  }
  ## shorter ticks, unless the caller sets their length
  if (is.null(args$tcl) && is.null(args$tck) && is.na(par("tck")) && par("tcl") == -0.5) {
    args$tcl <- -0.3
  }
  do.call(axis, c(list(side = side, col = "grey60", lwd = 0.8), args, list(...)))
}

## Open an empty plot window, with the grid under the data. Anything in `...`
## overrides the defaults. `xticks` has the positions and labels of the ticks on
## the x-axis, when they are not the default ones.
plot_frame <- function(xlim, ylim, xlab, ylab, main, grid, ..., bty = "n",
                       axes = TRUE, xaxt = par("xaxt"), xticks = NULL) {
  own <- own_axes(...names()) || !missing(axes) || !missing(xaxt)
  plot(1, 1, type = "n", bty = bty, xlim = xlim, ylim = ylim, xlab = xlab, ylab = ylab,
       main = main, axes = own && axes, xaxt = if (is.null(xticks)) xaxt else "n", ...)

  args <- dot_values(axis_args, ...)
  if (!own) {
    draw_axis(2, args)
    if (!is.null(bty) && bty != "n" && !isFALSE(dot_values("frame.plot", ...)$frame.plot)) {
      box(bty = bty, col = "grey60", lwd = 0.8)
    }
  }
  if (!own || (!is.null(xticks) && axes && xaxt != "n")) {
    do.call(draw_axis, c(list(1, args), xticks))
  }

  plot_grid(grid)
}

## Draw a legend where it covers none of the data, or as little as possible. The
## top right corner is tried first, then the other corners, then the rest of the
## plot. `drawn` is a list of the lines (x, y) and bands (x, lower, upper).
place_legend <- function(drawn, ..., box.col = NA, bg = adjustcolor("white", 0.8)) {
  ## positions on a log axis are in powers of 10, as in `par("usr")`
  pos <- function(v, axis) if (par(axis)) suppressWarnings(log10(v)) else v
  val <- function(v, axis) if (par(axis)) 10^v else v

  ## each piece of a line or band between two time steps, as a rectangle
  pieces <- do.call(rbind, lapply(drawn, function(d) {
    lower <- NVL(d$lower, d$y)
    upper <- NVL(d$upper, d$y)
    obs <- which(!is.na(lower) & !is.na(upper))
    if (length(obs) == 0) return(NULL)
    i <- obs[seq_len(max(length(obs) - 1, 1))]
    k <- obs[pmin(seq_along(i) + 1, length(obs))]
    data.frame(x0 = pos(pmin(d$x[i], d$x[k]), "xlog"), x1 = pos(pmax(d$x[i], d$x[k]), "xlog"),
               y0 = pos(pmin(lower[i], lower[k]), "ylog"), y1 = pos(pmax(upper[i], upper[k]), "ylog"))
  }))

  ## its width and height are negative on a reversed axis
  box <- legend("topright", ..., plot = FALSE)$rect
  usr <- par("usr")
  pad <- 0.02 * c(usr[2] - usr[1], usr[4] - usr[3])
  lefts <- c(usr[2] - pad[1] - box$w, usr[1] + pad[1], (usr[1] + usr[2] - box$w) / 2)
  tops <- c(usr[4] - pad[2], usr[3] + pad[2] + box$h)
  spots <- rbind(expand.grid(left = lefts[1:2], top = tops),
                 expand.grid(left = lefts, top = seq(tops[1], tops[2], length.out = 25)))
  covered <- mapply(function(left, top) {
    sum(pieces$x1 >= min(left, left + box$w) & pieces$x0 <= max(left, left + box$w) &
          pieces$y1 >= min(top, top - box$h) & pieces$y0 <= max(top, top - box$h), na.rm = TRUE)
  }, spots$left, spots$top)

  best <- spots[which.min(covered), ]
  legend(val(best$left, "xlog"), val(best$top, "ylog"), ..., box.col = box.col, bg = bg)
}

## Epidemic plot of a stochastic model, shared by `plot.icm`,
## `plot.netsim(type = "epi")`, and `plot.epi.data.frame`.
plot_epi <- function(x, y = NULL, sims = NULL, legend = NULL,
                     mean.col = NULL, qnts.col = NULL, sim.lwd = NULL,
                     sim.col = NULL, sim.alpha = NULL, popfrac = FALSE,
                     qnts = 0.5, qnts.alpha = 0.3, qnts.smooth = TRUE,
                     mean.line = TRUE, mean.smooth = TRUE, add = FALSE,
                     mean.lwd = 2, mean.lty = NULL, xlim = NULL,
                     ylim = NULL, main = NULL, xlab = NULL, ylab = NULL,
                     sim.lines = FALSE, grid = NULL, leg.cex = 0.8,
                     ...) {
  ## Model dimensions ##
  nsteps <- x$control$nsteps
  offset <- epi_start(x) - 1
  nsims <- x$control$nsims
  sims <- if (is.null(sims)) seq_len(nsims) else sims
  if (max(sims) > nsims || min(sims) < 1) {
    stop("Set sim to between 1 and ", nsims)
  }

  ## `sims` selects the simulations the plot describes, so the data is
  ## restricted to them here and every summary drawn below is calculated over
  ## the same set
  x <- subset_epi_sims(x, sims)
  nsims <- x$control$nsims
  groups <- x$param$groups
  if (is.null(groups) || !is.numeric(groups)) {
    groups <- 1
  }

  ## Compartments ##
  nocomp <- is.null(y)
  if (nocomp) {
    legend <- if (is.null(legend)) TRUE else legend
    y <- grep(".num$", names(x$epi), value = TRUE)
    if (groups == 2) {
      y <- c(y, grep(".num.g2$", names(x$epi), value = TRUE))
    }
  } else if (!all(y %in% names(x$epi))) {
    stop("Specified y is not available in object")
  }
  lcomp <- length(y)

  ## The default plot of a two-group model colors by compartment and dashes the
  ## second group, as `plot.dcm` does.
  pal <- epi_colors(lcomp)
  lty <- rep(1, lcomp)
  if (nocomp && groups == 2) {
    states <- sub("\\.g2$", "", y)
    pal <- pal[match(states, unique(states))]
    lty <- ifelse(states == y, 1, 2)
  }

  x <- denom(x, y, popfrac)
  items <- lapply(y, function(nm) {
    dat <- as.matrix(x$epi[[nm]])
    list(data = dat, time = seq_len(nrow(dat)) + offset)
  })

  draw_epi(items, labels = y, pal = pal, lty = lty, xlim = NVL(xlim, c(offset, offset + nsteps)),
           legend = legend, mean.col = mean.col, qnts.col = qnts.col, sim.lwd = sim.lwd,
           sim.col = sim.col, sim.alpha = sim.alpha, popfrac = popfrac, qnts = qnts,
           qnts.alpha = qnts.alpha, qnts.smooth = qnts.smooth, mean.line = mean.line,
           mean.smooth = mean.smooth, add = add, mean.lwd = mean.lwd, mean.lty = mean.lty,
           ylim = ylim, main = main, xlab = xlab, ylab = ylab, sim.lines = sim.lines,
           grid = grid, leg.cex = leg.cex, ...)
}

## Draw items over time with one color each: the outputs of one model for
## `plot_epi()`, or one output of several models for `plot_models()`. An item has
## `data`, a matrix with one column per simulation, and `time`, the time of each
## row. The mean of an item with `exact = TRUE`, a deterministic curve, is not
## smoothed.
draw_epi <- function(items, labels, pal = epi_colors(length(items)), lty = 1, legend = NULL,
                     mean.col = NULL, qnts.col = NULL, sim.lwd = NULL,
                     sim.col = NULL, sim.alpha = NULL, popfrac = FALSE,
                     qnts = 0.5, qnts.alpha = 0.3, qnts.smooth = TRUE,
                     mean.line = TRUE, mean.smooth = TRUE, add = FALSE,
                     mean.lwd = 2, mean.lty = NULL, xlim = NULL,
                     ylim = NULL, main = NULL, xlab = NULL, ylab = NULL,
                     sim.lines = FALSE, grid = NULL, leg.cex = 0.8, ...) {
  n <- length(items)
  nsims <- vapply(items, function(item) ncol(item$data), numeric(1))
  per_item <- function(value, default) rep(NVL(value, default), length.out = n)
  log <- NVL(dot_values("log", ...)$log, "")

  if (is.null(sim.alpha)) {
    sim.alpha <- ifelse(nsims == 1, 0.9, pmax(0.05, 1 - log10(nsims) / 3))
  }
  mean.pal <- adjustcolor(per_item(mean.col, pal), 0.9)
  qnts.pal <- per_item(qnts.col, pal)
  sim.pal <- mapply(adjustcolor, per_item(sim.col, pal), per_item(sim.alpha), USE.NAMES = FALSE)
  sim.lwd <- per_item(sim.lwd, 0.75)
  mean.lwd <- per_item(mean.lwd, 2)
  mean.lty <- per_item(mean.lty, lty)
  sim.lty <- per_item(lty)

  ## The mean lines and quantile bands are calculated once, and used for the axis
  ## limits, the drawing, and the placement of the legend
  qnts <- if (any(nsims > 1)) check_qnts(qnts)
  means <- if (mean.line) {
    lapply(items, function(item) {
      get_means(item$data, mean.smooth && !isTRUE(item$exact), item$time)
    })
  }
  bands <- lapply(items, function(item) {
    if (ncol(item$data) > 1) get_bands(item$data, qnts, qnts.smooth, item$time)
  })

  ## Plot window ##
  if (!add) {
    if (is.null(ylim)) {
      drawn <- c(unlist(lapply(means, `[[`, "y")), band_values(bands))
      if (sim.lines || is.null(drawn)) {
        drawn <- c(drawn, unlist(lapply(items, `[[`, "data")))
      }
      ylim <- if (popfrac) c(0, 1) else default_ylim(drawn, log)
      ylim <- log_limits(ylim, drawn, log, "y")
    }
    xlim <- log_limits(xlim, unlist(lapply(items, `[[`, "time")), log, "x")
    plot_frame(xlim, ylim, xlab = NVL(xlab, "Time"),
               ylab = NVL(ylab, if (popfrac) "Prevalence" else "Number"),
               main = NVL(main, ""), grid = grid, ...)
  } else if (isTRUE(grid)) {
    plot_grid(grid)
  }

  ## Quantile bands ##
  for (j in seq_len(n)) {
    draw_bands(bands[[j]], qnts.pal[j], qnts.alpha)
  }

  ## Simulation lines ##
  if (sim.lines) {
    for (j in seq_len(n)) {
      for (i in seq_len(nsims[j])) {
        ys <- items[[j]]$data[, i]
        lines(items[[j]]$time, ys, lwd = sim.lwd[j], col = sim.pal[j], lty = sim.lty[j],
              type = line_type(ys), pch = 16)
      }
    }
  }

  ## Mean lines ##
  if (mean.line) {
    for (j in seq_len(n)) {
      lines(means[[j]]$x, means[[j]]$y, lwd = mean.lwd[j], col = mean.pal[j], lty = mean.lty[j],
            type = line_type(means[[j]]$y), pch = 16)
    }
  }

  ## Legend ##
  if (isTRUE(as.logical(legend))) {
    spread <- if (sim.lines) {
      lapply(items, function(item) {
        obs <- rowSums(!is.na(item$data)) > 0
        list(x = item$time[obs],
             lower = apply(item$data[obs, , drop = FALSE], 1, min, na.rm = TRUE),
             upper = apply(item$data[obs, , drop = FALSE], 1, max, na.rm = TRUE))
      })
    }
    place_legend(c(means, unlist(bands, recursive = FALSE), spread),
                 legend = labels, lty = if (mean.line) mean.lty else sim.lty, lwd = 2,
                 col = if (mean.line) mean.pal else per_item(sim.col, pal), cex = leg.cex)
  }
  invisible(NULL)
}

# Helper Functions --------------------------------------------------------


# Calculate denominators
denom <- function(x, y, popfrac) {

  cont.val <- if (inherits(x, "dcm")) "nruns" else "nsims"
  if (popfrac) {
    for (i in seq_along(y)) {
      dname <- paste(strsplit(y[i], "[.]")[[1]][-1], collapse = ".")
      if (inherits(x$control$new.mod, "dcm_transitions") &&
            y[i] %in% attr(x$control$new.mod, "compartments")) {
        dname <- if (grepl("\\.g2$", y[i])) "num.g2" else "num"
      }
      x$epi[[y[i]]] <- x$epi[[y[i]]] / x$epi[[dname]]
    }
  }
  if (!popfrac && x$control[[cont.val]] == 1) {
    for (j in seq_along(y)) {
      x$epi[[y[j]]] <- data.frame(x$epi[[y[j]]])
    }
  }

  return(x)
}
