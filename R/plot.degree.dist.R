## Plotting helper for the degree distributions returned by get_degree_dist.
##
## `dists` is a named list of data.frames, one per distribution to draw, in the
## long format returned by `get_degree_dist`. All are drawn in a single panel
## on a shared degree axis, so that the momentary and cumulative distributions
## of one model can be compared directly.
plot_degree_dist <- function(dists, method = "l", maxdeg = NULL,
                             sim.lines = FALSE, sim.col = NULL, sim.lwd = NULL,
                             mean.line = TRUE, mean.col = NULL, mean.lwd = 2,
                             mean.lty = 1, qnts = 0.5, qnts.col = NULL,
                             qnts.alpha = 0.3, draw_legend = NULL, grid = NULL,
                             xlim = NULL, ylim = NULL, xlab = NULL, ylab = NULL,
                             main = NULL, ...) {

  method <- match.arg(method, c("l", "b"))
  nseries <- length(dists)
  nsims <- length(unique(dists[[1]]$sim))

  ## shared degree axis across the distributions being drawn
  ndeg <- max(vapply(dists, function(d) max(d$degree), numeric(1))) + 1

  ## proportion of nodes at each degree, as a (degree x sim) matrix
  mats <- lapply(dists, function(d) {
    m <- matrix(0, nrow = ndeg, ncol = nsims)
    obs <- seq_len(length(d$degree) / nsims)
    m[obs, ] <- matrix(d$prop, ncol = nsims)
    m
  })

  ## mean degree of each distribution, before any truncation of the axis
  means <- vapply(mats, function(m) mean(colSums(m * (seq_len(ndeg) - 1))),
                  numeric(1))

  ## collapse the tail of the axis into a final "maxdeg+" category
  lumped <- !is.null(maxdeg) && maxdeg < ndeg - 1
  if (lumped) {
    mats <- lapply(mats, function(m) {
      out <- m[seq_len(maxdeg + 1), , drop = FALSE]
      out[maxdeg + 1, ] <- colSums(m[seq(maxdeg + 1, ndeg), , drop = FALSE])
      out
    })
    ndeg <- maxdeg + 1
  }
  degs <- seq_len(ndeg) - 1

  ## Color palettes, following plot.netsim: blue then red
  bpal <- epi_colors(nseries)
  sim.col <- rep(NVL(sim.col, bpal), length.out = nseries)
  mean.col <- rep(NVL(mean.col, bpal), length.out = nseries)
  qnts.col <- rep(NVL(qnts.col, bpal), length.out = nseries)
  sim.lwd <- NVL(sim.lwd, max(c(1 - nsims * 0.05, 0.5)))

  qnts <- if (is.numeric(qnts) && nsims > 1) check_qnts(qnts)
  bands <- lapply(mats, get_bands, qnts, qnts.smooth = FALSE, time = degs)

  xlab <- NVL(xlab, "Degree")
  ylab <- NVL(ylab, "Proportion of Nodes")
  ylim <- NVL(ylim, c(0, 1.05 * max(unlist(c(
    lapply(mats, rowMeans),
    if (isTRUE(sim.lines)) mats,
    band_values(bands)
  )))))

  draw_legend <- NVL(draw_legend, nseries > 1)
  legend.txt <- paste0(names(dists), " (mean = ", round(means, 2), ")")

  ## axis labels: every degree if the axis is short, otherwise pretty ticks,
  ## with the collapsed final category flagged with a "+"
  ticks <- if (ndeg <= 15) degs else degs[degs %in% pretty(degs)]
  if (lumped && !maxdeg %in% ticks) {
    ticks <- c(ticks, maxdeg)
  }
  tick.labs <- as.character(ticks)
  if (lumped) {
    tick.labs[ticks == maxdeg] <- paste0(maxdeg, "+")
  }

  if (method == "l") {
    plot_frame(NVL(xlim, range(degs)), ylim, xlab, ylab, main, grid, ...,
               xticks = list(at = ticks, labels = tick.labs))

    for (j in seq_len(nseries)) {
      draw_bands(bands[[j]], qnts.col[j], qnts.alpha)
      if (isTRUE(sim.lines)) {
        apply(mats[[j]], 2, function(y) {
          lines(degs, y, lwd = sim.lwd, col = sim.col[j])
        })
      }
      if (isTRUE(mean.line)) {
        lines(degs, rowMeans(mats[[j]]), lwd = mean.lwd, col = mean.col[j],
              lty = mean.lty)
        points(degs, rowMeans(mats[[j]]), pch = 16, col = mean.col[j])
      }
    }

    if (isTRUE(draw_legend)) {
      place_legend(lapply(mats, function(m) list(x = degs, y = rowMeans(m))),
                   legend = legend.txt, lwd = 2, col = mean.col, cex = 0.8)
    }
  }

  if (method == "b") {
    heights <- do.call(rbind, lapply(mats, rowMeans))
    dimnames(heights) <- list(names(dists), degs)

    ## bar labels are drawn from the tick set rather than by barplot itself,
    ## which thins them unpredictably when the degree axis is long
    dots <- list(...)
    own <- own_axes(names(dots))
    bar.args <- modifyList(
      list(height = heights, beside = TRUE, ylim = ylim, xlab = xlab, ylab = ylab, main = main,
           axisnames = FALSE, axes = own, col = mean.col, border = NA),
      dots
    )
    ## the window first, then the grid, then the bars on top of it
    mids <- do.call(barplot, modifyList(bar.args, list(col = "transparent", border = "transparent")),
                    quote = TRUE)
    if (!own) {
      draw_axis(2, dots[names(dots) %in% axis_args])
    }
    if (!isFALSE(grid)) {
      plot_grid(NULL)
    }
    do.call(barplot, modifyList(bar.args, list(add = TRUE, axes = FALSE, ann = FALSE)), quote = TRUE)
    if (!isFALSE(dots$axes) && NVL(dots$xaxt, par("xaxt")) != "n") {
      axis(1, at = colMeans(mids)[match(ticks, degs)], labels = tick.labs, lty = 0)
    }

    ## narrower ranges are drawn as thicker lines
    for (j in seq_len(nseries)) {
      for (k in seq_along(qnts)) {
        segments(mids[j, ], bands[[j]][[k]]$lower, mids[j, ], bands[[j]][[k]]$upper,
                 lwd = 2 * k - 1)
      }
    }

    if (isTRUE(draw_legend)) {
      legend("topright", legend = legend.txt, pch = 15, col = bar.args$col,
             cex = 0.8, bty = "n")
    }
  }
}
