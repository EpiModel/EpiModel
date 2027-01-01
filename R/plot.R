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

## Smooth a line with Friedman's super smoother. It can overshoot near the ends
## of a line, for example below zero people, so the smoothed values are kept
## within the range of the data.
smooth_line <- function(x, y) {
  ss <- suppressWarnings(supsmu(x = x, y = y))
  ss$y <- pmin(pmax(ss$y, min(y, na.rm = TRUE)), max(y, na.rm = TRUE))
  ss
}

## Limits 10% beyond the smallest and largest values, for values of either sign
pad_range <- function(lower, upper) {
  c(lower - 0.1 * abs(lower), upper + 0.1 * abs(upper))
}

draw_qnts <- function(x, y, qnts, qnts.pal, qnts.smooth,
                      loc = "epi", plot.qnts = 1, qnts.min_max = "max",
                      offset = 0) {

  qnt.min <- 1E10
  qnt.max <- -1E10

  lcomp <- length(y)
  for (j in seq_len(lcomp)) {
    quants <- c((1 - qnts) / 2, 1 - ((1 - qnts) / 2))
    qnt.prev <- apply(
      x[[loc]][[y[j]]], 1,
      function(x) quantile(x, c(quants[1], quants[2]), na.rm = TRUE)
    )
    complete_rows <- complete.cases(t(qnt.prev))
    x_cords <- seq_len(ncol(qnt.prev))[complete_rows] + offset
    xx <- c(x_cords, rev(x_cords))
    qnt.prev <- qnt.prev[, complete_rows, drop = FALSE]
    if (qnts.smooth == FALSE) {
      yy <- c(qnt.prev[1, ], rev(qnt.prev[2, ]))
    } else {
      lower <- smooth_line(seq_len(ncol(qnt.prev)), qnt.prev[1, ])$y
      upper <- smooth_line(seq_len(ncol(qnt.prev)), qnt.prev[2, ])$y
      yy <- c(lower, rev(pmax(upper, lower)))
    }
    if (plot.qnts == 1) {
      # a band at a single time step has no area, so its border is drawn
      polygon(xx, yy, col = qnts.pal[j],
              border = if (length(x_cords) == 1) qnts.pal[j] else NA)
    } else {
      qnt.max[j] <-  max(yy)
      qnt.min[j] <-  min(yy)
    }
  }
  if (plot.qnts == 0 && qnts.min_max == "max") {
    return(max(qnt.max))
  } else if (plot.qnts == 0 && qnts.min_max == "min") {
    return(min(qnt.min))
  }
}


draw_means <- function(x, y, mean.smooth, mean.lwd,
                       mean.pal, mean.lty, loc = "epi",
                       plot.means = 1, mean.min_max = "max",
                       offset = 0) {

  mean.min <- 1E10
  mean.max <- -1E10

  lcomp <- length(y)

  for (j in seq_len(lcomp)) {
    mean.prev <- rowMeans(x[[loc]][[y[j]]], na.rm = TRUE)
    xs <- seq_along(mean.prev) + offset
    if (mean.smooth == TRUE) {
      smoother <- smooth_line(xs, mean.prev)
      mean.prev <- smoother$y
      xs <- smoother$x
    }
    if (plot.means == 1) {
      lines(x = xs, y = mean.prev, lwd = mean.lwd[j],
            col = mean.pal[j], lty = mean.lty[j],
            type = line_type(mean.prev), pch = 16)
    } else {
      mean.max[j] <-  max(mean.prev, na.rm = TRUE)
      mean.min[j] <-  min(mean.prev, na.rm = TRUE)
    }
  }
  if (plot.means == 0 && mean.min_max == "max") {
    return(max(mean.max))
  } else if (plot.means == 0 && mean.min_max == "min") {
    return(min(mean.min))
  }
}

get_qnts <- function(data, qnts, qnts.smooth) {
  if (qnts < 0 || qnts > 1) {
    stop("qnts must be between 0 and 1")
  }
  quants <- c((1 - qnts) / 2, 1 - ((1 - qnts) / 2))
  qnt.prev <- apply(data, 1, function(x) {
    quantile(x, c(quants[1], quants[2]), na.rm = TRUE)
  })
  if (isFALSE(qnts.smooth)) {
    xx <- c(seq_len(ncol(qnt.prev)), rev(seq_len(ncol(qnt.prev))))
    yy <- c(qnt.prev[1, ], rev(qnt.prev[2, ]))
    xx <- xx[!is.na(yy)]
    yy <- yy[!is.na(yy)]
  } else {
    ss1 <- smooth_line(seq_len(ncol(qnt.prev)), qnt.prev[1, ])
    ss2 <- smooth_line(seq_len(ncol(qnt.prev)), qnt.prev[2, ])

    xx <- c(ss1$x, rev(ss2$x))
    yy <- c(ss1$y, rev(pmax(ss2$y, ss1$y)))
  }
  list(x = xx, y = yy)
}

get_means <- function(data, mean.smooth) {
  mean.prev <- rowMeans(data, na.rm = TRUE)
  if (isFALSE(mean.smooth)) {
    xx <- seq_along(mean.prev)
    yy <- mean.prev
    xx <- xx[!is.na(yy)]
    yy <- yy[!is.na(yy)]
  } else {
    ss <- smooth_line(seq_along(mean.prev), mean.prev)
    xx <- ss$x
    yy <- ss$y
  }
  list(x = xx, y = yy)
}

# Helper Functions --------------------------------------------------------


# Calculate denominators
denom <- function(x, y, popfrac) {

  cont.val <- if (inherits(x, "dcm")) "nruns" else "nsims"
  if (popfrac) {
    for (i in seq_along(y)) {
      dname <- paste(strsplit(y[i], "[.]")[[1]][-1], collapse = ".")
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
