# Helper function to convert a `data.frame` obtained with
# `as.data.frame(netsim)` back into an `epi` list format.
df2epi <- function(x) {
  first <- min(x$time)
  n_steps <- max(x$time) - first + 1L
  sims <- unique(x$sim)
  # values are placed by time and simulation, so the rows can be in any order
  cells <- cbind(x$time - first + 1L, match(x$sim, sims))
  epi_names <- setdiff(names(x), c("time", "sim"))
  sapply(
    epi_names,
    \(nme) {
      t <- matrix(NA, nrow = n_steps, ncol = length(sims))
      t[cells] <- x[[nme]]
      t <- as.data.frame(t)
      names(t) <- paste0("sim", sims)
      t
    },
    USE.NAMES = TRUE,
    simplify = FALSE
  )
}

## The parts of a model that the epidemic plots read, from its data frame
epi_from_df <- function(x) {
  list(
    epi = df2epi(x),
    param = list(groups = if (any(grepl("\\.num\\.g2$", names(x)))) 2 else 1),
    control = list(
      nsteps = max(x$time) - min(x$time) + 1L,
      epi.start = min(x$time),
      nsims = length(unique(x$sim))
    )
  )
}

## Positions of the simulations numbered `sims` in a data frame, which may hold
## only some of the simulations of the model
match_sims <- function(sims, x) {
  ids <- unique(x$sim)
  if (!all(sims %in% ids)) {
    stop("sims must be among the simulations in the data frame", call. = FALSE)
  }
  if (!is.null(sims)) match(sims, ids)
}

#' @title Plot Epidemic Model Results From a Netsim Data.Frame
#'
#' @description This function is a wrapper around `plot.netsim` accepting a
#'   `data.frame` obtain with `as.data.frame(netsim_object)`.
#'
#' @param x A `data.frame` obtain with `as.data.frame(netsim_object)`.
#' @param add If `TRUE`, new plot window is not called and lines are added
#'        to existing plot window.
#' @inheritParams plot.netsim
#'
#' @method plot epi.data.frame
#' @export
#'
#' @keywords plot
plot.epi.data.frame <- function(x, y = NULL, sims = NULL, legend = NULL,
                                mean.col = NULL, qnts.col = NULL, sim.lwd = NULL,
                                sim.col = NULL, sim.alpha = NULL, popfrac = FALSE,
                                qnts = 0.5, qnts.alpha = 0.3, qnts.smooth = TRUE,
                                mean.line = TRUE, mean.smooth = TRUE, add = FALSE,
                                mean.lwd = 2, mean.lty = NULL, xlim = NULL,
                                ylim = NULL, main = NULL, xlab = NULL, ylab = NULL,
                                sim.lines = FALSE, grid = NULL, leg.cex = 0.8,
                                ...) {
  plot_epi(
    epi_from_df(x), y, match_sims(sims, x), legend, mean.col, qnts.col, sim.lwd, sim.col, sim.alpha,
    popfrac, qnts, qnts.alpha, qnts.smooth, mean.line, mean.smooth, add,
    mean.lwd, mean.lty, xlim, ylim, main, xlab, ylab, sim.lines, grid,
    leg.cex, ...
  )
}
