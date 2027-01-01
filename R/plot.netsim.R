#' @title Plot Data from a Stochastic Network Epidemic Model
#'
#' @description Plots epidemiological and network data from a stochastic network
#'              model simulated with [netsim()].
#'
#' @param x An `EpiModel` model object of class `netsim`.
#' @param type Type of plot: `"epi"` for epidemic model results,
#'        `"network"` for a static network plot (`plot.network`),
#'        or `"formation"`, `"duration"`, or `"dissolution"` for
#'        network formation, duration, or dissolution statistics.
#' @param y Output compartments or flows from `netsim` object to plot.
#' @param popfrac If `TRUE`, plot prevalence of values rather than numbers
#'        (see details).
#' @param sim.lines If `TRUE`, plot individual simulation lines.
#' @param sims If `type="epi"` or `"formation"`, a vector of
#'        simulation numbers to plot. The plot then describes those
#'        simulations alone: the mean line and quantile bands are calculated
#'        over them, not over the full set. If `type="network"`, a single
#'        simulation number for which to plot the network, or else `"min"`
#'        to plot the simulation number with the lowest disease prevalence,
#'        `"max"` for the simulation with the highest disease prevalence,
#'        or `"mean"` for the simulation with the prevalence closest to the
#'        mean across simulations at the specified time step.
#' @param sim.col Vector of any standard R color format for simulation lines.
#' @param sim.lwd Line width for simulation lines.
#' @param sim.alpha Transparency level for simulation lines, where
#'        0 = transparent and 1 = opaque (see `adjustcolor` function).
#' @param mean.line If `TRUE`, plot mean of simulations across time.
#' @param mean.smooth If `TRUE`, smooth the mean line with Friedman's super
#'        smoother (see [stats::supsmu()]), which lowers sharp peaks slightly. Use
#'        `FALSE` to plot the mean at each time step.
#' @param mean.col Vector of any standard R color format for mean lines.
#' @param mean.lwd Line width for mean lines.
#' @param mean.lty Line type for mean lines. The default is solid, and dashed for
#'        the second group in the default plot of a two-group model.
#' @param qnts If numeric, plot polygon of simulation quantiles based on the
#'        range implied by the argument (see details). A vector plots one polygon
#'        for each range. If `FALSE`, suppress polygon from plot.
#' @param qnts.col Vector of any standard R color format for polygons.
#' @param qnts.alpha Transparency level for quantile polygons, where 0 =
#'        transparent and 1 = opaque (see `adjustcolor` function).
#' @param qnts.smooth If `TRUE`, smooth the edges of the quantile polygons in the
#'        same way.
#' @param legend If `TRUE`, plot default legend.
#' @param leg.cex Legend scale size.
#' @param grid The default, `NULL`, draws light horizontal grid lines behind the
#'        data. If `TRUE`, vertical lines are added (see [grid()]), and if
#'        `FALSE` there is no grid.
#' @param add If `TRUE`, new plot window is not called and lines are added
#'        to existing plot window. For `type = "epi"` only.
#' @param network Network number, for simulations with multiple networks
#'        representing the population.
#' @param at If `type = "network"`, time step for network graph.
#' @param col.status If `TRUE` and `type="network"`, automatic disease
#'        status colors (blue = susceptible, red = infected, green = recovered).
#' @param shp.g2 If `type = "network"` and `x` is for a two-group model,
#'        shapes for the Group 2 vertices, with acceptable inputs of "triangle"
#'        and "square". Group 1 vertices will remain circles.
#' @param vertex.cex Relative size of plotted vertices if `type="network"`,
#'        with implicit default of 1.
#' @param stats If `type="formation","duration","dissolution"`, statistics
#'        to plot. For `type = "formation"`, `stats` are among those
#'        specified in `nwstats.formula` of [control.net()]; for
#'        `type = "duration", "dissolution"`, `stats` are among those
#'        of the dissolution model (without `offset()`). The default is
#'        to plot all statistics.
#' @param targ.line If `TRUE`, plot target or expected value line for
#'        the statistic of interest.
#' @param targ.col Vector of standard R colors for target statistic lines, with
#'        default colors based on `RColorBrewer` color palettes.
#' @param targ.lwd Line width for the line showing the target statistic values.
#' @param targ.lty Line type for the line showing the target statistic values.
#' @param plots.joined If `TRUE` and
#'        `type="formation","duration","dissolution"`, combine all
#'        statistics in one plot, versus one plot per statistic if
#'        `FALSE`.
#' @param method Plot method for `type="formation", "duration", "dissolution"`,
#'        with options of `"l"` for line plots and `"b"` for box plots.
#' @param duration.imputed If `type = "duration"`, a logical indicating
#'        whether or not to impute starting times for relationships extant at
#'        the start of the simulation. Defaults to `TRUE` when
#'        `type = "duration"`.
#' @param ylim The y limits (y1, y2) of the plot. The default, `NULL`, sets
#'        the limits from the range of the values plotted.
#' @param ... Additional arguments to pass.
#' @inheritParams graphics::plot
#'
#' @details
#' This plot function can produce three types of plots with a stochastic network
#' model simulated through [netsim()]:
#'
#'  1. **`type="epi"`**: epidemic model results (e.g., disease
#'        prevalence and incidence) may be plotted.
#'  2. **`type="network"`**: a static network plot will be
#'        generated. A static network plot of a dynamic network is a
#'        cross-sectional extraction of that dynamic network at a specific
#'        time point. This plotting function wraps the
#'        [`network::plot.network`] function in the `network` package.
#'        Consult the help page for `plot.network` for all of the plotting
#'        parameters. In addition, four plotting parameters specific to
#'        `netsim` plots are available: `sim`, `at`,
#'        `col.status`, and `shp.g2`.
#'  3. **`type="formation"`**: summary network statistics related
#'        to the network model formation are plotted. These plots are similar
#'        to the formation plots for `netdx` objects. When running a
#'        `netsim` simulation, one must specify there that
#'        `save.nwstats=TRUE`; the plot here will then show the network
#'        statistics requested explicitly in `nwstats.formula`, or will use
#'        the formation formula set in `netest` otherwise.
#'  4. **`type="duration","dissolution"`**: as in
#'        [plot.netdx()]; supported in `plot.netsim` only when
#'        the dissolution model is `~offset(edges)`, `tergmLite` is
#'        `FALSE`, and `save.network` is `TRUE`.
#'
#' @details
#' When `type="epi"`, this plotting function will extract the
#' epidemiological output from a model object of class `netsim` and plot
#' the time series data of disease prevalence and other results. The summary
#' statistics that the function calculates and plots are individual simulation
#' lines, means of the individual simulation lines, and quantiles of those
#' individual simulation lines. The mean line, toggled on with
#' `mean.line=TRUE`, is calculated as the row mean across simulations at
#' each time step.
#'
#' Compartment prevalences are the size of a compartment over some denominator.
#' To plot the raw numbers from any compartment, use `popfrac=FALSE`; this
#' is the default for any plots of flows. The `popfrac` parameter
#' calculates and plots the denominators of all specified compartments using
#' these rules: 1) for one-group models, the prevalence of any compartment is
#' the compartment size divided by the total population size; 2) for two-group
#' models, the prevalence of any compartment is the compartment size divided by
#' the group population size. For any prevalences that are not automatically
#' calculated, the [mutate_epi()] function may be used to add new
#' variables to the `netsim` object to plot or analyze.
#'
#' The quantiles show the range of outcome values within a certain specified
#' quantile range. By default, the interquartile range is shown: that is the
#' middle 50% of the data. This is specified by `qnts=0.5`. To show the
#' middle 95% of the data, specify `qnts=0.95`. To toggle off the polygons
#' where they are plotted by default, specify `qnts=FALSE`. To show both ranges,
#' with the wider one lighter, specify `qnts=c(0.5, 0.95)`.
#'
#' The default colors are those of [epi_colors()]. In the default plot of
#' a two-group model, the lines of the second group are dashed. To compare several models, plot a
#' list of them (see [plot.list()]).
#'
#' When `type="network"`, this function will plot cross sections of the
#' simulated networks at specified time steps. Because it is only possible to
#' plot one time step from one simulation at a time, it is necessary to enter
#' these in the `at` and `sims` parameters. To aid in visualizing
#' representative and extreme simulations at specific time steps, the
#' `sims` parameter may be set to `"mean"` to plot the simulation in
#' which the disease prevalence is closest to the average across all
#' simulations, `"min"` to plot the simulation in which the prevalence is
#' lowest, and `"max"` to plot the simulation in which the prevalence is
#' highest.
#'
#' @method plot netsim
#' @export
#'
#' @keywords plot
#' @seealso [`network::plot.network`], [mutate_epi()], [plot.list()]
#'
#' @examples
#' \donttest{
#' ## SI Model without Network Feedback
#' # Initialize network and set network model parameters
#' nw <- network_initialize(n = 100)
#' nw <- set_vertex_attribute(nw, "group", rep(1:2, each = 50))
#' formation <- ~edges
#' target.stats <- 50
#' coef.diss <- dissolution_coefs(dissolution = ~offset(edges), duration = 20)
#'
#' # Estimate the network model
#' est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)
#'
#' # Simulate the epidemic model
#' param <- param.net(inf.prob = 0.3, inf.prob.g2 = 0.15)
#' init <- init.net(i.num = 10, i.num.g2 = 10)
#' control <- control.net(type = "SI", nsteps = 20, nsims = 3,
#'                        verbose = FALSE, save.nwstats = TRUE,
#'                        nwstats.formula = ~edges + meandeg + concurrent)
#' mod <- netsim(est, param, init, control)
#'
#' # Plot epidemic trajectory
#' plot(mod)
#' plot(mod, type = "epi", grid = TRUE)
#' plot(mod, type = "epi", popfrac = TRUE)
#' plot(mod, type = "epi", y = "si.flow", qnts = 1, ylim = c(0, 4))
#' plot(mod, type = "epi", y = "i.num", qnts = c(0.5, 0.95))
#'
#' # Plot static networks
#' oldpar <- par(no.readonly = TRUE)
#' par(mar = c(0, 0, 0, 0))
#' plot(mod, type = "network", vertex.cex = 1.5)
#'
#' # Automatic coloring of infected nodes as red
#' par(mfrow = c(1, 2), mar = c(0, 0, 2, 0))
#' plot(mod, type = "network", main = "Min Prev | Time 20",
#'      col.status = TRUE, at = 20, sims = "min", vertex.cex = 1.25)
#' plot(mod, type = "network", main = "Max Prev | Time 20",
#'      col.status = TRUE, at = 20, sims = "max", vertex.cex = 1.25)
#'
#' # Automatic shape by group number (circle = group 1)
#' par(mar = c(0, 0, 0, 0))
#' plot(mod, type = "network", at = 20, col.status = TRUE,
#'      shp.g2 = "square")
#' plot(mod, type = "network", at = 20, col.status = TRUE,
#'      shp.g2 = "triangle", vertex.cex = 2)
#'
#' # Plot formation statistics
#' par(mfrow = c(1,1), mar = c(3,3,1,1), mgp = c(2,1,0))
#' plot(mod, type = "formation", grid = TRUE)
#' plot(mod, type = "formation", plots.joined = FALSE)
#' plot(mod, type = "formation", sims = 2:3)
#' plot(mod, type = "formation", plots.joined = FALSE,
#'      stats = c("edges", "concurrent"))
#' plot(mod, type = "formation", stats = "meandeg",
#'      mean.lwd = 1, qnts.col = "seagreen", mean.col = "black")
#' par(oldpar)
#' }
#'
plot.netsim <- function(x, type = "epi", y = NULL, popfrac = FALSE,
                        sim.lines = FALSE, sims = NULL, sim.col = NULL,
                        sim.lwd = NULL, sim.alpha = NULL, mean.line = TRUE,
                        mean.smooth = TRUE, mean.col = NULL, mean.lwd = 2,
                        mean.lty = NULL, qnts = 0.5, qnts.col = NULL,
                        qnts.alpha = 0.3, qnts.smooth = TRUE, legend = NULL,
                        leg.cex = 0.8, grid = NULL, add = FALSE, network = 1,
                        at = 1, col.status = FALSE, shp.g2 = NULL,
                        vertex.cex = NULL, stats = NULL, targ.line = TRUE,
                        targ.col = NULL, targ.lwd = 2, targ.lty = 2,
                        plots.joined = NULL, duration.imputed = TRUE,
                        method = "l", main = NULL, xlim = NULL, xlab = NULL,
                        ylim = NULL, ylab = NULL, ...) {

  type <- match.arg(
    type,
    c("epi", "network", "formation", "duration", "dissolution")
  )

  if (type == "network") {
    plot_netsim_network(x, at, sims, network, shp.g2, col.status, vertex.cex,
                        main = NVL(main, ""), ...)
  } else if (type == "epi") {
    plot_epi(
      x, y, sims, legend, mean.col, qnts.col, sim.lwd, sim.col, sim.alpha,
      popfrac, qnts, qnts.alpha, qnts.smooth, mean.line, mean.smooth, add,
      mean.lwd, mean.lty, xlim, ylim, main, xlab, ylab, sim.lines, grid,
      leg.cex, ...
    )
  } else {
    plot_netsim_stats(
      x, type, sims, stats, network, duration.imputed, method, sim.lines,
      sim.col, sim.lwd, mean.line, mean.smooth, mean.col, mean.lwd, NVL(mean.lty, 1),
      qnts, qnts.col, qnts.alpha, qnts.smooth, targ.line, targ.col, targ.lwd,
      targ.lty, plots.joined, legend, grid, xlim, xlab, ylim, ylab, main = main, ...
    )
  }
}

plot_netsim_network <- function(x, at, sims, network, shp.g2, col.status, vertex.cex, ...) {
  # Network plot ------------------------------------------------------------
  if (x$control$tergmLite) {
    stop("networkDyanmic object is not saved in tergmLite netsim simulation.
      Check control setting tergmLite")
  }

  nsteps <- x$control$nsteps
  if (at > nsteps) {
    stop("Specify a time step between 1 and ", nsteps)
  }

  sims <- if (is.null(sims)) 1 else sims
  if (length(sims) > 1 ||
        (!is.numeric(sims) && !(sims %in% c("mean", "max", "min")))) {
    stop("sims argument must be single simulation number",
         "or \"mean\", \"max\", or \"min\" ")
  }

  sims.arg <- sims
  if (sims == "mean") {
    sims <- which.min(
      abs(as.numeric(x$epi$i.num[at, ]) - mean(as.numeric(x$epi$i.num[at, ])))
    )
    sims.val <- as.numeric(x$epi$i.num[at, sims])
  } else if (sims == "max") {
    sims <- as.numeric(which.max(x$epi$i.num[at, ]))
    sims.val <- x$epi$i.num[at, sims]
  } else if (sims == "min") {
    sims <- as.numeric(which.min(x$epi$i.num[at, ]))
    sims.val <- x$epi$i.num[at, sims]
  }

  obj <- get_network(x, sims, network, collapse = TRUE, at = at)
  tergmLite <- x$control$tergmLite
  miss_vertex.cex <- is.null(vertex.cex)

  if (!is.null(shp.g2)) {
    if (all(!shp.g2 %in% c("square", "triangle"))) {
      stop("shp.g2 accepts inputs of either \"square\" or \"triangle\" ")
    }

    grp.flag <- length(unique(get_vertex_attribute(obj, "group")))
    if (grp.flag == 2) {
      mids <- idgroup(obj)
      if (shp.g2 == "square") {
        vertex.sides <- ifelse(mids == 1, 50, 4)
        vertex.rot <- 45
      }
      if (shp.g2 == "triangle") {
        vertex.sides <- ifelse(mids == 1, 50, 3)
        vertex.rot <- 90
      }
    } else {
      warning("shp.g2 applies to two-group networks only, so ignoring.")
      vertex.sides <- 50
      vertex.rot <- 0
    }
  } else {
    vertex.sides <- 50
    vertex.rot <- 0
  }
  if (miss_vertex.cex) {
    vertex.cex <- 1
  }
  if (col.status) {
    if (tergmLite) {
      stop("Plotting status colors requires tergmLite=FALSE in netsim
        control settings.")
    }
    pal <- adjustcolor(epi_colors(3), 0.85)
    testatus <- get.vertex.attribute.active(obj, "testatus", at = at)
    cols <- rep(pal[1], length(testatus))
    cols[testatus == "i"] <- pal[2]
    cols[testatus == "r"] <- pal[3]
    plot.network(obj, vertex.col = cols, vertex.border = "white",
                 edge.col = "grey40", vertex.sides = vertex.sides,
                 vertex.rot = vertex.rot, vertex.cex = vertex.cex,
                 displaylabels = FALSE, ...)
    if (sims.arg %in% c("mean", "max", "min")) {
      mtext(side = 1, text = paste("Sim =", sims, " | Prev =", sims.val))
    }
  } else {
    plot.network(obj, vertex.sides = vertex.sides, vertex.rot = vertex.rot,
                 vertex.cex = vertex.cex, displaylabels = FALSE, ...)
  }
}

plot_netsim_stats <- function(x, type, sims, stats, network, duration.imputed,
                              method, sim.lines, sim.col, sim.lwd,
                              mean.line, mean.smooth, mean.col, mean.lwd,
                              mean.lty, qnts, qnts.col, qnts.alpha, qnts.smooth,
                              targ.line, targ.col, targ.lwd, targ.lty,
                              plots.joined, legend, grid, xlim, xlab,
                              ylim, ylab, ...) {
  sims <- if (is.null(sims)) seq_len(x$control$nsims) else sims
  if (max(sims) > x$control$nsims)
    stop("Maximum sim number is ", x$control$nsims)
  nsims <- length(sims)

  # Formation plot ----------------------------------------------------------
  if (type == "formation") {
    data <- get_nwstats(x, sims, network, mode = "list")
    ## target stats
    nwparam <- get_nwparam(x, network)
    ts <- nwparam$target.stats
    tsn <- nwparam$target.stats.names
    names(ts) <- tsn
  } else {
    ## duration/dissolution plot
    if (x$control$save.diss.stats && x$control$save.network &&
          !x$control$tergmLite && !is.null(x$diss.stats) &&
          !is.null(x$nwparam[[network]]$coef.diss) &&
          x$nwparam[[network]]$coef.diss$diss.model.type == "edgesonly") {

      if (any(unlist(lapply(x$diss.stats, `[[`, "anyNA")))) {
        message(
          "\nNOTE: Duration & dissolution data contains undefined values due ",
          "to zero edges of some dissolution dyad type(s) on some time step;",
          " these undefined values will be set to 0 when processing the data."
        )
      }

      if (type == "duration") {
        elt <- if (duration.imputed) "meanageimputed" else "meanage"
        data <- lapply(sims, \(sim) x$diss.stats[[sim]][[network]][[elt]])
        ts <- x$nwparam[[network]]$coef.diss$duration
        ylab <- NVL(ylab, "Mean Age of Active Ties")
      } else { # if type is "dissolution"
        elt <- "propdiss"
        data <- lapply(sims, \(sim) x$diss.stats[[sim]][[network]][[elt]])
        ts <- 1 / x$nwparam[[network]]$coef.diss$duration
        ylab <- NVL(ylab, "Proportion of Ties Dissolved")
      }
    } else {
      stop(
        "Cannot produce duration/dissolution plot from `netsim` object ",
        "unless `save.diss.stats` is `TRUE`, `save.network` is `TRUE`, ",
        "`tergmLite` is `FALSE`, `keep.diss.stats` is `TRUE` (if ",
        "merging), the network is not a `netclique` or `netcensus` layer, ",
        "and dissolution model is edges-only"
      )
    }
  }

  # only the names, means, and targets are used here, so the effective sample
  # sizes of the full table are not calculated
  data <- lapply(data, function(d) structure(d, ess = rep(NA_real_, ncol(d))))
  stats_table <- make_stats_table(data, ts)
  data <- array(unlist(data), dim = c(dim(data[[1]]), nsims))

  sel <- validate_stats_selection(stats_table, data, stats, "netsim object")
  data <- sel$data
  nmstats <- sel$nmstats
  targets <- sel$targets

  plot_stats_table(
    data = data,
    nmstats = nmstats,
    method = method,
    sim.lines = sim.lines,
    sim.col = sim.col,
    sim.lwd = sim.lwd,
    mean.line = mean.line,
    mean.smooth = mean.smooth,
    mean.col = mean.col,
    mean.lwd = mean.lwd,
    mean.lty = mean.lty,
    qnts = qnts,
    qnts.col = qnts.col,
    qnts.alpha = qnts.alpha,
    qnts.smooth = qnts.smooth,
    targ.line = targ.line,
    targ.col = targ.col,
    targ.lwd = targ.lwd,
    targ.lty = targ.lty,
    plots.joined = plots.joined,
    draw_legend = legend,
    grid = grid,
    targets = targets,
    dynamic = TRUE, # always dynamic in netsim
    xlim = xlim, xlab = xlab,
    ylim = ylim, ylab = ylab,
    # network statistics follow the epi trackers of a truncated object
    time.offset = epi_start(x) - 1L,
    ...
  )
}
