#' @title Plot an Output of Several Models Together
#'
#' @description Plots the same epidemic output of several models on one set of
#'   axes, with one color per model, to compare scenarios.
#'
#' @param x A list of models of class `netsim`, `icm`, or `dcm`, or of data
#'   frames from `as.data.frame()` of a `netsim` or `icm` model. The classes can
#'   be mixed. The names of the list are the labels in the legend; without names,
#'   the legend uses the names of the objects.
#' @param y Output to plot, from `epi` of the models. The default is `i.num`. With
#'   more than one output, each gets its own panel.
#' @param ... Other arguments of the epidemic plots in [plot.netsim()], such as
#'   `popfrac`, `sims`, `qnts`, `mean.col`, `sim.lines`, `ylim`, or `main`. Colors,
#'   line widths, and line types are given in the order of the models.
#'
#' @details
#' The axis limits cover every model, which `add = TRUE` cannot do because the
#' first plot sets the limits before the others are drawn. An output that is
#' missing from one of the models is an error that names the model.
#'
#' Lists that hold anything else are plotted as before by [plot.default()].
#'
#' @method plot list
#' @export
#' @keywords plot
#'
#' @examples
#' param1 <- param.icm(inf.prob = 0.2, act.rate = 0.25, rec.rate = 0.02)
#' param2 <- param.icm(inf.prob = 0.2, act.rate = 0.50, rec.rate = 0.02)
#' init <- init.icm(s.num = 500, i.num = 10)
#' control <- control.icm(type = "SIS", nsteps = 100, nsims = 5, verbose = FALSE)
#' base <- icm(param1, init, control)
#' high <- icm(param2, init, control)
#'
#' plot(list(base, high))
#' plot(list("Base" = base, "More acts" = high), y = c("i.num", "si.flow"))
plot.list <- function(x, y = NULL, ...) {
  is.model <- vapply(x, inherits, logical(1), c("netsim", "icm", "dcm", "epi.data.frame"))
  if (length(x) == 0 || !any(is.model)) {
    return(plot_other_list(x, y, deparse1(substitute(x)), deparse1(substitute(y)), ...))
  }
  if (!all(is.model)) {
    stop("Every element of the list must be a netsim, icm, or dcm model, or a data frame of one")
  }
  plot_models(x, labels = model_labels(x, substitute(x)), y = y, ...)
}

## A list that holds no model, drawn as if this method did not exist. The default
## axis labels come from the call, which `plot.default()` cannot see from here.
plot_other_list <- function(x, y, x.name, y.name, ..., xlab = NULL, ylab = NULL) {
  labs <- if (is.null(y)) paste0(x.name, c("$x", "$y")) else c(x.name, y.name)
  plot.default(x, y, xlab = NVL(xlab, labs[1]), ylab = NVL(ylab, labs[2]), ...)
}

## Names of the list, then the names of the objects in a call to `list()`
model_labels <- function(x, expr) {
  labels <- if (is.call(expr) && identical(expr[[1]], quote(list)) && length(expr) == length(x) + 1) {
    vapply(as.list(expr)[-1], function(e) if (is.name(e)) as.character(e) else "", character(1))
  } else {
    character(length(x))
  }
  given <- NVL(names(x), character(length(x)))
  given[is.na(given)] <- ""
  labels <- unname(ifelse(nzchar(given), given, labels))
  ifelse(nzchar(labels), labels, paste("Model", seq_along(x)))
}

plot_models <- function(x, labels, y = NULL, type = "epi", popfrac = FALSE, sims = NULL,
                        legend = TRUE, add = FALSE, main = NULL, xlim = NULL, ylab = NULL, ...) {
  if (!identical(type, "epi")) {
    stop("A list of models can be plotted with type = \"epi\" only")
  }

  ## `sims` refers to the simulation numbers of a data frame, as in its own plot
  sims <- lapply(x, function(m) {
    if (inherits(m, "epi.data.frame")) match_sims(sims, m) else if (!inherits(m, "dcm")) sims
  })
  x <- lapply(x, function(m) if (inherits(m, "epi.data.frame")) epi_from_df(m) else m)
  if (is.null(y)) {
    y <- "i.num"
  }
  for (i in seq_along(x)) {
    miss <- setdiff(y, names(x[[i]]$epi))
    if (length(miss) > 0) {
      stop("Specified y is not available in ", labels[i], ": ", paste(miss, collapse = ", "))
    }
    if (inherits(x[[i]], "dcm") && x[[i]]$control$nruns > 1) {
      stop(labels[i], " has ", x[[i]]$control$nruns, " runs. Use dcm models with one run each")
    }
    if (!is.null(sims[[i]])) {
      if (max(sims[[i]]) > x[[i]]$control$nsims || min(sims[[i]]) < 1) {
        stop("Set sim to between 1 and ", x[[i]]$control$nsims, " for ", labels[i])
      }
      x[[i]] <- subset_epi_sims(x[[i]], sims[[i]])
    }
    x[[i]] <- denom(x[[i]], y, popfrac)
  }

  panels <- length(y) > 1
  if (panels) {
    if (add) {
      stop("add = TRUE needs a single y")
    }
    ops <- panel_pars()
    on.exit(par(ops))
    par(mar = c(2.8, 2.8, 2, 0.8), mgp = c(1.8, 0.6, 0), mfrow = panel_dims(length(y)),
        oma = if (is.null(main)) ops$oma else pmax(ops$oma, c(0, 0, 2, 0)))
  }

  for (nm in y) {
    items <- lapply(x, function(m) {
      dat <- as.matrix(m$epi[[nm]])
      exact <- inherits(m, "dcm")
      list(data = dat, exact = exact,
           time = if (exact) m$control$timesteps else seq_len(nrow(dat)) + epi_start(m) - 1)
    })
    start <- min(vapply(items, function(item) min(item$time) - !item$exact, numeric(1)))
    end <- max(vapply(items, function(item) max(item$time), numeric(1)))
    draw_epi(items, labels, popfrac = popfrac, legend = isTRUE(legend) && nm == y[1],
             add = add, xlim = NVL(xlim, c(start, end)), main = if (panels) nm else main,
             ylab = NVL(ylab, if (popfrac) "Prevalence" else if (panels) "" else nm), ...)
  }
  if (panels && !is.null(main)) {
    mtext(main, side = 3, outer = TRUE, font = 2, line = 0.4)
  }
  invisible(NULL)
}
