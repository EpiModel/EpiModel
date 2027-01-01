context("shared plotting helpers")

build_icm <- function() {
  set.seed(1)
  param <- param.icm(inf.prob = 0.2, act.rate = 0.5)
  init <- init.icm(s.num = 200, i.num = 5)
  icm(param, init, control.icm(type = "SI", nsteps = 10, nsims = 4, verbose = FALSE))
}

test_that("row_quantiles matches quantile()", {
  set.seed(1)
  m <- matrix(rpois(50 * 7, 10), 50)
  m[3, 2:4] <- NA
  m[9, ] <- NA
  m[12, -1] <- NA
  m[20, 2] <- Inf
  m[21, 1] <- -Inf
  for (nsims in c(1, 2, 7)) {
    for (qnts in c(0, 0.5, 0.9, 0.95, 1)) {
      probs <- c((1 - qnts) / 2, 1 - (1 - qnts) / 2)
      dat <- m[, seq_len(nsims), drop = FALSE]
      expect_equal(row_quantiles(dat, probs),
                   unname(apply(dat, 1, quantile, probs, na.rm = TRUE)))
    }
  }
})

test_that("several ranges draw one band each, widest first", {
  expect_equal(check_qnts(c(0.5, 0.95)), c(0.95, 0.5))
  expect_length(check_qnts(FALSE), 0)
  expect_length(check_qnts(0), 0)
  expect_error(check_qnts(c(0.5, 1.5)), "between 0 and 1")

  dat <- matrix(1:40, 4)
  bands <- get_bands(dat, c(0.95, 0.5), FALSE)
  expect_true(all(bands[[1]]$lower < bands[[2]]$lower))
  expect_true(all(bands[[1]]$upper > bands[[2]]$upper))

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  cols <- character()
  local_mocked_bindings(
    polygon = function(..., col) {
      cols <<- c(cols, col)
      invisible(NULL)
    },
    .package = "EpiModel"
  )
  mod <- build_icm()
  plot(mod, y = "i.num", qnts = c(0.5, 0.95), qnts.alpha = 0.4)
  expect_equal(cols, rep(adjustcolor(epi_colors(1), 0.2), 2))
  cols <- character()
  plot(mod, y = "i.num", qnts = 0.95, qnts.alpha = 0.4)
  expect_equal(cols, adjustcolor(epi_colors(1), 0.4))

  # the two ranges are different, and the wider holds the narrower when smoothed
  for (smooth in c(TRUE, FALSE)) {
    bands <- get_bands(as.matrix(mod$epi$i.num), c(0.95, 0.5), smooth)
    expect_true(all(bands[[1]]$lower <= bands[[2]]$lower & bands[[1]]$upper >= bands[[2]]$upper))
    expect_gt(max(bands[[1]]$upper - bands[[2]]$upper), 0)
  }

  # an output with no data is an empty plot
  mod$epi$none <- mod$epi$i.num * NA
  expect_no_error(plot(mod, y = "none"))

  # the limits hold the widest band
  plot(mod, y = "i.num", qnts = c(0.5, 1), qnts.smooth = FALSE)
  expect_gte(par("usr")[4], max(mod$epi$i.num))
})

test_that("bands are smoothed over the time of each step", {
  dat <- matrix(rep(1:40, 3) + rep(0:2, each = 40), 40)
  dat[11:30, ] <- NA
  band <- get_bands(dat, 0.5, TRUE)[[1]]
  expect_equal(band$x, c(1:10, 31:40))
  # a straight line stays straight across the gap
  expect_equal(band$lower, c(1:10, 31:40) + 0.5)
})

test_that("infinite values do not break the bands", {
  dat <- matrix(rep(1:40, 3) + rep(0:2, each = 40), 40)
  dat[20, 1] <- Inf
  for (smooth in c(TRUE, FALSE)) {
    expect_no_warning(band <- get_bands(dat, 1, smooth)[[1]])
    expect_equal(band$x, setdiff(1:40, 20))
    expect_length(band$upper, 39)
  }
})

test_that("epi_colors returns any number of colors", {
  expect_length(unique(epi_colors()), 8)
  expect_equal(epi_colors(10), c(epi_colors(8), epi_colors(2)))
  expect_length(epi_colors(0), 0)
})

test_that("the second group has the colors of the first, with dashed lines", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  set.seed(1)
  mod <- icm(param.icm(inf.prob = 0.2, inf.prob.g2 = 0.1, act.rate = 0.5, balance = "g1"),
             init.icm(s.num = 50, i.num = 5, s.num.g2 = 50, i.num.g2 = 5),
             control.icm(type = "SI", nsteps = 10, nsims = 2, verbose = FALSE))
  drawn <- list()
  local_mocked_bindings(
    lines = function(..., col, lty) {
      drawn[[length(drawn) + 1]] <<- c(col, lty)
      invisible(NULL)
    },
    .package = "EpiModel"
  )
  plot(mod)
  drawn <- do.call(rbind, drawn)
  expect_equal(drawn[, 1], rep(adjustcolor(epi_colors(2), 0.9), 2))
  expect_equal(drawn[, 2], c("1", "1", "2", "2"))

  # a line type given by the caller is used for every line
  drawn <- list()
  plot(mod, mean.lty = 1)
  expect_equal(do.call(rbind, drawn)[, 2], rep("1", 4))

  # simulation lines match the legend when there are no means
  drawn <- list()
  key <- NULL
  local_mocked_bindings(place_legend = function(drawn, lty, ...) key <<- lty, .package = "EpiModel")
  plot(mod, sims = 1, sim.lines = TRUE, mean.line = FALSE)
  expect_equal(key, c(1, 1, 2, 2))
  expect_equal(do.call(rbind, drawn)[, 2], c("1", "1", "2", "2"))
})

test_that("plot.dcm limits leave room for a run added later", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  mod <- dcm(param.dcm(inf.prob = 0.2, act.rate = 1:2, rec.rate = 0.1), init.dcm(s.num = 100, i.num = 1),
             control.dcm(type = "SIS", nsteps = 20, verbose = FALSE))
  plot(mod, y = "i.num", run = 1)
  expect_gte(par("usr")[4], max(mod$epi$i.num))
})

test_that("default_ylim keeps every value on the plot", {
  expect_equal(default_ylim(c(5, 100)), c(0, 110))
  expect_equal(default_ylim(c(80, 100)), c(72, 110))
  # the lower limit of negative values was above the lowest value
  expect_equal(default_ylim(c(-600, -100)), c(-660, -90))
  expect_gt(default_ylim(c(5, 100), log = "y")[1], 0)
  expect_equal(default_ylim(c(0, 0)), c(-1, 1))
  expect_equal(default_ylim(NA_real_), c(0, 1))
})

test_that("the legend moves off the data", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  spot <- function(x, y) {
    plot(1, 1, type = "n", xlim = c(0, 100), ylim = c(0, 100))
    box <- place_legend(list(list(x = x, y = y)), legend = "i.num", lwd = 2)$rect
    c(if (box$left > 50) "right" else "left", if (box$top > 50) "top" else "bottom")
  }
  expect_equal(spot(c(0, 100), c(10, 10)), c("right", "top"))
  expect_equal(spot(c(0, 40, 100), c(0, 95, 95)), c("right", "bottom"))
  expect_equal(spot(c(0, 60, 100), c(0, 0, 100)), c("left", "top"))
})

test_that("runs of a sensitivity analysis are named by the value that varies", {
  run <- function(...) {
    dcm(param.dcm(inf.prob = 0.2, ...), init.dcm(s.num = 100, i.num = 1),
        control.dcm(type = "SIS", nsteps = 5, verbose = FALSE))
  }
  expect_equal(dcm_run_names(run(act.rate = c(0.25, 0.5), rec.rate = 0.1), "i.num"),
               c("act.rate = 0.25", "act.rate = 0.50"))
  expect_equal(dcm_run_names(run(act.rate = 1:2, rec.rate = 1:2 / 10), "i.num"),
               c("run1", "run2"))
  close <- dcm_run_names(run(act.rate = c(0.11111, 0.11112), rec.rate = 0.1), "i.num")
  expect_length(unique(close), 2)

  # the short legend gives the lowest and highest values, in any order of the runs
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  leg <- NULL
  local_mocked_bindings(place_legend = function(drawn, legend, ...) leg <<- legend, .package = "EpiModel")
  mod <- run(act.rate = c(0.4, 0.1, 0.6, 0.3), rec.rate = 0.1)
  plot(mod)
  expect_equal(leg, c("act.rate = 0.1", "...", "act.rate = 0.6"))
  plot(mod, run = 2:3, legend = "full", leg.name = "Scenario")
  expect_equal(leg, c("Scenario 2", "Scenario 3"))
  leg <- NULL
  plot(mod, legend = FALSE)
  expect_null(leg)
})

test_that("plot() of a list compares models on one set of axes", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  low <- build_icm()
  set.seed(2)
  high <- icm(param.icm(inf.prob = 0.5, act.rate = 2), init.icm(s.num = 200, i.num = 5),
              control.icm(type = "SI", nsteps = 20, nsims = 3, verbose = FALSE))

  # limits cover every model, whichever comes first
  plot(list(low, high), mean.smooth = FALSE)
  usr <- par("usr")
  expect_gte(usr[2], 20)
  expect_gte(usr[4], max(rowMeans(high$epi$i.num)))
  plot(list(high, low), mean.smooth = FALSE)
  expect_equal(par("usr"), usr)

  # each label goes with the data of its model, in the order of the list
  drawn <- list()
  local_mocked_bindings(draw_epi = function(items, labels, ...) {
    drawn <<- setNames(lapply(items, function(item) unname(item$data[10, ])), labels)
  }, .package = "EpiModel")
  plot(list(low, high))
  expect_equal(drawn, list(low = unname(unlist(low$epi$i.num[10, ])), high = unname(unlist(high$epi$i.num[10, ]))))
  # `sims` are the numbers in a data frame
  some <- as.data.frame(low, sim = c(2, 4))
  plot(list(low, some), sims = 4)
  expect_equal(unlist(drawn, use.names = FALSE), rep(low$epi$i.num[10, 4], 2))
  expect_error(plot(list(low, some), sims = 1), "sims must be among")
})

test_that("the legend of a list names the models", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  low <- high <- build_icm()
  labels <- NULL
  local_mocked_bindings(place_legend = function(drawn, legend, ...) labels <<- legend, .package = "EpiModel")
  plot(list(low, high))
  expect_equal(labels, c("low", "high"))
  plot(list("Few acts" = low, high, as.data.frame(low)))
  expect_equal(labels, c("Few acts", "high", "Model 3"))
  mods <- list(low, high)
  plot(mods, y = c("i.num", "si.flow"), main = "Two outputs")
  expect_equal(labels, c("Model 1", "Model 2"))
  expect_equal(par("mfrow"), c(1, 1))

  low$epi$extra <- low$epi$i.num
  expect_error(plot(list(low, high), y = "extra"), "not available in high: extra")
  expect_error(plot(list(low, 1)), "Every element of the list")
  expect_error(plot(list(low, high), type = "formation"), "epi")
})

test_that("plot() of other lists is unchanged", {
  # every drawing instruction sent to the device
  drawn <- function(expr) {
    pdf(NULL)
    on.exit(dev.off())
    dev.control("enable")
    force(expr)
    lapply(recordPlot()[[1]], function(z) {
      args <- as.list(z[[2]])
      args[[1]] <- args[[1]]$name
      if (args[[1]] == "C_plotXY") args[[2]] <- args[[2]][c("x", "y")]
      args
    })
  }
  dens <- list(x = 1:3, y = c(2, 9, 4))
  expect_equal(drawn(plot(dens)), drawn(plot.default(dens)))
  expect_equal(drawn(plot(dens, type = "l", xlab = "a")), drawn(plot.default(dens, type = "l", xlab = "a")))
  expect_equal(drawn(plot(dens, panel.first = abline(h = 3))), drawn(plot.default(dens, panel.first = abline(h = 3))))
  expect_equal(drawn(plot(list(1, 2), 1:2)), drawn(plot.default(list(1, 2), 1:2)))
  expect_error(plot(list(1, 2)), "does not have components")
})

test_that("arguments of plot.default() and settings in par() still work", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  mod <- build_icm()
  det <- dcm(param.dcm(inf.prob = 0.2, act.rate = 1), init.dcm(s.num = 100, i.num = 1),
             control.dcm(type = "SI", nsteps = 20, verbose = FALSE))
  for (x in list(mod, det)) {
    expect_no_error(plot(x, y = "i.num", panel.first = abline(v = 5), main = quote(beta[1])))
    expect_no_warning(plot(x, y = "i.num", log = "xy"))
    expect_gt(par("usr")[1], -1)
    expect_gt(par("usr")[3], -1)
  }

  axes <- list()
  local_mocked_bindings(axis = function(side, ...) axes[[side]] <<- list(...), .package = "EpiModel")
  par(las = 3, tcl = -0.9)
  plot(mod)
  expect_null(axes[[2]]$las)
  expect_null(axes[[2]]$tcl)
  # these are left to plot.default()
  axes <- list()
  plot(mod, xaxp = c(0, 10, 5))
  expect_length(axes, 0)
  plot(mod, tck = 1)
  expect_equal(axes[[2]]$tck, 1)
  expect_null(axes[[2]]$tcl)
  expect_no_error(plot(mod, bty = NULL))
})

test_that("panels give back the settings in par()", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  mod <- build_icm()
  par(cex = 1.2, mex = 1.1)
  before <- par(c("cex", "mex", "mar", "mgp", "oma", "mfrow"))
  plot(list(mod, mod), y = c("s.num", "i.num"), main = "Title")
  expect_equal(par(c("cex", "mex", "mar", "mgp", "oma", "mfrow")), before)
})

test_that("the legend avoids the data on reversed axes and around missing steps", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  # limits of the legend that `plot()` draws
  box <- function(mod, ...) {
    drawn <- NULL
    local_mocked_bindings(legend = function(..., plot = TRUE) {
      out <- graphics::legend(..., plot = plot)
      if (plot) drawn <<- out$rect
      invisible(out)
    }, .package = "EpiModel")
    plot(mod, y = "i.num", legend = TRUE, ylim = c(0, 500), ...)
    list(x = sort(c(drawn$left, drawn$left + drawn$w)), y = sort(c(drawn$top, drawn$top - drawn$h)))
  }
  mod <- build_icm()
  mod$epi$i.num[] <- 480
  expect_lt(box(mod)$y[2], 480)
  expect_lt(box(mod, xlim = c(10, 0))$y[2], 480)
  expect_lt(box(mod, sim.lines = TRUE, mean.line = FALSE, qnts = FALSE)$y[2], 480)
  mod$epi$i.num[-9, ] <- NA
  at <- box(mod, mean.smooth = FALSE, qnts = FALSE)
  expect_true(at$x[1] > 9 || at$x[2] < 9 || at$y[1] > 480 || at$y[2] < 480)
})
