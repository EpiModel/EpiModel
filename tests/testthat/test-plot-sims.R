context("plot sims selection for stochastic models")

# `plot.icm` and `plot_netsim_epi` are sibling paths over the same summary
# statistics, so the `sims` behavior is checked identically for both.

# Capture what a plot call draws, by mocking the two drawing functions used for
# the mean line, the simulation lines, and the quantile band.
capture_drawing <- function(expr) {
  drawn.lines <- list()
  drawn.polygons <- list()

  local_mocked_bindings(
    lines = function(x, y, ..., type = "l", pch = NULL) {
      drawn.lines[[length(drawn.lines) + 1]] <<- list(x = x, y = y, type = type, pch = pch)
      invisible(NULL)
    },
    polygon = function(x, y, ..., border = NULL) {
      drawn.polygons[[length(drawn.polygons) + 1]] <<- list(x = x, y = y, border = border)
      invisible(NULL)
    },
    .package = "EpiModel"
  )

  force(expr)
  list(lines = drawn.lines, polygons = drawn.polygons)
}

build_icm <- function() {
  set.seed(1)
  param <- param.icm(inf.prob = 0.2, act.rate = 0.5)
  init <- init.icm(s.num = 200, i.num = 5)
  control <- control.icm(type = "SI", nsteps = 10, nsims = 4, verbose = FALSE)
  icm(param, init, control)
}

build_netsim <- function() {
  set.seed(1)
  nw <- network_initialize(n = 50)
  est <- netest(nw, formation = ~edges, target.stats = 25,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)
  control <- control.net(type = "SI", nsteps = 10, nsims = 4, verbose = FALSE)
  netsim(est, param.net(inf.prob = 0.3), init.net(i.num = 5), control)
}

test_that("sims restricts the mean line to the selected simulations", {
  skip_on_cran()
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  for (mod in list(build_icm(), build_netsim())) {
    all.sims <- rowMeans(mod$epi$i.num)
    two.sims <- rowMeans(mod$epi$i.num[, 1:2])
    expect_false(isTRUE(all.equal(all.sims, two.sims)))

    drawn <- capture_drawing(
      plot(mod, y = "i.num", sims = 1:2, mean.smooth = FALSE,
           sim.lines = FALSE, qnts = FALSE)
    )
    expect_length(drawn$lines, 1)
    expect_equal(drawn$lines[[1]]$y, two.sims)

    ## the default remains the mean over every simulation
    drawn <- capture_drawing(
      plot(mod, y = "i.num", mean.smooth = FALSE, sim.lines = FALSE,
           qnts = FALSE)
    )
    expect_equal(drawn$lines[[1]]$y, all.sims)

    ## a single simulation plots itself as the mean
    drawn <- capture_drawing(
      plot(mod, y = "i.num", sims = 3, mean.smooth = FALSE,
           sim.lines = FALSE, qnts = FALSE)
    )
    expect_equal(drawn$lines[[1]]$y, mod$epi$i.num[, 3])
  }
})

test_that("sims restricts the quantile band to the selected simulations", {
  skip_on_cran()
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  for (mod in list(build_icm(), build_netsim())) {
    expected <- apply(mod$epi$i.num[, 1:3], 1, quantile, probs = c(0.25, 0.75))

    drawn <- capture_drawing(
      plot(mod, y = "i.num", sims = 1:3, qnts = 0.5, qnts.smooth = FALSE,
           mean.line = FALSE, sim.lines = FALSE)
    )
    expect_length(drawn$polygons, 1)
    expect_equal(drawn$polygons[[1]]$y,
                 unname(c(expected[1, ], rev(expected[2, ]))))

    ## a single simulation has no band to draw
    drawn <- capture_drawing(
      plot(mod, y = "i.num", sims = 2, qnts = 0.5, mean.line = FALSE,
           sim.lines = FALSE)
    )
    expect_length(drawn$polygons, 0)
  }
})

test_that("sims restricts the simulation lines to the selected simulations", {
  skip_on_cran()
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  for (mod in list(build_icm(), build_netsim())) {
    drawn <- capture_drawing(
      plot(mod, y = "i.num", sims = c(2, 4), sim.lines = TRUE,
           mean.line = FALSE, qnts = FALSE)
    )
    expect_length(drawn$lines, 2)
    expect_equal(drawn$lines[[1]]$y, mod$epi$i.num[, 2])
    expect_equal(drawn$lines[[2]]$y, mod$epi$i.num[, 4])

    expect_error(plot(mod, y = "i.num", sims = 9), "Set sim to between 1 and 4")
    expect_error(plot(mod, y = "i.num", sims = 0), "Set sim to between 1 and 4")
  }
})

test_that("sims behaves the same through plot.epi.data.frame", {
  skip_on_cran()
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  mod <- build_netsim()
  df <- as.data.frame(mod)
  two.sims <- rowMeans(mod$epi$i.num[, 1:2])

  drawn <- capture_drawing(
    plot(df, y = "i.num", sims = 1:2, mean.smooth = FALSE, sim.lines = FALSE,
         qnts = FALSE)
  )
  expect_equal(drawn$lines[[1]]$y, two.sims)
})

test_that("a variable recorded at one time step is drawn as a point (#1188)", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  for (mod in list(build_icm(), build_netsim())) {
    mod$epi$survey <- mod$epi$i.num
    mod$epi$survey[-7, ] <- NA
    survey <- unlist(mod$epi$i.num[7, ])

    for (smooth in c(TRUE, FALSE)) {
      drawn <- capture_drawing(
        plot(mod, y = "survey", mean.smooth = smooth, qnts.smooth = smooth, qnts = 1)
      )
      expect_equal(range(drawn$polygons[[1]]$y), range(survey))
      expect_equal(unique(drawn$polygons[[1]]$x), 7)
      # without its border, a band at one step would not show
      expect_false(is.na(drawn$polygons[[1]]$border))
      mean.line <- drawn$lines[[1]]
      expect_equal(mean.line$type, "p")
      expect_equal(mean.line$pch, 16)
      expect_equal(mean.line$x[!is.na(mean.line$y)], 7)
      expect_equal(mean.line$y[!is.na(mean.line$y)], mean(survey))
    }

    drawn <- capture_drawing(plot(mod, y = "survey", sim.lines = TRUE, mean.line = FALSE))
    expect_equal(vapply(drawn$lines, `[[`, "", "type"), rep("p", 4))
    # any other variable is still a line
    drawn <- capture_drawing(plot(mod, y = "i.num", sim.lines = TRUE))
    expect_equal(vapply(drawn$lines, `[[`, "", "type"), rep("l", 5))
    expect_true(is.na(drawn$polygons[[1]]$border))
  }
})

test_that("netsim plots with one or two time steps (#1188)", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)

  est <- netest(network_initialize(n = 50), formation = ~edges, target.stats = 25,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0), verbose = FALSE)
  run <- function(nsteps) {
    control <- control.net(type = "SI", nsteps = nsteps, nsims = 3, verbose = FALSE)
    netsim(est, param.net(inf.prob = 0.3), init.net(i.num = 5), control)
  }
  expect_no_error(plot(run(1)))
  # flows are not recorded at step 1
  expect_no_error(plot(run(2), y = "si.flow"))
})
