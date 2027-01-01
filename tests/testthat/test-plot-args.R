context("plot arguments and limits")

si_dcm <- function() {
  dcm(param.dcm(inf.prob = 0.2, act.rate = 1), init.dcm(s.num = 100, i.num = 1),
      control.dcm(type = "SI", nsteps = 20, verbose = FALSE))
}

si_icm <- function(nsims = 4) {
  set.seed(1)
  icm(param.icm(inf.prob = 0.2, act.rate = 0.5), init.icm(s.num = 200, i.num = 5),
      control.icm(type = "SI", nsteps = 10, nsims = nsims, verbose = FALSE))
}

# values of one argument in each call that `expr` makes to lines()
line_args <- function(expr, arg) {
  out <- list()
  local_mocked_bindings(
    lines = function(...) {
      out[[length(out) + 1]] <<- list(...)[[arg]]
      invisible(NULL)
    },
    .package = "EpiModel"
  )
  force(expr)
  unlist(out)
}

# titles drawn by a plot call, read from the display list of a recorded plot
drawn_titles <- function(expr) {
  pdf(NULL)
  on.exit(dev.off())
  dev.control("enable")
  force(expr)
  calls <- lapply(recordPlot()[[1]], function(z) as.list(z[[2]]))
  nms <- vapply(calls, function(z) z[[1]]$name, character(1))
  unlist(lapply(calls[nms %in% c("C_title", "C_mtext")], function(z) z[[2]]))
}

test_that("one color applies to every line", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  black <- adjustcolor("black", 0.9)
  mod <- si_icm()
  expect_equal(line_args(plot(mod, mean.col = "black"), "col"), rep(black, 2))
  expect_equal(line_args(plot(as.data.frame(mod), y = c("s.num", "i.num"), mean.col = "black"), "col"),
               rep(black, 2))

  two <- dcm(param.dcm(inf.prob = 0.2, inf.prob.g2 = 0.1, act.rate = 1, balance = "g1"),
             init.dcm(s.num = 100, i.num = 1, s.num.g2 = 100, i.num.g2 = 1),
             control.dcm(type = "SI", nsteps = 20, verbose = FALSE))
  expect_equal(line_args(plot(two, col = "black"), "col"), rep(black, 4))
})

test_that("plot.dcm uses one line width per compartment", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  mod <- si_dcm()
  expect_equal(line_args(plot(mod, lwd = c(1, 4)), "lwd"), c(1, 4))
})

test_that("default limits hold negative values and small rates", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  mod <- si_dcm()
  mod <- mutate_epi(mod, rate = i.num / 1000, less = i.num - 200)
  plot(mod, y = "rate")
  expect_lt(par("usr")[4], 0.2)
  plot(mod, y = "less")
  expect_lte(par("usr")[3], min(mod$epi$less))

  sim <- mutate_epi(si_icm(), less = i.num - 200)
  plot(sim, y = "less", mean.smooth = FALSE)
  expect_lte(par("usr")[3], min(sim$epi$less))
  plot(as.data.frame(sim), y = "less", mean.smooth = FALSE)
  expect_lte(par("usr")[3], min(sim$epi$less))
})

test_that("smoothed lines stay within the data and bands do not cross", {
  set.seed(2)
  dat <- matrix(rpois(60 * 5, rep(c(rep(0, 5), 1:55), 5)), 60)
  expect_gte(min(get_means(dat, TRUE)$y), 0)
  band <- get_bands(dat, 0.5, TRUE)[[1]]
  expect_gte(min(band$lower), 0)
  expect_true(all(band$lower <= band$upper))
})

test_that("a statistic with no data does not shift the others", {
  data <- array(rep(1:3, each = 4), c(4, 3, 1))
  tab <- data.frame(Target = 1:3, "Sim Mean" = c(1, NA, 3), row.names = letters[1:3], check.names = FALSE)
  sel <- validate_stats_selection(tab, data, "c")
  expect_equal(unique(c(sel$data)), 3)
  expect_equal(sel$targets, 3)
})

test_that("plots of a data frame do not depend on its rows or simulation numbers", {
  mod <- si_icm()
  df <- as.data.frame(mod)
  expect_equal(df2epi(df[order(df$time, df$sim), ])$i.num, df2epi(df)$i.num)

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  some <- as.data.frame(mod, sim = c(2, 4))
  expect_no_error(plot(some, y = "i.num", sim.lines = TRUE))
  expect_no_error(plot(some, y = "i.num", sims = 4))
  expect_error(plot(some, y = "i.num", sims = 1), "sims must be among")

  some$s.num.g2 <- some$s.num
  some$i.num.g2 <- some$i.num
  expect_length(line_args(plot(some), "lwd"), 4)
})

test_that("network and diagnostic plots use main, sim.col, and ylim", {
  skip_on_cran()
  set.seed(1)
  est <- netest(network_initialize(n = 50), formation = ~edges, target.stats = 25,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0), verbose = FALSE)
  dx <- netdx(est, nsims = 2, nsteps = 10, verbose = FALSE,
              nwstats.formula = ~edges + concurrent + degree(0:3))
  sim <- netsim(est, param.net(inf.prob = 0.3), init.net(i.num = 5),
                control.net(type = "SI", nsteps = 10, nsims = 2, verbose = FALSE))

  for (type in c("epi", "formation", "duration", "dissolution", "network")) {
    expect_true("My title" %in% drawn_titles(plot(sim, type = type, main = "My title")))
  }
  dists <- list(cumulative = data.frame(degree = 0:1, prop = c(0.4, 0.6), sim = 1))
  for (method in c("l", "b")) {
    expect_true("My title" %in% drawn_titles(plot(dx, method = method, main = "My title")))
    expect_true("My title" %in% drawn_titles(plot_degree_dist(dists, method = method, main = "My title")))
  }
  expect_true("My title" %in% drawn_titles(plot(dx, stats = "edges", main = "My title")))

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  cols <- line_args(plot(dx, stats = "edges", sim.lines = TRUE, sim.col = "red"), "col")
  expect_equal(cols, c("red", "red", "black"))
  plot(dx, method = "b", ylim = c(0, 500))
  expect_gte(par("usr")[4], 500)
  dx$stats.table.formation$Target[1] <- 300
  plot(dx, method = "b")
  expect_gte(par("usr")[4], 300)
  expect_equal(par("oma"), rep(0, 4))
})

test_that("comp_plot stays in the panel it was given", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 2))
  mod <- si_icm()
  comp_plot(mod, at = 5)
  expect_equal(par("mfg")[1:2], c(1, 1))
  comp_plot(mod, at = 10)
  expect_equal(par("mfg")[1:2], c(1, 2))
})

test_that("geom_bands works with aesthetics set in ggplot()", {
  p <- ggplot2::ggplot(as.data.frame(si_icm()), ggplot2::aes(time, i.num)) + geom_bands()
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("a transmission matrix with reinfection cannot be a tree", {
  tm <- data.frame(at = c(2, 4, 6), sus = c(2, 3, 4), inf = c(1, 2, 1))
  class(tm) <- c("transmat", class(tm))
  expect_s3_class(as.phylo.transmat(tm), "phylo")

  twice <- rbind(tm, data.frame(at = 9, sus = 3, inf = 4))
  expect_error(as.phylo.transmat(twice), "includes reinfection")
  # person 1 infects others before being infected
  seed <- rbind(tm, data.frame(at = 9, sus = 1, inf = 5))
  expect_error(as.phylo.transmat(seed), "includes reinfection")

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_error(plot(twice), "style = \"network\"")
  twice[c("infDur", "transProb", "actRate", "finalProb")] <- 1
  expect_no_error(plot(twice, style = "network"))
})
