context("Print Functions")

test_that("print.dcm", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = 1)
  control <- control.dcm(type = "SI", nsteps = 500)
  mod <- dcm(param, init, control)
  expect_output(print(mod), "EpiModel Simulation")
  expect_output(print(mod), "Model class: dcm")
  expect_output(print(mod), "Model type: SI")
  expect_output(print(mod), "inf.prob = 0.2")
  expect_output(print(mod), "act.rate = 0.25")
  expect_output(print(mod), "Variables: s.num i.num si.flow num")
})

test_that("print.icm", {
  param <- param.icm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.icm(s.num = 500, i.num = 1)
  control <- control.icm(type = "SI", nsteps = 10, nsims = 2, verbose = FALSE)
  mod <- icm(param, init, control)
  expect_output(print(mod), "EpiModel Simulation")
  expect_output(print(mod), "Model class: icm")
  expect_output(print(mod), "Model type: SI")
  expect_output(print(mod), "inf.prob = 0.2")
  expect_output(print(mod), "act.rate = 0.25")
  expect_output(print(mod), "Variables: s.num i.num num si.flow")
})

test_that("print.netest", {
  skip_on_cran()
  nw <- network_initialize(n = 100)
  formation <- ~edges
  target.stats <- 50
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), duration = 10)
  est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)
  expect_output(print(est), "EpiModel Network Estimation")
  expect_output(print(est), "Model class: netest")
  expect_output(print(est), "Estimation Method: ERGM with Edges Approximation")
  expect_output(print(est), "Formation: ~edges")
  expect_output(print(est), "Target Statistics: 50")
  expect_output(print(est), "Target Statistics: 10")
})

test_that("print.netsim", {
  skip_on_cran()
  nw <- network_initialize(n = 100)
  nw <- set_vertex_attribute(nw, "group", rep(c(1, 2), each = 50))
  formation <- ~edges
  target.stats <- 50
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), duration = 20)
  est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)
  param <- param.net(inf.prob = 0.3, inf.prob.g2 = 0.15)
  init <- init.net(i.num = 10, i.num.g2 = 10)
  control <- control.net(type = "SI", nsteps = 10, nsims = 1, verbose = FALSE)
  mod <- netsim(est, param, init, control)
  expect_output(print(mod), "EpiModel Simulation")
  expect_output(print(mod), "Model class: netsim")
  expect_output(print(mod), "Model type: SI")
  expect_output(print(mod), "No. NW groups: 2")
  expect_output(print(mod), "Variables: s.num i.num num s.num.g2")
})

test_that("print.disscoefs", {
  o <- dissolution_coefs(dissolution = ~offset(edges), duration = 25)
  expect_output(print(o), "Dissolution Coefficients")
  expect_output(print(o), "Crude Coefficient: 3.178054")
  expect_output(print(o), "Mortality/Exit Rate: 0")

  o <- dissolution_coefs(dissolution = ~offset(edges), duration = 25,
                         d.rate = 0.001)
  expect_is(o, "disscoef")
  expect_output(print(o), "Mortality/Exit Rate: 0.001")

  o <- dissolution_coefs(dissolution =
                           ~offset(edges) + offset(nodematch("race")),
                         duration = c(20, 10))
  expect_output(print(o), "2.944439 -0.7472144")
  expect_output(print(o), "Mortality/Exit Rate: 0")
  expect_output(print(o), "Target Statistics: 20 10")

  o <- dissolution_coefs(dissolution =
                           ~offset(edges) + offset(nodematch("race")),
                         duration = c(20, 10), d.rate = 0.001)
  expect_output(print(o), "Crude Coefficient: 2.944439 -0.7472144")
  expect_output(print(o), "Adjusted Coefficient: 2.98524 -0.7678231")
})

test_that("print.param", {
  p <- param.dcm(inf.prob = 0.1, rec.rate = 0.1)
  expect_output(print(p), "DCM Parameters")

  p <- param.icm(inf.prob = 0.1, rec.rate = 0.1)
  expect_output(print(p), "ICM Parameters")

  p <- param.net(inf.prob = 0.1, rec.rate = 0.1)
  expect_output(print(p), "Model Parameters")
  expect_output(print(p), "act.rate = 1")
})

test_that("print.init", {
  i <- init.dcm(s.num = 10, i.num = 10)
  expect_output(print(i), "DCM Initial Conditions")

  i <- init.icm(s.num = 10, i.num = 10)
  expect_output(print(i), "ICM Initial Conditions")

  i <- init.net(s.num = 10, i.num = 10)
  expect_output(print(i), "Network Model Initial Conditions")
})

test_that("print.control", {
  co <- control.dcm(type = "SI", nsteps = 10)
  expect_output(print(co), "DCM Control Settings")
  expect_output(print(co), "odemethod = lsoda")

  co <- control.icm(type = "SI", nsteps = 10)
  expect_output(print(co), "ICM Control Settings")

  co <- control.net(type = "SI", nsteps = 10)
  expect_output(print(co), "Network Model Control Settings")
  #FLAG 4/23
  #expect_output(print(co), "Base Modules: initialize.FUN")
})

context("summary methods: at-out-of-range guards")

test_that("summary.dcm rejects at outside the simulation range", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 1, rec.rate = 0.1)
  init <- init.dcm(s.num = 100, i.num = 1, r.num = 0)
  control <- control.dcm(type = "SIR", nsteps = 20)
  mod <- dcm(param, init, control)

  expect_error(summary(mod, at = 0),
               "Specify at as one of the time steps of the model, between 1 and 20")
  expect_error(summary(mod, at = 25),
               "Specify at as one of the time steps of the model, between 1 and 20")
})

test_that("summary.netsim rejects at outside the simulation range", {
  skip_on_cran()
  nw <- network_initialize(n = 30)
  est <- netest(nw, formation = ~edges, target.stats = 15,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)
  control <- control.net(type = "SI", nsteps = 5, nsims = 1,
                         verbose = FALSE)
  mod <- netsim(est, param.net(inf.prob = 0.3),
                init.net(i.num = 5), control)

  expect_error(summary(mod, at = 0), "Specify at between 1 and 5")
  expect_error(summary(mod, at = 99), "Specify at between 1 and 5")
})

test_that("summary.netsim prints every epi variable for type = NULL", {
  skip_on_cran()
  track <- function(dat, at) {
    dat <- set_epi(dat, "my-var", at + runif(1))
    dat <- set_epi(dat, "never", NA)
    if (at >= 4) dat <- set_epi(dat, "late", rpois(1, 10))
    dat
  }
  set.seed(1)
  nw <- network_initialize(n = 30)
  est <- netest(nw, formation = ~edges, target.stats = 15,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)
  control <- control.net(type = NULL, nsteps = 8, nsims = 4,
                         infection.FUN = infection.net, track.FUN = track,
                         verbose = FALSE)
  mod <- netsim(est, param.net(inf.prob = 0.3), init.net(i.num = 5), control)
  # a variable with a value in the first simulation only
  mod$epi$one.sim <- mod$epi$num
  mod$epi$one.sim[, 2:4] <- NA

  # read the table back from the printed output
  read_table <- function(...) {
    out <- capture.output(summary(...))
    seps <- grep("^-{60}", out)
    read.table(text = out[(seps[2] + 1):(seps[3] - 1)], header = TRUE,
               check.names = FALSE)
  }
  # the same table from the values in `epi`, in row `row`
  expected_table <- function(x, row) {
    t(vapply(x$epi, function(d) {
      vals <- as.numeric(unlist(d[row, ]))
      vals <- vals[!is.na(vals)]
      if (length(vals) == 0) return(rep(NA_real_, 5))
      c(mean(vals), sd(vals), quantile(vals, c(0.025, 0.5, 0.975)))
    }, numeric(5)))
  }

  for (at in c(1, 5, 8)) {
    expect_silent(tab <- read_table(mod, at = at))
    expect_identical(rownames(tab), names(mod$epi))
    expect_identical(names(tab), c("mean", "sd", "2.5%", "50%", "97.5%"))
    expect_equal(unname(as.matrix(tab)), unname(round(expected_table(mod, at), 3)))
  }
  # no value: every column is `NA`; one value: only the standard deviation is
  expect_true(all(is.na(tab["never", ])))
  expect_equal(unlist(tab["one.sim", ], use.names = FALSE), c(30, NA, 30, 30, 30))
  expect_equal(unname(as.matrix(read_table(mod, at = 8, digits = 1))),
               unname(round(expected_table(mod, 8), 1)))

  # a variable that holds text does not stop the others from being summarized
  txt <- mod
  txt$epi$phase <- as.data.frame(lapply(mod$epi$num, function(x) rep("a", 8)))
  tab <- read_table(txt, at = 5)
  expect_true(all(is.na(tab["phase", ])))
  expect_equal(tab[names(mod$epi), ], read_table(mod, at = 5))

  # one simulation
  one <- get_sims(mod, 2)
  expect_silent(tab <- read_table(one, at = 5))
  expect_true(all(is.na(tab$sd)))
  expect_equal(tab["my-var", "mean"], round(mod$epi[["my-var"]][5, 2], 3))

  # time steps labeled from a later one
  late <- truncate_sim(mod, at = 4, reset.time = FALSE)
  expect_equal(read_table(late, at = 5), read_table(mod, at = 5))
  expect_output(summary(late, at = 5), "Time: 5")
  expect_error(summary(late, at = 3), "Specify at between 4 and 8")
  expect_error(summary(mod, at = 2.5), "Specify at between 1 and 8")
  expect_error(summary(mod, at = factor("5")), "Specify at between 1 and 8")

  # header, with and without the number of groups
  expect_output(summary(mod, at = 5), "Model type: NULL\n.*No. NW groups: 1\n")
  mod$param$groups <- NULL
  expect_false(any(grepl("groups", capture.output(summary(mod, at = 5)))))

  # the table is printed in full whatever `max.print` is
  old <- options(max.print = 10)
  on.exit(options(old))
  expect_identical(rownames(read_table(mod, at = 5)), names(mod$epi))
})
