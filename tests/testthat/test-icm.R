context("ICM Standard Models")

# SI Models ---------------------------------------------------------------

test_that("SI, 1G, CL: 1 sim", {
  param <- param.icm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.icm(s.num = 500, i.num = 1)
  control <- control.icm(type = "SI", nsteps = 5, nsims = 1, verbose = FALSE)
  x <- icm(param, init, control)
  expect_is(x, "icm")
})

test_that("SI, 1G, CL: 2 sims", {
  skip_on_cran()
  param <- param.icm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.icm(s.num = 500, i.num = 1)
  control <- control.icm(type = "SI", nsteps = 5, nsims = 2, verbose = FALSE)
  x <- icm(param, init, control)
  expect_is(x, "icm")
})

test_that("SI, 1G, OP: 1 sim", {
  skip_on_cran()
  param <- param.icm(inf.prob = 0.2,
                     act.rate = 0.25, a.rate = 1 / 100,
                     ds.rate = 1 / 100, di.rate = 1 / 90)
  init <- init.icm(s.num = 500, i.num = 1)
  control <- control.icm(type = "SI", nsteps = 5, nsims = 1, verbose = FALSE)
  x <- icm(param, init, control)
  expect_is(x, "icm")
})

test_that("SI, 2G, OP: 2 sims", {
  skip_on_cran()
  param <- param.icm(inf.prob = 0.2,
                     act.rate = 0.25, inf.prob.g2 = 0.1, balance = "g1",
                     a.rate = 1 / 100, a.rate.g2 = NA, ds.rate = 1 / 100,
                     ds.rate.g2 = 1 / 100, di.rate = 1 / 90,
                     di.rate.g2 = 1 / 90)
  init <- init.icm(s.num = 500, i.num = 1, s.num.g2 = 500, i.num.g2 = 0)
  control <- control.icm(type = "SI", nsteps = 5, nsims = 2, verbose = FALSE)
  x <- icm(param, init, control)
  expect_is(x, "icm")
})


# SIR Models --------------------------------------------------------------

test_that("SIR, 1G, CL: 1 sim", {
  param <- param.icm(inf.prob = 0.2,
                     act.rate = 0.25, rec.rate = 1 / 50)
  init <- init.icm(s.num = 500, i.num = 1, r.num = 0)
  control <- control.icm(type = "SIR", nsteps = 5, nsims = 1, verbose = FALSE)
  x <- icm(param, init, control)
  expect_is(x, "icm")
})

test_that("SIR, 1G, OP: 1 sim", {
  skip_on_cran()
  param <- param.icm(inf.prob = 0.2,
                     act.rate = 2, rec.rate = 1 / 50, a.rate = 1 / 100,
                     ds.rate = 1 / 100, di.rate = 1 / 90, dr.rate = 1 / 100)
  init <- init.icm(s.num = 500, i.num = 1, r.num = 0)
  control <- control.icm(type = "SIR", nsteps = 5, nsims = 1, verbose = FALSE)
  x <- icm(param, init, control)
  expect_is(x, "icm")
})

test_that("SIR, 2G, OP: 2 sims", {
  skip_on_cran()
  param <- param.icm(inf.prob = 0.2, inf.prob.g2 = 0.1,
                     act.rate = 1, balance = "g1",
                     rec.rate = 1 / 50, rec.rate.g2 = 1 / 50,
                     a.rate = 1 / 100, a.rate.g2 = NA,
                     ds.rate = 1 / 100, ds.rate.g2 = 1 / 100,
                     di.rate = 1 / 90, di.rate.g2 = 1 / 90,
                     dr.rate = 1 / 100, dr.rate.g2 = 1 / 100)
  init <- init.icm(s.num = 500, i.num = 1, r.num = 0,
                   s.num.g2 = 500, i.num.g2 = 1, r.num.g2 = 0)
  control <- control.icm(type = "SIR", nsteps = 5, nsims = 2, verbose = FALSE)
  x <- icm(param, init, control)
  expect_is(x, "icm")
})



# SIS Models --------------------------------------------------------------

test_that("SIS, 1G, CL: 1 sim", {
  param <- param.icm(inf.prob = 0.2,
                     act.rate = 0.25, rec.rate = 1 / 50)
  init <- init.icm(s.num = 500, i.num = 1)
  control <- control.icm(type = "SIS", nsteps = 5, nsims = 1, verbose = FALSE)
  x <- icm(param, init, control)
  expect_is(x, "icm")
})

test_that("SIS, 2G, CL: 2 sims", {
  skip_on_cran()
  param <- param.icm(inf.prob = 0.2,
                     act.rate = 0.25, inf.prob.g2 = 0.1, balance = "g1",
                     rec.rate = 1 / 100, rec.rate.g2 = 1 / 100)
  init <- init.icm(s.num = 500, i.num = 1,
                   s.num.g2 = 500, i.num.g2 = 0)
  control <- control.icm(type = "SIS", nsteps = 5, nsims = 2, verbose = FALSE)
  x <- icm(param, init, control)
  expect_is(x, "icm")
})

test_that("SIS, 1G, OP: 1 sim", {
  skip_on_cran()
  param <- param.icm(inf.prob = 0.2,
                     act.rate = 0.5, rec.rate = 1 / 50,
                     a.rate = 1 / 100, ds.rate = 1 / 100, di.rate = 1 / 90)
  init <- init.icm(s.num = 500, i.num = 1)
  control <- control.icm(type = "SIS", nsteps = 10, nsims = 1, verbose = FALSE)
  x <- icm(param, init, control)
  expect_is(x, "icm")
})



# Other -------------------------------------------------------------------

test_that("Act rate balance works when specified to g2", {
  skip_on_cran()
  param <- param.icm(inf.prob = 0.2,
                     inf.prob.g2 = 0.1,
                     act.rate.g2 = 0.5,
                     balance = "g2",
                     rec.rate = 1 / 50,
                     rec.rate.g2 = 1 / 50,
                     a.rate = 1 / 100,
                     a.rate.g2 = NA,
                     ds.rate = 1 / 100,
                     ds.rate.g2 = 1 / 100,
                     di.rate = 1 / 90,
                     di.rate.g2 = 1 / 90)
  init <- init.icm(s.num = 50,
                   i.num = 10,
                   s.num.g2 = 100,
                   i.num.g2 = 1)
  control <- control.icm(type = "SIS",
                         nsteps = 10,
                         nsims = 1,
                         verbose = FALSE)
  x <- icm(param, init, control)
  expect_is(x, "icm")
})

test_that("ICM starts with the initial numbers requested when one person is eligible", {
  start <- function(param, init, type) {
    x <- icm(param, init, control.icm(type = type, nsteps = 2, nsims = 10, verbose = FALSE))
    lapply(x$epi[names(init)], function(epi) unique(as.numeric(epi[1, ])))
  }
  set.seed(1)

  # One person left to be recovered
  param <- param.icm(inf.prob = 0.2, act.rate = 0.5, rec.rate = 1 / 20)
  init <- init.icm(s.num = 0, i.num = 10, r.num = 1)
  expect_equal(start(param, init, "SIR"), unclass(init))

  # One person in group 2
  param <- param.icm(inf.prob = 0.2, inf.prob.g2 = 0.1, act.rate = 0.5, balance = "g1",
                     rec.rate = 1 / 20, rec.rate.g2 = 1 / 20)
  init <- init.icm(s.num = 50, i.num = 0, s.num.g2 = 0, i.num.g2 = 1)
  expect_equal(start(param, init, "SI"), unclass(init))
  init <- init.icm(s.num = 50, i.num = 0, r.num = 0, s.num.g2 = 0, i.num.g2 = 5, r.num.g2 = 1)
  expect_equal(start(param, init, "SIR"), unclass(init))
})

test_that("Two-group ICM accepts a NULL initial number", {
  param <- param.icm(inf.prob = 0.2, inf.prob.g2 = 0.1, act.rate = 0.5, balance = "g1")
  init <- init.icm(s.num = 200, i.num = 5, r.num = NULL, s.num.g2 = 100, i.num.g2 = 3)
  x <- icm(param, init, control.icm(type = "SI", nsteps = 2, nsims = 1, verbose = FALSE))
  expect_equal(x$epi$num[1, 1], 205)
  expect_equal(x$epi$num.g2[1, 1], 103)
})

test_that("Two-group ICM balances acts using the controlling group size", {
  set.seed(123)
  init_i <- init.icm(s.num = 400, i.num = 100, s.num.g2 = 2000, i.num.g2 = 500)
  ctrl_i <- control.icm(type = "SI", nsteps = 2, nsims = 40, verbose = FALSE)

  # balance = "g1": acts = act.rate * N1 = 0.4 * 500 = 200
  # E[si.flow.g2] at step 2 = 200 * (100/500) * (2000/2500) * 0.5 = 16
  param_g1 <- param.icm(inf.prob = 0.5, inf.prob.g2 = 0.5,
                        act.rate = 0.4, balance = "g1")
  mod_g1 <- icm(param_g1, init_i, ctrl_i)
  mean_g1 <- mean(as.numeric(mod_g1$epi$si.flow.g2[2, ]))
  expect_equal(mean_g1, 16, tolerance = 0.15)

  # balance = "g2": acts = act.rate.g2 * N2 = 0.4 * 2500 = 1000
  # E[si.flow.g2] at step 2 = 1000 * (100/500) * (2000/2500) * 0.5 = 80
  param_g2 <- param.icm(inf.prob = 0.5, inf.prob.g2 = 0.5,
                        act.rate.g2 = 0.4, balance = "g2")
  mod_g2 <- icm(param_g2, init_i, ctrl_i)
  mean_g2 <- mean(as.numeric(mod_g2$epi$si.flow.g2[2, ]))
  expect_equal(mean_g2, 80, tolerance = 0.15)
})

context("ICM Extension Models Not Supported")

test_that("ICM initial numbers may be integers", {
  expect_same_epi <- function(param, init, type) {
    control <- control.icm(type = type, nsteps = 10, nsims = 1, verbose = FALSE)
    run <- function(init) {
      set.seed(1)
      icm(param, do.call(init.icm, init), control)$epi
    }
    ref <- run(init)
    for (state in names(init)) {
      expect_equal(ref[[state]][1, 1], init[[state]])
    }

    # Each number as an integer in turn, then all of them
    for (i in seq_along(init)) {
      expect_equal(run(replace(init, i, as.integer(init[[i]]))), ref)
    }
    expect_equal(run(lapply(init, as.integer)), ref)
  }

  param <- param.icm(inf.prob = 0.2, act.rate = 0.5, rec.rate = 1 / 20)
  expect_same_epi(param, list(s.num = 200, i.num = 50, r.num = 20), "SIR")

  param <- param.icm(inf.prob = 0.2, inf.prob.g2 = 0.1, act.rate = 0.5, balance = "g1",
                     rec.rate = 1 / 20, rec.rate.g2 = 1 / 20)
  expect_same_epi(param, list(s.num = 200, i.num = 50, r.num = 20,
                              s.num.g2 = 100, i.num.g2 = 25, r.num.g2 = 10), "SIR")
})

test_that("ICM starts with infection times of 1 or earlier (#1178)", {
  param <- param.icm(inf.prob = 0, act.rate = 1, a.rate = 0, ds.rate = 0, di.rate = 0.5)
  init <- init.icm(s.num = 0, i.num = 200)
  control <- control.icm(type = "SI", nsteps = 5, nsims = 1, verbose = FALSE)
  set.seed(1178)
  dat <- init_status.icm(list(param = param, init = init, control = control,
                              attr = list(active = rep(1, 200), group = rep(1, 200))))
  expect_equal(max(dat$attr$infTime), 1)
})

test_that("ICM runs for one time step (#1187)", {
  param <- param.icm(inf.prob = 0.2, act.rate = 0.25, rec.rate = 0.1)
  for (type in c("SI", "SIS", "SIR")) {
    init <- init.icm(s.num = 50, i.num = 10, r.num = if (type == "SIR") 5 else 0)
    df <- as.data.frame(icm(param, init, control.icm(type = type, nsteps = 1, nsims = 2)))
    expect_equal(df$time, c(1, 1))
    expect_equal(df$s.num, c(50, 50))
    expect_equal(df$i.num, c(10, 10))
    expect_equal(df$num, rep(if (type == "SIR") 65 else 60, 2))
  }
  expect_error(control.icm(type = "SI", nsteps = 0), "nsteps must be a positive integer")
})

test_that("two-group ICM runs without recovery in group 2 (#1187)", {
  init <- init.icm(s.num = 50, i.num = 10, r.num = 0, s.num.g2 = 50, i.num.g2 = 10, r.num.g2 = 0)
  param <- param.icm(inf.prob = 0.2, inf.prob.g2 = 0.1, act.rate = 0.25, balance = "g1",
                     rec.rate = 0.5, rec.rate.g2 = 0)
  for (type in c("SIS", "SIR")) {
    mod <- icm(param, init, control.icm(type = type, nsteps = 10, nsims = 1))
    flow <- if (type == "SIS") "is.flow" else "ir.flow"
    expect_gt(sum(mod$epi[[flow]]), 0)
    expect_equal(sum(mod$epi[[paste0(flow, ".g2")]]), 0)
    expect_true(all(diff(mod$epi$i.num.g2[, 1]) >= 0))
  }
})

test_that("ICM rejects custom module arguments", {
  expect_error(
    control.icm(type = "SI", nsteps = 10,
                aging.FUN = function(dat, at) dat),
    "unused argument"
  )
})
