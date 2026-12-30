context("DCM Standard Models")

# SI Models ---------------------------------------------------------------

test_that("SI, 1G, CL: 1 run", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = 1)
  control <- control.dcm(type = "SI", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
})

test_that("SI, 1G, CL: varying inf.prob", {
  param <- param.dcm(inf.prob = seq(0.1, 0.9, 0.1),
                     act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = 1)
  control <- control.dcm(type = "SI", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
})


test_that("SI, 1G, CL: varying inf.prob and act.rate", {
  param <- param.dcm(inf.prob = seq(0.1, 0.8, 0.1),
                     act.rate = seq(0.25, 2, 0.25))
  init <- init.dcm(s.num = 500, i.num = 1)
  control <- control.dcm(type = "SI", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
})


test_that("SI, 1G, OP: varying inf.prob", {
  param <- param.dcm(inf.prob = seq(0.1, 0.5, 0.05),
                     act.rate = 0.25, a.rate = 1 / 100,
                     ds.rate = 1 / 100, di.rate = 1 / 90)
  init <- init.dcm(s.num = 500, i.num = 1)
  control <- control.dcm(type = "SI", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
})


test_that("SI, 2G, OP: varying inf.prob", {
  param <- param.dcm(inf.prob = seq(0.1, 0.5, 0.05),
                     act.rate = 0.25, inf.prob.g2 = 0.1, balance = "g1",
                     a.rate = 1 / 100, a.rate.g2 = NA, ds.rate = 1 / 100,
                     ds.rate.g2 = 1 / 100, di.rate = 1 / 90,
                     di.rate.g2 = 1 / 90)
  init <- init.dcm(s.num = 500, i.num = 1, s.num.g2 = 500, i.num.g2 = 0)
  control <- control.dcm(type = "SI", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
})


# SIR Models --------------------------------------------------------------

test_that("SIR, 1G, CL: varying inf.prob", {
  param <- param.dcm(inf.prob = seq(0.1, 0.5, 0.05),
                     act.rate = 0.25, rec.rate = 1 / 50)
  init <- init.dcm(s.num = 500, i.num = 1, r.num = 0)
  control <- control.dcm(type = "SIR", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
})

test_that("SIR, 1G, OP: 1 run", {
  param <- param.dcm(inf.prob = 0.2,
                     act.rate = 2, rec.rate = 1 / 50, a.rate = 1 / 100,
                     ds.rate = 1 / 100, di.rate = 1 / 90, dr.rate = 1 / 100)
  init <- init.dcm(s.num = 500, i.num = 1, r.num = 0)
  control <- control.dcm(type = "SIR", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
})

test_that("SIR, 2G, OP: varying inf.prob", {
  param <- param.dcm(inf.prob = seq(0.1, 0.5, 0.05), inf.prob.g2 = 0.1,
                     act.rate = 1, balance = "g1",
                     rec.rate = 1 / 50, rec.rate.g2 = 1 / 50,
                     a.rate = 1 / 100, a.rate.g2 = NA,
                     ds.rate = 1 / 100, ds.rate.g2 = 1 / 100,
                     di.rate = 1 / 90, di.rate.g2 = 1 / 90,
                     dr.rate = 1 / 100, dr.rate.g2 = 1 / 100)
  init <- init.dcm(s.num = 500, i.num = 1, r.num = 0,
                   s.num.g2 = 500, i.num.g2 = 1, r.num.g2 = 0)
  control <- control.dcm(type = "SIR", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
})



# SIS Models --------------------------------------------------------------

test_that("SIS, 1G, CL: 1 run", {
  param <- param.dcm(inf.prob = 0.2,
                     act.rate = 0.25, rec.rate = 1 / 50)
  init <- init.dcm(s.num = 500, i.num = 1)
  control <- control.dcm(type = "SIS", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
})

test_that("SIS, 2G, CL: varying inf.prob", {
  param <- param.dcm(inf.prob = seq(0.1, 0.9, 0.1),
                     act.rate = 0.25, inf.prob.g2 = 0.1, balance = "g1",
                     rec.rate = 1 / 100, rec.rate.g2 = 1 / 100)
  init <- init.dcm(s.num = 500, i.num = 1,
                   s.num.g2 = 500, i.num.g2 = 0)
  control <- control.dcm(type = "SIS", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
})

test_that("SIS, 1G, OP: 1 run", {
  param <- param.dcm(inf.prob = 0.2,
                     act.rate = 0.5, rec.rate = 1 / 50,
                     a.rate = 1 / 100, ds.rate = 1 / 100, di.rate = 1 / 90)
  init <- init.dcm(s.num = 500, i.num = 1)
  control <- control.dcm(type = "SIS", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
})



# Check flows -------------------------------------------------------------

test_that("si.flow correct for closed SI model, lsoda method", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 3.4)
  init <- init.dcm(s.num = 28650, i.num = 100)
  control <- control.dcm(type = "SI", nsteps = 2)
  mod <- dcm(param, init, control)
  df <- as.data.frame(mod)
  expect_equal(df$i.num[2], df$i.num[1] + df$si.flow[1])
  expect_equal(df$s.num[2], df$s.num[1] - df$si.flow[1])
  expect_equal(df$si.flow[1], 96.72141, tol = 0.0001)
})


test_that("si.flow correct for open SI model, lsoda method", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 3.4,
                     a.rate = 0.02, ds.rate = 0.01, di.rate = 0.01)
  init <- init.dcm(s.num = 28650, i.num = 100)
  control <- control.dcm(type = "SI", nsteps = 2)
  mod <- dcm(param, init, control)
  df <- as.data.frame(mod)
  expect_equal(df$num[2],
               df$num[1] + df$a.flow[1] - df$ds.flow[1] - df$di.flow[1])
  expect_equal(df$i.num[2], df$i.num[1] + df$si.flow[1] - df$di.flow[1])
  expect_equal(df$si.flow[1], 96.19311, tol = 0.0001)
})

test_that("si.flow correct for closed SI model, Euler method", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 3.4)
  init <- init.dcm(s.num = 28650, i.num = 100)
  control <- control.dcm(type = "SI", nsteps = 2, odemethod = "euler")
  mod <- dcm(param, init, control)
  df <- as.data.frame(mod)
  expect_equal(df$i.num[2], df$i.num[1] + df$si.flow[1])
  expect_equal(df$s.num[2], df$s.num[1] - df$si.flow[1])
  expect_equal(df$si.flow[1], 67.76348, tol = 0.0001)
})


test_that("si.flow correct for closed SI model, Euler method", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 3.4,
                     a.rate = 0.02, ds.rate = 0.01, di.rate = 0.01)
  init <- init.dcm(s.num = 28650, i.num = 100)
  control <- control.dcm(type = "SI", nsteps = 2, odemethod = "euler")
  mod <- dcm(param, init, control)
  df <- as.data.frame(mod)
  expect_equal(df$num[2],
               df$num[1] + df$a.flow[1] - df$ds.flow[1] - df$di.flow[1])
  expect_equal(df$i.num[2], df$i.num[1] + df$si.flow[1] - df$di.flow[1])
  expect_equal(df$si.flow[1], 67.76348, tol = 0.0001)
})


# Check dt fractional -----------------------------------------------------

test_that("fractional dt returns, RK4 method", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 3.4)
  init <- init.dcm(s.num = 28650, i.num = 100)
  control <- control.dcm(type = "SI", nsteps = 10, dt = 0.5)
  mod <- dcm(param, init, control)
  df <- as.data.frame(mod)
  expect_equal(df$time, seq(1, 10, 0.5))
})

test_that("fractional dt returns, Euler method", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 3.4)
  init <- init.dcm(s.num = 28650, i.num = 100)
  control <- control.dcm(type = "SI", nsteps = 10, dt = 0.5,
                         odemethod = "euler")
  mod <- dcm(param, init, control)
  df <- as.data.frame(mod)
  expect_equal(df$time, seq(1, 10, 0.5))
})

test_that("test extension model, NA output", {
  eMod2 <- function(t, t0, parms) {
    with(as.list(c(t0, parms)), {

      # Total population size
      num <- s.num + i.num + r.num

      # Define lambdas
      lambda.direct <- beta.direct * i.num
      lambda.envirn <- beta.envirn * e.num

      # Differential equations
      dS <- -lambda.direct*s.num - lambda.envirn*s.num + mu*num - mu*s.num
      dI <- lambda.direct*s.num + lambda.envirn*s.num - mu*i.num - gamma*i.num
      dR <- gamma*i.num - mu*r.num
      dE <- xi*i.num - delta*e.num

      # Outputs
      list(c(dS, dI, dR, dE,
             si.direct.flow = lambda.direct*s.num,
             si.envirn.flow = lambda.envirn*s.num))
    })
  }

  # Parameterize the model with the following parameters this time
  param <- param.dcm(beta.direct = 0.0001,
                     beta.envirn = 0.00001,
                     mu = 0.01,
                     gamma = 0.2,
                     xi = 2,
                     delta = 0.5)

  # Use similar initial conditions and control settings as the first model, but
  # make sure to update the new.mod function name!
  init <- init.dcm(s.num = 10000, i.num = 1, r.num = 0, e.num = 0,
                   si.direct.flow = 0, si.envirn.flow = 0)
  control <- control.dcm(nsteps = 10, dt = 0.1, new.mod = eMod2)

  # Run the simulation and examine the output as a data frame
  sim <- dcm(param, init, control)
  expect_s3_class(sim, "dcm")

  df <- as.data.frame(sim)
  expect_true(all(!is.na(df)))
})


# DCM interventions -------------------------------------------------------

test_that("DCM interventions, SI model", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 3.4,
                     inter.eff = 1)
  expect_equal(param$inter.start, 1)

  param <- param.dcm(inf.prob = 0.2, act.rate = 3.4,
                     inter.eff = 1, inter.start = 5)
  expect_equal(param$inter.start, 5)

  init <- init.dcm(s.num = 28650, i.num = 100)
  control <- control.dcm(type = "SI", nsteps = 10)
  mod <- dcm(param, init, control)

  df <- as.data.frame(mod)
  expect_equal(sum(df$si.flow[5:10], na.rm = TRUE), 0, tol = 0.01)
  expect_equal(max(df$i.num[5:10]) - min(df$i.num[5:10]), 0, tol = 0.01)
  expect_equal(max(df$s.num[5:10]) - min(df$s.num[5:10]), 0, tol = 0.01)
})

test_that("DCM interventions, SIS model", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 3.4, rec.rate = 0.1,
                     inter.eff = 1, inter.start = 5)
  expect_equal(param$inter.start, 5)
  init <- init.dcm(s.num = 28650, i.num = 100)
  control <- control.dcm(type = "SIS", nsteps = 10)
  mod <- dcm(param, init, control)
  df <- as.data.frame(mod)
  expect_equal(sum(df$si.flow[5:10], na.rm = TRUE), 0, tol = 0.01)
  expect_equal(df$s.num[10], 28155.07472, tol = 0.0001)
  expect_equal(df$i.num[10], 594.92528, tol = 0.0001)
})

test_that("DCM interventions, SIR model", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 3.4, rec.rate = 0.1,
                     inter.eff = 1, inter.start = 5)
  expect_equal(param$inter.start, 5)
  init <- init.dcm(s.num = 28650, i.num = 100, r.num = 0)
  control <- control.dcm(type = "SIR", nsteps = 10)
  mod <- dcm(param, init, control)
  df <- as.data.frame(mod)
  expect_equal(sum(df$si.flow[5:10], na.rm = TRUE), 0, tol = 0.01)
  expect_equal(max(df$s.num[5:10]) - min(df$s.num[5:10]), 0, tol = 0.01)
  expect_equal(df$i.num[10], 592.14131, tol = 0.5)
})



# param, init, control ------------------------------------------------------

test_that("control checks", {
  control <- control.dcm(type = "SI", nsteps = 10, foo = "boo")
  expect_true(control$foo == "boo")
  expect_error(control.dcm(type = "SI"), "Specify nsteps")
  expect_error(control.dcm(type = "SEIR", nsteps = 10), "Specify type as")
})



# dcm extension check -----------------------------------------------------


context("DCM Delayed Differential Equation Models")

test_that("Delayed differntial equation models function", {

  lagsi <- function(t, t0, parms) {
    with(as.list(c(t0, parms)), {

      num <- s.num + i.num

      if (t < 2) {
        i.num.foi <- 0
      } else {
        i.num.foi <- lagvalue(t - 1, 2)
      }

      lambda <- inf.prob * act.rate * i.num.foi / num

      dS <- -lambda * s.num
      dI <- lambda * s.num

      list(c(dS, dI),
           num = num,
           si.flow = lambda * s.num,
           i.num.foi = i.num.foi)
    })
  }

  param <- param.dcm(inf.prob = 0.5, act.rate = 0.25)
  init <- init.dcm(s.num = 100, i.num = 10)
  control <- control.dcm(nsteps = 25, new.mod = lagsi, dede = TRUE)
  mod <- dcm(param, init, control)

  expect_is(mod, "dcm")
  expect_true(mod$control$dede)

})


context("New DCM Models")


test_that("New DCMs Example 1", {

  ## SI function
  intSI <- function(t, t0, parms) {
    with(as.list(c(t0, parms)), {

      ## Dynamic Calculations
      # Population size
      num <- s.num + i.num

      # Intervention start time: if time > start,
      #   then multiply lambda by relative hazard
      if (t < start.time) {
        lambda <- inf.prob * act.rate * i.num / num
      } else {
        lambda <- (inf.prob * act.rate * i.num / num) * rel.haz
      }

      ## Flows
      si.flow <- lambda * s.num

      ## Differential Equations
      dS <- -lambda * s.num
      dI <- lambda * s.num

      ## Output
      list(c(dS, dI, si.flow),
           num = num)
    })
  }


  init <- init.dcm(s.num = 999, i.num = 1, si.flow = 0)
  control <- control.dcm(nsteps = 250, dt = 1, new.mod = intSI, verbose = FALSE)
  param1 <- param.dcm(inf.prob = 0.5, act.rate = 0.1,
                      start.time = seq(100, 200, 100), rel.haz = 1)
  param05 <- param.dcm(inf.prob = 0.5, act.rate = 0.1,
                       start.time = seq(100, 200, 100), rel.haz = 0.5)
  mod1 <- dcm(param1, init, control)
  mod2 <- dcm(param05, init, control)

  expect_is(mod1, "dcm")
  expect_is(mod2, "dcm")
})


test_that("New DCMs Example 2", {

  ## Q Mod Function
  Qmod <- function(t, t0, parms) {
    with(as.list(c(t0, parms)), {

      ## Dynamic Calculations ##

      # Popsize and prevalence
      h.num <- sh.num + ih.num
      l.num <- sl.num + il.num
      num <- h.num + l.num
      prev <- (ih.num + il.num) / num

      # Contact rates for high specified as a function of
      #   mean and low rates
      c.high <- (c.mean * num - c.low * l.num) / h.num

      # Mixing matrix calculations based on variable Q statistic
      g.hh <- ((c.high * h.num) + (Q * c.low * l.num)) /
        ((c.high * h.num) + (c.low * l.num))
      g.lh <- 1 - g.hh
      g.hl <- (1 - g.hh) * ((c.high * h.num) / (c.low * l.num))
      g.ll <- 1 - g.hl

      # Probability that contact is infected based on mixing probabilities
      p.high <- (g.hh * ih.num / h.num) + (g.lh * il.num / l.num)
      p.low <- (g.ll * il.num / l.num) + (g.hl * ih.num / h.num)

      # Force of infection for high and low groups
      lambda.high <- rho * c.high * p.high
      lambda.low <- rho * c.low * p.low


      ## Differential Equations ##
      dS.high <- -lambda.high * sh.num + nu * ih.num
      dI.high <- lambda.high * sh.num - nu * ih.num

      dS.low <- -lambda.low * sl.num + nu * il.num
      dI.low <- lambda.low * sl.num - nu * il.num


      ## Output ##
      list(c(dS.high, dI.high,
             dS.low, dI.low),
           num = num,
           prev = prev)
    })
  }


  param <- param.dcm(c.mean = 2,
                     c.low = 1.4,
                     rho = 0.75,
                     nu = 6,
                     Q = c(-0.45, 0.5, 1))
  init <- init.dcm(sh.num = 2e7 * 0.02,
                   ih.num = 1,
                   sl.num = 2e7 * 0.98,
                   il.num = 1)
  control <- control.dcm(nsteps = 6, dt = 0.02, new.mod = Qmod, verbose = FALSE)

  mod <- dcm(param, init, control)
  expect_is(mod, "dcm")

})


test_that("DCM inital conditions ordering correct", {

  SEIR <- function(t, t0, parms) {
    with(as.list(c(t0, parms)), {
      num <- s.num + e.num + i.num + r.num
      lambda <- inf.prob * act.rate * i.num / num
      se.flow <-  lambda * s.num
      ei.flow <-  sx.rate * e.num
      ir.flow <-  rec.rate * i.num
      dS <- -lambda * s.num
      dE <- lambda * s.num - sx.rate * e.num
      dI <- sx.rate * e.num - rec.rate * i.num
      dR <- rec.rate * i.num
      list(c(dS, dE, dI, dR, se.flow, ei.flow, ir.flow),
           num = num)
    })
  }

  init <- init.dcm(s.num = 980, e.num = 10, i.num = 10, r.num = 0,
                   se.flow = 0, ei.flow = 0, ir.flow = 0)
  expect_identical(names(init), c("s.num", "e.num", "i.num", "r.num",
                                  "se.flow", "ei.flow", "ir.flow"))

  param <- param.dcm(inf.prob = 0.2, act.rate = 0.5, sx.rate = 0.1,
                     rec.rate = 0.05)
  control <- control.dcm(nsteps = 10, dt = 1, new.mod = SEIR)

  mod <- dcm(param, init, control)
  expect_is(mod, "dcm")
  expect_identical(names(as.data.frame(mod))[3], "e.num")
})


test_that("Non-sensitivity parameter vector", {

  ## SI function
  intSI <- function(t, t0, parms) {
    with(as.list(c(t0, parms)), {

      ## Dynamic Calculations
      # Population size
      num <- s.num + i.num

      if (t < start.time) {
        lambda <- inf.prob[1] * act.rate * i.num / num
      } else {
        lambda <- inf.prob[2] * act.rate * i.num / num
      }

      ## Flows
      si.flow <- lambda * s.num

      ## Differential Equations
      dS <- -si.flow
      dI <- si.flow

      ## Output
      list(c(dS, dI, si.flow),
           num = num)
    })
  }

  param <- param.dcm(inf.prob = c(0.5, 0.05), act.rate = 0.1, start.time = 100)
  init <- init.dcm(s.num = 999, i.num = 1, si.flow = 0)
  control <- control.dcm(nsteps = 250, new.mod = intSI, sens.param = FALSE)
  mod <- dcm(param, init, control)
  expect_is(mod, "dcm")
  expect_true(any(!is.na(as.data.frame(mod))))
})


# Init sensitivity analysis ------------------------------------------------

test_that("SI, 1G, CL: varying i.num in init", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = c(1, 5, 10))
  control <- control.dcm(type = "SI", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
  expect_equal(x$control$nruns, 3)
  expect_equal(x$epi$i.num[1, 1], 1)
  expect_equal(x$epi$i.num[1, 2], 5)
  expect_equal(x$epi$i.num[1, 3], 10)
})

test_that("SIR, 1G, CL: varying init and param together", {
  param <- param.dcm(inf.prob = c(0.1, 0.2, 0.3),
                     act.rate = 0.25, rec.rate = 1 / 50)
  init <- init.dcm(s.num = c(500, 400, 300), i.num = c(1, 5, 10), r.num = 0)
  control <- control.dcm(type = "SIR", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
  expect_equal(x$control$nruns, 3)
  expect_equal(x$epi$s.num[1, 1], 500)
  expect_equal(x$epi$s.num[1, 3], 300)
})

test_that("DCM init sensitivity: vector runs match single runs", {
  expect_match_single_runs <- function(param, init, control) {
    x <- dcm(param, do.call(init.dcm, init), control)
    for (s in seq_len(max(lengths(init)))) {
      init_s <- lapply(init, function(v) if (length(v) > 1) v[s] else v)
      y <- dcm(param, do.call(init.dcm, init_s), control)
      expect_equal(names(x$epi), names(y$epi))
      for (out in names(y$epi)) {
        expect_equal(x$epi[[out]][[s]], y$epi[[out]][[1]])
      }
    }
  }

  # SIR, 1G, CL: each compartment in turn, then two together
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.5, rec.rate = 1 / 20)
  control <- control.dcm(type = "SIR", nsteps = 100, verbose = FALSE)
  expect_match_single_runs(param, list(s.num = c(400, 500), i.num = 1, r.num = 0), control)
  expect_match_single_runs(param, list(s.num = 500, i.num = c(1, 5, 25), r.num = 0), control)
  expect_match_single_runs(param, list(s.num = 500, i.num = 1, r.num = c(0, 50)), control)
  expect_match_single_runs(param, list(s.num = c(400, 500), i.num = 1, r.num = c(0, 50)), control)

  # SIS, 2G, OP
  param <- param.dcm(inf.prob = 0.2, inf.prob.g2 = 0.1, act.rate = 0.5, balance = "g1",
                     rec.rate = 1 / 20, rec.rate.g2 = 1 / 20, a.rate = 1 / 100, a.rate.g2 = NA,
                     ds.rate = 1 / 100, ds.rate.g2 = 1 / 100, di.rate = 1 / 50, di.rate.g2 = 1 / 50)
  control <- control.dcm(type = "SIS", nsteps = 100, verbose = FALSE)
  expect_match_single_runs(param, list(s.num = 500, i.num = c(1, 5), s.num.g2 = 500, i.num.g2 = 0), control)

  # Custom model
  sir_mod <- function(t, t0, parms) {
    with(as.list(c(t0, parms)), {
      si <- inf.prob * act.rate * i.num / (s.num + i.num + r.num) * s.num
      ir <- rec.rate * i.num
      list(c(-si, si - ir, ir))
    })
  }
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.5, rec.rate = 1 / 20)
  control <- control.dcm(nsteps = 100, new.mod = sir_mod, verbose = FALSE)
  expect_match_single_runs(param, list(s.num = 500, i.num = c(1, 5, 25), r.num = 0), control)
})

test_that("Base DCMs do not depend on the order of init.dcm() arguments", {
  par_1g <- list(inf.prob = 0.2, act.rate = 0.5, rec.rate = 1 / 20)
  par_2g <- c(par_1g, list(inf.prob.g2 = 0.1, rec.rate.g2 = 1 / 30, balance = "g1"))
  vital_1g <- list(a.rate = 1 / 100, ds.rate = 1 / 100, di.rate = 1 / 50, dr.rate = 1 / 100)
  vital_2g <- c(vital_1g, list(a.rate.g2 = NA, ds.rate.g2 = 1 / 100, di.rate.g2 = 1 / 60, dr.rate.g2 = 1 / 90))
  pars <- list(par_1g, c(par_1g, vital_1g), par_2g, c(par_2g, vital_2g))

  for (type in c("SI", "SIR", "SIS")) {
    control <- control.dcm(type = type, nsteps = 50, verbose = FALSE)
    for (par in pars) {
      init <- list(s.num = 500, i.num = 5, r.num = 20)
      if ("inf.prob.g2" %in% names(par)) {
        init <- c(init, list(s.num.g2 = 400, i.num.g2 = 1, r.num.g2 = 10))
      }
      if (type != "SIR") {
        init <- init[!grepl("r.num", names(init), fixed = TRUE)]
      }
      param <- do.call(param.dcm, par)
      x <- dcm(param, do.call(init.dcm, init), control)
      y <- dcm(param, do.call(init.dcm, rev(init)), control)
      expect_equal(x$epi, y$epi)
    }
  }

  # With a vector
  param <- do.call(param.dcm, par_1g)
  control <- control.dcm(type = "SIR", nsteps = 50, verbose = FALSE)
  x <- dcm(param, init.dcm(s.num = 500, i.num = c(1, 5, 25), r.num = 0), control)
  y <- dcm(param, init.dcm(r.num = 0, i.num = c(1, 5, 25), s.num = 500), control)
  expect_equal(x$epi, y$epi)
})

test_that("init.dcm() keeps the order of the call and matches unnamed arguments", {
  named <- init.dcm(s.num = 500, i.num = 1, r.num = 0)
  expect_identical(init.dcm(500, 1, 0), named)
  expect_identical(init.dcm(500, i.num = 1, 0), named)
  expect_identical(unlist(init.dcm(i.num = 1, 500, e.num = 3, r.num = 0)),
                   c(i.num = 1, s.num = 500, e.num = 3, r.num = 0))

  # Through a function that passes `...`
  wrapper <- function(...) init.dcm(...)
  expect_identical(unlist(wrapper(s.num = 500, e.num = 3, i.num = 1)),
                   c(s.num = 500, e.num = 3, i.num = 1))

  # New models get the states in the order of the call
  mod <- function(t, t0, parms) {
    with(as.list(c(t0, parms)), {
      si <- inf.prob * act.rate * i.num * s.num / (s.num + i.num)
      list(c(si, -si))
    })
  }
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.5)
  x <- dcm(param, init.dcm(i.num = 1, s.num = 500), control.dcm(nsteps = 50, new.mod = mod))
  y <- dcm(param, init.dcm(s.num = 500, i.num = 1), control.dcm(type = "SI", nsteps = 50))
  expect_equal(names(x$epi), c("i.num", "s.num"))
  expect_equal(x$epi$i.num, y$epi$i.num, tolerance = 1e-5)
})

test_that("DCM init sensitivity: mismatched init vector lengths error", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.dcm(s.num = c(500, 400), i.num = c(1, 5, 10))
  control <- control.dcm(type = "SI", nsteps = 10, verbose = FALSE)
  expect_error(dcm(param, init, control), "same length")
})

test_that("DCM init sensitivity: mismatched param and init vector lengths error", {
  param <- param.dcm(inf.prob = c(0.1, 0.2), act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = c(1, 5, 10))
  control <- control.dcm(type = "SI", nsteps = 10, verbose = FALSE)
  expect_error(dcm(param, init, control), "same length")
})

test_that("DCM init sensitivity: as.data.frame works", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = c(1, 5, 10))
  control <- control.dcm(type = "SI", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  df <- as.data.frame(x)
  expect_true("run" %in% names(df))
  expect_equal(length(unique(df$run)), 3)
})

test_that("DCM init sensitivity: custom model with varying init", {
  my_mod <- function(t, t0, parms) {
    with(as.list(c(t0, parms)), {
      num <- s.num + i.num
      lambda <- inf.prob * act.rate * i.num / num
      dS <- -lambda * s.num
      dI <- lambda * s.num
      list(c(dS, dI))
    })
  }
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = c(1, 5, 10))
  control <- control.dcm(nsteps = 10, new.mod = my_mod, verbose = FALSE)
  x <- dcm(param, init, control)
  expect_is(x, "dcm")
  expect_equal(x$control$nruns, 3)
})

test_that("New DCMs run with an empty param.dcm()", {
  decay <- function(t, t0, parms) list(-0.1 * t0)
  control <- control.dcm(nsteps = 5, new.mod = decay)

  x <- dcm(param.dcm(), init.dcm(x = 1), control)
  expect_equal(x$control$nruns, 1)
  expect_equal(x$epi$x[5, 1], exp(-0.4), tolerance = 1e-5)
  expect_output(print(x), "No. runs: 1")

  x <- dcm(param.dcm(), init.dcm(x = c(1, 2)), control)
  expect_equal(x$control$nruns, 2)
  expect_equal(as.numeric(x$epi$x[5, ]), c(1, 2) * exp(-0.4), tolerance = 1e-5)
})

test_that("DCM init sensitivity: print method shows init", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = c(1, 5, 10))
  control <- control.dcm(type = "SI", nsteps = 10, verbose = FALSE)
  x <- dcm(param, init, control)
  out <- capture.output(print(x))
  expect_true(any(grepl("Initial Conditions", out)))
  expect_true(any(grepl("i.num", out)))
})

test_that("DCM methods work with a nonuniform time vector", {
  param <- param.dcm(inf.prob = c(0.2, 0.4), act.rate = 1)
  init <- init.dcm(s.num = 500, i.num = 1)
  control <- control.dcm(type = "SI", nsteps = c(0, 0.25, 1, 3),
                         verbose = FALSE)
  mod <- dcm(param, init, control)
  expect_equal(mod$control$timesteps, c(0, 0.25, 1, 3))

  ## the time column follows the solved times, for every run
  df <- as.data.frame(mod)
  expect_equal(nrow(df), 8)
  expect_equal(df$time, rep(c(0, 0.25, 1, 3), 2))
  expect_equal(as.data.frame(mod, run = 2)$time, c(0, 0.25, 1, 3))

  ## plots take their x limits from the solved times
  expect_silent(plot(mod))
  expect_silent(comp_plot(mod, at = 0.25))

  ## summaries are keyed on the solved times, not on a step count
  expect_output(summary(mod, at = 3), "EpiModel Summary")
  expect_error(summary(mod, at = 2), "Specify at as one of the time steps")
  expect_error(comp_plot(mod, at = 2), "Specify at as one of the time steps")
  expect_error(summary(mod, at = c(1, 3)), "single numeric time step")

  ## the number of time steps is reported with its range
  expect_output(print(mod), "No. time steps: 4 \\(0 to 3\\)")
  expect_output(summary(mod, at = 1), "No. time steps: 4 \\(0 to 3\\)")
})

test_that("DCM methods work with a non-integer dt", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 1)
  init <- init.dcm(s.num = 500, i.num = 1)
  control <- control.dcm(type = "SI", nsteps = 3, dt = 0.1, verbose = FALSE)
  mod <- dcm(param, init, control)

  ## a requested time is matched despite the floating point error of the
  ## sequence, and a time between two solved times is rejected
  expect_output(summary(mod, at = 1.3), "EpiModel Summary")
  expect_silent(comp_plot(mod, at = 1.3))
  expect_error(summary(mod, at = 1.35), "Specify at as one of the time steps")
  expect_error(summary(mod, at = 99), "Specify at as one of the time steps")

  expect_equal(as.data.frame(mod)$time, mod$control$timesteps)
  expect_output(print(mod), "No. time steps: 21 \\(1 to 3\\)")
})

test_that("as.data.frame.dcm returns runs in the order requested", {
  param <- param.dcm(inf.prob = c(0.2, 0.4, 0.6), act.rate = 1)
  init <- init.dcm(s.num = 500, i.num = 1)
  control <- control.dcm(type = "SI", nsteps = 4, verbose = FALSE)
  mod <- dcm(param, init, control)

  expect_equal(unique(as.data.frame(mod, run = c(1, 3))$run), c(1, 3))
  expect_equal(unique(as.data.frame(mod, run = c(3, 1))$run), c(3, 1))
  expect_equal(nrow(as.data.frame(mod, run = c(3, 1))), 8)
  ## a repeated run is returned once per request rather than collapsed
  expect_equal(nrow(as.data.frame(mod, run = c(2, 2))), 8)
  expect_error(as.data.frame(mod, run = 9), "Maximum run is 3")

  ## the same values come back whichever order they are asked for
  d13 <- as.data.frame(mod, run = c(1, 3))
  d31 <- as.data.frame(mod, run = c(3, 1))
  expect_equal(d13[d13$run == 3, "i.num"], d31[d31$run == 3, "i.num"])
})

test_that("control.dcm passes ode.args to the ODE solver", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = 1)

  ## closed one-group SI model: logistic growth at rate 0.05 from time 1
  exact <- 501 / (1 + 500 * exp(-0.05 * (0:199)))
  err <- function(mod) max(abs(mod$epi$i.num$run1 - exact))

  mod.default <- dcm(param, init, control.dcm(type = "SI", nsteps = 200))
  mod.tight <- dcm(param, init,
                   control.dcm(type = "SI", nsteps = 200,
                               ode.args = list(rtol = 1e-10, atol = 1e-10)))
  expect_lt(err(mod.tight), 1e-6)
  expect_lt(err(mod.tight), err(mod.default))

  expect_error(control.dcm(type = "SI", nsteps = 10, ode.args = list(1e-8)),
               "ode.args must be a named list")
  expect_error(control.dcm(type = "SI", nsteps = 10,
                           ode.args = list(method = "rk4")),
               "ode.args may not include method")
})

test_that("dcm names nsteps when it gives a single time point (#1187)", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = 1)
  expect_error(dcm(param, init, control.dcm(type = "SI", nsteps = 1)),
               "`nsteps` must give at least two time points")
  expect_equal(nrow(dcm(param, init, control.dcm(type = "SI", nsteps = 2))$epi$i.num), 2)
})

test_that("control.dcm accepts a custom solver", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = 1)

  ## restart the solver halfway, returning a derived output as well
  piecewise <- function(y, times, func, parms, control) {
    mid <- which(times == 100)
    a <- deSolve::ode(y, times[1:mid], func, parms, method = control$odemethod)
    b <- deSolve::ode(a[mid, names(y)], times[mid:length(times)], func, parms,
                      method = control$odemethod)
    out <- rbind(a, b[-1, ])
    cbind(out, prev = out[, "i.num"] / (out[, "s.num"] + out[, "i.num"]))
  }

  mod <- dcm(param, init, control.dcm(type = "SI", nsteps = 200))
  mod.pw <- dcm(param, init,
                control.dcm(type = "SI", nsteps = 200, solver = piecewise))
  expect_equal(mod.pw$epi$i.num$run1, mod$epi$i.num$run1, tolerance = 1e-5)
  expect_equal(mod.pw$epi$si.flow$run1, mod$epi$si.flow$run1,
               tolerance = 1e-4)
  expect_equal(mod.pw$epi$prev$run1,
               mod.pw$epi$i.num$run1 / (mod.pw$epi$s.num$run1 +
                                          mod.pw$epi$i.num$run1))

  expect_error(control.dcm(type = "SI", nsteps = 10, solver = "ode"),
               "solver must be a function")
})

test_that("print.dcm handles list parameters and many compartments", {
  ## new model whose parameters include a list, with 30 compartments
  chain <- function(t, t0, parms) {
    rates <- parms$rates
    list(c(-rates$k * t0[1], rates$k * (t0[-length(t0)] - t0[-1])))
  }
  init <- do.call(init.dcm, as.list(setNames(c(100, rep(0, 29)),
                                             paste0("x", 1:30))))
  param <- param.dcm(rates = list(k = 0.5, unused = 1))
  control <- control.dcm(nsteps = 10, new.mod = chain, sens.param = FALSE)
  mod <- dcm(param, init, control)

  out <- capture.output(print(mod))
  expect_true(any(grepl("rates = <list>", out)))
  expect_true(any(grepl("and 10 more", out)))
  expect_equal(sum(sapply(mod$epi, function(d) d[10, 1])), 100,
               tolerance = 1e-4)
})

test_that("plot.dcm sets the x-axis from the solved times", {
  expect_equal(default_dcm_xlim(1:100), c(0, 100))
  expect_equal(default_dcm_xlim(0:3), c(0, 3))
  expect_equal(default_dcm_xlim(seq(1, 3, 0.1)), c(0, 3))
  expect_equal(default_dcm_xlim(seq(2010, 2037, 1 / 12)), c(2010, 2037))

  param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
  init <- init.dcm(s.num = 500, i.num = 1)
  control <- control.dcm(type = "SI", nsteps = seq(2010, 2030, 0.5))
  mod <- dcm(param, init, control)
  expect_silent(plot(mod))
})
