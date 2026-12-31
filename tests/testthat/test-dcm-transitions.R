context("DCM transitions")

seir_model <- function() {
  dcm_transitions(
    se.flow = transition("s.num", "e.num", rate = ~ inf.prob * act.rate * i.num / num),
    ei.flow = transition("e.num", "i.num", rate = ~ ei.rate),
    ir.flow = transition("i.num", "r.num", rate = ~ ir.rate),
    a.flow = transition(NULL, "s.num", rate = ~ a.rate * num),
    ds.flow = transition("s.num", NULL, rate = ~ mu),
    de.flow = transition("e.num", NULL, rate = ~ mu),
    di.flow = transition("i.num", NULL, rate = ~ mu),
    dr.flow = transition("r.num", NULL, rate = ~ mu)
  )
}
sir_model <- function() {
  dcm_transitions(
    si.flow = transition("s.num", "i.num", rate = ~ inf.prob * act.rate * i.num / num),
    ir.flow = transition("i.num", "r.num", rate = ~ rec.rate)
  )
}

# Built-in models ---------------------------------------------------------

test_that("declared models reproduce the built-in models", {
  # One group with vital dynamics
  param <- param.dcm(inf.prob = 0.2, act.rate = 5, rec.rate = 1 / 3, a.rate = 1 / 90,
                     ds.rate = 1 / 100, di.rate = 1 / 35, dr.rate = 1 / 100)
  init <- init.dcm(s.num = 500, i.num = 1, r.num = 0)
  sir <- dcm_transitions(
    si.flow = transition("s.num", "i.num", rate = ~ inf.prob * act.rate * i.num / num),
    ir.flow = transition("i.num", "r.num", rate = ~ rec.rate),
    a.flow = transition(NULL, "s.num", rate = ~ a.rate * num),
    ds.flow = transition("s.num", NULL, rate = ~ ds.rate),
    di.flow = transition("i.num", NULL, rate = ~ di.rate),
    dr.flow = transition("r.num", NULL, rate = ~ dr.rate)
  )
  x <- as.data.frame(dcm(param, init, control.dcm(nsteps = 50, dt = 0.5, new.mod = sir)))
  y <- as.data.frame(dcm(param, init, control.dcm(type = "SIR", nsteps = 50, dt = 0.5)))
  expect_equal(x, y[names(x)], tolerance = 1e-6)

  # Two groups, where num is the size of group 1
  param <- param.dcm(inf.prob = 0.1, inf.prob.g2 = 0.2, act.rate = 2, balance = "g1",
                     rec.rate = 0.3, rec.rate.g2 = 0.1)
  init <- init.dcm(s.num = 90, i.num = 10, s.num.g2 = 160, i.num.g2 = 40)
  sis <- dcm_transitions(
    si.flow = transition("s.num", "i.num", rate = ~ inf.prob * act.rate * i.num.g2 / num.g2),
    is.flow = transition("i.num", "s.num", rate = ~ rec.rate),
    si.flow.g2 = transition("s.num.g2", "i.num.g2", rate = ~ inf.prob.g2 * act.g2 * i.num / num),
    is.flow.g2 = transition("i.num.g2", "s.num.g2", rate = ~ rec.rate.g2),
    derived = list(act.g2 = ~ act.rate * num / num.g2)
  )
  x <- as.data.frame(dcm(param, init, control.dcm(nsteps = 40, new.mod = sis)))
  y <- as.data.frame(dcm(param, init, control.dcm(type = "SIS", nsteps = 40)))
  shared <- setdiff(names(x), "act.g2")
  expect_equal(x[shared], y[shared], tolerance = 1e-6)
  expect_equal(x$num, rep(100, 40))
  expect_equal(x$num.g2, rep(200, 40))
})

# Known answers -----------------------------------------------------------

test_that("one Euler step of an SEIR model gives the flows worked out by hand", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 2, ei.rate = 0.4, ir.rate = 0.25,
                     a.rate = 0.02, mu = 0.01)
  # Out of order on purpose
  init <- init.dcm(r.num = 5, i.num = 10, e.num = 5, s.num = 80)
  control <- control.dcm(nsteps = 2, odemethod = "euler", new.mod = seir_model())
  x <- as.data.frame(dcm(param, init, control))

  flows <- c("se.flow", "ei.flow", "ir.flow", "a.flow", "ds.flow", "de.flow", "di.flow", "dr.flow")
  expect_equal(unlist(x[1, flows], use.names = FALSE), c(3.2, 2, 2.5, 2, 0.8, 0.05, 0.1, 0.05))
  expect_equal(unlist(x[2, c("s.num", "e.num", "i.num", "r.num")], use.names = FALSE),
               c(78, 6.15, 9.4, 7.45))
})

test_that("the population size follows its analytic solution", {
  param <- param.dcm(inf.prob = 0.2, act.rate = 2, ei.rate = 0.4, ir.rate = 0.25,
                     a.rate = 0.02, mu = 0.01)
  init <- init.dcm(s.num = 80, e.num = 5, i.num = 10, r.num = 5)
  x <- as.data.frame(dcm(param, init, control.dcm(nsteps = c(0, 0.5, 3, 40), new.mod = seir_model())))
  expect_equal(x$num, 100 * exp(0.01 * x$time), tolerance = 1e-6)
  expect_equal(x$s.num + x$e.num + x$i.num + x$r.num, x$num)
  # Counts over each interval of an irregular time grid
  change <- x$se.flow - x$ei.flow - x$de.flow
  expect_equal(change[-4], diff(x$e.num), tolerance = 1e-6)
})

test_that("a total inflow and the time can be used in formulas", {
  inflow <- dcm_transitions(a.flow = transition(NULL, "x.num", rate = ~ 2 * t))
  x <- as.data.frame(dcm(param.dcm(), init.dcm(x.num = 10), control.dcm(nsteps = 5, new.mod = inflow)))
  expect_equal(x$x.num, 9 + (1:5)^2, tolerance = 1e-6)
})

test_that("sensitivity runs match one run per value", {
  param <- param.dcm(inf.prob = 0.1, act.rate = c(2, 4, 6), rec.rate = 0.2)
  init <- init.dcm(r.num = 0, i.num = c(1, 5, 10), s.num = 990)
  control <- control.dcm(nsteps = 30, new.mod = sir_model())
  x <- dcm(param, init, control)
  expect_equal(x$control$nruns, 3)
  for (i in 1:3) {
    param.i <- param.dcm(inf.prob = 0.1, act.rate = c(2, 4, 6)[i], rec.rate = 0.2)
    init.i <- init.dcm(s.num = 990, i.num = c(1, 5, 10)[i], r.num = 0)
    y <- as.data.frame(dcm(param.i, init.i, control))
    expect_equal(as.data.frame(x, run = i)[names(y)[-1]], y[names(y)[-1]])
  }
})

test_that("a custom solver and dede solve a declared model", {
  param <- param.dcm(inf.prob = 0.1, act.rate = 4, rec.rate = 0.2)
  init <- init.dcm(s.num = 990, i.num = 10, r.num = 0)
  model <- sir_model()
  x <- as.data.frame(dcm(param, init, control.dcm(nsteps = 20, new.mod = model)))
  solver <- function(y, times, func, parms, control) deSolve::ode(y, times, func, parms)
  y <- as.data.frame(dcm(param, init, control.dcm(nsteps = 20, new.mod = model, solver = solver)))
  expect_equal(x, y, tolerance = 1e-5)
  z <- as.data.frame(dcm(param, init, control.dcm(nsteps = 20, new.mod = model, dede = TRUE)))
  expect_equal(x, z, tolerance = 1e-5)
})

# Names in formulas -------------------------------------------------------

test_that("functions are kept with the model and variables are not", {
  model <- local({
    season <- function(t) 1 + 0.5 * cos(t)
    rec.rate <- 0.2
    dcm_transitions(
      si.flow = transition("s.num", "i.num", rate = ~ beta * season(t) * i.num / num),
      ir.flow = transition("i.num", "r.num", rate = ~ stats::plogis(rec.rate))
    )
  })
  init <- init.dcm(s.num = 99, i.num = 1, r.num = 0)
  control <- control.dcm(nsteps = 5, new.mod = model)
  expect_error(dcm(param.dcm(beta = 1), init, control), "ir.flow uses rec.rate, which is not")
  x <- dcm(param.dcm(beta = 1, rec.rate = 0), init, control)
  y <- as.data.frame(x)
  expect_equal(y$i.num[5], 100 - y$s.num[5] - y$r.num[5])

  expect_error(
    dcm_transitions(si.flow = transition("s.num", "i.num", rate = ~ no_such_function(beta))),
    "si.flow calls no_such_function\\(\\), which does not exist"
  )
})

test_that("a rate that needs parentheses is multiplied as a whole", {
  model <- dcm_transitions(
    ir.flow = transition("i.num", "r.num", rate = ~ rec.rate + tx.rate)
  )
  control <- control.dcm(nsteps = 2, odemethod = "euler", new.mod = model)
  x <- as.data.frame(dcm(param.dcm(rec.rate = 0.1, tx.rate = 0.2), init.dcm(i.num = 100, r.num = 0), control))
  expect_equal(x$i.num, c(100, 70))
})

test_that("dcm() stops on inputs that do not fit the declared model", {
  param <- param.dcm(inf.prob = 0.1, act.rate = 4, rec.rate = 0.2)
  init <- init.dcm(s.num = 990, i.num = 10, r.num = 0)
  control <- control.dcm(nsteps = 5, new.mod = sir_model())

  expect_error(dcm(param, init.dcm(s.num = 990, i.num = 10), control), "no initial size for: r.num")
  expect_error(dcm(param, init.dcm(s.num = 990, i.num = 10, r.num = 0, e.num = 0), control),
               "not a compartment of the model: e.num")
  expect_error(dcm(param, init.dcm(s.num = 990, i.num = 10, r.num = 0, si.flow = 0), control),
               "flows start at zero")
  expect_error(dcm(param.dcm(inf.prob = 0.1, act.rate = 4, rec.rate = 0.2, num = 5), init, control),
               "In param.dcm\\(\\) but also a compartment.*: num")
  expect_error(dcm(param.dcm(inf.prob = 0.1, act.rate = 4, rec.rate = -0.2), init, control),
               "rate of ir.flow must be one number that is not negative.*-0.2")
  expect_error(dcm(param, init.dcm(s.num = 0, i.num = 0, r.num = 0), control),
               "rate of si.flow must be one number")
  vec <- control.dcm(nsteps = 5, new.mod = sir_model(), sens.param = FALSE)
  expect_error(dcm(param.dcm(inf.prob = 0.1, act.rate = 4, rec.rate = c(0.1, 0.2)), init, vec),
               "rate of ir.flow must be one number")

  derived <- dcm_transitions(ir.flow = transition("i.num", "r.num", rate = ~ x),
                             derived = list(x = ~ y, y = ~ rec.rate))
  expect_error(dcm(param, init.dcm(i.num = 1, r.num = 0), control.dcm(nsteps = 5, new.mod = derived)),
               "x uses y, which is not defined before it")
})

test_that("dcm_transitions() and transition() check their arguments", {
  ok <- transition("i.num", "r.num", rate = ~ rec.rate)
  expect_error(transition(NULL, NULL, rate = ~ x), "cannot both be NULL")
  expect_error(transition("i.num", "i.num", rate = ~ x), "are both \"i.num\"")
  expect_error(transition(c("s.num", "e.num"), "i.num", rate = ~ x), "name of one state")
  expect_error(transition("s.num", "i.num", rate = 0.1), "one-sided formula")
  expect_error(transition("s.num", "i.num", rate = y ~ x), "one-sided formula")

  expect_error(dcm_transitions(), "at least one")
  expect_error(dcm_transitions(ok), "Name every transition")
  expect_error(dcm_transitions(ir.flow = ~ x), "Not made with transition\\(\\): ir.flow")
  expect_error(dcm_transitions(ir.flow = ok, ir.flow = ok), "More than one transition is named ir.flow")
  expect_error(dcm_transitions(recovery = ok), "must end in .flow")
  expect_error(dcm_transitions(ir.flow = ok, derived = list(tot.flow = ~ i.num)), "Rename: tot.flow")
  expect_error(dcm_transitions(ir.flow = ok, derived = list(i.num = ~ r.num)), "more than one.*: i.num")
  expect_error(dcm_transitions(ir.flow = ok, derived = list(prev = 1)), "one-sided formula in `derived`: prev")
  expect_error(dcm_transitions(ir.flow = ok, derived = list(~ i.num)), "named list")
  expect_error(dcm_transitions(ir.flow = transition("i num", "r.num", rate = ~ x)), "cannot be used.*i num")
})

# Methods -----------------------------------------------------------------

test_that("declared models print and plot", {
  model <- sir_model()
  expect_output(print(model), "Parameters: inf.prob act.rate rec.rate")
  expect_output(print(model), "ir.flow  i.num -> r.num  rec.rate", fixed = TRUE)
  expect_output(print(model, code = TRUE), "ir.flow <- rec.rate * i.num", fixed = TRUE)
  expect_output(print(transition(NULL, "s.num", rate = ~ mu)), "(in) -> s.num", fixed = TRUE)

  param <- param.dcm(inf.prob = 0.1, act.rate = 4, rec.rate = 0.2)
  init <- init.dcm(s.num = 990, i.num = 10, r.num = 0)
  control <- control.dcm(nsteps = 5, new.mod = model)
  expect_output(dcm(param, init, control.dcm(nsteps = 5, new.mod = model, print.mod = TRUE)),
                "with\\(as.list")

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  x <- dcm(param, init, control)
  expect_silent(plot(x))
  expect_silent(plot(x, popfrac = TRUE))
  x <- dcm(param.dcm(inf.prob = 0.1, act.rate = 1:4, rec.rate = 0.2), init, control)
  expect_silent(plot(x))

  # A model without i.num has no default for several runs
  model <- dcm_transitions(x.flow = transition("a", NULL, rate = ~ rate))
  x <- dcm(param.dcm(rate = 1:2), init.dcm(a = 1), control.dcm(nsteps = 5, new.mod = model))
  expect_error(plot(x), "Specify y")
})

test_that("controls print when the model is written in the call", {
  control <- control.dcm(nsteps = 5, new.mod = dcm_transitions(
    ir.flow = transition("i.num", "r.num", rate = ~ rec.rate)
  ))
  expect_output(print(control), "dcm_transitions(", fixed = TRUE)
  control <- control.dcm(nsteps = 5, new.mod = function(t, t0, parms) list(0))
  expect_output(print(control), "function(t, t0, parms)", fixed = TRUE)
})

test_that("states given as named values are the same as plain names", {
  states <- c(infected = "I")
  m <- dcm_transitions(
    si.flow = transition("S", states["infected"], rate = ~ 0.1),
    ir.flow = transition("I", "R", rate = ~ 0.1)
  )
  x <- as.data.frame(dcm(param.dcm(), init.dcm(S = 90, I = 10, R = 0),
                         control.dcm(nsteps = 2, new.mod = m, odemethod = "euler")))
  expect_equal(x$I, c(10, 18))
  expect_equal(x$num, c(100, 100))
  expect_error(transition(states["infected"], "I", rate = ~ 1), "are both")
})

test_that("two different functions with one name are an error", {
  entry <- function(k) {
    f <- function(t) k
    transition(NULL, "X", rate = ~ f(t))
  }
  expect_error(dcm_transitions(a.flow = entry(1), b.flow = entry(2)), "two different functions named f()",
               fixed = TRUE)
  same <- entry(1)
  expect_s3_class(dcm_transitions(a.flow = same, b.flow = same), "dcm_transitions")
})

test_that("a formula that gives several values after the first step is an error", {
  run <- function(m) {
    dcm(param.dcm(k = c(2, 3)), init.dcm(X = 0, Y = 0),
        control.dcm(nsteps = 3, new.mod = m, odemethod = "euler", sens.param = FALSE))
  }
  b.flow <- transition(NULL, "Y", rate = ~ 10)
  expect_error(run(dcm_transitions(a.flow = transition(NULL, "X", rate = ~ if (t < 2) k[1] else k), b.flow = b.flow)),
               "a.flow must be one number.*at time 2 it is 2 3")
  expect_error(run(dcm_transitions(a.flow = transition(NULL, "X", rate = ~ 1), b.flow = b.flow,
                                   derived = list(v = ~ if (t < 2) k[1] else k))),
               "v must give one number, but at time 2 it gives 2 3")
  expect_error(run(dcm_transitions(a.flow = transition(NULL, "X", rate = ~ 1), b.flow = b.flow,
                                   derived = list(v = ~ factor("2")))), "v must give one number")
})

test_that("derived quantities keep their names and their last value", {
  m <- dcm_transitions(d.flow = transition("I", NULL, rate = ~ 1),
                       derived = list(h = ~ k[1], prev = ~ I / num))
  x <- as.data.frame(dcm(param.dcm(k = c(flow = 3, second = 5)), init.dcm(I = 10),
                         control.dcm(nsteps = 2, new.mod = m, odemethod = "euler", sens.param = FALSE)))
  expect_equal(x$h, c(3, 3))
  expect_equal(x$prev, c(1, NaN))
  expect_equal(x$d.flow, c(10, 10))
})

test_that("names cannot hide the population size or a derived quantity", {
  expect_error(dcm_transitions(si.flow = transition("num", "I", rate = ~ I / num)), "Rename the compartment num")
  expect_error(dcm_transitions(si.flow = transition("num.g2", "I.g2", rate = ~ 1)), "Rename the compartment num.g2")
  expect_error(dcm_transitions(a.flow = transition(NULL, "recursive", rate = ~ 1)), "cannot be used")
  grow <- dcm_transitions(a.flow = transition(NULL, "num", rate = ~ 0.1 * num))
  x <- as.data.frame(dcm(param.dcm(), init.dcm(num = 10), control.dcm(nsteps = 2, new.mod = grow, odemethod = "euler")))
  expect_equal(x$num, c(10, 11))

  late <- dcm_transitions(a.flow = transition(NULL, "X", rate = ~ rate), derived = list(rate = ~ F, F = ~ 10))
  expect_error(dcm(param.dcm(), init.dcm(X = 0), control.dcm(nsteps = 2, new.mod = late)), "defined before it")
})

test_that("functions written inside a formula work", {
  run <- function(formula) {
    m <- dcm_transitions(a.flow = transition(NULL, "X", rate = formula))
    as.data.frame(dcm(param.dcm(k = 1:2), init.dcm(X = 0),
                      control.dcm(nsteps = 2, new.mod = m, odemethod = "euler", sens.param = FALSE)))$X
  }
  expect_equal(run(~ sum(vapply(k, function(z) z^2, 0))), c(0, 5))
  expect_error(run(~ sum(vapply(k, function(z) z * other, 0))), "uses other, which is not")
})

test_that("plots divide by the population of the group and allow a parameter named groups", {
  m <- dcm_transitions(
    si.flow = transition("s.num", "acute.i.num", rate = ~ 0),
    ai.flow = transition("acute.i.num", "i.num", rate = ~ 0),
    si.flow.g2 = transition("S.g2", "I.g2", rate = ~ 0)
  )
  x <- dcm(param.dcm(), init.dcm(s.num = 90, acute.i.num = 3, i.num = 7, S.g2 = 32, I.g2 = 8),
           control.dcm(nsteps = 2, new.mod = m))
  epi <- EpiModel:::denom(x, attr(m, "compartments"), TRUE)$epi
  expect_equal(epi$acute.i.num[[1]], c(0.03, 0.03))
  expect_equal(epi$I.g2[[1]], c(0.2, 0.2))

  m <- dcm_transitions(a.flow = transition(NULL, "i.num", rate = ~ groups))
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(x, popfrac = TRUE))
  expect_silent(plot(dcm(param.dcm(groups = 1:2), init.dcm(i.num = 0), control.dcm(nsteps = 2, new.mod = m))))
})

test_that("a model does not keep the objects around its formulas", {
  build <- function() {
    big <- runif(1e6)
    dcm_transitions(ir.flow = transition("I", "R", rate = ~ 0.1))
  }
  expect_lt(length(serialize(build(), NULL)), 1e5)
})

test_that("the solver gets one number per output from every formula", {
  run <- function(m, param, init, ...) {
    as.data.frame(dcm(param, init, control.dcm(nsteps = 3, new.mod = m, sens.param = FALSE, ...)))
  }
  # One rate with no value and one with two values keep the number of outputs
  m <- dcm_transitions(x.flow = transition(NULL, "X", rate = ~ k[k > t]),
                       y.flow = transition(NULL, "Y", rate = ~ 10),
                       z.flow = transition(NULL, "Z", rate = ~ k[k <= t]))
  expect_error(run(m, param.dcm(k = 1:2), init.dcm(X = 0, Y = 0, Z = 0), odemethod = "euler"),
               "x.flow must be one number.*at time 2 it is empty")

  # Integers, and values with names that later give a rate below zero
  m <- dcm_transitions(a.flow = transition(NULL, "num", rate = ~ k))
  expect_equal(run(m, param.dcm(k = 2L), init.dcm(num = 1))$num, c(1, 3, 5))
  m <- dcm_transitions(a.flow = transition(NULL, "X", rate = ~ k["a"] * (1.5 - t)))
  expect_equal(run(m, param.dcm(k = c(a = 2, b = 3)), init.dcm(X = 5), odemethod = "euler")$X, c(5, 6, 5))

  # A custom solver may name the arguments of the model function
  euler <- function(y, times, func, parms, control) {
    out <- matrix(y, length(times), length(y), byrow = TRUE, dimnames = list(NULL, names(y)))
    for (i in seq_along(times)[-1]) {
      out[i, ] <- out[i - 1, ] + func(t = times[i - 1], t0 = out[i - 1, ], parms = parms)[[1]]
    }
    cbind(time = times, out)
  }
  m <- dcm_transitions(a.flow = transition(NULL, "X", rate = ~ 1))
  expect_equal(run(m, param.dcm(), init.dcm(X = 0), solver = euler)$X, 0:2)
})

test_that("the default arguments of a function in a formula are checked", {
  m <- dcm_transitions(a.flow = transition(NULL, "X", rate = ~ (function(z = other) z)()))
  expect_error(dcm(param.dcm(), init.dcm(X = 0), control.dcm(nsteps = 2, new.mod = m)), "uses other, which is not")
})
