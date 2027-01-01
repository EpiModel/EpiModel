context("Network model transitions")

# Fixtures ----------------------------------------------------------------

seir_progress <- function() {
  net_transitions(
    ei.flow = transition("e", "i", prob = ~ ei.rate),
    ir.flow = transition("i", "r", prob = ~ ir.rate)
  )
}

# A fixed network of `n` people in which only persons 1 and 2 have contact
pair_census <- function(n = 2) {
  nw <- network_initialize(n = n)
  netcensus(network::add.edges(nw, 1, 2))
}

quiet_control <- function(nsteps, ..., nsims = 1) {
  control.net(type = NULL, nsteps = nsteps, nsims = nsims, verbose = FALSE, ...)
}

# Runs with nobody infected during the simulation
no_infection <- function(n, status, nsteps, transitions, ..., lite = TRUE) {
  param <- param.net(inf.prob = 0, act.rate = 1, ...)
  control <- quiet_control(nsteps, recovery.FUN = transitions, tergmLite = lite,
                           resimulate.network = TRUE)
  as.data.frame(netsim(pair_census(n), param, init.net(status.vector = status), control))
}

fit_network <- function(n = 100, groups = 1) {
  set.seed(100)
  nw <- network_initialize(n = n)
  nw <- set_vertex_attribute(nw, "risk", rep(0:1, length.out = n))
  if (groups == 2) {
    nw <- set_vertex_attribute(nw, "group", rep(1:2, each = n / 2))
  }
  netest(nw, ~edges + nodefactor("risk"), c(n / 2, n / 2),
         dissolution_coefs(~offset(edges), 20, d.rate = 0.01), verbose = FALSE)
}

# Known answers -----------------------------------------------------------

test_that("certain transitions move each person one state per step", {
  for (lite in c(TRUE, FALSE)) {
    x <- no_infection(5, c("e", "e", "i", "r", "s"), nsteps = 4, seir_progress(),
                      ei.rate = 1, ir.rate = 1, lite = lite)
    expect_equal(x$s.num, c(1, 1, 1, 1))
    expect_equal(x$e.num, c(2, 0, 0, 0))
    expect_equal(x$i.num, c(1, 2, 0, 0))
    expect_equal(x$r.num, c(1, 2, 4, 4))
    expect_equal(x$ei.flow, c(NA, 2, 0, 0))
    expect_equal(x$ir.flow, c(NA, 1, 2, 0))
  }
})

test_that("nobody moves in the step in which they were infected", {
  param <- param.net(inf.prob = 1, act.rate = 1, ei.rate = 1, ir.rate = 1)
  init <- init.net(status.vector = c("i", "s"))
  for (lite in c(TRUE, FALSE)) {
    control <- quiet_control(4, infection.FUN = infection.net, infected.status = "e",
                             recovery.FUN = seir_progress(), tergmLite = lite,
                             resimulate.network = TRUE)
    sim <- netsim(pair_census(), param, init, control)
    x <- as.data.frame(sim)
    expect_equal(x$se.flow, c(NA, 1, 0, 0))
    expect_equal(x$e.num, c(0, 1, 0, 0))
    expect_equal(x$i.num, c(1, 0, 1, 0))
    expect_equal(x$r.num, c(0, 1, 1, 2))
    expect_false("si.flow" %in% names(x))
    expect_equal(get_transmat(sim)$at, 2)
  }

  # The same holds when progression runs before infection, where the first
  # person recovers without transmitting
  control <- quiet_control(3, infection.FUN = infection.net, infected.status = "e",
                           progress.FUN = seir_progress())
  x <- as.data.frame(netsim(pair_census(), param, init, control))
  expect_equal(x$r.num, c(0, 1, 1))
  expect_equal(x$s.num, c(1, 1, 1))
})

test_that("the time in a state averages 1 / prob", {
  set.seed(1)
  n <- 4000
  x <- no_infection(n, rep("e", n), nsteps = 80, seir_progress(), ei.rate = 0.25, ir.rate = 0.5)
  expect_equal(x$r.num[80], n)
  expect_equal(sum(x$e.num) / n, 4, tolerance = 0.05)
  expect_equal(sum(x$i.num) / n, 2, tolerance = 0.05)
})

test_that("a by_infection_duration() probability gives a fixed latent period", {
  x <- no_infection(3, c("e", "e", "s"), nsteps = 5, seir_progress(),
                    ei.rate = by_infection_duration(c(0, 0, 1)), ir.rate = 0)
  expect_equal(x$e.num, c(2, 2, 2, 0, 0))
})

test_that("each person makes at most one of several transitions", {
  set.seed(2)
  n <- 10000
  exits <- net_transitions(
    ia.flow = transition("i", "a", prob = ~ p1),
    ib.flow = transition("i", "b", prob = ~ p2),
    ic.flow = transition("i", "c", prob = ~ p3)
  )
  x <- no_infection(n, rep("i", n), nsteps = 2, exits, p1 = 0.1, p2 = 0.2, p3 = 0.3)
  expect_equal(x$ia.flow[2] / n, 0.1, tolerance = 0.1)
  expect_equal(x$ib.flow[2] / n, 0.2, tolerance = 0.1)
  expect_equal(x$ic.flow[2] / n, 0.3, tolerance = 0.1)
  expect_equal(x$i.num[2], n - x$ia.flow[2] - x$ib.flow[2] - x$ic.flow[2])

  # Probabilities that sum to exactly 1 leave nobody behind
  x <- no_infection(n, rep("i", n), nsteps = 2, exits, p1 = 0.1, p2 = 0.2, p3 = 0.7)
  expect_equal(x$i.num[2], 0)
})

test_that("draws fall in the interval of each transition", {
  probs <- matrix(rep(c(0.2, 0.3), each = 1000), ncol = 2)
  set.seed(6)
  drawn <- EpiModel:::draw_exits(probs, c("a", "b"))
  set.seed(6)
  expect_equal(drawn, c(1, 2, 0)[findInterval(runif(1000), c(0, 0.2, 0.5))])
})

test_that("probabilities can depend on nodal attributes and on the time step", {
  nw <- network_initialize(n = 4)
  nw <- set_vertex_attribute(nw, "treated", c(1, 0, 1, 0))
  x <- netcensus(network::add.edges(nw, 1, 2))
  recover <- net_transitions(
    ir.flow = transition("i", "r", prob = ~ ifelse(treated == 1, at >= tx.start, 0))
  )
  # Nodal attributes outside of the network model come from a module
  add_treated <- function(dat, at) set_attr(dat, "treated", c(1, 0, 1, 0))
  sim <- netsim(x, param.net(tx.start = 3), init.net(status.vector = rep("i", 4)),
                quiet_control(4, tx.FUN = add_treated, recovery.FUN = recover))
  expect_equal(as.data.frame(sim)$ir.flow, c(NA, 0, 2, 0))
})

test_that("transitions use the parameter values set by updaters", {
  param <- param.net(ei.rate = 0, ir.rate = 0,
                     .param.updater.list = list(list(at = 3, param = list(ei.rate = 1))))
  sim <- netsim(pair_census(), param, init.net(status.vector = c("e", "s")),
                quiet_control(4, recovery.FUN = seir_progress()))
  expect_equal(as.data.frame(sim)$ei.flow, c(NA, 0, 1, 0))
})

# Built-in modules --------------------------------------------------------

test_that("a declared recovery matches the same module written by hand", {
  recov_next_step <- function(dat, at) {
    status <- get_attr(dat, "status")
    idsElig <- which(get_attr(dat, "active") == 1 & status == "i" & get_attr(dat, "infTime") < at)
    idsRecov <- idsElig[rbinom(length(idsElig), 1, get_param(dat, "rec.rate")) == 1]
    status[idsRecov] <- "s"
    dat <- set_attr(dat, "status", status)
    set_epi(dat, "is.flow", length(idsRecov))
  }
  declared <- net_transitions(is.flow = transition("i", "s", prob = ~ rec.rate))

  est <- fit_network()
  param <- param.net(inf.prob = 0.4, act.rate = 2, rec.rate = 0.1)
  run <- function(recovery) {
    set.seed(3)
    as.data.frame(netsim(est, param, init.net(i.num = 20),
                         quiet_control(25, infection.FUN = infection.net, recovery.FUN = recovery)))
  }
  x <- run(declared)
  expect_equal(x, run(recov_next_step))
  expect_true(sum(x$is.flow, na.rm = TRUE) > 0)
})

test_that("built-in departures and prevalence cover every declared state", {
  est <- fit_network()
  param <- param.net(inf.prob = 0.4, act.rate = 2, ei.rate = 0.2, ir.rate = 0.1,
                     a.rate = 0.02, ds.rate = 0.02, de.rate = 0.03, di.rate = 0.04, dr.rate = 0.02)
  init <- init.net(e.num = 5, i.num = 10, r.num = 3)
  for (lite in c(TRUE, FALSE)) {
    set.seed(4)
    control <- quiet_control(30, infection.FUN = infection.net, infected.status = "e",
                             recovery.FUN = seir_progress(), departures.FUN = departures.net,
                             arrivals.FUN = arrivals.net, resimulate.network = TRUE,
                             tergmLite = lite, epi.by = "risk")
    x <- as.data.frame(netsim(est, param, init, control))
    expect_equal(unlist(x[1, c("s.num", "e.num", "i.num", "r.num")], use.names = FALSE), c(82, 5, 10, 3))
    expect_equal(x$s.num + x$e.num + x$i.num + x$r.num, x$num)
    expect_equal(x$e.num.risk0 + x$e.num.risk1, x$e.num)
    expect_equal(diff(x$s.num), (x$a.flow - x$se.flow - x$ds.flow)[-1])
    expect_equal(diff(x$e.num), (x$se.flow - x$ei.flow - x$de.flow)[-1])
    expect_equal(diff(x$i.num), (x$ei.flow - x$ir.flow - x$di.flow)[-1])
    expect_equal(diff(x$r.num), (x$ir.flow - x$dr.flow)[-1])
    expect_true(all(colSums(x[c("se.flow", "ei.flow", "ir.flow", "de.flow", "dr.flow")], na.rm = TRUE) > 0))
  }

  param$de.rate <- NULL
  expect_error(suppressMessages(netsim(est, param, init, control)), "de.rate")
})

test_that("a new value of the epi.by attribute is counted in every declared state", {
  change_risk <- function(dat, at) {
    if (at == 3) set_attr(dat, "risk", 2, posit_ids = seq(1, 100, 2)) else dat
  }
  param <- param.net(inf.prob = 0.4, inf.prob.g2 = 0.4, ei.rate = 0.1, ir.rate = 0.1)
  inits <- list(init.net(e.num = 25, i.num = 25, r.num = 25),
                init.net(e.num = 12, e.num.g2 = 12, i.num = 12, i.num.g2 = 12, r.num = 12, r.num.g2 = 12))
  for (groups in 1:2) {
    est <- fit_network(groups = groups)
    set.seed(6)
    control <- quiet_control(5, infection.FUN = if (groups == 2) infection.2g.net else infection.net,
                             infected.status = "e", recovery.FUN = seir_progress(),
                             change_risk.FUN = change_risk, epi.by = "risk")
    x <- as.data.frame(netsim(est, param, inits[[groups]], control))
    counts <- paste0(c("s.num", "e.num", "i.num", "r.num", "num"), rep(c("", ".g2")[1:groups], each = 5))
    for (count in counts) {
      by_risk <- x[paste0(count, ".risk", 0:2)]
      expect_equal(by_risk[1:2, 3], c(0, 0))
      expect_gt(sum(by_risk[3:5, 3]), 0)
      expect_equal(rowSums(by_risk), x[[count]], ignore_attr = TRUE)
    }
  }
})

test_that("two-group models count and move people by group", {
  est <- fit_network(groups = 2)
  param <- param.net(inf.prob = 0.4, inf.prob.g2 = 0.2, act.rate = 2, ei.rate = 0.2, ir.rate = 0.1,
                     a.rate = 0.02, a.rate.g2 = NA, ds.rate = 0.02, ds.rate.g2 = 0.02,
                     de.rate = 0.03, de.rate.g2 = 0, di.rate = 0.04, di.rate.g2 = 0.02,
                     dr.rate = 0.02, dr.rate.g2 = 0.02)
  init <- init.net(e.num = 5, e.num.g2 = 2, i.num = 10, i.num.g2 = 8, r.num.g2 = 4)
  set.seed(5)
  control <- quiet_control(30, infection.FUN = infection.2g.net, infected.status = "e",
                           recovery.FUN = seir_progress(), departures.FUN = departures.2g.net,
                           arrivals.FUN = arrivals.2g.net, resimulate.network = TRUE, tergmLite = TRUE)
  x <- as.data.frame(netsim(est, param, init, control))
  expect_equal(unlist(x[1, c("s.num", "e.num", "i.num", "r.num")], use.names = FALSE), c(35, 5, 10, 0))
  expect_equal(unlist(x[1, c("s.num.g2", "e.num.g2", "i.num.g2", "r.num.g2")], use.names = FALSE), c(36, 2, 8, 4))
  for (g in c("", ".g2")) {
    col <- function(name) x[[paste0(name, g)]]
    expect_equal(col("s.num") + col("e.num") + col("i.num") + col("r.num"), col("num"))
    expect_equal(diff(col("e.num")), (col("se.flow") - col("ei.flow") - col("de.flow"))[-1])
    expect_equal(diff(col("r.num")), (col("ir.flow") - col("dr.flow"))[-1])
    expect_true(sum(col("ei.flow"), na.rm = TRUE) > 0)
  }
  expect_equal(sum(x$de.flow.g2, na.rm = TRUE), 0)
})

test_that("people who start in a state before infectiousness have an infection time", {
  model <- net_transitions(ep.flow = transition("e", "p", prob = ~ rate),
                           pi.flow = transition("p", "i", prob = ~ rate),
                           ir.flow = transition("i", "r", prob = ~ rate),
                           rs.flow = transition("r", "s", prob = ~ rate))
  control <- quiet_control(1, infection.FUN = infection.net, infected.status = "e",
                           recovery.FUN = model, raw.output = TRUE)
  init <- init.net(status.vector = c("s", "e", "p", "i", "r"))
  dat <- netsim(pair_census(5), param.net(inf.prob = 0, act.rate = 1, rate = 0), init, control)[[1]]
  expect_equal(get_attr(dat, "infTime"), c(NA, 1, 1, 1, NA))
})

# Restarts and parallel runs ----------------------------------------------

test_that("a restarted simulation continues from the saved states", {
  param <- param.net(inf.prob = 1, act.rate = 1, ei.rate = 1, ir.rate = 1)
  init <- init.net(status.vector = c("i", "s"))
  args <- list(infection.FUN = infection.net, infected.status = "e", recovery.FUN = seir_progress(),
               tergmLite = TRUE, resimulate.network = TRUE, save.run = TRUE)
  whole <- netsim(pair_census(), param, init, do.call(quiet_control, c(list(nsteps = 4), args)))
  first <- netsim(pair_census(), param, init, do.call(quiet_control, c(list(nsteps = 2), args)))
  second <- netsim(first, param, init, do.call(quiet_control, c(list(nsteps = 4, start = 3), args)))
  expect_equal(as.data.frame(second), as.data.frame(whole))
})

test_that("transitions run in parallel sessions", {
  skip_on_cran()
  season <- function(at) as.numeric(at >= 3)
  model <- net_transitions(ei.flow = transition("e", "i", prob = ~ ei.rate * season(at)))
  sim <- netsim(pair_census(), param.net(ei.rate = 1), init.net(status.vector = c("e", "s")),
                quiet_control(4, nsims = 2, ncores = 2, recovery.FUN = model))
  x <- as.data.frame(sim)
  expect_equal(x$ei.flow, rep(c(NA, 0, 1, 0), 2))
})

test_that("functions called in formulas are checked for objects the workers lack", {
  f <- function(at) threshold * at
  environment(f) <- globalenv()
  model <- net_transitions(ei.flow = transition("e", "i", prob = ~ f(at)))
  assign("threshold", 1, envir = globalenv())
  on.exit(rm("threshold", envir = globalenv()))
  found <- EpiModel:::worker_globals(list(control = list(recovery.FUN = model)))
  expect_equal(unlist(found, use.names = FALSE), "threshold")
})

# Errors ------------------------------------------------------------------

test_that("net_transitions() and control.net() check their arguments", {
  ir <- transition("i", "r", prob = ~ ir.rate)
  expect_error(transition("i", "r"), "Specify either `rate`")
  expect_error(transition("i", "r", rate = ~ x, prob = ~ x), "Specify either `rate`")
  expect_error(net_transitions(ir.flow = transition("i", "r", ~ x)), "needs `prob`.*Change: ir.flow")
  expect_error(dcm_transitions(ir.flow = ir), "needs `rate`.*Change: ir.flow")
  expect_error(net_transitions(ds.flow = transition("s", NULL, prob = ~ x)), "both `from` and `to`.*ds.flow")
  expect_error(net_transitions(ir.flow.g2 = ir), "must end in .flow")
  expect_error(net_transitions(recovery = ir), "must end in .flow")

  model <- net_transitions(ir.flow = ir)
  expect_error(quiet_control(5, infected.status = "s"), "other than \"s\"")
  expect_error(control.net(type = "SI", nsteps = 5, infected.status = "e"), "built-in `type`")
  expect_error(control.net(type = "SIR", nsteps = 5, recovery.FUN = model), "type")
  expect_error(quiet_control(5, recovery.FUN = model, more.FUN = model), "one net_transitions.*recovery.FUN, more.FUN")
  expect_error(
    quiet_control(5, infection.FUN = infection.net,
                  recovery.FUN = net_transitions(si.flow = transition("s", "i", prob = ~ x))),
    "already saves counts named si.flow"
  )
  arrive <- net_transitions(a.flow = transition("i", "a", prob = ~ x))
  expect_error(quiet_control(5, recovery.FUN = arrive, arrivals.FUN = arrivals.net), "named a.flow")
  diagnose <- net_transitions(di.flow = transition("d", "i", prob = ~ x))
  expect_error(quiet_control(5, recovery.FUN = diagnose, departures.FUN = departures.net), "named di.flow")
  expect_s3_class(quiet_control(5, recovery.FUN = diagnose), "control.net")
})

test_that("netsim() stops on formulas and initial conditions that do not fit the model", {
  run <- function(formula, ..., status = c("i", "i", "s")) {
    model <- net_transitions(ir.flow = transition("i", "r", prob = formula))
    suppressMessages(netsim(pair_census(3), param.net(...), init.net(status.vector = status),
                            quiet_control(2, recovery.FUN = model)))
  }
  rate <- 0.5
  expect_error(run(~ rate), "ir.flow uses rate, which is not a parameter")
  expect_error(run(~ infTime, infTime = 1), "both a parameter")
  expect_error(run(~ rate, rate = 1.2), "ir.flow must be between 0 and 1, but it is 1.2")
  expect_error(run(~ rate, rate = NA_real_), "between 0 and 1, but it is NA")
  expect_error(run(~ rate, rate = "a"), "not a number")
  # Two people can recover, so a vector of two would otherwise be used silently
  expect_error(run(~ rate, rate = c(0.1, 0.2)), "must be one value, but the formula gives 2")
  expect_error(run(~ rate, rate = 0.5, status = c("i", "e", "s")), "start with the status \"e\"")

  exits <- net_transitions(ir.flow = transition("i", "r", prob = ~ 0.6),
                           is.flow = transition("i", "s", prob = ~ 0.5))
  control <- quiet_control(2, recovery.FUN = exits)
  expect_error(suppressMessages(netsim(pair_census(), param.net(), init.net(i.num = 1), control)),
               "ir.flow, is.flow sum to 1.1")
  expect_error(netsim(pair_census(), param.net(), init.net(i.num = 1, e.num = 1), control),
               "not a state of the model: e.num")
})

test_that("net_transitions() objects print", {
  expect_output(print(seir_progress()), "ei.flow  e -> i  ei.rate", fixed = TRUE)
  expect_output(print(transition("i", "r", prob = ~ ir.rate)), "Probability: ir.rate")
})

test_that("only a module that runs declares states", {
  other <- net_transitions(ix.flow = transition("i", "x", prob = ~ 1))
  order <- c("resim_nets.FUN", "summary_nets.FUN", "recovery.FUN", "nwupdate.FUN", "prevalence.FUN")
  init <- init.net(status.vector = c("e", "s"))
  control <- quiet_control(2, recovery.FUN = seir_progress(), spare = other, extra.FUN = other, module.order = order)
  x <- as.data.frame(netsim(pair_census(), param.net(ei.rate = 1, ir.rate = 1), init, control))
  expect_equal(x$i.num, c(0, 1))
  expect_false("x.num" %in% names(x))
  # A custom argument that starts like the new one keeps its own name
  expect_equal(quiet_control(2, infected = "acute")$infected, "acute")
})

test_that("a parameter can have the name of a constant", {
  run <- function(formula, ...) {
    model <- net_transitions(ir.flow = transition("i", "r", prob = formula))
    as.data.frame(netsim(pair_census(), param.net(...), init.net(i.num = 1),
                         quiet_control(2, recovery.FUN = model)))$ir.flow[2]
  }
  expect_equal(run(~ T, T = 0), 0)
  expect_equal(run(~ F, F = 1), 1)
  expect_equal(run(~ T), 1)
})

test_that("netsim() stops when the inputs do not match the declared model", {
  run <- function(init, param = param.net(ei.rate = 0, ir.rate = 0), x = pair_census(), ...) {
    suppressMessages(netsim(x, param, init, quiet_control(2, recovery.FUN = seir_progress(), ...)))
  }
  expect_error(run(init.net(status.vector = c("i", "s"), e.num = 1)), "status.vector or e.num")
  expect_error(run(init.net(status.vector = c("i", "s"), infTime.vector = c(-5, NA))), "infTime.vector")
  expect_error(run(init.net(i.num = 1, e.num.g2 = 1)), "one group: e.num.g2")
  x <- as.data.frame(run(init.net(status.vector = factor(c("e", "s")))))
  expect_equal(x$e.num, c(1, 1))

  est <- fit_network()
  param <- function(...) param.net(ei.rate = 0, ir.rate = 0, ...)
  init <- init.net(e.num = 5, i.num = 5)
  expect_error(run(init, param(de.rate = 1), est, departures.FUN = departures.net, resimulate.network = TRUE),
               "one rate for each state.*ds.rate, di.rate, dr.rate")
  rates <- param(ds.rate = 0, de.rate = c(0, 1), di.rate = 0, dr.rate = 0)
  expect_error(run(init, rates, est, departures.FUN = departures.net, resimulate.network = TRUE),
               "one number: de.rate")

  two <- fit_network(groups = 2)
  init <- init.net(i.num = 5, i.num.g2 = 5)
  expect_error(run(init, x = two, infection.FUN = infection.net), "infection.2g.net in place of infection.net")
})

test_that("a restart needs the states of the people in it", {
  run <- function(x, ...) netsim(x, param.net(rate = 1), init.net(status.vector = c("i", "s")), quiet_control(...))
  first <- run(pair_census(), 2, save.run = TRUE, tergmLite = TRUE, resimulate.network = TRUE,
               recovery.FUN = net_transitions(ir.flow = transition("i", "r", prob = ~ rate)))
  expect_error(run(first, 4, start = 3, tergmLite = TRUE, resimulate.network = TRUE,
                   recovery.FUN = net_transitions(ei.flow = transition("e", "i", prob = ~ rate))),
               "start with the status \"r\"")
})

test_that("departures.net() ignores missing draws, as before", {
  param <- param.net(ds.rate = NA_real_, di.rate = 0)
  control <- quiet_control(2, departures.FUN = departures.net, resimulate.network = TRUE)
  x <- suppressWarnings(as.data.frame(netsim(fit_network(), param, init.net(i.num = 5), control)))
  expect_equal(x$ds.flow, c(NA, 0))
  expect_equal(x$num, c(100, 100))
})

test_that("built-in modules are recognized under any name", {
  model <- net_transitions(si.flow = transition("i", "r", prob = ~ 0))
  expect_error(quiet_control(2, recovery.FUN = model, exposure.FUN = infection.net), "named si.flow")
  # One that does not run is ignored
  order <- c("resim_nets.FUN", "summary_nets.FUN", "recovery.FUN", "nwupdate.FUN", "prevalence.FUN")
  expect_s3_class(quiet_control(2, recovery.FUN = model, infection.FUN = infection.net, module.order = order),
                  "control.net")
})

test_that("the model is checked again when the simulation starts and as rates change", {
  control <- quiet_control(2, early.FUN = seir_progress(), recovery.FUN = recovery.net)
  control$recovery.FUN <- seir_progress()
  param <- param.net(ei.rate = 1, ir.rate = 1)
  expect_error(netsim(pair_census(), param, init.net(status.vector = c("e", "s")), control), "Put all transitions in one")

  param <- param.net(ei.rate = 0, ir.rate = 0, ds.rate = 0, de.rate = 0, di.rate = 0, dr.rate = 0,
                     .param.updater.list = list(list(at = 3, param = list(de.rate = c(0, 1)))))
  control <- quiet_control(4, recovery.FUN = seir_progress(), departures.FUN = departures.net,
                           resimulate.network = TRUE)
  expect_error(suppressMessages(netsim(fit_network(), param, init.net(i.num = 1), control)), "one number: de.rate")
})

test_that("models with more than two groups are left to custom modules", {
  nw <- set_vertex_attribute(network_initialize(6), "group", c(1, 1, 1, 2, 2, 3))
  x <- netcensus(network::add.edges(nw, 1, 4))
  init <- init.net(status.vector = c("i", "s", "s", "i", "s", "i"))
  sim <- netsim(x, param.net(inf.prob = 0, act.rate = 1), init, quiet_control(2))
  expect_false(any(c("s.num", "i.num", "num") %in% names(sim$epi)))
  expect_error(netsim(x, param.net(ei.rate = 1, ir.rate = 1), init, quiet_control(2, recovery.FUN = seir_progress())),
               "one or two groups")
})
