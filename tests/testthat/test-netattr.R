context("Network Attributes with Arrivals")

test_that("Updating attributes in open populations", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  nw <- set_vertex_attribute(nw, attrname = "group", rep(1:2, each = 25))

  formation <- ~edges + nodefactor("group")
  target.stats <- c(25, 36)
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), 38,
                                 d.rate = 0.002)
  est1 <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)

  probs <- c(0.2055, 0.0088, 0.0614, 0)
  durs <- c(3, 100, 9, Inf)
  inf.probs <- by_infection_duration(probs, durations = durs)
  inf.probsf <- inf.probs * 2
  param <- param.net(inf.prob = inf.probs, act.rate = 1,
                     inf.prob.g2 = inf.probs,
                     a.rate = 0.05, a.rate.g2 = NA,
                     ds.rate = 0.05, ds.rate.g2 = 0.05,
                     di.rate = 0.05, di.rate.g2 = 0.05)

  init <- init.net(i.num = 10, i.num.g2 = 10)
  control <- control.net(type = "SI", nsteps = 20, nsims = 1,
                         resimulate.network = TRUE, verbose = FALSE)

  sim1 <- netsim(est1, param, init, control)
  expect_is(sim1, "netsim")
})

test_that("group 2 arrivals do not stop when group 1 is empty (#1200)", {
  skip_on_cran()
  nw <- network_initialize(n = 20)
  nw <- set_vertex_attribute(nw, "group", rep(1:2, each = 10))
  est <- netest(nw, ~edges, 8, dissolution_coefs(~offset(edges), 10), verbose = FALSE)
  init <- init.net(i.num = 1, i.num.g2 = 1)

  # everyone in group 1 departs at step 2
  arrivals_g2 <- function(a.rate.g2, tergmLite) {
    param <- param.net(inf.prob = 0, inf.prob.g2 = 0, a.rate = 0, a.rate.g2 = a.rate.g2,
                       ds.rate = 1, di.rate = 1, ds.rate.g2 = 0, di.rate.g2 = 0)
    control <- control.net(type = "SI", nsteps = 5, nsims = 1, resimulate.network = TRUE,
                           tergmLite = tergmLite, verbose = FALSE)
    sim <- netsim(est, param, init, control)
    expect_equal(sim$epi$num$sim1, c(10, 0, 0, 0, 0))
    expect_equal(sim$epi$a.flow$sim1[-1], rep(0, 4))
    expect_equal(diff(sim$epi$num.g2$sim1), sim$epi$a.flow.g2$sim1[-1])
    sim$epi$a.flow.g2$sim1[-1]
  }
  for (tergmLite in c(TRUE, FALSE)) {
    # one arrival per person in group 2 at each step
    expect_equal(arrivals_g2(1, tergmLite), c(10, 20, 40, 80))
    # without a rate of its own, group 2 has arrivals by the size of group 1
    expect_equal(arrivals_g2(NA, tergmLite), rep(0, 4))
  }
})

test_that("SIR model with epi.by parameter", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  nw <- set_vertex_attribute(nw, attrname = "race", rep(0:1, each = 25))
  formation <- ~edges + nodefactor("race")
  target.stats <- c(25, 25)
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), 50)
  est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)
  param <- param.net(inf.prob = 0.1, act.rate = 1, rec.rate = 0.005)
  init <- init.net(i.num = 10, r.num = 0)
  control <- control.net(type = "SIR", nsteps = 10, nsims = 1,
                         epi.by = "race", verbose = FALSE, verbose.int = 0)
  sim <- netsim(est, param, init, control)
  expect_is(sim, "netsim")
  expect_true(all(c("s.num.race0", "s.num.race1", "i.num.race0", "i.num.race1",
                    "r.num.race0", "r.num.race1") %in% names(sim$epi)))
})


test_that("Serosorting model in open population", {
  skip_on_cran()
  n <- 100
  nw <- network_initialize(n = n)

  prev <- 0.2
  infIds <- sample(1:n, n * prev)
  nw <- set_vertex_attribute(nw, "status", "s")
  nw <- set_vertex_attribute(nw, "status", "i", infIds)
  nw <- set_vertex_attribute(nw, "race", rbinom(n, 1, 0.5))

  formation <- ~edges + nodefactor("status", levels = -1) +
                nodematch("status") + nodematch("race")
  target.stats <- c(36, 55, 25, 18)
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), 5, d.rate = 0.01)
  est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)

  param <- param.net(inf.prob = 0.8, a.rate = 0.05,
                     ds.rate = 0.01, di.rate = 0.01)
  init <- init.net()
  control <- control.net(type = "SI", nsteps = 20, nsims = 1,
                         nwstats.formula = ~edges +
                                            meandeg +
                                            nodefactor("status",
                                                       levels = NULL) +
                                            nodematch("status"),
                         tergmLite = FALSE,
                         resimulate.network = TRUE,
                         save.run = TRUE,
                         verbose = FALSE)

  sim <- netsim(est, param, init, control)
  expect_is(sim, "netsim")

  nD <- get_network(sim)
  tea1 <- get.vertex.attribute.active(nD, "testatus", at = 1)
  expect_true(sum(!is.na(tea1)) == n)

  tea20 <- get.vertex.attribute.active(nD, "testatus", at = 20)
  expect_true(sum(is.na(tea20)) == 0)

  fstat.nw <- get_vertex_attribute(nD, "status")
  fstat.attr <- sim$run[[1]]$attr$status

  expect_identical(tea20, fstat.nw)
  expect_identical(fstat.nw, fstat.attr)

})

test_that("Serosorting model in closed population", {
  skip_on_cran()
  n <- 100
  nw <- network_initialize(n = n)

  prev <- 0.2
  infIds <- sample(1:n, n * prev)
  nw <- set_vertex_attribute(nw, "status", "s")
  nw <- set_vertex_attribute(nw, "status", "i", infIds)
  nw <- set_vertex_attribute(nw, "race", rbinom(n, 1, 0.5))

  formation <- ~edges + nodefactor("status", levels = -1) +
    nodematch("status") + nodematch("race")
  target.stats <- c(36, 55, 25, 18)
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), 5)
  est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)

  param <- param.net(inf.prob = 0.8)
  init <- init.net()
  control <- control.net(type = "SI", nsteps = 20, nsims = 1,
                         nwstats.formula = ~edges +
                           meandeg +
                           nodefactor("status", levels = NULL) +
                           nodematch("status"),
                         tergmLite = FALSE,
                         resimulate.network = TRUE,
                         save.run = TRUE,
                         verbose = FALSE)

  sim <- netsim(est, param, init, control)
  expect_is(sim, "netsim")

  nD <- get_network(sim)
  nD
  tea1 <- get.vertex.attribute.active(nD, "testatus", at = 1)

  expect_true(sum(!is.na(tea1)) == n)

  tea20 <- get.vertex.attribute.active(nD, "testatus", at = 20)
  expect_true(sum(is.na(tea20)) == 0)

  fstat.nw <- get_vertex_attribute(nD, "status")
  fstat.attr <- sim$run[[1]]$attr$status

  expect_identical(tea20, fstat.nw)
  expect_identical(fstat.nw, fstat.attr)

})


test_that("networks are resimulated with the attributes as modules changed them (#1198)", {
  skip_on_cran()
  set.seed(1)
  n <- 50
  nw <- network_initialize(n = n)
  nw <- set_vertex_attribute(nw, "status", rep(c("e", "i"), n / 2))
  nw <- set_vertex_attribute(nw, "risk", rep(0:1, each = n / 2))

  # both run before `resim_nets()`, as custom modules do by default
  progress <- function(dat, at) {
    dat <- set_attr(dat, "status", rep("i", length(get_attr(dat, "status"))))
    set_attr(dat, "risk", rep(1, length(get_attr(dat, "risk"))))
  }
  newcomers <- function(dat, at) {
    dat <- append_core_attr(dat, at, 5)
    dat <- append_attr(dat, "status", "e", 5)
    dat <- append_attr(dat, "infTime", NA, 5)
    append_attr(dat, "risk", 0, 5)
  }

  for (duration in c(1, 10)) {
    est <- netest(nw, ~edges + nodematch("status") + nodematch("risk"), c(60, 59, 30),
                  dissolution_coefs(~offset(edges), duration), verbose = FALSE)
    run <- function(...) {
      control <- control.net(type = NULL, nsteps = 3, nsims = 1, resimulate.network = TRUE,
                             tergmLite = FALSE, save.run = TRUE, verbose = FALSE, ...)
      netsim(est, param.net(), init.net(), control)
    }

    # with one value of each attribute, every edge matches
    stats <- get_nwstats(run(progress.FUN = progress))[2:3, ]
    expect_true(all(stats$edges > 0))
    expect_equal(stats$nodematch.status, stats$edges)
    expect_equal(stats$nodematch.risk, stats$edges)

    # new edges form on the new values: almost all of them match, against half
    # of them when they form on the old values
    swap <- function(dat, at) set_attr(dat, "status", rep(c("e", "i"), each = n / 2))
    if (duration == 1) {
      stats <- get_nwstats(run(swap.FUN = swap))[2, ]
      expect_gt(stats$nodematch.status, 0.75 * stats$edges)
    }

    # nodes that arrive before the resimulation are not on the network yet
    sim <- run(progress.FUN = progress, newcomers.FUN = newcomers)
    stats <- get_nwstats(sim)[2:3, ]
    expect_equal(stats$nodematch.status[1], stats$edges[1])
    net <- get_network(sim)
    expect_equal(network.size(net), n + 10)
    expect_equal(get_vertex_attribute(net, "status"), rep(c("i", "e"), c(n + 5, 5)))
    expect_equal(sim$run$sim1$attr$status, rep(c("i", "e"), c(n + 5, 5)))
  }
})

test_that("Serosorting model in open population, with tergmLite", {
  skip_on_cran()
  n <- 100
  nw <- network_initialize(n = n)

  prev <- 0.2
  infIds <- sample(1:n, n * prev)
  nw <- set_vertex_attribute(nw, "status", "s")
  nw <- set_vertex_attribute(nw, "status", "i", infIds)
  nw <- set_vertex_attribute(nw, "race", rbinom(n, 1, 0.5))

  formation <- ~edges + nodefactor("status", levels = -1) +
    nodematch("status") + nodematch("race")
  target.stats <- c(36, 55, 25, 18)
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), 5, d.rate = 0.01)
  est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)

  param <- param.net(inf.prob = 0.8, a.rate = 0.05,
                     ds.rate = 0.01, di.rate = 0.01)
  init <- init.net()
  control <- control.net(type = "SI", nsteps = 20, nsims = 1,
                         nwstats.formula = ~edges +
                           meandeg +
                           nodefactor("status", levels = NULL) +
                           nodematch("status"),
                         tergmLite = TRUE,
                         resimulate.network = TRUE,
                         save.run = TRUE,
                         verbose = FALSE)

  sim <- netsim(est, param, init, control)
  expect_is(sim, "netsim")

})

test_that("Save attributes to output", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  nw <- set_vertex_attribute(nw, "group", rep(1:2, each = 25))
  formation <- ~edges + nodematch("group")
  target.stats <- c(25, 0)
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), 38,
                                 d.rate = 0.01)
  est1 <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)

  param <- param.net(inf.prob = 0.2, act.rate = 1,
                     inf.prob.g2 = 0.2,
                     a.rate = 0.01, a.rate.g2 = NA,
                     ds.rate = 0.01, ds.rate.g2 = 0.01,
                     di.rate = 0.01, di.rate.g2 = 0.01)

  init <- init.net(i.num = 10, i.num.g2 = 10)
  control <- control.net(type = "SI", nsteps = 10, nsims = 2,
                         save.run = TRUE, resimulate.network = TRUE,
                         verbose = FALSE)

  sim1 <- netsim(est1, param, init, control)
  expect_is(sim1, "netsim")
  expect_is(sim1$run[[1]]$attr, "list")
  expect_true(all(c("entrTime", "exitTime") %in% names(sim1$run[[1]]$attr)))
})


test_that("Check TE Status Variable Against Epi Stats", {

  skip_on_cran()

  nw <- network_initialize(n = 100)
  formation <- ~edges
  target.stats <- 50
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), 38)
  est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)

  # SIR
  param <- param.net(inf.prob = 0.4, act.rate = 2, rec.rate = 0.01)
  init <- init.net(i.num = 10, r.num = 0)
  control <- control.net(type = "SIR", nsims = 1, nsteps = 100, verbose = FALSE)
  sim <- netsim(est, param, init, control)
  times <- sample(1:100, 10)
  for (at in times) {
    df <- as.data.frame(sim)[at, ]
    nwd <- get_network(sim, collapse = TRUE, at = at)
    attr <- get_vertex_attribute(nwd, "testatus")
    expect_true(sum(attr == "s") == df$s.num)
    expect_true(sum(attr == "i") == df$i.num)
    expect_true(sum(attr == "r") == df$r.num)
  }

  # SIS
  param <- param.net(inf.prob = 0.4, act.rate = 2, rec.rate = 0.01)
  init <- init.net(i.num = 10)
  control <- control.net(type = "SIS", nsims = 1, nsteps = 100, verbose = FALSE)
  sim <- netsim(est, param, init, control)
  times <- sample(1:100, 10)
  for (at in times) {
    df <- as.data.frame(sim)[at, ]
    nwd <- get_network(sim, collapse = TRUE, at = at)
    attr <- get_vertex_attribute(nwd, "testatus")
    expect_true(sum(attr == "s") == df$s.num)
    expect_true(sum(attr == "i") == df$i.num)
  }

})

context("Network Model Restart")

test_that("network models can be restarted", {
  skip_on_cran()

  nw <- network_initialize(n = 100)
  est.vit <- netest(nw, formation = ~edges, target.stats = 25,
                    coef.diss = dissolution_coefs(~offset(edges), 10, 0.02),
                    verbose = FALSE)

  param <- param.net(inf.prob = 0.5, act.rate = 2, a.rate = 0.02,
                     ds.rate = 0.02, di.rate = 0.02)
  init <- init.net(i.num = 10)
  control <- control.net(type = "SI", nsteps = 5, nsims = 1,
                         resimulate.network = TRUE, verbose = FALSE,
                         save.run = TRUE,
                         save.other = c())
  x <- netsim(est.vit, param, init, control)

  control <- control.net(type = "SI", nsteps = 10, start = 6,
                         nsims = 1, verbose = FALSE)
  x2 <- netsim(x, param, init, control)

  expect_is(x, "netsim")
  expect_is(x2, "netsim")
  expect_true(x$control$nsteps == 5)
  expect_true(x2$control$nsteps == 10)

  plot(x)
  plot(x2)

})


test_that("restart error flags", {
  skip_on_cran()

  nw <- network_initialize(n = 100)
  est.vit <- netest(nw, formation = ~edges, target.stats = 25,
                    coef.diss = dissolution_coefs(~offset(edges), 10, 0.02),
                    verbose = FALSE)

  param <- param.net(inf.prob = 0.5, act.rate = 2, a.rate = 0.02,
                     ds.rate = 0.02, di.rate = 0.02)
  init <- init.net(i.num = 10)
  control <- control.net(type = "SI", nsteps = 5,
                         nsims = 1, resimulate.network = TRUE,
                         verbose = FALSE,
                         save.run = TRUE)
  x <- netsim(est.vit, param, init, control)

  control <- control.net(type = "SI", nsteps = 5, start = 10,
                         nsims = 1, verbose = FALSE)
  expect_error(netsim(x, param, init, control),
               "control setting nsteps must be >")

  control <- control.net(type = "SI", nsteps = 10, start = 7,
                         nsims = 1, verbose = FALSE)
  expect_error(netsim(x, param, init, control),
               "control setting start must be 1")

  control <- control.net(type = "SI", nsteps = 10, start = 6,
                         nsims = 1, verbose = FALSE)
  x$run <- NULL
  expect_error(netsim(x, param, init, control), "x must contain `run` to restart simulation, see `save.run` control setting")

})

test_that("reinitialization works with open population, nwterms, and epi.by", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  nw %v% "race" <- rep(0:1, length.out = 50)
  est <- netest(nw, formation = ~edges + nodematch("race"),
                target.stats = c(25, 15),
                coef.diss = dissolution_coefs(~offset(edges), 10, 0.05),
                verbose = FALSE)

  param <- param.net(inf.prob = 0.5, act.rate = 2, a.rate = 0.05,
                     ds.rate = 0.05, di.rate = 0.05)

  init <- init.net(i.num = 10)

  for (tergmLite in c(FALSE, TRUE)) {
    control <- control.net(type = "SI", nsteps = 5,
                           nsims = 2, resimulate.network = TRUE,
                           verbose = FALSE, tergmLite = tergmLite,
                           epi.by = "race",
                           save.run = TRUE,
                           save.other = c())

    x <- netsim(est, param, init, control)
    expect_is(x, "netsim")
    control$start <- 6
    control$nsteps <- 11
    y <- netsim(get_sims(x, sims = 1), param, init, control)
    expect_is(y, "netsim")
  }
})

test_that("reinitialization a truncated netsim object", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  nw %v% "race" <- rep(0:1, length.out = 50)
  est <- netest(
    nw,
    formation = ~edges + nodematch("race"),
    target.stats = c(25, 15),
    coef.diss = dissolution_coefs(~offset(edges), 10, 0.05),
    verbose = FALSE
  )

  param <- param.net(
    inf.prob = 0.5,
    act.rate = 2,
    a.rate = 0.05,
    ds.rate = 0.05,
    di.rate = 0.05
  )

  init <- init.net(i.num = 10)

  control <- control.net(
    type = "SI", nsteps = 10,
    nsims = 2, resimulate.network = TRUE,
    verbose = FALSE, tergmLite = TRUE,
    epi.by = "race",
    save.run = TRUE,
    save.other = c()
  )

  sim <- netsim(est, param, init, control)
  expect_is(sim, "netsim")

  # From a `netsim`, chose the simulation to use and trim the all but one
  # timestep to get a lighter restart object.
  restart_point <- make_restart_point(
    sim_obj = sim,
    time_attrs = c("infTime"),
    sim_num = 1
  )

  # In this case, the `restart_point` contains a single timestep
  control$start <- restart_point$control$nsteps + 1
  control$nsteps <- restart_point$control$nsteps + 1 + 11
  y <- netsim(restart_point, param, init, control)
  expect_is(y, "netsim")

  control <- control.net(
    type = "SI", nsteps = 5,
    nsims = 2, resimulate.network = TRUE,
    verbose = FALSE, tergmLite = FALSE,
    epi.by = "race",
    save.run = TRUE,
    save.other = c()
  )
  sim <- netsim(est, param, init, control)
  expect_error(make_restart_point(
    sim_obj = sim,
    sim_num = 1,
    time_attrs = c("infTime")
  ))
})

test_that("overwrite_attrs sets attributes from init_attr", {
  nw <- network_initialize(n = 50)
  nw <- set_vertex_attribute(nw, "age", rep(30, 50))
  est <- netest(nw, ~edges, 25, dissolution_coefs(~offset(edges), 10),
                verbose = FALSE)
  param <- param.net(inf.prob = 0.3, act.rate = 1)
  init_with_attrs <- function(x, param, init, control, s) {
    dat <- initialize.net(x, param, init, control, s)
    overwrite_attrs(dat)
  }
  control <- control.net(type = "SI", nsteps = 3, nsims = 1, verbose = FALSE,
                         initialize.FUN = init_with_attrs, save.run = TRUE)
  init <- init.net(i.num = 5, init_attr = data.frame(age = 1:50))
  expect_message(sim <- netsim(est, param, init, control), "init_attr used")
  expect_equal(sim$run[[1]]$attr$age, 1:50)

  # every column must name an attribute the model already has
  init <- init.net(i.num = 5, init_attr = data.frame(age = 1:50, nope = 1))
  expect_error(suppressMessages(netsim(est, param, init, control)),
               "not present in `dat`: nope")
})

# A tergmLite netsim_dat object at t = 2 whose arrivals module has appended the
# core attributes for three new nodes, plus status, infTime, and `set`.
dat_with_arrivals <- function(set) {
  nw <- network_initialize(n = 50)
  nw <- set_vertex_attribute(nw, "race", rep(1:2, 25))
  nw <- set_vertex_attribute(nw, "risk", rep(c(10, 20), each = 25))
  nw <- set_vertex_attribute(nw, "age", 15 + (1:50) / 3)
  est <- netest(nw, ~edges, 25, dissolution_coefs(~offset(edges), 10),
                verbose = FALSE)
  param <- param.net(inf.prob = 0.3, act.rate = 1)
  init <- init.net(i.num = 5)
  control <- control.net(type = "SI", nsteps = 5, nsims = 1, tergmLite = TRUE,
                         resimulate.network = TRUE, verbose = FALSE,
                         attr.rules = list(risk = "t1"))
  crosscheck.net(est, param, init, control)
  control <- netsim_validate_control(control)
  dat <- initialize.net(est, param, init, control, s = 1)
  dat <- set_current_timestep(dat, 2)
  dat <- append_core_attr(dat, 2, 3)
  dat <- append_attr(dat, "status", "s", 3)
  dat <- append_attr(dat, "infTime", NA, 3)
  for (a in set) {
    dat <- append_attr(dat, a, get_attr(dat, a)[1], 3)
  }
  dat
}

test_that("nwupdate.net tables only the attributes the arrivals module left short", {
  get_attr_prop_orig <- get_attr_prop
  seen <- list()
  local_mocked_bindings(
    get_attr_prop = function(dat, nwterms, attrs = NULL) {
      seen[[length(seen) + 1]] <<- attrs
      get_attr_prop_orig(dat, nwterms, attrs)
    },
    .package = "EpiModel"
  )

  # every attribute set by the arrivals module: nothing is tabled
  set.seed(1)
  dat <- nwupdate.net(dat_with_arrivals(c("race", "risk", "age")), at = 2)
  expect_length(seen, 0)
  expect_equal(get_attr(dat, "risk")[51:53], rep(10, 3))
  expect_equal(attr(dat$run$el[[1]], "n"), 53)

  # risk left short: only risk is tabled, and its t1 rule draws from the time 1
  # distribution of risk, not from that of the first tabled attribute
  set.seed(1)
  dat <- nwupdate.net(dat_with_arrivals(c("race", "age")), at = 2)
  expect_equal(seen, list("risk"))
  expect_length(get_attr(dat, "risk"), 53)
  expect_true(all(get_attr(dat, "risk")[51:53] %in% c(10, 20)))
  expect_equal(attr(dat$run$el[[1]], "n"), 53)
})

test_that("nodes can arrive and depart in the same time step (#1201)", {
  skip_on_cran()
  set.seed(1)
  nw <- network_initialize(n = 40)
  nw <- set_vertex_attribute(nw, "race", rep(0:1, 20))
  nw <- set_vertex_attribute(nw, "household", rep(1:10, each = 4))
  est <- netest(nw, ~edges + nodematch("race"), c(16, 8),
                dissolution_coefs(~offset(edges), 10), verbose = FALSE)
  layers <- list(est, netclique(nw, "household", arrivals = "join"))

  param <- param.net(inf.prob = 0.2, a.rate = 0.5, ds.rate = 0.3, di.rate = 0.3)
  init <- init.net(i.num = 10)
  arrivals_first <- c("resim_nets.FUN", "summary_nets.FUN", "infection.FUN", "arrivals.FUN",
                      "departures.FUN", "nwupdate.FUN", "prevalence.FUN")
  nsteps <- 6

  for (tergmLite in c(TRUE, FALSE)) {
    control <- control.net(type = "SI", nsteps = nsteps, nsims = 1, resimulate.network = TRUE,
                           tergmLite = tergmLite, module.order = arrivals_first,
                           tracked.attributes = c("status", "entrTime"), cumulative.edgelist = TRUE,
                           save.cumulative.edgelist = TRUE, truncate.el.cuml = Inf,
                           save.run = TRUE, verbose = FALSE)
    sim <- netsim(layers, param, init, control)
    attrs <- sim$run$sim1$attr
    n <- length(attrs$active)
    epi <- as.data.frame(sim)
    expect_gt(sum(epi$num), 0)
    expect_true(all(lengths(attrs) == n))
    expect_equal(sum(attrs$active), epi$num[nsteps])
    expect_equal(diff(epi$num), (epi$a.flow - epi$ds.flow - epi$di.flow)[-1])

    for (network in 1:2) {
      if (tergmLite) {
        expect_equal(attr(sim$run$sim1$el[[network]], "n"), n)
        expect_equal(sim$run$sim1$net_attr[[network]]$n, n)
      } else {
        net <- get_network(sim, network = network)
        expect_equal(network.size(net), n)
        expect_equal(is.active(net, at = nsteps, v = seq_len(n)), attrs$active == 1)
        # these nodes are on the network but never active, and have no ties or household
        same_step <- which(attrs$entrTime == attrs$exitTime)
        expect_gt(length(same_step), 0)
        expect_true(all(is.na(attrs$household[same_step])))
        expect_false(any(is.active(net, onset = -Inf, terminus = Inf, v = same_step)))
        expect_false(any(as.edgelist(net) %in% same_step))
      }
    }

    # the functions that read the history of the nodes
    expect_equal(nrow(get_attr_at(sim, at = nsteps)), epi$num[nsteps])
    nd <- make_networkDynamic(sim)
    expect_equal(sum(is.active(nd, at = nsteps, v = seq_len(network.size(nd)))), epi$num[nsteps])
  }
})

test_that("get_attr_prop leaves out the nodes that departed before this step", {
  dat <- dat_with_arrivals(c("race", "age"))
  risk_props <- function(active, exitTime) {
    dat$run$attr$active[26:50] <- active
    dat$run$attr$exitTime[26:50] <- exitTime
    c(get_attr_prop(dat, "race", attrs = "risk")$risk)
  }
  expect_equal(risk_props(1, NA), c(`10` = 0.5, `20` = 0.5))
  expect_equal(risk_props(0, 1), c(`10` = 1))
  # departing at the current step: still counted, as with tergmLite
  expect_equal(risk_props(0, 2), c(`10` = 0.5, `20` = 0.5))
  # nobody left: go by the departed nodes
  dat$run$attr$active[1:25] <- 0
  dat$run$attr$exitTime[1:25] <- 1
  expect_equal(risk_props(0, 1), c(`10` = 0.5, `20` = 0.5))
})

test_that("the current rule gives arrivals no value that only departed nodes have", {
  # everyone with grp = "b" departs at step 2, and arrivals start at step 3
  arrivals_after_exit <- function(dat, at) {
    if (at > 2) {
      return(arrivals.net(dat, at))
    }
    ids <- which(get_attr(dat, "grp") == "b")
    dat <- set_attr(dat, "active", 0, posit_ids = ids)
    set_attr(dat, "exitTime", at, posit_ids = ids)
  }
  nw <- network_initialize(n = 50)
  nw <- set_vertex_attribute(nw, "grp", rep(c("a", "b"), 25))
  est <- netest(nw, ~edges, 10, dissolution_coefs(~offset(edges), 10, 0.01),
                verbose = FALSE)
  param <- param.net(inf.prob = 0.1, a.rate = 0.2, ds.rate = 0, di.rate = 0)
  init <- init.net(i.num = 5)
  for (tergmLite in c(FALSE, TRUE)) {
    control <- control.net(type = NULL, nsteps = 8, nsims = 1, tergmLite = tergmLite,
                           resimulate.network = TRUE, verbose = FALSE, save.run = TRUE,
                           infection.FUN = infection.net,
                           arrivals.FUN = arrivals_after_exit)
    set.seed(1)
    attrs <- netsim(est, param, init, control)$run[[1]]$attr
    expect_gt(sum(attrs$entrTime > 2), 5)
    expect_equal(unique(attrs$grp[attrs$entrTime > 2]), "a")
  }
})

test_that("get_attr_prop restricts the tables to attrs", {
  dat <- dat_with_arrivals(c("race", "risk", "age"))
  all_tabs <- get_attr_prop(dat, "race")
  expect_setequal(names(all_tabs), c("race", "risk", "age", "unique_id"))
  tabs <- get_attr_prop(dat, "race", attrs = c("risk", "status", "nope"))
  expect_equal(names(tabs), "risk")
  expect_equal(tabs$risk, all_tabs$risk)
  expect_null(get_attr_prop(dat, NULL, attrs = "risk"))
})

test_that("arrivals get the value of a numeric attribute that is the same for everyone", {
  param <- param.net(inf.prob = 0.3, a.rate = 0.1, ds.rate = 0.01, di.rate = 0.01)
  init <- init.net(i.num = 5)
  for (risk in c(2, 1.5)) {
    nw <- network_initialize(n = 50)
    nw <- set_vertex_attribute(nw, "risk", rep(risk, 50))
    est <- netest(nw, ~edges, 20, dissolution_coefs(~offset(edges), 10, 0.01),
                  verbose = FALSE)
    for (rule in c("current", "t1")) {
      control <- control.net(type = "SI", nsteps = 5, nsims = 1, tergmLite = TRUE,
                             resimulate.network = TRUE, verbose = FALSE,
                             save.run = TRUE, attr.rules = list(risk = rule))
      set.seed(1)
      sim <- netsim(est, param, init, control)
      expect_gt(sum(sim$epi$a.flow, na.rm = TRUE), 0)
      expect_equal(unique(sim$run[[1]]$attr$risk), risk)
    }
  }
})

test_that("arrivals get TRUE or FALSE for a logical attribute", {
  param <- param.net(inf.prob = 0.3, a.rate = 0.1, ds.rate = 0.01, di.rate = 0.01)
  init <- init.net(i.num = 5)
  nw <- network_initialize(n = 50)
  nw <- set_vertex_attribute(nw, "flag", rep(c(TRUE, FALSE), 25))
  est <- netest(nw, ~edges + nodematch("flag"), c(20, 12),
                dissolution_coefs(~offset(edges), 10, 0.01), verbose = FALSE)
  for (rule in c("current", "t1")) {
    control <- control.net(type = "SI", nsteps = 5, nsims = 1, tergmLite = TRUE,
                           resimulate.network = TRUE, verbose = FALSE,
                           save.run = TRUE, attr.rules = list(flag = rule))
    set.seed(1)
    sim <- netsim(est, param, init, control)
    flag <- sim$run[[1]]$attr$flag
    expect_gt(sum(sim$epi$a.flow, na.rm = TRUE), 0)
    expect_type(flag, "logical")
    expect_false(anyNA(flag))
  }
})

test_that("auto_update_attr draws from the distribution named in the rule", {
  dat <- dat_with_arrivals(c("race", "age"))
  arrivals <- 51:53
  risk_tab <- function(x) list(risk = prop.table(table(x)))
  new_risk <- function(dat, now) {
    get_attr(auto_update_attr(dat, arrivals, risk_tab(now)), "risk")[arrivals]
  }
  dat$run$t1.tab <- risk_tab(10)
  expect_equal(new_risk(dat, now = 30), rep(10, 3))
  dat <- set_control(dat, "attr.rules", list(risk = "current"))
  expect_equal(new_risk(dat, now = 30), rep(30, 3))

  # a module changed risk from 0/1 to logical after time 1, and the reverse
  dat <- set_control(dat, "attr.rules", list(risk = "t1"))
  dat$run$t1.tab <- risk_tab(c(0, 1))
  dat$run$attr$risk <- rep(c(TRUE, FALSE), 25)
  expect_true(all(new_risk(dat, now = TRUE) %in% 0:1))
  dat$run$t1.tab <- risk_tab(c(TRUE, FALSE))
  dat$run$attr$risk <- rep(0:1, 25)
  expect_true(all(new_risk(dat, now = 1) %in% 0:1))
})
