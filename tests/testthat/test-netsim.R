context("Standard Network Models")

nw <- network_initialize(n = 50)
nw <- set_vertex_attribute(nw, "race", rbinom(50, 1, 0.5))
est <- netest(nw, formation = ~edges + nodematch("race"),
              target.stats = c(25, 10),
              coef.diss = dissolution_coefs(~offset(edges), 10, 0),
              verbose = FALSE)

for (trim in c(FALSE, TRUE)) {
  if (trim == TRUE) {
    est2 <- trim_netest(est)
  } else {
    est2 <- est
  }

  # Edges + nodematch, one-mode, closed

  test_that("netsim for edges only, SI, one-mode, closed, 1 sim", {
    param <- param.net(inf.prob = 0.3, act.rate = 0.5)
    init <- init.net(i.num = 10)
    control <- control.net(type = "SI", nsims = 1, nsteps = 5, verbose = FALSE)
    mod <- netsim(est2, param, init, control)
    expect_is(mod, "netsim")
    plot(mod)
    plot(mod, type = "formation")
    plot(mod, type = "duration")
    plot(mod, type = "dissolution")
    plot(mod, type = "network")
    test_net(mod)
  })

  test_that("netsim for edges only, SI, one-mode, closed, 2 sim", {
    skip_on_cran()
    param <- param.net(inf.prob = 0.3, act.rate = 0.5)
    init <- init.net(i.num = 10)
    control <- control.net(type = "SI", nsims = 2, nsteps = 5, verbose = FALSE)
    mod <- netsim(est2, param, init, control)
    expect_is(mod, "netsim")
    plot(mod)
    plot(mod, type = "formation")
    plot(mod, type = "network")
    test_net(mod)
  })

  test_that("netsim for edges only, SIS, one-mode, closed, 1 sim", {
    param <- param.net(inf.prob = 0.3, act.rate = 0.5, rec.rate = 0.05)
    init <- init.net(i.num = 10)
    control <- control.net(type = "SIS", nsims = 1, nsteps = 5, verbose = FALSE)
    mod <- netsim(est2, param, init, control)
    expect_is(mod, "netsim")
    plot(mod)
    plot(mod, type = "formation")
    plot(mod, type = "network")
    test_net(mod)
  })

  test_that("netsim for edges only, SIS, one-mode, closed, 2 sim", {
    skip_on_cran()
    param <- param.net(inf.prob = 0.3, act.rate = 0.5, rec.rate = 0.05)
    init <- init.net(i.num = 10)
    control <- control.net(type = "SIS", nsims = 2, nsteps = 5, verbose = FALSE)
    mod <- netsim(est2, param, init, control)
    expect_is(mod, "netsim")
  })

  test_that("netsim for edges only, SIR, one-mode, closed, 1 sim", {
    param <- param.net(inf.prob = 0.3, act.rate = 0.5, rec.rate = 0.05)
    init <- init.net(i.num = 10, r.num = 0)
    control <- control.net(type = "SIR", nsims = 1, nsteps = 5, verbose = FALSE)
    mod <- netsim(est2, param, init, control)
    expect_is(mod, "netsim")
    plot(mod)
    plot(mod, type = "formation")
    plot(mod, type = "network")
    test_net(mod)
  })

  test_that("netsim for edges only, SIR, one-mode, closed, 2 sim", {
    skip_on_cran()
    param <- param.net(inf.prob = 0.3, act.rate = 0.5, rec.rate = 0.05)
    init <- init.net(i.num = 10, r.num = 0)
    control <- control.net(type = "SIR", nsims = 2, nsteps = 5, verbose = FALSE)
    mod <- netsim(est2, param, init, control)
    expect_is(mod, "netsim")
    plot(mod)
    plot(mod, type = "formation")
    plot(mod, type = "network")
    test_net(mod)
  })
}

test_that("netsim implicit save.network option", {
  skip_on_cran()
  nw <- network_initialize(n = 100)
  formation <- ~edges
  target.stats <- 50
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), duration = 20)
  est1 <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)

  # Epidemic model
  param <- param.net(inf.prob = 0.3)
  init <- init.net(i.num = 10)
  control <- control.net(type = "SI", nsteps = 5, nsims = 2, verbose = FALSE)
  mod1 <- netsim(est1, param, init, control)
  expect_s3_class(get_network(mod1), "networkDynamic")

  control <- control.net(type = "SI", nsteps = 5, nsims = 2, verbose = FALSE,
                         save.network = FALSE)
  mod2 <- netsim(est1, param, init, control)
  expect_error(get_network(mod2))
})

test_that("netsim duration 1", {
  skip_on_cran()
  estd1 <- netest(nw, formation = ~edges + nodematch("race"),
                  target.stats = c(25, 10),
                  coef.diss = dissolution_coefs(~offset(edges), 1, 0),
                  verbose = FALSE)
  param <- param.net(inf.prob = 0.3, act.rate = 0.5, rec.rate = 0.05)
  init <- init.net(r.num = 0, status.vector = rep("s", 50))
  control <- control.net(type = "SIR", nsims = 1, nsteps = 5,
                         resimulate.network = TRUE, verbose = FALSE,
                         nwupdate.FUN = NULL)
  set.seed(0)
  mod <- netsim(estd1, param, init, control)
  expect_is(mod, "netsim")
  plot(mod)
  plot(mod, type = "formation")
  plot(mod, type = "network")
  test_net(mod)

  # compare to manually produced networkDynamic
  set.seed(0)
  sim <- simulate(estd1$formation,
                  coef = estd1$coef.form.crude,
                  basis = estd1$newnetwork,
                  control = control.simulate.formula(MCMC.burnin = 2e5),
                  dynamic = FALSE)
  sim <- networkDynamic::as.networkDynamic(sim)
  sim <- networkDynamic::activate.vertices(sim, onset = 0, terminus = Inf)
  sim <- networkDynamic::activate.edges(sim, onset = 0, terminus = Inf)

  sim %n% "net.obs.period" <- list(observations = list(c(0,1)),
                                   mode = "discrete",
                                   time.increment =  1,
                                   time.unit = "step")

  for(i in 1:5) {
    sim <- suppressWarnings(simulate(estd1$formation,
                                     basis = sim,
                                     time.slices = 1,
                                     time.start = i,
                                     time.offset = 0,
                                     control = list(MCMC.prop.args = list(discordance_fraction = 0)),
                                     coef = c(estd1$coef.form),
                                     dynamic = TRUE))
  }
  expect_identical(as.data.frame(sim), as.data.frame(mod$network$sim1[[1]]))
})

test_that("netsim starts with the initial numbers requested when one node is eligible", {
  set.seed(1)
  start <- function(nw, param, init, type) {
    est <- netest(nw, formation = ~edges, target.stats = 10, verbose = FALSE,
                  coef.diss = dissolution_coefs(~offset(edges), duration = 10))
    control <- control.net(type = type, nsteps = 2, nsims = 5, verbose = FALSE)
    x <- netsim(est, param, init, control)
    lapply(x$epi[names(init)], function(epi) unique(as.numeric(epi[1, ])))
  }

  # One node left to be recovered
  init <- init.net(i.num = 24, r.num = 1)
  param <- param.net(inf.prob = 0.2, rec.rate = 0.1)
  expect_equal(start(network_initialize(n = 25), param, init, "SIR"), unclass(init))

  # One node in group 2
  nw <- set_vertex_attribute(network_initialize(n = 26), "group", rep(1:2, c(25, 1)))
  param <- param.net(inf.prob = 0.2, inf.prob.g2 = 0.1)
  init <- init.net(i.num = 0, i.num.g2 = 1)
  expect_equal(start(nw, param, init, "SI"), unclass(init))

  # One node left to be recovered in group 2
  nw <- set_vertex_attribute(network_initialize(n = 28), "group", rep(1:2, c(25, 3)))
  param <- param.net(inf.prob = 0.2, inf.prob.g2 = 0.1, rec.rate = 0.1, rec.rate.g2 = 0.1)
  init <- init.net(i.num = 0, r.num = 0, i.num.g2 = 2, r.num.g2 = 1)
  expect_equal(start(nw, param, init, "SIR"), unclass(init))
})

test_that("netsim starts from status.vector or the network status without the initial numbers", {
  group <- rep(1:2, c(30, 20))
  status <- rep(c("i", "r", "s", "i", "r", "s"), c(5, 3, 22, 2, 4, 14))
  diss <- dissolution_coefs(~offset(edges), duration = 10)

  for (groups in 1:2) {
    for (type in c("SI", "SIR")) {
      st <- if (type == "SIR") status else ifelse(status == "r", "s", status)
      states <- if (type == "SIR") c("s", "i", "r") else c("s", "i")
      nw <- network_initialize(n = 50)
      if (groups == 1) {
        param <- param.net(inf.prob = 0.2, rec.rate = 0.1)
        expected <- vapply(states, function(x) sum(st == x), 0)
        names(expected) <- paste0(states, ".num")
      } else {
        nw <- set_vertex_attribute(nw, "group", group)
        param <- param.net(inf.prob = 0.2, inf.prob.g2 = 0.1, rec.rate = 0.1, rec.rate.g2 = 0.1)
        expected <- c(vapply(states, function(x) sum(st == x & group == 1), 0),
                      vapply(states, function(x) sum(st == x & group == 2), 0))
        names(expected) <- c(paste0(states, ".num"), paste0(states, ".num.g2"))
      }
      nw_status <- set_vertex_attribute(nw, "status", st)

      set.seed(1)
      ests <- list(
        vector = netest(nw, ~edges, 15, diss, verbose = FALSE),
        network = netest(nw_status, ~edges, 15, diss, verbose = FALSE),
        formation = netest(nw_status, ~edges + nodematch("status"), c(15, 9), diss, verbose = FALSE)
      )
      for (from in names(ests)) {
        init <- if (from == "vector") init.net(status.vector = st) else init.net()
        for (tergmLite in c(FALSE, TRUE)) {
          control <- control.net(type = type, nsteps = 2, nsims = 1, tergmLite = tergmLite,
                                 resimulate.network = TRUE, verbose = FALSE)
          x <- netsim(ests[[from]], param, init, control)
          expect_equal(vapply(x$epi[names(expected)], function(epi) epi[1, 1], 0), expected,
                       info = paste(groups, "group", type, from, "tergmLite", tergmLite))
        }
      }
    }
  }
})

test_that("infTime.vector is ignored if the network status infects other nodes (#1185)", {
  st <- rep(c("i", "s", "r"), c(20, 60, 20))
  nw <- set_vertex_attribute(network_initialize(n = 100), "status", st)
  est <- netest(nw, formation = ~edges, target.stats = 40, verbose = FALSE,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0))
  control <- control.net(type = "SIR", nsteps = 1, nsims = 1, verbose = FALSE, save.run = TRUE)
  param <- param.net(inf.prob = 0.5, rec.rate = 0.9)
  inf_time <- function(status) {
    init <- init.net(status.vector = status, infTime.vector = ifelse(status == "i", -50, NA))
    netsim(est, param, init, control)$run[[1]]$attr$infTime
  }

  expect_warning(out <- inf_time(rev(st)), "status.vector .* and ignoring infTime.vector")
  # the times are drawn as if no vector had been given
  expect_equal(!is.na(out), st == "i")
  expect_true(all(out[st == "i"] > -50))

  expect_no_warning(out <- inf_time(st))
  expect_equal(out, ifelse(st == "i", -50, NA))

  # same infected nodes, but others are susceptible and recovered
  expect_warning(out <- inf_time(rep(c("i", "r", "s"), c(20, 60, 20))), "network status attribute$")
  expect_equal(out, ifelse(st == "i", -50, NA))
})

test_that("nodes infected at the start have an infTime of 1 or earlier (#1178)", {
  set.seed(1178)
  est <- netest(network_initialize(n = 200), formation = ~edges, target.stats = 50,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0), verbose = FALSE)
  inf_time <- function(type, ...) {
    control <- control.net(type = type, nsteps = 1, nsims = 1, verbose = FALSE, save.run = TRUE)
    sim <- netsim(est, param.net(inf.prob = 0, ...), init.net(i.num = 200, r.num = 0), control)
    sim$run[[1]]$attr$infTime
  }

  # at a rate of 0.5 about half of the nodes are infected at step 1
  expect_equal(max(inf_time("SIS", rec.rate = 0.5)), 1)
  expect_equal(max(inf_time("SIR", rec.rate = 0.5)), 1)
  vital <- list(a.rate = 0, ds.rate = 0, di.rate = 0.5)
  expect_equal(max(do.call(inf_time, c("SI", vital))), 1)
  expect_equal(max(do.call(inf_time, c("SIS", vital, rec.rate = 0.1))), 1)
})

test_that("initial infection times use the rates of each group (#1186)", {
  set.seed(1186)
  nw <- set_vertex_attribute(network_initialize(n = 400), "group", rep(1:2, each = 200))
  est <- netest(nw, formation = ~edges, target.stats = 100, verbose = FALSE,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0))
  init <- init.net(i.num = 200, i.num.g2 = 200, r.num = 0, r.num.g2 = 0)
  # infection times of the nodes in each group, all of them infected at step 1
  inf_time <- function(type, ..., nsteps = 1, group = rep(1:2, each = 200)) {
    param <- param.net(inf.prob = 0, inf.prob.g2 = 0, ...)
    control <- control.net(type = type, nsteps = nsteps, nsims = 1, skip.check = FALSE,
                           verbose = FALSE)
    dat <- EpiModel:::create_dat_object(param, init, control)
    dat <- EpiModel:::init_nets(dat, est)
    dat <- set_attr(dat, "group", group)
    split(get_attr(init_status.net(dat), "infTime"), rep(1:2, each = 200))
  }

  # a rate of 1 puts every infection at step 1, a rate of 0.05 spreads them out
  for (type in c("SIS", "SIR")) {
    x <- inf_time(type, rec.rate = 1, rec.rate.g2 = 0.05)
    expect_true(all(x[[1]] == 1))
    expect_lt(mean(x[[2]]), -10)
    x <- inf_time(type, rec.rate = 0.05, rec.rate.g2 = 1)
    expect_lt(mean(x[[1]]), -10)
    expect_true(all(x[[2]] == 1))
  }
  x <- inf_time("SI", a.rate = 0, a.rate.g2 = 0, ds.rate = 0, ds.rate.g2 = 0,
                di.rate = 1, di.rate.g2 = 0.05)
  expect_true(all(x[[1]] == 1))
  expect_lt(mean(x[[2]]), -10)

  # the labels of a factor count, not its codes
  x <- inf_time("SIS", rec.rate = 1, rec.rate.g2 = 0.05,
                group = factor(rep(1:2, each = 200), levels = 2:1))
  expect_true(all(x[[1]] == 1))
  expect_lt(mean(x[[2]]), -10)

  # a group that never leaves infection has a uniform draw over the steps
  x <- inf_time("SIS", rec.rate = 1, rec.rate.g2 = 0, nsteps = 10)
  expect_true(all(x[[1]] == 1))
  expect_setequal(x[[2]], -8:1)
})

test_that("one-group parameters still run on networks with a group attribute (#1186)", {
  status <- rep(c("i", "s"), 15)
  run <- function(group, skip.check) {
    nw <- set_vertex_attribute(network_initialize(n = 30), "group", group)
    est <- netest(nw, formation = ~edges, target.stats = 10, verbose = FALSE,
                  coef.diss = dissolution_coefs(~offset(edges), 10, 0))
    control <- control.net(type = "SIS", nsteps = 3, nsims = 1, skip.check = skip.check,
                           verbose = FALSE)
    netsim(est, param.net(inf.prob = 0.5, rec.rate = 0.1), init.net(status.vector = status), control)
  }
  expect_s3_class(run(rep(1:3, 10), skip.check = FALSE), "netsim")
  expect_s3_class(run(rep(1:2, each = 15), skip.check = TRUE), "netsim")
})

test_that("netsim names the initial number that is missing when the checks do not run", {
  nw <- set_vertex_attribute(network_initialize(n = 20), "group", rep(1:2, each = 10))
  est <- netest(nw, formation = ~edges, target.stats = 5, verbose = FALSE,
                coef.diss = dissolution_coefs(~offset(edges), duration = 10))
  param <- param.net(inf.prob = 0.2, inf.prob.g2 = 0.1, rec.rate = 0.1, rec.rate.g2 = 0.1)
  init <- list(i.num = 1, i.num.g2 = 1, r.num = 1, r.num.g2 = 1)
  sir <- control.net(type = "SIR", nsteps = 2, nsims = 1, skip.check = TRUE, verbose = FALSE)
  custom <- control.net(type = NULL, nsteps = 2, nsims = 1, verbose = FALSE)

  for (num in names(init)) {
    init_missing <- do.call(init.net, init[names(init) != num])
    expect_error(netsim(est, param, init_missing, sir), paste0("`", num, "`"))
    if (num %in% c("i.num", "i.num.g2")) {
      expect_error(netsim(est, param, init_missing, custom), paste0("`", num, "`"))
    }
  }
})

test_that("non-nested EDA works in netsim", {
  skip_on_cran()
  nw <- network.initialize(10, directed = FALSE)
  nw %v% "race" <- rep(1:2, length.out = 10)
  nw %v% "age" <- rep(1:5, length.out = 10)
  dc <- dissolution_coefs(~offset(edges) + offset(nodematch("age")), c(3, 7))
  est <- netest(nw, formation = ~edges + nodematch("race"), target.stats = c(10, 5),
                coef.diss = dc, nested.edapprox = FALSE)
  dxs <- netdx(est, nsteps = 2, nsims = 2, dynamic = FALSE, verbose = FALSE)
  dxd <- netdx(est, nsteps = 2, nsims = 2, dynamic = TRUE, verbose = FALSE)
  param <- param.net(inf.prob = 0.3, act.rate = 0.5)
  init <- init.net(i.num = 10)
  control <- control.net(type = "SI", nsims = 1, nsteps = 5, verbose = FALSE)
  sim <- netsim(est, param, init, control)

  dc <- dissolution_coefs(~offset(edges) + offset(nodematch("age")), c(1, 1))
  est <- netest(nw, formation = ~edges + nodematch("race"), target.stats = c(10, 5),
                coef.diss = dc, nested.edapprox = FALSE)
  dxs <- netdx(est, nsteps = 2, nsims = 2, dynamic = FALSE, verbose = FALSE)
  sim <- netsim(est, param, init, control)
  expect_is(sim, "netsim")
})

test_that("netsim diss.stats", {
  skip_on_cran()
  nw <- network_initialize(n = 100)
  formation <- ~edges
  target.stats <- 50
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), duration = 10)
  est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)

  # Epidemic model
  param <- param.net(inf.prob = 0.3)
  init <- init.net(i.num = 10)
  control <- control.net(type = "SI", nsteps = 5, nsims = 2, verbose = FALSE)
  mod <- netsim(est, param, init, control)

  capture_output(
    print(mod)
  )
  expect_output(print(mod), "Duration Statistics.*Sim Mean")
  expect_output(print(mod), "Dissolution Statistics.*Sim Mean")
  expect_error(expect_output(print(mod), "Not available when:"))
  expect_equal(length(mod[["diss.stats"]]), 2)

  mod2 <- merge(mod, mod)
  expect_output(print(mod2), "Duration Statistics.*Sim Mean")
  expect_output(print(mod2), "Dissolution Statistics.*Sim Mean")
  expect_error(expect_output(print(mod2), "Not available when:"))
  expect_equal(length(mod2[["diss.stats"]]), 4)

  mod3 <- merge(mod, mod, keep.diss.stats = FALSE)
  expect_output(print(mod3), "Duration and Dissolution Statistics")
  expect_output(print(mod3), "Not available when:")
  expect_true(is.null(mod3[["diss.stats"]]))
})

test_that("save.other sim naming", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  est <- netest(nw, formation = ~edges,
                target.stats = c(25),
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)
  param <- param.net(inf.prob = 0.3, act.rate = 0.5)
  init <- init.net(i.num = 10)
  control <- control.net(type = "SI", nsims = 2, nsteps = 5, verbose = FALSE,
                         save.other = c("nw"), resimulate.network = TRUE)
  mod <- netsim(est, param, init, control)
  expect_equal(names(mod[["nw"]]), paste0("sim", 1:2))
  mod2 <- merge(mod, mod)
  expect_equal(names(mod2[["nw"]]), paste0("sim", 1:4))
  mod3 <- get_sims(mod2, c(1,3,4))
  expect_equal(names(mod3[["nw"]]), paste0("sim", 1:3))
  mod4 <- merge(mod, mod, keep.other = FALSE)
  expect_equal(names(mod4[["nw"]]), NULL)
})

test_that("saveout.net preserves NULL list elements across sims", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  est <- netest(nw, formation = ~edges,
                target.stats = c(25),
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)
  param <- param.net(inf.prob = 0.3, act.rate = 0.5)
  init <- init.net(i.num = 10)
  control <- control.net(type = "SI", nsims = 3, nsteps = 5, verbose = FALSE,
                         save.network = FALSE)
  mod <- netsim(est, param, init, control)

  # attr.history and raw.records are NULL per-sim in base models;
  # verify they are preserved as NULL entries rather than dropped
  expect_equal(length(mod$attr.history), 3)
  expect_equal(length(mod$raw.records), 3)
  for (s in 1:3) {
    expect_true(is.null(mod$attr.history[[s]]))
    expect_true(is.null(mod$raw.records[[s]]))
  }
})

test_that("an epi tracker recorded in only some simulations is NA in the others (#1177)", {
  set.seed(1177)
  est <- netest(network_initialize(n = 20), formation = ~edges, target.stats = 10,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0), verbose = FALSE)
  # `x` is recorded from step 3 in the simulations of `sims`
  sim_with <- function(sims, nsims = 4) {
    s <- 0
    record <- function(dat, at) {
      if (at == 2) s <<- s + 1
      if (at >= 3 && s %in% sims) dat <- set_epi(dat, "x", s * at)
      set_epi(dat, "y", s)
    }
    control <- control.net(type = NULL, nsteps = 4, nsims = nsims, verbose = FALSE,
                           infection.FUN = infection.net, record.FUN = record)
    netsim(est, param.net(inf.prob = 0.3), init.net(i.num = 5), control)
  }

  # recorded in the first simulation, not the first, only the last, with a gap
  for (sims in list(1, 2:3, 4, c(1, 3))) {
    sim <- sim_with(sims)
    expect_named(sim$epi$x, paste0("sim", 1:4))
    expected <- vapply(1:4, function(s) {
      if (s %in% sims) c(NA, NA, 3 * s, 4 * s) else rep(NA_real_, 4)
    }, numeric(4))
    expect_equal(unname(as.matrix(sim$epi$x)), expected, info = toString(sims))
    expect_equal(unlist(sim$epi$y[4, ], use.names = FALSE), 1:4)
  }

  # the output works with the usual methods
  df <- as.data.frame(sim)
  expect_equal(df$x[df$time == 4], c(4, NA, 12, NA))
  expect_equal(as.data.frame(sim, out = "mean")$x[4], 8)
  expect_true(all(is.na(as.data.frame(get_sims(sim, 2))$x)))
  expect_output(print(summary(sim, at = 4)), "x")
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(sim, y = "x"))
})

test_that("an epi tracker not recorded again after a restart keeps one row per step (#1177)", {
  set.seed(1177)
  est <- netest(network_initialize(n = 20), formation = ~edges, target.stats = 10,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0), verbose = FALSE)
  param <- param.net(inf.prob = 0.3)
  init <- init.net(i.num = 5)
  # `x` is recorded at every step in the simulations of `sims`
  run <- function(x, sims, nsteps, start = 1, nsims = 3) {
    s <- 0
    record <- function(dat, at) {
      if (at == max(start, 2)) s <<- s + 1
      if (s %in% sims) dat <- set_epi(dat, "x", at)
      dat
    }
    control <- control.net(type = NULL, start = start, nsteps = nsteps, nsims = nsims,
                           verbose = FALSE, save.run = TRUE,
                           infection.FUN = infection.net, record.FUN = record)
    netsim(x, param, init, control)
  }

  first <- run(est, 1, nsteps = 4, nsims = 1)
  for (sims in list(1, 2:3, integer(0))) {
    sim <- run(first, sims, nsteps = 7, start = 5)
    expected <- vapply(1:3, function(s) {
      c(NA, 2:4, if (s %in% sims) 5:7 else rep(NA, 3))
    }, numeric(7))
    expect_equal(unname(as.matrix(sim$epi$x)), expected, info = toString(sims))
    expect_equal(as.data.frame(sim)$x, as.vector(expected))
  }
})

test_that("name_saveout_elts unit", {
  skip_on_cran()
  simnames <- paste0("sim", 1:4)
  elt_name <- "this_elt"

  elt <- rep(list(sample(10)), 4)
  named_elt <- expect_silent(name_saveout_elts(elt, elt_name, simnames))
  expect_equal(names(named_elt), simnames)

  # wrong size produces a warning
  elt <- rep(list(sample(10)), 2)
  named_elt <- expect_warning(name_saveout_elts(elt, elt_name, simnames))
  expect_null(names(named_elt))
  expect_equal(elt, named_elt)

  # empty element returns silently
  elt <- NULL
  named_elt <- expect_silent(name_saveout_elts(elt, elt_name, simnames))
  expect_null(names(named_elt))
  expect_equal(elt, named_elt)
})

test_that("edges correction behaves as expected", {
  skip_on_cran()
  nw <- network_initialize(n = 500)

  est <- netest(nw, formation = ~edges + degree(1),
                target.stats = c(250, 100),
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)

  param_g1 <- param.net(inf.prob = 0.4, act.rate = 1,
                        a.rate = 0.03, ds.rate = 0.03, di.rate = 0.03)

  param_g2 <- param.net(inf.prob = 0.4, act.rate = 1, inf.prob.g2 = 0.4,
                        a.rate = 0.03, ds.rate = 0.03, di.rate = 0.03,
                        a.rate.g2 = 0.03, ds.rate.g2 = 0.03, di.rate.g2 = 0.03)

  nsims <- 2

  init_g1 <- init.net(i.num = 100)
  init_g2 <- init.net(i.num = 100, i.num.g2 = 100)
  for (tergmLite in list(FALSE, TRUE)) {
    for (resimulate.network in unique(c(tergmLite, TRUE))) {
      for (ngroups in list(1,2)) {
        if (ngroups == 1) {
          est$newnetwork <- delete.vertex.attribute(est$newnetwork, "group")
          param <- param_g1
          init <- init_g1
        } else {
          est$newnetwork %v% "group" <- rep(c(1,2), length.out = network.size(est$newnetwork))
          param <- param_g2
          init <- init_g2
        }

        nsteps <- 5
        control <- control.net(type = "SI", nsteps = nsteps, nsims = nsims, ncores = 1,
                               resimulate.network = resimulate.network,
                               tergmLite = tergmLite,
                               verbose = FALSE,
                               save.network = TRUE,
                               save.run = TRUE,
                               save.other = c())
        sim <- netsim(est, param, init, control)

        for (simno in seq_len(nsims)) {
          if (ngroups == 1) {
            expect_equal(est$coef.form[1] + log(network.size(nw)),
                         sim$coef.form[[simno]][[1]][1] + log(sim$run[[simno]]$num),
                         tolerance = 1e-6)
          } else {
            n1.old <- sum(est$newnetwork %v% "group" == 1)
            n2.old <- sum(est$newnetwork %v% "group" == 2)
            n1.new <- sim$run[[simno]]$num
            n2.new <- sim$run[[simno]]$num.g2

            expect_equal(est$coef.form[1] + log(2*n1.old*n2.old/(n1.old+n2.old)),
                         sim$coef.form[[simno]][[1]][1] + log(2*n1.new*n2.new/(n1.new+n2.new)),
                         tolerance = 1e-6)
          }
        }

        if (tergmLite == FALSE) {
          control$start <- nsteps + 1
          nsteps <- 9
          control$nsteps <- nsteps
          sim2 <- netsim(get_sims(sim, sims = 1), param, init, control)

          for (simno in seq_len(nsims)) {
            if (ngroups == 1) {
              expect_equal(est$coef.form[1] + log(network.size(nw)),
                           sim2$coef.form[[simno]][[1]][1] + log(sim2$run[[simno]]$num),
                           tolerance = 1e-6)
            } else {
              n1.old <- sum(est$newnetwork %v% "group" == 1)
              n2.old <- sum(est$newnetwork %v% "group" == 2)
              n1.new <- sim2$run[[simno]]$num
              n2.new <- sim2$run[[simno]]$num.g2

              expect_equal(est$coef.form[1] + log(2*n1.old*n2.old/(n1.old+n2.old)),
                           sim2$coef.form[[simno]][[1]][1] + log(2*n1.new*n2.new/(n1.new+n2.new)),
                           tolerance = 1e-6)
            }
          }
        }
      }
    }
  }
})

test_that("networkDynamics produced by netsim match those produced by simulate when they should", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  est <- netest(nw, formation = ~edges,
                target.stats = c(25),
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)
  param <- param.net(inf.prob = 0, act.rate = 0, rec.rate = 0)
  init <- init.net(i.num = 0, r.num = 0)
  control <- control.net(type = "SIR", nsims = 1, nsteps = 5, verbose = FALSE,
                         save.network = TRUE, resimulate.network = TRUE,
                         save.diss.stats = FALSE,
                         save.run = TRUE,
                         save.other = c(),
                         save.transmat = FALSE)
  set.seed(0)
  mod <- netsim(est, param, init, control)
  control$start <- 6
  control$nsteps <- 11
  mod2 <- netsim(mod, param, init, control)

  # compare to manually produced networkDynamic
  set.seed(0)
  sim <- simulate(est$formation,
                  coef = est$coef.form.crude,
                  basis = est$newnetwork,
                  control = control.simulate.formula(MCMC.burnin = 2e5),
                  dynamic = FALSE)
  sim <- networkDynamic::as.networkDynamic(sim)
  sim <- networkDynamic::activate.vertices(sim, onset = 0, terminus = Inf)
  sim <- networkDynamic::activate.edges(sim, onset = 0, terminus = Inf)

  sim %n% "net.obs.period" <- list(observations = list(c(0,1)),
                                   mode = "discrete",
                                   time.increment =  1,
                                   time.unit = "step")

  for(i in 1:5) {
    sim <- suppressWarnings(simulate(~Form(est$formation) + Persist(est$coef.diss$dissolution),
                                     basis = sim,
                                     time.slices = 1,
                                     time.start = i,
                                     time.offset = 0,
                                     coef = c(est$coef.form, est$coef.diss$coef.crude),
                                     dynamic = TRUE))
  }
  expect_identical(as.data.frame(sim), as.data.frame(mod$network$sim1[[1]]))

  for(i in 6:11) {
    sim <- suppressWarnings(simulate(~Form(est$formation) + Persist(est$coef.diss$dissolution),
                                     basis = sim,
                                     time.slices = 1,
                                     time.start = i,
                                     time.offset = 0,
                                     coef = c(est$coef.form, est$coef.diss$coef.crude),
                                     dynamic = TRUE))
  }
  expect_identical(as.data.frame(sim), as.data.frame(mod2$network$sim1[[1]]))
})

test_that("networkLites produced by netsim match those produced by simulate when they should", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  est <- netest(nw, formation = ~edges,
                target.stats = c(25),
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)
  param <- param.net(inf.prob = 0, act.rate = 0, rec.rate = 0)
  init <- init.net(i.num = 0, r.num = 0)
  control <- control.net(type = "SIR", nsims = 1, nsteps = 5, verbose = FALSE,
                         save.network = TRUE, resimulate.network = TRUE,
                         tergmLite = TRUE,
                         save.run = TRUE,
                         save.other = c(),
                         tergmLite.track.duration = TRUE, save.transmat = FALSE)
  est <- trim_netest(est)
  set.seed(0)
  mod <- netsim(est, param, init, control)
  control$start <- 6
  control$nsteps <- 11
  mod2 <- netsim(mod, param, init, control)

  # compare to manually produced networkDynamic
  set.seed(0)
  sim <- simulate(est$formation,
                  coef = est$coef.form.crude,
                  basis = est$newnetwork,
                  control = control.simulate.formula(MCMC.burnin = 2e5),
                  dynamic = FALSE)

  sim %n% "time" <- 0L
  sim %n% "lasttoggle" <- cbind(as.edgelist(sim), 0L)

  for(i in 1:5) {
    sim <- suppressWarnings(simulate(~Form(est$formation) + Persist(est$coef.diss$dissolution),
                                     basis = sim,
                                     time.slices = 1,
                                     time.start = i - 1,
                                     time.offset = 1,
                                     output = "final",
                                     coef = c(est$coef.form, est$coef.diss$coef.crude),
                                     dynamic = TRUE))
  }
  expect_equal(as.edgelist(sim), as.edgelist(mod$network$sim1[[1]]), check.attributes = FALSE)
  expect_equal(sim %n% "lasttoggle", mod$network$sim1[[1]] %n% "lasttoggle")

  for(i in 6:11) {
    sim <- suppressWarnings(simulate(~Form(est$formation) + Persist(est$coef.diss$dissolution),
                                     basis = sim,
                                     time.slices = 1,
                                     time.start = i - 1,
                                     time.offset = 1,
                                     output = "final",
                                     coef = c(est$coef.form, est$coef.diss$coef.crude),
                                     dynamic = TRUE))
  }
  expect_equal(as.edgelist(sim), as.edgelist(mod2$network$sim1[[1]]), check.attributes = FALSE)
  expect_equal(sim %n% "lasttoggle", mod2$network$sim1[[1]] %n% "lasttoggle")
})

context("Netsim Checkpoint")

test_that("netsim with checkpoint", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  est <- netest(
    nw,
    formation = ~edges,
    target.stats = 24,
    coef.diss = dissolution_coefs(~ offset(edges), 10, 0),
    verbose = FALSE
  )

  param <- param.net(inf.prob = 0.3, act.rate = 0.5)
  init <- init.net(i.num = 10)
  control <- control.net(
    type = "SI", nsims = 3, nsteps = 10, ncores = 2, verbose = FALSE,
    .checkpoint.dir = "cp", .checkpoint.steps = 3, .checkpoint.keep = TRUE
  )

  mod <- netsim(est, param, init, control)

  # check that the "checkpoint dir" contains 3 files (.checkpoint.keep = TRUE)
  expect_length(list.files("cp"), 3)

  control <- control.net(
    type = "SI", nsims = 3, nsteps = 10, ncores = 2, verbose = FALSE,
    .checkpoint.dir = "cp", .checkpoint.steps = 3, .checkpoint.keep = FALSE
  )

  mod <- netsim(est, param, init, control)
  # check that the "checkpoint dir" has been removed (.checkpoint.keep = FALSE)
  expect_false(dir.exists("cp"))

  control <- control.net(
    type = "SI", nsims = 1, nsteps = 5, ncores = 1, verbose = FALSE,
    .checkpoint.dir = "cp", .checkpoint.steps = -3
  )
  mod <- netsim(est, param, init, control)

  # .checkpoint.steps cannot be negative, thus the ".checkpointed" flag is
  # set to FALSE
  expect_false(mod$control[[".checkpointed"]])
})

test_that("netsim removes only its own files from the checkpoint dir", {
  ckpt_dir <- tempfile("cp")
  dir.create(ckpt_dir)
  on.exit(unlink(ckpt_dir, recursive = TRUE))
  writeLines("x", file.path(ckpt_dir, "analysis.R"))

  param <- param.net(inf.prob = 0.3, act.rate = 0.5)
  init <- init.net(i.num = 10)
  control <- control.net(
    type = "SI", nsims = 2, nsteps = 5, ncores = 1, verbose = FALSE,
    .checkpoint.dir = ckpt_dir, .checkpoint.steps = 2
  )
  mod <- suppressMessages(netsim(est, param, init, control))

  expect_s3_class(mod, "netsim")
  expect_identical(list.files(ckpt_dir), "analysis.R")
})

context("Netsim End Horizon")

test_that("netsim with checkpoint", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  est <- netest(
    nw,
    formation = ~edges,
    target.stats = 24,
    coef.diss = dissolution_coefs(~ offset(edges), 10, 0),
    verbose = FALSE
  )

  param <- param.net(inf.prob = 0.3, act.rate = 0.5)
  init <- init.net(i.num = 10)

  end_horizon <- list(at = 5, modules = c("resim_nets.FUN", "recovery.FUN"))

  control <- control.net(
    type = "SI", nsims = 1, nsteps = 10, ncores = 1, verbose = FALSE,
    end.horizon = end_horizon
  )

  netsim(est, param, init, control)

  end_horizon_err_at <- list(at = 0, modules = "resim_nets.FUN")
  control$end.horizon <- end_horizon_err_at
  expect_error(netsim(est, param, init, control))

  end_horizon_err_at <- list(at = "a", modules = "resim_nets.FUN")
  control$end.horizon <- end_horizon_err_at
  expect_error(netsim(est, param, init, control))

  end_horizon_err_mod <- list(at = "a", modules = "not_there.FUN")
  control$end.horizon <- end_horizon_err_mod
  expect_error(netsim(est, param, init, control))

  # test for actual removal of 2 modules at once
  #   - summary module (nwstats will stop being produced)
  #   - infection module (prevalence will stay constant; see notes)
  end_horizon <- list(at = 5, modules = c("summary_nets.FUN", "infection.FUN"))
  control <- control.net(
    type = "SI", nsims = 1, nsteps = 20, ncores = 1, resimulate.network = TRUE,
    verbose = FALSE, end.horizon = end_horizon
  )
  sim <- netsim(est, param, init, control)
  # the steps after the summary module is removed are recorded as `NA`
  nws <- get_nwstats(sim)
  expect_equal(nrow(nws), 20)
  expect_false(anyNA(nws$edges[1:4]))
  expect_true(all(is.na(nws$edges[5:20])))

  # SI module without arrival or departure
  # prevalence stays constant if the infection module is disabled
  expect_length(unique(sim$epi$i.num[5:20, 1]), 1)
})

context("Network Models with Formation Offsets")

test_that("netsim works with standard offset models", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  nw <- set_vertex_attribute(nw, "race", rbinom(50, 1, 0.5))
  est <- netest(nw, formation = ~edges + offset(nodematch("race")),
                target.stats = 25, coef.form = -Inf,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)
  param <- param.net(inf.prob = 0.3, act.rate = 0.5)
  init <- init.net(i.num = 10)
  control <- control.net(type = "SI", nsims = 2, nsteps = 5, verbose = FALSE)
  mod <- netsim(est, param, init, control)
  expect_is(mod, "netsim")
  plot(mod)
  plot(mod, type = "formation")
  plot(mod, type = "network")
  test_net(mod)
})

test_that("netsim works with faux offset models", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  nw <- set_vertex_attribute(nw, "race", rbinom(50, 1, 0.5))
  est <- netest(nw, formation = ~edges + nodematch("race"),
                target.stats = c(25, 0),
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)
  param <- param.net(inf.prob = 0.3, act.rate = 0.5)
  init <- init.net(i.num = 10)
  control <- control.net(type = "SI", nsims = 2, nsteps = 5, verbose = FALSE)
  mod <- netsim(est, param, init, control)
  expect_is(mod, "netsim")
  plot(mod)
  plot(mod, type = "formation")
  plot(mod, type = "network")
  test_net(mod)
})

context("Time-Varying Network Parameters")

test_that("parameters by duration of infection for one-group models", {
  skip_on_cran()
  nw <- network_initialize(n = 100)
  formation <- ~edges
  target.stats <- 50
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), duration  = 20)

  est1 <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)

  durs <- c(10, Inf)
  inf.probs <- by_infection_duration(c(0.25, 0.02), durations = durs)
  act.rates <- by_infection_duration(c(0.5, 2), durations = durs)
  rec.rates <- by_infection_duration(c(0, 1), durations = c(20, Inf))

  # Parameters, initial conditions, and controls for model
  param <- param.net(inf.prob = inf.probs, act.rate = act.rates,
                     rec.rate = rec.rates)
  init <- init.net(i.num = 50)
  control <- control.net(type = "SIS", nsteps = 10, nsims = 1,
                         tergmLite = FALSE, verbose = FALSE)
  mod <- netsim(est1, param, init, control)
  expect_is(mod, "netsim")
})


test_that("parameters by duration of infection for two-group models", {
  skip_on_cran()
  nw <- network_initialize(n = 100)
  nw <- set_vertex_attribute(nw, "group", rep(c(1, 2), each = 50))
  formation <- ~edges
  target.stats <- 50
  coef.diss <- dissolution_coefs(dissolution = ~offset(edges), duration  = 20)

  est1 <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)

  durs <- c(10, Inf)
  inf.probs <- by_infection_duration(c(0.25, 0.01), durations = durs)
  inf.probs.g2 <- inf.probs * 2
  act.rates <- by_infection_duration(c(1, 2), durations = durs)
  rec.rates <- by_infection_duration(c(0, 1), durations = c(20, Inf))
  rec.rates.g2 <- by_infection_duration(c(0, 1), durations = c(10, Inf))

  param <- param.net(inf.prob = inf.probs,
                     inf.prob.g2 = inf.probs.g2,
                     act.rate = act.rates,
                     rec.rate = rec.rates,
                     rec.rate.g2 = rec.rates.g2)
  init <- init.net(i.num = 10, i.num.g2 = 10,
                   r.num = 0, r.num.g2 = 0)
  control <- control.net(type = "SIR", nsteps = 10, nsims = 1,
                         tergmLite = FALSE, verbose = FALSE)

  mod <- netsim(est1, param, init, control)
  expect_is(mod, "netsim")
})
