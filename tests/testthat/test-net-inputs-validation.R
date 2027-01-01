context("net.inputs.R: deprecated argument guards")

# These argument names were removed in v2.6.1 (#992 / #989) and must keep
# producing hard errors so users with old scripts get a clear pointer to
# the current name. Not skipped on CRAN: the guards are cheap and the API
# contract is what they enforce.

test_that("param.net rejects the .m2 suffix", {
  expect_error(param.net(inf.prob = 0.3, inf.prob.m2 = 0.2),
               "\\.m2 suffix have been removed")
})

test_that("param.net rejects random.params", {
  # Removed in v2.7.0 (#1082). Without the guard the list falls through to
  # `...` and the model runs on the fixed values with no draws.
  expect_error(param.net(inf.prob = 0.3,
                         random.params = list(act.rate = function() 2)),
               "random.params argument has been removed")
  expect_error(param.net(inf.prob = 0.3, random.params = list()),
               "random.params argument has been removed")
})

test_that("init.net rejects the .m2 suffix", {
  expect_error(init.net(i.num = 10, i.num.m2 = 5),
               "\\.m2 suffix have been removed")
})

test_that("the .m2 guards match the suffix only, in every model class", {
  expect_s3_class(param.net(inf.prob = 0.3, area.km2 = 5), "param.net")
  expect_s3_class(init.net(i.num = 5, sim2 = 1), "init.net")
  expect_s3_class(param.icm(inf.prob = 0.3, area.km2 = 5), "param.icm")
  expect_s3_class(init.icm(s.num = 100, i.num = 5, sim2 = 1), "init.icm")
  expect_s3_class(param.dcm(inf.prob = 0.3, area.km2 = 5), "param.dcm")
  expect_s3_class(init.dcm(s.num = 100, i.num = 5, sim2 = 1), "init.dcm")

  expect_error(param.icm(inf.prob = 0.3, inf.prob.m2 = 0.2),
               "\\.m2 suffix have been removed")
  expect_error(init.icm(s.num = 100, i.num = 5, i.num.m2 = 5),
               "\\.m2 suffix have been removed")
  expect_error(param.dcm(inf.prob = 0.3, inf.prob.m2 = 0.2),
               "\\.m2 suffix have been removed")
  expect_error(init.dcm(s.num = 100, i.num = 5, i.num.m2 = 5),
               "\\.m2 suffix have been removed")
})

test_that("built-in models reject b.rate and trans.rate", {
  init_icm <- init.icm(s.num = 100, i.num = 5)
  control_icm <- control.icm(type = "SI", nsteps = 5, verbose = FALSE)
  init_dcm <- init.dcm(s.num = 100, i.num = 5)
  control_dcm <- control.dcm(type = "SI", nsteps = 5)
  renamed <- c(b.rate = "a.rate", trans.rate = "inf.prob")

  for (old in names(renamed)) {
    msg <- paste0("The ", old, " parameter has been removed. Use ",
                  renamed[[old]], " instead.")
    p <- list(inf.prob = 0.3, 0.01)
    names(p)[2] <- old
    expect_error(icm(do.call(param.icm, p), init_icm, control_icm),
                 msg, fixed = TRUE)
    expect_error(dcm(do.call(param.dcm, p), init_dcm, control_dcm),
                 msg, fixed = TRUE)
  }
})

test_that("control.net rejects births.FUN / deaths.FUN / depend", {
  noop <- function(dat, at) dat

  expect_error(control.net(type = "SI", nsteps = 5, births.FUN = noop),
               "births.FUN parameter has been removed")
  expect_error(control.net(type = "SI", nsteps = 5, deaths.FUN = noop),
               "deaths.FUN parameter has been removed")
  expect_error(control.net(type = "SI", nsteps = 5, depend = TRUE),
               "depend parameter has been removed")
})

context("net.inputs.R: constructor input validation")

test_that("update_params validates its inputs", {
  expect_error(update_params(list(inf.prob = 0.3), list(inf.prob = 0.5)),
               "x should be object of class param.net")
  expect_error(update_params(param.net(inf.prob = 0.3), c(inf.prob = 0.5)),
               "new.param.list should be object of class list")
})

test_that("update_params turns arrivals and departures on and off (#1202)", {
  closed <- param.net(inf.prob = 0)
  rates <- list(a.rate = 0, ds.rate = 0.5, di.rate = 0.5)
  expect_false(closed$vital)
  for (rate in c("a.rate", "ds.rate", "di.rate", "dr.rate")) {
    expect_true(update_params(closed, setNames(list(0.1), rate))$vital)
  }
  expect_false(update_params(closed, list(act.rate = 2, a.rate.new = 1))$vital)

  open <- update_params(closed, rates)
  ref <- do.call(param.net, c(list(inf.prob = 0), rates))
  expect_setequal(names(open), names(ref))
  expect_identical(open[names(ref)], ref[names(ref)])
  expect_true(update_params(open, list(act.rate = 2))$vital)
  # removing every rate
  expect_false(update_params(open, list(a.rate = NULL, ds.rate = NULL, di.rate = NULL))$vital)
  # a value set by the user stays, also when other parameters are updated later
  for (off in list(update_params(closed, c(rates, vital = FALSE)),
                   update_params(open, list(vital = FALSE)))) {
    expect_false(off$vital)
    expect_false(update_params(off, list(act.rate = 2, ds.rate = 0.1))$vital)
  }

  nw <- network_initialize(n = 50)
  est <- netest(nw, ~edges, 20, dissolution_coefs(~offset(edges), 10), verbose = FALSE)
  control <- control.net(type = "SI", nsteps = 5, nsims = 1, verbose = FALSE)
  run <- function(param) {
    set.seed(1)
    netsim(est, param, init.net(i.num = 5), control)$epi
  }
  epi <- run(open)
  expect_lt(epi$num$sim1[5], 50)
  expect_identical(epi, run(ref))
})

test_that("netsim sets the defaults of param.net() that are missing (#1211, #1212)", {
  nw <- network_initialize(n = 50)
  est <- netest(nw, ~edges, 20, dissolution_coefs(~offset(edges), 10), verbose = FALSE)
  run <- function(param, type = "SI", ...) {
    set.seed(1)
    control <- control.net(type = type, nsteps = 5, nsims = 1, verbose = FALSE, ...)
    sim <- netsim(est, param, init.net(i.num = 10), control)
    sim[c("param", "epi")]
  }
  as_table <- function(...) {
    values <- c(...)
    data.frame(param = names(values), value = as.character(values), type = "numeric")
  }
  expect_same_run <- function(param, ref, ...) {
    x <- run(param, ...)
    y <- run(ref, ...)
    expect_setequal(names(x$param), names(y$param))
    expect_identical(x$param[names(y$param)], y$param[names(y$param)])
    expect_identical(x$epi, y$epi)
  }

  # from a table, which keeps only its own parameters
  tables <- list(as_table(inf.prob = 0.5),
                 as_table(inf.prob = 0.5, act.rate = 2, inter.eff = 0.5),
                 as_table(inf.prob = 0.5, inter.eff = 0.5, inter.start = 3),
                 as_table(inf.prob = 0.5, a.rate = 0.1, ds.rate = 0.1, di.rate = 0.1))
  for (tbl in tables) {
    param <- param.net_from_table(tbl)
    expect_named(param, tbl$param)
    expect_same_run(param, param.net(data.frame.params = tbl))
  }
  expect_same_run(param.net_from_table(tables[[2]]), param.net(data.frame.params = tables[[2]]),
                  type = NULL, infection.FUN = infection.net)

  # with rates added to or removed from a table that has a value of `vital`
  closed <- param.net_to_table(param.net(inf.prob = 0.5))
  rates <- as_table(a.rate = 0.1, ds.rate = 0.1, di.rate = 0.1)
  open <- param.net_to_table(param.net(data.frame.params = rbind(closed, rates)))
  for (tbl in list(closed, rbind(closed, rates), open, open[!open$param %in% rates$param, ])) {
    expect_same_run(param.net_from_table(tbl), param.net(data.frame.params = tbl))
  }
  expect_identical(param.net_to_table(param.net_from_table(open)), open)

  # from update_params(), where a scenario can then change `inter.start`
  param <- update_params(param.net(inf.prob = 0.5), list(inter.eff = 1))
  expect_equal(param$inter.start, 1)
  expect_same_run(param, param.net(inf.prob = 0.5, inter.eff = 1))
  param$inter.start <- NULL
  expect_same_run(param, param.net(inf.prob = 0.5, inter.eff = 1))
  late <- list(inter.eff = 1, inter.start = 3)
  expect_same_run(update_params(param.net(inf.prob = 0.5), late), do.call(param.net, c(inf.prob = 0.5, late)))

  # the checks of param.net() still apply
  expect_error(run(param.net_from_table(as_table(inf.prob = 0.5, inf.prob.m2 = 0.5))),
               "\\.m2 suffix have been removed")

  # a value set by the user stays
  expect_false(run(update_params(param.net(inf.prob = 0.5, a.rate = 0.1, ds.rate = 0.1, di.rate = 0.1),
                                 list(vital = FALSE)))$param$vital)
})

test_that("init.net rejects conflicting initial-condition arguments", {
  expect_error(init.net(i.num = 10, status.vector = rep("s", 10)),
               "i.num OR status.vector")
  expect_error(init.net(status.vector = NULL, infTime.vector = c(1, 2, 3)),
               "infTime.vector may only be used if status.vector is used")
  expect_error(init.net(status.vector = c("s", "i", "s"),
                        infTime.vector = c(1, 2)),
               "Length of infTime.vector must match length of status.vector")
})

test_that("control.net rejects type with user modules", {
  noop <- function(dat, at) dat
  # User-supplied .FUN argument is detected as a user module; type must
  # be NULL.
  expect_error(control.net(type = "SI", nsteps = 5, custom.FUN = noop),
               "type.*null if any user")
})

test_that("control.net rejects multi-element epi.by", {
  expect_error(control.net(type = "SI", nsteps = 5,
                           epi.by = c("group", "race")),
               "epi.by currently limited to 1")
})

test_that("param.net warns on act.rate.g2", {
  expect_warning(param.net(inf.prob = 0.3, act.rate.g2 = 1),
                 "act.rate.g2.*only act.rate parameter will apply")
})

test_that("control.net warns and resets resimulate.network under tergmLite", {
  # tergmLite cannot hold a network fixed across steps, so the combination is
  # silently corrected. The warning is expected, and several test files trip
  # it; asserting it here is what makes those wrappers meaningful rather than
  # noise. Also covers the case where resimulate.network is simply left out.
  expect_warning(
    ctrl <- control.net(type = "SI", nsteps = 5, resimulate.network = FALSE,
                        tergmLite = TRUE, verbose = FALSE),
    "Because tergmLite = TRUE, resetting resimulate.network = TRUE"
  )
  expect_true(ctrl$resimulate.network)

  expect_warning(
    ctrl <- control.net(type = "SI", nsteps = 5, tergmLite = TRUE,
                        verbose = FALSE),
    "resetting resimulate.network"
  )
  expect_true(ctrl$resimulate.network)

  # No warning when the two settings already agree, or when tergmLite is off.
  expect_silent(ctrl <- control.net(type = "SI", nsteps = 5, tergmLite = TRUE,
                                    resimulate.network = TRUE, verbose = FALSE))
  expect_true(ctrl$resimulate.network)

  expect_silent(ctrl <- control.net(type = "SI", nsteps = 5, tergmLite = FALSE,
                                    resimulate.network = FALSE,
                                    verbose = FALSE))
  expect_false(ctrl$resimulate.network)
})

context("crosscheck.net: end-to-end netsim input validation")

# crosscheck.net runs from inside netsim(). These are end-to-end so they
# need a netest fit -- skip on CRAN.

build_small_est <- function(two_group = FALSE) {
  nw <- network_initialize(n = 20)
  if (two_group) {
    nw <- set_vertex_attribute(nw, "group", rep(1:2, each = 10))
  }
  netest(nw,
         formation = ~edges,
         target.stats = 5,
         coef.diss = dissolution_coefs(~offset(edges), 10, 0),
         verbose = FALSE)
}

ctrl_small <- function(type) {
  control.net(type = type, nsteps = 3, nsims = 1, verbose = FALSE)
}

test_that("netsim requires param/init/control objects of the right class", {
  skip_on_cran()
  est <- build_small_est()
  expect_error(netsim(est, list(inf.prob = 0.3), init.net(i.num = 5),
                      ctrl_small("SI")),
               "param must be an object of class param.net")
  expect_error(netsim(est, param.net(inf.prob = 0.3),
                      list(i.num = 5), ctrl_small("SI")),
               "init must be an object of class init.net")
})

test_that("crosscheck.net requires rec.rate for SIR/SIS", {
  skip_on_cran()
  est <- build_small_est()
  expect_error(netsim(est, param.net(inf.prob = 0.3),
                      init.net(i.num = 5, r.num = 0),
                      ctrl_small("SIR")),
               "Specify rec.rate in param.net")
  expect_error(netsim(est, param.net(inf.prob = 0.3),
                      init.net(i.num = 5),
                      ctrl_small("SIS")),
               "Specify rec.rate in param.net")
})

test_that("crosscheck.net rejects b.rate and trans.rate for built-in models", {
  skip_on_cran()
  est <- build_small_est()
  init <- init.net(i.num = 5)
  expect_error(netsim(est, param.net(inf.prob = 0.3, a.rate = 0.01,
                                     b.rate = 0.01),
                      init, ctrl_small("SI")),
               "The b.rate parameter has been removed. Use a.rate instead.",
               fixed = TRUE)
  expect_error(netsim(est, param.net(inf.prob = 0.3, trans.rate.g2 = 0.3),
                      init, ctrl_small("SI")),
               "The trans.rate.g2 parameter has been removed. Use inf.prob.g2 instead.",
               fixed = TRUE)

  # Extension models may use the names for parameters of their own
  control <- control.net(type = NULL, nsteps = 3, nsims = 1, verbose = FALSE,
                         infection.FUN = infection.net)
  sim <- netsim(est, param.net(inf.prob = 0.3, b.rate = 0.01), init, control)
  expect_s3_class(sim, "netsim")
})

test_that("crosscheck.net requires r.num for SIR", {
  skip_on_cran()
  est <- build_small_est()
  expect_error(netsim(est,
                      param.net(inf.prob = 0.3, rec.rate = 0.05),
                      init.net(i.num = 5),
                      ctrl_small("SIR")),
               "Specify r.num in init.net")
})

test_that("crosscheck.net validates status.vector length and values", {
  skip_on_cran()
  est <- build_small_est()
  # Length mismatch: network is size 20, status.vector is length 5.
  expect_error(netsim(est,
                      param.net(inf.prob = 0.3),
                      init.net(status.vector = rep("s", 5)),
                      ctrl_small("SI")),
               "status.vector is unequal to size")
  # Bad values for SI (only s, i are allowed).
  expect_error(netsim(est,
                      param.net(inf.prob = 0.3),
                      init.net(status.vector = c(rep("s", 19), "x")),
                      ctrl_small("SI")),
               "values other than .*s.* and .*i")
  # Bad values for SIR (s, i, r are allowed).
  expect_error(netsim(est,
                      param.net(inf.prob = 0.3, rec.rate = 0.05),
                      init.net(status.vector = c(rep("s", 19), "x")),
                      ctrl_small("SIR")),
               "values other than")
})

test_that("crosscheck.net stops on missing values in status.vector and infTime.vector (#1184)", {
  est <- build_small_est()
  st <- rep(c("i", "s"), c(5, 15))
  run <- function(type, ...) {
    netsim(est, param.net(inf.prob = 0.3, rec.rate = 0.05), init.net(...), ctrl_small(type))
  }

  for (type in c("SI", "SIS", "SIR")) {
    expect_error(run(type, status.vector = replace(st, 20, NA)),
                 "status.vector contains missing values")
  }
  expect_error(run("SI", status.vector = rep(NA, 20)), "status.vector contains missing values")

  # a time is needed for each infected node, and only for those
  inf_time <- ifelse(st == "i", -2, NA)
  expect_error(run("SI", status.vector = st, infTime.vector = replace(inf_time, 1, NA)),
               "infTime.vector contains missing values for infected nodes")
  expect_s3_class(run("SI", status.vector = st, infTime.vector = inf_time), "netsim")
})

test_that("crosscheck.net compares network status against i.num correctly", {
  skip_on_cran()

  # Built-in network statuses are the character codes "s", "i", and "r". The
  # infected count was taken with `status == 1`, which never matches a character
  # vector, so the count was always 0 and the override warning fired on every
  # model that set both a status attribute and i.num, matching or not.
  build_status_est <- function(n.inf, n = 20) {
    nw <- network_initialize(n = n)
    nw <- set_vertex_attribute(nw, "status",
                               rep(c("i", "s"), c(n.inf, n - n.inf)))
    netest(nw,
           formation = ~edges,
           target.stats = 5,
           coef.diss = dissolution_coefs(~offset(edges), 10, 0),
           verbose = FALSE)
  }

  msg <- "Overriding init infected settings"

  # Matching counts must not warn.
  est5 <- build_status_est(5)
  expect_no_warning(
    EpiModel:::crosscheck.net(est5, param.net(inf.prob = 0.3),
                              init.net(i.num = 5), ctrl_small("SI")),
    message = msg
  )

  # Mismatching counts must warn.
  expect_warning(
    EpiModel:::crosscheck.net(est5, param.net(inf.prob = 0.3),
                              init.net(i.num = 12), ctrl_small("SI")),
    msg
  )

  # A network with no infected nodes and a nonzero i.num is also a mismatch.
  est0 <- build_status_est(0)
  expect_warning(
    EpiModel:::crosscheck.net(est0, param.net(inf.prob = 0.3),
                              init.net(i.num = 5), ctrl_small("SI")),
    msg
  )

  # Two-group models compare the network total against i.num + i.num.g2.
  nw2 <- network_initialize(n = 20)
  nw2 <- set_vertex_attribute(nw2, "group", rep(1:2, each = 10))
  nw2 <- set_vertex_attribute(nw2, "status",
                              c(rep(c("i", "s"), c(3, 7)),
                                rep(c("i", "s"), c(2, 8))))
  est2g <- netest(nw2, formation = ~edges, target.stats = 5,
                  coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                  verbose = FALSE)
  expect_no_warning(
    EpiModel:::crosscheck.net(est2g,
                              param.net(inf.prob = 0.3, inf.prob.g2 = 0.2),
                              init.net(i.num = 3, i.num.g2 = 2),
                              ctrl_small("SI")),
    message = msg
  )
  expect_warning(
    EpiModel:::crosscheck.net(est2g,
                              param.net(inf.prob = 0.3, inf.prob.g2 = 0.2),
                              init.net(i.num = 6, i.num.g2 = 4),
                              ctrl_small("SI")),
    msg
  )
  # the same total, split differently between the groups (#1185)
  expect_warning(
    EpiModel:::crosscheck.net(est2g,
                              param.net(inf.prob = 0.3, inf.prob.g2 = 0.2),
                              init.net(i.num = 2, i.num.g2 = 3),
                              ctrl_small("SI")),
    msg
  )
})

test_that("crosscheck.net compares network status against r.num (#1185)", {
  st <- rep(c("i", "r", "s"), c(5, 4, 11))
  nw <- set_vertex_attribute(network_initialize(n = 20), "status", st)
  est <- netest(nw, formation = ~edges, target.stats = 5, verbose = FALSE,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0))
  check <- function(type, r.num, ...) {
    EpiModel:::crosscheck.net(est, param.net(inf.prob = 0.3, rec.rate = 0.05),
                              init.net(i.num = 5, r.num = r.num, ...), ctrl_small(type))
  }
  expect_warning(check("SIR", 0), "Overriding init recovered settings")
  expect_no_warning(check("SIR", 4))
  expect_warning(check("SIR", NA), "Overriding init recovered settings")
  # numbers that the model does not use are not compared
  expect_no_warning(check("SIS", 0))
  expect_no_warning(check("SIR", 4, i.num.g2 = 5, r.num.g2 = 5))
})

test_that("crosscheck.net requires i.num.g2 in two-group models", {
  skip_on_cran()
  est <- build_small_est(two_group = TRUE)
  expect_error(netsim(est,
                      param.net(inf.prob = 0.3, inf.prob.g2 = 0.2),
                      init.net(i.num = 3),
                      ctrl_small("SI")),
               "Specify i.num.g2")
})

test_that("crosscheck.net requires vital-dynamics params for two-group models", {
  skip_on_cran()
  est <- build_small_est(two_group = TRUE)
  # a.rate set without a.rate.g2 triggers the a.rate.g2 missing error.
  expect_error(netsim(est,
                      param.net(inf.prob = 0.3, inf.prob.g2 = 0.2,
                                a.rate = 0.001, ds.rate = 0.001,
                                di.rate = 0.001),
                      init.net(i.num = 3, i.num.g2 = 3),
                      ctrl_small("SI")),
               "Specify a.rate.g2")
})

test_that("crosscheck.net rejects bad x with start == 1", {
  skip_on_cran()
  expect_error(netsim("not a netest",
                      param.net(inf.prob = 0.3),
                      init.net(i.num = 5),
                      ctrl_small("SI")),
               "x must be either an object of class netest")
})

test_that("crosscheck.net validates restart inputs (start > 1)", {
  skip_on_cran()
  # start > 1 requires x to be a netsim object.
  control_restart <- control.net(type = "SI", nsteps = 5, nsims = 1,
                                 start = 3, verbose = FALSE)
  expect_error(netsim(build_small_est(),
                      param.net(inf.prob = 0.3),
                      init.net(i.num = 5),
                      control_restart),
               "x must be a netsim object")
})

test_that("netsim refuses random.params set outside param.net()", {
  nw <- network_initialize(n = 20)
  est <- netest(nw, formation = ~edges, target.stats = 10,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)
  init <- init.net(i.num = 2)
  control <- control.net(type = "SI", nsteps = 2, nsims = 1, verbose = FALSE)
  p <- update_params(param.net(inf.prob = 0.3),
                     list(random.params = list(act.rate = function() 5)))
  expect_error(netsim(est, p, init, control),
               "random.params parameter has been removed")

  # a param.net object saved under 2.6.x, run in an extension model
  p2 <- param.net(inf.prob = 0.3)
  p2$random.params <- list(act.rate = function() 5)
  control2 <- control.net(type = NULL, nsteps = 2, nsims = 1,
                          infection.FUN = infection.net, verbose = FALSE)
  expect_error(netsim(est, p2, init, control2),
               "random.params parameter has been removed")
})

test_that("the network status of a built-in model must be coded s, i, or r (#1176)", {
  status_est <- function(status) {
    nw <- set_vertex_attribute(network_initialize(n = 20), "status", status)
    netest(nw, formation = ~edges, target.stats = 5, verbose = FALSE,
           coef.diss = dissolution_coefs(~offset(edges), 10, 0))
  }
  param <- param.net(inf.prob = 0.3)
  init <- init.net(i.num = 5)
  st <- rep(c("i", "s"), c(5, 15))

  msg <- "`status` attribute on the network must be"
  expect_error(netsim(status_est(as.numeric(st == "i")), param, init, ctrl_small("SI")),
               paste0(msg, ".*holds: 1, 0"))
  # some nodes coded, some not
  expect_error(netsim(status_est(replace(st, 20, "e")), param, init, ctrl_small("SI")),
               paste0(msg, ".*holds: e"))
  expect_error(netsim(status_est(replace(st, 20, NA)), param, init, ctrl_small("SI")),
               paste0(msg, ".*holds: NA"))

  # extension models have their own codes
  control <- control.net(type = NULL, nsteps = 2, nsims = 1, verbose = FALSE)
  expect_s3_class(netsim(status_est(replace(st, 20, "e")), param, init, control), "netsim")
})

test_that("a status.vector that differs from the network status gives a warning (#1176)", {
  st <- rep(c("i", "s"), c(5, 15))
  nw <- set_vertex_attribute(network_initialize(n = 20), "status", st)
  est <- netest(nw, formation = ~edges, target.stats = 5, verbose = FALSE,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0))
  check <- function(status) {
    EpiModel:::crosscheck.net(est, param.net(inf.prob = 0.3),
                              init.net(status.vector = status), ctrl_small("SI"))
  }
  expect_warning(check(rev(st)), "Overriding init status.vector")
  expect_no_warning(check(st))
  expect_no_warning(check(factor(st, levels = c("s", "i", "r"))))
})
