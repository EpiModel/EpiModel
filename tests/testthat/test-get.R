context("Get Functions")


# Model simulation --------------------------------------------------------

nw <- network_initialize(n = 100)
nw <- set_vertex_attribute(nw, "group", rep(1:2, each = 50))
formation <- ~edges
target.stats <- 50
dissolution <- ~offset(edges)
duration <- 20
coef.diss <- dissolution_coefs(dissolution, duration)
est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)
param <- param.net(inf.prob = 0.3, inf.prob.g2 = 0.15)
init <- init.net(i.num = 10, i.num.g2 = 10)
control <- control.net(type = "SI", nsteps = 10, nsims = 3,
                       verbose = FALSE)
mod <- netsim(est, param, init, control)


# get network -------------------------------------------------------------

test_that("get_network extracts to nD object", {
  skip_on_cran()
  a <- get_network(mod, sim = 2)
  expect_is(a, "networkDynamic")
})

test_that("get_network extracts and collapses to network object", {
  skip_on_cran()
  a <- get_network(mod, collapse = TRUE, at = 3)
  expect_is(a, "network")
})

test_that("get_network yields warning when missing network", {
  skip_on_cran()
  mod$network <- NULL
  expect_error(get_network(mod, sim = 1))
})

test_that("get_network yields warning for incorrect sim", {
  skip_on_cran()
  expect_error(get_network(mod, sim = 5))
})

test_that("get_network error flags", {
  skip_on_cran()
  expect_error(get_network(list(a = 1), 1), "no applicable method for 'get_network'")
  expect_error(get_network(mod, 4), "Specify a single sim between 1 and 3")
  expect_error(get_network(mod, 1, collapse = TRUE), "Specify collapse time")
  expect_error(get_network(mod, 1, collapse = TRUE, at = 200),
               "Specify collapse time")
  expect_error(get_network(mod, 1, 2), "Specify network")
})

test_that("get_network.netsim rejects collapse / at under tergmLite", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  est_tl <- netest(nw, formation = ~edges, target.stats = 25,
                   coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                   verbose = FALSE)
  expect_warning(
    control_tl <- control.net(type = "SI", nsteps = 5, nsims = 1,
                              tergmLite = TRUE, verbose = FALSE),
    "resetting resimulate.network"
  )
  mod_tl <- netsim(est_tl, param.net(inf.prob = 0.3),
                   init.net(i.num = 5), control_tl)

  expect_error(get_network(mod_tl, collapse = TRUE),
               "collapse.*FALSE when.*tergmLite")
  expect_error(get_network(mod_tl, at = 2),
               "at.*NULL when.*tergmLite")
})

test_that("get_network.netdx validates sim argument length and range", {
  skip_on_cran()
  nw <- network_initialize(n = 50)
  est_dx <- netest(nw, formation = ~edges, target.stats = 25,
                   coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                   verbose = FALSE)
  dx <- netdx(est_dx, nsims = 2, nsteps = 5, keep.tnetwork = TRUE,
              verbose = FALSE)

  expect_error(get_network(dx, sim = 1:2),
               "Specify a single sim between 1 and 2")
  expect_error(get_network(dx, sim = 5),
               "Specify a single sim between 1 and 2")
})


# get transmat ------------------------------------------------------------

test_that("get_transmat extracts data frame", {
  skip_on_cran()
  a <- get_transmat(mod, sim = 1)
  expect_is(a, "data.frame")
})

test_that("get_transmat error flags", {
  skip_on_cran()
  expect_error(get_transmat(mod, sim = 5), "Specify sim between 1 and 3")
  expect_error(get_transmat(list(a = 1)), "x must be of class netsim")
  mod$stats$transmat <- NULL
  expect_error(get_transmat(mod, 1), "transmat not saved")
})

test_that("get_transmat returns no rows for a simulation without transmissions", {
  skip_on_cran()
  control0 <- control.net(type = "SI", nsteps = 5, nsims = 2, verbose = FALSE)
  mod0 <- netsim(est, param.net(inf.prob = 0, inf.prob.g2 = 0), init, control0)
  for (deduplicate in c(TRUE, FALSE)) {
    a <- get_transmat(mod0, sim = 2, deduplicate = deduplicate)
    expect_s3_class(a, "transmat")
    expect_equal(nrow(a), 0)
    expect_named(a, c("at", "sus", "inf"))
  }

  # with transmissions in another simulation, the columns are taken from it
  mod$stats$transmat[[2]] <- mod0$stats$transmat[[1]]
  a <- get_transmat(mod, sim = 2)
  expect_equal(nrow(a), 0)
  expect_named(a, names(get_transmat(mod, sim = 1)))
})


# get nwstats -------------------------------------------------------------

test_that("get_nwstats extracts data frame", {
  skip_on_cran()
  a <- get_nwstats(mod, sim = 1)
  expect_is(a, "data.frame")
  expect_equal(get_nwstats(mod, sim = 1:3), get_nwstats(mod))
})

test_that("get_nwstats error flags", {
  skip_on_cran()
  expect_error(get_nwstats(list(a = 1)), "x must be of class netsim")
  expect_error(get_nwstats(mod, sim = 5))
  expect_error(get_nwstats(mod, sim = 1, network = 2),
               "Specify network between 1")
  mod$stats$nwstats <- NULL
  expect_error(get_nwstats(mod), "Network statistics not saved")
})


# get sims ----------------------------------------------------------------

test_that("get_sims extracts simulations", {
  skip_on_cran()
  expect_is(get_sims(mod, sims = 1), "netsim")
  expect_is(get_sims(mod, sims = 2:3), "netsim")
  expect_is(get_sims(mod, sims = "mean", var = "i.num"), "netsim")
  expect_is(get_sims(mod, sims = 1:3), "netsim")
  expect_is(get_sims(mod, sims = 1, var = c("i.num", "s.num")), "netsim")
  expect_is(get_sims(mod, sims = c(1, 3), var = c("i.num", "s.num")), "netsim")
  expect_equal(length(get_sims(mod, sims = 1:3)$diss.stats), 3)
  expect_equal(names(get_sims(mod, sims = 1:3)$diss.stats), c("sim1", "sim2", "sim3"))
  expect_equal(length(get_sims(mod, sims = c(1, 3))$diss.stats), 2)
  expect_equal(names(get_sims(mod, sims = c(1, 3))$diss.stats), c("sim1", "sim2"))
  expect_equal(length(get_sims(mod, sims = 2)$diss.stats), 1)
  expect_equal(names(get_sims(mod, sims = 2)$diss.stats), c("sim1"))
  expect_equal(length(merge(get_sims(mod, sims = 2:3),
                            get_sims(mod, sims = c(1,3)))$diss.stats), 4)
  plot(get_sims(mod, sims = 2), type = "duration")
  plot(get_sims(mod, sims = c(1, 3)), type = "dissolution")
})


test_that("get_sims selects the mean simulation among those with a final value (#1189)", {
  mod4 <- merge(mod, get_sims(mod, sims = 1))
  final <- function(x) {
    mod4$epi$x <- mod4$epi$i.num
    mod4$epi$x[nrow(mod4$epi$x), ] <- x
    mod4
  }
  # the number of the simulation selected
  selected <- function(x) {
    mod <- final(x)
    sel <- get_sims(mod, sims = "mean", var = "x")
    expect_equal(sel$control$nsims, 1)
    which(vapply(mod$epi$x, identical, logical(1), sel$epi$x[[1]]))[[1]]
  }

  expect_equal(selected(c(1, 2, 5, 9)), 3)
  # the first simulation left is not the closest
  expect_equal(selected(c(NA, 1, 5, 7)), 3)
  expect_equal(selected(c(Inf, 1, 5, 7)), 3)
  expect_equal(selected(c(1, 5, 7, -Inf)), 2)
  expect_equal(selected(c(NaN, NA, NA, 1)), 4)

  msg <- "`x` has no finite value at the final step of any simulation"
  expect_error(get_sims(final(NA), sims = "mean", var = "x"), msg)
  expect_error(get_sims(final(as.character(1:4)), sims = "mean", var = "x"), msg)
  expect_error(get_sims(mod, sims = "mean", var = "y"), "`y` is not an epidemic output variable")
})

test_that("get_sims error flags", {
  skip_on_cran()
  expect_error(get_sims(list(a = 1)), "x must be of class netsim")
  expect_error(get_sims(mod, sims = 4), "Maximum sims value for this object is 3")
  for (bad in list(0, -1, 1.5, c(1, NA), numeric(0))) {
    expect_error(get_sims(mod, sims = bad), "whole numbers between 1 and 3")
  }
})

dxs <- netdx(est, dynamic = FALSE, nsims = 5,
             nwstats.formula = ~edges + nodemix("group", levels2 = TRUE), verbose = FALSE)
dxd <- netdx(est, dynamic = TRUE, nsims = 5, nsteps = 3, verbose = FALSE)

control1 <- control.net(type = "SI", nsteps = 2, nsims = 3,
                        verbose = FALSE, tergmLite = FALSE,
                        resimulate.network = TRUE,
                        nwstats.formula = ~edges + triangle)
mod1 <- netsim(est, param, init, control1)

control2 <- control.net(type = "SI", nsteps = 3, nsims = 4,
                        verbose = FALSE, tergmLite = FALSE,
                        resimulate.network = FALSE)
mod2 <- netsim(est, param, init, control2)

control3 <- control.net(type = "SI", nsteps = 4, nsims = 2,
                        verbose = FALSE, tergmLite = TRUE,
                        resimulate.network = TRUE,
                        nwstats.formula = ~edges +
                                           nodematch("group", diff = TRUE))
mod3 <- netsim(est, param, init, control3)

test_that("get_nwstats with mode = list behaves as expected", {
  skip_on_cran()
  expect_equal(unique(lapply(get_nwstats(dxs, mode = "list"), class)),
               list(c("matrix", "array")))
  expect_equal(unique(lapply(get_nwstats(dxd, mode = "list"), class)),
               list(c("matrix", "array")))
  expect_equal(unique(lapply(get_nwstats(mod1, mode = "list"), class)),
               list(c("matrix", "array")))
  expect_equal(unique(lapply(get_nwstats(mod2, mode = "list"), class)),
               list(c("matrix", "array")))
  expect_equal(unique(lapply(get_nwstats(mod3, mode = "list"), class)),
               list(c("matrix", "array")))

  expect_equal(unique(lapply(get_nwstats(dxs, mode = "list"), dim)),
               list(c(5, 4)))
  expect_equal(unique(lapply(get_nwstats(dxd, mode = "list"), dim)),
               list(c(3, 1)))
  expect_equal(unique(lapply(get_nwstats(mod1, mode = "list"), dim)),
               list(c(2, 2)))
  expect_equal(unique(lapply(get_nwstats(mod2, mode = "list"), dim)),
               list(c(3, 1)))
  expect_equal(unique(lapply(get_nwstats(mod3, mode = "list"), dim)),
               list(c(4, 3)))

  expect_equal(length(get_nwstats(dxs, mode = "list")), 1)
  expect_equal(length(get_nwstats(dxd, mode = "list")), 5)
  expect_equal(length(get_nwstats(mod1, mode = "list")), 3)
  expect_equal(length(get_nwstats(mod2, mode = "list")), 4)
  expect_equal(length(get_nwstats(mod3, mode = "list")), 2)

  expect_equal(length(get_nwstats(dxs, sim = c(1), mode = "list")), 1)
  expect_equal(length(get_nwstats(dxd, sim = c(5,3,1), mode = "list")), 3)
  expect_equal(length(get_nwstats(mod1, sim = c(2,3), mode = "list")), 2)
  expect_equal(length(get_nwstats(mod2, sim = c(1,3,2), mode = "list")), 3)
  expect_equal(length(get_nwstats(mod3, sim = c(1,2), mode = "list")), 2)
})

test_that("get_network_attributes functions as intended", {
  nw <- network.initialize(10, directed = FALSE, bipartite = 4)
  nw %n% "newattr" <- "string"
  expect_equal(get_network_attributes(nw), list(bipartite = 4,
                                                directed = FALSE,
                                                hyper = FALSE,
                                                loops = FALSE,
                                                multiple = FALSE,
                                                n = 10,
                                                newattr = "string"))
})

test_that("get_sims subsets the cumulative edgelists and handles duplicates", {
  skip_on_cran()
  nw <- network_initialize(n = 30)
  est <- netest(nw, formation = ~edges, target.stats = 10,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0),
                verbose = FALSE)
  control <- control.net(type = "SI", nsteps = 4, nsims = 3,
                         tergmLite = TRUE, resimulate.network = TRUE,
                         cumulative.edgelist = TRUE,
                         save.cumulative.edgelist = TRUE,
                         save.run = TRUE, verbose = FALSE)
  mod <- netsim(est, param.net(inf.prob = 0.3), init.net(i.num = 5), control)
  expect_named(mod$raw.records, paste0("sim", 1:3))

  s2 <- get_sims(mod, sims = 2)
  expect_named(s2$cumulative.edgelist, "sim1")
  expect_equal(s2$cumulative.edgelist$sim1, mod$cumulative.edgelist$sim2)

  # duplicated and unordered sims: each simulation once, in original order
  s31 <- get_sims(mod, sims = c(3, 1, 3))
  expect_equal(s31$control$nsims, 2)
  expect_named(s31$run, c("sim1", "sim2"))
  expect_equal(s31$run$sim2, mod$run$sim3)
  expect_equal(ncol(s31$epi$i.num), 2)

  # empty per-simulation elements are left alone
  mod_empty <- mod
  mod_empty$attr.history <- list()
  expect_warning(s23 <- get_sims(mod_empty, sims = 2:3), NA)
  expect_equal(s23$attr.history, list())
  expect_named(s23$run, c("sim1", "sim2"))

  # elements not holding one entry per simulation are left alone
  mod_bad <- mod
  mod_bad$raw.records <- mod_bad$raw.records[1:2]
  expect_warning(s23 <- get_sims(mod_bad, sims = 2:3), NA)
  expect_identical(s23$raw.records, mod_bad$raw.records)
  expect_equal(s23$run$sim1, mod$run$sim2)
})

test_that("get_sims keeps every per-simulation element of an open population run aligned", {
  skip_on_cran()
  # arrivals and departures make `edges_correct()` move the formation
  # coefficients apart across simulations, so a misaligned `coef.form` shows
  set.seed(1059)
  nw <- network_initialize(n = 80)
  est <- netest(nw, formation = ~edges, target.stats = 40,
                coef.diss = dissolution_coefs(~offset(edges), 10, 0.03),
                verbose = FALSE)
  # runs first in each step, so it records the coefficient carried over from
  # the previous step
  logger <- function(dat, at) {
    dat <- record_attr_history(dat, "n.active", length(get_posit_ids(dat)),
                               posit_ids = get_posit_ids(dat)[1])
    dat <- record_raw_object(dat, "coef", dat$nwparam[[1]]$coef.form[[1]])
    dat$last.coef <- dat$nwparam[[1]]$coef.form[[1]]
    dat
  }
  param <- param.net(inf.prob = 0.3, act.rate = 1, a.rate = 0.03,
                     ds.rate = 0.03, di.rate = 0.03)
  init <- init.net(i.num = 10)
  open_control <- function(nsims, start = 1, nsteps = 8) {
    control.net(type = NULL, nsteps = nsteps, start = start, nsims = nsims,
                infection.FUN = infection.net, departures.FUN = departures.net,
                arrivals.FUN = arrivals.net, logger.FUN = logger,
                tergmLite = TRUE, resimulate.network = TRUE,
                cumulative.edgelist = TRUE, save.cumulative.edgelist = TRUE,
                save.run = TRUE, save.network = TRUE, save.nwstats = TRUE,
                save.transmat = TRUE, save.other = "last.coef",
                verbose = FALSE)
  }
  mod <- netsim(est, param, init, open_control(nsims = 3))

  coefs <- vapply(mod$coef.form, function(cf) cf[[1]][[1]], numeric(1))
  # the checks below need simulations 1 and 2 to have drifted apart
  expect_false(isTRUE(all.equal(coefs[[1]], coefs[[2]])))

  per_sim <- c("run", "coef.form", "cumulative.edgelist", "attr.history",
               "raw.records", "network", "last.coef")
  s2 <- get_sims(mod, sims = 2)
  for (elt in per_sim) {
    expect_named(s2[[elt]], "sim1")
    expect_identical(s2[[elt]][[1]], mod[[elt]][[2]], info = elt)
  }
  for (elt in c("nwstats", "transmat")) {
    expect_named(s2$stats[[elt]], "sim1")
    expect_identical(s2$stats[[elt]][[1]], mod$stats[[elt]][[2]], info = elt)
  }
  expect_s3_class(s2$stats$transmat, "transmat")
  expect_equal(s2$epi$num$sim1, mod$epi$num$sim2)

  # `nwparam` holds the coefficients of the first simulation, before and after
  expect_identical(mod$nwparam[[1]]$coef.form, mod$coef.form$sim1[[1]])
  expect_identical(s2$nwparam[[1]]$coef.form, mod$coef.form$sim2[[1]])

  # sims come back in ascending order
  s31 <- get_sims(mod, sims = c(3, 1))
  for (elt in per_sim) {
    expect_identical(unname(s31[[elt]]), unname(mod[[elt]][c(1, 3)]),
                     info = elt)
  }

  # a restart reads the first `run` and `coef.form` of `x`, which must both
  # come from the simulation kept: the first coefficient the restarted run
  # sees is the final one of simulation 2
  rs <- netsim(s2, param, init, open_control(nsims = 1, start = 9, nsteps = 10))
  expect_equal(rs$epi$num[1:8, 1], mod$epi$num[, 2])
  first_coef <- rs$raw.records$sim1$as_list()[[1]]$object
  expect_equal(first_coef, coefs[[2]])
  expect_false(isTRUE(all.equal(first_coef, coefs[[1]])))
})
