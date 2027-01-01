context("Counts by attribute value (epi.by)")

set.seed(1)
nw <- network_initialize(n = 50)
nw <- set_vertex_attribute(nw, "risk", rep(0:1, each = 25))
est <- netest(nw, ~edges, 20, dissolution_coefs(~offset(edges), 10), verbose = FALSE)
init <- init.net(i.num = 10)

# The counts for the values in `vals` are never missing and add up to the total
expect_counts_add_up <- function(d, vals, counts = c("s.num", "i.num", "num")) {
  for (count in counts) {
    by_val <- d[paste0(count, ".risk", vals)]
    expect_false(anyNA(by_val))
    expect_equal(rowSums(by_val), d[[count]], ignore_attr = TRUE)
  }
}

# A simulation as EpiModel 2.7.0 saved it, without the counts for a `risk` of 2
as_2.7.0 <- function(sim) {
  sim$epi[c("s.num.risk2", "i.num.risk2", "num.risk2")] <- NULL
  sim$control$epi.by.vals <- NULL
  sim$run <- lapply(sim$run, function(run) {
    run$epi.by.vals <- 0:1
    run
  })
  sim
}

# Simulations in which someone gets a `risk` of 2 at step `late.risk`, if any
run_late_risk <- function(late.risk, nsteps = 5, x = est, start = 1, epi.by = "risk",
                          raw.output = FALSE) {
  # one value of `late.risk` per simulation
  initialize <- function(x, param, init, control, s) {
    dat <- initialize.net(x, param, init, control, s)
    set_param(dat, "late.risk", late.risk[s])
  }
  change_risk <- function(dat, at) {
    if (at %in% get_param(dat, "late.risk")) {
      dat <- set_attr(dat, "risk", 2, posit_ids = 1:3)
    }
    dat
  }
  control <- control.net(type = NULL, nsims = length(late.risk), nsteps = nsteps, start = start,
                         initialize.FUN = initialize, change_risk.FUN = change_risk,
                         infection.FUN = infection.net, epi.by = epi.by, tergmLite = TRUE,
                         resimulate.network = TRUE, save.run = TRUE, raw.output = raw.output,
                         verbose = FALSE)
  sim <- netsim(x, param.net(inf.prob = 0.3), init, control)
  sim$param$late.risk <- NULL
  sim
}

test_that("arrivals with a new value get their own counts (#1199)", {
  skip_on_cran()
  param <- param.net(inf.prob = 0.3, rec.rate = 0.1, a.rate = 0.5,
                     ds.rate = 0.05, di.rate = 0.05, dr.rate = 0.05)
  for (tergmLite in c(TRUE, FALSE)) {
    control <- control.net(type = "SIR", nsteps = 4, nsims = 2, epi.by = "risk",
                           attr.rules = list(risk = 2), resimulate.network = TRUE,
                           tergmLite = tergmLite, save.run = TRUE, verbose = FALSE)
    sim <- netsim(est, param, init.net(i.num = 10, r.num = 5), control)
    d <- as.data.frame(sim)
    expect_counts_add_up(d, 0:2, c("s.num", "i.num", "r.num", "num"))
    expect_equal(d$num.risk2[d$time == 1], c(0, 0))
    attrs <- sim$run$sim1$attr
    expect_gt(sum(attrs$risk == 2 & attrs$active == 1), 0)
    expect_equal(d$num.risk2[d$sim == 1 & d$time == 4], sum(attrs$risk == 2 & attrs$active == 1))
  }
})

test_that("new values are counted by group in two-group models (#1199)", {
  skip_on_cran()
  nw2 <- set_vertex_attribute(nw, "group", rep(1:2, 25))
  est2 <- netest(nw2, ~edges, 20, dissolution_coefs(~offset(edges), 10), verbose = FALSE)
  param <- param.net(inf.prob = 0.3, inf.prob.g2 = 0.3, a.rate = 0.5, a.rate.g2 = NA,
                     ds.rate = 0.05, ds.rate.g2 = 0.05, di.rate = 0.05, di.rate.g2 = 0.05)
  control <- control.net(type = "SI", nsteps = 4, nsims = 1, epi.by = "risk",
                         attr.rules = list(risk = 2), resimulate.network = TRUE,
                         tergmLite = TRUE, verbose = FALSE)
  d <- as.data.frame(netsim(est2, param, init.net(i.num = 5, i.num.g2 = 5), control))
  expect_gt(d$num.risk2[4], 0)
  expect_gt(d$num.g2.risk2[4], 0)
  expect_counts_add_up(d, 0:2)
  expect_counts_add_up(d, 0:2, c("s.num.g2", "i.num.g2", "num.g2"))
})

test_that("a value that appears in some simulations is counted as 0 in the others (#1199)", {
  skip_on_cran()
  # the second simulation is the only one with the value, then the first
  for (late.risk in list(c(NA, 3, NA), c(4, NA, NA))) {
    sim <- run_late_risk(late.risk)
    d <- as.data.frame(sim)
    expect_counts_add_up(d, 0:2)
    for (s in 1:3) {
      expect_equal(d$num.risk2[d$sim == s], ifelse(1:5 >= late.risk[s] & !is.na(late.risk[s]), 3, 0))
    }
    expect_counts_add_up(as.data.frame(sim, out = "mean"), 0:2)
  }
})

test_that("counts are kept across restarts when a value appears (#1199)", {
  skip_on_cran()
  # `num.risk2` is an output of the first simulation, where nobody had the value
  sim <- run_late_risk(c(NA, 3))
  late <- run_late_risk(7, nsteps = 8, x = get_sims(sim, 1), start = 6)
  expect_equal(late$epi$num.risk2$sim1, rep(c(0, 3), c(6, 2)))
  expect_counts_add_up(as.data.frame(late), 0:2)
  # it is recorded at each step, so that modules can use it
  never <- run_late_risk(NA, nsteps = 8, x = get_sims(sim, 1), start = 6, raw.output = TRUE)
  expect_equal(never[[1]]$epi$num.risk2, rep(0, 8))

  # a value that appears after a restart
  sim <- run_late_risk(NA)
  expect_null(sim$epi$num.risk2)
  late <- run_late_risk(7, nsteps = 8, x = sim, start = 6)
  expect_equal(late$epi$num.risk2$sim1, rep(c(0, 3), c(6, 2)))

  # an object from EpiModel 2.7.0, which did not count the value it has
  restarted <- run_late_risk(NA, nsteps = 8, x = as_2.7.0(run_late_risk(3)), start = 6)
  expect_equal(restarted$epi$num.risk2$sim1, rep(c(NA, 3), c(5, 3)))

  # another attribute
  sim$run$sim1$attr$sex <- rep(1:2, 25)
  by_sex <- run_late_risk(NA, nsteps = 8, x = sim, start = 6, epi.by = "sex")
  expect_equal(by_sex$epi$num.sex1$sim1, rep(c(NA, 25), c(5, 3)))
  expect_null(by_sex$epi$num.sex0)
})

test_that("merged simulations hold the same counts when a value appears (#1199)", {
  skip_on_cran()
  without <- run_late_risk(NA)
  with_value <- run_late_risk(c(3, NA))
  for (merged in list(merge(without, with_value), merge(with_value, without))) {
    d <- as.data.frame(merged)
    expect_equal(max(d$sim), 3)
    expect_equal(sum(d$num.risk2), 9)
    expect_counts_add_up(d, 0:2)
    for (s in 1:3) {
      restarted <- run_late_risk(NA, nsteps = 6, x = get_sims(merged, s), start = 6)
      expect_counts_add_up(as.data.frame(restarted), 0:2)
    }
  }
  expect_null(merge(without, with_value, keep.run = FALSE)$run)

  # only the counts that one of them holds are added
  num <- lapply(list(without, with_value), get_sims, sims = 1, var = "num")
  expect_named(merge(num[[1]], num[[2]])$epi, "num")

  # the counts that EpiModel 2.7.0 left out are not known
  old <- as_2.7.0(with_value)
  for (merged in list(merge(old, with_value), merge(with_value, old))) {
    is_old <- colSums(is.na(merged$epi$num.risk2)) == 5
    expect_equal(sum(is_old), 2)
    expect_equal(sum(merged$epi$num.risk2[!is_old]), 9)
    expect_equal(sum(is.na(merged$epi$num.risk1)), 0)
    restarted <- run_late_risk(NA, nsteps = 6, x = get_sims(merged, which(is_old)[1]), start = 6)
    expect_equal(restarted$epi$num.risk2$sim1, c(rep(NA, 5), 3))
  }

  # one simulation where no node has a value of the attribute, which gives no counts
  none <- run_late_risk(NA, epi.by = "sex")
  expect_length(none$control$epi.by.vals, 0)
  sexes <- none
  sexes$control$epi.by.vals <- 1:2
  for (count in c("s.num", "i.num", "num")) {
    sexes$epi[[paste0(count, ".sex1")]] <- sexes$epi[[count]]
    sexes$epi[[paste0(count, ".sex2")]] <- sexes$epi[[count]] * 0
  }
  merged <- merge(none, sexes)
  expect_equal(merged$epi$num.sex1, data.frame(sim1 = rep(NA_real_, 5), sim2 = rep(50, 5)))

  sim_dir <- tempfile("epi_by_batches")
  dir.create(sim_dir)
  on.exit(unlink(sim_dir, recursive = TRUE))
  saveRDS(without, file.path(sim_dir, "sim__a__1.rds"))
  saveRDS(with_value, file.path(sim_dir, "sim__a__2.rds"))
  merge_netsim_scenarios_tibble(sim_dir, sim_dir, steps_to_keep = 5)
  d <- readRDS(file.path(sim_dir, "df__a.rds"))
  expect_equal(sum(d$num.risk2), 9)
  expect_counts_add_up(d, 0:2)
  merge_netsim_scenarios_tibble(sim_dir, sim_dir, steps_to_keep = 5, cols = "num.risk2")
  expect_identical(readRDS(file.path(sim_dir, "df__a.rds"))$num.risk2, d$num.risk2)
})

test_that("epi.by is ignored while no node has a value, and leaves other outputs alone (#1199)", {
  skip_on_cran()
  sim <- run_late_risk(NA, epi.by = "age.group")
  expect_setequal(names(sim$epi), c("s.num", "i.num", "num", "si.flow"))

  # the attribute is made during the simulation, so it is not counted before that
  add_attr_late <- function(dat, at) {
    if (at == 3) {
      dat <- set_attr(dat, "age.group", rep(1:2, 25))
    }
    # not counts by value, although they are named like them
    if (at == 4) {
      for (output in paste0(c("s.num", "i.num", "num"), ".age.group.survey")) {
        dat <- set_epi(dat, output, 1)
      }
    }
    dat
  }
  control <- control.net(type = NULL, nsims = 1, nsteps = 5, add_attr.FUN = add_attr_late,
                         infection.FUN = infection.net, epi.by = "age.group", verbose = FALSE)
  epi <- netsim(est, param.net(inf.prob = 0.3), init, control)$epi
  expect_equal(epi$num.age.group1$sim1, c(NA, NA, 25, 25, 25))
  expect_equal(epi$num.age.group2$sim1, c(NA, NA, 25, 25, 25))
  expect_equal(epi$num.age.group.survey$sim1, c(NA, NA, NA, 1, NA))

  # a simulation without the attribute has no counts for it after a restart either
  sim <- run_late_risk(NA, epi.by = "age.group")
  sim$control$epi.by.vals <- sim$run$sim1$epi.by.vals <- 1:2
  restarted <- run_late_risk(NA, nsteps = 8, x = sim, start = 6, epi.by = "age.group")
  expect_setequal(names(restarted$epi), names(sim$epi))
})
