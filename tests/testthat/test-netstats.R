
# Setup
n <- 100
nw <- network_initialize(n)

prev <- 0.2
infIds <- sample(1:n, n*prev)
nw <- set_vertex_attribute(nw, "status", "s")
nw <- set_vertex_attribute(nw, "status", "i", infIds)

mean.deg.inf <- 0.3
inedges.inf <- mean.deg.inf * n * prev

mean.deg.sus <- 0.8
inedges.sus <- mean.deg.sus * n * (1 - prev)

edges <- (inedges.inf + inedges.sus)/2
nmatch <- edges * 0.91

formation <- ~edges + nodefactor("status") + nodematch("status")
target.stats <- c(edges, inedges.sus, nmatch)

coef.diss <- dissolution_coefs(dissolution = ~offset(edges), 50)

suppressMessages(
  est <- netest(nw, formation, target.stats, coef.diss)
)

param <- param.net(inf.prob = 0.03)
init <- init.net()

test_that("nw stats in full tergm", {
  skip_on_cran()
  control <- control.net(type = "SI", nsteps = 5, nsims = 1, ncores = 1,
                         resimulate.network = TRUE, tergmLite = FALSE,
                         nwstats.formula = ~edges +
                           meandeg +
                           nodefactor("status", levels = NULL) +
                           nodematch("status"), verbose = FALSE)
  sim <- netsim(est, param, init, control)

  expect_s3_class(sim, "netsim")
  nws <- get_nwstats(sim)
  expect_equal(names(nws), c("time", "sim", "edges", "meandeg",
                             "nodefactor.status.i", "nodefactor.status.s",
                             "nodematch.status"))
  expect_equal(dim(nws), c(5, 7))

  # default = 'formation'
  control <- control.net(type = "SI", nsteps = 5, nsims = 1, ncores = 1,
                         resimulate.network = TRUE, tergmLite = FALSE,
                         verbose = FALSE)
  sim <- netsim(est, param, init, control)

  expect_s3_class(sim, "netsim")
  nws <- get_nwstats(sim)

  expect_equal(names(nws), c("time", "sim", "edges",
                             "nodefactor.status.s", "nodematch.status"))
  expect_equal(dim(nws), c(5, 5))

})

test_that("nw stats in tergmLite", {
  skip_on_cran()
  control <- control.net(type = "SI", nsteps = 5, nsims = 1, ncores = 1,
                         resimulate.network = TRUE, tergmLite = TRUE,
                         nwstats.formula = ~edges +
                           meandeg +
                           nodefactor("status", levels = NULL) +
                           nodematch("status"), verbose = FALSE)
  sim <- netsim(est, param, init, control)

  expect_s3_class(sim, "netsim")
  nws <- get_nwstats(sim)
  expect_equal(names(nws), c("time", "sim", "edges", "meandeg",
                             "nodefactor.status.i", "nodefactor.status.s",
                             "nodematch.status"))
  expect_equal(dim(nws), c(5, 7))

  # default = 'formation'
  control <- control.net(type = "SI", nsteps = 5, nsims = 1, ncores = 1,
                         resimulate.network = TRUE, tergmLite = FALSE,
                         verbose = FALSE)
  sim <- netsim(est, param, init, control)

  expect_s3_class(sim, "netsim")
  nws <- get_nwstats(sim)

  expect_equal(names(nws), c("time", "sim", "edges",
                             "nodefactor.status.s", "nodematch.status"))
  expect_equal(dim(nws), c(5, 5))
})

test_that("tergm and tergmLite produce equal non-durational statistics", {
  skip_on_cran()
  set.seed(0)
  control <- control.net(type = NULL, 
                         nsims = 1, 
                         nsteps = 10, 
                         ncores = 1, 
                         verbose = FALSE, 
                         resimulate.network = TRUE, 
                         nwstats.formula = ~edges + concurrent + isolates + nodemix("status"))  
  mod1 <- netsim(est, param, init, control)
  a <- mod1$stats$nwstats[[1]][[1]]
  
  set.seed(0)
  control <- control.net(type = NULL, 
                         nsims = 1, 
                         nsteps = 10, 
                         ncores = 1, 
                         verbose = FALSE, 
                         resimulate.network = TRUE, 
                         nwstats.formula = ~edges + concurrent + isolates + nodemix("status"), 
                         tergmLite = TRUE)  
  mod2 <- netsim(est, param, init, control)
  b <- mod2$stats$nwstats[[1]][[1]]
    
  expect_equal(a,b)
})

test_that("network statistics are 0 once everyone has departed (#1213)", {
  set.seed(1)
  nw <- network_initialize(n = 50)
  nw <- set_vertex_attribute(nw, "risk", rep(0:1, each = 25))
  nw <- set_vertex_attribute(nw, "house", rep(1:25, each = 2))
  est <- netest(nw, ~edges + nodematch("risk"), c(20, 14),
                dissolution_coefs(~offset(edges), 10), verbose = FALSE)
  layers <- list(est, netclique(nw, "house", arrivals = "isolate"))
  param <- param.net(inf.prob = 0, a.rate = 0, ds.rate = 1, di.rate = 1)
  risk_formula <- ~edges + nodematch("risk", diff = TRUE) + degree(0)

  for (tergmLite in c(TRUE, FALSE)) {
    run <- function(x, nsteps = 4, ...) {
      control <- control.net(type = "SI", nsteps = nsteps, nsims = 1, resimulate.network = TRUE,
                             tergmLite = tergmLite, save.run = TRUE, verbose = FALSE, ...)
      netsim(x, param, init.net(i.num = 5), control)
    }
    # everyone departs at step 2, after the statistics for that step
    expect_all_departed <- function(sim, stats, network = 1) {
      x <- get_nwstats(sim, network = network)
      expect_named(x, c("time", "sim", stats))
      expect_equal(x$time, seq_len(nrow(x)))
      expect_false(anyNA(x))
      expect_true(all(x[1:2, "edges"] > 0))
      expect_true(all(x[-(1:2), stats] == 0))
      expect_equal(sim$epi$num$sim1, c(50, rep(0, nrow(x) - 1)))
    }

    sim <- run(est)
    expect_all_departed(sim, c("edges", "nodematch.risk"))
    expect_all_departed(run(sim, nsteps = 6, start = 5), c("edges", "nodematch.risk"))

    sim <- run(layers, nwstats.formula = multilayer("formation", risk_formula))
    expect_all_departed(sim, c("edges", "nodematch.risk"))
    expect_all_departed(sim, c("edges", "nodematch.risk.0", "nodematch.risk.1", "degree0"), network = 2)

    # one level departs before the others and a new one appears, so the
    # statistics are not the same at every step
    first_out <- function(dat, at) {
      if (at == 2) {
        dat <- set_attr(dat, "risk", 2, posit_ids = 1:2)
      }
      ids <- which(get_attr(dat, "active") == 1 & (get_attr(dat, "risk") == 1 | at > 2))
      dat <- set_attr(dat, "active", 0, posit_ids = ids)
      set_attr(dat, "exitTime", at, posit_ids = ids)
    }
    control <- control.net(type = NULL, nsteps = 5, nsims = 1, infection.FUN = infection.net,
                           departures.FUN = first_out, nwstats.formula = risk_formula,
                           resimulate.network = TRUE, tergmLite = tergmLite, verbose = FALSE)
    sim <- netsim(netclique(nw, "house"), param.net(inf.prob = 0), init.net(i.num = 5), control)
    expect_equal(sim$epi$num$sim1, c(50, 25, 0, 0, 0))
    expect_equal(get_nwstats(sim)$nodematch.risk.0, c(12, 12, 11, 0, 0))
    expect_equal(get_nwstats(sim)$nodematch.risk.1, c(12, 12, NA, 0, 0))
    expect_equal(get_nwstats(sim)$nodematch.risk.2, c(NA, NA, 1, 0, 0))
  }
})

test_that("a census without active vertices keeps its observed statistics (#1213)", {
  nw <- networkDynamic::networkDynamic(
    base.net = network_initialize(n = 6),
    edge.spells = data.frame(onset = 0, terminus = 6, tail = 1:2, head = 3:4), verbose = FALSE
  )
  # netsim() ignores the vertex spells
  nw <- networkDynamic::activate.vertices(nw, onset = 0, terminus = 2)
  for (tergmLite in c(TRUE, FALSE)) {
    control <- control.net(type = "SI", nsteps = 4, nsims = 1, resimulate.network = TRUE,
                           tergmLite = tergmLite, verbose = FALSE)
    sim <- netsim(netcensus(nw, window = c(0, 6)), param.net(inf.prob = 0), init.net(i.num = 1), control)
    expect_equal(get_nwstats(sim)$edges, rep(2, 4))
  }
})
