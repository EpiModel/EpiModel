
#' @title Initialize Networks Used in netsim
#'
#' @description This function initializes the networks used in
#'              [netsim()]. The initial edge set for a given network
#'              is obtained either from simulating the cross-sectional model
#'              (if `edapprox == TRUE`) or from the `newnetwork`
#'              element of the `netest` object (if
#'              `edapprox == FALSE`). Once the initial edge sets are
#'              determined, the first time step is simulated if
#'              `resimulate.network == TRUE`, and all time steps are
#'              simulated if `resimulate.network == FALSE`. Initializes the
#'              `num(.g2)` epi fields used in
#'              [edges_correct()] for computing edge coefficient
#'              adjustments.
#'
#' @inheritParams recovery.net
#'
#' @inherit recovery.net return
#'
#' @export
#' @keywords netUtils internal
#'
sim_nets_t1 <- function(dat) {
  dat.updates <- NVL(get_control(dat, "dat.updates"), function(dat, ...) dat)

  ## simulate zeroth timestep cross-sectional network
  ## (default to newnetwork, set already in mod.initialize, if full tergm fit)
  dat <- dat.updates(dat = dat, at = 0L, network = 0L)
  for (network in seq_len(dat$num.nw)) {
    nwparam <- get_nwparam(dat, network = network)

    ## (re)construct input network
    nw <- get_network(dat, network)

    ## simulate t0 basis network nw if using edapprox
    if (nwparam$edapprox == TRUE) {
      nw <- simulate(nwparam$formula,
                     coef = nwparam$coef.form.crude,
                     basis = nw,
                     constraints = nwparam$constraints,
                     control = get_network_control(dat, network, "set.control.ergm"),
                     dynamic = FALSE)
    }

    if (get_control(dat, "tergmLite") == TRUE) {
      ## set up time and lasttoggle if tracking duration
      if (get_network_control(dat, network, "tergmLite.track.duration") == TRUE) {
        nw %n% "time" <- 0L
        nw %n% "lasttoggle" <- cbind(as.edgelist(nw), 0L)
      }
    } else if (is_census_layer(nwparam) && isTRUE(nwparam$dynamic)) {
      ## an observed dynamic network carries its own spells: leave them alone
    } else {
      ## set up vertex and edge activity in networkDynamic case
      nw <- networkDynamic::as.networkDynamic(nw)
      nw <- networkDynamic::activate.vertices(nw, onset = 0L, terminus = Inf)
      nw <- networkDynamic::activate.edges(nw, onset = 0L, terminus = Inf)
      if (get_control(dat, "resimulate.network") == TRUE) {
        nw %n% "net.obs.period" <- list(observations = list(c(0, 1)),
                                        mode = "discrete",
                                        time.increment = 1,
                                        time.unit = "step")
      }
    }
    ## set network on dat object
    dat <- set_network(dat, network, nw)
    ## update dat object as needed
    dat <- dat.updates(dat = dat, at = 0L, network = network)
  }

  if (get_control(dat, "resimulate.network") == TRUE) {
    nsteps <- 1L
  } else {
    nsteps <- get_control(dat, "nsteps")
  }

  ## initialize num(.g2) run fields
  dat <- update_sim_num(dat)

  ## In tergmLite mode the post-simulate state replaces dat$run$el and the
  ## cross-section edgelist is no longer recoverable. Stash it now so
  ## seed_cumulative_edgelist_t1() can diff t=0 vs t=1 below. See #1016.
  if (get_control(dat, "tergmLite") && get_control(dat, "cumulative.edgelist")) {
    dat$run$el_t0_seed <- lapply(seq_len(dat$num.nw), function(network) {
      dat$run$el[[network]]
    })
  }

  ## simulate first timestep (if resimulate.network == TRUE)
  ## or all timesteps (if resimulate.network == FALSE)
  dat <- dat.updates(dat = dat, at = 1L, network = 0L)
  for (network in seq_len(dat$num.nw)) {
    dat <- simulate_dat(dat, at = 1L, network = network, nsteps = nsteps)
    dat <- dat.updates(dat = dat, at = 1L, network = network)
  }

  dat <- seed_cumulative_edgelist_t1(dat)

  return(dat)
}

#' @title Simulate a Network for a Specified Number of Time Steps
#'
#' @description This function simulates a dynamic network over one or multiple
#'              time steps for TERGMs or one or multiple cross-sectional network
#'              panels for ERGMs, for use in [netsim()] modeling.
#'              Network statistics are also extracted and saved if
#'              `save.nwstats == TRUE` and
#'              `resimulate.network == FALSE`.
#'
#' @inheritParams recovery.net
#' @param network index of the network to simulate
#' @param nsteps number of time steps to simulate
#'
#' @inherit recovery.net return
#'
#' @export
#' @keywords netUtils internal
#'
simulate_dat <- function(dat, at, network = 1L, nsteps = 1L) {
  nwparam <- get_nwparam(dat, network = network)

  ## a model-free layer (netclique) has nothing to simulate
  if (is_model_free_layer(nwparam)) {
    return(simulate_model_free_dat(dat, at, network, nsteps))
  }

  ## determine formula and coefficients; set discordance_fraction in ergm case
  simulation_control <- get_network_control(dat, network, "set.control.tergm")
  simulation_control <- set_term_version(simulation_control)
  if (nwparam$coef.diss$duration[1] > 1) {
    formula <- ~Form(nwparam$formation) +
      Persist(nwparam$coef.diss$dissolution)
    coef <- c(nwparam$coef.form, nwparam$coef.diss$coef.adj)
  } else {
    formula <- nwparam$formation
    coef <- nwparam$coef.form
    simulation_control$MCMC.prop.args <- list(discordance_fraction = 0)
  }

  ## determine output type; a tergmLite layer only needs the sampler's state,
  ## unless it tracks durations, which are kept as network attributes
  if (!get_control(dat, "tergmLite")) {
    output <- "networkDynamic"
  } else if (get_network_control(dat, network, "tergmLite.track.duration")) {
    output <- "final"
  } else {
    output <- "ergm_state"
  }

  ## determine monitor, if needed; note that we only obtain
  ## stats in simulate_dat if resimulate.network == FALSE
  if (get_control(dat, "save.nwstats") == TRUE &&
        get_control(dat, "resimulate.network") == FALSE) {
    monitor <- get_network_control(dat, network, "nwstats.formula")
  } else {
    monitor <- NULL # will be handled by summary_nets, if needed
  }

  if (get_control(dat, "tergmLite") == FALSE &&
        get_control(dat, "resimulate.network") == TRUE) {
    time_offset <- 0L
  } else {
    time_offset <- 1L
  }

  ## always TERGM simulation. `simulate_formula()` is the generic `simulate()`
  ## ends up in, called here directly: on the way there `simulate()` attaches
  ## the basis network to the formula and evaluates the formula again, which
  ## copies the network with all of its vertex attributes twice per call.
  nw <- suppressWarnings(
    ergm::simulate_formula(formula,
                           coef = coef,
                           basis = get_network(x = dat, network = network),
                           constraints = nwparam$constraints,
                           time.start = at - time_offset,
                           time.offset = time_offset,
                           time.slices = nsteps,
                           output = output,
                           control = simulation_control,
                           monitor = monitor,
                           dynamic = TRUE)
  )

  ## update network (and el, if tergmLite) on the dat object
  if (output == "ergm_state") {
    dat$run$el[[network]] <- ergm_state_edgelist(nw)
  } else {
    dat <- set_network(x = dat, network = network, nw = nw)
  }

  ## if monitor was used, record the results
  if (!is.null(monitor)) {
    new.nwstats <- attributes(nw)$stats
    keep.cols <- which(!duplicated(colnames(new.nwstats)))
    new.nwstats <- new.nwstats[, keep.cols, drop = FALSE]
    dat$stats$nwstats[[network]] <- list(as_tibble(new.nwstats))
  }

  return(dat)
}

# The edgelist of the network an `ergm_state` holds: the same result as
# `as.edgelist(as.network(state))`, without building the network
ergm_state_edgelist <- function(state) {
  state_edges <- as.edgelist(state)
  tails <- state_edges[[".tail"]]
  heads <- state_edges[[".head"]]
  edge_order <- order(tails, heads)
  edgelist <- matrix(c(tails[edge_order], heads[edge_order]), ncol = 2L)
  # the network size, vertex names and type, from the state's edgeless network
  empty_edgelist <- as.edgelist(as.network(state, populate = FALSE))
  for (name in c("n", "vnames", "bipartite", "directed", "loops", "class")) {
    attr(edgelist, name) <- attr(empty_edgelist, name)
  }
  edgelist
}

# A model-free layer has no model to simulate from. A clique layer's edges
# never change; a dynamic census layer's edges at time `at` are read from the
# observed object, which under tergmLite means replacing the layer's edgelist
# here (without tergmLite the networkDynamic object is read in place). The
# rest is the bookkeeping that simulate_dat() would otherwise do for the
# layer: the tergmLite `time` network attribute when edge durations are
# tracked, and the network statistics when they are recorded here rather
# than in summary_nets() (that is, when resimulate.network == FALSE).
simulate_model_free_dat <- function(dat, at, network, nsteps) {
  nwparam <- get_nwparam(dat, network = network)
  if (get_control(dat, "tergmLite") == TRUE) {
    if (is_census_layer(nwparam) && isTRUE(nwparam$dynamic)) {
      dat$run$el[[network]] <- census_edgelist_at(
        nwparam$census.nw, at = at + nsteps - 1L,
        n = dat$run$net_attr[[network]][["n"]]
      )
    }
    if (get_network_control(dat, network, "tergmLite.track.duration") == TRUE) {
      dat$run$net_attr[[network]][["time"]] <- at + nsteps - 1L
    }
  }

  if (get_control(dat, "save.nwstats") == TRUE &&
        get_control(dat, "resimulate.network") == FALSE) {
    times <- at + seq_len(nsteps) - 1L
    if (is_census_layer(nwparam) && isTRUE(nwparam$dynamic)) {
      ## the observed edges change over time, so summarize every step
      rows <- lapply(times, function(t) model_free_nwstats(dat, network, t))
    } else {
      rows <- rep(list(model_free_nwstats(dat, network, at)), nsteps)
    }
    stats <- do.call(rbind, rows)
    dat$stats$nwstats[[network]] <- list(as_tibble(stats))
  }

  return(dat)
}

# Network statistics of a model-free layer at time `at`, as a named numeric
# vector with duplicated statistic names removed, as in summary_nets(). A
# networkDynamic layer is summarized on the dyads active at `at`, the same
# edges get_edgelist() hands to the infection module: the tergm summary path
# for networkDynamic objects derives edge toggles from the spells, which fails
# for an observed census whose dyads have several spells or censored onsets,
# and network.collapse() drops the edges of vertices whose own activity spells
# do not cover `at`, which the simulation does not do. Nodes that departed
# from a clique layer stay in its networkDynamic object as inactive vertices,
# so they are left out here, as they are for a TERGM layer and under tergmLite;
# a census layer has a fixed node set. Under tergmLite the networkLite basis
# carries the time and lasttoggle attributes, so the dynamic summary applies
# as usual.
model_free_nwstats <- function(dat, network, at) {
  formula <- get_network_control(dat, network, "nwstats.formula")
  term.options <- get_network_control(dat, network, "set.control.tergm")$term.options
  nw <- get_network(dat, network = network)
  if (networkDynamic::is.networkDynamic(nw)) {
    attr_list <- raw_get_attr_list(dat)
    el <- census_edgelist_at(nw, at = at, n = length(attr_list$active))
    basis <- networkLite(el, attr_list)
    if (is_clique_layer(get_nwparam(dat, network = network))) {
      active <- networkDynamic::is.active(nw, at = at,
                                          v = seq_len(network.size(nw)))
      basis <- delete.vertices(basis, which(!active))
    }
    nwstats <- summary(formula, basis = basis, term.options = term.options)
  } else {
    nwstats <- summary(formula, basis = nw, at = at, dynamic = TRUE,
                       term.options = term.options)
  }
  if (is.matrix(nwstats)) {
    keep <- !duplicated(colnames(nwstats))
    nms <- colnames(nwstats)[keep]
    nwstats <- as.vector(nwstats[1, keep])
    names(nwstats) <- nms
  } else {
    nwstats <- nwstats[!duplicated(names(nwstats))]
  }
  nwstats
}

#' @title Resimulate Dynamic Network at Time 2+
#'
#' @description This function resimulates the dynamic network in stochastic
#'              network models simulated in [netsim()] with dependence
#'              between the epidemic and demographic processes and the network
#'              structure.
#'
#' @inheritParams recovery.net
#'
#' @inherit recovery.net return
#'
#' @export
#' @keywords netUtils internal
#'
resim_nets <- function(dat, at) {

  # Calculate active attribute
  active <- get_attr(dat, "active")
  idsActive <- which(active == 1)
  anyActive <- ifelse(length(idsActive) > 0, TRUE, FALSE)
  if (dat$param$groups == 2) {
    group <- get_attr(dat, "group")
    nActiveG1 <- sum(active == 1 & group == 1, na.rm = TRUE)
    nActiveG2 <- sum(active == 1 & group == 2, na.rm = TRUE)
    anyActive <- ifelse(nActiveG1 > 0 & nActiveG2 > 0, TRUE, FALSE)
  }

  # Network resimulation, with dat.updates interspersed
  if (anyActive == TRUE && get_control(dat, "resimulate.network") == TRUE) {
    ## Edges Correction
    dat <- edges_correct(dat, at)
    dat <- update_sim_num(dat)

    ## the networks hold the attributes as nwupdate.net() left them: copy the
    ## ones that modules have changed since. Nodes that arrived since then are
    ## not on the networks yet, and their values, the last ones, are left out.
    if (get_control(dat, "tergmLite") == FALSE) {
      dat <- copy_datattr_to_nwattr(dat)
    }

    ## network resimulation
    dat.updates <- NVL(get_control(dat, "dat.updates"), function(dat, ...) dat)
    dat <- dat.updates(dat = dat, at = at, network = 0L)
    for (network in seq_len(dat$num.nw)) {
      dat <- simulate_dat(dat = dat, at = at, network = network)
      dat <- dat.updates(dat = dat, at = at, network = network)
    }
  }

  # Cummulative edgelist
  truncate.el.cuml <- get_control(dat, "truncate.el.cuml")
  for (network in seq_len(dat$num.nw)) {
    dat <- update_cumulative_edgelist(dat, network, truncate.el.cuml)
  }

  return(dat)
}


#' @title Nodes Eligible to Form Ties for the Edges Correction
#'
#' @description Returns a logical vector marking the nodes the edges correction
#'              should count, or `NULL` when the `edges.correct.attr` control is
#'              unset and every node counts.
#'
#' @param dat Main `netsim_dat` object containing a `networkDynamic` object and
#'        other initialization information passed from [netsim()].
#' @param active The `active` nodal attribute.
#'
#' @return A logical vector the same length as `active`, or `NULL`.
#'
#' @keywords internal
#'
edges_correct_eligible <- function(dat, active) {
  attr.name <- get_control(dat, "edges.correct.attr",
                           override.null.error = TRUE)
  if (is.null(attr.name)) {
    return(NULL)
  }
  if (length(attr.name) != 1 || !is.character(attr.name)) {
    stop("The `edges.correct.attr` control must be a single attribute name.")
  }
  eligible <- get_attr(dat, attr.name)
  if (length(eligible) != length(active)) {
    stop("The nodal attribute `", attr.name, "` named by the ",
         "`edges.correct.attr` control has length ", length(eligible),
         ", but the `active` attribute has length ", length(active), ".")
  }
  !is.na(eligible) & eligible == 1
}


#' @title Adjustment for the Edges Coefficient with Changing Network Size
#'
#' @description Adjusts the edges coefficient in a dynamic network model
#'              simulated in [netsim()] to preserve the mean
#'              degree of nodes in the network. Requires `at >= 2`.
#'              Maintains the `num(.g2)` epi fields (initialized in
#'              [sim_nets_t1()]) for computing the coefficient
#'              adjustment.
#'
#' @details
#' By default the correction counts every active node. That is correct when
#' every active node can form a tie, which is the usual case.
#'
#' It is not correct when a model carries a subpopulation that stays active but
#' is structurally excluded from the network, for example an age band past a
#' sexual-cessation age whose target statistics are all zero, so that `ergm`
#' pins its terms off and no tie incident to those nodes can form. The
#' population the correction sees then grows while the population that can hold
#' an edge does not, and the whole of the adjustment lands on the nodes that
#' can. The `edges.correct.attr` control names a binary nodal attribute
#' identifying the nodes eligible to form ties, and the correction then counts
#' only those.
#'
#' The size of the error is the size of the excluded share. A model whose
#' excluded band grows to a quarter of the population dilutes mean degree among
#' the remainder by the same quarter, and none of it appears in the network
#' diagnostics, because [netdx()] runs before any node has been excluded.
#'
#' @inheritParams recovery.net
#'
#' @inherit recovery.net return
#'
#' @keywords internal
#' @export
#'
edges_correct <- function(dat, at) {

  resimulate.network <- get_control(dat, "resimulate.network")
  groups <- get_param(dat, "groups")
  active <- get_attr(dat, "active")

  if (resimulate.network == TRUE) {
    eligible <- edges_correct_eligible(dat, active)
    use.eligible <- !is.null(eligible)
    if (!use.eligible) {
      eligible <- TRUE
    }

    if (groups == 1) {
      old.num <- if (use.eligible) dat$run$num.elig else dat$run$num
      new.num <- sum(active == 1 & eligible)
      # A run restarted from output saved before this control existed carries
      # no eligible count. Treating the first step as a no-op is right: there
      # is no previous count to compare against.
      if (is.null(old.num)) {
        old.num <- new.num
      }
      adjustment <- log(old.num) - log(new.num)
    }
    if (groups == 2) {
      group <- get_attr(dat, "group")
      old.num.g1 <- if (use.eligible) dat$run$num.elig else dat$run$num
      old.num.g2 <- if (use.eligible) dat$run$num.elig.g2 else dat$run$num.g2
      new.num.g1 <- sum(active == 1 & group == 1 & eligible)
      new.num.g2 <- sum(active == 1 & group == 2 & eligible)
      if (is.null(old.num.g1)) {
        old.num.g1 <- new.num.g1
      }
      if (is.null(old.num.g2)) {
        old.num.g2 <- new.num.g2
      }
      adjustment <-
        log(2 * old.num.g1 * old.num.g2 / (old.num.g1 + old.num.g2)) -
        log(2 * new.num.g1 * new.num.g2 / (new.num.g1 + new.num.g2))
    }

    # An empty count makes the adjustment infinite, and an infinite adjustment
    # added to the edges coefficient makes every proposed tie be rejected for
    # the rest of the run, which looks like a slow collapse rather than an
    # error. Leaving the coefficients alone and saying so is more useful.
    if (!is.finite(adjustment)) {
      warning("edges_correct() computed a non-finite edges adjustment at ",
              "timestep ", at, " and left the edges coefficients unchanged. ",
              "This means a population count reached zero.")
      return(dat)
    }

    for (network in seq_len(dat$num.nw)) {
      # a model-free layer has no coefficients, and its edges do not scale with
      # the population
      if (is_model_free_layer(dat$nwparam[[network]])) {
        next
      }
      dat$nwparam[[network]]$coef.form[1] <-
        dat$nwparam[[network]]$coef.form[1] + adjustment
    }
  }

  return(dat)
}

# Store the current number of nodes in the network or per network group in
# `dat$run`.
# This is used to adjuste the `edges` coefficient of tergm
update_sim_num <- function(dat) {
  active <- get_attr(dat, "active")
  # NULL unless the `edges.correct.attr` control is set, in which case these
  # are the counts `edges_correct()` reads on the next timestep.
  eligible <- edges_correct_eligible(dat, active)
  if (get_param(dat, "groups") == 1) {
    dat$run$num <- sum(active == 1)
    if (!is.null(eligible)) {
      dat$run$num.elig <- sum(active == 1 & eligible)
    }
  } else {
    group <- get_attr(dat, "group")
    dat$run$num <- sum(active == 1 & group == 1)
    dat$run$num.g2 <- sum(active == 1 & group == 2)
    if (!is.null(eligible)) {
      dat$run$num.elig <- sum(active == 1 & group == 1 & eligible)
      dat$run$num.elig.g2 <- sum(active == 1 & group == 2 & eligible)
    }
  }
  return(dat)
}


# Workaround for statnet/ergm#671, to remove with #1148: ergm's term
# initializers read the ergm version from disk unless it is passed to them
set_term_version <- function(control) {
  if (is.null(control$term.options$version)) {
    control$term.options$version <- ergm_version()
  }
  control
}

# The version of the installed ergm, read once per session
ergm_version <- local({
  version <- NULL
  function() {
    if (is.null(version)) {
      version <<- utils::packageVersion("ergm")
    }
    version
  }
})
