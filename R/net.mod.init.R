#' @title Initialization: netsim Module
#'
#' @description This function initializes the main `netsim_dat` class data
#'              object on which data are stored, simulates the initial state of
#'              the networks, and simulates disease status and other attributes.
#'
#' @param x If `control$start == 1`, either a fitted network model object
#'        of class `netest`, a clique layer of class [`netclique`], an
#'        observed network layer of class [`netcensus`], or a list
#'        of such objects. If `control$start > 1`, an object of class
#'        `netsim`. When multiple networks are used, the node sets (including
#'        network size and nodal attributes) are assumed to be the same for
#'        all networks.
#' @param param An `EpiModel` object of class [param.net()].
#' @param init An `EpiModel` object of class [init.net()].
#' @param control An `EpiModel` object of class [control.net()].
#' @param s Simulation number. When restarting, every simulation restarts from
#'        the first simulation of `x`, and a warning is raised (for `s = 1`)
#'        if `x` holds more than one.
#' @details When re-initializing a simulation, the `netsim` object passed
#'          to `initialize.net` must contain the elements `nwparam`, `epi`,
#'          `run`, `coef.form`, and `num.nw`. The parameters are taken from
#'          `param` alone, which must hold all the parameters of the model:
#'          the ones of `x` are not used. The internal `groups` parameter is
#'          restored from the `run` sublist of `x`.
#'
#' @return A `netsim_dat` class main data object.
#'
#' @export
#' @keywords internal
#'
initialize.net <- function(x, param, init, control, s) {

  if (control$start == 1) {

    # Main Data List --------------------------------------------------------
    dat <- create_dat_object(param, init, control)

    # network and stats initialization
    dat <- init_nets(dat, x)

    ## Store current proportions of attr
    if (!is.null(dat$run$nwterms)) {
      dat$run$t1.tab <- get_attr_prop(dat, dat$run$nwterms)
    }

    # simulate first time step
    dat <- sim_nets_t1(dat)
    dat <- summary_nets(dat, at = 1L)

    ## Infection Status and Time
    dat <- init_status.net(dat)

    # Summary Stats -----------------------------------------------------------
    dat <- do.call(control[["prevalence.FUN"]], list(dat, at = 1))

    # Restart/Reinit Simulations ----------------------------------------------
  } else if (control$start > 1) {
    # `netsim` only restarts from objects of the same major.minor version
    check_restart_point_version(attr(x, "version"), "The restart object `x`")

    ## check that required names are present
    required_names <- c("nwparam", "epi", "run", "coef.form", "num.nw")
    missing_names <- setdiff(required_names, names(x))
    if (length(missing_names) > 0) {
      stop(
        "x is missing the following elements required for re-initialization: ",
        paste.and(missing_names)
      )
    }

    # The run state must end at the step before `start`: an earlier `start`
    # would replay steps from a later state, and `truncate_sim()` cuts the epi
    # rows but leaves `run` at the last simulated step
    last_step <- x$run[[1]]$current_timestep
    if (!is.null(last_step) && last_step != control$start - 1) {
      stop(
        "The run state of `x` ended at step ", last_step, ", so the restart ",
        "must have `start = ", last_step + 1, "` (it has ", control$start, ")",
        if (last_step != x$control$nsteps) {
          paste0(
            ". `x` holds ", x$control$nsteps, " steps, as after ",
            "`truncate_sim()`: restart from the object before truncating it"
          )
        },
        ".",
        call. = FALSE
      )
    }

    # every simulation restarts from the first simulation of `x`
    if (length(x$run) > 1 && s == 1) {
      warning(
        "`x` holds ", length(x$run), " simulations: every simulation ",
        "restarts from the first one. Use `get_sims()` or ",
        "`make_restart_point()` to select the simulation to restart from."
      )
    }

    dat <- create_dat_object(
      param = param,
      control = control,
      run = x$run[[1]]
    )

    # The attribute history of `x` is not carried over, so the tracked
    # attributes start again from a full snapshot at `start - 1`
    dat$run$tracking_attrs <- FALSE

    # `groups` is stored in `run` by `init_nets()`
    dat <- set_param(dat, "groups", dat$run$groups)
    check_declared_model(dat, get_attr(dat, "status")[get_attr(dat, "active") == 1])

    dat$num.nw <- x$num.nw

    dat$nwparam <- x$nwparam
    for (network in seq_len(dat$num.nw)) {
      dat$nwparam[[network]]$coef.form <- x$coef.form[[1]][[network]]
    }
    dat$epi <- sapply(x$epi, function(var) var[1])
    names(dat$epi) <- names(x$epi)

    # The prior stats fill the first steps, the new steps are recorded at `at`
    nsteps <- get_control(dat, "nsteps")
    # A tracker that is not recorded again still needs one value per step
    dat$epi <- lapply(dat$epi, padded_vector, size = nsteps)

    epi.by <- get_control(dat, "epi.by", override.null.error = TRUE)
    if (!identical(as.character(epi.by), as.character(x$control$epi.by))) {
      dat$run$epi.by.vals <- NULL
    } else if (!is.null(epi.by) && is.null(x$control$epi.by.vals)) {
      # EpiModel 2.7.0 counted only the values on the starting network, so the
      # earlier counts for the other values that nodes have now are not known:
      # without the counts, prevalence.net() leaves the earlier steps `NA`
      old_vals <- dat$run$epi.by.vals
      vals <- get_attr(dat, epi.by, override.null.error = TRUE)
      dat$run$epi.by.vals <- c(old_vals, setdiff(vals, c(old_vals, NA)))
    }

    dat$stats <- list()
    if (get_control(dat, "save.nwstats")) {
      dat$stats$nwstats <- vector("list", dat$num.nw)
      for (nw in seq_len(dat$num.nw)) {
        if (is.data.frame(x$stats$nwstats[[1]][[nw]])) {
          dat$stats$nwstats[[nw]] <- x$stats$nwstats[[1]][[nw]] |>
            apply(1, c, simplify = FALSE)
        } else {
          dat$stats$nwstats[[nw]] <- list()
        }
        dat$stats$nwstats[[nw]] <- padded_vector(dat$stats$nwstats[[nw]], nsteps)
      }
    }

    # A simulation without transmissions holds an empty `tibble`, which is not
    # carried over: binding it first would make the transmission matrix a
    # `tibble` too
    if (get_control(dat, "save.transmat") &&
          is.data.frame(x$stats$transmat[[1]]) &&
          nrow(x$stats$transmat[[1]]) > 0) {
      dat$stats$transmat <- padded_vector(list(x$stats$transmat[[1]]), nsteps)
    }
  }

  return(dat)
}


#' @title Disease Status Initialization Module for netsim
#'
#' @description This function sets the initial disease status on the
#'              network given the specified initial conditions.
#'
#' @inheritParams recovery.net
#'
#' @details
#' This internal function sets, either randomly or deterministically, the nodes
#' that are infected at \eqn{t_1}, the starting time of network simulations. If
#' the number to be initially infected is passed, this function sets the initial
#' number infected based on the number specified, either as a set of random
#' draws from a binomial distribution or as the exact number specified. In
#' either case, the specific nodes infected are a random sample from the
#' network. In contrast, a set of specific nodes may be infected by passing a
#' vector containing the status of each node to [netsim()].
#'
#' In built-in models, the initially infected nodes were infected at step 1 or
#' earlier. Unless [init.net()] holds an `infTime.vector`, their infection time
#' is 1 minus a random number of steps since infection. This number is drawn
#' from a geometric distribution with the probability of leaving infection per
#' step, from recovery (`rec.rate`) and, with vital dynamics, departure
#' (`di.rate`). In two-group models, nodes in group 2 use `rec.rate.g2` and
#' `di.rate.g2`. If this probability is 0, the infection time is instead a uniform
#' draw over as many steps as the simulation has, the last of them step 1. In
#' models with `type = NULL`, the infection time is step 1.
#'
#' @inherit recovery.net return
#'
#' @seealso This is an initialization module for [netsim()].
#'
#' @export
#' @keywords netMod internal
#'
init_status.net <- function(dat) {

  type <- get_control(dat, "type", override.null.error = TRUE)
  type <- if (is.null(type)) "None" else type

  nsteps <- get_control(dat, "nsteps")
  tergmLite <- get_control(dat, "tergmLite")
  vital <- get_param(dat, "vital")
  groups <- get_param(dat, "groups")
  status.vector <- get_init(dat, "status.vector", override.null.error = TRUE)

  # Variables ---------------------------------------------------------------
  num <- sum(get_attr(dat, "active") == 1)

  if (groups == 2) {
    group <- get_attr(dat, "group")
    if (!all(group %in% c(1, 2))) {
      stop(
        "When using the `group` attribute, the only authorized values",
        " are 1 and 2.\n",
        "The values found were: ", paste0(unique(group), collapse = ", ")
      )
    }
  } else {
    group <- rep(1, num)
  }

  statOnNw <- "status" %in% dat$run$nwterms

  # Status ------------------------------------------------------------------

  ## Status passed on input network
  if (statOnNw == FALSE) {
    if (!is.null(status.vector)) {
      status <- status.vector
      # New states cannot be assigned to a factor
      if (is.factor(status) && length(declared_transitions(dat$control)) > 0) {
        status <- as.character(status)
      }
    } else {
      # the initial numbers are read only here, where they are needed, so that
      # a missing one stops with an error naming it
      status <- rep("s", num)
      status[sample_ids(which(group == 1), size = get_init(dat, "i.num"))] <- "i"
      if (groups == 2) {
        status[sample_ids(which(group == 2),
                          size = get_init(dat, "i.num.g2"))] <- "i"
      }
      # Other states of the model, from those still susceptible. Only a model
      # with a built-in type needs a number for every one
      for (state in setdiff(get_model_states(dat), c("s", "i"))) {
        for (g in sort(unique(group))) {
          size <- get_init(dat, paste0(state, ".num", group_suffix(g)),
                           override.null.error = type == "None")
          if (!is.null(size)) {
            status[sample_ids(which(group == g & status == "s"), size = size)] <- state
          }
        }
      }
    }
    dat <- set_attr(dat, "status", status)
  } else {
    status <- get_attr(dat, "status") # already copied in copy_nwattr_to_datattr
  }
  check_declared_model(dat, status)


  ## Set up TEA status
  if (tergmLite == FALSE) {
    if (statOnNw == FALSE) {
      for (net_index in seq_len(dat$num.nw)) {
        net <- get_network(dat, network = net_index)
        net <- set_vertex_attribute(net, "status", status)
        dat <- set_network(dat, net, network = net_index)
      }
    }

    for (net_index in seq_len(dat$num.nw)) {
      net <- get_network(dat, network = net_index)
      net <- activate.vertex.attribute(
        net,
        prefix = "testatus",
        value = status,
        onset = 1,
        terminus = Inf
      )
      dat <- set_network(dat, net, network = net_index)
    }
  }


  # Infection Time ----------------------------------------------------------
  ## Set up inf.time vector
  if (type == "None") {
    infTime <- rep(NA, num)
    idsInf <- which(status %in% get_infected_states(dat))
    infTime[idsInf] <- 1
    dat <- set_attr(dat, "infTime", infTime)
  } else {
    idsInf <- which(status == "i")
    infTime <- rep(NA, length(status))
    infTime.vector <- get_init(dat, "infTime.vector",
                               override.null.error = TRUE)
    # When the network status overrides `status.vector` and infects other nodes,
    # these times are not theirs
    if (statOnNw == TRUE && !is.null(status.vector) &&
          !identical(status.vector %in% "i", status %in% "i")) {
      infTime.vector <- NULL
    }

    if (!is.null(infTime.vector)) {
      infTime <- infTime.vector
    } else {
      # Probability per time step of leaving infection, by recovery or
      # departure, at the rates of each group. A rate by duration of infection
      # enters through the mean of its values per time step
      group_rate <- function(name, suffix) {
        rate <- get_param(dat, paste0(name, suffix), override.null.error = TRUE)
        # one-group parameters, which `skip.check` allows, apply to both groups
        rate <- if (is.null(rate)) get_param(dat, name) else rate
        mean(as_duration_vector(rate))
      }
      suffixes <- if (groups == 2) c("", ".g2") else ""
      leave.prob <- vapply(suffixes, function(suffix) {
        rec.rate <- if (type == "SI") 0 else group_rate("rec.rate", suffix)
        di.rate <- if (vital == TRUE) group_rate("di.rate", suffix) else 0
        di.rate + (1 - di.rate) * rec.rate
      }, numeric(1))
      leave.prob <- leave.prob[1 + (group[idsInf] == 2)]

      # infTime is a geometric draw over the duration of infection. The latest
      # infTime is 1, since `rgeom()` starts at 0
      idsGeom <- idsInf[leave.prob > 0]
      infTime[idsGeom] <- -rgeom(n = length(idsGeom),
                                 prob = leave.prob[leave.prob > 0]) + 1
      # if no recovery or departure, infTime is a uniform draw over the number
      # of sim time steps
      idsUnif <- idsInf[leave.prob == 0]
      infTime[idsUnif] <- ssample(1:(-nsteps + 2), length(idsUnif), replace = TRUE)
    }

    dat <- set_attr(dat, "infTime", infTime)
  }

  return(dat)
}

#' @title Network Data and Stats Initialization
#'
#' @description This function initializes the network data and stats on the main
#'              `netsim_dat` class data object.
#'
#' @param dat A main data object of class `netsim_dat` obtained from
#'        [create_dat_object()], including the `control`
#'        argument.
#' @param x Either a fitted network model object of class `netest`, a clique
#'        layer of class [`netclique`], an observed network layer of class
#'        [`netcensus`], or a list of such objects.
#'
#' @return A `netsim_dat` class main data object with network data and
#'         stats initialized.
#'
#' @export
#' @keywords internal
#'
init_nets <- function(dat, x) {
  if (inherits(x, c("netest", "netclique", "netcensus"))) {
    x <- list(x)
  }

  ## initialize network data on dat object
  dat$num.nw <- length(x)
  dat$nwparam <- lapply(x, function(y) {
    out <- y[!(names(y) %in% c("fit", "newnetwork"))]
    # a model-free layer keeps its class, which is how the per-layer code knows to
    # skip the network simulation and the edges correction for it
    if (is_model_free_layer(y)) {
      class(out) <- class(y)
    }
    # a dynamic census is read step by step under tergmLite, so the observed
    # object stays with the layer's parameters
    if (is_census_layer(y) && isTRUE(y$dynamic)) {
      out$census.nw <- y$newnetwork
    }
    out
  })
  nws <- lapply(x, `[[`, "newnetwork")
  nw <- nws[[1]]
  if (get_control(dat, "tergmLite") == TRUE) {
    dat$run$el <- lapply(seq_along(nws), function(network) {
      if (is_census_layer(x[[network]]) && isTRUE(x[[network]]$dynamic)) {
        census_edgelist_at(nws[[network]], at = 1L)
      } else {
        as.edgelist(nws[[network]])
      }
    })
    # modules may read the layers by the names given to them in the list
    names(dat$run$el) <- names(nws)
    dat$run$net_attr <- lapply(nws, get_network_attributes)
  } else {
    dat$run$nw <- nws
  }

  # Nodal Attributes --------------------------------------------------------

  # Standard attributes
  num <- network.size(nw)
  dat <- append_core_attr(dat, 1, num)

  # `groups` is stored in `run` to restore it when restarting
  dat$run$groups <- length(unique(get_vertex_attribute(nw, "group")))
  dat <- set_param(dat, "groups", dat$run$groups)

  ## Pull attr on nw to dat$run$attr
  dat <- copy_nwattr_to_datattr(dat, nw)

  ## record names of relevant vertex attributes
  dat$run$nwterms <- get_network_term_attr(nw)

  ## nodal attributes are read from the first layer's network; a census
  ## layer's vertex attributes are part of the observed data, so those it
  ## holds that the first layer lacks are copied from it, wherever it sits in
  ## the layer list. An attribute on both must agree.
  for (network in seq_len(dat$num.nw)[-1]) {
    if (!is_census_layer(x[[network]])) {
      next
    }
    dat <- copy_census_attrs(dat, nws[[network]], network)
  }

  ## a clique layer's grouping attribute may be set on its own network only, so copy
  ## it from there for the arrival rules to read. When the first layer has
  ## it too, the two must agree, or the arrival rules would place new nodes
  ## by groups the clique edges do not follow. The running maximum of its
  ## ids, from which the "new" arrival rule draws, starts from the ids here.
  for (network in seq_len(dat$num.nw)) {
    group.attr <- dat$nwparam[[network]]$group.attr
    if (is.null(group.attr)) {
      next
    }
    layer.group <- get_vertex_attribute(nws[[network]], group.attr)
    group <- get_attr(dat, group.attr, override.null.error = TRUE)
    if (is.null(group)) {
      dat <- set_attr(dat, group.attr, layer.group)
      dat$run$nwterms <- union(dat$run$nwterms, group.attr)
    } else if (!identical(is.na(group), is.na(layer.group)) ||
                 any(group != layer.group, na.rm = TRUE)) {
      stop("The `", group.attr, "` attribute on the network of layer 1 ",
           "differs from the grouping attribute of clique layer ", network,
           ". Set the same values on both networks, or remove the attribute ",
           "from the network of layer 1 so that it is taken from the clique ",
           "layer.", call. = FALSE)
    }
    dat <- record_group_ids(dat, group.attr, get_attr(dat, group.attr))
  }

  ## initialize stats data structure
  if (get_control(dat, "save.nwstats") == TRUE) {
    if (get_control(dat, "resimulate.network") == TRUE) {
      dat$stats$nwstats <- rep(list(padded_vector(list(), get_control(dat, "nsteps"))),
                               length.out = length(dat$nwparam))
    } else {
      dat$stats$nwstats <- rep(list(list()), length.out = length(dat$nwparam))
    }
  }

  return(dat)
}

#' @title Helper to use a `data.frame` to initialize some attributes
#'
#' @description Uses `dat$init$init_attr` to overwrite some attributes of the
#' nodes at initialization
#'
#' @details
#' If an `init_attr` `data.frame` is present in `dat$init`, use it to overwrite
#' the attributes it contains.
#' `init_attr` must have a number of rows equal to the number of nodes in the
#' model as the attributes will be overwritten one to one, ensuring the correct
#' ordering.
#' `init_attr` columns MUST have a corresponding attribute already initialized.
#' See "R/default_attributes.R" for adding new attributes to the model.
#' `init_attr` is removed from `dat$init` at the end of the function to free up
#' its memory.
#'
#' @inheritParams recovery.net
#' @inherit recovery.net return
#'
#' @export
#'
overwrite_attrs <- function(dat) {
  init_attr <- get_init(dat, "init_attr", override.null.error = TRUE)
  if (is.null(init_attr)) {
    return(dat)
  }
  message("init_attr used for initialization of attributes")

  status <- get_attr(dat, "status")
  if (nrow(init_attr) != length(status)) {
    stop("init_attr should contains the same number of nodes as the model")
  }

  new_attrs <- setdiff(names(init_attr), names(get_attr_list(dat)))
  if (length(new_attrs) > 0) {
    stop(
      "Some attributes in `init_attr` are not present in `dat`: ",
      paste0(new_attrs, collapse = " ,")
    )
  }

  core_attrs <- c("active", "entrTime", "exitTime", "unique_id")
  for (attr_name in setdiff(names(init_attr), core_attrs)) {
    dat <- set_attr(dat, attr_name, init_attr[[attr_name]])
  }

  dat$init$init_attr <- NULL
  dat
}
