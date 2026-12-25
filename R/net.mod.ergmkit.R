check_ergmkit_control <- function(ergmkit, tergmLite) {
  if (!isTRUE(ergmkit) && !isFALSE(ergmkit)) {
    stop("`ergmkit` must be TRUE or FALSE.")
  }
  if (ergmkit && !isTRUE(tergmLite)) {
    stop("`ergmkit = TRUE` requires `tergmLite = TRUE`.")
  }
}

ergmkit_config <- function(dat, network, nwparam) {
  network_attributes <- dat$run$net_attr[[network]]
  if (isTRUE(network_attributes$directed) || !identical(network_attributes$bipartite, FALSE) ||
      isTRUE(network_attributes$loops)) {
    stop("ergmkit requires an undirected, non-bipartite network without loops (layer ", network, ").")
  }

  node_attributes <- get_attr_list(dat)
  formation <- ergmkit::ergm_spec(nwparam$formation, node_attributes, nwparam$constraints)
  has_persistence <- nwparam$coef.diss$duration[1] > 1
  persistence <- if (has_persistence) {
    ergmkit::ergm_spec(nwparam$coef.diss$dissolution, node_attributes)
  }

  control <- get_network_control(dat, network, "ergmkit.control", override.null.error = TRUE)
  if (is.null(control)) {
    control <- ergmkit::as_stergm_control(
      get_network_control(dat, network, "set.control.tergm"),
      discordance_fraction = if (!has_persistence) 0
    )
  }

  list(
    formation = formation,
    persistence = persistence,
    attribute_names = unique(c(
      vapply(formation$definition$attributes, `[[`, "", "name"),
      vapply(persistence$definition$attributes, `[[`, "", "name")
    )),
    formation_index = ergmkit::spec_coef_index(formation, nwparam$coef.form),
    persistence_index = if (has_persistence) {
      ergmkit::spec_coef_index(persistence, nwparam$coef.diss$coef.adj)
    },
    control = control
  )
}

simulate_dat_ergmkit <- function(dat, at, network, nsteps) {
  nwparam <- get_nwparam(dat, network = network)
  edgelist <- dat$run$el[[network]]
  n_nodes <- dat$run$net_attr[[network]][["n"]]
  track_duration <- get_network_control(dat, network, "tergmLite.track.duration")

  if (is.null(dat$ergmkit_models)) {
    dat$ergmkit_models <- vector("list", dat$num.nw)
  }
  cached <- dat$ergmkit_models[[network]]
  config <- if (is.null(cached)) ergmkit_config(dat, network, nwparam) else cached$config
  node_attributes <- get_attr_list(dat, config$attribute_names)
  formation_coefs <- numeric(length(config$formation$names))
  formation_coefs[config$formation_index] <- nwparam$coef.form
  persistence_coefs <- if (!is.null(config$persistence)) {
    coefficients <- numeric(length(config$persistence$names))
    coefficients[config$persistence_index] <- nwparam$coef.diss$coef.adj
    coefficients
  }

  model <- cached$model
  if (is.null(model)) {
    model <- ergmkit::compile_stergm(
      edgelist, n_nodes, config$formation, config$persistence,
      formation_coefs, persistence_coefs, node_attributes, config$control
    )
    dat$ergmkit_models[[network]] <- list(config = config, model = model)
  } else {
    ergmkit::compiled_sync(model, n_nodes, node_attributes, edgelist)
    ergmkit::compiled_set_coefs(model, formation_coefs, persistence_coefs)
  }

  if (track_duration) {
    lasttoggle <- dat$run$net_attr[[network]][["lasttoggle"]]
    next_edgelist <- edgelist
    for (step in seq_len(nsteps)) {
      previous_edgelist <- next_edgelist
      next_edgelist <- ergmkit::compiled_step(model)
      lasttoggle <- ergmkit_lasttoggle(lasttoggle, previous_edgelist, next_edgelist, at + step - 1L)
    }
    dat$run$net_attr[[network]][["lasttoggle"]] <- lasttoggle
    dat$run$net_attr[[network]][["time"]] <- at + nsteps - 1L
  } else {
    next_edgelist <- ergmkit::compiled_step(model, n_steps = nsteps)
  }

  edgelist_attributes <- attributes(edgelist)
  edgelist_attributes$dim <- dim(next_edgelist)
  edgelist_attributes$dimnames <- NULL
  attributes(next_edgelist) <- edgelist_attributes
  dat$run$el[[network]] <- next_edgelist
  dat
}

ergmkit_lasttoggle <- function(lasttoggle, previous_edgelist, next_edgelist, at) {
  edge_keys <- function(edgelist) paste(edgelist[, 1L], edgelist[, 2L], sep = ":", recycle0 = TRUE)
  previous_keys <- edge_keys(previous_edgelist)
  next_keys <- edge_keys(next_edgelist)
  toggled <- rbind(
    previous_edgelist[!previous_keys %in% next_keys, , drop = FALSE],
    next_edgelist[!next_keys %in% previous_keys, , drop = FALSE]
  )
  unchanged <- !edge_keys(lasttoggle) %in% edge_keys(toggled)
  rbind(lasttoggle[unchanged, , drop = FALSE], cbind(toggled, rep.int(at, nrow(toggled))))
}
