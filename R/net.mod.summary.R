#' @title Extract Summary Statistics of Networks Used in netsim
#'
#' @description This function calls `summary` on each network being
#'              simulated in `netsim`, provided `save.nwstats` and
#'              `resimulate.network` are both `TRUE`. It records the
#'              statistics represented by `nwstats.formula` in
#'              `dat$stats$nwstats`, where `dat` is the main
#'              `netsim_dat` class object.
#'
#' @inheritParams recovery.net
#'
#' @inherit recovery.net return
#'
#' @export
#' @keywords netUtils internal
#'
summary_nets <- function(dat, at) {
  if (!get_control(dat, "save.nwstats") ||
        !get_control(dat, "resimulate.network")) {
    return(dat)
  }

  for (network in seq_len(dat$num.nw)) {
    dat$stats$nwstats[[network]][[at]] <- if (is_empty_network(dat, network, at)) {
      empty_nwstats(dat, network, at)
    } else {
      formula_nwstats(dat, network, at)
    }
  }

  return(dat)
}

# The statistics of the `nwstats.formula` of a network at step `at`
formula_nwstats <- function(dat, network, at) {
  if (is_model_free_layer(get_nwparam(dat, network = network))) {
    return(model_free_nwstats(dat, network, at))
  }
  nwstats <- summary(
    get_network_control(dat, network, "nwstats.formula"),
    basis = get_network(dat, network = network),
    at = at, # needed for networkDynamic case
    dynamic = TRUE,
    term.options = get_network_control(
      dat,
      network,
      "set.control.tergm"
    )$term.options
  )
  if (is(nwstats, "matrix")) {
    nwstats[, !duplicated(colnames(nwstats)), drop = TRUE]
  } else {
    nwstats[!duplicated(names(nwstats))]
  }
}

# The same once everyone has departed. A term that uses a nodal attribute then
# stops, since a network without nodes has no attributes: in that case, use 0 for
# every statistic recorded so far. They can differ between steps, since a term
# may have one for each value of the attribute that somebody has.
empty_nwstats <- function(dat, network, at) {
  tryCatch(
    formula_nwstats(dat, network, at),
    error = function(e) {
      stats <- unique(unlist(lapply(dat$stats$nwstats[[network]], names)))
      if (is.null(stats)) {
        stop(e)
      }
      structure(numeric(length(stats)), names = stats)
    }
  )
}

# Whether nobody is active on the network at step `at`
is_empty_network <- function(dat, network, at) {
  if (get_control(dat, "tergmLite")) {
    return(isTRUE(attr(get_edgelist(dat, network), "n") == 0))
  }
  nw <- get_network(dat, network = network)
  !any(networkDynamic::is.active(nw, at = at, v = seq_len(network.size(nw))))
}
