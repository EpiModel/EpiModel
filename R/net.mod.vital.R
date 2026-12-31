#' @title Departures: netsim Module
#'
#' @description This function simulates departure for use in [netsim]
#'        simulations.
#'
#' @details
#' People in each state depart at the rate of that state, `ds.rate` for `"s"` and
#' `di.rate` for `"i"`, and are counted in `ds.flow` and `di.flow`. The states are
#' those of the model `type`, or those declared with [net_transitions()], where the
#' names follow the same pattern, such as `de.rate` and `de.flow` for `"e"`.
#'
#' @inheritParams recovery.net
#'
#' @inherit recovery.net return
#'
#' @seealso [netsim()]
#'
#' @export
#' @keywords netMod internal
#'
departures.net <- function(dat, at) {

  # Conditions --------------------------------------------------------------
  check_departure_rates(dat)
  vital <- get_param(dat, "vital")
  if (vital == FALSE) {
    return(dat)
  }

  active <- get_attr(dat, "active")
  status <- get_attr(dat, "status")
  exitTime <- get_attr(dat, "exitTime")

  # Departures from each state ----------------------------------------------
  for (state in get_model_states(dat)) {
    rate <- get_param(dat, paste0("d", state, ".rate"))
    idsElig <- which(active == 1 & status == state)
    idsDpt <- idsElig[which(rbinom(length(idsElig), 1, rate) == 1)]
    active[idsDpt] <- 0
    exitTime[idsDpt] <- at
    dat <- set_epi(dat, paste0("d", state, ".flow"), as.numeric(length(idsDpt)))
  }

  # Output ------------------------------------------------------------------
  dat <- set_attr(dat, "active", active)
  dat <- set_attr(dat, "exitTime", exitTime)

  return(dat)
}


#' @title Arrivals: netsim Module
#'
#' @description This function simulates new arrivals into the network
#'   for use in [netsim()] simulations.
#'
#' @inheritParams recovery.net
#'
#' @inherit recovery.net return
#'
#' @seealso [netsim()]
#'
#' @export
#' @keywords netMod internal
#'
arrivals.net <- function(dat, at) {

  # Conditions --------------------------------------------------------------
  vital <- get_param(dat, "vital")
  if (vital == FALSE) {
    return(dat)
  }

  # Variables ---------------------------------------------------------------
  a.rate <- get_param(dat, "a.rate")
  index <- at - 1
  nOld <- get_epi(dat, "num", index)
  nArrivals <- 0

  # Add Nodes ---------------------------------------------------------------
  if (nOld > 0) {
    nArrivals <- rbinom(1, nOld, a.rate)
    if (nArrivals > 0) {
      dat <- append_core_attr(dat, at, nArrivals)
      dat <- append_attr(dat, "status", "s", nArrivals)
      dat <- append_attr(dat, "infTime", NA, nArrivals)
    }
  }

  # Output ------------------------------------------------------------------
  dat <- set_epi(dat, "a.flow", nArrivals)

  return(dat)
}


#' @title Departures: netsim Module
#'
#' @description This function simulates departure for use in [netsim]
#'        simulations.
#'
#' @details
#' People in each state depart at the rate of that state, `ds.rate` for `"s"` and
#' `di.rate` for `"i"`, and are counted in `ds.flow` and `di.flow`. The states are
#' those of the model `type`, or those declared with [net_transitions()], where the
#' names follow the same pattern, such as `de.rate` and `de.flow` for `"e"`.
#'
#' @inheritParams recovery.net
#'
#' @inherit recovery.net return
#'
#' @seealso [netsim()]
#'
#' @export
#' @keywords netMod internal
#'
departures.2g.net <- function(dat, at) {

  # Conditions --------------------------------------------------------------
  check_departure_rates(dat)
  vital <- get_param(dat, "vital")
  if (vital == FALSE) {
    return(dat)
  }

  # Variables ---------------------------------------------------------------
  active <- get_attr(dat, "active")
  status <- get_attr(dat, "status")
  exitTime <- get_attr(dat, "exitTime")
  group <- match(get_attr(dat, "group"), 1:2)
  states <- get_model_states(dat)
  nDepartures <- matrix(0, nrow = length(states), ncol = 2, dimnames = list(states, NULL))

  # Departures from each state ----------------------------------------------
  for (state in states) {
    rates <- c(get_param(dat, paste0("d", state, ".rate")),
               get_param(dat, paste0("d", state, ".rate.g2")))
    idsElig <- which(active == 1 & status == state)
    idsDpt <- idsElig[which(rbinom(length(idsElig), 1, rates[group[idsElig]]) == 1)]
    active[idsDpt] <- 0
    exitTime[idsDpt] <- at
    nDepartures[state, ] <- tabulate(group[idsDpt], nbins = 2)
  }

  # Output ------------------------------------------------------------------
  dat <- set_attr(dat, "active", active)
  dat <- set_attr(dat, "exitTime", exitTime)

  for (g in 1:2) {
    for (state in states) {
      dat <- set_epi(dat, paste0("d", state, ".flow", group_suffix(g)), nDepartures[state, g])
    }
  }
  return(dat)
}


#' @title Arrivals: netsim Module
#'
#' @description This function simulates new arrivals into the network
#'   for use in [netsim()] simulations.
#'
#' @inheritParams recovery.net
#'
#' @inherit recovery.net return
#'
#' @seealso [netsim()]
#'
#' @export
#' @keywords netMod internal
#'
arrivals.2g.net <- function(dat, at) {

  # Conditions --------------------------------------------------------------
  vital <- get_param(dat, "vital")
  if (vital == FALSE) {
    return(dat)
  }

  # Variables ---------------------------------------------------------------
  a.rate <- get_param(dat, "a.rate")
  a.rate.g2 <- get_param(dat, "a.rate.g2")
  index <- at - 1
  nOld <- get_epi(dat, "num", index)
  nOldG2 <- get_epi(dat, "num.g2", index)
  totArr <- nArrivals <- nArrivalsG2 <- 0

  # Add Nodes ---------------------------------------------------------------
  if (nOld > 0) {

    if (is.na(a.rate.g2)) {
      nArrivals <- rbinom(1, nOld, a.rate)
      nArrivalsG2 <- rbinom(1, nOld, a.rate)
      totArr <- nArrivals + nArrivalsG2
    } else {
      nArrivals <- rbinom(1, nOld, a.rate)
      nArrivalsG2 <- rbinom(1, nOldG2, a.rate.g2)
      totArr <- nArrivals + nArrivalsG2
    }

    if (totArr > 0) {
      dat <- append_core_attr(dat, at, totArr)
      dat <- append_attr(dat, "group", 1, nArrivals)
      dat <- append_attr(dat, "group", 2, nArrivalsG2)
      dat <- append_attr(dat, "status", "s", totArr)
      dat <- append_attr(dat, "infTime", NA, totArr)
    }
  }

  # Output ------------------------------------------------------------------
  dat <- set_epi(dat, "a.flow", nArrivals)
  dat <- set_epi(dat, "a.flow.g2", nArrivalsG2)

  return(dat)
}
