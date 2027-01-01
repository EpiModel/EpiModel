
#' @title Recovery: netsim Module
#'
#' @description This function simulates recovery from the infected state
#'              either to a distinct recovered state (SIR model type) or back
#'              to a susceptible state (SIS model type), for use in
#'              [netsim()].
#'
#' @param dat Main `netsim_dat` object containing a `networkDynamic`
#'        object and other initialization information passed from
#'        [netsim()].
#' @param at Current time step.
#'
#' @section Recovery in the Step of Infection:
#' In the default module order, infection runs before recovery within a time
#' step, and every active infected node is eligible to recover, including the
#' nodes infected earlier in that step. A node can therefore be infected and
#' recover in the same step. It never transmits that infection, since the
#' infection module has already run. It is counted in both `si.flow` and the
#' recovery flow (`ir.flow` or `is.flow`), but not in `i.num`, since the
#' compartment sizes are counted at the end of the step. The `.g2` outputs of
#' two-group models work the same way.
#'
#' With a constant `rec.rate`, this happens to a share `rec.rate` of new
#' infections. Departures aside, a node infected during the simulation can
#' then transmit for `1 / rec.rate - 1` time steps on average, not
#' `1 / rec.rate`. In group 2 of a two-group model, `rec.rate.g2` takes the
#' place of `rec.rate`. With a [by_infection_duration()] recovery rate, the
#' first value applies both in the step of infection and in the next one, so
#' with a first value of 0 no node recovers before the second step after its
#' infection.
#'
#' Extension models often prevent this with a `statusTime` attribute, which
#' holds the step of a node's last status change, by requiring
#' `statusTime < at` for the next change. To do the same here, replace this
#' module with a custom one that requires `infTime < at`, as in the
#' `recovery.net` example, which is for a one-group SIS model with a constant
#' `rec.rate` and no vital dynamics. A custom recovery module needs
#' `type = NULL` in [control.net()], where the infection module, and the
#' arrival and departure modules of a model with vital dynamics, must then be
#' given as well. The built-in modules no longer track recovered nodes with
#' `type = NULL`, so a custom SIR model must also record `r.num` and, with
#' vital dynamics, simulate the departures of recovered nodes. A module built
#' with [net_transitions()] applies the same rule without custom code, and the
#' built-in modules then track every state in it.
#'
#' @return The updated `netsim_dat` main list object.
#'
#' @export
#' @keywords internal
#'
#' @examples
#' \donttest{
#' # SIS recovery module in which a node cannot recover in the step it was
#' # infected
#' recov_next_step <- function(dat, at) {
#'   active <- get_attr(dat, "active")
#'   status <- get_attr(dat, "status")
#'   infTime <- get_attr(dat, "infTime")
#'   rec.rate <- get_param(dat, "rec.rate")
#'
#'   idsElig <- which(active == 1 & status == "i" & infTime < at)
#'   idsRecov <- idsElig[rbinom(length(idsElig), 1, rec.rate) == 1]
#'   status[idsRecov] <- "s"
#'
#'   dat <- set_attr(dat, "status", status)
#'   dat <- set_epi(dat, "is.flow", length(idsRecov))
#'   return(dat)
#' }
#'
#' nw <- network_initialize(n = 100)
#' est <- netest(nw, formation = ~edges, target.stats = 50,
#'               coef.diss = dissolution_coefs(~offset(edges), 20),
#'               verbose = FALSE)
#' param <- param.net(inf.prob = 0.4, act.rate = 2, rec.rate = 0.1)
#' init <- init.net(i.num = 10)
#' control <- control.net(type = NULL, nsteps = 50, nsims = 1,
#'                        infection.FUN = infection.net,
#'                        recovery.FUN = recov_next_step,
#'                        verbose = FALSE)
#' sim <- netsim(est, param, init, control)
#' sim
#' }
#'
recovery.net <- function(dat, at) {

  ## Only run with SIR/SIS
  type <- get_control(dat, "type", override.null.error = TRUE)
  type <- if (is.null(type)) "None" else type

  if (!(type %in% c("SIR", "SIS"))) {
    return(dat)
  }

  # Variables ---------------------------------------------------------------
  active <- get_attr(dat, "active")
  status <- get_attr(dat, "status")
  infTime <- get_attr(dat, "infTime")
  recovState <- ifelse(type == "SIR", "r", "s")

  rec.rate <- get_param(dat, "rec.rate")

  nRecov <- 0
  idsElig <- which(active == 1 & status == "i")
  nElig <- length(idsElig)


  # Recovery Rate by Duration of Infection ----------------------------------
  infDur <- at - infTime[idsElig]
  infDur[infDur == 0] <- 1
  ratesElig <- infection_duration_value(rec.rate, infDur, "rec.rate")


  # Process -----------------------------------------------------------------
  if (nElig > 0) {
    vecRecov <- which(rbinom(nElig, 1, ratesElig) == 1)
    if (length(vecRecov) > 0) {
      idsRecov <- idsElig[vecRecov]
      nRecov <- length(idsRecov)
      status[idsRecov] <- recovState
    }
  }
  dat <- set_attr(dat, "status", status)

  # Output ------------------------------------------------------------------
  outName <- ifelse(type == "SIR", "ir.flow", "is.flow")
  dat <- set_epi(dat, outName, nRecov)

  return(dat)
}

#' @title Recovery: netsim Module
#'
#' @description This function simulates recovery from the infected state
#'              either to a distinct recovered state (SIR model type) or back
#'              to a susceptible state (SIS model type), for use in
#'              [netsim()].
#'
#' @inheritParams recovery.net
#'
#' @inheritSection recovery.net Recovery in the Step of Infection
#'
#' @inherit recovery.net return
#'
#' @export
#' @keywords internal
#'
recovery.2g.net <- function(dat, at) {

  ## Only run with SIR/SIS
  type <- get_control(dat, "type", override.null.error = TRUE)
  type <- if (is.null(type)) "None" else type

  if (!(type %in% c("SIR", "SIS"))) {
    return(dat)
  }

  # Variables ---------------------------------------------------------------
  active <- get_attr(dat, "active")
  status <- get_attr(dat, "status")
  infTime <- get_attr(dat, "infTime")
  group <- get_attr(dat, "group")
  recovState <- ifelse(type == "SIR", "r", "s")

  rec.rate <- get_param(dat, "rec.rate")
  rec.rate.g2 <- get_param(dat, "rec.rate.g2")

  nRecov <- nRecovG2 <- 0
  idsElig <- which(active == 1 & status == "i")
  nElig <- length(idsElig)

  # Recovery Rate by Duration of Infection ----------------------------------
  infDur <- at - infTime[idsElig]
  infDur[infDur == 0] <- 1
  gElig <- group[idsElig]
  ratesElig <- infection_duration_value(rec.rate, infDur, "rec.rate")
  if (!is.null(rec.rate.g2)) {
    g2 <- which(gElig == 2)
    ratesElig[g2] <- infection_duration_value(rec.rate.g2, infDur[g2],
                                              "rec.rate.g2")
  }


  # Process -----------------------------------------------------------------
  if (nElig > 0) {
    vecRecov <- which(rbinom(nElig, 1, ratesElig) == 1)
    if (length(vecRecov) > 0) {
      idsRecov <- idsElig[vecRecov]
      nRecov <- sum(group[idsRecov] == 1)
      nRecovG2 <- sum(group[idsRecov] == 2)
      status[idsRecov] <- recovState
    }
  }
  dat <- set_attr(dat, "status", status)

  # Output ------------------------------------------------------------------
  outName <- ifelse(type == "SIR", "ir.flow", "is.flow")
  outName[2] <- paste0(outName, ".g2")

  dat <- set_epi(dat, outName[1], nRecov)
  dat <- set_epi(dat, outName[2], nRecovG2)


  return(dat)
}
