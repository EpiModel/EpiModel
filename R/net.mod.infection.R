
#' @title Primary Infection Module for netsim
#'
#' @description This function simulates the main infection process given the
#'              current state of the partnerships and disease in the system.
#'
#' @inheritParams recovery.net
#'
#' @details
#' The main steps in this infection module are as follows:
#'
#'  1. Get IDs for current infected and susceptible nodes given the current
#'     disease status.
#'  2. Call [discord_edgelist()] to get the current discordant
#'     edgelist given step 1.
#'  3. Determine the transmission rates (e.g., as a function of group).
#'  4. Pull the number of acts per partnership in a time step from the
#'     `act.rate` parameter.
#'  5. Calculate the final transmission probabilities given the transmission
#'     rates and act rates.
#'  6. Randomly transmit on the discordant edgelist.
#'  7. Conduct bookkeeping for new infections to update status on the nodes
#'     and calculate disease incidence. The new status is the `infected.status`
#'     of [control.net()], `"i"` by default. The incidence is saved as `si.flow`,
#'     or as `se.flow` when the new status is `"e"`.
#'
#' @inherit recovery.net return
#'
#' @export
#' @keywords netMod internal
#'
#' @seealso [discord_edgelist()] is used within `infection.net`
#' to obtain a discordant edgelist.
#'
infection.net <- function(dat, at) {

  # Variables ---------------------------------------------------------------
  active <- get_attr(dat, "active")
  status <- get_attr(dat, "status")
  infTime <- get_attr(dat, "infTime")
  infected.status <- get_infected_status(dat)

  inf.prob <- get_param(dat, "inf.prob")
  act.rate <- get_param(dat, "act.rate")
  inter.eff <- get_param(dat, "inter.eff", override.null.error = TRUE)
  inter.start <- get_param(dat, "inter.start", override.null.error = TRUE)

  # Vector of infected and susceptible IDs
  idsInf <- which(active == 1 & status == "i")
  nActive <- sum(active == 1)
  nElig <- length(idsInf)

  # Initialize vectors
  nInf <- 0

  # Process -----------------------------------------------------------------
  # If some infected AND some susceptible, then proceed
  if (nElig > 0 && nElig < nActive) {

    # Get discordant edgelist
    del_list <- lapply(seq_len(dat$num.nw), discord_edgelist, dat = dat, at = at, include.network = TRUE)
    del <- dplyr::bind_rows(del_list)

    # If some discordant edges, then proceed
    if (NROW(del) > 0) {

      # With several layers, shuffle so that a node exposed on more than one
      # of them has its recorded infector, and so its layer, drawn at random
      # among its successful exposures rather than taken from the first layer
      if (dat$num.nw > 1) {
        del <- del[sample.int(nrow(del)), , drop = FALSE]
      }

      # Infection duration to at
      del$infDur <- at - infTime[del$inf]
      del$infDur[del$infDur == 0] <- 1

      # Transmission probability by duration of infection (and by layer)
      del$transProb <- layer_duration_value(inf.prob, del$network, del$infDur,
                                            "inf.prob")

      # Interventions
      if (!is.null(inter.eff) && at >= inter.start) {
        del$transProb <- del$transProb * (1 - inter.eff)
      }

      # Act rate by duration of infection (and by layer)
      del$actRate <- layer_duration_value(act.rate, del$network, del$infDur,
                                          "act.rate")

      # Calculate final transmission probability per timestep
      del$finalProb <- 1 - (1 - del$transProb) ^ del$actRate

      # Randomize transmissions and subset df
      transmit <- rbinom(nrow(del), 1, del$finalProb)
      del <- del[which(transmit == 1), ]

      # Set new infections vector
      idsNewInf <- unique(del$sus)
      status <- get_attr(dat, "status")
      status[idsNewInf] <- infected.status
      dat <- set_attr(dat, "status", status)
      infTime[idsNewInf] <- at
      dat <- set_attr(dat, "infTime", infTime)
      nInf <- length(idsNewInf)

    } # end some discordant edges condition
  } # end some active discordant nodes condition


  # Output ------------------------------------------------------------------

  # Save transmission matrix

  if (nInf > 0) {
    dat <- set_transmat(dat, del, at)
  }

  ## Save incidence vector
  dat <- set_epi(dat, paste0("s", infected.status, ".flow"), nInf)

  return(dat)
}

#' @title Primary Infection Module for netsim
#'
#' @description This function simulates the main infection process given the
#'              current state of the partnerships and disease in the system.
#'
#' @inheritParams recovery.net
#'
#' @details
#' The main steps in this infection module are as follows:
#'
#'  1. Get IDs for current infected and susceptibles given the current
#'     disease status.
#'  2. Call [discord_edgelist()] to get the current discordant
#'     edgelist given step 1.
#'  3. Determine the transmission rates (e.g., as a function of group).
#'  4. Pull the number of acts per partnership in a time step from the
#'     `act.rate` parameter.
#'  5. Calculate the final transmission probabilities given the transmission
#'     rates and act rates.
#'  6. Randomly transmit on the discordant edgelist.
#'  7. Conduct bookkeeping for new infections to update status on the nodes
#'     and calculate disease incidence. The new status is the `infected.status`
#'     of [control.net()], `"i"` by default. The incidence is saved as `si.flow`,
#'     or as `se.flow` when the new status is `"e"`.
#'
#' @inherit recovery.net return
#'
#' @export
#' @keywords netMod internal
#'
#' @seealso [discord_edgelist()] is used within `infection.net`
#' to obtain a discordant edgelist.
#'
infection.2g.net <- function(dat, at) {

  # Variables ---------------------------------------------------------------

  active <- get_attr(dat, "active")
  infTime <- get_attr(dat, "infTime")
  status <- get_attr(dat, "status")
  group <- get_attr(dat, "group")
  infected.status <- get_infected_status(dat)

  inf.prob <- get_param(dat, "inf.prob")
  inf.prob.g2 <- get_param(dat, "inf.prob.g2")
  act.rate <- get_param(dat, "act.rate")
  inter.eff <- get_param(dat, "inter.eff", override.null.error = TRUE)
  inter.start <- get_param(dat, "inter.start", override.null.error = TRUE)


  # Vector of infected and susceptible IDs
  idsInf <- which(active == 1 & status == "i")
  nActive <- sum(active == 1)
  nElig <- length(idsInf)

  # Initialize vectors
  nInf <- nInfG2 <- totInf <- 0


  # Process -----------------------------------------------------------------
  # If some infected AND some susceptible, then proceed
  if (nElig > 0 && nElig < nActive) {

    # Get discordant edgelist
    del_list <- lapply(seq_len(dat$num.nw), discord_edgelist, dat = dat, at = at, include.network = TRUE)
    del <- dplyr::bind_rows(del_list)

    # If some discordant edges, then proceed
    if (NROW(del) > 0) {

      # With several layers, shuffle so that a node exposed on more than one
      # of them has its recorded infector, and so its layer, drawn at random
      # among its successful exposures rather than taken from the first layer
      if (dat$num.nw > 1) {
        del <- del[sample.int(nrow(del)), , drop = FALSE]
      }

      # Infection duration to at
      del$infDur <- at - infTime[del$inf]
      del$infDur[del$infDur == 0] <- 1

      # Transmission probability by duration of infection (and by layer)
      if (is.null(inf.prob.g2)) {
        del$transProb <- layer_duration_value(inf.prob, del$network,
                                              del$infDur, "inf.prob")
      } else {
        del$transProb <- ifelse(
          group[del$sus] == 1,
          layer_duration_value(inf.prob, del$network, del$infDur, "inf.prob"),
          layer_duration_value(inf.prob.g2, del$network, del$infDur,
                               "inf.prob.g2")
        )
      }

      # Interventions
      if (!is.null(inter.eff) && at >= inter.start) {
        del$transProb <- del$transProb * (1 - inter.eff)
      }

      # Act rate by duration of infection (and by layer)
      del$actRate <- layer_duration_value(act.rate, del$network, del$infDur,
                                          "act.rate")

      # Calculate final transmission probability per timestep
      del$finalProb <- 1 - (1 - del$transProb) ^ del$actRate

      # Randomize transmissions and subset df
      transmit <- rbinom(nrow(del), 1, del$finalProb)
      del <- del[which(transmit == 1), ]

      # Set new infections vector
      idsNewInf <- unique(del$sus)
      status[idsNewInf] <- infected.status
      dat <- set_attr(dat, "status", status)
      infTime[idsNewInf] <- at
      dat <- set_attr(dat, "infTime", infTime)
      nInf <- sum(group[idsNewInf] == 1)
      nInfG2 <- sum(group[idsNewInf] == 2)
      totInf <- nInf + nInfG2

    } # end some discordant edges condition
  } # end some active discordant nodes condition


  # Output ------------------------------------------------------------------

  # Save transmission matrix
  if (totInf > 0) {
    dat <- set_transmat(dat, del, at)
  }

  ## Save incidence vector
  dat <- set_epi(dat, paste0("s", infected.status, ".flow"), nInf)
  dat <- set_epi(dat, paste0("s", infected.status, ".flow.g2"), nInfG2)

  return(dat)
}

#' @title Discordant Edgelist
#'
#' @description This function returns a `data.frame` with a discordant
#'              edgelist, defined as the set of edges in which the status of the
#'              two partners is one susceptible and one infected.
#'
#' @inheritParams recovery.net
#' @param network In case of models with multiple networks, the network to pull
#'        the current edgelist from. Default of `network = 1`.
#' @param infstat Character vector of disease status values that are considered
#'        infectious, defining the SI pairs.
#' @param include.network Should the `network` value be included as the
#'        final column of the discordant edgelist?
#'
#' @details
#' This internal function works within the parent [infection.net()]
#' function to pull the current edgelist from the dynamic network object, look
#' up the disease status of the head and tails on the edge, and subset the list
#' to those edges with one susceptible and one infected node.
#'
#' EpiModel v2.0.3 extended the function by allowing flexibility in the
#' definition what disease status counts as infectious, with the `infstat`
#' parameter. For extension models with multiple infectious states, this can be
#' a vector of length greater than 1: `infstat = c("i", "a")`.
#'
#' @return
#' This function returns a `data.frame` with the following columns:
#'
#'  * **time:** time step queried.
#'  * **sus:** ID number for the susceptible partner.
#'  * **inf:** ID number for the infectious partner.
#'
#' The output from this function is added to the transmission `data.frame`
#' object that is requested as output in `netsim` simulations with
#' the `save.trans=TRUE` argument.
#'
#' @seealso [netsim()], [infection.net()]
#'
#' @export
#' @keywords netMod internal
#'
discord_edgelist <- function(dat, at, network = 1, infstat = "i", include.network = FALSE) {

  status <- get_attr(dat, "status")
  active <- get_attr(dat, "active")

  el <- get_edgelist(dat, network)

  del <- NULL
  if (nrow(el) > 0) {
    el <- el[sample(seq_len(nrow(el))), , drop = FALSE]
    stat <- matrix(status[el], ncol = 2)
    isInf <- matrix(stat %in% infstat, ncol = 2)
    isSus <- matrix(stat %in% "s", ncol = 2)
    SIpairs <- el[isSus[, 1] * isInf[, 2] == 1, , drop = FALSE]
    ISpairs <- el[isSus[, 2] * isInf[, 1] == 1, , drop = FALSE]
    pairs <- rbind(SIpairs, ISpairs[, 2:1])
    if (nrow(pairs) > 0) {
      sus <- pairs[, 1]
      inf <- pairs[, 2]
      del <- data.frame(at, sus, inf)

      # Check for active status
      keep <- rowSums(matrix(c(active[del$sus], active[del$inf]),
                             ncol = 2)) == 2
      del <- del[keep, ]
      if (nrow(del) < 1) {
        del <- NULL
      }
    }
  }

  if (NROW(del) > 0 && include.network == TRUE) {
    del <- dplyr::bind_cols(del, network = network)
  }

  return(del)
}

#' @title Save Transmission Matrix
#'
#' @description This function appends the transmission matrix created during
#'              `infection.net` and `infection.2g.net`.
#'
#' @inheritParams recovery.net
#' @param del Discordant edgelist created within [infection.net()] and
#'        [infection.2g.net()].
#'
#' @details
#' This internal function works within the parent [infection.net()]
#' functions to save the transmission matrix created at time step `at` to
#' the main `netsim_dat` class object `dat`.
#'
#' @inherit recovery.net return
#'
#' @export
#'
set_transmat <- function(dat, del, at) {
  if (is.null(dat$stats$transmat)) {
    dat$stats$transmat <- list()
  }

  if (length(dat$stats$transmat) < at) {
    nsteps <- get_control(dat, "nsteps")
    dat$stats$transmat <- padded_vector(dat$stats$transmat, nsteps)
  }

  del <- del[!duplicated(del$sus), ]
  # Convert the Discordant Edglist indexes to the corresponding unique_ids
  del[["sus"]] <- get_unique_ids(dat, del[["sus"]])
  del[["inf"]] <- get_unique_ids(dat, del[["inf"]])

  if (length(dat$stats$transmat) < at) {
    dat$stats$transmat <- padded_vector(
      dat$stats$transmat,
      get_control(dat, "nsteps")
    )
  }

  dat$stats$transmat[[at]] <- del

  return(dat)
}