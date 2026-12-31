#' @title Get Epidemic Output from netsim Model
#'
#' @description Provides all active model state sizes from the network at the
#'              specified time step, output to a list of vectors.
#'
#' @inheritParams recovery.net
#'
#' @details
#' This network utility is used during the [netsim()] simulation
#' process to efficiently query the current size of each state or compartment
#' in the model at any given timestep. For a two-group network, the current
#' state size for each group is provided. The states are those of the model
#' `type`, or those declared with [net_transitions()].
#'
#' @inherit recovery.net return
#'
#' @export
#' @keywords netUtils internal
#'
prevalence.net <- function(dat, at) {
  active <- get_attr(dat, "active") == 1
  status <- get_attr(dat, "status")[active]
  groups <- get_param(dat, "groups")
  states <- get_model_states(dat)
  # The outputs are for one or two groups. A custom model may have more
  if (groups > 2) {
    return(dat)
  }

  ## Subsetting for epi.by control
  ebn <- get_control(dat, "epi.by", override.null.error = TRUE)
  if (!is.null(ebn)) {
    ebv <- dat$run$epi.by.vals
    ebun <- paste0(".", ebn, ebv)
    by_attr <- get_attr(dat, ebn, override.null.error = TRUE)[active]
  }

  # Count the nodes in `is_in`, overall and for each value of `epi.by`
  count <- function(dat, name, is_in) {
    dat <- set_epi(dat, name, sum(is_in))
    if (!is.null(ebn)) {
      for (i in seq_along(ebun)) {
        dat <- set_epi(dat, paste0(name, ebun[i]), sum(is_in & by_attr == ebv[i]))
      }
    }
    dat
  }

  for (g in seq_len(groups)) {
    in_group <- if (groups == 2) get_attr(dat, "group")[active] == g else rep(TRUE, length(status))
    for (state in states) {
      dat <- count(dat, paste0(state, ".num", group_suffix(g)), status == state & in_group)
    }
    dat <- count(dat, paste0("num", group_suffix(g)), in_group)
  }

  return(dat)
}
