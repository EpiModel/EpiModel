#' @title Dynamic Network Updates
#'
#' @description This function handles all calls to the network object contained
#'              on the main `netsim_dat` object handled in `netsim`.
#'
#' @inheritParams recovery.net
#'
#' @inherit recovery.net return
#'
#' @export
#'
nwupdate.net <- function(dat, at) {
  ## Attributes
  status <- get_attr(dat, "status")
  active <- get_attr(dat, "active")
  entrTime <- get_attr(dat, "entrTime")
  exitTime <- get_attr(dat, "exitTime")

  ## Controls
  tergmLite <- get_control(dat, "tergmLite")
  resimulate.network <- get_control(dat, "resimulate.network")

  ## Vital Dynamics
  # Arrivals include those who departed later in the same step, who must be on
  # the network to be removed from it below
  arrivals <- which(entrTime == at)
  departures <- which(active == 0 & exitTime == at)

  nArrivals <- length(arrivals)
  if (nArrivals > 0) {
    ## Arrivals
    nwterms <- dat$run$nwterms
    if (!is.null(nwterms)) {
      # Table only the attributes the arrivals module left short, which are the
      # only ones auto_update_attr() fills in. Tabling every attribute on every
      # step with arrivals is slow when one is continuous, such as age.
      attr_list <- get_attr_list(dat)
      short <- names(attr_list)[lengths(attr_list) < length(active)]
      if (length(short) > 0) {
        curr.tab <- get_attr_prop(dat, nwterms, attrs = short)
        dat <- auto_update_attr(dat, arrivals, curr.tab)
      }
    }
    if (length(unique(vapply(get_attr_list(dat), length, 1))) != 1) {
      stop(
        "Attribute list of unequal length. Check arrivals.net module.\n",
        print(cbind(vapply(get_attr_list(dat), length, 1)))
      )
    }
    dat <- arrive_nodes(dat, nArrivals)
  }

  ## Departures
  dat <- depart_nodes(dat, departures)

  ## Copy static attributes to network object
  if (tergmLite == FALSE && resimulate.network == TRUE) {
    dat <- copy_datattr_to_nwattr(dat)
  }

  ## Update temporally extended disease status
  if (tergmLite == FALSE) {
    for (net_index in seq_len(dat$num.nw)) {
      net <- get_network(dat, network = net_index)
      net <- activate.vertex.attribute(
        net,
        prefix = "testatus",
        value = status,
        onset = at,
        terminus = Inf
      )
      dat <- set_network(dat, nw = net, network = net_index)
    }
  }

  ## Output
  return(dat)
}
