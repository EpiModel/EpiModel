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
#' state size for each group and overall is provided.
#'
#' @inherit recovery.net return
#'
#' @export
#' @keywords netUtils internal
#'
prevalence.net <- function(dat, at) {
  active <- get_attr(dat, "active")

  type <- get_control(dat, "type", override.null.error = TRUE)
  type <- if (is.null(type)) "None" else type

  groups <- get_param(dat, "groups")

  # Subset attr to active == 1
  attr_list <- get_attr_list(dat)
  l <- lapply(seq_along(attr_list), function(x) attr_list[[x]][active == 1])
  names(l) <- names(attr_list)
  l$active <- l$infTime <- NULL

  status <- l$status

  ## Subsetting for epi.by control
  ebn <- get_control(dat, "epi.by", override.null.error = TRUE)
  if (!is.null(ebn)) {
    by_attr <- get_attr(dat, ebn, override.null.error = TRUE)[active == 1]
    # Values that nobody had before, such as one that new arrivals bring
    dat <- add_epi_by_vals(dat, by_attr)
    ebv <- dat$run$epi.by.vals
    ebun <- paste0(".", ebn, ebv)
    assign(ebn, by_attr)
    if (is.null(by_attr) || length(ebv) == 0) {
      # no node has had a value of the attribute yet
      ebn <- NULL
    }
  }

  if (groups == 1) {
    dat <- set_epi(dat, "s.num", sum(status == "s"))
    if (!is.null(ebn)) {
      for (i in seq_along(ebun)) {
        ebn.temp <- paste0("s.num", ebun[i])
        dat <- set_epi(
          dat,
          ebn.temp,
          sum(status == "s" & get(ebn) == ebv[i])
        )
      }
    }

    dat <- set_epi(dat, "i.num", sum(status == "i"))
    if (!is.null(ebn)) {
      for (i in seq_along(ebun)) {
        ebn.temp <- paste0("i.num", ebun[i])
        dat <- set_epi(
          dat,
          ebn.temp,
          sum(status == "i" & get(ebn) == ebv[i])
        )
      }
    }

    if (type == "SIR") {
      dat <- set_epi(dat, "r.num", sum(status == "r"))
      if (!is.null(ebn)) {
        for (i in seq_along(ebun)) {
          ebn.temp <- paste0("r.num", ebun[i])
          dat <- set_epi(
            dat,
            ebn.temp,
            sum(status == "r" & get(ebn) == ebv[i])
          )
        }
      }
    }
    dat <- set_epi(dat, "num", length(status))
    if (!is.null(ebn)) {
      for (i in seq_along(ebun)) {
        ebn.temp <- paste0("num", ebun[i])
        dat <- set_epi(dat, ebn.temp, sum(get(ebn) == ebv[i]))
      }
    }
  }

  if (groups == 2) {
    group <- get_attr(dat, "group")
    group <- group[active == 1]

    dat <- set_epi(dat, "s.num", sum(status == "s" & group == 1))
    if (!is.null(ebn)) {
      for (i in seq_along(ebun)) {
        ebn.temp <- paste0("s.num", ebun[i])
        dat <- set_epi(
          dat,
          ebn.temp,
          sum(status == "s" & group == 1 & get(ebn) == ebv[i])
        )
      }
    }
    dat <- set_epi(dat, "i.num", sum(status == "i" & group == 1))
    if (!is.null(ebn)) {
      for (i in seq_along(ebun)) {
        ebn.temp <- paste0("i.num", ebun[i])
        dat <- set_epi(
          dat,
          ebn.temp,
          sum(status == "i" & group == 1 & get(ebn) == ebv[i])
        )
      }
    }
    if (type == "SIR") {
      dat <- set_epi(dat, "r.num", sum(status == "r" & group == 1))
      if (!is.null(ebn)) {
        for (i in seq_along(ebun)) {
          ebn.temp <- paste0("r.num", ebun[i])
          dat <- set_epi(
            dat,
            ebn.temp,
            sum(status == "r" & group == 1 & get(ebn) == ebv[i])
          )
        }
      }
    }
    dat <- set_epi(dat, "num", sum(group == 1))
    if (!is.null(ebn)) {
      for (i in seq_along(ebun)) {
        ebn.temp <- paste0("num", ebun[i])
        dat <- set_epi(
          dat,
          ebn.temp,
          sum(group == 1 & get(ebn) == ebv[i])
        )
      }
    }
    dat <- set_epi(dat, "s.num.g2", sum(status == "s" & group == 2))
    if (!is.null(ebn)) {
      for (i in seq_along(ebun)) {
        ebn.temp <- paste0("s.num.g2", ebun[i])
        dat <- set_epi(
          dat,
          ebn.temp,
          sum(status == "s" & group == 2 & get(ebn) == ebv[i])
        )
      }
    }
    dat <- set_epi(dat, "i.num.g2", sum(status == "i" & group == 2))
    if (!is.null(ebn)) {
      for (i in seq_along(ebun)) {
        ebn.temp <- paste0("i.num.g2", ebun[i])
        dat <- set_epi(
          dat,
          ebn.temp,
          sum(status == "i" & group == 2 & get(ebn) == ebv[i])
        )
      }
    }
    if (type == "SIR") {
      dat <- set_epi(dat, "r.num.g2", sum(status == "r" & group == 2))
      if (!is.null(ebn)) {
        for (i in seq_along(ebun)) {
          ebn.temp <- paste0("r.num.g2", ebun[i])
          dat <- set_epi(
            dat,
            ebn.temp,
            sum(status == "r" & group == 2 & get(ebn) == ebv[i])
          )
        }
      }
    }
    dat <- set_epi(dat, "num.g2", sum(group == 2))
    if (!is.null(ebn)) {
      for (i in seq_along(ebun)) {
        ebn.temp <- paste0("num.g2", ebun[i])
        dat <- set_epi(
          dat,
          ebn.temp,
          sum(group == 2 & get(ebn) == ebv[i])
        )
      }
    }
  }
  return(dat)
}

# Counts by value of the `epi.by` attribute --------------------------------------
#
# `dat$run$epi.by.vals` holds the values that prevalence.net() counts: those on
# the starting network, and then any other from the step when a node first has it.
# At the end of netsim() it is made the same in every simulation, and kept in
# `control$epi.by.vals` of the output for merge(). Output from EpiModel 2.7.0 does
# not have it there, and may have left out the values that appeared after the start.

# Count the values in `vals` from now on
add_epi_by_vals <- function(dat, vals) {
  old_vals <- dat$run$epi.by.vals
  new_vals <- setdiff(vals, c(old_vals, NA))
  if (length(new_vals) > 0) {
    dat$epi <- add_epi_by_counts(dat, old_vals, new_vals)
    dat$run$epi.by.vals <- c(old_vals, new_vals)
  }
  dat
}

# The `epi` list of `x`, a `netsim` or `netsim_dat` object, with the counts for
# `new_vals` as they were before anyone had these values: 0 at the steps where a
# count for `old_vals` was recorded, and `NA` at the others. With `outputs`, adds
# only the counts with these names.
add_epi_by_counts <- function(x, old_vals, new_vals, outputs = NULL) {
  epi <- x$epi
  counts <- c("s.num", "i.num", if (isTRUE(x$control$type == "SIR")) "r.num", "num")
  if (isTRUE(x$param$groups == 2)) {
    counts <- c(counts, paste0(counts, ".g2"))
  }

  for (prefix in paste0(counts, ".", x$control$epi.by)) {
    old <- intersect(paste0(prefix, old_vals), names(epi))
    new <- setdiff(paste0(prefix, new_vals), names(epi))
    if (!is.null(outputs)) {
      new <- intersect(new, outputs)
    }
    if (length(epi) > 0 && length(new) > 0) {
      past <- epi[[c(old, names(epi))[1]]]
      past[] <- NA_integer_
      for (output in old) {
        past[!is.na(epi[[output]])] <- 0L
      }
      epi[new] <- rep(list(past), length(new))
    }
  }
  epi
}

# Make a list of `netsim_dat` objects count the same values
match_epi_by_vals <- function(dat_list) {
  if (is.null(dat_list[[1]]$control$epi.by)) {
    return(dat_list)
  }
  vals <- unique(unlist(lapply(dat_list, function(dat) dat$run$epi.by.vals)))
  outputs <- unique(unlist(lapply(dat_list, function(dat) names(dat$epi))))
  lapply(dat_list, function(dat) {
    old_vals <- dat$run$epi.by.vals
    new_vals <- setdiff(vals, c(old_vals, NA))
    dat$epi <- add_epi_by_counts(dat, old_vals, new_vals, outputs)
    dat$run$epi.by.vals <- c(old_vals, new_vals)
    # never `NULL`, which stands for output from EpiModel 2.7.0
    dat$control$epi.by.vals <- c(old_vals, new_vals, logical(0))
    dat
  })
}

# Make the `netsim` object `x` count the values in `vals` too, and hold their
# counts in `outputs`
add_epi_by_vals_netsim <- function(x, vals, outputs) {
  old_vals <- x$control$epi.by.vals
  new_vals <- setdiff(vals, c(old_vals, NA))
  if (is.null(x$control$epi.by) || length(new_vals) == 0) {
    return(x)
  }
  x$epi <- add_epi_by_counts(x, old_vals, new_vals, outputs)
  if (!is.null(old_vals)) {
    x$control$epi.by.vals <- c(old_vals, new_vals)
  }
  if (!is.null(x$run)) {
    x$run <- lapply(x$run, function(run) {
      run$epi.by.vals <- c(run$epi.by.vals, setdiff(new_vals, run$epi.by.vals))
      run
    })
  }
  x
}
