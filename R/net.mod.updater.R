#' @title Update List `x` Using the Elements of List `new.x`.
#'
#' @param x A list.
#' @param new.x A list.
#'
#' @return The full `x` list with the modifications added by `new.x`.
#'
#' @details
#' This function updates list `x` by name. An element of `new.x` that is
#' itself a named list is merged into the matching element of `x` the same
#' way, by name. An element that is a list without names, such as a
#' [multilayer()] object, has no names to merge by, so it replaces the
#' matching element of `x` whole. If a function is provided to replace an
#' element that was originally not a function, this function will be applied
#' to the original value.
#'
#' @keywords internal
update_list <- function(x, new.x) {
  for (nm in names(new.x)) {
    value <- new.x[[nm]]
    if (is.list(value) && !inherits(value, "multilayer") &&
          !is.null(names(value))) {
      x[[nm]] <- update_list(x[[nm]], value)
    } else if (is.function(value) && !is.function(x[[nm]])) {
      x[[nm]] <- value(x[[nm]])
    } else {
      x[[nm]] <- value
    }
  }

  return(x)
}

#' @title Function to Modify the Controls or Parameters During the Simulation
#'
#' @inheritParams recovery.net
#'
#' @inherit recovery.net return
#'
#' @details
#' If a list `.param.updater.list` is present in the parameters, this
#' function will update the `param` list with new values at given time
#' steps. Similarly, if a list `.control.updater.list` is present in the
#' controls, this function will update the `param` list with new values at
#' given time steps. An updater is a list containing an `at` element
#' governing when the changes will happen, an optional `verbose` Boolean
#' controlling whether to output a message when a change is made (default =
#' TRUE), and a `param` or `control` named list containing the new
#' values(s) with which to update, with the names being the same as the
#' parameter / control names. If the new value is a function but the old one is
#' not, the function will be applied to the current element (see example).
#' An updater may also hold a `positions` named list, as made by
#' [create_scenario_list()] from scenario columns with a position suffix
#' (`x_2`). For each parameter named in it, only the positions listed are
#' changed in the current value, and the others keep their value.
#'
#' The modules and their order are fixed when the simulation starts, so an
#' updater cannot set `module.order` or a module (see
#' `check_control_updaters()`).
#'
#' @examples
#' \dontrun{
#'
#' # Create the .param.updater.list
#' .param.updater.list <- list(
#'   # this is one updater
#'   list(
#'     at = 10,
#'     param = list(
#'       hiv.test.rate = rep(0.0128, 3),
#'       trans.scale = c(1.61, 0.836, 0.622)
#'     )
#'   ),
#'   # this is another updater
#'   list(
#'     at = 12,
#'     verbose = TRUE,
#'     param = list(
#'       hiv.test.rate = function(x) x * 3,
#'       trans.scale = function(x) x^2 / 3
#'     )
#'   )
#' )
#'
#'  # Add it to params
#'  param <- param.net(
#'    inf.prob = 0.3,
#'    act.rate = 0.5,
#'    hiv.test.rate = rep(0.256, 3),
#'    trans.scale = c(1, 2, 3),
#'    .param.updater.list = param.updater.list
#'  )
#'
#' # Create the .control.updater.list
#' # these updaters will toggle on and off the verbosity of the model
#' control.updater.list <- list(
#'   list(
#'     at = 50,
#'     verbose = TRUE,
#'     control = list(
#'       verbose = TRUE
#'     )
#'   ),
#'   # this is another updater
#'   list(
#'     at = 75,
#'     verbose = TRUE,
#'     control = list(
#'       verbose = FALSE
#'     )
#'   )
#' )
#'
#' Add the control updaters to the `control` object
#'  control <- control.net(
#'    nsims = 1,
#'    nsteps = 20,
#'    verbose = FALSE,
#'    .control.updater.list = control.updater.list
#'  )
#'
#' nw <- network_initialize(n = 50)
#' nw <- set_vertex_attribute(nw, "race", rbinom(50, 1, 0.5))
#' est <- netest(
#'   nw,
#'   formation = ~edges,
#'   target.stats = 25,
#'   coef.diss = dissolution_coefs(~offset(edges), 10, 0),
#'   verbose = FALSE
#' )
#'
#' init <- init.net(i.num = 10)
#' mod <- netsim(est, param, init, control)
#'
#' }
#'
#' @keywords internal
#' @noRd
input_updater <- function(dat) {
  for (type in c("param", "control")) {
    dat <- common_updater(dat, type)
  }

  return(dat)
}

#' @title Update Either the "param" or "control" List
#'
#' @inheritParams recovery.net
#' @param type Either `"param"` or `"control"`.
#'
#' @inherit recovery.net return
#'
#' @keywords internal
common_updater <- function(dat, type) {
  # Set the variables and functions for either `param` or `control`
  if (type == "param") {
    type.label <- "parameters"
    type.set <- set_param
    type.get_list <- get_param_list
    updaters.label <- ".param.updater.list"
    updaters <- get_param(dat, updaters.label, override.null.error = TRUE)
  } else if (type == "control") {
    type.label <- "controls"
    type.set <- set_control
    type.get_list <- get_control_list
    updaters.label <- ".control.updater.list"
    updaters <- get_control(dat, updaters.label, override.null.error = TRUE)
  } else {
    stop("`type` must be either 'param' or 'control'")
  }

  # Common update mechanism
  if (is.null(updaters) || length(updaters) == 0) {
    return(dat)
  }

  used.updaters <- numeric(0)
  at <- get_current_timestep(dat)

  for (i in seq_along(updaters)) {
    if (updaters[[i]][["at"]] == at) {
      used.updaters <- c(used.updaters, i)

      # An updater without values changes nothing. `type.get_list()` would
      # return the whole list for it
      new.list <- updaters[[i]][[type]]
      if (length(new.list) == 0) {
        next
      }

      verbose <- updaters[[i]][["verbose"]]
      verbose <- if (is.null(verbose)) TRUE else verbose

      if (verbose) {
        message(
          "\n\nAt timestep = ", at, " the following ", type.label,
          " were modified:",
          "\n'", paste0(names(new.list), collapse = "', '"), "'"
        )
      }

      old.list <- type.get_list(dat, names(new.list))
      # Values set by position (`x_2` in a scenario) are merged into the
      # current value, as `use_scenario()` does before the simulation
      new.list <- merge_param_positions(old.list, new.list,
                                        updaters[[i]][["positions"]])
      updated.list <- update_list(old.list, new.list)
      # `check_updater_values()` finds the `NULL` values at the start, but not
      # the functions that return `NULL`
      may_be_null <- vapply(new.list, function(x) is.null(x) || is.function(x), logical(1))
      stop_if_null_update(type, at, setdiff(names(new.list)[may_be_null], names(updated.list)))

      for (nm in names(updated.list)) {
        value <- updated.list[[nm]]
        if (inherits(value, "multilayer") && length(value) != dat$num.nw) {
          stop("The ", type, " updater at step ", at, " sets `", nm,
               "` to a multilayer object of length ", length(value),
               ", but the model has ", dat$num.nw, " network layers.",
               call. = FALSE)
        }
        dat <- type.set(dat, nm, value)
      }
    }
  }

  # Remove the used updaters from the list
  if (length(used.updaters) > 0) {
    dat <- type.set(
      dat, updaters.label,
      updaters[-used.updaters]
    )
  }

  return(dat)
}

# Stop if a control updater sets a module or `module.order`
#
# `make_module_list()` builds the module list once, before the first step, so
# such an updater would have no effect. The other `*.FUN` controls are allowed
# when they hold a value, because they can be read during the simulation:
# `verbose.FUN` is, and so is a function left out of `module.order` that a
# custom module gets with `get_control()`. A `*.FUN` control without a value is
# a module that was not given to `control.net()` and cannot be added later.
#
check_control_updaters <- function(dat) {
  updaters <- get_control(dat, ".control.updater.list", override.null.error = TRUE)
  fixed <- c("module.order", "initialize.FUN", names(get_modules(dat)))

  for (updater in updaters) {
    items <- names(updater[["control"]])
    not_given <- vapply(items, function(item) {
      grepl("\\.FUN$", item) && item != "verbose.FUN" &&
        is.null(get_control(dat, item, override.null.error = TRUE))
    }, logical(1))
    bad_items <- items[items %in% fixed | not_given]

    if (length(bad_items) > 0) {
      stop("The control updater at step ", updater[["at"]], " sets ",
           paste0("`", bad_items, "`", collapse = ", "), ", but the modules ",
           "and their order are fixed when the simulation starts. To change ",
           "what a module does during the simulation, have it choose its ",
           "behavior from a parameter, and change that parameter with ",
           "`.param.updater.list` in `param.net()`. To stop running a module ",
           "from a given step, use `end.horizon` in `control.net()`.",
           call. = FALSE)
    }
  }

  return(invisible(TRUE))
}

# Stop if a parameter or control updater holds a value that cannot be set
#
# `update_list()` drops a `NULL`, so the old value would stay in place, and a
# value without a name has nothing to update.
#
check_updater_values <- function(dat) {
  for (type in c("param", "control")) {
    for (updater in dat[[type]][[paste0(".", type, ".updater.list")]]) {
      values <- updater[[type]]
      if (length(values) > 0 && (is.null(names(values)) || any(names(values) == ""))) {
        stop("The ", type, " updater at step ", updater[["at"]], " holds a ",
             "value without a name.", call. = FALSE)
      }
      stop_if_null_update(type, updater[["at"]],
                          names(values)[vapply(values, is.null, logical(1))])
    }
  }

  return(invisible(TRUE))
}

stop_if_null_update <- function(type, at, items) {
  if (length(items) > 0) {
    stop("The ", type, " updater at step ", at, " sets ",
         paste0("`", items, "`", collapse = ", "), " to `NULL`, which an ",
         "updater cannot do. Use another value that your modules can check ",
         "for, such as `NA` or `FALSE`.", call. = FALSE)
  }
}
