
#' @title Build a netsim Module From Transitions Between Disease States
#'
#' @description Writes the module that moves people between disease states in
#'              [netsim()], such as from exposed to infectious to recovered, from
#'              a list of the transitions and their probabilities, in place of a
#'              module function written by hand.
#'
#' @param ... One [transition()] per flow, each named for the flow, such as
#'        `ei.flow = transition("e", "i", prob = ~ ei.rate)`. The names must end
#'        in `.flow`.
#'
#' @details
#' Pass the result to [control.net()] with `type = NULL`, usually as
#' `recovery.FUN`, which runs after infection and before the network is updated.
#' The states are values of the `status` attribute. `"s"` is susceptible and
#' `"i"` is infectious, and any other state may have any name.
#'
#' Infection depends on contacts, so it is not one of the transitions. It comes
#' from the infection module, such as [infection.net()]. By default, that module
#' moves people to `"i"` and counts them in `si.flow`. With
#' `control.net(infected.status = "e")`, it moves them to `"e"` and counts them in
#' `se.flow`.
#'
#' At each time step, the module draws every transition from the states that
#' people have when it starts, so nobody moves twice, and nobody moves in the step
#' in which they were infected. When several transitions leave one state, each
#' person makes at most one of them, and their probabilities cannot sum to more
#' than 1. Someone therefore spends at least one time step in each state, and on
#' average 1 divided by the sum of the probabilities of leaving it when these are
#' constant. A model can have one module of this kind, with all of its
#' transitions.
#'
#' @section Variables in Formulas:
#' Formulas may use the parameters in [param.net()], the nodal attributes, and the
#' time step `at`. An attribute holds one value for each person who may move, so
#' `prob = ~ ifelse(treated == 1, tx.rate, rec.rate)` gives each of them their
#' own probability. A [by_infection_duration()] parameter gives the value for the
#' time since each person was infected, which includes the time spent exposed.
#' Formulas may call any function that exists when the module is built.
#' [netsim()] stops with an error if a formula uses any other variable, or if a
#' probability is missing or not between 0 and 1.
#'
#' @section Built-In Modules:
#' In a model with a module built by `net_transitions()`, the built-in modules
#' cover every state in it:
#'  * **Initial conditions:** [init.net()] takes the number of people who start in
#'    each state, such as `e.num`, `i.num`, and `r.num`. Those not given are 0,
#'    apart from `i.num`, which is required. The `status.vector` argument or a
#'    `status` attribute on the network can give the state of each person instead.
#'    Those who start in `"i"`, or in a state that leads to it, count as infected
#'    at step 1. Those who start in a later state have no infection time.
#'  * **Prevalence:** the number in each state at the end of each time step is saved
#'    as `e.num`, `i.num`, `r.num`, and so on, and by the `epi.by` attribute.
#'  * **Departures:** [departures.net()] needs a departure rate for each state, such
#'    as `ds.rate`, `de.rate`, `di.rate`, and `dr.rate` in [param.net()].
#'
#' In models with two groups, use the two-group modules, [infection.2g.net()],
#' [departures.2g.net()], and [arrivals.2g.net()]. The outputs, initial numbers,
#' and departure rates of group 2 end in `.g2`, as in the built-in models.
#'
#' @return
#' A module function of class `net_transitions`, for [control.net()].
#'
#' @seealso [transition()], [control.net()], [netsim()]
#'
#' @keywords parameterization
#' @export
#'
#' @examples
#' # Progression in an SEIR model
#' progress <- net_transitions(
#'   ei.flow = transition("e", "i", prob = ~ ei.rate),
#'   ir.flow = transition("i", "r", prob = ~ ir.rate)
#' )
#' progress
#'
#' \donttest{
#' nw <- network_initialize(n = 200)
#' est <- netest(nw, formation = ~edges, target.stats = 100,
#'               coef.diss = dissolution_coefs(~offset(edges), 20),
#'               verbose = FALSE)
#'
#' param <- param.net(inf.prob = 0.4, act.rate = 2, ei.rate = 0.2, ir.rate = 0.05)
#' init <- init.net(e.num = 5, i.num = 5)
#' control <- control.net(type = NULL, nsteps = 100, nsims = 1,
#'                        infection.FUN = infection.net,
#'                        infected.status = "e",
#'                        recovery.FUN = progress,
#'                        verbose = FALSE)
#' sim <- netsim(est, param, init, control)
#' sim
#' plot(sim)
#' plot(sim, y = c("se.flow", "ei.flow", "ir.flow"))
#' }
#'
net_transitions <- function(...) {
  transitions <- list(...)
  check_transition_list(transitions, "net_transitions", "prob")
  open <- vapply(transitions, function(x) is.null(x$from) || is.null(x$to), logical(1))
  if (any(open)) {
    stop("net_transitions() needs both `from` and `to`. Use the departures and ",
         "arrivals modules for people who leave or enter the population: ",
         paste(names(transitions)[open], collapse = ", "), call. = FALSE)
  }
  bad_flow <- names(transitions)[!grepl("\\.flow$", names(transitions))]
  if (length(bad_flow) > 0) {
    stop("The name of a transition must end in .flow, such as ir.flow. Rename: ",
         paste(bad_flow, collapse = ", "), call. = FALSE)
  }

  fun_env <- formula_env(lapply(transitions, `[[`, "value"))
  for (name in names(transitions)) {
    environment(transitions[[name]]$value) <- fun_env
  }

  structure(
    function(dat, at) run_net_transitions(dat, at, transitions),
    transitions = transitions,
    class = c("net_transitions", "function")
  )
}

run_net_transitions <- function(dat, at, transitions) {
  active <- get_attr(dat, "active")
  status <- get_attr(dat, "status")
  infTime <- get_attr(dat, "infTime")
  groups <- get_param(dat, "groups")
  group <- if (groups == 2) match(get_attr(dat, "group"), 1:2) else rep(1, length(status))

  for (name in names(transitions)) {
    check_net_formula(dat, name, transitions[[name]]$value)
  }

  # Every transition is drawn from `status` and saved in `new_status`, so that
  # nobody moves twice in one step
  new_status <- status
  can_move <- active == 1 & !(infTime %in% at)
  from <- vapply(transitions, `[[`, character(1), "from")
  counts <- matrix(0, nrow = length(transitions), ncol = groups,
                   dimnames = list(names(transitions), NULL))

  for (state in unique(from)) {
    ids <- which(can_move & status %in% state)
    if (length(ids) == 0) {
      next
    }
    exits <- transitions[from == state]
    probs <- matrix(0, nrow = length(ids), ncol = length(exits))
    for (k in seq_along(exits)) {
      probs[, k] <- transition_prob(dat, at, names(exits)[k], exits[[k]]$value, ids)
    }
    drawn <- draw_exits(probs, names(exits))

    for (k in seq_along(exits)) {
      moved <- ids[drawn == k]
      new_status[moved] <- exits[[k]]$to
      counts[names(exits)[k], ] <- tabulate(group[moved], nbins = groups)
    }
  }

  dat <- set_attr(dat, "status", new_status)
  for (g in seq_len(groups)) {
    for (name in names(transitions)) {
      dat <- set_epi(dat, paste0(name, group_suffix(g)), counts[name, g])
    }
  }
  return(dat)
}

group_suffix <- function(g) {
  if (g == 2) ".g2" else ""
}

# Which transition each person makes, given a matrix with the probability of
# each one in columns: 0 for none, otherwise the number of the column
draw_exits <- function(probs, flows) {
  n <- nrow(probs)
  if (ncol(probs) == 1) {
    return(rbinom(n, 1, probs[, 1]))
  }
  for (k in seq_len(ncol(probs))[-1]) {
    probs[, k] <- probs[, k] + probs[, k - 1]
  }
  if (any(probs[, ncol(probs)] > 1 + 1e-8)) {
    stop("The probabilities of ", paste(flows, collapse = ", "), " sum to ",
         format(max(probs[, ncol(probs)]), digits = 10), ", which is more than 1", call. = FALSE)
  }
  drawn <- 1 + rowSums(stats::runif(n) >= probs)
  drawn[drawn > ncol(probs)] <- 0
  drawn
}

# The parameters and nodal attributes that a formula uses. A model may have its
# own parameter with the name of a constant, such as T.
net_formula_vars <- function(dat, formula) {
  constants <- setdiff(formula_constants, c(names(dat$param), names(dat$run$attr)))
  setdiff(expr_names(formula[[2]])$vars, c("at", constants))
}

# Stop when a formula uses a name that is not a parameter, a nodal attribute, or
# `at`. Checked at every step, since modules can add attributes.
check_net_formula <- function(dat, name, formula) {
  vars <- net_formula_vars(dat, formula)
  is_param <- vars %in% names(dat$param)
  is_attr <- vars %in% names(dat$run$attr)
  if (!all(is_param | is_attr)) {
    stop("The formula for ", name, " uses ",
         paste(vars[!(is_param | is_attr)], collapse = ", "),
         ", which is not a parameter in param.net() or a nodal attribute",
         call. = FALSE)
  }
  if (any(is_param & is_attr)) {
    stop("The formula for ", name, " uses ",
         paste(vars[is_param & is_attr], collapse = ", "),
         ", which is both a parameter in param.net() and a nodal attribute",
         call. = FALSE)
  }
}

# The probability of a transition for each of the people in `ids`
transition_prob <- function(dat, at, name, formula, ids) {
  vars <- net_formula_vars(dat, formula)
  values <- list(at = at)
  by_person <- FALSE
  for (v in vars) {
    if (v %in% names(dat$run$attr)) {
      values[[v]] <- get_attr(dat, v)[ids]
      by_person <- TRUE
    } else {
      values[[v]] <- get_param(dat, v)
      if (inherits(values[[v]], "by_infection_duration")) {
        infDur <- at - get_attr(dat, "infTime")[ids]
        values[[v]] <- infection_duration_value(values[[v]], infDur, v)
        by_person <- TRUE
      }
    }
  }

  prob <- eval(formula[[2]], values, environment(formula))
  if (!(is.numeric(prob) || is.logical(prob))) {
    stop("The probability of ", name, " is not a number", call. = FALSE)
  }
  if (length(prob) != 1 && !(by_person && length(prob) == length(ids))) {
    stop("The probability of ", name, " must be one value",
         if (by_person) " or one per person", ", but the formula gives ",
         length(prob), if (by_person) paste(" for", length(ids), "people"),
         call. = FALSE)
  }
  bad <- !is.finite(prob) | prob < 0 | prob > 1
  if (any(bad)) {
    stop("The probability of ", name, " must be between 0 and 1, but it is ",
         format(prob[bad][1], digits = 10), call. = FALSE)
  }
  prob
}

# The modules that run at each time step
running_modules <- function(control) {
  running <- control[["module.order"]]
  if (is.null(running)) {
    running <- control[["f.names"]]
  }
  unclass(control)[running]
}

# Those built with net_transitions()
declared_modules <- function(control) {
  Filter(function(x) inherits(x, "net_transitions"), running_modules(control))
}

# Their transitions. check_infected_status() allows one such module per model.
declared_transitions <- function(control) {
  unlist(lapply(unname(declared_modules(control)), attr, "transitions"), recursive = FALSE)
}

# Whether one of the functions in `...` runs, under any name
uses_module <- function(control, ...) {
  any(vapply(running_modules(control), function(x) {
    any(vapply(list(...), identical, logical(1), x))
  }, logical(1)))
}

# The status given to people infected by the built-in infection modules
get_infected_status <- function(dat) {
  status <- get_control(dat, "infected.status", override.null.error = TRUE)
  if (is.null(status)) "i" else status
}

# The disease states that the built-in modules count and remove: those of the
# model type, or those declared with net_transitions()
get_model_states <- function(dat) {
  type <- get_control(dat, "type", override.null.error = TRUE)
  if (!is.null(type)) {
    return(c("s", "i", if (type == "SIR") "r"))
  }
  declared <- lapply(declared_transitions(dat$control), function(x) c(x$from, x$to))
  declared <- unlist(declared, use.names = FALSE)
  unique(c("s", get_infected_status(dat), declared, "i"))
}

# States that lead to "i" without another infection, whose members at step 1
# need an infection time
get_infected_states <- function(dat) {
  transitions <- declared_transitions(dat$control)
  from <- vapply(transitions, `[[`, character(1), "from")
  to <- vapply(transitions, `[[`, character(1), "to")
  out <- unique(c("i", get_infected_status(dat)))
  repeat {
    new <- setdiff(from[to %in% out], c(out, "s"))
    if (length(new) == 0) {
      return(out)
    }
    out <- c(out, new)
  }
}

# Called by control.net() with its arguments, and again at the start of a
# simulation, since the control object may have been edited
check_infected_status <- function(control) {
  status <- control[["infected.status"]]
  if (!is.character(status) || length(status) != 1 || is.na(status) || status %in% c("", "s")) {
    stop("`infected.status` must be the name of one disease status other than \"s\"",
         call. = FALSE)
  }
  if (!is.null(control[["type"]]) && status != "i") {
    stop("`infected.status` must be \"i\" in models with a built-in `type`",
         call. = FALSE)
  }

  # Two of them could each move someone in the same step, and would draw
  # competing transitions one after the other
  declared <- names(declared_modules(control))
  if (length(declared) > 1) {
    stop("Put all transitions in one net_transitions() module. This model has ",
         length(declared), ": ", paste(declared, collapse = ", "), call. = FALSE)
  }

  # Names of the counts that the built-in modules of the model save
  taken <- c(
    if (uses_module(control, infection.net, infection.2g.net)) paste0("s", status, ".flow"),
    if (uses_module(control, arrivals.net, arrivals.2g.net)) "a.flow",
    if (uses_module(control, departures.net, departures.2g.net)) {
      paste0("d", get_model_states(list(control = control)), ".flow")
    }
  )
  clash <- intersect(names(declared_transitions(control)), taken)
  if (length(clash) > 0) {
    stop("The built-in infection, arrivals, or departures module already saves ",
         "counts named ", paste(clash, collapse = ", "),
         ". Give the transition another name", call. = FALSE)
  }
}

# Stop when the inputs do not fit a model with declared states, in ways that would
# give wrong counts without an error. `status` holds the state of each person at
# the start of the simulation, or of the restart.
check_declared_model <- function(dat, status) {
  control <- dat$control
  if (length(declared_transitions(control)) == 0) {
    return(invisible())
  }
  check_infected_status(control)
  states <- get_model_states(dat)
  groups <- get_param(dat, "groups")
  if (groups > 2) {
    stop("Models with net_transitions() can have one or two groups, but the `group` ",
         "attribute of the network has ", groups, " values", call. = FALSE)
  }

  # Initial conditions, which a restart does not have
  sizes <- grep("\\.num(\\.g2)?$", names(dat$init), value = TRUE)
  if (length(sizes) > 0 && !is.null(dat$init$status.vector)) {
    stop("Use status.vector or ", paste(sizes, collapse = ", "), " in init.net(), not both",
         call. = FALSE)
  }
  if (!is.null(dat$init$infTime.vector)) {
    stop("infTime.vector in init.net() is only for models with a built-in `type`",
         call. = FALSE)
  }
  sizes_g2 <- grep("\\.g2$", sizes, value = TRUE)
  if (groups == 1 && length(sizes_g2) > 0) {
    stop("In init.net() but the network has one group: ", paste(sizes_g2, collapse = ", "),
         call. = FALSE)
  }
  known <- paste0("the states of the model are ", paste0("\"", states, "\"", collapse = ", "))
  bad <- sizes[!(sub("\\.num(\\.g2)?$", "", sizes) %in% states)]
  if (length(bad) > 0) {
    stop("In init.net() but not a state of the model: ", paste(bad, collapse = ", "),
         ". Here ", known, call. = FALSE)
  }
  bad <- setdiff(as.character(status), states)
  if (length(bad) > 0) {
    stop("Some people start with the status ", paste0("\"", bad, "\"", collapse = ", "),
         ", but ", known, call. = FALSE)
  }

  one_group <- c("infection", "departures", "arrivals")[
    c(uses_module(control, infection.net), uses_module(control, departures.net), uses_module(control, arrivals.net))
  ]
  if (groups == 2 && length(one_group) > 0) {
    stop("The network has two groups. In control.net(), use ",
         paste0(one_group, ".2g.net in place of ", one_group, ".net", collapse = ", "),
         call. = FALSE)
  }
}

# Stop when a model with declared states does not have one departure rate for each
# of them. Called at every step, since parameters can change during a simulation.
check_departure_rates <- function(dat) {
  if (length(declared_modules(dat$control)) == 0) {
    return(invisible())
  }
  rates <- paste0("d", get_model_states(dat), ".rate")
  if (get_param(dat, "groups") == 2) {
    rates <- c(rates, paste0(rates, ".g2"))
  }
  bad <- rates[lengths(unclass(dat$param)[rates]) != 1]
  if (any(rates %in% names(dat$param)) && length(bad) > 0) {
    stop("The departures module needs one rate for each state. Missing from ",
         "param.net(), or not one number: ", paste(bad, collapse = ", "), call. = FALSE)
  }
}

#' @rdname net_transitions
#'
#' @param x An object of class `net_transitions`.
#'
#' @export
print.net_transitions <- function(x, ...) {
  transitions <- attr(x, "transitions")
  states <- unique(unlist(lapply(transitions, function(tr) c(tr$from, tr$to))))
  cat("Network Model Transitions")
  cat("\n=======================")
  cat("\nStates:", states, fill = 80)
  cat("\nFlows and Probabilities per Time Step")
  cat("\n-----------------------\n")
  print_transition_table(transitions)
  invisible(x)
}
