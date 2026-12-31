
#' @title Build a Deterministic Compartmental Model From Its Transitions
#'
#' @description Writes the model function for a new model in [dcm()] from a list
#'              of the flows between its compartments, in place of differential
#'              equations written by hand.
#'
#' @param ... One [transition()] per flow, each named for the flow, such as
#'        `ir.flow = transition("i.num", "r.num", rate = ~ rec.rate)`. The names
#'        must end in `.flow`, or in `.flow` and a suffix, such as `ir.flow.g2`.
#' @param derived A named list of one-sided formulas for other quantities to
#'        calculate from the compartments and parameters, such as
#'        `list(prev = ~ i.num / num)`. The rates and the later formulas in the
#'        list may use them, and they are saved with the model output.
#'
#' @details
#' Pass the result to the `new.mod` argument of [control.dcm()]. The model
#' function that it writes has the same form as one written by hand. Each flow
#' is its rate multiplied by the size of the compartment that people leave, or
#' the rate itself for people who enter from outside of the population. The flow
#' is subtracted from the compartment that people leave, added to the one that
#' they enter, and saved as an output of the model. Print the object with
#' `code = TRUE` to show the function.
#'
#' The compartments are the states named in the transitions. Give the initial
#' size of each one in [init.dcm()], in any order. The flows start at zero and do
#' not go in [init.dcm()].
#'
#' @section Variables in Formulas:
#' Formulas may use the compartments, the parameters in [param.dcm()], the
#' quantities in `derived`, and the time `t`. They may also use `num`, the sum of
#' all compartments. When some compartments have names that end in `.g2`, `num` is
#' the sum of the others and `num.g2` is the sum of those. Define `num` in
#' `derived` to replace this. They may call any function that exists when the
#' model is built.
#'
#' [dcm()] stops with an error if a formula uses any other variable, even when an
#' object with that name exists in the workspace, or if the rate of a flow is
#' negative or missing at the first time step.
#'
#' @return
#' A model function of class `dcm_transitions`, for the `new.mod` argument of
#' [control.dcm()].
#'
#' @seealso [transition()], [control.dcm()], [dcm()]
#'
#' @keywords parameterization
#' @export
#'
#' @examples
#' # SEIR model with births and deaths
#' seir <- dcm_transitions(
#'   se.flow = transition("s.num", "e.num", rate = ~ inf.prob * act.rate * i.num / num),
#'   ei.flow = transition("e.num", "i.num", rate = ~ 1 / exp.dur),
#'   ir.flow = transition("i.num", "r.num", rate = ~ 1 / inf.dur),
#'   a.flow  = transition(NULL, "s.num", rate = ~ mu * num),
#'   ds.flow = transition("s.num", NULL, rate = ~ mu),
#'   de.flow = transition("e.num", NULL, rate = ~ mu),
#'   di.flow = transition("i.num", NULL, rate = ~ mu),
#'   dr.flow = transition("r.num", NULL, rate = ~ mu),
#'   derived = list(prev = ~ i.num / num)
#' )
#' seir
#'
#' # Three model runs that differ in the act rate
#' param <- param.dcm(inf.prob = 0.05, act.rate = c(5, 10, 15), exp.dur = 5,
#'                    inf.dur = 10, mu = 1 / (70 * 365))
#' init <- init.dcm(s.num = 9999, e.num = 0, i.num = 1, r.num = 0)
#' control <- control.dcm(nsteps = 365, new.mod = seir)
#' mod <- dcm(param, init, control)
#' mod
#' plot(mod, y = "prev")
#'
#' # Seasonal transmission with waning immunity
#' seasonal <- dcm_transitions(
#'   si.flow = transition("s.num", "i.num", rate = ~ beta.t * i.num / num),
#'   ir.flow = transition("i.num", "r.num", rate = ~ rec.rate),
#'   rs.flow = transition("r.num", "s.num", rate = ~ wane.rate),
#'   derived = list(beta.t = ~ beta * (1 + amp * cos(2 * pi * t / 365)))
#' )
#' param <- param.dcm(beta = 0.4, amp = 0.2, rec.rate = 0.2, wane.rate = 1 / 180)
#' init <- init.dcm(s.num = 9999, i.num = 1, r.num = 0)
#' control <- control.dcm(nsteps = 365 * 3, new.mod = seasonal)
#' mod <- dcm(param, init, control)
#' plot(mod)
#'
dcm_transitions <- function(..., derived = list()) {
  transitions <- list(...)
  check_transition_list(transitions, "dcm_transitions")

  if (!is.list(derived) || (length(derived) > 0 && (is.null(names(derived)) || any(names(derived) == "")))) {
    stop("`derived` must be a named list of formulas", call. = FALSE)
  }
  bad <- names(derived)[!vapply(derived, is_one_sided, logical(1))]
  if (length(bad) > 0) {
    stop("Not a one-sided formula in `derived`: ", paste(bad, collapse = ", "),
         call. = FALSE)
  }

  flows <- names(transitions)
  compartments <- unique(unlist(lapply(transitions, function(x) c(x$from, x$to)),
                                use.names = FALSE))
  derived <- c(dcm_default_num(compartments, names(derived)), derived)
  check_dcm_names(flows, compartments, names(derived))

  rates <- lapply(transitions, `[[`, "rate")
  fun_env <- formula_env(c(rates, derived))
  # Keep the functions that the formulas call, and not the place where the
  # formulas were written, which could hold large objects
  for (name in flows) {
    environment(transitions[[name]]$rate) <- fun_env
  }
  for (name in names(derived)) {
    environment(derived[[name]]) <- fun_env
  }

  structure(
    as.function(c(alist(t = , t0 = , parms = ),
                  dcm_transitions_body(transitions, compartments, derived)),
                envir = fun_env),
    transitions = transitions,
    compartments = compartments,
    derived = derived,
    class = c("dcm_transitions", "function")
  )
}

# Formulas for the population size, which is by group when the names of some
# compartments end in .g2, as in the built-in two-group models
dcm_default_num <- function(compartments, defined) {
  sum_of <- function(x) {
    total <- Reduce(function(a, b) call("+", a, b), lapply(x, as.name))
    stats::as.formula(call("~", total), env = baseenv())
  }
  g2 <- grepl("\\.g2$", compartments)
  groups <- Filter(length, list(num = compartments[!g2], num.g2 = compartments[g2]))
  for (name in names(groups)) {
    if (name %in% groups[[name]] && length(groups[[name]]) > 1) {
      stop("Rename the compartment ", name, ", which is the name of the total ",
           "of the compartments", call. = FALSE)
    }
  }
  lapply(groups[!(names(groups) %in% c(defined, compartments))], sum_of)
}

check_dcm_names <- function(flows, compartments, derived) {
  all_names <- c(flows, compartments, derived)

  reserved <- c("t", "t0", "parms", "time", "run", "recursive", "use.names")
  invalid <- all_names[make.names(all_names) != all_names | all_names %in% reserved]
  if (length(invalid) > 0) {
    stop("These names cannot be used for a flow, a compartment, or a derived ",
         "quantity: ", paste(unique(invalid), collapse = ", "), call. = FALSE)
  }
  dup <- unique(all_names[duplicated(all_names)])
  if (length(dup) > 0) {
    stop("Used for more than one flow, compartment, or derived quantity: ",
         paste(dup, collapse = ", "), call. = FALSE)
  }
  # dcm() turns every output with .flow in its name into counts per time step
  bad_flow <- flows[!grepl("\\.flow($|\\.)", flows)]
  if (length(bad_flow) > 0) {
    stop("The name of a transition must end in .flow, such as ir.flow or ",
         "ir.flow.g2. Rename: ", paste(bad_flow, collapse = ", "), call. = FALSE)
  }
  bad_other <- grep(".flow", c(compartments, derived), value = TRUE)
  if (length(bad_other) > 0) {
    stop("Only transitions can have \"flow\" in their names. Rename: ",
         paste(bad_other, collapse = ", "), call. = FALSE)
  }
}

# Body of the model function, in the form used for the built-in models: the
# derived quantities, the flows, then a list with the derivatives of the
# compartments and of the flows, followed by the derived quantities
dcm_transitions_body <- function(transitions, compartments, derived) {
  assign_call <- function(name, value) call("<-", as.name(name), value)

  derived_calls <- Map(function(name, x) assign_call(name, x[[2]]),
                       names(derived), derived)
  flow_calls <- Map(function(name, x) {
    rate <- x$rate[[2]]
    if (!is.null(x$from)) {
      rate <- call("*", rate, as.name(x$from))
    }
    assign_call(name, rate)
  }, names(transitions), transitions)

  derivs <- lapply(compartments, function(comp) {
    out <- NULL
    for (flow in names(transitions)) {
      if (identical(transitions[[flow]]$to, comp)) {
        out <- if (is.null(out)) as.name(flow) else call("+", out, as.name(flow))
      } else if (identical(transitions[[flow]]$from, comp)) {
        out <- if (is.null(out)) call("-", as.name(flow)) else call("-", out, as.name(flow))
      }
    }
    out
  })
  names(derivs) <- compartments

  derivs <- as.call(c(as.name("c"), derivs, lapply(names(transitions), as.name)))
  outputs <- lapply(names(derived), as.name)
  names(outputs) <- names(derived)

  steps <- c(as.name("{"), unname(derived_calls), unname(flow_calls),
             as.call(c(as.name("list"), derivs, outputs)))
  call("{", call("with", quote(as.list(c(t0, parms))), as.call(steps)))
}

# Check the inputs to dcm() for a model built with dcm_transitions(). Returns
# `init` in the order of the derivatives, which deSolve matches to the states by
# position, with the flows added.
init_dcm_transitions <- function(model, param, init) {
  compartments <- attr(model, "compartments")
  derived <- attr(model, "derived")
  transitions <- attr(model, "transitions")
  flows <- names(transitions)

  missing_init <- setdiff(compartments, names(init))
  if (length(missing_init) > 0) {
    stop("init.dcm() has no initial size for: ", paste(missing_init, collapse = ", "),
         call. = FALSE)
  }
  extra_init <- setdiff(names(init), compartments)
  if (length(extra_init) > 0) {
    stop("In init.dcm() but not a compartment of the model: ",
         paste(extra_init, collapse = ", "),
         if (any(extra_init %in% flows)) ". The flows start at zero and do not go in init.dcm()",
         call. = FALSE)
  }

  both <- intersect(names(param), c(compartments, names(derived), flows, "t"))
  if (length(both) > 0) {
    stop("In param.dcm() but also a compartment, flow, derived quantity, or the ",
         "time in the model: ", paste(both, collapse = ", "), call. = FALSE)
  }

  known <- c(compartments, names(param), "t", setdiff(formula_constants, names(derived)))
  check_used <- function(name, formula) {
    unknown <- setdiff(expr_names(formula[[2]])$vars, known)
    if (length(unknown) > 0) {
      later <- intersect(unknown, names(derived))
      stop("The formula for ", name, " uses ",
           paste(unknown, collapse = ", "), ", which is not ",
           if (length(later) > 0) {
             "defined before it in `derived`"
           } else {
             "a compartment, a parameter in param.dcm(), or a derived quantity"
           }, call. = FALSE)
    }
  }
  for (name in names(derived)) {
    check_used(name, derived[[name]])
    known <- c(known, name)
  }
  for (name in flows) {
    check_used(name, transitions[[name]]$rate)
  }

  zero_flows <- stats::setNames(as.list(rep(0, length(flows))), flows)
  c(init[compartments], zero_flows)
}

# The function that the solver calls. deSolve reads the results by position, so
# a formula that gives no value or several at a later time would shift the
# results after it. This also changes the names of the derivatives, as in
# c(x = 1:2). as.numeric() is for models that give integers, which the solvers
# do not accept, and drops names, which deSolve would add to the output names.
dcm_solver_fun <- function(model) {
  compartments <- attr(model, "compartments")
  function(t, t0, parms) {
    out <- model(t, t0, parms)
    if (length(out[[1]]) != length(t0) || any(lengths(out[-1]) != 1) ||
          !identical(names(out[[1]])[seq_along(compartments)], compartments)) {
      check_dcm_rates(model, t, t0, parms, negative.ok = TRUE)
    }
    lapply(out, as.numeric)
  }
}

# Stop when a rate or a derived quantity is not one valid number, where the
# solver would give an error that does not name it. After the first time step,
# the error of the solver may take a rate slightly below zero.
check_dcm_rates <- function(model, t, t0, parms, negative.ok = FALSE) {
  env <- list2env(c(as.list(t0), as.list(parms), list(t = t)),
                  parent = environment(model))
  describe <- function(value) {
    if (length(value) == 0) "empty" else paste(utils::head(format(value), 5), collapse = " ")
  }
  derived <- attr(model, "derived")
  for (name in names(derived)) {
    value <- eval(derived[[name]][[2]], env)
    if (!(is.numeric(value) || is.logical(value)) || length(value) != 1) {
      stop("The formula for ", name, " must give one number, but at time ", t,
           " it gives ", describe(value), call. = FALSE)
    }
    assign(name, value, envir = env)
  }
  transitions <- attr(model, "transitions")
  for (name in names(transitions)) {
    value <- eval(transitions[[name]]$rate[[2]], env)
    if (!(is.numeric(value) || is.logical(value)) || length(value) != 1 ||
          !is.finite(value) || (value < 0 && !negative.ok)) {
      stop("The rate of ", name, " must be one number that is not negative, ",
           "but at time ", t, " it is ", describe(value), call. = FALSE)
    }
  }
}

#' @rdname dcm_transitions
#'
#' @param x An object of class `dcm_transitions`.
#' @param code If `TRUE`, print the model function in place of the summary.
#'
#' @export
print.dcm_transitions <- function(x, code = FALSE, ...) {
  if (code) {
    fun <- x
    attributes(fun) <- NULL
    cat(deparse(fun), sep = "\n")
    return(invisible(x))
  }

  transitions <- attr(x, "transitions")
  compartments <- attr(x, "compartments")
  derived <- attr(x, "derived")

  formulas <- c(derived, lapply(transitions, `[[`, "rate"))
  used <- unique(unlist(lapply(formulas, function(fm) expr_names(fm[[2]])$vars)))
  params <- setdiff(used, c(compartments, names(derived), "t", formula_constants))

  cat("DCM Transitions")
  cat("\n=======================")
  cat("\nCompartments:", compartments, fill = 80)
  cat("Parameters:", params, fill = 80)
  cat("\nFlows and Rates")
  cat("\n-----------------------\n")
  labels <- vapply(transitions, transition_label, character(1))
  rates <- vapply(transitions, function(tr) deparse1(tr$rate[[2]]), character(1))
  cat(paste0(format(names(transitions)), "  ", format(labels), "  ", rates), sep = "\n")
  if (length(derived) > 0) {
    cat("\nDerived Quantities")
    cat("\n-----------------------\n")
    values <- vapply(derived, function(fm) deparse1(fm[[2]]), character(1))
    cat(paste(names(derived), "=", values), sep = "\n")
  }
  invisible(x)
}
