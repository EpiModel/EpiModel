
#' @title Declare a Transition Between Two States
#'
#' @description Describes one flow of an epidemic model: the state that people
#'              leave, the state that they enter, and how fast they move. Give
#'              one `transition()` per flow to [dcm_transitions()] to build a
#'              deterministic compartmental model, or to [net_transitions()] to
#'              build a module for a network model.
#'
#' @param from Name of the state that people leave, or `NULL` for people who
#'        enter the population, such as births.
#' @param to Name of the state that people enter, or `NULL` for people who leave
#'        the population, such as deaths.
#' @param rate For [dcm_transitions()], a one-sided formula with the rate of the
#'        transition per person in `from` per unit of time, such as
#'        `~ 1 / inf.dur`. With `from = NULL`, the total number who enter per
#'        unit of time.
#' @param prob For [net_transitions()], a one-sided formula with the probability
#'        that a person in `from` makes the transition in one time step, such as
#'        `~ rec.rate`. To start from a rate, use `~ 1 - exp(-rate)` if this is
#'        the only transition out of `from`. For rates `a` and `b` of two
#'        transitions, use `~ a / (a + b) * (1 - exp(-(a + b)))` for the first.
#'
#' @return
#' An object of class `transition`.
#'
#' @seealso [dcm_transitions()] and [net_transitions()] for the variables that a
#'          formula may use.
#'
#' @keywords parameterization
#' @export
#'
#' @examples
#' # Recovery at a constant rate
#' transition("i.num", "r.num", rate = ~ rec.rate)
#'
#' # Births in proportion to the population size
#' transition(NULL, "s.num", rate = ~ a.rate * num)
#'
#' # Recovery in a network model, more likely with treatment
#' transition("i", "r", prob = ~ ifelse(treated == 1, tx.rate, rec.rate))
#'
transition <- function(from, to, rate = NULL, prob = NULL) {
  is_state <- function(x) is.null(x) || (is.character(x) && length(x) == 1 && !is.na(x) && nzchar(x))
  if (!is_state(from) || !is_state(to)) {
    stop("`from` and `to` must each be the name of one state, or NULL", call. = FALSE)
  }
  if (is.null(from) && is.null(to)) {
    stop("`from` and `to` cannot both be NULL", call. = FALSE)
  }
  # Without the names of a value such as states["infected"], so that states can
  # be compared
  from <- as.vector(from)
  to <- as.vector(to)
  if (identical(from, to)) {
    stop("`from` and `to` are both \"", from, "\"", call. = FALSE)
  }
  if (is.null(rate) == is.null(prob)) {
    stop("Specify either `rate`, for dcm_transitions(), or `prob`, for ",
         "net_transitions()", call. = FALSE)
  }
  kind <- if (is.null(prob)) "rate" else "prob"
  value <- if (is.null(prob)) rate else prob
  if (!is_one_sided(value)) {
    stop("`", kind, "` must be a one-sided formula, such as ~ rec.rate", call. = FALSE)
  }

  structure(list(from = from, to = to, kind = kind, value = value), class = "transition")
}

#' @export
print.transition <- function(x, ...) {
  cat("Transition: ", transition_label(x), "\n", sep = "")
  cat(if (x$kind == "rate") "Rate: " else "Probability: ", deparse1(x$value[[2]]), "\n", sep = "")
  invisible(x)
}

is_one_sided <- function(x) {
  inherits(x, "formula") && length(x) == 2
}

# "i.num -> r.num", with "(in)" and "(out)" outside of the population
transition_label <- function(x) {
  paste(if (is.null(x$from)) "(in)" else x$from, "->", if (is.null(x$to)) "(out)" else x$to)
}

# One line per transition: the flow, the states, and the rate or probability
print_transition_table <- function(x) {
  labels <- vapply(x, transition_label, character(1))
  values <- vapply(x, function(tr) deparse1(tr$value[[2]]), character(1))
  cat(paste0(format(names(x)), "  ", format(labels), "  ", values), sep = "\n")
}

# Stop unless `x` is a list of transitions of the right kind, "rate" or "prob",
# each with its own name
check_transition_list <- function(x, caller, kind) {
  if (length(x) == 0) {
    stop(caller, "() needs at least one transition()", call. = FALSE)
  }
  if (is.null(names(x)) || any(names(x) == "")) {
    stop("Name every transition in ", caller, "(), such as ",
         "ir.flow = transition(...)", call. = FALSE)
  }
  not_tr <- !vapply(x, inherits, logical(1), "transition")
  if (any(not_tr)) {
    stop("Not made with transition(): ", paste(names(x)[not_tr], collapse = ", "),
         call. = FALSE)
  }
  dup <- unique(names(x)[duplicated(names(x))])
  if (length(dup) > 0) {
    stop("More than one transition is named ", paste(dup, collapse = ", "),
         call. = FALSE)
  }
  other <- names(x)[vapply(x, `[[`, character(1), "kind") != kind]
  if (length(other) > 0) {
    stop(caller, "() needs `", kind, "` in each transition(), as in ",
         if (kind == "rate") {
           "transition(\"i.num\", \"r.num\", rate = ~ rec.rate)"
         } else {
           "transition(\"i\", \"r\", prob = ~ rec.rate)"
         },
         ". Change: ", paste(other, collapse = ", "), call. = FALSE)
  }
}

# The variables and the functions that an expression refers to. Unlike
# all.vars(), leaves out the package in `pkg::fun` and the element in `x$name`.
expr_names <- function(expr) {
  vars <- character(0)
  funs <- character(0)
  walk <- function(e) {
    if (is.symbol(e)) {
      vars <<- c(vars, as.character(e))
    } else if (is.call(e)) {
      head <- if (is.symbol(e[[1]])) as.character(e[[1]]) else ""
      if (head %in% c("::", ":::")) {
        return(invisible())
      }
      if (head == "function") {
        # The arguments of a function are not variables of the formula
        inner <- expr_names(as.call(c(as.name("{"), as.list(e[[2]]), e[[3]])))
        vars <<- c(vars, setdiff(inner$vars, names(e[[2]])))
        funs <<- c(funs, setdiff(inner$funs, names(e[[2]])))
        return(invisible())
      }
      if (head == "") {
        walk(e[[1]])
      } else {
        funs <<- c(funs, head)
      }
      args <- as.list(e)[-1]
      if (head %in% c("$", "@")) {
        args <- args[1]
      }
      for (i in seq_along(args)) {
        # Skip the empty argument of a call such as x[, 1]
        if (!identical(args[[i]], quote(expr = ))) {
          walk(args[[i]])
        }
      }
    }
  }
  walk(expr)
  list(vars = unique(vars), funs = unique(funs))
}

# An environment for evaluating formulas that holds the functions they call and
# nothing else, so that a variable that was never defined is an error rather
# than the value of a global object with the same name. `formulas` is a named
# list, and the names are used in the error message.
formula_env <- function(formulas) {
  env <- new.env(parent = baseenv())
  found <- list()
  for (nm in names(formulas)) {
    fm <- formulas[[nm]]
    for (fun_name in expr_names(fm[[2]])$funs) {
      fun <- get0(fun_name, envir = environment(fm), mode = "function")
      if (is.null(fun)) {
        stop("The formula for ", nm, " calls ", fun_name, "(), which does not exist",
             call. = FALSE)
      }
      if (!is.null(found[[fun_name]]) && !identical(found[[fun_name]], fun)) {
        stop("The formulas call two different functions named ", fun_name,
             "(). Give them different names", call. = FALSE)
      }
      found[[fun_name]] <- fun
      if (!identical(fun, get0(fun_name, envir = baseenv(), mode = "function"))) {
        assign(fun_name, fun, envir = env)
      }
    }
  }
  env
}

# Constants of base R that a formula may use without defining them
formula_constants <- c("pi", "T", "F")
