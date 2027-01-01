# Network-related Utility Functions -----------------------------------------

cap_ncores <- function(ncores, detected = parallel::detectCores()) {
  if (!is.numeric(ncores) || length(ncores) != 1 || is.na(ncores) ||
        !is.finite(ncores) || ncores < 1) {
    stop("`ncores` must be a positive finite number.", call. = FALSE)
  }

  if (!is.numeric(detected) || length(detected) != 1 || is.na(detected) ||
        !is.finite(detected) || detected < 1) {
    return(ncores)
  }

  return(min(detected, ncores))
}

# Warn when the user code passed to netsim() or netdx() in `...` (modules,
# updaters, trackers, network model formulas) refers to global objects, or to
# functions from packages attached in this session, that the workers do not
# have (#1104). Code defined in a script looks these up in the global
# environment and on the search path, and workers in separate R sessions
# (multisession, cluster) start with neither. Sequential and forked
# (multicore) workers share this session's, so they are not checked. Nothing
# is exported: the user decides how the workers get what the code needs.
warn_worker_globals <- function(fn, ...) {
  if (inherits(future::plan(), c("sequential", "multicore"))) {
    return(invisible(NULL))
  }
  found <- worker_globals(list(...))
  if (length(found) == 0) {
    return(invisible(NULL))
  }
  uses <- paste0("  ", names(found), ": ", vapply(found, paste, character(1), collapse = ", "))
  warning(
    fn, "() runs the simulations in separate R sessions, which do not have the global objects ",
    "or attached packages of this one. Code passed to ", fn, "() uses:\n",
    paste(uses, collapse = "\n"),
    "\nSee the Parallel Simulation section of ?netsim.",
    call. = FALSE
  )
}

# The global objects, and the functions from packages that the workers do not
# attach, that the user code in `objs` refers to, grouped by where the code
# was found (such as "control$my.FUN")
worker_globals <- function(objs) {
  on_workers <- worker_packages()
  queue <- find_user_code(objs)
  queue <- queue[order(lengths(lapply(queue, `[[`, "path")))]
  done <- list()
  found <- character(0)
  while (length(queue) > 0) {
    obj <- queue[[1]]$obj
    path <- queue[[1]]$path
    queue <- queue[-1]
    if (any(vapply(done, identical, logical(1), obj))) next
    done <- c(done, list(obj))

    g <- tryCatch({
      expr <- if (is.function(obj)) obj else as.call(c(as.name("{"), formula_term_args(obj)))
      globals::globalsOf(expr, envir = environment(obj), substitute = FALSE,
                         mustExist = FALSE, recursive = TRUE)
    }, error = function(e) NULL)
    where <- attr(g, "where")
    inner <- list()
    for (i in seq_along(g)) {
      env <- where[[i]]
      if (!is.environment(env) || identical(env, baseenv()) || isNamespace(env)) next
      if (identical(env, globalenv())) {
        name <- paste0(names(g)[i], if (is.function(g[[i]])) "()")
      } else if (startsWith(environmentName(env), "package:")) {
        pkg <- sub("^package:", "", environmentName(env))
        if (pkg %in% on_workers) next
        name <- paste0(names(g)[i], "() from ", pkg)
      } else {
        # an environment that travels with the code, such as the trimmed
        # environment of a fitted model's formula, which holds the formation
        # formula from the script; scanned next, under the same path
        inner <- c(inner, find_user_code(g[[i]], path))
        next
      }
      if (!name %in% names(found)) {
        found[name] <- paste(utils::head(path, 2), collapse = "")
      }
    }
    queue <- c(inner, queue)
  }
  if (length(found) == 0) {
    return(list())
  }
  split(names(found), factor(found, levels = unique(found)))
}

# Functions and formulas in `x`, walked recursively through lists, that come
# from a script rather than from package code: their environment leads to the
# global environment, or to the base environment for formulas trimmed with
# trim_env(), which may hold user formulas in turn. Each comes with its path
# in `x`, such as c("control", "$my.FUN").
find_user_code <- function(x, path = character(0)) {
  if (inherits(x, "net_transitions")) {
    # The functions that its formulas call, kept in the environment they share
    x <- as.list(environment(attr(x, "transitions")[[1]]$value))
    return(find_user_code(x, path))
  }
  if (is.function(x) || inherits(x, "formula")) {
    env <- environment(x)
    top <- if (is.environment(env)) topenv(env)
    if (identical(top, globalenv()) || identical(top, baseenv())) {
      return(list(list(obj = x, path = path)))
    }
    return(list())
  }
  if (is.list(x) && !is.data.frame(x) && !inherits(x, "network")) {
    x <- unclass(x)
    nms <- if (is.null(names(x))) character(length(x)) else names(x)
    out <- lapply(seq_along(x), function(i) {
      step <- if (!nzchar(nms[i])) {
        paste0("[[", i, "]]")
      } else if (length(path) == 0) {
        nms[i]
      } else {
        paste0("$", nms[i])
      }
      find_user_code(x[[i]], c(path, step))
    })
    return(unlist(out, recursive = FALSE))
  }
  list()
}

# The expressions that a network model formula evaluates: the arguments of its
# terms, and the terms of formulas passed to operator terms such as
# Passthrough(), but not the term names (edges, concurrent), which are not R
# objects
formula_term_args <- function(expr) {
  if (!is.call(expr)) {
    return(list())
  }
  if (identical(expr[[1]], as.name("~"))) {
    return(formula_term_args(expr[[length(expr)]]))
  }
  args <- unname(as.list(expr)[-1])
  if (is.name(expr[[1]]) && as.character(expr[[1]]) %in% c("+", "-", "(", "offset")) {
    return(unlist(lapply(args, formula_term_args), recursive = FALSE))
  }
  is_formula <- vapply(args, function(a) is.call(a) && identical(a[[1]], as.name("~")), logical(1))
  c(args[!is_formula], unlist(lapply(args[is_formula], formula_term_args), recursive = FALSE))
}

# Packages attached on a worker that runs EpiModel code: the default packages,
# future, and EpiModel with the packages it depends on
worker_packages <- function() {
  pkgs <- "EpiModel"
  i <- 0
  while (i < length(pkgs)) {
    i <- i + 1
    deps <- utils::packageDescription(pkgs[i], fields = "Depends")
    if (!is.na(deps)) {
      deps <- sub("^\\s*([[:alnum:].]+).*$", "\\1", strsplit(deps, ",")[[1]])
      pkgs <- union(pkgs, setdiff(deps, "R"))
    }
  }
  c("base", getOption("defaultPackages"), "future", pkgs)
}

#' @title Check Degree Distribution for Balance in Target Statistics
#'
#' @description Checks for consistency in the implied network statistics
#'              of a two-group network in which the group size and
#'              group-specific degree distributions are specified.
#'
#' @param num.g1 Number of nodes in group 1.
#' @param num.g2 Number of nodes in group 2.
#' @param deg.dist.g1 Vector with fractional degree distribution for group 1.
#' @param deg.dist.g2 Vector with fractional degree distribution for group 2.
#'
#' @details
#' This function outputs the number of nodes of degree 0 to g, where g is the
#' length of a fractional degree distribution vector, given that vector and the
#' size of the group. This utility is used to check for balance in implied
#' degree given that fractional distribution within two-group network
#' simulations, in which the degree-constrained counts must be equal across
#' groups.
#'
#' @export
#' @keywords netUtils
#'
#' @examples
#' # An unbalanced distribution
#' check_degdist_bal(num.g1 = 500, num.g2 = 500,
#'                   deg.dist.g2 = c(0.40, 0.55, 0.03, 0.02),
#'                   deg.dist.g1 = c(0.48, 0.41, 0.08, 0.03))
#'
#' # A balanced distribution
#' check_degdist_bal(num.g1 = 500, num.g2 = 500,
#'                   deg.dist.g1 = c(0.40, 0.55, 0.04, 0.01),
#'                   deg.dist.g2 = c(0.48, 0.41, 0.08, 0.03))
#'
check_degdist_bal <- function(num.g1, num.g2,
                              deg.dist.g1, deg.dist.g2) {
  deg.counts.g1 <- deg.dist.g1 * num.g1
  deg.counts.g2 <- deg.dist.g2 * num.g2
  tot.deg.g1 <- sum(deg.counts.g1 * (seq_along(deg.dist.g1) - 1))
  tot.deg.g2 <- sum(deg.counts.g2 * (seq_along(deg.dist.g2) - 1))
  mat <- matrix(c(deg.dist.g1, deg.counts.g1,
                  deg.dist.g2, deg.counts.g2), ncol = 4)
  mat <- rbind(mat, c(sum(deg.dist.g1), tot.deg.g1, sum(deg.dist.g2),
                      tot.deg.g2))
  colnames(mat) <- c("g1.dist", "g1.cnt", "g2.dist", "g2.cnt")
  rownames(mat) <- c(paste0("Deg", 0:(length(deg.dist.g1) - 1)), "Edges")
  cat("Degree Distribution Check\n")
  cat("=============================================\n")
  print(mat, print.gap = 3)
  cat("=============================================\n")
  reldiff <- (tot.deg.g1 - tot.deg.g2) / tot.deg.g2
  absdiff <- abs(tot.deg.g1 - tot.deg.g2)
  if (sum(deg.dist.g1) <= 0.999 || sum(deg.dist.g1) >= 1.001 ||
        sum(deg.dist.g2) <= 0.999 || sum(deg.dist.g2) >= 1.001 || absdiff > 1) {
    if (sum(deg.dist.g1) <= 0.999 || sum(deg.dist.g1) >= 1.001) {
      cat("** deg.dist.g1 TOTAL != 1 \n")
    }
    if (sum(deg.dist.g2) <= 0.999 || sum(deg.dist.g2) >= 1.001) {
      cat("** deg.dist.g2 TOTAL != 1 \n")
    }
    if (absdiff > 1) {
      if (tot.deg.g1 > tot.deg.g2) {
        msg <- "Group 1 Edges > Group 2 Edges:"
      } else {
        msg <- "Group 1 Edges < Group 2 Edges:"
      }
      cat("**", msg, round(reldiff, 3), "Rel Diff \n")
    }
  } else {
    cat("** Edges balanced ** \n")
  }
  invisible(c(tot.deg.g1, deg.counts.g1, deg.counts.g2))
}


#' @title Create a TEA Variable for Infection Status for `ndtv` Animations
#'
#' @description Creates a new color-named temporally-extended attribute (TEA)
#'              variable in a `networkDynamic` object containing a disease
#'              status TEA in numeric format.
#'
#' @param nd An object of class `networkDynamic`.
#' @param old.var Old TEA variable name.
#' @param old.sus Status value for susceptible in old TEA variable.
#' @param old.inf Status value for infected in old TEA variable.
#' @param old.rec Status value for recovered in old TEA variable.
#' @param new.var New TEA variable name to be stored in `networkDynamic`
#'        object.
#' @param new.sus Status value for susceptible in new TEA variable.
#' @param new.inf Status value for infected in new TEA variable.
#' @param new.rec Status value for recovered in new TEA variable.
#' @param verbose If `TRUE`, print progress to console.
#'
#' @details
#' The `ndtv` package (<https://cran.r-project.org/package=ndtv>)
#' produces animated visuals for dynamic networks with evolving edge structures
#' and nodal attributes. Nodal attribute dynamics in `ndtv` movies require
#' a temporally extended attribute (TEA) containing a standard R color for each
#' node at each time step. By default, the `EpiModel` package uses TEAs to
#' store disease status history in network model simulations run in
#' [netsim()]. But that status TEA is in numeric format (0, 1, 2).
#' The `color_tea` function transforms those numeric values of that disease
#' status TEA into a TEA with color values in order to visualize status changes
#' in `ndtv`.
#'
#' The convention in [plot.netsim()] is to color the susceptible
#' nodes as blue, infected nodes as red, and recovered nodes as green. Alternate
#' colors may be specified using the `new.sus`, `new.inf`, and
#' `new.rec` parameters, respectively.
#'
#' Using the `color_tea` function with a `netsim` object requires that
#' TEAs for disease status be used and that the `networkDynamic` object be
#' saved in the output: `tergmListe` must be  set to `FALSE` in
#' [control.net()].
#'
#' @return The updated object of class `networkDynamic`.
#'
#' @seealso [netsim()] and the `ndtv` package documentation.
#' @keywords colorUtils
#' @export
#'
color_tea <- function(nd, old.var = "testatus", old.sus = "s", old.inf = "i",
                      old.rec = "r", new.var = "ndtvcol", new.sus = NULL,
                      new.inf = NULL, new.rec = NULL, verbose = TRUE) {
  if (is.null(new.inf)) {
    new.inf <- adjustcolor(epi_colors(3)[2], 0.85)
  }
  if (is.null(new.sus)) {
    new.sus <- adjustcolor(epi_colors(3)[1], 0.85)
  }
  if (is.null(new.rec)) {
    new.rec <- adjustcolor(epi_colors(3)[3], 0.85)
  }
  times <- seq_len(max(get.change.times(nd)))
  for (at in times) {
    stat <- get.vertex.attribute.active(nd, old.var, at = at)
    infected <- which(stat == old.inf)
    uninfected <- which(stat == old.sus)
    recovered <- which(stat == old.rec)
    nd <- activate.vertex.attribute(nd, prefix = new.var, value = new.inf,
                                    onset = at, terminus = Inf, v = infected)
    nd <- activate.vertex.attribute(nd, prefix = new.var, value = new.sus,
                                    onset = at, terminus = Inf, v = uninfected)
    nd <- activate.vertex.attribute(nd, prefix = new.var, value = new.rec,
                                    onset = at, terminus = Inf, v = recovered)
    if (verbose == TRUE) {
      cat("\n", at, "/", max(times), "\t", sep = "")
    }
  }
  return(nd)
}


#' @title Copy Vertex Attributes From Network to `netsim_dat` List
#'
#' @description Copies the vertex attributes stored on the network object to the
#'              main `attr` list in the `netsim_dat` data object.
#'
#' @inheritParams recovery.net
#' @param nw Network from which to copy vertex attributes.
#'
#' @inherit recovery.net return
#'
#' @seealso [get_formula_term_attr()], [get_attr_prop()],
#'          [auto_update_attr()], and
#'          [copy_datattr_to_nwattr()].
#' @keywords netUtils internal
#' @export
#'
copy_nwattr_to_datattr <- function(dat, nw) {
  otha <- list.vertex.attributes(nw)
  otha <- setdiff(otha, c("na", "vertex.names", "active",
                          "testatus.active", "tergm_pid"))
  if (length(otha) > 0) {
    epi_by <- get_control(dat, "epi.by", override.null.error = TRUE)
    for (i in seq_along(otha)) {
      va <- get_vertex_attribute(nw, otha[i])
      dat <- set_attr(dat, otha[i], va)
      if (!is.null(epi_by) && epi_by == otha[i]) {
        dat$run$epi.by.vals <- unique(va)
      }
    }
  }
  return(dat)
}


# Copy the vertex attributes of a census layer other than the first into the
# nodal attributes, as copy_nwattr_to_datattr() does for the first layer. An
# attribute already set from the first layer must hold the same values.
copy_census_attrs <- function(dat, nw, network) {
  epi_by <- get_control(dat, "epi.by", override.null.error = TRUE)
  for (a in census_attributes(nw)) {
    va <- get_vertex_attribute(nw, a)
    cur <- get_attr(dat, a, override.null.error = TRUE)
    if (is.null(cur)) {
      dat <- set_attr(dat, a, va)
      if (!is.null(epi_by) && epi_by == a) {
        dat$run$epi.by.vals <- unique(va)
      }
    } else if (!identical(is.na(cur), is.na(va)) ||
                 any(cur != va, na.rm = TRUE)) {
      stop("The `", a, "` attribute on the network of layer 1 differs from ",
           "the one on census layer ", network, ". Set the same values on ",
           "both networks, or remove it from one of them.", call. = FALSE)
    }
  }
  dat
}

#' @title Copy Vertex Attributes from the `netsim_dat` List to the Network
#'        Objects
#'
#' @description Copies the vertex attributes stored on the main `attr` list
#'              of the `netsim_dat` object to each of the network objects
#'              stored on the `netsim_dat` object.
#'
#' @inheritParams recovery.net
#'
#' @inherit recovery.net return
#'
#' @seealso [get_formula_term_attr()], [get_attr_prop()],
#'          [auto_update_attr()], and
#'          [copy_nwattr_to_datattr()].
#' @keywords netUtils internal
#' @export
#'
copy_datattr_to_nwattr <- function(dat) {
  nwterms <- dat$run$nwterms
  special.attr <- "status"
  if (dat$param$groups == 2) {
    special.attr <- c(special.attr, "group")
  }
  nwterms <- union(nwterms, special.attr)
  attr.to.copy <- union(nwterms, special.attr)
  attr <- get_attr_list(dat, attr.to.copy)
  if (length(attr.to.copy) > 0) {
    if (length(attr.to.copy) == 1) {
      for (net_index in seq_len(dat$num.nw)) {
        net <- get_network(dat, network = net_index)
        net <- set_vertex_attribute(net, names(attr), attr[[1]])
        dat <- set_network(dat, nw = net, network = net_index)
      }
    } else {
      for (net_index in seq_len(dat$num.nw)) {
        net <- get_network(dat, network = net_index)
        net <- set_vertex_attribute(net, names(attr), attr)
        dat <- set_network(dat, nw = net, network = net_index)
      }
    }
  }
  return(dat)
}

#' @title Dissolution Coefficients for Stochastic Network Models
#'
#' @description Calculates dissolution coefficients, given a dissolution model
#'              and average edge duration, to pass as offsets to an ERGM/TERGM
#'              model fit in `netest`.
#'
#' @param dissolution Right-hand sided STERGM dissolution formula
#'        (see [netest()]). See below for list of supported
#'        dissolution models.
#' @param duration A vector of mean edge durations in arbitrary time units.
#' @param d.rate Departure or exit rate from the population, as a single
#'        homogeneous rate that applies to the entire population.
#'
#' @details
#' This function performs two calculations for dissolution coefficients
#' used in a network model estimated with [netest()]:
#'
#'  1. **Transformation:** the mean durations of edges in a network are
#'     mathematically transformed to logit coefficients.
#'  2. **Adjustment:** in a dynamic network simulation in an open
#'     population (in which there are departures), it is further necessary to
#'     adjust these coefficients; this upward adjustment accounts for
#'     departure as a competing risk to edge dissolution.
#'
#' The departure adjustment has a ceiling. Each time step a partnership ends
#' through the departure of either node with probability `1 - (1 - d.rate)^2`,
#' whatever the dissolution model, so its mean duration cannot exceed
#' `1 / (1 - (1 - d.rate)^2)`, about `1 / (2 * d.rate)`. The ratio of a
#' duration to this ceiling is the share of partnership endings that are
#' departures rather than dissolutions, and the adjusted coefficient is
#' `coef.adj = coef.crude - log(1 - ratio)`, which climbs steeply as the ratio
#' approaches 1: by 2.3 at 90% of the ceiling and by 4.6 at 99%. The function
#' stops with an error for a duration at or above the ceiling and warns for one
#' at or above 90% of it. A duration that close to the ceiling is usually a
#' noisy estimate from a small stratum, so check the duration before lowering
#' `d.rate`.
#'
#' The current dissolution models supported by this function and in network
#' model estimation in [netest()] are as follows:
#'
#'  * `~offset(edges)`: a homogeneous dissolution model in which the
#'         edge duration is the same for all partnerships. This requires
#'         specifying one duration value.
#'  * `~offset(edges) + offset(nodematch("<attr>"))`: a heterogeneous
#'         model in which the edge duration varies by whether the nodes in the
#'         dyad have similar values of a specified attribute. The duration
#'         vector should now contain two values: the first is the mean edge
#'         duration of non-matched dyads, and the second is the duration of the
#'         matched dyads.
#'  * `~offset(edges) + offset(nodemix("<attr>"))`: a heterogeneous
#'         model that extends the nodematch model to include non-binary
#'         attributes for homophily. The duration vector should first contain
#'         the base value, then the values for every other possible combination
#'         in the term.
#'
#'
#' @return
#' A list of class `disscoef` with the following elements:
#'
#'  * **dissolution:** right-hand sided STERGM dissolution formula
#'         passed in the function call.
#'  * **duration:** mean edge durations passed into the function.
#'  * **coef.crude:** mean durations transformed into logit
#'        coefficients.
#'  * **coef.adj:** crude coefficients adjusted for the risk of
#'        departure on edge persistence, if the `d.rate` argument is
#'        supplied.
#'  * **coef.form.corr:** corrections to be subtracted from formation
#'        coefficients.
#'  * **d.rate:** the departure rate.
#'  * **diss.model.type:** the form of the dissolution model; options
#'        include `edgesonly`, `nodematch`, and `nodemix`.
#'
#'
#' @export
#' @keywords netUtils
#'
#' @examples
#' ## Homogeneous dissolution model with no departures
#' dissolution_coefs(dissolution = ~offset(edges), duration = 25)
#'
#' ## Homogeneous dissolution model with departures
#' dissolution_coefs(dissolution = ~offset(edges), duration = 25,
#'                   d.rate = 0.001)
#'
#' ## Heterogeneous dissolution model in which same-race edges have
#' ## shorter duration compared to mixed-race edges, with no departures
#' dissolution_coefs(dissolution = ~offset(edges) + offset(nodematch("race")),
#'                   duration = c(20, 10))
#'
#' ## Heterogeneous dissolution model in which same-race edges have
#' ## shorter duration compared to mixed-race edges, with departures
#' dissolution_coefs(dissolution = ~offset(edges) + offset(nodematch("race")),
#'                   duration = c(20, 10), d.rate = 0.001)
#'
#' \dontrun{
#' ## Extended example for differential homophily by age group
#' # Set up the network with nodes categorized into 5 age groups
#' nw <- network_initialize(n = 1000)
#' age.grp <- sample(1:5, 1000, TRUE)
#' nw <- set_vertex_attribute(nw, "age.grp", age.grp)
#'
#' # durations = non-matched, age.grp1 & age.grp1, age.grp2 & age.grp2, ...
#' # TERGM will include differential homophily by age group with nodematch term
#' # Target stats for the formation model are overall edges, and then the number
#' # matched within age.grp 1, age.grp 2, ..., age.grp 5
#' form <- ~edges + nodematch("age.grp", diff = TRUE)
#' target.stats <- c(450, 100, 125, 40, 80, 100)
#'
#' # Target stats for the dissolution model are duration of non-matched edges,
#' # then duration of edges matched within age.grp 1, age.grp 2, ..., age.grp 5
#' durs <- c(60, 30, 80, 100, 125, 160)
#' diss <- dissolution_coefs(~offset(edges) +
#'                             offset(nodematch("age.grp", diff = TRUE)),
#'                           duration = durs)
#'
#' # Fit the TERGM
#' fit <- netest(nw, form, target.stats, diss)
#'
#' # Full diagnostics to evaluate model fit
#' dx <- netdx(fit, nsims = 10, ncores = 4, nsteps = 300)
#' print(dx)
#'
#' # Simulate one long time series to examine timed edgelist
#' dx <- netdx(fit, nsims = 1, nsteps = 5000, keep.tedgelist = TRUE)
#'
#' # Extract timed-edgelist
#' te <- as.data.frame(dx)
#' head(te)
#'
#' # Limit to non-censored edges
#' te <- te[which(te$onset.censored == FALSE & te$terminus.censored == FALSE),
#'          c("head", "tail", "duration")]
#' head(te)
#'
#' # Look up the age group of head and tail nodes
#' te$ag.head <- age.grp[te$head]
#' te$ag.tail <- age.grp[te$tail]
#' head(te)
#'
#' # Recover average edge durations for age-group pairing
#' mean(te$duration[te$ag.head != te$ag.tail])
#' mean(te$duration[te$ag.head == 1 & te$ag.tail == 1])
#' mean(te$duration[te$ag.head == 2 & te$ag.tail == 2])
#' mean(te$duration[te$ag.head == 3 & te$ag.tail == 3])
#' mean(te$duration[te$ag.head == 4 & te$ag.tail == 4])
#' mean(te$duration[te$ag.head == 5 & te$ag.tail == 5])
#' durs
#' }
#'
dissolution_coefs <- function(dissolution, duration, d.rate = 0) {
  # Error check for duration < 1
  if (any(duration < 1)) {
    stop("All values in duration must be >= 1")
  }
  # Check form of dissolution formula
  diss.model.type <- NA
  form.length <- length(strsplit(as.character(dissolution)[2], "[+]")[[1]])
  t1.edges <- grepl("offset[(]edges",
                    strsplit(as.character(dissolution)[2], "[+]")[[1]][1])
  if (form.length == 1 && t1.edges == TRUE) {
    diss.model.type <- "edgesonly"
  } else {
    if (form.length == 2 && t1.edges == TRUE) {
      t2 <- strsplit(as.character(dissolution)[2], "[+]")[[1]][2]
      if (grepl("offset[(]nodematch", t2)) {
        diss.model.type <- "nodematch"
      } else if (grepl("offset[(]nodemix", t2)) {
        diss.model.type <- "nodemix"
      } else {
        stop("The form of the dissolution argument is invalid. Type
              help(\'dissolution_coefs\') to see the set of options
              allowed.")
      }
    }
  }

  if (length(d.rate) > 1) {
    stop("Length of d.rate must be 1")
  }
  if (t1.edges == FALSE) {
    stop("Dissolution models must start with offset(edges)")
  }
  if (is.na(diss.model.type)) {
    stop("The form of the dissolution argument is invalid. Type ",
         "help('dissolution_coefs') to see the set of options allowed.")
  }
  if (diss.model.type == "edgesonly" && length(duration) > 1) {
    stop("Dissolution model length is 1, but number of duration was ",
         length(duration))
  }
  check_departure_ceiling(duration, d.rate)

  # Log transformation of duration to coefficient, with the adjustment for
  # departure as a competing risk; heterogeneous terms are relative to edges
  pg <- (duration - 1) / duration
  ps2 <- (1 - d.rate) ^ 2
  coef.crude <- log(pg / (1 - pg))
  coef.adj <- log(pg / (ps2 - pg))
  coef.form.corr <- log(1 + pg / (1 - pg))
  if (diss.model.type != "edgesonly") {
    coef.crude[-1] <- coef.crude[-1] - coef.crude[1]
    coef.adj[-1] <- coef.adj[-1] - coef.adj[1]
    coef.form.corr[-1] <- coef.form.corr[-1] - coef.form.corr[1]
  }

  out <- list()
  out$dissolution <- dissolution
  out$duration <- duration
  out$coef.crude <- coef.crude
  out$coef.adj <- coef.adj
  out$coef.form.corr <- coef.form.corr
  out$d.rate <- d.rate
  out$diss.model.type <- diss.model.type
  class(out) <- "disscoef"
  return(out)
}

#' @title Check Mean Edge Durations Against the Departure Ceiling
#'
#' @description Stops when a mean edge duration is at or above the departure
#'              ceiling and warns when one is at or above 90% of it, for
#'              [dissolution_coefs()].
#'
#' @param duration Vector of mean edge durations.
#' @param d.rate Departure rate, a single number.
#'
#' @details
#' The ceiling is `1 / (1 - (1 - d.rate)^2)`, the mean duration at which every
#' partnership ending is a departure; see the Details of [dissolution_coefs()].
#' The error and the warning carry the caller's call, so they name
#' `dissolution_coefs()`.
#'
#' @return `NULL`, invisibly.
#'
#' @keywords internal
check_departure_ceiling <- function(duration, d.rate) {
  call <- sys.call(-1)
  share <- duration * (1 - (1 - d.rate) ^ 2)
  if (!any(share >= 0.9)) {
    return(invisible(NULL))
  }
  ceiling <- 1 / (1 - (1 - d.rate) ^ 2)
  labels <- if (length(duration) == 1) {
    "duration"
  } else {
    paste0("duration[", seq_along(duration), "]")
  }
  and_list <- function(x) {
    if (length(x) == 1) {
      return(x)
    }
    paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
  }
  ceiling_str <- paste0(
    "the departure ceiling of ", signif(ceiling, 6), " for d.rate = ",
    format(d.rate, scientific = FALSE), " (1 / (2 * d.rate - d.rate^2))"
  )

  over <- which(share >= 1)
  if (length(over) > 0) {
    one <- length(over) == 1
    # Largest d.rate that admits the longest duration, rounded down to four
    # significant digits so the value in the message does admit it
    d.rate.max <- 1 - sqrt((max(duration) - 1) / max(duration))
    scale <- 10 ^ (3 - floor(log10(d.rate.max)))
    d.rate.max <- floor(d.rate.max * scale) / scale
    msg <- paste0(
      and_list(paste0(labels[over], " = ", signif(duration[over], 6))),
      if (one) " is" else " are", " at or above ", ceiling_str,
      ". At the ceiling departures alone end partnerships faster than the",
      " mean duration allows, so no dissolution coefficient can produce it.",
      " Lower ", if (one) "the duration" else "these durations",
      " below the ceiling, or if ", if (one) "it is" else "they are",
      " right, lower d.rate below ", format(d.rate.max, scientific = FALSE), "."
    )
    stop(simpleError(msg, call = call))
  }

  near <- which(share >= 0.9)
  one <- length(near) == 1
  msg <- paste0(
    and_list(paste0(labels[near], " = ", signif(duration[near], 6), " (",
                    formatC(100 * share[near], format = "f", digits = 1),
                    "%)")),
    if (one) " is" else " are", " at or above 90% of ", ceiling_str,
    ". The percentage is the share of partnership endings that are",
    " departures rather than dissolutions, and this close to the ceiling",
    " coef.adj rises steeply with the duration. Check ",
    if (one) "the duration" else "these durations",
    " first; d.rate is the other lever."
  )
  warning(simpleWarning(msg, call = call))
  invisible(NULL)
}


#' @title Table of Edge Censoring
#'
#' @description Outputs a table of the number and percent of edges that are
#'              left-censored, right-censored, both-censored, or uncensored for
#'              a `networkDynamic` object.
#'
#' @param el A timed edgelist with start and end times extracted from a
#'        `networkDynamic` object using the
#'        `as.data.frame.networkDynamic` function.
#'
#' @return A 4 x 2 table containing the number and percent of edges in `el`
#'         that are left-censored, right-censored, both-censored, or uncensored.
#'
#' @export
#' @keywords netUtils
#'
#' @details
#' Given a STERGM simulation over a specified number of time steps, the edges
#' within that simulation may be left-censored (started before the first step),
#' right-censored (continued after the last step), right and left-censored, or
#' uncensored. The amount of censoring will increase when the average edge
#' duration approaches the length of the simulation.
#'
#' @examples
#' \donttest{
#' # Initialize and parameterize network model
#' nw <- network_initialize(n = 100)
#' formation <- ~edges
#' target.stats <- 50
#' coef.diss <- dissolution_coefs(dissolution = ~offset(edges), duration = 20)
#'
#' # Model estimation
#' est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)
#'
#' # Simulate the network and extract a timed edgelist
#' dx <- netdx(est, nsims = 1, nsteps = 100, keep.tedgelist = TRUE,
#'       verbose = FALSE)
#' el <- as.data.frame(dx)
#'
#' # Calculate censoring
#' edgelist_censor(el)
#' }
#'
edgelist_censor <- function(el) {
  # left censored
  leftcens <- el$onset.censored
  leftcens.num <- sum(leftcens)
  leftcens.pct <- leftcens.num / nrow(el)
  # right censored
  rightcens <- el$terminus.censored
  rightcens.num <- sum(rightcens)
  rightcens.pct <- rightcens.num / nrow(el)
  # partnership lasts for entire window (left and right censored)
  lrcens <- el$onset.censored & el$terminus.censored
  lrcens.num <- sum(lrcens)
  lrcens.pct <- lrcens.num / nrow(el)
  # fully observed
  nocens <- el$onset.censored == FALSE & el$terminus.censored == FALSE
  nocens.num <- sum(nocens)
  nocens.pct <- nocens.num / nrow(el)
  ## Table
  nums <- rbind(leftcens.num, rightcens.num, lrcens.num, nocens.num)
  pcts <- rbind(leftcens.pct, rightcens.pct, lrcens.pct, nocens.pct)
  out <- cbind(nums, pcts)
  rownames(out) <- c("Left Cens.", "Right Cens.", "Both Cens.", "No Cens.")
  colnames(out) <- c("num", "pct")
  return(out)
}


#' @title Proportional Table of Vertex Attributes
#'
#' @description Calculates the proportional distribution of each vertex
#'              attribute contained in a network, among the nodes that had not
#'              departed before the current time step.
#'
#' @inheritParams recovery.net
#' @param nwterms Vector of attributes on the network object, usually as
#'        output of [get_formula_term_attr()]. If `NULL`, no table is made.
#' @param attrs Optional character vector of attribute names to restrict the
#'        tables to. If `NULL` (default), every nodal attribute is tabled.
#'
#' @return
#' A list of proportional tables, one for each nodal attribute (or each one
#' named in `attrs`), other than `active`, `entrTime`, `exitTime`, `infTime`,
#' `group`, `status`, `na`, and `vertex.names`. Returns `NULL` if `nwterms` is
#' `NULL`.
#'
#' @seealso [get_formula_term_attr()],
#'          [copy_nwattr_to_datattr()],
#'          [auto_update_attr()].
#' @keywords netUtils internal
#' @export
#'
get_attr_prop <- function(dat, nwterms, attrs = NULL) {

  if (is.null(nwterms)) {
    return(NULL)
  }
  attr_list <- get_attr_list(dat)
  nwVal <- names(attr_list)
  if (!is.null(attrs)) {
    nwVal <- intersect(nwVal, attrs)
  }
  nwVal <- setdiff(nwVal, c("na", "vertex.names", "active", "entrTime",
                            "exitTime", "infTime", "group", "status"))

  # With `tergmLite = FALSE`, departed nodes stay in the attributes for good. Only
  # count those departing now, as with `tergmLite = TRUE`, which removes them later
  # in the time step.
  gone <- which(attr_list$active == 0)
  gone <- gone[!(attr_list$exitTime[gone] %in% get_current_timestep(dat))]

  out <- list()
  if (length(nwVal) > 0) {
    for (i in seq_along(nwVal)) {
      vals <- attr_list[[nwVal[i]]]
      # with nobody left to count, go by the departed nodes
      if (length(gone) > 0 && !all(is.na(vals[-gone]))) {
        vals <- vals[-gone]
      }
      out[[i]] <- prop.table(table(vals, dnn = ""))
    }
    names(out) <- nwVal
  }

  return(out)
}


#' @title Output ERGM Formula Attributes into a Character Vector
#'
#' @description Given a formation formula for a network model, outputs a
#'              character vector of vertex attributes to be used in
#'              [netsim()] simulations.
#'
#' @param form An ERGM model formula.
#' @param nw A network object.
#'
#' @return A character vector of vertex attributes.
#'
#' @export
#'
get_formula_term_attr <- function(form, nw) {

  nw_attr <- list.vertex.attributes(nw)
  nw_attr <- setdiff(nw_attr, c("active", "vertex.names", "na"))

  if (length(nw_attr) == 0) {
    return(NULL)
  }
  matches <- sapply(nw_attr, function(x) grepl(x, form))
  matches <- colSums(matches)

  out <- names(matches)[which(matches == 1)]
  if (length(out) == 0) {
    return(NULL)
  } else {
    return(out)
  }

}

#' @title Output Network Attributes into a Character Vector
#'
#' @description Given a simulated network, outputs a character vector of vertex
#'              attributes to be used in [netsim()] simulations.
#'
#' @param nw A network object.
#'
#' @return A character vector of vertex attributes.
#'
#' @export
#'
get_network_term_attr <- function(nw) {

  nw_attr <- list.vertex.attributes(nw)
  nw_attr <- setdiff(nw_attr, c("active", "vertex.names", "na",
                                "testatus.active", "tergm_pid"))

  if (length(nw_attr) == 0) {
    return(NULL)
  }

  out <- nw_attr
  if (length(out) == 0) {
    return(NULL)
  } else {
    return(out)
  }

}

#' @title Group Numbers for Two-Group Network
#'
#' @description Outputs group numbers given ID numbers for a two-group network.
#'
#' @param nw Object of class `network` or `networkDynamic`.
#' @param ids Vector of ID numbers for which the group number
#'        should be returned. If `NULL` (default), return all IDs.
#'
#' @return A vector containing the group number for each of the specified nodes.
#'
#' @export
#' @keywords netUtils internal
#'
#' @examples
#' nw <- network_initialize(n = 10)
#' nw <- set_vertex_attribute(nw, "group", rep(1:2, each = 5))
#' idgroup(nw)
#' idgroup(nw, ids = c(3, 6))
#'
idgroup <- function(nw, ids = NULL) {
  n <- network.size(nw)
  if (is.null(ids)) {
    ids <- seq_len(n)
  }
  if (any(ids > n)) {
    stop("Specify ids between 1 and ", n)
  }

  flag <- "group" %in% list.vertex.attributes(nw)
  if (!flag) {
    out <- rep(1, n)
  } else {
    groups <- get_vertex_attribute(nw, "group")
    out <- groups[ids]
  }

  return(out)
}

#' @title Update Vertex Attributes for Incoming Vertices
#'
#' @description Updates the vertex attributes on a network for new nodes
#'              incoming into that network, based on a set of rules for each
#'              attribute that the user specifies in [control.net()].
#'
#' @inheritParams recovery.net
#' @param newNodes Vector of nodal IDs for incoming nodes at the current time
#'        step.
#' @param curr.tab Current proportional distribution of the vertex attributes,
#'        as output of [get_attr_prop()]. Only the attributes in `curr.tab`
#'        are filled in for the incoming nodes.
#'
#' @inherit recovery.net return
#'
#' @seealso [copy_nwattr_to_datattr()], [get_attr_prop()],
#'          [auto_update_attr()].
#' @keywords netUtils internal
#' @export
#'
auto_update_attr <- function(dat, newNodes, curr.tab) {

  rules <- get_control(dat, "attr.rules")
  active <- get_attr(dat, "active")
  t1.tab <- dat$run$t1.tab

  for (i in seq_along(curr.tab)) {
    vname <- names(curr.tab)[i]
    needs.updating <- ifelse(length(get_attr(dat, vname)) < length(active),
                             TRUE, FALSE)
    if (length(vname) > 0 && needs.updating == TRUE) {
      rule <- rules[[vname]]

      if (is.null(rule)) {
        rule <- "current"
      }
      # identical() rather than ==, so that a fixed value of NA is a valid rule
      if (identical(rule, "current") || identical(rule, "t1")) {
        tab <- if (rule == "current") curr.tab[[vname]] else t1.tab[[vname]]
        vals <- names(tab)
        vclass <- class(get_attr(dat, vname))
        if (vclass != "character") {
          # go by the names, not vclass: a module may have changed the type of the
          # attribute since the time 1 table was made
          is_lgl <- all(vals %in% c("TRUE", "FALSE"))
          vals <- if (is_lgl) as.logical(vals) else as.numeric(vals)
        }
        # by position, since sample() reads a single number as a range
        nattr <- vals[sample.int(length(vals), size = length(newNodes),
                                 replace = TRUE, prob = tab)]
      } else {
        nattr <- rep(rules[[vname]], length(newNodes))
      }
      dat <- append_attr(dat, vname, nattr, length(nattr))
    }
  }

  return(dat)
}


#' @title Get Individual Degree from Network or Edgelist
#'
#' @description A fast method for querying the current degree of all individuals
#'              within a network.
#'
#' @param x Either an object of class `network` or `edgelist`
#'        generated from a network. If `x` is an edgelist, then it must
#'        contain an attribute for the total network size, `n`.
#'
#' @details
#' Individual-level data on the current degree of nodes within a network is
#' often useful for summary statistics. Given a `network` class object,
#' `net`, one way to look up the current degree is to get a summary of the
#' ERGM term, `sociality`, as in:
#' `summary(net ~ sociality(nodes = NULL))`. But that is computationally
#' inefficient for a number of reasons. This function provides a fast method for
#' generating the vector of degrees using a query of the edgelist. It is even
#' faster if the parameter `x` is already transformed into an edgelist.
#'
#' @return A vector of length equal to the total network size, containing the
#'         current degree of each node in the network.
#'
#' @export
#'
#' @examples
#' \donttest{
#' nw <- network_initialize(n = 500)
#'
#' set.seed(1)
#' fit <- ergm(nw ~ edges, target.stats = 250)
#' sim <- simulate(fit)
#'
#' # Slow ERGM-based method
#' ergm.method <- unname(summary(sim ~ sociality(nodes = NULL)))
#' ergm.method
#'
#' # Fast tabulate method with network object
#' deg.net <- get_degree(sim)
#' deg.net
#'
#' # Even faster if network already transformed into an edgelist
#' el <- as.edgelist(sim)
#' deg.el <- get_degree(el)
#' deg.el
#'
#' identical(as.integer(ergm.method), deg.net, deg.el)
#' }
#'
get_degree <- function(x) {
  if (inherits(x, "network")) {
    x <- as.edgelist(x)
  }
  if (is.null(attr(x, "n"))) {
    stop("x missing an n attribute")
  }
  n <- attr(x, "n")
  out <- tabulate(x, nbins = n)
  return(out)
}

#' @title Truncate Simulation Time Series
#'
#' @description Left-truncates simulation epidemiological summary statistics
#'              and network statistics at a specified time step.
#'
#' @param x Object of class `dcm`, `netsim`, or `icm`.
#' @param at Time step at which to left-truncate the time series.
#' @param reset.time If `TRUE`, the time step sequence in the truncated model
#'        will be reset to start at 1. If `FALSE`, the original time step
#'        values will be preserved. Default is `TRUE`.
#'
#' @details
#' This function would be used when running a follow-up simulation from time
#' steps `b` to `c` after a burn-in period from time `a` to
#' `b`, where the final time window of interest for data analysis is
#' `b` to `c` only.
#'
#' For `icm` and `netsim` objects, `at` is a time step as labeled by
#' [as.data.frame.icm()]. With `reset.time = FALSE`, the time step of the first
#' row kept is stored in `control$epi.start`, from which [as.data.frame.icm()],
#' the `plot` and `summary` methods, and [comp_plot()] label the time steps.
#' Without it, the rows are labeled from 1, as in the output of [icm()] and
#' [netsim()], including restarted simulations.
#'
#' For `netsim` objects, the network statistics, including those of partnership
#' duration and dissolution, are truncated along with the epi trackers, as all
#' of them hold one row per time step. With `reset.time = TRUE`,
#' the times of the attribute history, the raw records, the transmission
#' matrix, and the cumulative edgelist are shifted to the new time steps as
#' well, so that [get_attr_at()], [get_transmat()] and [make_networkDynamic()]
#' read them in the same frame. Their records before `at` are kept, with times
#' of 0 or less, as the state of the nodes and edges at `at` depends on them
#' and the transmissions before `at` remain part of the transmission chains.
#'
#' The saved networks and the `run` sublists, which hold the state needed to
#' restart a simulation, keep their original time steps. Build a restart point
#' with [make_restart_point()] from the object before truncating it.
#'
#' @return The updated object of class `dcm`, `netsim`, or `icm`.
#'
#' @export
#'
#' @examples
#' # DCM examples
#' param <- param.dcm(inf.prob = 0.2, act.rate = 0.25)
#' init <- init.dcm(s.num = 500, i.num = 1)
#' control <- control.dcm(type = "SI", nsteps = 200)
#' mod1 <- dcm(param, init, control)
#' plot(mod1)
#'
#' # Reset time
#' mod2a <- truncate_sim(mod1, at = 150)
#' plot(mod2a)
#' head(as.data.frame(mod2a))
#'
#' # Do not reset time
#' mod2b <- truncate_sim(mod1, at = 150, reset.time = FALSE)
#' plot(mod2b)
#' head(as.data.frame(mod2b))
#'
#' \donttest{
#' # ICM example
#' param <- param.icm(inf.prob = 0.2, act.rate = 0.25)
#' init <- init.icm(s.num = 500, i.num = 1)
#' control <- control.icm(type = "SI", nsteps = 200, nsims = 1)
#' mod1 <- icm(param, init, control)
#'
#' # Reset time
#' mod2a <- truncate_sim(mod1, at = 150)
#' plot(mod2a)
#' head(as.data.frame(mod2a))
#'
#' # Do not reset time
#' mod2b <- truncate_sim(mod1, at = 150, reset.time = FALSE)
#' plot(mod2b)
#' head(as.data.frame(mod2b))
#' }
#'
truncate_sim <- function(x, at, reset.time) {
  UseMethod("truncate_sim")
}

#' @method truncate_sim dcm
#' @rdname truncate_sim
#' @export
truncate_sim.dcm <- function(x, at, reset.time = TRUE) {
  row_start <- which(x$control$timesteps == at)
  if (length(row_start) == 0) {
    stop("Specified value of at is not in the control$timesteps vector")
  }
  rows <- row_start:nrow(x$epi[[1]])
  # epi
  x$epi <- lapply(x$epi, function(r) r[rows, , drop = FALSE])
  # control settings
  if (reset.time) {
    x$control$timesteps <- x$control$timesteps[rows] - (at - 1)
  } else {
    x$control$timesteps <- x$control$timesteps[rows]
  }
  x$control$nsteps <- max(x$control$timesteps)
  return(x)
}

#' @method truncate_sim icm
#' @rdname truncate_sim
#' @export
truncate_sim.icm <- function(x, at, reset.time = TRUE) {
  first <- epi_start(x)
  last <- first + x$control$nsteps - 1
  if (length(at) != 1 || !at %in% first:last) {
    stop("`at` must be a time step between ", first, " and ", last)
  }
  rows <- (at - first + 1):(x$control$nsteps)
  # epi
  x$epi <- lapply(x$epi, function(r) r[rows, , drop = FALSE])
  # control settings
  x$control$nsteps <- length(rows)
  x$control$start <- 1
  x$control$epi.start <- if (reset.time) NULL else at
  return(x)
}

#' @method truncate_sim netsim
#' @rdname truncate_sim
#' @export
truncate_sim.netsim <- function(x, at, reset.time = TRUE) {
  # `at` is a time step label, which starts from `epi_start(x)`
  rows <- (at - epi_start(x) + 1):(x$control$nsteps)
  x <- truncate_sim.icm(x, at = at, reset.time = reset.time)

  # the network statistics, and the duration and dissolution statistics, hold
  # one row per time step, like the epi trackers
  keep_rows <- function(d) {
    if (is.null(d)) return(NULL)
    d <- d[intersect(rows, seq_len(nrow(d))), , drop = FALSE]
    structure(d, ess = ess(d))
  }
  if (!is.null(x$stats$nwstats)) {
    x$stats$nwstats <- lapply(x$stats$nwstats, function(nwstats) {
      if (is.null(nwstats)) return(NULL)
      lapply(nwstats, keep_rows)
    })
  }
  if (!is.null(x$diss.stats)) {
    x$diss.stats <- lapply(x$diss.stats, function(diss.stats) {
      if (is.null(diss.stats)) return(NULL)
      lapply(diss.stats, function(ds) {
        # a layer without an edges-only dissolution model has none
        if (is.null(ds)) return(NULL)
        elts <- c("meanage", "meanageimputed", "propdiss")
        ds[elts] <- lapply(ds[elts], keep_rows)
        ds
      })
    })
  }

  if (!reset.time) {
    return(x)
  }

  shift <- at - 1
  for (elt in c("attr.history", "raw.records")) {
    if (!is.null(x[[elt]])) {
      x[[elt]] <- lapply(x[[elt]], shift_record_times, shift = shift)
    }
  }
  if (!is.null(x$stats$transmat)) {
    # `[] <-` keeps the `transmat` class of the list; a simulation without
    # transmissions holds a `tibble` without columns
    x$stats$transmat[] <- lapply(x$stats$transmat, function(tm) {
      if ("at" %in% names(tm)) {
        tm$at <- tm$at - shift
      }
      tm
    })
  }
  if (!is.null(x$cumulative.edgelist)) {
    x$cumulative.edgelist <- lapply(x$cumulative.edgelist, function(el) {
      if (is.null(el)) return(NULL)
      el$start <- el$start - shift
      el$stop <- el$stop - shift
      el
    })
  }
  return(x)
}

# Shift the times of a queue of records (attribute history or raw records).
# `collections::queue` objects are environments: build a new one rather than
# modify the records of the original object
shift_record_times <- function(records, shift) {
  if (is.null(records)) {
    return(NULL)
  }
  collections::queue(lapply(records$as_list(), function(r) {
    r$time <- r$time - shift
    r
  }))
}

# Time step of the first epi row of an `icm` or `netsim` object. It is 1 unless
# `truncate_sim(reset.time = FALSE)` kept the original time steps. A restarted
# simulation starts at `control$start` but its epi rows start at 1, as they hold
# the steps of the simulation it restarted from.
epi_start <- function(x) {
  if (is.null(x$control$epi.start)) 1L else x$control$epi.start
}

#' @title Function to Reduce the Size of a `netest` Object
#'
#' @description Trims formula environments from the `netest` object.
#'              Optionally converts the `newnetwork` element of the
#'              `netest` object to a `networkLite` class, and removes
#'              the `fit` element (if present) from the `netest`
#'              object.
#'
#' @param object A `netest` class object, or a model-free layer of class
#'        [`netclique`] or [`netcensus`].
#' @param as.networkLite If `TRUE`, converts `object$newnetwork`
#'        to a `networkLite`.
#' @param keep.fit If `FALSE`, removes the `object$fit` (if present)
#'        on the `netest` object.
#' @param keep Character vector of object names to keep in formula environments.
#'        By default, all objects are removed.
#'
#' @details
#' With larger, more complex network structures with epidemic models, it is
#' generally useful to reduce the memory footprint of the fitted TERGM model
#' object (estimated with [netest()]). This utility function removes
#' all but the bare essentials needed for simulating a network model with
#' [netsim()].
#'
#' The function always trims the environments of `object$constraints` and
#' `object$coef.diss$dissolution`.
#'
#' When both `edapprox = TRUE` and `nested.edapprox = TRUE` in the
#' `netest` call, also trims the environments of `object$formula`
#' and `object$formation`.
#'
#' When both `edapprox = TRUE` and `nested.edapprox = FALSE` in the
#' `netest` call, also trims the environments of `object$formula`,
#' `environment(object$formation)$formation`, and
#' `environment(object$formation)$dissolution`.
#'
#' When `edapprox = FALSE` in the `netest` call, also trims the
#' environments of `object$formation`,
#' `environment(object$formula)$formation` and
#' `environment(object$formula)$dissolution`.
#'
#' By default all objects are removed from these trimmed environments. Specific
#' objects may be retained by passing their names as the `keep` argument.
#' For the output of `trim_netest` to be usable in [netsim()]
#' simulation, any objects referenced in the formulas should be included in the
#' `keep` argument.
#'
#' If `as.networkLite = TRUE`, converts `object$newnetwork` to a
#' `networkLite` object. If `keep.fit = FALSE`, removes `fit` (if
#' present) from `object`.
#'
#' A model-free layer has no fit and no formulas, and its `summary` describes
#' the layer rather than a fit, so only its network is converted. A
#' [netclique()] layer is built as a `networkLite` already. A dynamic
#' [netcensus()] layer is returned unchanged, since `netsim` reads its edge
#' spells from the `networkDynamic` object.
#'
#' @return
#' A `netest` object with formula environments trimmed, optionally with the
#' `newnetwork` element converted to a `networkLite` and the
#' `fit` element removed; or the model-free layer, with its network
#' converted to a `networkLite`.
#'
#' @export
#'
#' @examples
#' \donttest{
#' nw <- network_initialize(n = 100)
#' formation <- ~edges + concurrent
#' target.stats <- c(50, 25)
#' coef.diss <- dissolution_coefs(dissolution = ~offset(edges), duration = 10)
#' est <- netest(nw, formation, target.stats, coef.diss,
#'               set.control.ergm = control.ergm(MCMC.burnin = 1e5,
#'                                               MCMC.interval = 1000))
#' print(object.size(est), units = "KB")
#'
#' est.small <- trim_netest(est)
#' print(object.size(est.small), units = "KB")
#' }
#'
trim_netest <- function(object, as.networkLite = TRUE, keep.fit = FALSE,
                        keep = character(0)) {
  if (is_model_free_layer(object)) {
    if (as.networkLite == TRUE && !isTRUE(object$dynamic) &&
          !inherits(object$newnetwork, "networkLite")) {
      object$newnetwork <- as.networkLite(object$newnetwork)
    }
    return(object)
  }

  if (object$edapprox == TRUE) {
    object$formula <- trim_env(object$formula, keep = keep)
    if (object$nested.edapprox == TRUE) {
      object$formation <- trim_env(object$formation, keep = keep)
    } else {
      # trim environments for formation and dissolution inside formation, in
      # a copy of its environment so the object passed in is left unchanged
      object$formation <- copy_formula_env(object$formation)
      environment(object$formation)$formation <-
        trim_env(environment(object$formation)$formation, keep = keep)
      environment(object$formation)$dissolution <-
        trim_env(environment(object$formation)$dissolution, keep = keep)
    }
  } else {
    object$formation <- trim_env(object$formation, keep = keep)
    # trim environments for formation and dissolution inside formula, in a
    # copy of its environment so the object passed in is left unchanged
    object$formula <- copy_formula_env(object$formula)
    environment(object$formula)$formation <-
      trim_env(environment(object$formula)$formation, keep = keep)
    environment(object$formula)$dissolution <-
      trim_env(environment(object$formula)$dissolution, keep = keep)
  }

  object$coef.diss$dissolution <- trim_env(object$coef.diss$dissolution, keep = keep)
  object$constraints <- trim_env(object$constraints, keep = keep)

  if (keep.fit == FALSE) {
    object$fit <- NULL
    object$summary <- NULL
  }

  if (as.networkLite == TRUE) {
    object$newnetwork <- as.networkLite(object$newnetwork)
  }

  return(object)
}

# Give a formula a copy of its environment, so that assigning into the
# environment does not change other objects that share it
copy_formula_env <- function(formula) {
  env <- environment(formula)
  environment(formula) <- list2env(as.list(env, all.names = TRUE),
                                   parent = parent.env(env))
  formula
}
