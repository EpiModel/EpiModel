
#' @title Epidemic Parameters for Stochastic Network Models
#'
#' @description Sets the epidemic parameters for stochastic network models
#'              simulated with [netsim()].
#'
#' @param inf.prob Probability of infection per transmissible act between
#'        a susceptible and an infected person. In two-group models, this is the
#'        probability of infection to the group 1 nodes. This may also vary
#'        with the infected partner's duration of infection, given as a
#'        [by_infection_duration()] object (see Parameters by Duration of
#'        Infection below). In multi-layer models, this may be a
#'        [multilayer()] object with one entry (a probability or a
#'        `by_infection_duration` object) per network layer (see Multi-Layer
#'        Parameters below).
#' @param inter.eff Efficacy of an intervention which affects the per-act
#'        probability of infection. Efficacy is defined as 1 - the relative
#'        hazard of infection given exposure to the intervention, compared to no
#'        exposure.
#' @param inter.start Time step at which the intervention starts, between 1 and
#'        the number of time steps specified in the model. This will default to
#'        1 if `inter.eff` is defined but this parameter is not.
#' @param act.rate Average number of transmissible acts *per partnership*
#'        per unit time (see `act.rate` Parameter below). This may also vary
#'        with the infected partner's duration of infection, given as a
#'        [by_infection_duration()] object (see Parameters by Duration of
#'        Infection below), or be a [multilayer()] object with one entry per
#'        network layer (see Multi-Layer Parameters below).
#' @param rec.rate Average rate of recovery with immunity (in `SIR` models)
#'        or re-susceptibility (in `SIS` models). The recovery rate is the
#'        reciprocal of the disease duration. For two-group models, this is the
#'        recovery rate for group 1 persons only. This parameter is only used
#'        for `SIR` and `SIS` models. This may also vary with the duration of
#'        infection, given as a [by_infection_duration()] object (see
#'        Parameters by Duration of Infection below).
#' @param a.rate Arrival or entry rate. For one-group models, the arrival rate
#'        is the rate of new arrivals per person per unit time. For two-group
#'        models, the arrival rate is parameterized as a rate per group 1
#'        person per unit time, with the `a.rate.g2` rate set as described
#'        below.
#' @param ds.rate Departure or exit rate for susceptible persons. For two-group
#'        models, it is the rate for group 1 susceptible persons only.
#' @param di.rate Departure or exit rate for infected persons. For two-group
#'        models, it is the rate for group 1 infected persons only.
#' @param dr.rate Departure or exit rate for recovered persons. For two-group
#'        models, it is the rate for group 1 recovered persons only. This
#'        parameter is only used for `SIR` models.
#' @param inf.prob.g2 Probability of transmission given a transmissible act
#'        between a susceptible group 2 person and an infected group 1 person.
#'        It is the probability of transmission to group 2 members. As for
#'        `inf.prob`, it may be a [by_infection_duration()] or [multilayer()]
#'        object.
#' @param rec.rate.g2 Average rate of recovery with immunity (in `SIR`
#'        models) or re-susceptibility (in `SIS` models) for group 2
#'        persons. This parameter is only used for two-group `SIR` and
#'        `SIS` models. As for `rec.rate`, it may be a
#'        [by_infection_duration()] object.
#' @param a.rate.g2 Arrival or entry rate for group 2. This may either be
#'        specified numerically as the rate of new arrivals per group 2 person
#'        per unit time, or as `NA`, in which case the group 1 rate,
#'        `a.rate`, governs the group 2 rate. The latter is used when, for
#'        example, the first group is conceptualized as female, and the female
#'        population size determines the arrival rate. Such arrivals are evenly
#'        allocated between the two groups.
#' @param ds.rate.g2 Departure or exit rate for group 2 susceptible persons.
#' @param di.rate.g2 Departure or exit rate for group 2 infected persons.
#' @param dr.rate.g2 Departure or exit rate for group 2 recovered persons. This
#'        parameter is only used for `SIR` model types.
#'
#' @param ... Additional arguments passed to model.
#'
#' @details
#' `param.net` sets the epidemic parameters for the stochastic network
#' models simulated with the [netsim()] function. Models
#' may use the base types, for which these parameters are used, or new process
#' modules which may use these parameters (but not necessarily). A detailed
#' description of network model parameterization for base models is found in
#' the [Network Modeling for Epidemics](https://epimodel.github.io/sismid/)
#' tutorials.
#'
#' For base models, the model specification will be chosen as a result of
#' the model parameters entered here and the control settings in
#' [control.net()]. One-group and two-group models are available,
#' where the latter assumes a heterogeneous mixing between two distinct
#' partitions in the population (e.g., men and women). Specifying any two-group
#' parameters (those with a `.g2`) implies the simulation of a two-group
#' model. All the parameters for a desired model type must be specified, even if
#' they are zero.
#'
#' @section The `act.rate` Parameter:
#' A key difference between these network models and DCM/ICM classes is the
#' treatment of transmission events. With DCM and ICM, contacts or partnerships
#' are mathematically instantaneous events: they have no duration in time, and
#' thus no changes may occur within them over time. In contrast, network models
#' allow for partnership durations defined by the dynamic network model,
#' summarized in the model dissolution coefficients calculated in
#' [dissolution_coefs()]. Therefore, the `act.rate` parameter has
#' a different interpretation here, where it is the number of transmissible acts
#' *per partnership* per unit time.
#'
#' @section Parameters by Duration of Infection:
#' The `inf.prob`, `act.rate`, and `rec.rate` arguments (and their `.g2`
#' companions) may vary with the duration of infection, given as
#' [by_infection_duration()] objects, by stage or one value per time step
#' since infection. For example,
#' `inf.prob = by_infection_duration(c(acute = 0.5, chronic = 0.1), durations = c(2, Inf))`
#' gives a 0.5 transmission probability for the first two time steps of the
#' infected partner's infection and 0.1 from the third time step on, until the
#' person recovers, departs, or the simulation ends. This is variation over the course of each infection, not
#' over calendar time; to change a parameter at a given time step of the
#' simulation, use scenarios or parameter updaters (see
#' `vignette("model-parameters", package = "EpiModel")`).
#'
#' With the built-in model types, a plain vector of length greater than one
#' passed to these arguments is an error. Before EpiModel 2.7.0, the built-in
#' modules read such a vector as varying with the duration of infection; wrap
#' it in `by_infection_duration()` for the same model. Custom modules read
#' their parameters as they choose, so plain vectors remain available to
#' them.
#'
#' @section Multi-Layer Parameters:
#' In models with more than one network layer (a list of [netest()] and
#' [netclique()] objects passed to [netsim()]), the `inf.prob`, `inf.prob.g2`,
#' and `act.rate` arguments may be given per layer as [multilayer()] objects
#' with one entry per layer, in the order of the layer list:
#' `inf.prob = multilayer(0.45, 0.10)` sets a per-act transmission probability
#' of 0.45 on the first layer and 0.10 on the second. Each entry may itself be
#' a [by_infection_duration()] object. The built-in infection modules look up
#' the entry for the layer each discordant edge belongs to; a parameter that
#' is not a `multilayer` object applies to every layer. The transmission
#' matrix records the layer of each transmission in its `network` column.
#'
#' @section Using a Parameter data.frame:
#' It is possible to set input parameters using a specifically formatted
#' `data.frame` object. The first 3 columns of this `data.frame` must
#' be:
#'
#'  * `param`: The name of the parameter. If this is a non-scalar
#'    parameter (a vector of length > 1), end the parameter name with the
#'    position on the vector (e.g., `"p_1"`, `"p_2"`, ...).
#'  * `value`: the value for the parameter (or the value of the
#'    parameter in the Nth position if non-scalar).
#'  * `type`: a character string containing either `"numeric"`,
#'    `"logical"`, or `"character"` to define the parameter object
#'    class.
#'
#'
#' In addition to these 3 columns, the `data.frame` can contain any number
#' of other columns, such as `details` or `source` columns to document
#' parameter meta-data. However, these extra columns will not be used by
#' EpiModel.
#'
#' This data.frame is then passed in to `param.net` under a
#' `data.frame.params` argument. Further details and examples are provided in
#' the "Working with Model Parameters in EpiModel" vignette. Note that releases
#' through v2.6.1 documented this argument as `data.frame.parameters`, which
#' was never an accepted name; passing it now produces an error pointing to
#' `data.frame.params`.
#'
#' @section Parameter Uncertainty:
#' To vary parameter values across simulations for uncertainty or sensitivity
#' analysis, draw the values in advance into a `data.frame` with one row per
#' draw, convert it with [create_scenario_list()], and apply each resulting
#' scenario to the base parameters with [use_scenario()]. The "Working with
#' Model Parameters in EpiModel" vignette works through an example. The
#' `random.params` argument that served this purpose through v2.6.2 has been
#' removed; passing it now produces an error.
#'
#' @section Parameters with New Modules:
#' To build original models outside of the base models, new process modules
#' may be constructed to replace the existing modules or to supplement the
#' existing set. These are passed into the control settings in
#' [control.net()]. New modules may use either the existing model
#' parameters named here, an original set of parameters, or a combination of
#' both. The `...` allows the user to pass an arbitrary set of original
#' model parameters into `param.net`. Whereas there are strict checks with
#' default modules for parameter validity, this becomes a user
#' responsibility when using new modules.
#'
#' @return An `EpiModel` object of class `param.net`.
#'
#' @seealso Use [init.net()] to specify the initial conditions and
#'          [control.net()] to specify the control settings. Run the
#'          parameterized model with [netsim()].
#'
#' @keywords parameterization
#'
#' @export
#'
#' @examples
#' \donttest{
#' ## Example SIR model parameterization
#' # Network model estimation
#' nw <- network_initialize(n = 100)
#' formation <- ~edges
#' target.stats <- 50
#' coef.diss <- dissolution_coefs(dissolution = ~offset(edges), duration = 20)
#' est <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)
#'
#' # Parameters, initial conditions, and control settings
#' param <- param.net(inf.prob = 0.3, act.rate = 2, rec.rate = 0.02)
#' param
#'
#' init <- init.net(i.num = 10, r.num = 0)
#' control <- control.net(type = "SIR", nsteps = 10, nsims = 3, verbose = FALSE)
#'
#' # Simulate the model
#' sim <- netsim(est, param, init, control)
#' sim
#' }
#'
param.net <- function(inf.prob, inter.eff, inter.start, act.rate, rec.rate,
                      a.rate, ds.rate, di.rate, dr.rate, inf.prob.g2,
                      rec.rate.g2, a.rate.g2, ds.rate.g2, di.rate.g2,
                      dr.rate.g2, ...) {


  # Get arguments
  dot.args <- list(...)
  names.dot.args <- names(dot.args)

  # "data.frame.parameters" was documented in error through v2.6.1; it was
  # never an accepted argument name, and would otherwise be silently stored
  # as a parameter of that name without unpacking the table
  if ("data.frame.parameters" %in% names.dot.args) {
    stop("The data.frame.parameters argument is not accepted. ",
         "Use data.frame.params instead.")
  }

  # The random parameter interface was removed in v2.7.0. Without this check,
  # `random.params` would also fall through to `...` and be stored as a
  # parameter, so old code would run without the draws and without an error
  if ("random.params" %in% names.dot.args) {
    stop("The random.params argument has been removed. Use scenarios to vary ",
         "parameters across simulations; see the Parameter Uncertainty section ",
         "of vignette(\"model-parameters\", package = \"EpiModel\").")
  }

  # Use "data.frame.params" as default if available
  if ("data.frame.params" %in% names.dot.args) {
    p <- param.net_from_table(dot.args[["data.frame.params"]])
    dot.args[["data.frame.params"]] <- NULL
    names.dot.args <- names(dot.args)
  } else {
    p <- list()
  }

  formal.args <- formals(sys.function())
  formal.args[["..."]] <- NULL
  for (arg in names(formal.args)) {
    if (as.logical(mget(arg) != "")) {
      p[arg] <- list(get(arg))
    }
  }
  if (length(dot.args) > 0) {
    for (i in seq_along(dot.args)) {
      p[[names.dot.args[i]]] <- dot.args[[i]]
    }
  }

  ## Defaults and Checks
  check_m2_suffix(names(p), "param")
  if (missing(act.rate) && is.null(p[["act.rate"]])) {
    p[["act.rate"]] <- 1
  }

  p[["vital"]] <- !missing(a.rate) | !is.null(p[["a.rate"]]) |
    !missing(ds.rate) | !is.null(p[["ds.rate"]]) |
    !missing(di.rate) | !is.null(p[["di.rate"]]) |
    !missing(dr.rate) | !is.null(p[["dr.rate"]])
  if ("act.rate.g2" %in% names.dot.args) {
    warning("act.rate.g2 parameter was entered. ",
            "If using built-in models, only act.rate parameter will apply.")
  }

  if (!is.null(p[["inter.eff"]]) && is.null(p[["inter.start"]])) {
    p[["inter.start"]] <- 1
  }

  ## Output
  class(p) <- c("param.net", "list")
  return(p)
}

#' @title Update Model Parameters for Stochastic Network Models
#'
#' @description Updates epidemic model parameters originally set with
#'              [param.net()] and adds new parameters.
#'
#' @param param Object of class `param.net`, output from function of same
#'              name.
#' @param new.param.list Named list of new parameters to add to original
#'        parameters.
#'
#' @details
#' This function can update any original parameters specified with
#' [param.net()] and add new parameters. This function would be used
#' if the inputs to [param.net()] were a long list of fixed model
#' parameters that needed supplemental replacements or additions for particular
#' model runs (e.g., changing an intervention efficacy parameter but leaving all
#' other parameters fixed).
#'
#' The `new.param.list` object should be a named list object containing
#' named parameters matching those already in `x` (in which case those
#' original parameter values will be replaced) or not matching (in which case
#' new parameters will be added to `param`).
#'
#' `update_params` modifies a `param.net` object **before** it is passed
#' to [netsim()]; it is the recommended helper for tweaking parameters
#' outside of a running simulation. To modify parameters from *inside* a
#' module function during a simulation, use [set_param()] on the live
#' `dat` object instead. There is no analogous `update_controls()` or
#' `update_inits()` helper: for a `control.net` or `init.net` object,
#' edit the list directly (e.g., `ctrl$nsteps <- 1000`) or rebuild it
#' with a fresh call to the constructor. For *scheduled* mid-simulation
#' changes to parameters or control settings, see the
#' `.param.updater.list` argument to [param.net()] and the
#' `.control.updater.list` argument to [control.net()].
#'
#' @return
#' An updated list object of class `param.net`, which can be passed to the
#' EpiModel function [netsim()].
#'
#' @seealso [set_param()] for editing parameters inside a module function
#'   during a simulation; [param.net()] for the parameter constructor;
#'   [netsim()] for running a simulation.
#'
#' @examples
#' x <- param.net(inf.prob = 0.5, act.rate = 2)
#' y <- list(inf.prob = 0.75, dx.rate = 0.2)
#' z <- update_params(x, y)
#' print(z)
#'
#' @export
#'
update_params <- function(param, new.param.list) {

  if (!inherits(param, "param.net")) {
    stop("x should be object of class param.net")
  }
  if (!inherits(new.param.list, "list")) {
    stop("new.param.list should be object of class list")
  }

  for (ii in seq_along(new.param.list)) {
    param[[names(new.param.list)[ii]]] <- new.param.list[[ii]]
  }

  return(param)
}


#' @title Initial Conditions for Stochastic Network Models
#'
#' @description Sets the initial conditions for stochastic network models
#'              simulated with `netsim`.
#'
#' @param i.num Number of initial infected persons. For two-group models, this
#'        is the number of initial group 1 infected persons.
#' @param r.num Number of initial recovered persons. For two-group models, this
#'        is the number of initial group 1 recovered persons. This parameter is
#'        only used for the `SIR` model type.
#' @param i.num.g2 Number of initial infected persons in group 2. This parameter
#'        is only used for two-group models.
#' @param r.num.g2 Number of initial recovered persons in group 2. This
#'        parameter is only used for two-group `SIR` models.
#' @param status.vector A vector of length equal to the size of the input
#'        network, containing the status of each node. Use this or `i.num`, not
#'        both. If the network passed to [netest()] has a `status` attribute
#'        (`"s"`, `"i"`, or `"r"` in built-in models), that is used instead.
#' @param infTime.vector A vector of length equal to the size of the input
#'        network, containing the (historical) time of infection for each of
#'        those nodes with a current status of `"i"`. Can only be used if
#'        `status.vector` is used, and must contain `NA` values for
#'        any nodes whose status is not `"i"`. If the network has a `status`
#'        attribute, these times are used only when `status.vector` has the same
#'        infected nodes.
#' @param ... Additional initial conditions passed to model.
#'
#' @details
#' The initial conditions for a model solved with [netsim()] should be
#' input into the `init.net` function. This function handles initial
#' conditions for both base models and new modules. For an overview of
#' specifying initial conditions across a variety of base network models,
#' consult the [Network Modeling for Epidemics](https://epimodel.github.io/sismid/)
#' tutorials.
#'
#' @return An `EpiModel` object of class `init.net`.
#'
#' @seealso Use [param.net()] to specify model parameters and
#'          [control.net()] to specify the control settings. Run the
#'          parameterized model with [netsim()].
#'
#' @keywords parameterization
#'
#' @export
#'
#' @examples
#' # Example of using status.vector and infTime.vector together
#' n <- 100
#' status <- sample(c("s", "i"), size = n, replace = TRUE, prob = c(0.8, 0.2))
#' infTime <- rep(NA, n)
#' infTime[which(status == "i")] <- -rgeom(sum(status == "i"), prob = 0.01) + 1
#'
#' init.net(status.vector = status, infTime.vector = infTime)
#'
init.net <- function(i.num, r.num, i.num.g2, r.num.g2,
                     status.vector, infTime.vector, ...) {

  # Get arguments
  p <- list()
  formal.args <- formals(sys.function())
  formal.args[["..."]] <- NULL
  for (arg in names(formal.args)) {
    if (as.logical(mget(arg) != "")) {
      p[arg] <- list(get(arg))
    }
  }
  dot.args <- list(...)
  names.dot.args <- names(dot.args)
  if (length(dot.args) > 0) {
    for (i in seq_along(dot.args)) {
      p[[names.dot.args[i]]] <- dot.args[[i]]
    }
  }

  ## Defaults and checks

  check_m2_suffix(names(p), "init")
  if (!is.null(p[["i.num"]]) && !is.null(p[["status.vector"]])) {
    stop("Use i.num OR status.vector to set initial infected")
  }
  if (!is.null(p[["infTime.vector"]]) && is.null(p[["status.vector"]])) {
    stop("infTime.vector may only be used if status.vector is used")
  }
  if (!is.null(p[["infTime.vector"]]) &&
        length(p[["infTime.vector"]]) != length(p[["status.vector"]])) {
    stop("Length of infTime.vector must match length of status.vector")
  }


  ## Output
  class(p) <- c("init.net", "list")
  return(p)
}


#' @title Control Settings for Stochastic Network Models
#'
#' @description Sets the controls for stochastic network models simulated with
#'              [`netsim`].
#'
#' @param type Disease type to be modeled, with the choice of `"SI"` for Susceptible-Infected
#'        diseases, `"SIR"` for Susceptible-Infected-Recovered diseases, and `"SIS"` for
#'        Susceptible-Infected-Susceptible diseases.
#' @param nsteps Number of time steps to simulate the model over. This must be a positive integer
#'        that is equal to the final step of a simulation. If a simulation is restarted with `start`
#'        argument, this number must be at least one greater than that argument's value.
#' @param nsims The total number of disease simulations.
#' @param ncores Number of processor cores to run multiple simulations on, using
#'        the `future` framework with `multisession`. See `future.use.plan` for
#'        other `future` backends. Each worker is a separate R session; see the
#'        Parallel Simulation section of [`netsim`].
#' @param start For models with network resimulation, time point to start up the simulation. For
#'        restarted simulations, this must be one greater than the final time step in the prior
#'        simulation and must be less than the value in `nsteps`. Every simulation restarts from
#'        the first simulation of the prior `netsim` object (see the Restarting and Checkpointing
#'        section of [`netsim`]).
#' @param resimulate.network If `TRUE`, resimulate the network at each time step. This is required
#'        when the epidemic or demographic processes impact the network structure (e.g., vital
#'        dynamics). This parameter controls whether `resim_nets.FUN` performs actual network
#'        resimulation; it does not affect the order in which modules are executed (see
#'        `module.order`). Setting `tergmLite = TRUE` forces `resimulate.network = TRUE` with a
#'        warning.
#' @param tergmLite Logical indicating usage of either `tergm` (`tergmLite = FALSE`), or `tergmLite`
#'        (`tergmLite = TRUE`). Default of `FALSE`. When `TRUE`, `resimulate.network` is
#'        automatically set to `TRUE` (with a warning if the user explicitly set it to `FALSE`).
#' @param edges.correct.attr Name of a binary nodal attribute marking the nodes
#'        eligible to form ties, used by [`edges_correct`] when it rescales the
#'        edges coefficient to preserve mean degree as the population changes.
#'        `NULL` by default, which counts every active node and is correct
#'        whenever every active node can form a tie. Set it when the model
#'        carries a subpopulation that stays active but is structurally
#'        excluded from the network, such as an age band past a sexual-cessation
#'        age whose target statistics are all zero. Without it the correction
#'        counts nodes that can never hold an edge, and the whole of the
#'        adjustment lands on the nodes that can, thinning mean degree among
#'        them by the excluded share. Nodes with a value of `1` are eligible;
#'        `NA` is treated as ineligible.
#' @param cumulative.edgelist If `TRUE`, EpiModel maintains a running record
#'        of every edge across the simulation (the *cumulative edgelist*) by
#'        calling [`update_cumulative_edgelist`] once per network from the
#'        built-in network-resimulation module ([`resim_nets`]) at every
#'        time step. Off by default. Enabling it is the canonical way to
#'        query partnership histories under `tergmLite = TRUE`, where the
#'        full `networkDynamic` history is not retained. Inside a custom
#'        module the live data is read via [`get_cumulative_edgelist`] or
#'        [`get_cumulative_edgelists_df`], and derived helpers
#'        [`get_partners`], [`get_cumulative_degree`], [`get_forward_reachable`],
#'        and [`get_backward_reachable`]. See the
#'        `vignette("network-objects", package = "EpiModel")` for a worked
#'        example.
#' @param truncate.el.cuml Number of time steps of the cumulative edgelist to
#'        retain, passed as the `truncate` argument to each automatic
#'        [`update_cumulative_edgelist`] call. Default is `0`, which keeps
#'        only currently active edges; use `Inf` to retain the full history
#'        (memory permitting) or a positive integer to keep dissolved edges
#'        for that many steps after they ended. Only relevant when
#'        `cumulative.edgelist = TRUE`.
#' @param attr.rules A list containing the  rules for setting the attributes of incoming nodes, with
#'        one list element per attribute to be set (see details below).
#' @param epi.by A character vector of length 1 containing a nodal attribute for which subgroup
#'        stratified prevalence summary statistics are calculated. This nodal attribute must be
#'        contained in the network model formation formula, otherwise it is ignored.
#' @param initialize.FUN Module to initialize the model at time 1, with the default function of
#'        [`initialize.net`].
#' @param departures.FUN Module to simulate departure or exit, with the default function of
#'        [`departures.net`].
#' @param arrivals.FUN Module to simulate arrivals or entries, with the default function of
#'        [`arrivals.net`].
#' @param recovery.FUN Module to simulate disease recovery, with the default function of
#'        [`recovery.net`].
#' @param resim_nets.FUN Module to resimulate the network at each time step, with the default
#'        function of [`resim_nets`].
#' @param summary_nets.FUN Module to extract summary statistics of the network
#'        at each time step, with the default function of [`summary_nets`].
#' @param infection.FUN Module to simulate disease infection, with the default function of
#'        [`infection.net`].
#' @param nwupdate.FUN Module to handle updating of network structure and nodal attributes due to
#'        exogenous epidemic model processes, with the default function of [`nwupdate.net`].
#' @param prevalence.FUN Module to calculate disease prevalence at each time step, with the default
#'        function of [`prevalence.net`].
#' @param verbose.FUN Module to print simulation progress to screen, with the default function of
#'        [`verbose.net`].
#' @param module.order A character vector of module names that lists modules in the order in which
#'        they should be evaluated within each time step. If `NULL`, the modules will be evaluated
#'        as follows: first any new modules supplied through `...` in the order in which they are
#'        listed, then the built-in modules in the order in which they are listed as arguments
#'        above. `initialize.FUN` will always be run first and `verbose.FUN` will always be run last.
#'        Module ordering is independent of `resimulate.network`: the specified order is always
#'        respected regardless of whether network resimulation is enabled. In the default ordering,
#'        `resim_nets.FUN` runs before `infection.FUN`, so the network is resimulated before
#'        transmission is evaluated at each time step.
#'        **Important:** when set, `module.order` replaces the entire dispatch order:
#'        built-in modules not listed will not run. `control.net()` validates the entries
#'        at construction time: each name must correspond to a `.FUN` argument that has
#'        been supplied (either as a formal argument or through `...`), and
#'        `initialize.FUN` / `verbose.FUN` may not appear because they run outside the
#'        per-step module loop. Omitting `resim_nets.FUN`, `summary_nets.FUN`, or
#'        `nwupdate.FUN` produces a warning, since these built-ins are typically required
#'        for correct semantics: `resim_nets.FUN` advances the TERGM each step,
#'        `summary_nets.FUN` records network statistics, and `nwupdate.FUN` applies
#'        vertex (de)activation from `active`/`exitTime`/`entrTime` and copies nodal
#'        attributes to the network.
#' @param save.nwstats If `TRUE`, save network statistics in a data frame. The statistics to be
#'        saved are specified in the `nwstats.formula` argument.
#' @param nwstats.formula A right-hand sided ERGM formula that includes network statistics of
#'        interest, with the default to the formation formula terms. Supports [`multilayer`]
#'        specification.
#' @param save.network If `TRUE`, networkDynamic or networkLite object is saved at simulation end.
#' @param save.transmat If `TRUE`, complete transmission matrix is saved at simulation end.
#' @param save.run If `TRUE`, the `run` sublist of `dat` is saved, allowing a
#'   simulation to restart from this output.
#' @param save.cumulative.edgelist If `TRUE`, the cumulative edgelist is
#'        attached to the returned `netsim` object as
#'        `sim$cumulative.edgelist`, a list with one element per simulation
#'        (the same `data.frame` shape produced by
#'        [`get_cumulative_edgelists_df`]). Requires `cumulative.edgelist =
#'        TRUE`; without it, no history is collected to save. Off by default
#'        to keep output objects small.
#' @param tracked.attributes A character vector of nodal attribute names whose
#'        changes should be automatically recorded at each time step. The
#'        `active` attribute is always tracked when this or
#'        `tracked.attributes.once` is non-empty. At each
#'        step, only the nodes whose values changed (including `NA` transitions),
#'        plus newly arrived and departed nodes, are recorded via
#'        [record_attr_history()]. The resulting history can be retrieved with
#'        [get_attr_history()] and used to reconstruct attribute state at any
#'        time step with [get_attr_at()] or to build a `networkDynamic` object
#'        with [make_networkDynamic()]. A tracked attribute that a module
#'        creates on its first call is recorded for all nodes from that step
#'        on; every tracked attribute must exist by the end of the first time
#'        step.
#' @param tracked.attributes.once A character vector of nodal attribute names
#'        to record only in the initial snapshot and for newly arriving nodes.
#'        Unlike `tracked.attributes`, these are not diff-tracked at every step,
#'        so subsequent changes are **not** captured. Use this for attributes
#'        that are fixed at entry and never change during the simulation (e.g.,
#'        `"race"`, `"birth.year"`).
#' @param save.other A character vector of elements on the `netsim_dat` main data list to save out
#'        after each simulation. One example for base models is the attribute list, `"attr"`, at
#'        the final time step.
#' @param verbose If `TRUE`, print model progress to the console.
#' @param verbose.int Time step interval for printing progress to console, where `0` prints
#'        completion status of entire simulation and positive integer `x` prints progress after
#'        every `x` time steps. The default is to print progress after each time step.
#' @param ergmkit If `TRUE`, use ergmkit for network timesteps. Requires
#'        `tergmLite = TRUE` and the optional `ergmkit` package (version 0.1.0
#'        or later). Only models supported by `ergmkit::ergm_spec()` can use
#'        this engine. Defaults to `FALSE`. When enabled, [netsim()] sets the
#'        extension control `inst.resim` to `"tergm"` so extensions can route
#'        duration-one layers through the selected EpiModel engine.
#' @param ergmkit.control Optional control from `ergmkit::stergm_control()` or
#'        `ergmkit::as_stergm_control()`, used when `ergmkit = TRUE`.
#'        For example, `ergmkit::stergm_control(separable = TRUE)` selects the
#'        separable sampler for a model with dyad-independent persistence.
#'        `NULL` (the default) translates the layer's `set.control.tergm`
#'        settings. Use [multilayer()] to set controls by network.
#' @param skip.check If `TRUE`, skips the default error checking for the structure and consistency
#'        of the parameter values, initial conditions, and control settings before running base
#'        epidemic models. Setting this to `FALSE` is recommended when running models with new
#'        modules specified.
#' @param raw.output If `TRUE`, `netsim` will output a list of raw data (one per simulation) instead
#'        of a cleaned and formatted `netsim` object.
#' @param future.use.plan If `FALSE`, `netsim` uses `multisession` with `workers = ncores` for its
#'        parallelization. If `TRUE`, `netsim` uses the user-defined plan from `globalEnv`. It may also be
#'        given the output of a `future::tweak()` call, which sets up a user-defined temporary plan within
#'        `netsim`; this can be useful for distributed computation (HPC).
#' @param tergmLite.track.duration If `TRUE`, track duration information for models in `tergmLite`
#'        simulations. Supports [`multilayer`] specification.
#' @param set.control.ergm Control arguments passed to `ergm::simulate_formula.network`, built with
#'        [ergm::control.simulate.formula()]. In `netsim`, this is only used when initializing the
#'        network with `edapprox = TRUE`. All other simulations in `netsim` use `tergm`. Supports
#'        [`multilayer`] specification. See [`net-controls`].
#' @param set.control.tergm Control arguments passed to `tergm::simulate_formula.network`, built with
#'        [tergm::control.simulate.formula.tergm()], for each time step of the network simulation. Use
#'        the same settings that brought the [`netdx`] diagnostics on target, and restate the default
#'        `MCMC.maxchanges = .Machine$integer.max` when passing other settings. On a large network,
#'        the default can make too few proposals per node, so that each time step forms too few
#'        partnerships: fix `MCMC.burnin.min` and `MCMC.burnin.max` at the same value, starting from
#'        the number of nodes and checking it with [`netdx`], as described in [`net-controls`].
#'        Supports [`multilayer`] specification.
#' @param save.diss.stats If `TRUE`, `netsim` will compute and save duration and dissolution
#'        statistics for plotting and printing, provided `save.network` is `TRUE`, `tergmLite` is
#'        `FALSE`, and the dissolution model is homogeneous.
#' @param dat.updates Either `NULL`, a single function taking arguments `dat`,
#'        `at`, and `network`, or a list of functions of length one greater
#'        than the number of networks being simulated, with each function in
#'        the list taking arguments `dat` and `at`. Here `dat` is the main
#'        `netsim_dat` class object, `at` is the current timestep, and `network`
#'        is an index indicating the current position within the sequence of
#'        network (re)simulations on each time step. If a single function is
#'        passed, it will be called before the first network is simulated and
#'        after each network is simulated, with `network = 0L` before the first
#'        network is simulated and with `network = i` after the `i`th network
#'        is simulated. If a list of functions is passed, the first function
#'        will be called before the first network is simulated, and the
#'        `i + 1`th function will be called after the `i`th network is
#'        simulated. (Note that `at = 0L` is used for initial cross-sectional
#'        simulations in [`sim_nets_t1`].) The function(s) should return the
#'        `netsim_dat` object with any updates needed to correctly represent the
#'        network states for calls to `simulate` and/or `summary`. This can be
#'        useful if nodal attributes appearing in one network model depend on
#'        nodal degrees in a different network.
#' @param ... Additional control settings passed to model.
#'
#' @details
#' `control.net` sets the required control settings for any network model solved with the [`netsim`]
#' function. Controls are required for both base model types and when passing original process
#' modules. For an overview of control settings for base models, consult the
#' [Network Modeling for Epidemics](https://epimodel.github.io/sismid/) course materials For
#' all base models, the `type` argument is a necessary parameter and it has no default.
#'
#' @section The attr.rules Argument:
#' The `attr.rules` parameter is used to specify the rules for how nodal attribute values for
#' incoming nodes should be set. These rules are only necessary for models in which there are
#' incoming nodes (i.e., arrivals). There are three rules available for each attribute value:
#'  * **`current`**: new nodes will be assigned this attribute in proportion to the distribution of
#'    that attribute among existing nodes at that current time step.
#'  * **`t1`**: new nodes will be assigned this attribute in proportion to the distribution of that
#'    attribute among nodes at time 1 (that is, the proportions set in the original network for
#'    [`netest`]).
#'  * **`Value`**: all new nodes will be assigned this specific value, with no variation.
#' For example, the rules list `attr.rules = list(race = "t1", sex = "current", status = "s")`
#' specifies how the race, sex, and status attributes should be set for incoming nodes. By default,
#' the rule is `"current"` for all attributes except status, in which case it is `"s"` (that is, all
#' incoming nodes are susceptible).
#'
#' @section Checkpointing Simulations:
#' `netsim` has a built-in checkpoint system to prevent losing computation work if the function is
#' interrupted (SIGINT, power loss, time limit exceeded on a computation cluster). When enabled,
#' each simulation will be saved every `.checkpoint.steps` time steps. Then, if a checkpoint enabled
#' simulation is launched again with `netsim`, it will restart at the last checkpoint available in
#' the saved data.
#'
#' To enable the checkpoint capabilities of `netsim`, two control arguments have to be set:
#' `.checkpoint.steps`, which is a positive number of time steps to be run between each file save;
#' and `.checkpoint.dir`, which is the path to a directory to save the checkpointed data. If
#' `.checkpoint.dir` directory does not exist, `netsim` will attempt to create it on the first
#' checkpoint save. With these two controls defined, one can simply re-run `netsim` with the same
#' arguments to restart a set of simulations that were interrupted.
#'
#' Simulations are checkpointed individually: for example, if 3 simulations are run on a single core,
#' the first 2 are finished, then the interruption occurs during the third, `netsim` will only
#' restart the third one from the last checkpoint.
#'
#' A `.checkpoint.compress` argument sets the `compress` argument of `saveRDS` used to save the
#' checkpointed data. It defaults to `TRUE`, which is gzip compression and usually works well on
#' `netsim` objects. Any value accepted by the `compress` argument of `saveRDS` may be used
#' instead, such as `"xz"` or `"bzip2"` for smaller but slower files, or `FALSE` for no compression.
#'
#' By default, if `netsim` reaches the end of all simulations, the checkpoint files it wrote are
#' removed before returning the `netsim` object, and so is the checkpoint directory if nothing else
#' is left in it. Other files in the directory are kept. The `.checkpoint.keep` argument can be
#' set to `TRUE` to prevent this removal to inspect the raw simulation objects.
#'
#' @section Module Timing:
#' Setting `.timing = TRUE` records how long each module takes. At every time step, the wall-clock
#' time of each module, in seconds, is stored as an epidemic output named `timing.` followed by the
#' module's name (`timing.resim_nets.FUN`, `timing.infection.FUN`), and the time of the whole step
#' as `timing.step`. [as.data.frame.netsim()] returns them with the other outputs, so the mean of a
#' column is that module's time per step. `timing.step` also covers what `netsim` does around the
#' modules (the updaters, the attribute and epidemic trackers, `verbose.FUN`), so it is larger than
#' the sum of the module columns. The simulation is unchanged: every other output is identical with
#' timing on or off.
#'
#' The CPU time of each module, user plus system, is stored the same way under `timing.cpu.`
#' (`timing.cpu.resim_nets.FUN`, `timing.cpu.step`). It counts only the time the R process itself
#' was running, so a module whose wall-clock time is well above its CPU time was waiting, usually
#' for a core on a busy machine. CPU time comes from [proc.time()], which rounds to the millisecond,
#' so read it as a mean over many steps.
#'
#' @section New Modules:
#' Base network models use a set of module functions that specify how the individual nodes in the
#' network are subjected to infection, recovery, demographics, and other processes. Core modules are
#' those listed in the `.FUN` arguments. For each module, there is a default function used in
#' the simulation. The default infection module, for example, is contained in the [`infection.net`]
#' function.
#'
#' For original models, one may substitute replacement module functions for any of the default
#' functions. New modules may be added to the workflow at each time step by passing a module function
#' via the `...` argument. Consult the
#' [Extending EpiModel](https://epimodel.github.io/sismid/9_extending/mod9-Intro.html)
#' section of the Network Modeling for Epidemics course materials.
#' One may remove existing modules, such as `arrivals.FUN`, from the workflow by setting
#' the parameter value for that argument to `NULL`.
#'
#' @section End Horizon:
#' `netsim` implements an "End Horizon" mechanism, where a set of modules are
#' removed from the simulation at a specific time step. This is enabled through
#' the `end.horizon` parameter to `control.net`.
#'
#' This parameter must receive a `list` with fields `at`, the time step at which
#' the end horizon occurs, and `modules`, a character vector with the names of
#' the modules to remove. For example, `list(at = 208, modules = c("arrivals.FUN", "infection.FUN"))`.
#'
#' @return
#' An EpiModel object of class `control.net`.
#'
#' @seealso
#' Use [`param.net`] to specify model parameters and [`init.net`] to specify the initial conditions.
#' Run the parameterized model with [`netsim`].
#'
#' @keywords parameterization
#'
#' @export
#'
control.net <- function(type,
                        nsteps,
                        start = 1,
                        nsims = 1,
                        ncores = 1,
                        resimulate.network = FALSE,
                        tergmLite = FALSE,
                        edges.correct.attr = NULL,
                        cumulative.edgelist = FALSE,
                        truncate.el.cuml = 0,
                        tracked.attributes = NULL,
                        tracked.attributes.once = NULL,
                        attr.rules,
                        epi.by,
                        initialize.FUN = initialize.net,
                        resim_nets.FUN = resim_nets,
                        summary_nets.FUN = summary_nets,
                        infection.FUN = NULL,
                        recovery.FUN = NULL,
                        departures.FUN = NULL,
                        arrivals.FUN = NULL,
                        nwupdate.FUN = nwupdate.net,
                        prevalence.FUN = prevalence.net,
                        verbose.FUN = verbose.net,
                        module.order = NULL,
                        save.nwstats = TRUE,
                        nwstats.formula = "formation",
                        save.transmat = TRUE,
                        save.network,
                        save.run = FALSE,
                        save.cumulative.edgelist = FALSE,
                        save.other,
                        verbose = TRUE,
                        verbose.int = 1,
                        skip.check = FALSE,
                        raw.output = FALSE,
                        future.use.plan = FALSE,
                        tergmLite.track.duration = FALSE,
                        set.control.ergm = control.simulate.formula(MCMC.burnin = 2e5),
                        set.control.tergm = control.simulate.formula.tergm(MCMC.maxchanges = .Machine$integer.max),
                        save.diss.stats = TRUE,
                        dat.updates = NULL,
                        ergmkit = FALSE,
                        ergmkit.control = NULL,
                        ...) {

  check_ergmkit_control(ergmkit, tergmLite)

  # Get arguments
  p <- list()
  formal.args <- formals(sys.function())
  formal.args[["..."]] <- NULL
  for (arg in names(formal.args)) {
    if (as.logical(mget(arg) != "")) {
      p[arg] <- list(get(arg))
    }
  }
  dot.args <- list(...)
  names.dot.args <- names(dot.args)
  if (length(dot.args) > 0) {
    for (i in seq_along(dot.args)) {
      p[[names.dot.args[i]]] <- dot.args[[i]]
    }
  }

  if ("births.FUN" %in% names(dot.args)) {
    stop("The births.FUN parameter has been removed. Use arrivals.FUN instead.")
  }
  if ("deaths.FUN" %in% names(dot.args)) {
    stop("The deaths.FUN parameter has been removed. Use departures.FUN instead.")
  }
  if ("depend" %in% names(dot.args)) {
    stop("The depend parameter has been removed. Use resimulate.network instead.")
  }

  ## Module classification
  bi.mods <- grep(".FUN", names(formal.args), value = TRUE)
  p[["bi.mods"]] <- character()
  bi.nms <- bi.mods
  index <- 1
  if (is.null(p[["type"]])) {
    for (i in seq_along(bi.mods)) {
      if (!is.null(p[[bi.mods[i]]])) {
        p[["bi.mods"]][index] <- bi.mods[i]
        index <- index + 1
      }
    }
  } else {
    p[["bi.mods"]] <- bi.mods
  }
  p[["user.mods"]] <- grep(".FUN", names(dot.args), value = TRUE)
  p[["f.names"]] <- c(p[["bi.mods"]], p[["user.mods"]])

  ## `module.order` validation
  if (!is.null(p[["module.order"]])) {

    # `initialize.FUN` and `verbose.FUN` are invoked outside the per-step
    # module loop in `netsim_run_modules()`. Placing them in `module.order`
    # would cause double execution and is almost certainly a mistake.
    bad_special <- intersect(p[["module.order"]],
                             c("initialize.FUN", "verbose.FUN"))
    if (length(bad_special) > 0) {
      stop(
        "`module.order` cannot contain ",
        paste0("`", bad_special, "`", collapse = ", "),
        ". `initialize.FUN` runs once at simulation start and `verbose.FUN` ",
        "runs outside the per-step module loop; including them in ",
        "`module.order` would cause double execution. Remove them from ",
        "`module.order`.",
        call. = FALSE
      )
    }

    # Every other entry must resolve to a `.FUN` argument that was supplied
    # to `control.net()` (either as a formal argument with a non-NULL value
    # or via `...`).
    valid_mods <- setdiff(p[["f.names"]],
                          c("initialize.FUN", "verbose.FUN"))
    unknown <- setdiff(p[["module.order"]], valid_mods)
    if (length(unknown) > 0) {
      stop(
        "`module.order` contains entries with no matching `.FUN` argument: ",
        paste0("`", unknown, "`", collapse = ", "), ". ",
        "Either remove them from `module.order`, fix the typo, or pass the ",
        "corresponding `.FUN` argument to `control.net()`.",
        call. = FALSE
      )
    }

    # Warn (don't error) when a custom order omits built-ins that are
    # available (non-NULL) and almost always required for correct semantics.
    # We check `p[[mod]]` directly rather than `p[["bi.mods"]]` because the
    # latter is unfiltered when `type` is non-NULL, and we want to respect
    # explicit user disables (`nwupdate.FUN = NULL`, etc.) in either mode.
    critical <- c("resim_nets.FUN", "summary_nets.FUN", "nwupdate.FUN")
    critical_available <- critical[
      vapply(critical, function(m) !is.null(p[[m]]), logical(1))
    ]
    missing_critical <- setdiff(critical_available, p[["module.order"]])
    if (length(missing_critical) > 0) {
      warning(
        "`module.order` is set but omits built-in module(s): ",
        paste0("`", missing_critical, "`", collapse = ", "), ".\n",
        "  - `resim_nets.FUN`: advances the TERGM each step\n",
        "  - `summary_nets.FUN`: records network statistics (`nwstats`)\n",
        "  - `nwupdate.FUN`: applies vertex (de)activation from ",
        "`active` / `exitTime` / `entrTime` and copies nodal attributes ",
        "to the network\n",
        "Without these the simulation usually still runs but produces ",
        "silently incorrect results. Add them to `module.order` unless you ",
        "intentionally want to skip them.",
        call. = FALSE
      )
    }
  }

  ## Defaults and checks

  #Check whether any base modules have been redefined by user (note: must come
  # after above)
  bi.nms <- bi.nms[-which(bi.nms %in% c("initialize.FUN", "resim_nets.FUN",
                                        "summary_nets.FUN", "verbose.FUN",
                                        "nwupdate.FUN", "prevalence.FUN"))]
  if (length(bi.nms) > 0) {
    flag1 <- logical()
    for (args in seq_along(bi.nms)) {
      if (!(is.null(p[[bi.nms[args]]]))) {
        temp1 <- get(gsub(".FUN", ".net", bi.nms[args]))
        temp2 <- p[[bi.nms[args]]]
        flag1[args] <- identical(temp1, temp2)
      }
    }

    if (!is.null(p[["type"]]) && sum(flag1, na.rm = TRUE) != length(flag1)) {
      stop("Control parameter 'type' must be null if any user defined base
           modules are present")
    }
  }

  if (!is.null(p[["type"]]) && length(p[["user.mods"]]) > 0) {
    stop("Control parameter 'type' must be null if any user specified modules
         are present")
  }

  if (is.null(p[["nsteps"]])) {
    stop("Specify nsteps")
  }

  if (missing(attr.rules)) {
    p[["attr.rules"]] <- list()
  }

  if (!is.null(p[["epi.by"]])) {
    if (length(p[["epi.by"]]) > 1) {
      stop("Length of epi.by currently limited to 1")
    } else {
      p[["epi.by"]] <- epi.by
    }
  }

  for (arg in c("tracked.attributes", "tracked.attributes.once")) {
    val <- p[[arg]]
    if (is.null(val)) next
    if (!is.character(val) || anyNA(val) || any(val == "")) {
      stop("`", arg, "` must be a character vector of nodal attribute names",
           call. = FALSE)
    }
    if ("unique_id" %in% val) {
      stop("`", arg, "` cannot include \"unique_id\": the attribute ",
           "history records it for every node already", call. = FALSE)
    }
  }

  if (is.null(p[["save.network"]])) {
    p[["save.network"]] <- TRUE
  }

  if (p[["tergmLite"]] == TRUE && p[["resimulate.network"]] == FALSE) {
    warning("Because tergmLite = TRUE, resetting resimulate.network = TRUE",
            call. = FALSE)
    p[["resimulate.network"]] <- TRUE
  }

  ## Output
  p <- set.control.class("control.net", p)
  return(p)
}


#' @title Cross Checking of Inputs for Stochastic Network Models
#'
#' @description This function checks that the estimation object from
#'              [netest()] and the three parameter lists from
#'              [param.net()], [init.net()], and
#'              [control.net()] are consistent.
#'
#' @param x An `EpiModel` object of class [netest()].
#' @param param An `EpiModel` object of class [param.net()].
#' @param init An `EpiModel` object of class [init.net()].
#' @param control An `EpiModel` object of class [control.net()].
#'
#' @return
#' This function returns no objects.
#'
#' @export
#' @keywords internal
#'
crosscheck.net <- function(x, param, init, control) {
  check.control.class("net", "EpiModel crosscheck.net")

  if (!is.null(control[["ergmkit"]])) {
    check_ergmkit_control(control[["ergmkit"]], control[["tergmLite"]])
  }
  if (isTRUE(control[["ergmkit"]]) &&
      (!requireNamespace("ergmkit", quietly = TRUE) || utils::packageVersion("ergmkit") < "0.1.0")) {
    stop("`ergmkit = TRUE` requires the ergmkit package (version 0.1.0 or later).")
  }

  # The random parameter interface was removed in v2.7.0. param.net() refuses
  # the argument, but a param.net object saved under 2.6.x, or one given
  # random.params through update_params(), would otherwise run without the
  # draws and without an error
  if (!is.null(param[["random.params"]]) ||
        !is.null(param[["random.params.values"]])) {
    stop("The random.params parameter has been removed. Use scenarios to ",
         "vary parameters across simulations; see the Parameter Uncertainty ",
         "section of vignette(\"model-parameters\", package = \"EpiModel\").",
         call. = FALSE)
  }

  if (!is.null(control[["type"]]) && length(control[["user.mods"]]) == 0) {

    check_removed_params(param)

    if (control[["start"]] == 1 && control[["skip.check"]] == FALSE) {

      # Main class check ----------------------------------------------------
      if (inherits(x, c("netest", "netclique", "netcensus"))) {
        x <- list(x)
      }
      if (!inherits(x, "list") || length(x) == 0 ||
            !all(vapply(x, inherits, logical(1),
                        c("netest", "netclique", "netcensus")))) {
        stop("x must be either an object of class netest, netclique, or ",
             "netcensus, or a list of such objects, when start == 1")
      }
      if (!inherits(param, "param.net")) {
        stop("param must be an object of class param.net")
      }
      if (!inherits(init, "init.net")) {
        stop("init must be an object of class init.net")
      }
      if (!inherits(control, "control.net")) {
        stop("control must be an object of class control.net")
      }

      # Pull network object from netest object
      nw <- x[[1]]$newnetwork

      # Defaults ------------------------------------------------------------

      # Is status an attribute of the network? If so it is the initial status,
      # and a node with any other value would never be counted or infected
      statOnNw <- "status" %in% list.vertex.attributes(nw)
      if (statOnNw == TRUE) {
        bad_status <- setdiff(get_vertex_attribute(nw, "status"), c("s", "i", "r"))
        if (length(bad_status) > 0) {
          stop("The `status` attribute on the network must be \"s\", \"i\", or ",
               "\"r\" for every node in models with a built-in `type`. It also ",
               "holds: ", paste(utils::head(bad_status, 5), collapse = ", "),
               call. = FALSE)
        }
      }

      nGroups <- length(unique(get_vertex_attribute(nw, "group")))
      nGroups <- ifelse(nGroups == 2, 2, 1)

      if (nGroups == 2 && is.null(control[["pid.prefix"]])) {
        control[["pid.prefix"]] <- c("g1.", "g2.")
      }

      if (statOnNw == TRUE && is.null(control[["attr.rules"]][["status"]])) {
        control[["attr.rules"]][["status"]] <- "s"
      }


      # Checks -------------------------------------------------------------

      # Check that prevalence in NW attr status and initial conditions match
      if (statOnNw == TRUE) {
        # Network status values are the character codes "s", "i", and "r", as
        # required by statOnNw above. Comparing against 1 never matched, so this
        # counted 0 infected nodes regardless of the network and warned on every
        # model that set both a status attribute and i.num, including ones where
        # the two agreed.
        nw_status <- get_vertex_attribute(nw, "status")
        nw_group <- if (nGroups == 2) get_vertex_attribute(nw, "group") else 1
        # is an initial number given that differs from the number on the network?
        differs <- function(num, status, group) {
          nw_num <- sum(nw_status == status & nw_group == group)
          group <= nGroups && !is.null(init[[num]]) &&
            !identical(as.numeric(init[[num]]), as.numeric(nw_num))
        }
        if (differs("i.num", "i", 1) || differs("i.num.g2", "i", 2)) {
          warning("Overriding init infected settings with network status ",
                  "attribute", immediate. = TRUE)
        }
        if (control[["type"]] == "SIR" &&
              (differs("r.num", "r", 1) || differs("r.num.g2", "r", 2))) {
          warning("Overriding init recovered settings with network status ",
                  "attribute", immediate. = TRUE)
        }
      }

      # Check consistency of status vector to network structure
      if (!is.null(init[["status.vector"]])) {
        if (length(init[["status.vector"]]) != network.size(nw)) {
          stop("Length of status.vector is unequal to size of initial network")
        }
        if (anyNA(init[["status.vector"]])) {
          stop("status.vector contains missing values")
        }
        idsInf <- which(init[["status.vector"]] %in% "i")
        if (!is.null(init[["infTime.vector"]]) &&
              anyNA(init[["infTime.vector"]][idsInf])) {
          stop("infTime.vector contains missing values for infected nodes")
        }
        svals <- sort(unique(init[["status.vector"]]))
        if (control[["type"]] == "SIR") {
          if (any(svals %in% c("s", "i", "r") == FALSE)) {
            stop("status.vector contains values other than \"s\", \"i\",
                 and \"r\" ")
          }
        } else {
          if (any(svals %in% c("s", "i") == FALSE)) {
            stop("status.vector contains values other than \"s\" and \"i\" ")
          }
        }
        if (statOnNw == TRUE &&
              !identical(as.character(init[["status.vector"]]),
                         as.character(get_vertex_attribute(nw, "status")))) {
          same_inf <- identical(init[["status.vector"]] %in% "i",
                                get_vertex_attribute(nw, "status") %in% "i")
          warning("Overriding init status.vector with network status attribute",
                  if (!is.null(init[["infTime.vector"]]) && !same_inf) {
                    ", and ignoring infTime.vector"
                  },
                  immediate. = TRUE)
        }
      }

      # Two-group model checks for inital conditions
      if (nGroups == 2 && is.null(init[["i.num.g2"]]) &&
            is.null(init[["status.vector"]]) && statOnNw == FALSE) {
        stop("Specify i.num.g2 for two-group model simulations")
      }

      # Recovery rate and initial recovered checks
      if (control[["type"]] %in% c("SIR", "SIS")) {
        if (is.null(param[["rec.rate"]])) {
          stop("Specify rec.rate in param.net")
        }
        if (nGroups == 2 && is.null(param[["rec.rate.g2"]])) {
          stop("Specify rec.rate.g2 in param.net")
        }
      }
      if (control[["type"]] == "SIR") {
        if (is.null(init[["r.num"]]) && is.null(init[["status.vector"]]) && statOnNw == FALSE) {
          stop("Specify r.num in init.net")
        }
        if (nGroups == 2 && is.null(init[["r.num.g2"]]) &&
              is.null(init[["status.vector"]]) && statOnNw == FALSE) {
          stop("Specify r.num.g2 in init.net")
        }
      }

      # Check demographic parameters for two-group models
      if (nGroups == 2 && param[["vital"]] == TRUE) {
        if (is.null(param[["a.rate.g2"]])) {
          stop("Specify a.rate.g2 in param.net")
        }
        if (is.null(param[["ds.rate.g2"]])) {
          stop("Specify ds.rate.g2 in param.net")
        }
        if (is.null(param[["di.rate.g2"]])) {
          stop("Specify di.rate.g2 in param.net")
        }
        if (control[["type"]] == "SIR") {
          if (is.null(param[["dr.rate.g2"]])) {
            stop("Specify dr.rate.g2 in param.net")
          }
        }
      }
    }

    if (control[["start"]] > 1) {

      control[["resimulate.network"]] <- TRUE

      if (control[["skip.check"]] == FALSE) {
        if (!inherits(x, "netsim")) {
          stop("x must be a netsim object if control setting start > 1")
        }
        if (is.null(x[["run"]])) {
          stop("x must contain `run` to restart simulation, see `save.run` ",
               "control setting")
        }
        if (control[["nsteps"]] < control[["start"]]) {
          stop("control setting nsteps must be > control setting start in ",
               "restarted simulations")
        }
        if (control[["start"]] != x[["control"]][["nsteps"]] + 1) {
          stop("control setting start must be 1 greater than the nsteps in ",
               "the prior simulation")
        }
      }
    }


    ## Assign modules based on group parameter
    if (!is.null(control[["type"]])) {
      def <- grep(".FUN", names(control))
      args <- names(control)[def]
      flag <- length(grep(".g2", names(param)))

      if (flag == 0) {
        for (i in seq_along(args)) {
          if (is.null(control[[args[i]]])) {
            temp <- get(gsub(".FUN", ".net", args[i]))
            control[[args[i]]] <- temp
            control[["f.args"]][i] <- gsub(".FUN", ".net", args[i])
          }
        }
      } else {
        for (i in seq_along(args)) {
          if (is.null(control[[args[i]]])) {
            temp <- get(gsub(".FUN", ".2g.net", args[i]))
            control[[args[i]]] <- temp
            control[["f.args"]][i] <- gsub(".FUN", ".2g.net", args[i])
          }
        }
      }
    }
  }

  if (!is.null(control[["type"]]) && length(control[["user.mods"]]) > 0) {
    stop("Control setting 'type' must be NULL if any user-specified modules
         specified.")
  }

  if (inherits(x, c("netest", "netclique", "netcensus"))) {
    nwparam <- list(x)
  } else if (inherits(x, "netsim")) {
    nwparam <- x$nwparam
  } else if (inherits(x, "networkDynamic")) {
    nwparam <- list(x) # relevant to EpiModel gallery example
  } else { # must be list of netest, netclique, and netcensus
    nwparam <- x
  }

  num.nw <- length(nwparam)

  # every layer must be built on the same node set
  if (control[["start"]] == 1 && is.list(nwparam) &&
        all(vapply(nwparam, inherits, logical(1),
                   c("netest", "netclique", "netcensus")))) {
    sizes <- vapply(nwparam, function(y) network.size(y$newnetwork), numeric(1))
    if (length(unique(sizes)) > 1) {
      stop("All network layers must have the same number of nodes; the layer ",
           "sizes are ", paste(sizes, collapse = ", "), ".")
    }
  }

  # an observed census has a fixed node set and carries its own edge spells
  for (network in seq_len(num.nw)) {
    if (!is_census_layer(nwparam[[network]])) {
      next
    }
    if (isTRUE(param[["vital"]])) {
      stop("Network ", network, " is a `netcensus` layer with a fixed node ",
           "set; vital dynamics (a.rate, ds.rate, di.rate, dr.rate) are not ",
           "supported with it.")
    }
    if (isTRUE(nwparam[[network]]$dynamic)) {
      tld <- control[["tergmLite.track.duration"]]
      tld <- if (is(tld, "multilayer")) tld[[network]] else tld
      if (isTRUE(control[["tergmLite"]]) && isTRUE(tld)) {
        stop("`tergmLite.track.duration` is not supported for network ",
             network, ", a dynamic `netcensus` layer; its observed spells ",
             "carry the edge durations.")
      }
      window <- nwparam[[network]]$window
      if (!is.null(window) && control[["nsteps"]] < window[1]) {
        warning("The simulation ends at step ", control[["nsteps"]],
                ", before the observation window [", window[1], ", ",
                window[2], ") of network ", network, ", a dynamic ",
                "`netcensus` layer, begins. A census recorded in other ",
                "units, such as seconds, needs its spell times rescaled to ",
                "time steps.", call. = FALSE)
      }
      if (!is.null(window) && control[["nsteps"]] >= window[2]) {
        warning("`nsteps` (", control[["nsteps"]], ") reaches the end of the ",
                "observation window [", window[1], ", ", window[2], ") of ",
                "network ", network, ", a dynamic `netcensus` layer. Past ",
                "the window, the layer holds only the edges whose spells ",
                "extend beyond it: spells censored at the end (terminus Inf) ",
                "stay active, and spells that end with the observation leave ",
                "the layer empty.", call. = FALSE)
      }
    }
  }

  # clique layers built on the same grouping attribute place arriving nodes
  # one layer at a time, so a "join" draw on each would put a node in
  # different groups on different layers
  clique.layers <- which(vapply(nwparam, is_clique_layer, logical(1)))
  clique.attrs <- vapply(clique.layers, function(k) {
    NVL(nwparam[[k]]$group.attr, NA_character_)
  }, character(1))
  for (a in unique(clique.attrs[duplicated(clique.attrs) & !is.na(clique.attrs)])) {
    shared <- clique.layers[clique.attrs %in% a]
    join <- shared[vapply(shared, function(k) {
      identical(nwparam[[k]]$arrivals, "join")
    }, logical(1))]
    if (length(join) > 0) {
      stop("Clique layers ", paste.and(shared), " share the grouping ",
           "attribute `", a, "`, and layer ", paste.and(join), " uses the ",
           "\"join\" arrival rule. Arrivals are placed on each layer ",
           "separately, so the layers would fall out of step. Use a single ",
           "clique layer, or give each layer its own grouping attribute.",
           call. = FALSE)
    }
  }

  # arriving nodes get NA for the grouping attribute of a clique layer, and
  # the layer's arrival rule then places them. A user rule for the attribute
  # has its value replaced by the arrival rule, unless an arrivals.FUN under
  # "join" reads that value back.
  for (network in seq_len(num.nw)) {
    group.attr <- nwparam[[network]]$group.attr
    if (!is_model_free_layer(nwparam[[network]]) || is.null(group.attr)) {
      next
    }
    rule <- control[["attr.rules"]][[group.attr]]
    if (is.null(rule)) {
      control[["attr.rules"]][[group.attr]] <- NA
    } else if (!(length(rule) == 1 && is.na(rule)) &&
                 is.null(nwparam[[network]]$arrivals.FUN)) {
      warning("`attr.rules` in control.net() sets a rule for `", group.attr,
              "`, the grouping attribute of clique layer ", network, ". The ",
              "value it gives arriving nodes is replaced by the layer's ",
              "arrival rule (\"", nwparam[[network]]$arrivals, "\"). To place ",
              "each arrival in the group that value names, use arrivals = ",
              "\"join\" with an arrivals.FUN that returns get_attr(dat, \"",
              group.attr, "\")[new_ids].", call. = FALSE)
    }
  }

  # parameters given per layer must cover every layer
  for (param_name in c("inf.prob", "act.rate", "inf.prob.g2")) {
    param_value <- param[[param_name]]
    if (is(param_value, "multilayer") && length(param_value) != num.nw) {
      stop("multilayer parameter `", param_name, "` has length ",
           length(param_value), " but should have length ", num.nw, ".")
    }
  }

  # the built-in modules read these parameters by duration of infection, which
  # a vector expresses only through by_infection_duration(); custom modules
  # give plain vectors their own meaning, so they are checked only here
  if (!is.null(control[["type"]])) {
    check_duration_params(param)
  }

  # convert relevant control arguments to multilayer if they are not already, and check length
  for (control_arg_name in c("nwstats.formula", "set.control.ergm",
                              "set.control.tergm", "tergmLite.track.duration",
                              "ergmkit.control")) {
    control_arg_value <- control[[control_arg_name]]
    if (!is(control_arg_value, "multilayer")) {
      control[[control_arg_name]] <- do.call(multilayer, rep(list(control_arg_value), length.out = num.nw))
    } else if (length(control_arg_value) != num.nw) {
      stop("multilayer control argument `", control_arg_name, "` has length ",
           length(control_arg_value), " but should have length ", num.nw, ".")
    }
  }

  # convert nwstats.formula = "formation" to actual formation formula; a
  # model-free layer has no formation model, so its edge count is recorded
  for (network in seq_len(num.nw)) {
    if (!is.null(control[["nwstats.formula"]][[network]]) &&
          control[["nwstats.formula"]][[network]] == "formation") {
      if (is_model_free_layer(nwparam[[network]])) {
        control[["nwstats.formula"]][[network]] <- trim_env(~edges)
      } else {
        control[["nwstats.formula"]][[network]] <- nwparam[[network]]$formation
      }
    }
  }

  # convert dat.updates to a function of dat, at, network if it is not already
  dat.updates <- control[["dat.updates"]]
  if (is.list(dat.updates)) {
    if (length(dat.updates) != num.nw + 1L) {
      stop("control argument `dat.updates` is of length ", length(dat.updates),
           " but should be of length ", num.nw + 1L, ".")
    }
    control[["dat.updates"]] <- trim_env(function(dat, at, network) {
      dat.updates[[network + 1L]](dat = dat, at = at)
    }, keep = c("dat.updates"))
  }

  ## In-place assignment to update param and control
  assign("param", param, pos = parent.frame())
  assign("control", control, pos = parent.frame())
}

#' @title Specify Controls and Parameters by Network
#'
#' @description This utility function allows specification of certain
#'              [netsim()] controls and parameters to vary by network.  The
#'              [netsim()] control arguments currently supporting
#'              `multilayer` specifications are `nwstats.formula`,
#'              `set.control.ergm`, `set.control.tergm`, `ergmkit.control`, and
#'              `tergmLite.track.duration`. The [param.net()] parameters
#'              supporting them are `inf.prob`, `inf.prob.g2`, and
#'              `act.rate`, which the built-in infection modules then apply
#'              per layer.
#'
#' @param ... control arguments or parameter values to apply to each network,
#'        with the index of the network corresponding to the index of the
#'        argument
#'
#' @return an object of class `multilayer` containing the specified
#'         control arguments or parameter values
#'
#' @seealso [netsim()] for passing a list of [netest()] fits and [netclique()]
#'   layers, one per network. The
#'   [Multi-Layer Networks](https://epimodel.github.io/sismid/11_advanced/mod11-Tutorial.html)
#'   chapter of the Network Modeling for Epidemics course materials works
#'   through a two-layer model in full.
#'
#' @export
#'
#' @examples
#' # A household layer that transmits more per contact than the community layer
#' param <- param.net(inf.prob = multilayer(0.45, 0.10), act.rate = 1)
#' param
#'
multilayer <- function(...) {
  out <- list(...)
  class(out) <- c("multilayer", class(out))
  return(out)
}
