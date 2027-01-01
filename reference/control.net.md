# Control Settings for Stochastic Network Models

Sets the controls for stochastic network models simulated with
[`netsim`](https://epimodel.github.io/EpiModel/reference/netsim.md).

## Usage

``` r
control.net(
  type,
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
  set.control.ergm = control.simulate.formula(MCMC.burnin = 2e+05),
  set.control.tergm = control.simulate.formula.tergm(MCMC.maxchanges =
    .Machine$integer.max),
  save.diss.stats = TRUE,
  dat.updates = NULL,
  ...
)
```

## Arguments

- type:

  Disease type to be modeled, with the choice of `"SI"` for
  Susceptible-Infected diseases, `"SIR"` for
  Susceptible-Infected-Recovered diseases, and `"SIS"` for
  Susceptible-Infected-Susceptible diseases.

- nsteps:

  Number of time steps to simulate the model over. This must be a
  positive integer that is equal to the final step of a simulation. If a
  simulation is restarted with `start` argument, this number must be at
  least one greater than that argument's value.

- start:

  For models with network resimulation, time point to start up the
  simulation. For restarted simulations, this must be one greater than
  the final time step in the prior simulation and must be less than the
  value in `nsteps`. Every simulation restarts from the first simulation
  of the prior `netsim` object (see the Restarting and Checkpointing
  section of
  [`netsim`](https://epimodel.github.io/EpiModel/reference/netsim.md)).

- nsims:

  The total number of disease simulations.

- ncores:

  Number of processor cores to run multiple simulations on, using the
  `future` framework with `multisession`. See `future.use.plan` for
  other `future` backends. Each worker is a separate R session; see the
  Parallel Simulation section of
  [`netsim`](https://epimodel.github.io/EpiModel/reference/netsim.md).

- resimulate.network:

  If `TRUE`, resimulate the network at each time step. This is required
  when the epidemic or demographic processes impact the network
  structure (e.g., vital dynamics). This parameter controls whether
  `resim_nets.FUN` performs actual network resimulation; it does not
  affect the order in which modules are executed (see `module.order`).
  Setting `tergmLite = TRUE` forces `resimulate.network = TRUE` with a
  warning.

- tergmLite:

  Logical indicating usage of either `tergm` (`tergmLite = FALSE`), or
  `tergmLite` (`tergmLite = TRUE`). Default of `FALSE`. When `TRUE`,
  `resimulate.network` is automatically set to `TRUE` (with a warning if
  the user explicitly set it to `FALSE`).

- edges.correct.attr:

  Name of a binary nodal attribute marking the nodes eligible to form
  ties, used by
  [`edges_correct`](https://epimodel.github.io/EpiModel/reference/edges_correct.md)
  when it rescales the edges coefficient to preserve mean degree as the
  population changes. `NULL` by default, which counts every active node
  and is correct whenever every active node can form a tie. Set it when
  the model carries a subpopulation that stays active but is
  structurally excluded from the network, such as an age band past a
  sexual-cessation age whose target statistics are all zero. Without it
  the correction counts nodes that can never hold an edge, and the whole
  of the adjustment lands on the nodes that can, thinning mean degree
  among them by the excluded share. Nodes with a value of `1` are
  eligible; `NA` is treated as ineligible.

- cumulative.edgelist:

  If `TRUE`, EpiModel maintains a running record of every edge across
  the simulation (the *cumulative edgelist*) by calling
  [`update_cumulative_edgelist`](https://epimodel.github.io/EpiModel/reference/update_cumulative_edgelist.md)
  once per network from the built-in network-resimulation module
  ([`resim_nets`](https://epimodel.github.io/EpiModel/reference/resim_nets.md))
  at every time step. Off by default. Enabling it is the canonical way
  to query partnership histories under `tergmLite = TRUE`, where the
  full `networkDynamic` history is not retained. Inside a custom module
  the live data is read via
  [`get_cumulative_edgelist`](https://epimodel.github.io/EpiModel/reference/get_cumulative_edgelist.md)
  or
  [`get_cumulative_edgelists_df`](https://epimodel.github.io/EpiModel/reference/get_cumulative_edgelists_df.md),
  and derived helpers
  [`get_partners`](https://epimodel.github.io/EpiModel/reference/get_partners.md),
  [`get_cumulative_degree`](https://epimodel.github.io/EpiModel/reference/get_cumulative_degree.md),
  [`get_forward_reachable`](https://epimodel.github.io/EpiModel/reference/reachable-nodes.md),
  and
  [`get_backward_reachable`](https://epimodel.github.io/EpiModel/reference/reachable-nodes.md).
  See the
  [`vignette("network-objects", package = "EpiModel")`](https://epimodel.github.io/EpiModel/articles/network-objects.md)
  for a worked example.

- truncate.el.cuml:

  Number of time steps of the cumulative edgelist to retain, passed as
  the `truncate` argument to each automatic
  [`update_cumulative_edgelist`](https://epimodel.github.io/EpiModel/reference/update_cumulative_edgelist.md)
  call. Default is `0`, which keeps only currently active edges; use
  `Inf` to retain the full history (memory permitting) or a positive
  integer to keep dissolved edges for that many steps after they ended.
  Only relevant when `cumulative.edgelist = TRUE`.

- tracked.attributes:

  A character vector of nodal attribute names whose changes should be
  automatically recorded at each time step. The `active` attribute is
  always tracked when this or `tracked.attributes.once` is non-empty. At
  each step, only the nodes whose values changed (including `NA`
  transitions), plus newly arrived and departed nodes, are recorded via
  [`record_attr_history()`](https://epimodel.github.io/EpiModel/reference/record_attr_history.md).
  The resulting history can be retrieved with
  [`get_attr_history()`](https://epimodel.github.io/EpiModel/reference/get_attr_history.md)
  and used to reconstruct attribute state at any time step with
  [`get_attr_at()`](https://epimodel.github.io/EpiModel/reference/get_attr_at.md)
  or to build a `networkDynamic` object with
  [`make_networkDynamic()`](https://epimodel.github.io/EpiModel/reference/make_networkDynamic.md).
  A tracked attribute that a module creates on its first call is
  recorded for all nodes from that step on; every tracked attribute must
  exist by the end of the first time step.

- tracked.attributes.once:

  A character vector of nodal attribute names to record only in the
  initial snapshot and for newly arriving nodes. Unlike
  `tracked.attributes`, these are not diff-tracked at every step, so
  subsequent changes are **not** captured. Use this for attributes that
  are fixed at entry and never change during the simulation (e.g.,
  `"race"`, `"birth.year"`).

- attr.rules:

  A list containing the rules for setting the attributes of incoming
  nodes, with one list element per attribute to be set (see details
  below).

- epi.by:

  A character vector of length 1 containing a nodal attribute for which
  subgroup stratified prevalence summary statistics are calculated. This
  is usually a vertex attribute of the network passed to
  [`netest`](https://epimodel.github.io/EpiModel/reference/netest.md);
  it is ignored while no node has a value for it. A value that first
  appears during the simulation, such as with new arrivals, is counted
  from then on, with a count of 0 at the earlier time steps.

- initialize.FUN:

  Module to initialize the model at time 1, with the default function of
  [`initialize.net`](https://epimodel.github.io/EpiModel/reference/initialize.net.md).

- resim_nets.FUN:

  Module to resimulate the network at each time step, with the default
  function of
  [`resim_nets`](https://epimodel.github.io/EpiModel/reference/resim_nets.md).

- summary_nets.FUN:

  Module to extract summary statistics of the network at each time step,
  with the default function of
  [`summary_nets`](https://epimodel.github.io/EpiModel/reference/summary_nets.md).

- infection.FUN:

  Module to simulate disease infection, with the default function of
  [`infection.net`](https://epimodel.github.io/EpiModel/reference/infection.net.md).

- recovery.FUN:

  Module to simulate disease recovery, with the default function of
  [`recovery.net`](https://epimodel.github.io/EpiModel/reference/recovery.net.md).

- departures.FUN:

  Module to simulate departure or exit, with the default function of
  [`departures.net`](https://epimodel.github.io/EpiModel/reference/departures.net.md).

- arrivals.FUN:

  Module to simulate arrivals or entries, with the default function of
  [`arrivals.net`](https://epimodel.github.io/EpiModel/reference/arrivals.net.md).

- nwupdate.FUN:

  Module to handle updating of network structure and nodal attributes
  due to exogenous epidemic model processes, with the default function
  of
  [`nwupdate.net`](https://epimodel.github.io/EpiModel/reference/nwupdate.net.md).

- prevalence.FUN:

  Module to calculate disease prevalence at each time step, with the
  default function of
  [`prevalence.net`](https://epimodel.github.io/EpiModel/reference/prevalence.net.md).

- verbose.FUN:

  Module to print simulation progress to screen, with the default
  function of
  [`verbose.net`](https://epimodel.github.io/EpiModel/reference/verbose.net.md).

- module.order:

  A character vector of module names that lists modules in the order in
  which they should be evaluated within each time step. If `NULL`, the
  modules will be evaluated as follows: first any new modules supplied
  through `...` in the order in which they are listed, then the built-in
  modules in the order in which they are listed as arguments above.
  `initialize.FUN` will always be run first and `verbose.FUN` will
  always be run last. Module ordering is independent of
  `resimulate.network`: the specified order is always respected
  regardless of whether network resimulation is enabled. In the default
  ordering, `resim_nets.FUN` runs before `infection.FUN`, so the network
  is resimulated before transmission is evaluated at each time step.
  **Important:** when set, `module.order` replaces the entire dispatch
  order: built-in modules not listed will not run. `control.net()`
  validates the entries at construction time: each name must correspond
  to a `.FUN` argument that has been supplied (either as a formal
  argument or through `...`), and `initialize.FUN` / `verbose.FUN` may
  not appear because they run outside the per-step module loop. Omitting
  `resim_nets.FUN`, `summary_nets.FUN`, or `nwupdate.FUN` produces a
  warning, since these built-ins are typically required for correct
  semantics: `resim_nets.FUN` advances the TERGM each step,
  `summary_nets.FUN` records network statistics, and `nwupdate.FUN`
  applies vertex (de)activation from `active`/`exitTime`/`entrTime` and
  copies nodal attributes to the network.

- save.nwstats:

  If `TRUE`, save network statistics in a data frame. The statistics to
  be saved are specified in the `nwstats.formula` argument.

- nwstats.formula:

  A right-hand sided ERGM formula that includes network statistics of
  interest, with the default to the formation formula terms. Supports
  [`multilayer`](https://epimodel.github.io/EpiModel/reference/multilayer.md)
  specification.

- save.transmat:

  If `TRUE`, complete transmission matrix is saved at simulation end.

- save.network:

  If `TRUE`, networkDynamic or networkLite object is saved at simulation
  end.

- save.run:

  If `TRUE`, the `run` sublist of `dat` is saved, allowing a simulation
  to restart from this output.

- save.cumulative.edgelist:

  If `TRUE`, the cumulative edgelist is attached to the returned
  `netsim` object as `sim$cumulative.edgelist`, a list with one element
  per simulation (the same `data.frame` shape produced by
  [`get_cumulative_edgelists_df`](https://epimodel.github.io/EpiModel/reference/get_cumulative_edgelists_df.md)).
  Requires `cumulative.edgelist = TRUE`; without it, no history is
  collected to save. Off by default to keep output objects small.

- save.other:

  A character vector of elements on the `netsim_dat` main data list to
  save out after each simulation. One example for base models is the
  attribute list, `"attr"`, at the final time step.

- verbose:

  If `TRUE`, print model progress to the console.

- verbose.int:

  Time step interval for printing progress to console, where `0` prints
  completion status of entire simulation and positive integer `x` prints
  progress after every `x` time steps. The default is to print progress
  after each time step.

- skip.check:

  If `TRUE`, skips the default error checking for the structure and
  consistency of the parameter values, initial conditions, and control
  settings before running base epidemic models. Setting this to `FALSE`
  is recommended when running models with new modules specified.

- raw.output:

  If `TRUE`, `netsim` will output a list of raw data (one per
  simulation) instead of a cleaned and formatted `netsim` object.

- future.use.plan:

  If `FALSE`, `netsim` uses `multisession` with `workers = ncores` for
  its parallelization. If `TRUE`, `netsim` uses the user-defined plan
  from `globalEnv`. It may also be given the output of a
  [`future::tweak()`](https://future.futureverse.org/reference/plan.html)
  call, which sets up a user-defined temporary plan within `netsim`;
  this can be useful for distributed computation (HPC).

- tergmLite.track.duration:

  If `TRUE`, track duration information for models in `tergmLite`
  simulations. Supports
  [`multilayer`](https://epimodel.github.io/EpiModel/reference/multilayer.md)
  specification.

- set.control.ergm:

  Control arguments passed to
  [`ergm::simulate_formula.network`](https://rdrr.io/pkg/ergm/man/simulate.ergm.html),
  built with
  [`ergm::control.simulate.formula()`](https://rdrr.io/pkg/ergm/man/control.simulate.ergm.html).
  In `netsim`, this is only used when initializing the network with
  `edapprox = TRUE`. All other simulations in `netsim` use `tergm`.
  Supports
  [`multilayer`](https://epimodel.github.io/EpiModel/reference/multilayer.md)
  specification. See
  [`net-controls`](https://epimodel.github.io/EpiModel/reference/net-controls.md).

- set.control.tergm:

  Control arguments passed to
  [`tergm::simulate_formula.network`](https://rdrr.io/pkg/tergm/man/simulate.tergm.html),
  built with
  [`tergm::control.simulate.formula.tergm()`](https://rdrr.io/pkg/tergm/man/control.simulate.tergm.html),
  for each time step of the network simulation. Use the same settings
  that brought the
  [`netdx`](https://epimodel.github.io/EpiModel/reference/netdx.md)
  diagnostics on target, and restate the default
  `MCMC.maxchanges = .Machine$integer.max` when passing other settings.
  On a large network, the default can make too few proposals per node,
  so that each time step forms too few partnerships: fix
  `MCMC.burnin.min` and `MCMC.burnin.max` at the same value, starting
  from the number of nodes and checking it with
  [`netdx`](https://epimodel.github.io/EpiModel/reference/netdx.md), as
  described in
  [`net-controls`](https://epimodel.github.io/EpiModel/reference/net-controls.md).
  Supports
  [`multilayer`](https://epimodel.github.io/EpiModel/reference/multilayer.md)
  specification.

- save.diss.stats:

  If `TRUE`, `netsim` will compute and save duration and dissolution
  statistics for plotting and printing, provided `save.network` is
  `TRUE`, `tergmLite` is `FALSE`, and the dissolution model is
  homogeneous.

- dat.updates:

  Either `NULL`, a single function taking arguments `dat`, `at`, and
  `network`, or a list of functions of length one greater than the
  number of networks being simulated, with each function in the list
  taking arguments `dat` and `at`. Here `dat` is the main `netsim_dat`
  class object, `at` is the current timestep, and `network` is an index
  indicating the current position within the sequence of network
  (re)simulations on each time step. If a single function is passed, it
  will be called before the first network is simulated and after each
  network is simulated, with `network = 0L` before the first network is
  simulated and with `network = i` after the `i`th network is simulated.
  If a list of functions is passed, the first function will be called
  before the first network is simulated, and the `i + 1`th function will
  be called after the `i`th network is simulated. (Note that `at = 0L`
  is used for initial cross-sectional simulations in
  [`sim_nets_t1`](https://epimodel.github.io/EpiModel/reference/sim_nets_t1.md).)
  The function(s) should return the `netsim_dat` object with any updates
  needed to correctly represent the network states for calls to
  `simulate` and/or `summary`. This can be useful if nodal attributes
  appearing in one network model depend on nodal degrees in a different
  network.

- ...:

  Additional control settings passed to model.

## Value

An EpiModel object of class `control.net`.

## Details

`control.net` sets the required control settings for any network model
solved with the
[`netsim`](https://epimodel.github.io/EpiModel/reference/netsim.md)
function. Controls are required for both base model types and when
passing original process modules. For an overview of control settings
for base models, consult the [Network Modeling for
Epidemics](https://epimodel.github.io/sismid/) course materials For all
base models, the `type` argument is a necessary parameter and it has no
default.

## The attr.rules Argument

The `attr.rules` parameter is used to specify the rules for how nodal
attribute values for incoming nodes should be set. These rules are only
necessary for models in which there are incoming nodes (i.e., arrivals).
There are three rules available for each attribute value:

- **`current`**: new nodes will be assigned this attribute in proportion
  to the distribution of that attribute among existing nodes at that
  current time step.

- **`t1`**: new nodes will be assigned this attribute in proportion to
  the distribution of that attribute among nodes at time 1 (that is, the
  proportions set in the original network for
  [`netest`](https://epimodel.github.io/EpiModel/reference/netest.md)).

- **`Value`**: all new nodes will be assigned this specific value, with
  no variation. For example, the rules list
  `attr.rules = list(race = "t1", sex = "current", status = "s")`
  specifies how the race, sex, and status attributes should be set for
  incoming nodes. By default, the rule is `"current"` for all attributes
  except status, in which case it is `"s"` (that is, all incoming nodes
  are susceptible).

## Checkpointing Simulations

`netsim` has a built-in checkpoint system to prevent losing computation
work if the function is interrupted (SIGINT, power loss, time limit
exceeded on a computation cluster). When enabled, each simulation will
be saved every `.checkpoint.steps` time steps. Then, if a checkpoint
enabled simulation is launched again with `netsim`, it will restart at
the last checkpoint available in the saved data.

To enable the checkpoint capabilities of `netsim`, two control arguments
have to be set: `.checkpoint.steps`, which is a positive number of time
steps to be run between each file save; and `.checkpoint.dir`, which is
the path to a directory to save the checkpointed data. If
`.checkpoint.dir` directory does not exist, `netsim` will attempt to
create it on the first checkpoint save. With these two controls defined,
one can simply re-run `netsim` with the same arguments to restart a set
of simulations that were interrupted.

Simulations are checkpointed individually: for example, if 3 simulations
are run on a single core, the first 2 are finished, then the
interruption occurs during the third, `netsim` will only restart the
third one from the last checkpoint.

A `.checkpoint.compress` argument sets the `compress` argument of
`saveRDS` used to save the checkpointed data. It defaults to `TRUE`,
which is gzip compression and usually works well on `netsim` objects.
Any value accepted by the `compress` argument of `saveRDS` may be used
instead, such as `"xz"` or `"bzip2"` for smaller but slower files, or
`FALSE` for no compression.

By default, if `netsim` reaches the end of all simulations, the
checkpoint files it wrote are removed before returning the `netsim`
object, and so is the checkpoint directory if nothing else is left in
it. Other files in the directory are kept. The `.checkpoint.keep`
argument can be set to `TRUE` to prevent this removal to inspect the raw
simulation objects.

## Module Timing

Setting `.timing = TRUE` records how long each module takes. At every
time step, the wall-clock time of each module, in seconds, is stored as
an epidemic output named `timing.` followed by the module's name
(`timing.resim_nets.FUN`, `timing.infection.FUN`), and the time of the
whole step as `timing.step`.
[`as.data.frame.netsim()`](https://epimodel.github.io/EpiModel/reference/as.data.frame.icm.md)
returns them with the other outputs, so the mean of a column is that
module's time per step. `timing.step` also covers what `netsim` does
around the modules (the updaters, the attribute and epidemic trackers,
`verbose.FUN`), so it is larger than the sum of the module columns. The
simulation is unchanged: every other output is identical with timing on
or off.

The CPU time of each module, user plus system, is stored the same way
under `timing.cpu.` (`timing.cpu.resim_nets.FUN`, `timing.cpu.step`). It
counts only the time the R process itself was running, so a module whose
wall-clock time is well above its CPU time was waiting, usually for a
core on a busy machine. CPU time comes from
[`proc.time()`](https://rdrr.io/r/base/proc.time.html), which rounds to
the millisecond, so read it as a mean over many steps.

## New Modules

Base network models use a set of module functions that specify how the
individual nodes in the network are subjected to infection, recovery,
demographics, and other processes. Core modules are those listed in the
`.FUN` arguments. For each module, there is a default function used in
the simulation. The default infection module, for example, is contained
in the
[`infection.net`](https://epimodel.github.io/EpiModel/reference/infection.net.md)
function.

For original models, one may substitute replacement module functions for
any of the default functions. New modules may be added to the workflow
at each time step by passing a module function via the `...` argument.
Consult the [Extending
EpiModel](https://epimodel.github.io/sismid/9_extending/mod9-Intro.html)
section of the Network Modeling for Epidemics course materials. One may
remove existing modules, such as `arrivals.FUN`, from the workflow by
setting the parameter value for that argument to `NULL`.

## End Horizon

`netsim` implements an "End Horizon" mechanism, where a set of modules
are removed from the simulation at a specific time step. This is enabled
through the `end.horizon` parameter to `control.net`.

This parameter must receive a `list` with fields `at`, the time step at
which the end horizon occurs, and `modules`, a character vector with the
names of the modules to remove. For example,
`list(at = 208, modules = c("arrivals.FUN", "infection.FUN"))`.

## See also

Use
[`param.net`](https://epimodel.github.io/EpiModel/reference/param.net.md)
to specify model parameters and
[`init.net`](https://epimodel.github.io/EpiModel/reference/init.net.md)
to specify the initial conditions. Run the parameterized model with
[`netsim`](https://epimodel.github.io/EpiModel/reference/netsim.md).
