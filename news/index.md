# Changelog

## EpiModel 2.7.1

### NEW FEATURES

- `control.net(.timing = TRUE)` records the wall-clock time and the CPU
  time of each module at each time step as epidemic outputs named
  `timing.<module>` and `timing.cpu.<module>`, in seconds, with
  `timing.step` and `timing.cpu.step` for the whole step
  (EpiModel/EpiModelHIV-p#428).

- [`netsim_scenarios()`](https://epimodel.github.io/EpiModel/reference/netsim_scenarios.md)
  runs a list of scenarios in batches,
  [`merge_netsim_scenarios()`](https://epimodel.github.io/EpiModel/reference/merge_netsim_scenarios.md)
  and
  [`merge_netsim_scenarios_tibble()`](https://epimodel.github.io/EpiModel/reference/merge_netsim_scenarios_tibble.md)
  merge the batch files,
  [`get_scenarios_batches_infos()`](https://epimodel.github.io/EpiModel/reference/get_scenarios_batches_infos.md)
  and
  [`get_scenarios_tibble_infos()`](https://epimodel.github.io/EpiModel/reference/get_scenarios_tibble_infos.md)
  list them, and
  [`make_restart_pool()`](https://epimodel.github.io/EpiModel/reference/make_restart_pool.md),
  [`validate_restart_pool()`](https://epimodel.github.io/EpiModel/reference/validate_restart_pool.md)
  and
  [`netsim_path_wrapper()`](https://epimodel.github.io/EpiModel/reference/netsim_path_wrapper.md)
  build, check and run from a pool of single simulation restart points.
  These functions come from EpiModelHPC and add no new dependency;
  EpiModelHPC keeps the `slurmworkflow` step templates that run the same
  code on a SLURM cluster.
  [`.scenarios_setup()`](https://epimodel.github.io/EpiModel/reference/dot-scenarios_setup.md),
  [`.run_batch()`](https://epimodel.github.io/EpiModel/reference/dot-run_batch.md)
  and
  [`.batch_plan()`](https://epimodel.github.io/EpiModel/reference/dot-batch_plan.md)
  are exported for those step templates and are not meant to be called
  directly. The new *Running Scenarios in Batches and From Restart
  Pools* vignette describes the workflow. Compared to EpiModelHPC,
  [`netsim_scenarios()`](https://epimodel.github.io/EpiModel/reference/netsim_scenarios.md)
  runs its batches in the current session instead of a `callr`
  subprocess, and no longer has a `libraries` argument: it attached the
  packages in the session running the batches, but not in the
  `multisession` workers running the simulations, so it never worked as
  intended outside of `multicore` plans. Module code written in a script
  must call package functions with `pkg::`. Passing `libraries` gives a
  warning.
  [`netsim_path_wrapper()`](https://epimodel.github.io/EpiModel/reference/netsim_path_wrapper.md)
  now warns, like
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md),
  when user code refers to global objects or attached packages that the
  workers do not have
  ([\#1104](https://github.com/EpiModel/EpiModel/issues/1104)).

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a list of
  models, such as `plot(list(mod1, mod2))`, compares them on one set of
  axes, with one color per model and limits that fit them all; the list
  can hold
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md),
  [`icm()`](https://epimodel.github.io/EpiModel/reference/icm.md), and
  single-run
  [`dcm()`](https://epimodel.github.io/EpiModel/reference/dcm.md)
  models, and data frames of the first two, and several outputs in `y`
  get one panel each
  ([\#1204](https://github.com/EpiModel/EpiModel/issues/1204)).

- The built-in plots have new defaults: colors that readers with color
  blindness can tell apart, a light grid, lighter quantile bands, dashed
  lines for group 2, and a legend placed away from the data.
  `grid = FALSE` removes the grid
  ([\#1204](https://github.com/EpiModel/EpiModel/issues/1204)).

- `qnts` in the plot methods now takes several ranges, such as
  `qnts = c(0.5, 0.95)`, and draws a band for each, and
  [`epi_colors()`](https://epimodel.github.io/EpiModel/reference/epi_colors.md)
  returns the default plot colors for use in added lines and legends
  ([\#1204](https://github.com/EpiModel/EpiModel/issues/1204)).

### BUG FIXES

- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  no longer deletes the whole `.checkpoint.dir` after a successful run,
  only the checkpoint files it wrote and then the directory if it is
  empty ([\#1105](https://github.com/EpiModel/EpiModel/issues/1105)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now stops with an error at the start when a control updater sets a
  module (such as `infection.FUN`) or `module.order`; it previously
  reported the change and ignored it
  ([\#1131](https://github.com/EpiModel/EpiModel/issues/1131)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now skips a parameter or control updater that has no values, which
  could stop the run, and stops with an error when an updater sets a
  value to `NULL`, which was ignored
  ([\#1179](https://github.com/EpiModel/EpiModel/issues/1179)).
- Arrival and departure rates added with
  [`update_params()`](https://epimodel.github.io/EpiModel/reference/update_params.md)
  to parameters that had none are now used; they were previously ignored
  ([\#1202](https://github.com/EpiModel/EpiModel/issues/1202)).
- The output of
  [`param.net_from_table()`](https://epimodel.github.io/EpiModel/reference/param.net_from_table.md)
  now works in
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  as it does through `param.net(data.frame.params = )`: the defaults are
  set, and arrivals and departures follow the rates in the table
  ([\#1211](https://github.com/EpiModel/EpiModel/issues/1211)).
- [`update_params()`](https://epimodel.github.io/EpiModel/reference/update_params.md)
  now sets `inter.start` to 1 when it adds an `inter.eff` and there is
  no `inter.start`;
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  previously stopped
  ([\#1212](https://github.com/EpiModel/EpiModel/issues/1212)).
- Fix
  [`dedup_cumulative_edgelist()`](https://epimodel.github.io/EpiModel/reference/dedup_cumulative_edgelist.md),
  which invented spells across gaps, left overlaps, and closed ongoing
  spells, so
  [`get_forward_reachable()`](https://epimodel.github.io/EpiModel/reference/reachable-nodes.md)
  and
  [`get_backward_reachable()`](https://epimodel.github.io/EpiModel/reference/reachable-nodes.md)
  could report false paths on its output
  ([\#1106](https://github.com/EpiModel/EpiModel/issues/1106)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now stops with an error when a built-in model has `NA` in
  `init.net(status.vector = )`, which could make the numbers susceptible
  and infected `NA` at every step, or in `infTime.vector` for an
  infected node
  ([\#1184](https://github.com/EpiModel/EpiModel/issues/1184)).
- The `"current"` rule of `attr.rules` in
  [`control.net()`](https://epimodel.github.io/EpiModel/reference/control.net.md),
  which is the default, no longer counts nodes that have already
  departed when `tergmLite = FALSE`, so results change for models with
  both arrivals and departures that use it
  ([\#1166](https://github.com/EpiModel/EpiModel/issues/1166)).
- With `tergmLite = FALSE`,
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now resimulates the network with the current nodal attributes, as it
  does with `tergmLite = TRUE`; it previously missed the changes that a
  custom module made to an attribute in the formation model, such as
  `status`, earlier in the same time step, so results change for these
  models ([\#1198](https://github.com/EpiModel/EpiModel/issues/1198)).
- When
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  and [`icm()`](https://epimodel.github.io/EpiModel/reference/icm.md)
  draw the infection times of the people infected at the start from a
  geometric distribution, these times are now one step earlier, with
  step 1 as the latest rather than step 2; this changes `infDur` in the
  transmission matrix, and the results of models that use
  [`by_infection_duration()`](https://epimodel.github.io/EpiModel/reference/by_infection_duration.md)
  ([\#1178](https://github.com/EpiModel/EpiModel/issues/1178)).
- In two-group models,
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now draws the infection times of the people infected at the start from
  the recovery and departure rates of their own group rather than those
  of group 1; when the rates differ, this changes the results for a
  given seed, and the epidemic itself with
  [`by_infection_duration()`](https://epimodel.github.io/EpiModel/reference/by_infection_duration.md)
  ([\#1186](https://github.com/EpiModel/EpiModel/issues/1186)).
- In two-group models with an `a.rate.g2`, arrivals into group 2 no
  longer stop once group 1 is empty
  ([\#1200](https://github.com/EpiModel/EpiModel/issues/1200)).
- [`trim_netest()`](https://epimodel.github.io/EpiModel/reference/trim_netest.md)
  no longer modifies the `netest` object passed to it when the model was
  fit with `nested.edapprox = FALSE` or `edapprox = FALSE`
  ([\#1107](https://github.com/EpiModel/EpiModel/issues/1107)).
- The guards for the argument names removed in 2.6.1 now match only the
  `.m2` suffix, so names such as `area.km2` are accepted, and built-in
  models of every class now reject `b.rate` and `trans.rate` rather than
  storing them silently
  ([\#1108](https://github.com/EpiModel/EpiModel/issues/1108)).
- When a `status` attribute on the network infects other nodes than
  `init.net(status.vector = )`,
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now ignores the `infTime.vector` too, and it warns when `r.num`, or
  the split of `i.num` and `i.num.g2` between groups, differs from the
  network ([\#1185](https://github.com/EpiModel/EpiModel/issues/1185)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now handles nodes that arrive and depart in the same time step, which
  can happen when `module.order` has arrivals before departures; it
  previously stopped with an error or, with `tergmLite = TRUE`, could
  leave the network with the wrong size
  ([\#1201](https://github.com/EpiModel/EpiModel/issues/1201)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  no longer stops when everyone has departed and the formation model or
  `nwstats.formula` uses a nodal attribute; the network statistics are
  then 0 ([\#1213](https://github.com/EpiModel/EpiModel/issues/1213)).
- [`remove_node_attr()`](https://epimodel.github.io/EpiModel/reference/get_attr.md)
  and
  [`delete_attr()`](https://epimodel.github.io/EpiModel/reference/delete_attr.md)
  called with an empty ID vector now leave `dat` unchanged instead of
  dropping every node from every attribute
  ([\#1142](https://github.com/EpiModel/EpiModel/issues/1142)).
- [`get_attr()`](https://epimodel.github.io/EpiModel/reference/get_attr.md),
  [`set_attr()`](https://epimodel.github.io/EpiModel/reference/get_attr.md),
  and
  [`remove_node_attr()`](https://epimodel.github.io/EpiModel/reference/get_attr.md)
  now stop with an error when `posit_ids` holds `NA` or values below 1
  ([\#1143](https://github.com/EpiModel/EpiModel/issues/1143)).
- `get_sims(sims = "mean")` now leaves out the simulations with a
  missing or infinite value at the final step; it previously stopped
  with an unclear error when any value was missing
  ([\#1189](https://github.com/EpiModel/EpiModel/issues/1189)).
- [`icm()`](https://epimodel.github.io/EpiModel/reference/icm.md) and
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now start with the right people infected and recovered when only one
  person is eligible, such as in a group of one; they could previously
  pick someone else
  ([\#1165](https://github.com/EpiModel/EpiModel/issues/1165)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now gives arrivals the right value of a numeric nodal attribute that
  is the same for everyone; it previously stopped with an error or gave
  them a different value
  ([\#1165](https://github.com/EpiModel/EpiModel/issues/1165)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now gives arrivals `TRUE` or `FALSE` for a logical nodal attribute; it
  previously gave them `NA`, which stopped the run when the attribute
  was in the formation model
  ([\#1165](https://github.com/EpiModel/EpiModel/issues/1165)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  no longer stops with an error asking for `i.num.g2` or `r.num` when
  the initial status comes from `init.net(status.vector = )` or from a
  `status` attribute on the network
  ([\#1170](https://github.com/EpiModel/EpiModel/issues/1170)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now stops with an error when the network of a built-in model has a
  `status` attribute with values other than `"s"`, `"i"`, and `"r"`,
  such as 0/1, which previously started the model with nobody infected
  ([\#1176](https://github.com/EpiModel/EpiModel/issues/1176)).
- With `tergmLite = FALSE`, the saved networks of
  [`netclique()`](https://epimodel.github.io/EpiModel/reference/netclique.md)
  layers and static
  [`netcensus()`](https://epimodel.github.io/EpiModel/reference/netcensus.md)
  layers now cover the whole run;
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  previously gave their ties the wrong duration and left out the ties of
  arrivals ([\#1168](https://github.com/EpiModel/EpiModel/issues/1168)).
- [`truncate_sim()`](https://epimodel.github.io/EpiModel/reference/truncate_sim.md)
  for
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  models now also truncates the duration and dissolution statistics, so
  their plots and the printed table no longer use the steps that were
  cut ([\#1205](https://github.com/EpiModel/EpiModel/issues/1205)).
- `apportion_lr(shuffled = TRUE)` now returns the right value when asked
  for a single number; it previously returned a random number up to that
  value ([\#1165](https://github.com/EpiModel/EpiModel/issues/1165)).
- Two-group
  [`icm()`](https://epimodel.github.io/EpiModel/reference/icm.md) models
  no longer stop with an error when an initial number they do not use,
  such as `r.num` in an SI model, is `NULL`
  ([\#1165](https://github.com/EpiModel/EpiModel/issues/1165)).
- [`dcm()`](https://epimodel.github.io/EpiModel/reference/dcm.md) no
  longer stops with an error for a new model with an empty
  [`param.dcm()`](https://epimodel.github.io/EpiModel/reference/param.dcm.md)
  ([\#1165](https://github.com/EpiModel/EpiModel/issues/1165)).
- Two-group ICMs with unequal group sizes now balance acts on the size
  of the group named in `balance`, as documented and as
  [`dcm()`](https://epimodel.github.io/EpiModel/reference/dcm.md) does;
  they previously used the mean of the two group sizes for either
  setting ([\#1152](https://github.com/EpiModel/EpiModel/issues/1152)).
- [`icm()`](https://epimodel.github.io/EpiModel/reference/icm.md) now
  runs with `nsteps = 1`, and with `rec.rate.g2 = 0` in two-group
  models, and
  [`dcm()`](https://epimodel.github.io/EpiModel/reference/dcm.md) with
  `nsteps = 1` stops with a clearer error
  ([\#1187](https://github.com/EpiModel/EpiModel/issues/1187)).
- [`dcm()`](https://epimodel.github.io/EpiModel/reference/dcm.md) with a
  vector in
  [`init.dcm()`](https://epimodel.github.io/EpiModel/reference/init.dcm.md)
  now returns the same results as one run per value; it previously added
  the derivatives to the wrong compartments in most models
  ([\#1160](https://github.com/EpiModel/EpiModel/issues/1160)).
- Built-in
  [`dcm()`](https://epimodel.github.io/EpiModel/reference/dcm.md) models
  no longer give wrong results when the arguments to
  [`init.dcm()`](https://epimodel.github.io/EpiModel/reference/init.dcm.md)
  are out of order, and
  [`init.dcm()`](https://epimodel.github.io/EpiModel/reference/init.dcm.md)
  no longer drops unnamed arguments
  ([\#1162](https://github.com/EpiModel/EpiModel/issues/1162)).
- [`icm()`](https://epimodel.github.io/EpiModel/reference/icm.md) now
  counts initial numbers stored as integers, such as those from
  [`nrow()`](https://rdrr.io/r/base/nrow.html), in the population size
  ([\#1163](https://github.com/EpiModel/EpiModel/issues/1163)).
- [`summary()`](https://rdrr.io/r/base/summary.html) now works for
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  models with `type = NULL`, printing the mean, standard deviation, and
  quantiles of every epidemic output variable at the time step; it
  previously stopped with an error
  ([\#1133](https://github.com/EpiModel/EpiModel/issues/1133)).
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  and [`icm()`](https://epimodel.github.io/EpiModel/reference/icm.md)
  models now draws a variable that was recorded at only one time step as
  a point; it previously stopped with an error or drew nothing
  ([\#1188](https://github.com/EpiModel/EpiModel/issues/1188)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now fills an epidemic output variable with `NA` in the simulations, or
  at the steps after a restart, that do not record it; it previously
  stopped with an error after the last simulation or left the variable
  out of [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  ([\#1177](https://github.com/EpiModel/EpiModel/issues/1177)).
- With `epi.by`,
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now counts people whose value of the attribute first appears after the
  start, such as new arrivals; they were previously left out of the
  counts by value without a warning
  ([\#1199](https://github.com/EpiModel/EpiModel/issues/1199)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  no longer counts departed nodes in the network statistics of a clique
  layer when `tergmLite = FALSE`, which raised statistics such as
  `isolates` and lowered `meandeg`
  ([\#1167](https://github.com/EpiModel/EpiModel/issues/1167)).
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a data
  frame from
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) no
  longer depends on the order of the rows, works with any subset of the
  simulations, and includes group 2 by default
  ([\#1203](https://github.com/EpiModel/EpiModel/issues/1203)).
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  and
  [`netdx()`](https://epimodel.github.io/EpiModel/reference/netdx.md)
  models now draws the requested network statistic when an earlier one
  has no data; it previously drew a different one
  ([\#1203](https://github.com/EpiModel/EpiModel/issues/1203)).
- In network and diagnostic plots, `main` is no longer ignored, nor is
  `sim.col` with one statistic or `ylim` in box plots, whose default
  limits now include the targets
  ([\#1203](https://github.com/EpiModel/EpiModel/issues/1203)).
- A single `col`, `mean.col`, or `qnts.col` now applies to every line in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), which
  previously left some lines out, and `lwd` can differ by compartment
  for [`dcm()`](https://epimodel.github.io/EpiModel/reference/dcm.md)
  models ([\#1203](https://github.com/EpiModel/EpiModel/issues/1203)).
- The default limits of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) no longer cut
  off negative values, and for
  [`dcm()`](https://epimodel.github.io/EpiModel/reference/dcm.md) models
  they now fit outputs below 1, such as rates
  ([\#1203](https://github.com/EpiModel/EpiModel/issues/1203)).
- Smoothed means and quantile bands now stay within the range of the
  data; they could previously show negative counts
  ([\#1203](https://github.com/EpiModel/EpiModel/issues/1203)).
- [`as.phylo.transmat()`](https://epimodel.github.io/EpiModel/reference/as.phylo.transmat.md)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  transmission matrix now stop with a clear error when the matrix
  includes reinfection, which cannot be drawn as a tree
  ([\#1203](https://github.com/EpiModel/EpiModel/issues/1203)).
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for static
  [`netdx()`](https://epimodel.github.io/EpiModel/reference/netdx.md)
  diagnostics now draws only the simulations in `sims`, which it
  previously ignored
  ([\#1204](https://github.com/EpiModel/EpiModel/issues/1204)).
- Epidemic plots with a log axis now have default limits that fit the
  data, and
  [`dcm()`](https://epimodel.github.io/EpiModel/reference/dcm.md) models
  with one time step are drawn as points; both previously gave an empty
  or squeezed plot
  ([\#1204](https://github.com/EpiModel/EpiModel/issues/1204)).
- [`comp_plot()`](https://epimodel.github.io/EpiModel/reference/comp_plot.md)
  keeps the panels set with `par(mfrow = )`, and
  [`geom_bands()`](https://epimodel.github.io/EpiModel/reference/geom_bands.md)
  works when the aesthetics are set in
  [`ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html)
  ([\#1203](https://github.com/EpiModel/EpiModel/issues/1203)).

### OTHER

- Restart points and restart pool elements share a single EpiModel
  version check, whose error message asks to rebuild the restart object
  with the current version.
- `inst/bench/sis-10k.R` is a reference case that prints the
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  time per step of each module, and a new test fails when its step time,
  relative to a CPU reference timed in the same process, exceeds 1.5
  times a stored baseline (EpiModel/EpiModelHIV-p#428).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  and
  [`netdx()`](https://epimodel.github.io/EpiModel/reference/netdx.md)
  with `ncores > 1` now warn when modules or network model formulas
  refer to global objects or functions from attached packages, which
  multisession workers do not have, and
  [`?netsim`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  has a new Parallel Simulation section on making such code
  self-contained
  ([\#1104](https://github.com/EpiModel/EpiModel/issues/1104)).
- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now stops with an error naming the module when a module returns `dat`
  with an R attribute set on it, which is what happens when magrittr is
  attached after EpiModel and masks
  [`set_attr()`](https://epimodel.github.io/EpiModel/reference/get_attr.md)
  ([\#1120](https://github.com/EpiModel/EpiModel/issues/1120)).
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  [`icm()`](https://epimodel.github.io/EpiModel/reference/icm.md) and
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  models is faster with many simulations and time steps, about 15 times
  for 250 simulations of 3,000 steps, and these plots and those of their
  data frames now share one function
  ([\#1204](https://github.com/EpiModel/EpiModel/issues/1204),
  [\#1018](https://github.com/EpiModel/EpiModel/issues/1018)).
- [`get_posit_ids()`](https://epimodel.github.io/EpiModel/reference/unique_id-tools.md)
  and
  [`is_active_unique_ids()`](https://epimodel.github.io/EpiModel/reference/is_active_unique_ids.md)
  are faster at 100,000 nodes, with identical output: a few unique IDs
  are found by binary search
  ([\#1147](https://github.com/EpiModel/EpiModel/issues/1147)).
- [`dissolution_coefs()`](https://epimodel.github.io/EpiModel/reference/dissolution_coefs.md)
  now warns when a duration is at or above 90% of the departure ceiling,
  `1 / (2 * d.rate - d.rate^2)`, naming the duration, and its error at
  the ceiling gives the ceiling and points at the duration before
  `d.rate` ([\#1138](https://github.com/EpiModel/EpiModel/issues/1138)).
- [`?netsim`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  and
  [`?recovery.net`](https://epimodel.github.io/EpiModel/reference/recovery.net.md)
  now explain that infection runs before recovery within a time step, so
  a node can recover in the step it was infected, and show how to
  prevent it with a custom recovery module
  ([\#1132](https://github.com/EpiModel/EpiModel/issues/1132)).
- [`simulate_dat()`](https://epimodel.github.io/EpiModel/reference/simulate_dat.md)
  passes the installed ergm version to the term initializers through
  `term.options`, which otherwise read it from disk every time a term is
  initialized, with identical output
  ([\#1146](https://github.com/EpiModel/EpiModel/issues/1146)).
- `?net-controls` and
  [`?control.net`](https://epimodel.github.io/EpiModel/reference/control.net.md)
  now explain that tergm’s default number of proposals per node falls as
  the network grows, so time steps on large networks can form too few
  partnerships, and how to set the per-step burn-in from the number of
  nodes ([\#1136](https://github.com/EpiModel/EpiModel/issues/1136)).
- EpiModel no longer imports or links to Rcpp. Its one compiled helper,
  [`shiftVec()`](https://epimodel.github.io/EpiModel/reference/shiftVec.md),
  which
  [`delete_vertices()`](https://epimodel.github.io/EpiModel/reference/delete_vertices.md)
  uses to renumber vertex IDs after departures, is now plain C
  registered through R’s native routine interface
  ([\#1140](https://github.com/EpiModel/EpiModel/issues/1140)).
- [`simulate_dat()`](https://epimodel.github.io/EpiModel/reference/simulate_dat.md)
  reads the edgelist of a tergmLite layer from the state the sampler
  returns, instead of having tergm build a network that is converted
  straight back to an edgelist, with identical output
  ([\#1145](https://github.com/EpiModel/EpiModel/issues/1145)).
- Faster bookkeeping on departures and arrivals in tergmLite
  simulations, with identical output:
  [`remove_node_attr()`](https://epimodel.github.io/EpiModel/reference/get_attr.md)
  and
  [`append_attr()`](https://epimodel.github.io/EpiModel/reference/get_attr.md)
  copy plain attribute vectors in C,
  [`delete_vertices()`](https://epimodel.github.io/EpiModel/reference/delete_vertices.md)
  renumbers the edgelist in one pass without sorting, and
  [`update_cumulative_edgelist()`](https://epimodel.github.io/EpiModel/reference/update_cumulative_edgelist.md)
  matches the current edges to the open partnerships on a pair key
  instead of a join
  ([\#1141](https://github.com/EpiModel/EpiModel/issues/1141)).
- [`simulate_dat()`](https://epimodel.github.io/EpiModel/reference/simulate_dat.md)
  calls
  [`ergm::simulate_formula()`](https://rdrr.io/pkg/ergm/man/simulate.ergm.html)
  directly, which skips two copies of the network and its vertex
  attributes per layer per time step that
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) made on the way
  to the same method, with identical output
  ([\#1144](https://github.com/EpiModel/EpiModel/issues/1144)).

## EpiModel 2.7.0

CRAN release: 2026-10-16

### BREAKING CHANGES

- [`set_epi()`](https://epimodel.github.io/EpiModel/reference/get_epi.md),
  [`record_attr_history()`](https://epimodel.github.io/EpiModel/reference/record_attr_history.md)
  and
  [`record_raw_object()`](https://epimodel.github.io/EpiModel/reference/record_raw_object.md)
  now take the time step last, as an optional `at` that defaults to the
  current step. `at`, `posit_ids` and `unique_ids` must be passed by
  name, and
  [`record_attr_history()`](https://epimodel.github.io/EpiModel/reference/record_attr_history.md)
  renames `attribute` to `item` and `values` to `value`. Old positional
  calls stop with an error giving the new signature
  ([\#1006](https://github.com/EpiModel/EpiModel/issues/1006),
  [\#1007](https://github.com/EpiModel/EpiModel/issues/1007)).

  ``` r

  # EpiModel 2.6.x
  dat <- set_epi(dat, "i.num", at, value)
  dat <- record_attr_history(dat, at, "vl", ids, vl)
  dat <- record_raw_object(dat, at, "pop", obj)

  # EpiModel 2.7.0
  dat <- set_epi(dat, "i.num", value)
  dat <- record_attr_history(dat, "vl", vl, posit_ids = ids)
  dat <- record_raw_object(dat, "pop", obj)
  ```

  Code that must run on both versions can pass `at` and `posit_ids` by
  name and the rest by position, as in
  `set_epi(dat, "i.num", value, at = at)`.

- With the built-in model types, `inf.prob`, `inf.prob.g2`, `act.rate`,
  `rec.rate` and `rec.rate.g2` that vary with the duration of infection
  are now given with
  [`by_infection_duration()`](https://epimodel.github.io/EpiModel/reference/by_infection_duration.md),
  and a plain vector of length greater than one is an error. Replace
  `inf.prob = c(0.5, 0.5, 0.1)` with
  `by_infection_duration(c(0.5, 0.5, 0.1))`, or give it by stage with
  `by_infection_duration(c(acute = 0.5, chronic = 0.1), durations = c(2, Inf))`.
  Custom modules are unaffected
  ([\#1093](https://github.com/EpiModel/EpiModel/issues/1093)).

- Removed the random parameter interface: `param.net(random.params = )`,
  `param_random()`, `generate_random_params()` and `get_param_set()`. To
  vary parameters across simulations, draw them into a table and run
  each row as a scenario, as shown in the Parameter Uncertainty section
  of the “Working with Model Parameters in EpiModel” vignette
  ([\#1086](https://github.com/EpiModel/EpiModel/issues/1086)).

- On restart,
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  no longer fills in `param` from the parameters saved in `x`, so
  `param` must hold every parameter of the model. Extension models whose
  initialization module sets a parameter with
  [`set_param()`](https://epimodel.github.io/EpiModel/reference/get_param.md)
  must set it again on restart, as EpiModelHIV’s `reinit_msm()` does for
  `time.unit`.

- On restart,
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now restarts every simulation from the first simulation of `x` (select
  another with
  [`get_sims()`](https://epimodel.github.io/EpiModel/reference/get_sims.md)),
  requires `start` to be one more than the last step of `x`, and refuses
  objects from another major or minor version, so objects saved with
  2.6.x must be regenerated.

- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now stops when the layers of a multi-layer model have different
  numbers of nodes.

### NEW FEATURES

- Add
  [`netclique()`](https://epimodel.github.io/EpiModel/reference/netclique.md),
  a
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  layer in which every pair of nodes sharing a grouping attribute (a
  household, classroom or cabin) is an edge that never forms or
  dissolves. Arriving nodes are left isolated, start a new group, or
  join an existing one. Closes
  [\#1081](https://github.com/EpiModel/EpiModel/issues/1081).

- Add
  [`sample_groups()`](https://epimodel.github.io/EpiModel/reference/sample_groups.md)
  and
  [`assign_groups()`](https://epimodel.github.io/EpiModel/reference/assign_groups.md)
  to build the grouping attribute of a clique layer, and
  [`move_to_group()`](https://epimodel.github.io/EpiModel/reference/move_to_group.md)
  to move nodes between groups during a simulation.

- Add
  [`netcensus()`](https://epimodel.github.io/EpiModel/reference/netcensus.md),
  a
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  layer that reads its edges at each time step from an observed static
  or dynamic network. Closes
  [\#937](https://github.com/EpiModel/EpiModel/issues/937).

- [`param.net()`](https://epimodel.github.io/EpiModel/reference/param.net.md)
  accepts `inf.prob`, `inf.prob.g2` and `act.rate` as
  [`multilayer()`](https://epimodel.github.io/EpiModel/reference/multilayer.md)
  objects with one value per network layer. Parameter tables cannot yet
  represent
  [`multilayer()`](https://epimodel.github.io/EpiModel/reference/multilayer.md)
  or
  [`by_infection_duration()`](https://epimodel.github.io/EpiModel/reference/by_infection_duration.md)
  values ([\#1092](https://github.com/EpiModel/EpiModel/issues/1092)).

- Add attribute history tracking with the `tracked.attributes` and
  `tracked.attributes.once` arguments of
  [`control.net()`](https://epimodel.github.io/EpiModel/reference/control.net.md),
  and
  [`get_attr_at()`](https://epimodel.github.io/EpiModel/reference/get_attr_at.md)
  to reconstruct the attributes of every active node at a past time
  step.

- Add
  [`make_networkDynamic()`](https://epimodel.github.io/EpiModel/reference/make_networkDynamic.md),
  which rebuilds a `networkDynamic` object from a `netsim` simulation,
  including one run with `tergmLite = TRUE`, for use with `ndtv` and
  `tsna`.

- [`merge.netsim()`](https://epimodel.github.io/EpiModel/reference/merge.netsim.md)
  gains `keep.run`, `keep.cumulative.edgelist`, `keep.attr.history` and
  `keep.raw.records`. A merged object that keeps `run` can restart from
  any of its simulations.

- [`control.dcm()`](https://epimodel.github.io/EpiModel/reference/control.dcm.md)
  gains `ode.args`, passed on to
  [`deSolve::ode()`](https://rdrr.io/pkg/deSolve/man/ode.html), and
  `solver`, a function that replaces the call to
  [`ode()`](https://rdrr.io/pkg/deSolve/man/ode.html).

### BUG FIXES

- Fix
  [`merge.netsim()`](https://epimodel.github.io/EpiModel/reference/merge.netsim.md)
  for sequential merges (`Reduce(merge, ...)`) with `keep.*` arguments
  set to `FALSE`, and to bind epi trackers by name, bind `coef.form` per
  simulation, and keep the `transmat` class.

- [`merge.netsim()`](https://epimodel.github.io/EpiModel/reference/merge.netsim.md)
  no longer fails with “x and y have different controls” for batches
  read back from disk or run with different `ncores`, `verbose` or
  checkpoint settings.

- Fix
  [`get_sims()`](https://epimodel.github.io/EpiModel/reference/get_sims.md),
  and so
  [`make_restart_point()`](https://epimodel.github.io/EpiModel/reference/make_restart_point.md),
  to subset `coef.form`, `attr.history`, `raw.records` and
  `cumulative.edgelist`, to return a repeated simulation once, and to
  reject invalid `sims`.

- Fix
  [`make_restart_point()`](https://epimodel.github.io/EpiModel/reference/make_restart_point.md)
  to re-base `infTime` and the unique IDs in the transmission matrix.

- Fix
  [`truncate_sim()`](https://epimodel.github.io/EpiModel/reference/truncate_sim.md)
  for `netsim` objects to truncate the network statistics and, with
  `reset.time = TRUE`, to shift the times of the attribute history, raw
  records, transmission matrix and cumulative edgelist.
  [`make_restart_point()`](https://epimodel.github.io/EpiModel/reference/make_restart_point.md)
  now stops on a truncated object, so make the restart point first.

- Fix the time steps of a restarted simulation in
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`comp_plot()`](https://epimodel.github.io/EpiModel/reference/comp_plot.md),
  which were labeled from `control$start` rather than 1.
  `truncate_sim(reset.time = FALSE)` now stores the first step’s label
  in `control$epi.start`. Closes
  [\#1085](https://github.com/EpiModel/EpiModel/issues/1085).

- Fix
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  restarts with `save.nwstats = TRUE` from an object without network
  statistics, and a tibble row names warning on restart from a
  simulation without transmissions.

- Fix
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  to name `raw.records` by simulation, and
  [`get_attr_history()`](https://epimodel.github.io/EpiModel/reference/get_attr_history.md)
  for a simulation that recorded nothing.

- Fix the layer credited with a transmission in multi-layer models,
  which was always the lowest-indexed layer when a node was infected on
  several layers in one step. Seeded multi-layer runs do not reproduce
  2.6.x.

- Fix
  [`infection.2g.net()`](https://epimodel.github.io/EpiModel/reference/infection.2g.net.md)
  and
  [`recovery.2g.net()`](https://epimodel.github.io/EpiModel/reference/recovery.2g.net.md),
  which misread `inf.prob.g2` and `rec.rate.g2` when they varied with
  the duration of infection.

- Fix the parameter and control updaters for unnamed list values such as
  [`multilayer()`](https://epimodel.github.io/EpiModel/reference/multilayer.md)
  objects, which changed nothing.

- Fix scenario columns with a position suffix (such as
  `prep.start.rate_1`), which replaced the whole vector rather than that
  position.

- Fix
  [`auto_update_attr()`](https://epimodel.github.io/EpiModel/reference/auto_update_attr.md)
  for a fixed `attr.rules` value of `NA`,
  [`overwrite_attrs()`](https://epimodel.github.io/EpiModel/reference/overwrite_attrs.md)
  for every `init_attr` data frame, and
  [`get_transmat()`](https://epimodel.github.io/EpiModel/reference/get_transmat.md)
  for a simulation without transmissions.

- [`print.dcm()`](https://epimodel.github.io/EpiModel/reference/print.dcm.md)
  now prints list parameters and shortens long lists of initial
  conditions and outputs, and
  [`plot.dcm()`](https://epimodel.github.io/EpiModel/reference/plot.dcm.md)
  no longer starts the x-axis at 0 for models solved from a later time.

### OTHER

- EpiModel now imports Rcpp and requires future 1.40.0 and dplyr 1.1.0
  or later. progressr is no longer suggested, and
  [`get_forward_reachable()`](https://epimodel.github.io/EpiModel/reference/reachable-nodes.md)
  and
  [`get_backward_reachable()`](https://epimodel.github.io/EpiModel/reference/reachable-nodes.md)
  no longer report progress.

- Add Multi-Layer Networks, Clique Layers and Observed Network Layers
  sections to the “Working with Network Objects in EpiModel” vignette.

- Module condition messages now read “An error occurred in module
  ‘x.FUN’ at step 10” rather than “A ERROR occured in module …”, so log
  searches for the old text need updating.

- Speed up
  [`nwupdate.net()`](https://epimodel.github.io/EpiModel/reference/nwupdate.net.md)
  in models with arrivals by tabling only the attributes
  [`auto_update_attr()`](https://epimodel.github.io/EpiModel/reference/auto_update_attr.md)
  fills in.
  [`get_attr_prop()`](https://epimodel.github.io/EpiModel/reference/get_attr_prop.md)
  gains an `attrs` argument.

- Add a `?net-controls` help page for the `ergm` and `tergm` control
  settings of
  [`netest()`](https://epimodel.github.io/EpiModel/reference/netest.md),
  [`netdx()`](https://epimodel.github.io/EpiModel/reference/netdx.md)
  and
  [`control.net()`](https://epimodel.github.io/EpiModel/reference/control.net.md).
  Closes [\#743](https://github.com/EpiModel/EpiModel/issues/743).

- Split the `netsim_dat` accessor help into
  [`?get_attr`](https://epimodel.github.io/EpiModel/reference/get_attr.md),
  [`?get_epi`](https://epimodel.github.io/EpiModel/reference/get_epi.md)
  and
  [`?get_param`](https://epimodel.github.io/EpiModel/reference/get_param.md),
  with `?net-accessor` as an overview. Closes
  [\#991](https://github.com/EpiModel/EpiModel/issues/991).

## EpiModel 2.6.2

CRAN release: 2026-09-16

### BREAKING CHANGES

- The `sims` argument of
  [`plot.icm()`](https://epimodel.github.io/EpiModel/reference/plot.icm.md)
  and of `plot.netsim(type = "epi")` now selects the simulations the
  whole plot describes, rather than only the individual lines. Its
  documented meaning is “a vector of simulation numbers to plot”, but it
  was applied only to the simulation-line loop: `draw_means()` and
  `draw_qnts()` took no `sims` argument and always computed over every
  simulation. A four-simulation model with `i.num` of 34, 47, 47, and 51
  at a time step drew a mean line at 44.75 under `sims = 1:2`, where the
  two plotted lines average 40.5. The mean line and the quantile band
  are now calculated over the selected simulations, so they describe the
  same runs as the lines drawn beside them. Plots that pass `sims` will
  change; plots that do not are unaffected. Closes
  [\#1064](https://github.com/EpiModel/EpiModel/issues/1064).

### NEW FEATURES

- Add a cumulative degree distribution plot to
  [`plot.netdx()`](https://epimodel.github.io/EpiModel/reference/plot.netdx.md),
  via `type = "cumldeg"`, along with the
  [`get_degree_dist()`](https://epimodel.github.io/EpiModel/reference/get_degree_dist.md)
  function that calculates it. Both work off the timed edgelist, so they
  require a
  [`netdx()`](https://epimodel.github.io/EpiModel/reference/netdx.md)
  run with `keep.tedgelist = TRUE`. The cumulative distribution counts
  the partners each node accumulates over the simulation, rather than
  the partners held at one moment in time; `momentary = TRUE` overlays
  the momentary distribution over the same window for comparison, and
  `window` restricts both to a period of interest. Two models with the
  same mean degree and mean partnership duration accumulate the same
  number of partners per node even when their momentary degree
  distributions differ, which the
  [`?plot.netdx`](https://epimodel.github.io/EpiModel/reference/plot.netdx.md)
  example shows for models with high and low concurrency. Closes
  [\#1050](https://github.com/EpiModel/EpiModel/issues/1050).

- Add an `edges.correct.attr` control to
  [`control.net()`](https://epimodel.github.io/EpiModel/reference/control.net.md),
  naming a binary nodal attribute that marks the nodes eligible to form
  ties.
  [`edges_correct()`](https://epimodel.github.io/EpiModel/reference/edges_correct.md)
  rescales the edges coefficient to preserve mean degree as the
  population changes, and by default it counts every active node, which
  is correct whenever every active node can form a tie. It is not
  correct when a model carries a subpopulation that stays active but is
  structurally excluded from the network, such as an age band past a
  sexual-cessation age whose target statistics are all zero, so that
  `ergm` pins its terms off and no tie incident to those nodes can form.
  The correction then counts nodes that can never hold an edge, and the
  whole of the adjustment lands on the nodes that can, thinning mean
  degree among them by the excluded share. In an HIV model with
  cessation at 65 and a retired band growing to a fifth of the
  population, mean degree among the sexually active fell 18% over 25
  years and all three bacterial sexually transmitted infections went
  extinct. None of it appears in
  [`netdx()`](https://epimodel.github.io/EpiModel/reference/netdx.md),
  which runs before any node has been excluded. Setting the control
  counts only the eligible nodes and leaves the default behavior
  untouched.

- Add an `ergm.ego.popsize` argument to
  [`netest()`](https://epimodel.github.io/EpiModel/reference/netest.md)
  exposing the `popsize` parameter of
  [`ergm.ego::ergm.ego()`](https://rdrr.io/pkg/ergm.ego/man/ergm.ego.html).
  Defaults to `0` (preserves prior behavior); set to `1` for per-capita
  scaling of the edges coefficient, which lets the fitted model be
  applied to networks of arbitrary size. Closes
  [\#936](https://github.com/EpiModel/EpiModel/issues/936).

### BUG FIXES

- Fix
  [`edges_correct()`](https://epimodel.github.io/EpiModel/reference/edges_correct.md)
  to leave the edges coefficients alone, with a warning naming the time
  step, when the adjustment it computes is not finite. A population
  count reaching zero made the adjustment infinite, and an infinite or
  `NaN` value added to an edges coefficient causes every proposed tie to
  be rejected for the remainder of the run, which presents as a slow
  collapse of the network rather than as an error.

- Fix
  [`set_attr()`](https://epimodel.github.io/EpiModel/reference/get_attr.md)
  and
  [`append_attr()`](https://epimodel.github.io/EpiModel/reference/get_attr.md)
  so that a nodal attribute they create always holds one value per node.
  [`set_attr()`](https://epimodel.github.io/EpiModel/reference/get_attr.md)
  with `posit_ids` on an attribute that did not exist yet wrote into a
  snapshot of the attribute list taken before the attribute was created,
  so the result was as long as the highest selected position (length 2
  for `posit_ids = c(1, 2)`, length 7 for `c(4, 7)`) rather than one
  entry per node.
  [`append_attr()`](https://epimodel.github.io/EpiModel/reference/get_attr.md)
  on an attribute that did not exist yet returned the appended values
  alone, so an arrivals module creating a custom attribute on the first
  step with any arrival left that attribute covering only the new nodes.
  Both now fill the nodes they do not write to with `NA`.
  [`check_attr_lengths()`](https://epimodel.github.io/EpiModel/reference/check_attr_lengths.md)
  is also fixed: it errored on its first line for every input (`$` on an
  atomic vector), and reported attribute positions rather than lengths.
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now calls it at the end of each time step, so an attribute of the
  wrong length is reported when it appears rather than surfacing later
  as a recycling error or as silently wrong output. Closes
  [\#1058](https://github.com/EpiModel/EpiModel/issues/1058).

- Fix the `dcm` methods that broke when
  [`control.dcm()`](https://epimodel.github.io/EpiModel/reference/control.dcm.md)
  was given an explicit vector of times in `nsteps` rather than a scalar
  maximum, a documented input that solved correctly but that every
  downstream method then failed on:
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) errored
  with “‘to’ must be of length 1”,
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) with “invalid
  ‘xlim’ value”, and [`summary()`](https://rdrr.io/r/base/summary.html)
  and
  [`comp_plot()`](https://epimodel.github.io/EpiModel/reference/comp_plot.md)
  with “‘length = 4’ in coercion to ‘logical(1)’”. Each of these treated
  `control$nsteps` as a scalar; they now take their time coordinates
  from `control$timesteps`, which holds the times the model was actually
  solved over. A requested `at` is validated by membership in that
  vector rather than against a range, so a time between two solved times
  is now rejected instead of silently returning an empty summary, and a
  time such as `1.3` under a `dt` of `0.1` is matched despite the
  floating point error of the sequence. Both
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) also reported the
  number of time steps wrongly for these models, the former printing the
  whole time vector and the latter a blank (it read `object$nsteps`,
  which does not exist); they now report the number of times solved,
  adding the range when those times are not `1, 2, ..., n`. Closes
  [\#1062](https://github.com/EpiModel/EpiModel/issues/1062).

- Fix
  [`as.data.frame.dcm()`](https://epimodel.github.io/EpiModel/reference/as.data.frame.dcm.md)
  for an unsorted `run` selection, which errored with “numbers of
  columns of arguments do not match”, and for a repeated one, which
  silently returned a single copy. Runs are now returned once per
  request, in the order requested.

- Fix the `diss_check()` gate in
  [`netest()`](https://epimodel.github.io/EpiModel/reference/netest.md),
  which ran on direct STERGM fits. The call was conditioned on
  `nested.edapprox`, which defaults to `TRUE` and, as documented,
  applies only when `edapprox = TRUE`. The nesting requirement comes
  from the edges dissolution approximation, so a direct STERGM fit
  (`edapprox = FALSE`), which estimates formation and persistence
  jointly and has no such requirement, was rejected before
  [`tergm()`](https://rdrr.io/pkg/tergm/man/tergm.html) was ever called.
  The check is now gated on `edapprox` as well.
  [`?netest`](https://epimodel.github.io/EpiModel/reference/netest.md)
  also notes that `tergm` derives its EGMME starting values from the
  same approximation, so a direct fit whose persistence terms have no
  formation analog needs starting values supplied through
  `set.control.tergm`. Closes
  [\#1060](https://github.com/EpiModel/EpiModel/issues/1060).

- Fix `list_special_params` so `param.net_from_table` correctly fails if
  a reserved parameter name is passed in the parameter table.

- Fix the infected-count comparison in
  [`crosscheck.net()`](https://epimodel.github.io/EpiModel/reference/crosscheck.net.md).
  Built-in network statuses are the character codes `"s"`, `"i"`, and
  `"r"`, but the count used `status == 1`, which never matches a
  character vector. The count was therefore always 0, so the “Overriding
  init infected settings with network status attribute” warning fired on
  every model that supplied both a `status` vertex attribute and
  `i.num`, including models where the two agreed. The comparison now
  uses `status == "i"`, and the warning fires only on a genuine
  mismatch.

- Fix the flat parameter name pattern so vector positions containing a
  zero are accepted. The suffix was matched with `(_[1-9]+)?`, which
  rejected `x_10`, `x_20`, and `x_100` while accepting `x_11` and
  `x_99`, so
  [`param.net_to_table()`](https://epimodel.github.io/EpiModel/reference/param.net_to_table.md)
  and
  [`param.net_from_table()`](https://epimodel.github.io/EpiModel/reference/param.net_from_table.md)
  failed on any parameter vector longer than nine elements. Positions of
  `0` or with a leading zero (`x_0`, `x_01`) remain malformed. This also
  affects
  [`create_scenario_list()`](https://epimodel.github.io/EpiModel/reference/create_scenario_list.md)
  and `param.random.set`, which share the same name check.

- Fix the reserved parameter name guard so it also rejects reserved
  names carrying a vector position suffix. A table containing
  `random.params_1` and `random.params_2` passed the check, and the
  parameter list was then rebuilt with a forbidden `random.params`
  element holding numeric values instead of generator functions. The
  guard now compares against the name with its suffix removed, and
  reports the offending entries as the user wrote them.

- Fix the `cumulative.edgelist` recording of the head and tail of nodes.
  Previously it was inverted. This had no effect on undirected networks
  but would on directed ones

- Fix `param.net` so that values supplied via `data.frame.params`
  (notably `act.rate`, and the vital-dynamics parameters `a.rate` /
  `ds.rate` / `di.rate` / `dr.rate`) are no longer overwritten by the
  constructor’s defaults. Also corrected the
  [`?param.net`](https://epimodel.github.io/EpiModel/reference/param.net.md)
  help, which through v2.6.1 documented the parameter table argument as
  `data.frame.parameters`. That name was never accepted by the
  constructor: a table passed under it fell through to `...` and was
  silently stored as a parameter of that name, leaving the table
  unpacked. It now produces an error pointing to `data.frame.params`.
  Closes [\#1029](https://github.com/EpiModel/EpiModel/issues/1029) and
  [\#1031](https://github.com/EpiModel/EpiModel/issues/1031).

- Fix `create_scenario_list` and `generate_random_params` so they no
  longer fail when their input `data.frame` (a `scenarios.df`, or a
  `param.random.set`) contains a single parameter column. Closes
  [\#1045](https://github.com/EpiModel/EpiModel/issues/1045).

- Fix the y-axis labels on
  [`plot.netdx()`](https://epimodel.github.io/EpiModel/reference/plot.netdx.md).
  The `duration` and `dissolution` plots now default to “Mean Age of
  Active Ties” and “Proportion of Ties Dissolved” rather than the
  statistic name. `xlab` and `ylab` are also now honored for
  `method = "b"`, where they were previously dropped, in both
  [`plot.netdx()`](https://epimodel.github.io/EpiModel/reference/plot.netdx.md)
  and `plot.netsim(type = "formation")`. Boxplot axes take their own
  defaults, since their x axis is categorical (one box per statistic)
  rather than time. Closes
  [\#1051](https://github.com/EpiModel/EpiModel/issues/1051).

### OTHER

- [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  now validates that each per-step module returns the `netsim_dat`
  object. When a custom module forgets `return(dat)` (or otherwise
  returns the wrong type), the simulation now stops with a clear error
  naming the offending module and pointing at the likely cause, instead
  of failing on the next module with the cryptic
  `argument "dat" is missing`. Closes
  [\#987](https://github.com/EpiModel/EpiModel/issues/987).
- Rewrote the `?EpiModel-package` overview. It now describes the current
  API rather than the v2.4-era one: the three model classes and what
  distinguishes them, the setup and simulation functions for each, the
  network-only extension API and its accessor functions, how to work
  with simulation output, and pointers to the vignettes, the NME course
  materials, and the EpiModel Gallery. This removes the stale claim that
  controls accept new modules for ICMs (removed in v2.6.1) and the
  hand-maintained version/date/license table, which duplicated
  `DESCRIPTION`, was already out of date, and displaced the package
  description on the help page.
- Replaced two dead EpiModel Gallery links in historical NEWS entries
  with the corresponding Network Modeling for Epidemics course chapters
  on multi-layer networks and epidemics over observed networks.
- Updated the multi-layer network documentation to reflect the Gallery
  reorganization, which moved that material to the Network Modeling for
  Epidemics course. The `Intro` vignette no longer lists multi-layer
  networks among the Gallery topics, and
  [`?netsim`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  and
  [`?multilayer`](https://epimodel.github.io/EpiModel/reference/multilayer.md)
  now link to the Multi-Layer Networks chapter rather than to the
  package’s internal `test-multinets.R` file.
- Removed stale ICM custom-module / original-model language from
  [`?icm`](https://epimodel.github.io/EpiModel/reference/icm.md),
  [`?param.icm`](https://epimodel.github.io/EpiModel/reference/param.icm.md),
  and
  [`?init.icm`](https://epimodel.github.io/EpiModel/reference/init.icm.md)
  that lingered after
  [\#980](https://github.com/EpiModel/EpiModel/issues/980). The help
  pages now state plainly that ICMs support the built-in SI, SIR, and
  SIS disease types only and direct custom-model users to
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  / `control.net(type = NULL, ...)`. Closes
  [\#1032](https://github.com/EpiModel/EpiModel/issues/1032).
- Increase `make_module_list` verbosity. It now `message`s if
  `control$module.order` is not provided and list the modules and there
  order.
- [`control.net()`](https://epimodel.github.io/EpiModel/reference/control.net.md)
  now validates `module.order` at construction time. Entries that don’t
  correspond to a `.FUN` argument supplied to
  [`control.net()`](https://epimodel.github.io/EpiModel/reference/control.net.md)
  (typos, or names whose function was never passed) now produce a clear
  error rather than a cryptic NULL-as-function failure at runtime.
  `initialize.FUN` and `verbose.FUN` are explicitly rejected from
  `module.order` since they run outside the per-step module loop and
  would double-execute if included. Additionally,
  [`control.net()`](https://epimodel.github.io/EpiModel/reference/control.net.md)
  now warns at construction time when a custom `module.order` is set but
  omits `resim_nets.FUN`, `summary_nets.FUN`, or `nwupdate.FUN`. These
  are three built-ins whose absence typically produces silently
  incorrect simulations rather than visible errors. The warning is
  suppressed for built-ins that the user has explicitly disabled by
  passing `NULL`. Resolves the remaining cryptic-error footgun from
  [\#988](https://github.com/EpiModel/EpiModel/issues/988) and the
  silent-failure surface that motivated
  [\#1030](https://github.com/EpiModel/EpiModel/issues/1030).

## EpiModel 2.6.1

CRAN release: 2026-05-13

### BREAKING CHANGES

- Removed extension/custom module support from ICM models.
  [`control.icm()`](https://epimodel.github.io/EpiModel/reference/control.icm.md)
  no longer accepts `.FUN` arguments (e.g., `infection.FUN`,
  `departures.FUN`), `skip.check`, or additional modules via `...`; ICMs
  now exclusively support the built-in SI, SIR, and SIS disease types.
  Users with custom modules should migrate to
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)
  /
  [`control.net()`](https://epimodel.github.io/EpiModel/reference/control.net.md),
  which provides full extension model support. Closes
  [\#634](https://github.com/EpiModel/EpiModel/issues/634).
- Completed removal of all long-deprecated parameter names. The
  following now produce hard errors directing users to the current
  names: `trans.rate` / `trans.rate.g2` → `inf.prob` / `inf.prob.g2`;
  `.m2` suffix → `.g2`; `births.FUN` / `deaths.FUN` → `arrivals.FUN` /
  `departures.FUN`; `depend` → `resimulate.network`; `b.rate` /
  `b.rate.g2` → `a.rate` / `a.rate.g2` (the last now produces a standard
  R unused-argument error). Closes
  [\#989](https://github.com/EpiModel/EpiModel/issues/989).
- Changed the default of `legend` in
  [`plot.icm()`](https://epimodel.github.io/EpiModel/reference/plot.icm.md)
  from `TRUE` to `NULL`. The legend is now auto-shown only when `y` is
  auto-populated; when the caller supplies `y` explicitly, no legend is
  drawn unless `legend = TRUE` is passed. Matches the
  `plot.netsim(type = "epi")` policy and avoids single-entry legends.
  Closes [\#1012](https://github.com/EpiModel/EpiModel/issues/1012).

### BUG FIXES

- Fix `netsim` cumulative edgelist (`cumulative.edgelist = TRUE`) to
  include edges from the initial network state and to share the
  `networkDynamic` time origin. Previously,
  [`update_cumulative_edgelist()`](https://epimodel.github.io/EpiModel/reference/update_cumulative_edgelist.md)
  was first called at `at = 2` from
  [`resim_nets()`](https://epimodel.github.io/EpiModel/reference/resim_nets.md),
  so persistent cross-section edges received `start = 2` (off-by-one)
  and edges active during the initial ERGM→TERGM step but not at
  `at = 1` were silently dropped. The cumulative edgelist is now seeded
  at the end of
  [`sim_nets_t1()`](https://epimodel.github.io/EpiModel/reference/sim_nets_t1.md)
  so persistent cross-section edges get `start = 0, stop = NA`; edges
  formed during the first TERGM step get `start = 1, stop = NA`; edges
  active in the cross-section but dissolved by the first TERGM step get
  `start = 0, stop = 0` (mirroring `networkDynamic` spells `[0, 1)`). It
  now matches `as.data.frame(get_network(sim))` row-for-row. In
  `tergmLite` mode the cross-section edgelist is captured before
  [`simulate_dat()`](https://epimodel.github.io/EpiModel/reference/simulate_dat.md)
  overwrites it. Epidemic outputs still begin at `at = 1`; only the
  network time origin shifts. Closes
  [\#1016](https://github.com/EpiModel/EpiModel/issues/1016).
- Fix `saveout.net` to preserve `NULL` values when saving simulation
  outputs across multiple runs. Previously, assigning `NULL` via
  `out[[name]][[s]] <- value` silently dropped the list entry, causing
  misaligned simulation indices. Closes
  [\#800](https://github.com/EpiModel/EpiModel/issues/800).
- Fix
  [`get_sims()`](https://epimodel.github.io/EpiModel/reference/get_sims.md),
  [`merge.netsim()`](https://epimodel.github.io/EpiModel/reference/merge.netsim.md),
  and `get_param_set()` to preserve and report per-simulation
  `random.params` draw metadata correctly. Subsetting now subsets
  `param$random.params.values`; merging compatible `netsim` objects now
  appends those values instead of retaining only the first object’s;
  one-simulation outputs with vector-valued random parameters are now
  reported correctly.
- Fix
  [`mutate_epi()`](https://epimodel.github.io/EpiModel/reference/mutate_epi.md)
  to replicate scalar constants across all simulations/runs and use
  existing column names instead of hardcoding `"run1"`. Closes
  [\#984](https://github.com/EpiModel/EpiModel/issues/984).
- Fix `ylim` in both `plot.netsim(type = "epi")` and
  [`plot.icm()`](https://epimodel.github.io/EpiModel/reference/plot.icm.md)
  so the auto-range expands to fit quantile polygons when
  `mean.line = FALSE`. The previous guards only triggered for specific
  `qnts` / `mean.line` combinations, leaving polygons clipped at default
  settings. Closes
  [\#1009](https://github.com/EpiModel/EpiModel/issues/1009),
  [\#1012](https://github.com/EpiModel/EpiModel/issues/1012).
- Extend the internal `bpal` palette in
  [`plot.icm()`](https://epimodel.github.io/EpiModel/reference/plot.icm.md)
  beyond three entries so a fourth and later compartments no longer
  render as `NA`. Closes
  [\#1012](https://github.com/EpiModel/EpiModel/issues/1012).
- Fix unreachable two-group validation in
  [`crosscheck.dcm()`](https://epimodel.github.io/EpiModel/reference/crosscheck.dcm.md)
  where checks for `rec.rate.g2` and `r.num.g2` were nested after
  [`stop()`](https://rdrr.io/r/base/stop.html) calls. Closes
  [\#982](https://github.com/EpiModel/EpiModel/issues/982).
- Fix mismatched `mean.lwd` defaults in
  [`plot.netsim()`](https://epimodel.github.io/EpiModel/reference/plot.netsim.md)
  where dead-code `is.null` branches used inconsistent values (1.5 vs
  2.5). Closes [\#983](https://github.com/EpiModel/EpiModel/issues/983).
- Fix `paste0(..., sep = ", ")` misuse in
  [`as.data.frame.icm()`](https://epimodel.github.io/EpiModel/reference/as.data.frame.icm.md)
  epi repair messages (caused malformed output with trailing commas).
  Closes [\#985](https://github.com/EpiModel/EpiModel/issues/985).
- Fix `plot.epi.data.frame` to correctly display the truncated time
  axis.
- Fix [`on.exit()`](https://rdrr.io/r/base/on.exit.html) handler
  registration in
  [`comp_plot()`](https://epimodel.github.io/EpiModel/reference/comp_plot.md)
  and the internal `plot_stats_table()` helper so graphical parameters
  and the `scipen` option are restored on both error and normal exit,
  per CRAN policy. Previously the handler was registered after the
  [`par()`](https://rdrr.io/r/graphics/par.html) /
  [`options()`](https://rdrr.io/r/base/options.html) mutations, leaving
  user state modified if plotting errored in between.

### OTHER

- Migrated internal modules to the accessor API: replaced direct
  `dat$run$nw[[network]]` accesses with
  [`get_network()`](https://epimodel.github.io/EpiModel/reference/get_network.md)
  /
  [`set_network()`](https://epimodel.github.io/EpiModel/reference/set_network.md)
  across `edgelists.R`, `net.fn.utils.R`, `net.mod.init.R`,
  `net.mod.nwupdate.R`, `saveout.R`, and `update.R`. Closes
  [\#977](https://github.com/EpiModel/EpiModel/issues/977).
- Consolidated duplicated quantile and mean-line logic in
  `plot.netsim(type = "epi")` and
  [`plot.icm()`](https://epimodel.github.io/EpiModel/reference/plot.icm.md)
  so the `disp.qnts` setup, `mean.lwd` / `mean.lty` expansion, and
  `draw_qnts()` / `draw_means()` calls are not repeated across the
  ylim-calc and drawing phases, and aligned remaining stylistic
  differences between the two sibling paths to keep them structurally
  symmetric. Closes
  [\#997](https://github.com/EpiModel/EpiModel/issues/997),
  [\#1010](https://github.com/EpiModel/EpiModel/issues/1010),
  [\#1012](https://github.com/EpiModel/EpiModel/issues/1012); the
  remaining shared-helper refactor is tracked in
  [\#1018](https://github.com/EpiModel/EpiModel/issues/1018).
- Extracted duplicated stats validation logic from `plot_netsim_stats()`
  and
  [`plot.netdx()`](https://epimodel.github.io/EpiModel/reference/plot.netdx.md)
  into a shared `validate_stats_selection()` helper; added `xlim`,
  `xlab`, `ylim`, `ylab` parameters to
  [`plot.netdx()`](https://epimodel.github.io/EpiModel/reference/plot.netdx.md)
  for parity with `plot.netsim(type = "formation")`. Closes
  [\#998](https://github.com/EpiModel/EpiModel/issues/998).
- Clarified
  [`control.net()`](https://epimodel.github.io/EpiModel/reference/control.net.md)
  docs that `module.order` is independent of `resimulate.network`, and
  that `tergmLite = TRUE` forces `resimulate.network = TRUE`; changed
  the `tergmLite` override from
  [`message()`](https://rdrr.io/r/base/message.html) to
  [`warning()`](https://rdrr.io/r/base/warning.html) so it surfaces in
  batch/HPC logs. Closes
  [\#466](https://github.com/EpiModel/EpiModel/issues/466).
- Refreshed package vignettes (`Intro`,
  `attributes-and-summary-statistics`, `model-parameters`,
  `network-objects`) to reflect the current API and accessor patterns.
  Closes [\#976](https://github.com/EpiModel/EpiModel/issues/976).
- Clarified intended usage in the documentation for the nodal-attribute
  and parameter accessor functions (`?net-accessor`,
  [`?update_params`](https://epimodel.github.io/EpiModel/reference/update_params.md)).
  Closes [\#1024](https://github.com/EpiModel/EpiModel/issues/1024).

## EpiModel 2.6.0

CRAN release: 2026-03-19

### BREAKING CHANGES

- Changed the default ODE solver in
  [`control.dcm()`](https://epimodel.github.io/EpiModel/reference/control.dcm.md)
  from `"rk4"` (fixed-step Runge-Kutta 4) to `"lsoda"` (adaptive
  step-size). The `"lsoda"` solver automatically adjusts its internal
  step size, preventing numerical instability (negative compartment
  sizes, NaN values) that could occur with `"rk4"` for models with high
  transmission rates or stiff dynamics. Users who require the previous
  behavior can set `odemethod = "rk4"` explicitly in
  [`control.dcm()`](https://epimodel.github.io/EpiModel/reference/control.dcm.md).
  The `"lsoda"` method is also the default solver in the `deSolve`
  package.

### NEW FEATURES

- Added support for sensitivity analysis on initial conditions in DCM
  models. Vector-valued arguments in
  [`init.dcm()`](https://epimodel.github.io/EpiModel/reference/init.dcm.md)
  (e.g., `i.num = c(1, 5, 10)`) now produce multiple model runs, one per
  element, just like vector-valued parameters in
  [`param.dcm()`](https://epimodel.github.io/EpiModel/reference/param.dcm.md).
  Vectors may be used in both
  [`param.dcm()`](https://epimodel.github.io/EpiModel/reference/param.dcm.md)
  and
  [`init.dcm()`](https://epimodel.github.io/EpiModel/reference/init.dcm.md)
  simultaneously, provided all vectors have the same length. Plotting,
  `as.data.frame`, `summary`, and `print` methods all work with the
  multi-run output. Closes
  [\#408](https://github.com/EpiModel/EpiModel/issues/408).
- Redesigned the
  [`epiweb()`](https://epimodel.github.io/EpiModel/reference/epiweb.md)
  Shiny applications for both DCM and ICM model classes with a modern
  interface built on bslib (Bootstrap 5), the Atkinson Hyperlegible
  font, and interactive plotly visualizations.
- The DCM app (`epiweb("dcm")`) is now fully reactive with no run
  button, includes scenario presets (Flu-like, STI-like, Measles-like),
  intervention modeling with visual indicators, sensitivity analysis
  with blue-to-red color ramp, vital dynamics, a narrative Summary tab
  with R0 and epidemic timeline statistics, and a comprehensive Guide
  tab.
- The ICM app (`epiweb("icm")`) features a Run Model button for
  on-demand stochastic simulation, mean trajectory lines with IQR
  ribbons across multiple simulations, the same scenario presets adapted
  for smaller populations, intervention and vital dynamics support, a
  Summary tab with stochastic variation statistics, and a Data tab with
  switchable views (means, standard deviations, individual simulations).
- Both apps include PDF plot download and CSV data export.
- Export a `make_restart_point` function that takes in a `netsim`
  simulation object, truncate it to the smallest set of elements
  required to restart new simulations from. See
  [`?make_restart_point`](https://epimodel.github.io/EpiModel/reference/make_restart_point.md).
- Refactored `truncate_sim` into an S3 generic with class-specific
  methods for supported object classes. `truncate_sim` now supports the
  `dcm` model class, along with `icm` and `netsim` classes as previously
  supported. Additionally, there is a new `reset.time` argument to the
  function that allows flexibility in whether to reset the truncated
  model object to a new “time zero”.
- Use `future` and `future.apply` instead of `foreach` and `doParallel`
  for parallelization. The default parallelization behavior being
  `multisession` (PSOCK cluster) with a `future.use.plan` flag / control
  to use a user defined
  [`future::plan`](https://future.futureverse.org/reference/plan.html).
  This new default behavior gives a more robust default by avoiding
  `fork` based parallelization that can negatively impact many external
  libraries (e.g. BLAS/LAPACK).

### BUG FIXES

- Fixed a bug in the ICM Shiny app where Shiny’s `numericInput` returns
  integer-class values, which were silently excluded by `init.icm`’s
  internal `sapply(init, class) == "numeric"` filter, causing a
  population size of zero and an “invalid first argument” error in
  [`sample()`](https://rdrr.io/r/base/sample.html).
- Fix error with `get_sims` related to variable subsetting with the
  `var` argument.
- Fix `plot.dcm` ignoring custom legend names when `nruns = 1` and
  multiple compartments are plotted.
- Fix `df2epi` and `plot.epi.data.frame` to work without warnings with
  `epi.data.frame` from truncated simulations.

### OTHER

- Added `requireNamespace` checks for `DT` and `plotly` in
  [`epiweb()`](https://epimodel.github.io/EpiModel/reference/epiweb.md)
  to provide clear installation instructions if these packages are
  missing.
- Fix bug where the `ellipsis` (`...`) was not passed correctly to the
  [`base::plot`](https://rdrr.io/r/base/plot.html) in the `plot.netsim`
  function.
- Set `MCMC.maxchanges` to `.Machine$integer.max` as default for
  TERGM MCMC. Lift the check on the maximum number of MCMC changes per
  step for bigger or dense networks.
- Convert the Roxygen2 documentation to Markdown (previously $`LaTeX`$).
- Use `arg = NULL` in function definition instead of `missing(arg)` in
  function body when possible.
- Add `message`s when a function restarts from a checkpointed state.
- Make `as.data.frame.icm` and `as.data.frame.net` resistant to cases
  where some summary statistic (“epi”) trackers are smaller than the
  rest, usually due to restarting. See
  [`?as.data.frame.icm`](https://epimodel.github.io/EpiModel/reference/as.data.frame.icm.md)
  and `?as.data.frame.net`.
- Store core nodal attributes as integers for improved performance.
- Store `epi` trackers as integers by default for improved performance.
  Automatic `numeric` coercion occurs when necessary.
- Restore global [`options()`](https://rdrr.io/r/base/options.html)
  state in plotting functions (`comp_plot`) to comply with CRAN policy.
- Address lintr checks across the package.
- `trim_netest` now also removes `$summary` from `netest`, massively
  reducing the final object size.
- Add a `get_core_attributes` function to list the core attributes with
  their types.

## EpiModel 2.5

### NEW FEATURES

- Export a generic `get_discordant_edgelist` where the attribute used to
  assess discordance as well as the values for each group can be
  specified.
- Export `param.net_from_table` and `param.net_to_table` helper
  functions to convert parameter list and parameter data.frames used by
  `param.net`.
- Allow saving the cumulative edge-list at the end of simulation using
  the `save.cumulative.edgelist` control argument.
- Restarting a simulation now only requires saving `dat$run`. This
  removes the need to keep track of all the elements required at the end
  of a simulation. This requires the EpiModel user to put all elements
  in `dat$run`.
- Export `get_forward_reachable` and `get_backward_reachable` functions
  that works similarly to but more efficiently than
  [`tsna::tPath`](https://rdrr.io/pkg/tsna/man/paths.html) for multiple
  nodes and using cumulative edgelists.
- Export `overwrite_attrs`, a helper function to overwrite the
  attributes of the nodes with a `data.frame` at the start of the
  simulation. (see
  [`?overwrite_attrs`](https://epimodel.github.io/EpiModel/reference/overwrite_attrs.md)).
- `as.data.frame` for model classes `netsim` and `icm` now assign the
  `epi.data.frame` class in addition to `data.frame`.
- Add the `plot.epi.data.frame` method to plot `epi.data.frame` similar
  to `plot.netsim(type = "epi")`.
- Export `as.epi.data.frame` that assign the `epi.data.frame` class and
  validate that the input `data.frame` is correctly formatted.

### OTHER

- Speed up `raw.records` and `attr.history` with
  [`collections::queue`](https://rdrr.io/pkg/collections/man/queue.html)
  instead of [`base::list`](https://rdrr.io/r/base/list.html).
- Add `save.diss.stats` to the checked control values. Prevents
  undefined values when using `control.net` wrappers.
- Move `el.cuml`, `_last_unique_id`, and `_last_timestep` and `attr` to
  `dat$run` and update the tests; part of the restructuring of the `dat`
  object.
- Remove `dat$epi$sim.num(.g2)` and replace it with `dat$run$num(.g2)`
  (single value). These values keep track of the current size of the
  network and are only needed during model runs.
- Speed up cumulative edge-list calculation by splitting current and
  historic edges.
- Remove `deleteAttr` function deprecated since EpiModel v2.4.0.
- All function accepting `posit_ids` as argument must now pass
  exclusively a numeric vector. Logical vectors are not accepted anymore
  as they were making the code heavier and were error prone.
- `ergm.ego` is now a suggestion to shorten the dependency chain. It
  needs to be installed separately to use `netest` with an `egor`
  object.

## EpiModel 2.4.0

CRAN release: 2023-06-20

### NEW FEATURES

- Stochastic network models, simulated with `netsim`, now support
  multi-layer networks. These are networks with a common common node set
  but different edge set (e.g., home-based and community-based contact
  layers). An example implementation can be found in the [Multi-Layer
  Networks
  tutorial](https://epimodel.github.io/sismid/11_advanced/mod11-Tutorial.html)
  of the Network Modeling for Epidemics course materials.
- Add a `get_cumulative_degree` function with an interface similar to
  `get_partners`. This function helps look up cumulative degree over a
  time period (e.g., number of partners over the past year) for a
  specified set of nodes.
- Generic `get_network` and `set_network` functions created for more
  consistent access to the network objects within `netsim_dat` class
  objects.

### OTHER

- `update_cumulative_edgelist` is now called unconditionally and
  governed by the `cumulative.edgelist` control.
- Attempting to access a cumulative edgelist when the `control.net`
  setting `cumulative.edgelist == FALSE` causes an error.
- `netsim` data objects now properly classed as `netsim_dat`.
- `icm` data objects now properly classed as `icm_dat`, consistent with
  `netsim` objects.
- Update network simulation handling of `ergm` objects to address
  backwards incompatible data structures for `ergm` package v4.5.0.

## EpiModel 2.3.2

CRAN release: 2023-02-16

### NEW FEATURES

- Estimation with the `ergm.ego` package estimation is now supported.
  This is accomplished by passing an `egor` class object instead of a
  `network` class object as the `nw` argument to `netest`.
- Added an `end.horizon` control setting to `control.net`. This allows
  one to remove a set of modules within network epidemic models at a
  given time step. This end horizon is needed for cost-effectiveness
  analyses and related models that require tracking person time in the
  absence of disease transmision.
- Added `.traceback.on.error` and `.dump.frames.on.error` controls to
  print the `traceback` on error even on multicore settings and
  `dump.frames` for remote debugging.

### BUG FIXES

- Fixed an error where `get_attr_history` would crash when attribute
  history of `posit_ids` argument was `integer(0)`.
- Changed in the internal behavior of `saveout.net`: missing elements on
  some simulations now produce a warning instead of an error.
  Additionally, elements passed to `save.other` that are not present in
  the final object are skipped silently instead of producing an error.

### OTHER

- Removed functionality for the `networkLite` class (sparse network
  representations needed for epidemic modeling) from EpiModel and placed
  into its own package on CRAN:
  <https://CRAN.R-project.org/package=networkLite>.
- the `cumulative.edgelist` and `truncate.el.cuml` controls get default
  values in `netsim_validate_control` (`FALSE` and `0`). Better messages
  and warnings are sent when trying to access an uncreated cumulative
  edgelist.

## EpiModel 2.3.1

CRAN release: 2022-10-01

### NEW FEATURES

- `netdx` now calculates additional summary statistics to quantify
  variability within and across simulations for model diagnostics. See
  the help page for the associated print function for futher details:
  [`help("print.netdx")`](https://epimodel.github.io/EpiModel/reference/print.netdx.md).
- `get_transmat` adds a `deduplicate` argument to randomly select one
  transmitting act in the case that multiple potential transmissions
  occur within a time step to the newly infected person.

### BUG FIXES

- Fix `get_sims` not properly subsetting `el.cuml` and
  `_last_unique_id`.
- Fix parallel memory leak in `netsim`.
- Rework the network resimulation module to allow for working with
  observed network data. See [Epidemics over Observed
  Networks](https://epimodel.github.io/sismid/11_advanced/mod11-ObservedNets.html)
  in the Network Modeling for Epidemics course materials.
- Fix error message for tergmLite/resimulate.network collision

### OTHER

- The `tracker.net` module was removed as an optional extension module,
  and this functionality is now default for all network models (built-in
  and extension models). See the *Working with Attributes and Summary
  Statistics Vignette* for more details.
- Speed up the transmission matrix (`transmat`) storage by using
  `padded_vector` instead of repeated `rbind` calls. The result of
  `get_transmat(netsim_object)` is unchanged.
- Use `unflatten_params` in `generate_random_params` instead of bespoke
  code.
- Standardize and speed up the summary calculations and plotting
  functionality for `netdx` and `netsim` objects.
- Streamline unit tests for testing on CRAN.

## EpiModel 2.3.0

CRAN release: 2022-07-19

### NEW FEATURES

- Network models can now use predefined scenarios with the
  `use_scenario` function. See the **Working with Model Parameters**
  vignette for details.
- The `trim_netest` function has been added to reduce `netest` object
  sizes in common use cases.
- The `networkLite` class now supports some additional functionalities.
- Duration = 1 time step models in `netsim` with `tergmLite = FALSE` now
  use `tergm` simulation to produce a `networkDynamic` class object,
  similar to the duration \> 1 time step case.
- `netdx` now supports heterogeneous dissolution model diagnostics. See
  the example in
  [`help("netdx")`](https://epimodel.github.io/EpiModel/reference/netdx.md).
- `plot.netsim` now supports `type = "duration","dissolution"` for
  homogeneous (“edges-only”) dissolution models.
- Network model parameters can now be supplied to `param.net` via a
  `data.frame`. See the **Working with Model Parameters** vignette for
  details.
- A new term `fuzzynodematch` was added, to support modeling of more
  generalized notions of homophily.
- Network models can now be checkpointed to automate saving, recovering,
  and restarting simulations after interruption, as might occur with
  large-scale simulation jobs on high-performance computing (HPC)
  systems. See `help("control.net)`.

### BUG FIXES

- EpiModel’s custom terms `absdiffby` and `absdiffnodemix` are now
  usable again (due to enabling symbol search).
- The correct formula is now used in `sim_nets_t1` when initializing the
  network with the non-nested edges dissolution approximation approach
  in `netest`.
- References to `network` class internals have been removed from
  `net.utils.R` to make the code function properly with `networkLite`s.
- `update_dissolution` now correctly handles duration 1 models.
- `get_edgelists` and `get_cumulative_edgelists` now throw informative
  errors when the `network` refers to non-existing networks.
  `get_partners` and `get_cumulative_edgelists_df` will throw errors as
  well as they call those functions internally.
- fix double memory allocation in `netsim` with `ncores > 1`

### OTHER

- The `updater.net` module was removed as an optional module but its
  functionalities are now the default behavior for all network models
  (built-in and custom).
- The parameters `param.updater.list` and `control.updater.list` in
  `param.net` and `control.net` respectively were renamed
  `.param.updater.list` and `.control.updater.list`. The leading dot
  indicates that these are built-in EpiModel elements not to be confused
  with the user-defined ones.
- Dissolution models using the `nodefactor` term have been deprecated.
- `stergm` controls have been deprecated in favor of `tergm` controls.
- Formula-style simulations are used consistently for both `ergm` and
  `tergm` simulation, requiring control arguments of class
  `control.simulate.formula` and `control.simulate.formula.tergm`.
- `ndtv` is added to “Suggests” (again) and `plot.transmat` now accepts
  the `transmissionTimeline` in the `style` argument (again).
- Systematic review and improvement of documentation across the package.
- `netest` and `netdx` now have default control arguments following R’s
  default argument mechanism.
- Simulation names are now attached to `netsim` object fields produced
  via the `save.other` mechanism.
- Imputed durational corrections for onset-censored edges are now
  sampled from a geometric distribution rather than simply using the
  mean of that distribution.

## EpiModel 2.2.1

CRAN release: 2022-02-02

### NEW FEATURES

- Improved optional module `updater.net` allowing it to update the model
  controls as well as the parameters. See the vignette, “Working with
  model parameters.”
- General updates to the names and content of the included vignettes.

### BUG FIXES

- Fix dissolution model statistics calculations for `netsim` in the case
  with a model with an “end horizon” (when the network is not
  resimulated at the end of the time series).
- Fix duplicate printing issues across `print.netsim`,
  `print.param.net`, and `print.control.net`.
- Fix use of `all.equal` in unit tests as requested by CRAN.
- Change defaults of newly introduced cumulative edgelist functionality
  to not store it (improves speed).
- Allow `set_attr` for `posit_ids` to return unchanged `dat` object.

### OTHER

- We have changed the names of arguments from the function
  `get_partners` newly introduced in EpiModel v2.2.0: `max.age` is
  renamed to `truncate` for consistency with the other cumulative
  edgelist functions; `only.active` is renamed `only.active.nodes` to
  clarify that this argument subsets by *nodes* and not by
  *partnerships*.

## EpiModel 2.2.0

CRAN release: 2021-11-09

### NEW FEATURES

- Developed a general approach to tracking and querying historical and
  contacts, called a cumulative edgelist. This may be used, for example,
  to query the recent but non-current contacts of newly infected nodes.
  See the vignette, “Working with network objects”.
- A `create_dat_object` helper function was added to standardize the
  creation of the core `dat` object within `initialize.net`.
- The current timestep within `netsim` simulations is now stored in the
  `dat` object and accessible with `get_current_timestep`. This
  eliminates the need to explicitly pass `at` as a function argument,
  although that is still allowed.
- Addition of the `get_param_set` function that extracts from a `netsim`
  object the set of parameters used by each simulation. See the help
  page: `help("get_param_set")`.
- Developed a mechanism to store nodal attribute history over the course
  of a `netsim` simulation. See the vignette, “Working with attributes
  and summary statistics.”
- Developed an optional module to define prevalence statistics (also
  called “epi stats”) as functions to be passed to the model as control
  settings before each `netsim` simulation. This allows users to avoid
  updating the `prevalence.net` module. See the vignette, “Working with
  attributes and summary statistics.”
- Developed an optional module allowing the update of the model controls
  and parameters over timesteps within `netsim` simulations (i.e.,
  time-varying parameters). See the vignette, “Working with model
  parameters.”
- Improved the random parameterization programming interface to allow
  correlation between parameters in each simulation (e.g., the ability
  to pass in a multivariate parameter set for each simulation). See the
  vignette, “Working with model parameters.”

### BUG FIXES

- When calling `plot` on a `netsim` object, the arguments in the
  ellipsis (`...`) are now correctly passed to the
  [`base::plot`](https://rdrr.io/r/base/plot.html) call.
- When trying to use the built-in `group` attribute, `netsim` will now
  output a more explicit error if the values used are not only `1` and
  `2`.
- Fixed the names of the target formation statistics in `netdx` when
  `edapprox == FALSE` that were causing the plotting functions to
  misbehave.
- Simplification of the `set_transmat` function removing the assumption
  that `dat$stats$transmat` was to exist only if `at != 2` (thanks to
  [@thednainus](https://github.com/thednainus)).
- More consistent formation and dissolution statistics print between
  `netdx` and `netsim`.
- Removed duplication in the printing of the parameters when a parameter
  was defined both as fixed and as random.
- When using custom `netsim` modules with `type == NULL`, some built-in
  modules no longer stop because they required `type` to be a string.
- Fixed issue with `Error`, `Warning` or `Message` in `netsim` printing
  twice.
- Fixed problem with unique ID counter not saved by `saveout.net`,
  resulting in the unique ids to start a 1 again when restarting a model
  from a previous simulation.

### OTHER

- The new home for EpiModel on Github is:
  <https://github.com/EpiModel/EpiModel>. It was previously located on
  the `statnet` organization on Github.

## EpiModel 2.1.0

CRAN release: 2021-06-25

### NEW FEATURES

- Summary network statistics for `netsim` class objects (epidemic
  simulations) are now available when `tergmLite` is used. Previously
  these network statistics were only available when `tergmLite = FALSE`
  but updates to the `networkLite` class in `tergmLite` made this
  possible. These network stats are output with `save.nwstats` and
  `nwstats.formula` arguments in `control.net`.
- Developed a general storage and printing mechanism for the recently
  developed random parameterization interface. See the help page
  [`help("param.net")`](https://epimodel.github.io/EpiModel/reference/param.net.md).
- Cleaned up the handling of the initial network simulation in
  `initialize.net`, so that the user-facing code in that function is
  more readable, and the more complex code is put in `sim_nets_t1`.

### BUG FIXES

- Addressed errors in handling cross-sectional network simulations
  embedded within a dynamic epidemic model (e.g., contacts that last the
  length of one time step, specified by `duration = 1` in
  `dissolution_coefs`).

## EpiModel 2.0.5

CRAN release: 2021-05-15

- Minor updates for CRAN submission.

## EpiModel 2.0.4

### NEW FEATURES

- Added new `update_params` function to add new parameters to an
  existing list of network parameters specified in `param.net`. This
  aids in workflows that distinguish fixed parameters versus varying
  parameters that may change across scenarios or simulations.
- Added new general interface for random parameters in network models
  that allows randomly drawing a parameter value from a specified
  statistical distribution, where the distribution may either be a
  sampling of discrete values or a factory function for any of R’s
  random statistical distribution functions. See help file for
  `generate_random_params` for examples.
- Implemented a standardized approach with helper functions for setting
  core attributes (those nodal attributes which should be present in any
  workflows) in network models. This functionality is specified with
  `append_core_attr` function in the initialization and arrival modules
  in any extension models. This includes a standardized implementation
  of persistent, unique IDs as an attribute that remains constant for
  nodes even with open population models.

### BUG FIXES

- With the use of a standardized core attribute framework that now
  correctly handles unique IDs in all models, now the transmission
  matrix objects output from any network model work consistently and
  correctly for both closed population and open population models.
- For DCM models with `dt < 1`, fix `NA` output for any `.flow`
  variables.
- Reduce complexity of some unit tests that were stochastically
  generating errors due to ERGM MCMC estimation problems.
- Fix problem with temporally extended status variables in network
  models (i.e., tracking of disease status history across time steps) by
  simplifying the general approach that works across built-in and
  extension model types.

### OTHER

- Reimplemented the handling of relational age diagnostics in `netdx`,
  with updated numerical summaries in `print.netdx` and visuals in
  `plot.netdx`. Because relational ages are left-censored for any edges
  that existed at time zero, this led to a misleading diagnostic that
  ages were lower than the targeted durations. Imputation of a start
  time for those edges was added, with the option in `plot.netdx` to
  visualize with imputed start times (default = TRUE) or not.
- More consistent approach to trimming unneeded environmental data from
  ERGM objects implemented with
  [`statnet.common::trim_env()`](https://rdrr.io/pkg/statnet.common/man/trim_env.html),
  used in `netest`.
- Reimplemented the `netest` “edges dissolution approximation” for
  efficient estimation of a temporal ERGM via a cross-sectional ERGM
  estimation with adjustment of formation model coefficients (see
  `netest` help page). This new approach further reduces bias in the
  approximation method, plus now allows for non-nested dissolution
  models (i.e., dissolution formula does not need to be a subset of the
  formation formula).

## EpiModel 2.0.3

CRAN release: 2020-11-09

### NEW FEATURES

- Implemented an error catching approach for `netsim` so that epidemic
  modules with errors or warnings are clearly identified in the console.
- Allow saving the transmission matrix with `save.transmat` in
  `control.net` independently of using tergmLite methods (previously use
  of tergmLite did not allow for saving these data).
- Added an `infstat` parameter to the internal `discord_edgelist`
  function used in the infection module, to allow for arbitrary
  specification of which disease statuses are considered infectious for
  the purpose of dyad discordance.
- Added ability to vary node size in `plot.netsim` with
  `type = 'network'` with `vertex.cex` parameter.

### BUG FIXES

- Fix issue for `plot.netdx` when plot legend set to `FALSE`.
- Updated `print.netsim` that does not error when displaying new
  epidemic modules for extension models.
- Use appropriate tergmLite resimulation methods for `netsim` for
  networks with duration of 1 (i.e., one-time contacts handled with
  cross-sectional ERGMs).

### OTHER

- Further minor edits/updates to EpiModel 2.0 migration documentation
  (posted on <https://www.epimodel.org/>).

## EpiModel 2.0.2

CRAN release: 2020-08-05

- Minor updates for CRAN submission.

## EpiModel 2.0.1

- Minor updates for CRAN submission.

## EpiModel 2.0.0

- This release introduces a major update to the EpiModel package
  infrastructure and application programming interface for both built-in
  models (primarily used for teaching purposes) and extension models
  (primarily used for research purposes). The major substantive changes
  are summarized in a EpiModel 1.x to EpiModel 2.0 migration guide on
  our primary website: <https://www.epimodel.org/>.

## EpiModel 1.8.0

CRAN release: 2020-05-08

### BUG FIXES

- Improve error handling for inputs to `dissolution_coefs`.
- Skip dissolution diagnostics in `netdx` if a static ERGM is passed.

### NOTE

- This will be the last version of EpiModel 1.0 before major revisions
  to the package infrastructure and API to be released in EpiModel 2.0.

## EpiModel 1.7.5

CRAN release: 2020-01-07

### NEW FEATURES

- Add foundation updates to support the `tergmLite` package (to be
  released).
- Print network statistic diagnostics stored in `netsim` object with
  `print.netsim(x, formation.stats = TRUE)`.

### BUG FIXES

- Fix issue `plot.netsim` default colors when number of variables
  exceeds 3.

### OTHER

- Add example for differential homophily in a TERGM dissolution model in
  `dissolution_coefs` documentation.

## EpiModel 1.7.3

CRAN release: 2019-08-29

### NEW FEATURES

- Add a `skip.dissolution` argument to `netdx` to skip dissolution
  diagnostics for computational efficiency.

### BUG FIXES

- Fixes output formatting of network stats saved during `netsim` runs.
- Correctly errors when running dynamic network diagnostics with `netdx`
  on a cross-sectional ergm.
- Remove old unused utility functions.
- Enforce depend on ergm \>= 3.10 package.

## EpiModel 1.7.2

CRAN release: 2018-12-18

### BUG FIXES

- Fix logical evaluations in `get_sims` and unit tests in
  `plot.transmat` found during CRAN submission for v1.7.1.

## EpiModel 1.7.1

### NEW FEATURES

- Two helper functions, `get_args` and `apportion_lr`, ported over from
  EpiModelHIV.
- Two custom ERGM terms, `absdiffby` and `absdiffnodemix`, ported over
  from EpiModelHIV.

### BUG FIXES

- Fix linked functions in embedded Shiny apps broken in v1.7.0.
- Update handling of parameter and module name changes related to
  births/deaths to arrivals/departures renames in v1.7.0.
- Reduce complexity of verbose output so that it can generalize across
  EpiModel extension packages.
- Fix bug in `as.data.frame.dcm` when `dt` control setting \< 1.

## EpiModel 1.7.0

CRAN release: 2018-11-21

### NEW FEATURES

- Add `keep.tnetwork` parameter to `netdx` to allow for retaining the
  full `networkDynamic` object during dynamic network simulations.
  Relatedly, add support for `get_network` to extract those networks
  from `netdx` objects.
- Change the default handling of `as.data.frame` function for processing
  model output for all three model classes (DCM, ICM, and Network
  Models) to generate a stacked data frame of all simulations (instead
  of row means across simulations). **This is a breaking change that may
  require updating old code.**
- New `as.data.frame.netdx` function extracts the timed edgelists
  directly from a `netdx` object.
- The `get_nwstats` function now extracts data frames of network
  statistics from both `netdx` and `netsim` objects.

### BUG FIXES

- Improve functionality and error handling of `get_sims`.
- Fix problems with color handling of network statistics plots in
  `plot.netdx` and `plot.netsim`.
- Enforce maximum number `ncores` argument in `netdx` to prevent over
  parallelization of simulations.
- Removed the redundant storage of the timed edgelist data in `netdx`
  objects.
- Fix errors in calculation of population sizes in verbose module that
  prints simulation output to the console.

### OTHER

- Add warning for input parameter with a name `act.rate.m2` for network
  models in `param.net`, as this is an unused parameter for built-in
  models.
- Updated parameters and documentation throughout EpiModel for vital
  dynamics parameters and processes to reflect a more general method of
  demographic in-flows and out-flows from the population. Previous terms
  were births and deaths; new terms are arrivals and departures. The
  default parameter for births was previously `b.rate`; it is now
  `a.rate`. Inputs of a `b.rate` parameter yield a message and will
  automatically set `a.rate` to the `b.rate` value. **This is a breaking
  change that may require updating old code.**
- Adapted y-axis limit calculation for all stochastic plots to depend on
  dynamic range of data displayed instead of full data range.
- Changed the default plot type for static diagnostics in `netdx` (when
  `dynamic` is set to `FALSE`) to smoothed rolling averages instead of
  the full MCMC trace. The trace plots may be turned back on with
  `sim.lines = TRUE`.

  

## EpiModel 1.6.5

CRAN release: 2018-04-10

### NEW FEATURES

- `netdx` now includes a new argument, `sequential`, for static
  diagnostics that mirrors the same argument from
  [`ergm::simulate.ergm`](https://rdrr.io/pkg/ergm/man/simulate.ergm.html)
  to simulate from MCMC chains based on previous draws versus new draws.

### BUG FIXES

- Fix `mutate_epi` output when new variable is a constant.

### OTHER

- Move `ggplot2` from depend to import.
- References added for publication of Journal of Statistical Software
  methods paper on EpiModel: Jenness SM, Goodreau SM, Morris M.
  EpiModel: An R Package for Mathematical Modeling of Infectious Disease
  over Networks. *Journal of Statistical Software.* 2018; 84(8): 1-47.
  DOI: 10.18637/jss.v084.i08.

  

## EpiModel 1.6.1

CRAN release: 2018-01-25

### OTHER

- Fixed minor issue with unit tests using `identical` function causing
  some to fail under alternative BLAS/LAPACK implementations.

  

## EpiModel 1.6.0

CRAN release: 2018-01-24

### NEW FEATURES

- `as.data.frame` methods for `netsim` and `icm` classes now allow
  creation of a single data frame with epidemic outcomes across multiple
  simulations, where previous only single individual simulations would
  be output. This is specified with the `sim = "all"` parameter when
  `out = "vals"`. See the help page for examples. This “tidy” data
  format allows for easier integration with external plotting and
  analysis approaches, including ggplot2.
- `geom_bands` is a new “geom” for use by `ggplot2` to facilitate
  plotting of simulation intervals given a specified lower and upper
  quantile set. Examples of plotting ICM simulations are provided, and
  the same principle applies for network models. As a result of this,
  `ggplot2` was added as a depend.
- `truncate_sims` is a new utility function that takes truncates the
  time series of a `netsim` or `icm` class object at a specified time
  step. This truncation will remove all epidemic output before that time
  step, and reset the control settings to start at that time step. This
  is useful in our modeling workflows when we need to remove a
  pre-intervention burnin period from the model simulations.
- `init.net` allows you to pass in a vector of backwards-looking
  infection times for those initally infected at t_1 through the
  `infTime.vector` parameter. Combined with the `status.vector`
  parameter, this provides users maximal control over who is infected
  and for how long as initial conditions.

### BUG FIXES

- Fixed bug in DCM Shiny app related to plotting prevalence vs count
  outcomes.
- Removed unneeded and unused input parameters from `discord_edgelist`
  function.
- Fixed issue where SIS/SIR models with vital dynamics, and a low
  mortality rate relative to the recovery rate (which is typical) would
  get very long initial infection times assigned at t_1.

### OTHER

- Changed the title (actually, it’s a subtitle) in the DESCRIPTION to:
  “Mathematical Modeling of Infectious Disease Dynamics”.
- Deprecated the `status.rand` argument for `init.net` and `init.icm`
  that allowed users to specify a random number of initially infected.
  Support for this got too complex for a little (or never) used
  argument, and users interested in randomly setting the initial number
  infected may control this more flexibly with the `status.vector`
  parameter.

  

## EpiModel 1.5.0

CRAN release: 2017-06-01

### NEW FEATURES

- Add `grid` argument to plot functions to overlay a grid on line plots.

### BUG FIXES

- Fix bug in `plot.netdx` examples in help file.

### OTHER

- Reset the `verbose` default for network models to `TRUE` (reverts
  change in v1.3.0 specifically for network models).
- Rename `leg` argument name (to add default legends to plots) to
  `legend`. Note this is backwards-incompatible because of fuzzy
  matching with other function arguments starting `leg`; prior model
  code must be updated.
- Change default transparency level to 0.5 (if unspecified).

  

## EpiModel 1.3.0

CRAN release: 2017-03-13

### NEW FEATURES

- In `control.dcm`, `nsteps` may now be a vector of time steps or, as
  before, an integer containing the number of time steps within a DCM
  simulation. For example,
  `control.dcm(..., nsteps = seq(1980, 2015, 1/12), ...)` for solve for
  monthly outputs from a range of dates from 1980 to 2015.
- `mutate_epi` for adding new variables to a epidemic simulation object
  now works for all three model classes.

### BUG FIXES

- Outputs from `param`, `init`, and `control` functions are now
  dual-classed as lists as well as their native classes.
- When passing a `new.mod` into `control.dcm`, printing the
  `control.dcm` object no longer yields a warning and instead prints the
  function name.

### OTHER

- Update handling of transparent colors within `transco` to use the base
  `adjustcolor` function.
- Derivatives tracking a “flow” or the size of a transition between
  compartments for DCM simulations (e.g., disease incidence) often
  output `NA` for the final value, creating issues with analyzing those
  data. Those `NA`s are replaced with the penultimate value of that
  vector.
- Simplify printing of `dcm`, `icm`, and `netsim` objects to list
  “Variables” together instead of dividing them into compartments,
  flows, and other.
- Change the `popfrac` default for plotting `dcm`, `icm`, and `netsim`
  objects to `FALSE`. This avoids any problems when prevalences are
  already stored within the model simulation.
- Change the `verbose` default for control functions to `FALSE`.

  

## EpiModel 1.2.8

CRAN release: 2016-12-16

### NEW FEATURES

- Print simulation number and prevalence value for static network plots
  in `print.netsim` when `sims` is `mean`, `min`, or \`max.

### BUG FIXES

- Add new line at end of `print.coefdiss` output.
- Tighten the default ylim ranges for `plot.netsim`

### OTHER

- Include error check for duration \< 1 in `dissolution_coefs`.
- Update documentation in a number of places.

  

## EpiModel 1.2.7

CRAN release: 2016-07-30

### NEW FEATURES

- Add new `mutate_epi` function inspired by the `dplyr` package, to add
  post-hoc summary statistic calculations to completed network
  simulations. See the function help file for examples.
- Added a speedy `get_degree` function that returns a vector of current
  network degree for each person in a network.

### BUG FIXES

- Updated internal plot functions that calculate prevalences.
- Disable verbose output if running network models in parallel.

### OTHER

- Allow network simulations of 1 time step (mainly used for debugging
  and testing).

  

## EpiModel 1.2.6

CRAN release: 2016-05-24

### NEW FEATURES

- Updates to `as.phylo.transmat` to fix issues with vertex exit times
  and to now accept multiple seed vertices if multiple seeds are
  detected, returning a list of phylo objects of class `multiPhylo`
  following the convention of
  [`ape::read.tree`](https://rdrr.io/pkg/ape/man/read.tree.html).

### BUG FIXES

- Corrected an error governing the birth rate of 2-group,
  open-population deterministic compartmental models (DCMs).

### OTHER

- Updated license to GPL-3.

  

## EpiModel 1.2.5

CRAN release: 2016-03-09

### NEW FEATURES

- Added multicore functionality to simulating stochastic network models
  with `netsim`. This only supports single-node frameworks currently,
  using the `doParallel` package. Run models in parallel by using the
  `ncores` parameter in `control.net`.
- Modifications to the `as.phylo.transmat` function to construct the
  phylo tree with all network vertices as phylo-tips and all
  transmissions as phylo nodes.

### OTHER

- General code cleanup and improvement of package tests to increase
  coverage about 90%.

  

## EpiModel 1.2.3

### NEW FEATURES

- The stochastic network model Shiny application now features adaptive
  concurrency levels with ERGMs including that network statistic.

### BUG FIXES

- `plot.netsim` now correctly functions for diagnostic plots
  (`type = "formation"`) when summary statistics contain variable names
  with numeric values as suffixes.
- Avoided duplicate reinitialization of persistent IDs for network
  models started with a full STERGM fit (`edapprox = FALSE` in the
  `netest` function).
- Fixed error for stochastic network model simulations in `netest` when
  models were fit with the full STERGM method.
- Automatically set `depend` parameter to `TRUE` in `control.net` when
  user passes in any new birth or death modules.

  

## EpiModel 1.2.2

CRAN release: 2015-11-03

### NEW FEATURES

- New translation and plotting functions for temporal transmission
  chains measured in stochastic network models. These include a
  dendogram using methods from the `ape` package and a transmission
  timeline from the `ndtv` package. See the help files for the
  `as.phylo.transmat` and `plot.transmat` functions.
- Added a Shiny application for stochastic network models. This may be
  accessed from within the package with `epiweb(class = "net")`. It is
  also hosted online at shinyapps.
- `get_sims` function is used to extract individual simulations from
  larger `netsim` objects. This function has been updated to include a
  `var` argument that allows for automatic calculation of which
  simulation is closest to the mean across all simulations for
  extraction.
- Added a quantile extraction method for `as.data.frame` method for
  `icm` and `netsim` classes. This will provide a data frame of output
  corresponding to defined quantiles across all simulations contained
  within a model object.

### BUG FIXES

- Supress warnings with the lowess smoother in `plot.netsim` in cases
  where there are `NA` values in the epidemiological output.
- Removed error check for `control.net` when `type` is missing, and
  automatically sets `type` to `"SI"`. This will impact extensions to
  EpiModel in the case when the default transmission module is replaced.
- Fixed bug in `netdx` on calculating summary statistics from models
  with multiple structural zeros for target statistics.

### OTHER

- Changed the default of `status.rand`, which controls whether the
  number initially infected in stochastic epidemic models, to `FALSE`.
  This will ensure that exactly the number specified in `init.icm` and
  `init.net` are matched in each simulation.
- Fully removed the `netsim_parallel` function from the package. See the
  EpiModelHPC extension package at
  <https://github.com/EpiModel/EpiModelHPC> for running network
  simulations in parallel.

  

## EpiModel 1.2.1

CRAN release: 2015-07-24

### BUG FIXES

- `check_bip_degdist` now uses more tolerant checks of equality when
  comparing bipartite mode statistics.
- Fixes a formatting issue with output for DCMs run with the `dcm`
  function.
- Fixes a variable name collision problem for epidemic plotting
  functions.
- Removes long burn-ins from network model estimation in `netest` to
  improve performance of fitting models.
- In stochastic network models, one may now remove built-in modules,
  such as `births.FUN`, from the dynamic workflow by setting the
  argument value for that module to `NULL` in the `control.net` inputs.

  

## EpiModel 1.2.0

CRAN release: 2015-07-08

### NEW FEATURES

- The `calc_eql` function now returns test statistics invisibly.
- Major overhaul of plotting functions for stochastic model plots.
  `plot.netsim` is now a separate method for epidemic plots (it was
  previously a function call to `plot.icm`), with function arguments and
  default settings more consistent across plotting functions. There may
  be minor backwards incompatibility for some epidemic plots. Network
  statistic plots in `plot.netdx` and `plot.netsim` now use the same
  methods and share the same defaults. The defaults for these plots will
  be to plot smoothed quantile bands (the IQR) and means of simulations
  without the individual simulation lines. Any individual elements may
  be toggled on or off as before.
- Modules are now listed in the output for `param.icm` and `param.net`
  classes.
- Removed `dissolution` argument to `netest`. This argument specified
  the right- hand sided dissolution formula for temporal ERGMs. It was
  removed because this formula was already specified in the
  `dissolution_coefs` function, the output of which is passed to
  `netest`, thereby removing the duplication.

### BUG FIXES

- `as.data.frame` methods for stochastic models remove `NA` from
  individual simulations when calculating row means.
- Fixed bug in network birth module for assigning infection status for
  incoming nodes.
- The `verbose` parameter in `netest` now correctly controls the model
  fitting output level in the underlying `ergm` and `stergm` functions.
- `merge.netsim` now correctly checks elements of two objects to be
  merged when the classes of those elements may be of length greater
  than 1.

### OTHER

- Major updated internal package function testing for more reliable
  performance.
- Added `...` argument to `epiweb` to pass additional arguments to
  [`shiny::runApp`](https://rdrr.io/pkg/shiny/man/runApp.html).
- Importing the `graphics`, `grDevices`, `stats`, and `utils` packages
  as required by CRAN.

  

## EpiModel 1.1.6

CRAN release: 2015-05-16

### NEW FEATURES

- Built-in parallelization of stochastic network model simulations
  directly within the package with the `netsim_parallel` function has
  been deprecated. This functionality has been replaced with model
  simulation functions within the `EpiModelHPC` extension package:
  <https://github.com/EpiModel/EpiModelHPC>
- Cosmetic and functional updates to built-in Shiny applications
  accessible within the package via `epiweb`.
- New function, `calc_eql`, calculates whether a model of any class in
  EpiModel has reached an equilibrium state over a defined time series.
  Equilibrium is defined as the absolute value of the difference of the
  maximum prevalence and minimum prevalence over a specified time series
  falling below a specified threshold. For stochastic models, these
  values are calcualted based on the mean of the individual time series
  simulations.
- `netest` now includes a new argument, `nonconv.error`, that will send
  the function to an error state if the ERGM did not coverge after the
  specified number of interations. The default is to allow for a
  nonconverged model fit to be returned. Requiring an error may be
  helpful when running a number of models in batch mode.

### BUG FIXES

- Within the built-in deterministic compartmental models solved with the
  `dcm` function, there was an error in the calculation of flows (e.g.,
  disease incidence or number of deaths per unit time) when the models
  were integrated with methods other than the “Euler” solution. Flows
  are now calculated correctly for all numerical integration methods
  supported via the `deSolve` package.
- Minor bugs in the default deaths module for stochastic network models
  were corrected.

### OTHER

- `netest` will now check to ensure that the formation and dissolution
  models are in allignment (terms specified in the same order) and that
  dissolution model is of proper forms (see v1.1.4 notes).

  

## EpiModel 1.1.4

CRAN release: 2015-04-12

### NEW FEATURES

- A limited set of heterogeneous dissolution models now allowed for
  network models
  ([\#184](https://github.com/EpiModel/EpiModel/issues/184)): edges +
  nodematch, nodemix, or nodefactor formulas now supported. See help
  file for `dissolution_coefs` for examples.
- Network models now feature more consistent and flexible use of
  persistent IDs for networkDynamic objects
  ([\#199](https://github.com/EpiModel/EpiModel/issues/199)). This
  involved adding a new control setting, `use.pids` in `control.net`.
  See help(“persistent.ids”) in the `networkDynamic` package for more
  background.
- Interventions are added to all model classes
  ([\#20](https://github.com/EpiModel/EpiModel/issues/20)). For DCMs,
  ICMs, and network models, there are new parameters, inter.eff and
  inter.start, for the efficacy and starting time of the intervention.
  This generic intervention has the effect of reducing the probability
  of transmission given a contact between a susceptible and infected
  person by the efficacy parameter.

### BUG FIXES

- Fixed error in `births.net` module that set the default `entrTime` and
  `exitTime` attributes twice for bipartite models
  ([\#205](https://github.com/EpiModel/EpiModel/issues/205)).
- Plotting for all model classes now allow setting `xlab` and `ylab`
  ([\#206](https://github.com/EpiModel/EpiModel/issues/206)).
- `get_sims` extraction now outputs correct data when object contains
  single simulation.

### OTHER

- More robust testing of functions.
- Updated hyperlinks within doc files to new github-based website.

  

## EpiModel 1.1.3

CRAN release: 2015-01-18

### NEW FEATURES

- The `skip.check` argument for `control.net` is even more flexible, to
  allow for passing different class elements into `netsim` with original
  models.
- New `param.error` argument for `merge.netsim` that allows bypassing
  the stop error if the parameters and control settings from the two
  merged objects are not identical.
- `control.net` has new `module.order` argument to provide control of
  the order in which modules are evaluated within each time step. The
  default ordering is maintained as explained in the updated help file.

### BUG FIXES

- `netsim_parallel` now returns the correct object if used for single
  simulations or on single cores.
- `plot.icm` removes NA values from the data when calculating `ylim` and
  the quantile bands.

### OTHER

- `netest` now implements an improved “Edges Dissolution Approximation”
  via the `edapprox` argument.
- Several documentation updates.

  

## EpiModel 1.1.2

CRAN release: 2014-12-01

### NEW FEATURES

- Implement `control.dcm` option `dede`, which if true allows for
  delayed differential equations to be passed into a new model solved
  with `dcm`.
- New option for `netdx` to simulate static diagnostics from an ERGM,
  rather than the temporal diagnostics (still the default). This will
  help better diagnose poor dynamic model fit when using the edges
  dissolution approximation
  ([\#175](https://github.com/EpiModel/EpiModel/issues/175)).
- Plot option added for `netdx`, with the `method` parameter, to plot
  boxplots of the simulations against the target statistics. The default
  is still the line plots
  ([\#191](https://github.com/EpiModel/EpiModel/issues/191)).
- Additional summary elements may now be plotted with `netdx` objects,
  similar to epidemic data plots: mean lines and quantile bands.
  Additional arguments added to allow toggling of these along with
  individual simulation lines and target lines.
- Print method for `netdx` is updated, along with a new statistic for
  the percent deviation between the simulation means and target
  statistics ([\#192](https://github.com/EpiModel/EpiModel/issues/192)).
- Added other epidemiological outcomes saved in user-defined modules to
  print output with `print.netsim`
  ([\#183](https://github.com/EpiModel/EpiModel/issues/183)).
- New function `get_sims` will subset and extract entire simulations
  from `netsim` objects with multiple simulations. A vector of
  simulation numbers may be specified, or if set as “mean”, the
  simulation with the infected prevalence closest to the means across
  all simulations will be chosen.

### BUG FIXES

- Object elements saved in stochastic network models with the
  `save.other` parameter in `control.net` may now be merged with
  `merge.netsim`
  ([\#185](https://github.com/EpiModel/EpiModel/issues/185)).
- Quantile band is displayed in `plot` for ICMs and network models when
  the `y` argument is specified
  ([\#188](https://github.com/EpiModel/EpiModel/issues/188)).

### OTHER

- Package `deSolve` moved from import to depend
  ([\#194](https://github.com/EpiModel/EpiModel/issues/194)).

  

## EpiModel 1.1.1

CRAN release: 2014-11-02

### NEW FEATURES

- Added dissolution diagnostics in `netdx`, for the proportion of edges
  that dissolve per time step, as another diagnostic for the dissolution
  model ([\#53](https://github.com/EpiModel/EpiModel/issues/53)).
- Network plots with `plot.netsim` now allow specifying `"mean"`,
  `"min"`, or `"max"` to plot the network at with the most average,
  maximum, and minumum disease prevalence at the specified time step
  ([\#73](https://github.com/EpiModel/EpiModel/issues/73)).
- Network models may now use time-varying recovery rates, similar to the
  previous time-varying infection probabilities and act rates. The
  documentation for the `param.net` function has been updated with
  details ([\#65](https://github.com/EpiModel/EpiModel/issues/65)).
- New control setting for DCMs, `param.sens`, that allows bypassing the
  default behavior of evaluating parameters with length greater than 1
  as sensitivity analyses. This should be used for single-run models if
  passing in parameters with arbitrary form.

### BUG FIXES

- Print functions for initial condition processing functions now handle
  list and data frame structures
  ([\#135](https://github.com/EpiModel/EpiModel/issues/135)).
- Fix bug for new DCMs in which the initial condition names include
  standard integrated initial condition names
  ([\#160](https://github.com/EpiModel/EpiModel/issues/160)).
- Several bugs fixes related to network diagnostics for models with
  offset terms in the formation model. Also related formation
  diagnostics plots in `plot.netsim` fixed
  ([\#164](https://github.com/EpiModel/EpiModel/issues/164)).
- Initialization of infection time for stochastic SIS/SIR models with
  two groups or modes now fixed
  ([\#102](https://github.com/EpiModel/EpiModel/issues/102)).
- Edges population size correction module, `edges_correct`, now runs for
  any dependent network simulations, not just if built-in vital dynamics
  modules are called
  ([\#141](https://github.com/EpiModel/EpiModel/issues/141)).

### OTHER

- The new website for the EpiModel project is
  <https://www.epimodel.org/>
- Added a new example of a SEIR Ebola DCM in the “Solving New DCMs with
  EpiModel” tutorial.
- The shiny apps now use the single file method
  ([\#155](https://github.com/EpiModel/EpiModel/issues/155)).
- Exported and added documentation for the `verbose.icm` function
  ([\#71](https://github.com/EpiModel/EpiModel/issues/71)).
- Other elements saved in network simulations with the `save.other`
  control setting in `control.net` are now printed as output in
  `print.netsim`
  ([\#174](https://github.com/EpiModel/EpiModel/issues/174)).

  

## EpiModel 1.1

CRAN release: 2014-10-01

### NEW FEATURES

- Added three new extraction functions for network models
  (`get_network`, `get_transmat`, and `get_nwstats`) which extract the
  network objects, transmission matrices, and data frame of network
  statistics from a completed `netsim` simulation. These functions also
  support extraction of network model simulations with multiple networks
  (see API note).
- The plot function for `netsim` objects now has an argument, network,
  for plotting network statistics and static networks
  (`type = "formation"` and `"network"`, respectively) in simulations
  with multiple networks.
- For stochastic epidemic plots, added an option `mean.smooth`. If
  `TRUE`, this uses a lowess smoother on the outcome variables of
  interest. This is helpful in visualization of low-count outcomes like
  disease incidence.
- Automatic parallelization of network models is now possible with the
  `netsim_parallel` function. Note that this is experimental and has not
  been tested extensively across platforms, so bug reports are welcome.
  Two parallel methods are supported: `doParallel` for multiple cores on
  a single node, and `doMPI` for multiple cores across multiple nodes.
  The latter requires an MPI installation on a linux-based cluster.
- Network diagnostics in `netdx` also accepts a new `ncores` argument,
  which will run the diagnostic simulations and calculations on those
  simulations in parallel on a specified number of cores (single node
  only).
- Added an argument, `skip.check`, for the control settings in both ICM
  and network model classes, which overrides the default error checking
  of parameters, initial conditions, and control settings. This should
  only be used for original models with new modules that may
  unnecessarily trigger a check error.
- Added an argument, `save.other`, for the control settings in network
  models, which is a character vector of other elements from the main
  data list, `dat`, to save out in the simulation.
- Added an argument, `start`, for the control settings in network
  models, which is a starting time step to resume simulations. In this
  case, the `x` argument in `netsim` is a previously saved `netsim`
  object rather than a `netest` object. The `start` argument should be
  one integer higher than the `nsteps` in that earlier `netsim` object.
  The `nsteps` argument should now be the final steps for the
  simulation. Note that this requires specifying `save.other = "attr"`
  in the control settings, as well as saving the networks.
- Added progress bars for `netdx` diagnostic simulations for
  computationally intensive parts of the simulations.
- Network model estimation with `netest` now provides an output
  argument. When using the edges dissolution approximation
  (`edapprox = TRUE`), one may set output to `"sim"` to save a static
  simulation network instead of the `ergm` object as an element of the
  `netest` output. This is mainly for file size efficiency.

### USER INTERFACE CHANGES

- The internal representation of disease status as an individual-level
  attribute in the stochastic ICM and network models has been changed
  from number `(0, 1, 2)` to character `("s", "i", "r")`. This changes
  little when running the integrated models, and has greater
  implications for the API when editing modules. But one change for
  integrated models is that the status vector passed into the initial
  conditions functions must now be in this new format. This also impacts
  the expansion of EpiModel for original models.
- The `zeromarg` argument has been removed from `plot.netsim` for static
  network plots (`type = "network"`) to reduce potential issues with
  setting default margins on plots. Now they must explicitly be set with
  standard par options.

### API CHANGES

- For ICMs and network models, the internal main data object has been
  renamed from `all` to `dat` to prevent function name conflicts.
  Additionally, all summary output is now stored within `dat$epi`,
  whereas the previous location was `all$out`.
- The ordering of built-in modules within a time step for network
  simulations has been changed such that the network resimulation module
  is run before the infection module. There should be no substantive
  differences in model results, but this provides a more logical
  consistency between edges toggled on at a time step and the infections
  that may occur over those edges.
- In network models, two preset functions have been changed to
  replaceable modules: `edges_correct` and `verbose.net`. The former
  performs the adjustment to the edges coefficient for network models
  with population size changes, in order to preserve the mean degree;
  for mass action epidemic models, for example, one would not want this
  adjustment, so the module should be set to NULL in `control.net`. The
  latter performs the printing of simulation results to the console.
  Both functions are now listed in the modules help file accessed by:
  [`help(modules.net)`](https://epimodel.github.io/EpiModel/reference/modules.net.md).
- Evaluation of parameters, initial conditions, and control settings in
  the core parameterization functions is now more stable, and also more
  flexible. Defaults for the fixed arguments are now included in the
  documentation.
- Users may now bypass the built-in `param`, `init`, and `control`
  functions altogether for original ICM and network models, because the
  definition of new and replacement modules occurs within the control
  functions themselves. The existing control functions should be used as
  a template if one is considering replacing these parameterization
  functions.
- Users may also bypass any of the built-in modules in network models
  (see the list in `control.net`) by setting the argument for that
  module to `NULL`. This may be replaced in the future by a user-defined
  ordered vector of modules.
- The `x` argument in netsim may now be a list of `netest` objects. This
  would be used only if supplying new simulation modules that know how
  to process that data structure. The motivation for this is to allow
  original models with multiple networks simulated (e.g., a main
  partnership network and a casual partnership network).

### BUG FIXES

- Minor updates and bug fixes to the two built-in Shiny applications
  (accessed via the `epiweb` function). These apps now benefit from the
  more stable parameterization functions.
- Updated the `print` method for the `param.net` class to handle
  parameters that are lists or data frames.
- `merge.netsim` now ignores any differences in the environment of the
  `nwstats.formula` control, previously preventing proper merging of
  some network model simulations.

### OTHER

- Added new test cases for running new DCMs, ICMs, and network models,
  following the vignette examples (see <https://www.epimodel.org/>).

  

## EpiModel 1.0.2

CRAN release: 2014-08-30

### INTERFACE CHANGES

- The trans.rate and trans.rate.g2/m2 parameters have been renamed to
  inf.prob and inf.prob.g2/m2 to better characterize that they are
  probabilities, rather than rates, and towards infection of persons in
  that group/mode.
- Added new documentation for newly exported utility functions for
  network models, mostly used in the birth/entry modules. Now users may
  directly edit these modules and use the utility functions without
  explicitly adding them to the global environment.
- Added warning message for network models in which there is a vertex
  attribute for status added to the network but not referenced in the
  formation formula, in which case the initial conditions for status
  will still be derived from the input for init.net. This does not apply
  to “serosorting models”, which reference status in the formation
  formula, and which require setting status as a vertex attribute on the
  network before calling netest.

### BUG FIXES

- Network models with passed network attributes in the formation formula
  in open populations now do not generate an error for persistent ID
  numbers in the latest versions of the tergm and networkDynamic
  package.
- Fix bug in printing simulation progress in network and ICM class
  models when verbose is not specified in the control settings.
- Running netdx diagnostics with offset terms in the formation no longer
  generates an error.
- Simulating an SIR serosorting network epidemic model (status in the
  formation formula) no longer stops due to missing r.num in init.net.
- Fix bug when calling netdx for one simulation only with a network
  model fit with the full STERGM method (i.e., using the edapprox =
  FALSE in netest).

### OTHER

- The dissolution_coefs function now stores and prints the death/exit
  rate.
- Removed explicit parameters for xlim, ylim, and main from plot.dcm and
  plot.icm functions, although they still may be passed through the …
  argument.
- Introduction vignette has been updated to list new EpiModel website.

  

## EpiModel 1.0.1

CRAN release: 2014-07-29

### NEW FEATURES

- Added coef.form argument to netest for network model formation
  formulas with offset terms.
- Allow edge duration of 1 in netest when using the edges dissolution
  approximation (handles one-off partnerships in network models when
  using the approximation).
- Death modules for network models are now contained in one function,
  deaths.net, to facilitate replacement death modules from users. This
  is also now consistent with the death module for ICMs.
- Automated plotting of target statistic lines to plot.netsim formation
  plots, matching the methods of plot.netdx formation plots.

### BUG FIXES

- netdx now simulates from a different starting network at the begining
  of each dynamic simulation, eliminating correlation at time 1 across
  simulations.
- Can now pass status.vector into init.net for bipartite simulations.
- Several plotting and printing bugs fixed.
- Fixed bug in network models for open populations in which an attribute
  was passed to the network in the formation formula (e.g., serostatus
  mixing models).

### OTHER

- Added internal test structure for build checking.
- Added a help file document for building ICM modules at ?modules.icm.
- Expanded and clarified tutorial documentation, available at:
  <https://www.epimodel.org/>

  

## EpiModel 1.0

CRAN release: 2014-06-09

- Model parameterization for all model classes has been substantially
  revised to improve organization and ability for expansion. Whereas
  previous models required input of parameters directly into the main
  functions (now: dcm, icm, and netsim), now the parameters are input
  into three parameter-processing functions: param, init, and control.
  The param function sets the core epidemic parameters, the init
  function sets the initial conditions, and the control function
  specifies other model settings. These functions are class-specific, so
  each function has a .dcm, .icm, or .net suffix.

- Modeling functions have been renamed for clarity and consistency:

- dcm is now used for deterministic compartmental models (replaces
  epiDCM)

- icm is now used for stochastic individual contact models (replaces
  epiICM)

- netest is now used for network model estimation (replaces epiNet.est)

- netsim is now used for network model simulation (replaces
  epiNet.simTrans)

- Network models with independence between epidemic/demographic
  processes and network structures (independent models) were previously
  first simulated with epiNet.simNet, and then those pre-simulated
  networks were input to epiNet.simTrans. Now the network model
  simulation is all handled within the simulation function, netsim.

- Network model diagnostics have been moved from within the network
  estimation process (netest) to their own function: netdx. The
  parameter names for running, printing, and plotting the results of
  these diagnostics have been updated for consistency. See ?netdx and
  related functions.

- Internal model functions have been significantly revised to improve
  efficiency.

- The dcm function can handle model functions, parameter sets, and
  initial conditions of arbitrary complexity. See the HTML vignette on
  this topic at: <https://www.epimodel.org/>

- Moved the package vignettes external to the package to reduce package
  size and build time.

  

## EpiModel 0.95

CRAN release: 2014-01-23

### INITIAL RELEASE

- The EpiModel package provides functions for building, solving, and
  plotting mathematical models of infectious disease.

- See the main package help function ?EpiModel-package, and the EpiModel
  tutorials online.
