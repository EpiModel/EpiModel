# Recovery: netsim Module

This function simulates recovery from the infected state either to a
distinct recovered state (SIR model type) or back to a susceptible state
(SIS model type), for use in
[`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md).

## Usage

``` r
recovery.2g.net(dat, at)
```

## Arguments

- dat:

  Main `netsim_dat` object containing a `networkDynamic` object and
  other initialization information passed from
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md).

- at:

  Current time step.

## Value

The updated `netsim_dat` main list object.

## Recovery in the Step of Infection

In the default module order, infection runs before recovery within a
time step, and every active infected node is eligible to recover,
including the nodes infected earlier in that step. A node can therefore
be infected and recover in the same step. It never transmits that
infection, since the infection module has already run. It is counted in
both `si.flow` and the recovery flow (`ir.flow` or `is.flow`), but not
in `i.num`, since the compartment sizes are counted at the end of the
step. The `.g2` outputs of two-group models work the same way.

With a constant `rec.rate`, this happens to a share `rec.rate` of new
infections. Departures aside, a node infected during the simulation can
then transmit for `1 / rec.rate - 1` time steps on average, not
`1 / rec.rate`. In group 2 of a two-group model, `rec.rate.g2` takes the
place of `rec.rate`. With a
[`by_infection_duration()`](https://epimodel.github.io/EpiModel/reference/by_infection_duration.md)
recovery rate, the first value applies both in the step of infection and
in the next one, so with a first value of 0 no node recovers before the
second step after its infection.

Extension models often prevent this with a `statusTime` attribute, which
holds the step of a node's last status change, by requiring
`statusTime < at` for the next change. To do the same here, replace this
module with a custom one that requires `infTime < at`, as in the
`recovery.net` example, which is for a one-group SIS model with a
constant `rec.rate` and no vital dynamics. A custom recovery module
needs `type = NULL` in
[`control.net()`](https://epimodel.github.io/EpiModel/reference/control.net.md),
where the infection module, and the arrival and departure modules of a
model with vital dynamics, must then be given as well. The built-in
modules no longer track recovered nodes with `type = NULL`, so a custom
SIR model must also record `r.num` and, with vital dynamics, simulate
the departures of recovered nodes.
