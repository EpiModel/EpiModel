# Disease Status Initialization Module for netsim

This function sets the initial disease status on the network given the
specified initial conditions.

## Usage

``` r
init_status.net(dat)
```

## Arguments

- dat:

  Main `netsim_dat` object containing a `networkDynamic` object and
  other initialization information passed from
  [`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md).

## Value

The updated `netsim_dat` main list object.

## Details

This internal function sets, either randomly or deterministically, the
nodes that are infected at \\t_1\\, the starting time of network
simulations. If the number to be initially infected is passed, this
function sets the initial number infected based on the number specified,
either as a set of random draws from a binomial distribution or as the
exact number specified. In either case, the specific nodes infected are
a random sample from the network. In contrast, a set of specific nodes
may be infected by passing a vector containing the status of each node
to
[`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md).

In built-in models, the initially infected nodes were infected at step 1
or earlier. Unless
[`init.net()`](https://epimodel.github.io/EpiModel/reference/init.net.md)
holds an `infTime.vector`, their infection time is 1 minus a random
number of steps since infection. This number is drawn from a geometric
distribution with the probability of leaving infection per step, from
recovery (`rec.rate`) and, with vital dynamics, departure (`di.rate`).
In two-group models, nodes in group 2 use `rec.rate.g2` and
`di.rate.g2`. If this probability is 0, the infection time is instead a
uniform draw over as many steps as the simulation has, the last of them
step 1. In models with `type = NULL`, the infection time is step 1.

## See also

This is an initialization module for
[`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md).
