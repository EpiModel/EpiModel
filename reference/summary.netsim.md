# Summary Model Statistics

Extracts and prints model statistics simulated with `netsim`.

## Usage

``` r
# S3 method for class 'netsim'
summary(object, at, digits = 3, ...)
```

## Arguments

- object:

  An `EpiModel` object of class `netsim`.

- at:

  Time step for model statistics.

- digits:

  Number of decimal places to round to.

- ...:

  Additional summary function arguments.

## Details

This function prints summary statistics across simulations from a
`netsim` model at one time step, so it is necessary to input a time of
interest. The table depends on the `type` of the model in
[`control.net()`](https://epimodel.github.io/EpiModel/reference/control.net.md).

For the built-in types (`"SI"`, `"SIR"`, and `"SIS"`), it shows the main
epidemiological outcomes: the mean and standard deviation of the size of
each state and transition, and the prevalence of each state, by group
for a two-group model.

For extension models (`type = NULL`), it shows every epidemic output
variable of the model, one per row under the name it was recorded with:
the mean, the standard deviation, and the 2.5%, 50%, and 97.5%
quantiles. Simulations in which a variable is `NA` at that time step are
left out of its row, and the row is `NA` when no simulation has a value
or the variable holds text. The standard deviation is `NA` when only one
simulation has a value, as in a model with one simulation.

## See also

[`netsim()`](https://epimodel.github.io/EpiModel/reference/netsim.md)

## Examples

``` r
if (FALSE) { # \dontrun{
## SI Model without Network Feedback
# Initialize network and set network model parameters
nw <- network_initialize(n = 100)
nw <- set_vertex_attribute(nw, "group", rep(1:2, each = 50))
formation <- ~edges
target.stats <- 50
coef.diss <- dissolution_coefs(dissolution = ~offset(edges), duration = 20)

# Estimate the ERGM models (see help for netest)
est1 <- netest(nw, formation, target.stats, coef.diss, verbose = FALSE)

# Parameters, initial conditions, and controls for model
param <- param.net(inf.prob = 0.3, inf.prob.g2 = 0.15)
init <- init.net(i.num = 10, i.num.g2 = 10)
control <- control.net(type = "SI", nsteps = 100, nsims = 5, verbose.int = 0)

# Run the model simulation
mod <- netsim(est1, param, init, control)

summary(mod, at = 1)
summary(mod, at = 50)
summary(mod, at = 100)
} # }
```
