# Colors of the Built-In Plots

Returns the default colors of the lines in the plots of `EpiModel`
models, so that added lines and legends can match them.

## Usage

``` r
epi_colors(n = 8)
```

## Arguments

- n:

  Number of colors. More than eight reuse the colors from the start.

## Value

A character vector of `n` colors in hexadecimal format.

## Details

The first three are the blue, red, and green of the susceptible,
infected, and recovered compartments. The first four can be told apart
in any combination by readers with red-green color blindness, and the
others from the colors next to them.

## Examples

``` r
param <- param.icm(inf.prob = 0.2, act.rate = 0.25)
init <- init.icm(s.num = 500, i.num = 10)
control <- control.icm(type = "SI", nsteps = 100, nsims = 3, verbose = FALSE)
mod <- icm(param, init, control)

# A legend with other labels
plot(mod, legend = FALSE)
legend("right", legend = c("Susceptible", "Infected"), col = epi_colors(2),
       lwd = 2, bty = "n")
```
