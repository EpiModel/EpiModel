# Plot an Output of Several Models Together

Plots the same epidemic output of several models on one set of axes,
with one color per model, to compare scenarios.

## Usage

``` r
# S3 method for class 'list'
plot(x, y = NULL, ...)
```

## Arguments

- x:

  A list of models of class `netsim`, `icm`, or `dcm`, or of data frames
  from [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) of
  a `netsim` or `icm` model. The classes can be mixed. The names of the
  list are the labels in the legend; without names, the legend uses the
  names of the objects.

- y:

  Output to plot, from `epi` of the models. The default is `i.num`. With
  more than one output, each gets its own panel.

- ...:

  Other arguments of the epidemic plots in
  [`plot.netsim()`](https://epimodel.github.io/EpiModel/reference/plot.netsim.md),
  such as `popfrac`, `sims`, `qnts`, `mean.col`, `sim.lines`, `ylim`, or
  `main`. Colors, line widths, and line types are given in the order of
  the models.

## Details

The axis limits cover every model, which `add = TRUE` cannot do because
the first plot sets the limits before the others are drawn. An output
that is missing from one of the models is an error that names the model.

Lists that hold anything else are plotted as before by
[`plot.default()`](https://rdrr.io/r/graphics/plot.default.html).

## Examples

``` r
param1 <- param.icm(inf.prob = 0.2, act.rate = 0.25, rec.rate = 0.02)
param2 <- param.icm(inf.prob = 0.2, act.rate = 0.50, rec.rate = 0.02)
init <- init.icm(s.num = 500, i.num = 10)
control <- control.icm(type = "SIS", nsteps = 100, nsims = 5, verbose = FALSE)
base <- icm(param1, init, control)
high <- icm(param2, init, control)

plot(list(base, high))

plot(list("Base" = base, "More acts" = high), y = c("i.num", "si.flow"))
```
