# Plot Function for S3 Class "penderiv"

Generate a visualization of penalty functions produced by
[`compute_penalty`](https://shiying-xiao.com/grasps/reference/compute_penalty.md),
or penalty derivatives produced by
[`compute_derivative`](https://shiying-xiao.com/grasps/reference/compute_derivative.md).
The plot automatically summarizes multiple configurations of penalty
type, \\\lambda\\, and \\\gamma\\. Optional zooming is supported through
[`ggforce::facet_zoom()`](https://ggforce.data-imaginist.com/reference/facet_zoom.html)
when the ggforce package is installed.

## Usage

``` r
# S3 method for class 'penderiv'
plot(x, ...)
```

## Arguments

- x:

  An object inheriting from S3 class `"penderiv"`, typically returned by
  [`compute_penalty`](https://shiying-xiao.com/grasps/reference/compute_penalty.md),
  or
  [`compute_derivative`](https://shiying-xiao.com/grasps/reference/compute_derivative.md).

- ...:

  Optional arguments passed to
  [`ggforce::facet_zoom()`](https://ggforce.data-imaginist.com/reference/facet_zoom.html)
  to zoom in on a subset of the data, while keeping the view of the full
  dataset as a separate panel.

## Value

An object of class `ggplot`.

## Examples

``` r
library(grasps)
library(ggplot2)

pen_df <- compute_penalty(
  omega = seq(-4, 4, by = 0.01),
  penalty = c("lasso", "atan", "capped", "exp",
              "lq", "lsp", "mcp", "scad",
              "selo", "sica"),
  lambda = 1
)

penalty_plot <- if (requireNamespace("ggforce", quietly = TRUE)) {
  plot(pen_df, xlim = c(-1, 1), ylim = c(0, 1), zoom.size = 1)
} else {
  plot(pen_df)
}
penalty_plot + guides(color = guide_legend(nrow = 3, byrow = TRUE))


deriv_df <- compute_derivative(
  omega = seq(0, 4, by = 0.01),
  penalty = c("lasso", "atan", "capped", "exp",
              "lq", "lsp", "mcp", "scad",
              "selo", "sica"),
  lambda = 1
)

plot(deriv_df) +
  scale_y_continuous(limits = c(0, 1.5)) +
  guides(color = guide_legend(nrow = 3, byrow = TRUE))
#> Warning: Removed 63 rows containing missing values or values outside the scale range
#> (`geom_line()`).
```
