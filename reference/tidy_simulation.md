# Tidy the output of a dust2 or odin simulation

Convert the array returned by
[`dust2::dust_system_simulate()`](https://mrc-ide.github.io/dust2/reference/dust_system_simulate.html)
(or the state returned by
[`dust2::dust_system_state()`](https://mrc-ide.github.io/dust2/reference/dust_system_state.html)),
or the output of an odin (v1) model's `$run()` method, into a
long-format tibble with one row per variable, time, particle and group.

## Usage

``` r
tidy_simulation(
  y,
  sys,
  times = NULL,
  index_state = NULL,
  vars = NULL,
  dims = NULL,
  labels = NULL
)
```

## Arguments

- y:

  An array returned by
  [`dust2::dust_system_simulate()`](https://mrc-ide.github.io/dust2/reference/dust_system_simulate.html),
  or by
  [`dust2::dust_system_state()`](https://mrc-ide.github.io/dust2/reference/dust_system_state.html)
  if `times` is `NULL`. Or the matrix (or array, with `replicate`)
  returned by an odin (v1) model's `$run()`.

- sys:

  The `dust_system` that produced `y`, or the odin (v1) model (created
  with `generator$new()`) that produced it.

- times:

  The times passed to
  [`dust2::dust_system_simulate()`](https://mrc-ide.github.io/dust2/reference/dust_system_simulate.html).
  Use `NULL` if `y` is a state with no time dimension. For an odin (v1)
  model the times are read from `y` and this can be left out; if given,
  it must match them.

- index_state:

  The `index_state` used to produce `y`, if any. Not used for odin (v1)
  models.

- vars:

  Optional character vector of variables to keep, for example
  `c("I", "incidence")`. Selecting variables before reshaping is much
  cheaper than filtering afterwards.

- dims:

  Optional names for the dimensions of array variables. Either an
  unnamed character vector applied by position to every array variable
  (`c("age", "vax")`), or a named list giving the dimension names of
  each variable (`list(S = c("age", "vax"), R = "age")`). Dimensions
  that are not named produce columns `index1`, `index2`, and so on.

- labels:

  Optional named list of labels for dimensions, for example
  `list(age = c("child", "adult"))`. Labelled dimensions become factors.
  Use the name `group` to label parameter groups.

## Value

A tibble with columns `group` and `particle` (where the system has
them), `time`, `variable` (a factor, with levels in the order the model
stores its state), one column per array dimension (`NA` for variables
without that dimension) and `value`.

## Details

A dust2 array on its own does not say whether its middle dimensions are
particles or parameter groups, nor what its times were, so the system
that produced it and the times are needed too.

Output from an odin (v1) model already carries its times and the names
of its variables, so `times` can be left out. Variables created with
`output()` are included alongside the state, and the replicates of a
discrete-time model run with `replicate` become particles.

## Examples

``` r
if (FALSE) { # requireNamespace("odin2", quietly = TRUE) && interactive()
sir <- odin2::odin({
  deriv(S) <- -beta * S * I / N
  deriv(I) <- beta * S * I / N - gamma * I
  initial(S) <- N - 1
  initial(I) <- 1
  N <- parameter(1000)
  beta <- parameter(0.4)
  gamma <- parameter(0.1)
})
sys <- dust2::dust_system_create(sir, list())
dust2::dust_system_set_state_initial(sys)
t <- seq(0, 100)
y <- dust2::dust_system_simulate(sys, t)
tidy_simulation(y, sys, t)
}
if (FALSE) { # requireNamespace("odin", quietly = TRUE) && interactive()
# The same model written for odin (v1)
gen <- odin::odin({
  deriv(S) <- -beta * S * I / N
  deriv(I) <- beta * S * I / N - gamma * I
  initial(S) <- N - 1
  initial(I) <- 1
  N <- user(1000)
  beta <- user(0.4)
  gamma <- user(0.1)
})
mod <- gen$new()
tidy_simulation(mod$run(0:100), mod)
}
```
