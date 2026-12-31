# Running many parameter sets

`dust2` runs a system that has already been created, for one set of
parameters or one per group. Running a model for many parameter sets,
such as a grid of values or the draws from a fit, takes some
bookkeeping: build each parameter list, create a system with a group per
set, set its state, and keep each trajectory with the parameters that
produced it.

[`run_parameter_sets()`](https://mrc-ide.github.io/tidyodin/reference/run_parameter_sets.md)
and
[`continue_parameter_sets()`](https://mrc-ide.github.io/tidyodin/reference/continue_parameter_sets.md)
do that, and return an object with the same structure as the output of
[`monty_sample()`](https://mrc-ide.github.io/monty/reference/monty_sample.html).
The same tidy functions therefore work on a sensitivity analysis, a fit
and a projection.

``` r

library(tidyodin)
library(odin2)
library(dust2)
library(monty)
library(ggplot2)
library(MetBrewer)
theme_set(theme_bw())
```

## Sensitivity analysis

### A deterministic model

An SIR model written as a set of ODEs:

``` r

sir_ode <- odin({
  deriv(S) <- -beta * S * I / N
  deriv(I) <- beta * S * I / N - gamma * I
  deriv(R) <- gamma * I
  initial(S) <- N - I0
  initial(I) <- I0
  initial(R) <- 0
  N <- parameter(1000)
  I0 <- parameter(10)
  beta <- parameter(0.4)
  gamma <- parameter(0.1)
}, quiet = TRUE)
```

To see how the epidemic depends on `beta`, give the values to try as a
data frame, with one row per parameter set and one column per parameter
that varies. Parameters that stay the same in every run go in `fixed`:

``` r

pars <- data.frame(beta = seq(0.15, 0.5, by = 0.05))
res <- run_parameter_sets(sir_ode, pars, times = 0:100,
                          fixed = list(gamma = 0.1))
res
#> 
#> ── <monty_samples: 1 parameter x 8 samples x 1 chain> ──────────────────────────
#> ℹ Parameters: 'beta'
#> ℹ Conversion to other types is possible:
#> → ! posterior::as_draws_array() [package installed, but not loaded]
#> → ! posterior::as_draws_df() [package installed, but not loaded]
#> → ✖ coda::as.mcmc.list() [package missing]
#> ℹ These samples have associated observations
#> ℹ See `?monty_sample()` and `vignette("samples")` for more information
```

The result looks like a set of samples from `monty`, with each parameter
set as one sample.
[`tidy_trajectories()`](https://mrc-ide.github.io/tidyodin/reference/tidy_trajectories.md)
and
[`tidy_pars()`](https://mrc-ide.github.io/tidyodin/reference/tidy_pars.md)
both identify the parameter set in `sample`, so the two can be joined to
label each trajectory with its value of `beta`:

``` r

beta <- dplyr::select(tidy_pars(res), sample, beta = value)
traj <- dplyr::left_join(tidy_trajectories(res), beta, by = "sample")
traj
#> # A tibble: 2,424 × 7
#>    chain iteration sample  time variable  value  beta
#>    <int>     <int>  <int> <int> <fct>     <dbl> <dbl>
#>  1     1         1      1     0 S        990     0.15
#>  2     1         1      1     0 I         10     0.15
#>  3     1         1      1     0 R          0     0.15
#>  4     1         1      1     1 S        988.    0.15
#>  5     1         1      1     1 I         10.5   0.15
#>  6     1         1      1     1 R          1.02  0.15
#>  7     1         1      1     2 S        987.    0.15
#>  8     1         1      1     2 I         11.0   0.15
#>  9     1         1      1     2 R          2.10  0.15
#> 10     1         1      1     3 S        985.    0.15
#> # ℹ 2,414 more rows

ggplot(traj, aes(time, value, colour = beta, group = beta)) +
  geom_line() +
  facet_wrap(vars(variable)) +
  scale_colour_met_c("Hokusai2")
```

![](parameter-sets_files/figure-html/unnamed-chunk-4-1.png)

### Sensitivity analysis of two parameters simultaneously

To vary `beta` and `gamma` together, supply each parameter combination
as its own row e.g., using
[`expand.grid()`](https://rdrr.io/r/base/expand.grid.html).

``` r

pars <- expand.grid(beta = c(0.2, 0.3, 0.4, 0.5),
                    gamma = c(0.1, 0.15, 0.2))
nrow(pars)
#> [1] 12
res <- run_parameter_sets(sir_ode, pars, times = 0:100)
```

[`tidy_pars()`](https://mrc-ide.github.io/tidyodin/reference/tidy_pars.md)
has one row per parameter per set. To label each trajectory with both
values, take the parameters in wide form instead, with one column per
parameter.
[`posterior::as_draws_df()`](https://mc-stan.org/posterior/reference/draws_df.html)
does this, and its `.draw` column is the same as `sample`:

``` r

pars_wide <- dplyr::select(as.data.frame(posterior::as_draws_df(res)),
                           sample = .draw, beta, gamma)
traj <- dplyr::left_join(tidy_trajectories(res, vars = "I"), pars_wide,
                         by = "sample")
traj
#> # A tibble: 1,212 × 8
#>    chain iteration sample  time variable value  beta gamma
#>    <int>     <int>  <int> <int> <fct>    <dbl> <dbl> <dbl>
#>  1     1         1      1     0 I         10     0.2   0.1
#>  2     1         1      1     1 I         11.0   0.2   0.1
#>  3     1         1      1     2 I         12.2   0.2   0.1
#>  4     1         1      1     3 I         13.4   0.2   0.1
#>  5     1         1      1     4 I         14.7   0.2   0.1
#>  6     1         1      1     5 I         16.2   0.2   0.1
#>  7     1         1      1     6 I         17.8   0.2   0.1
#>  8     1         1      1     7 I         19.6   0.2   0.1
#>  9     1         1      1     8 I         21.5   0.2   0.1
#> 10     1         1      1     9 I         23.6   0.2   0.1
#> # ℹ 1,202 more rows
```

If there are only a few values of each parameter, colour and faceting
can be used to distinguish the parameter combinations.

``` r

ggplot(traj, aes(time, value, colour = beta, group = beta)) +
  geom_line() +
  facet_wrap(vars(gamma), labeller = label_both) +
  scale_colour_met_c("Hokusai2") +
  labs(y = "I")
```

![](parameter-sets_files/figure-html/unnamed-chunk-7-1.png)

For a finer grid there may be too many trajectories to explicitly plot
while maintaining visual clarity, so we can summarise each run by the
outcome(s) of interest and plot those against both parameters. Here 676
parameter combinations are run together in one system, keeping only `I`
(number currently infected) over a year:

``` r

pars <- expand.grid(beta = seq(0.1, 0.6, by = 0.02),
                    gamma = seq(0.05, 0.3, by = 0.01))
res <- run_parameter_sets(sir_ode, pars, times = 0:365,
                          save_trajectories = "I")

pars_wide <- dplyr::select(as.data.frame(posterior::as_draws_df(res)),
                           sample = .draw, beta, gamma)
outcomes <- dplyr::summarise(tidy_trajectories(res),
                             peak_size = max(value),
                             peak_time = time[which.max(value)],
                             .by = sample)
outcomes <- dplyr::left_join(outcomes, pars_wide, by = "sample")
outcomes
#> # A tibble: 676 × 5
#>    sample peak_size peak_time  beta gamma
#>     <int>     <dbl>     <int> <dbl> <dbl>
#>  1      1      158.        88  0.1   0.05
#>  2      2      223.        69  0.12  0.05
#>  3      3      279.        58  0.14  0.05
#>  4      4      327.        50  0.16  0.05
#>  5      5      369.        43  0.18  0.05
#>  6      6      406.        39  0.2   0.05
#>  7      7      438.        35  0.22  0.05
#>  8      8      467.        32  0.24  0.05
#>  9      9      492.        29  0.26  0.05
#> 10     10      515.        27  0.28  0.05
#> # ℹ 666 more rows
```

The dashed lines join combinations with the same basic reproduction
number, $`R_0 = \beta / \gamma`$. Each is labelled near where it leaves
the grid:

``` r

r0 <- data.frame(R0 = c(1, 2, 4, 8))
r0$beta <- 0.95 * pmin(max(outcomes$beta), max(outcomes$gamma) * r0$R0)
r0$gamma <- r0$beta / r0$R0

r0_lines <- list(
  geom_contour(aes(z = beta / gamma), breaks = r0$R0,
               colour = "white", linetype = "dashed"),
  geom_label(aes(label = paste("R[0] ==", R0)), data = r0, parse = TRUE,
             size = 3))

ggplot(outcomes, aes(beta, gamma)) +
  geom_raster(aes(fill = peak_size)) +
  r0_lines +
  scale_fill_met_c("Hokusai2") +
  labs(fill = "peak I")
```

![](parameter-sets_files/figure-html/unnamed-chunk-9-1.png)

The size of the peak follows the $`R_0`$ contours: it depends on `beta`
and `gamma` only through their ratio.

Where $`R_0 \le 1`$ there is no epidemic: `I` falls from the start, so
its peak is at time 0. Those runs are shown in grey on the day of the
peak:

``` r

outcomes$peak_time[outcomes$peak_time == 0] <- NA

ggplot(outcomes, aes(beta, gamma)) +
  geom_raster(aes(fill = peak_time)) +
  r0_lines +
  scale_fill_met_c("Hokusai3", na.value = "grey60") +
  labs(fill = "day of peak")
```

![](parameter-sets_files/figure-html/unnamed-chunk-10-1.png)

This same method works for a two-parameter sensitivity analysis of a
stochastic model with `n_particles`. Join both parameters to the
trajectories as above and
[`summarise_trajectories()`](https://mrc-ide.github.io/tidyodin/reference/summarise_trajectories.md)
keeps them both as groups, giving a summary per combination.

### A stochastic model

The same model in discrete time with stochastic transitions, also
tracking daily incidence and with a comparison to case data that is used
for fitting below:

``` r

sir <- odin({
  update(S) <- S - n_SI
  update(I) <- I + n_SI - n_IR
  update(R) <- R + n_IR
  update(incidence) <- incidence + n_SI
  p_SI <- 1 - exp(-beta * I / N * dt)
  p_IR <- 1 - exp(-gamma * dt)
  n_SI <- Binomial(S, p_SI)
  n_IR <- Binomial(I, p_IR)
  initial(S) <- N - I0
  initial(I) <- I0
  initial(R) <- 0
  initial(incidence, zero_every = 1) <- 0
  N <- parameter(1000)
  I0 <- parameter(10)
  beta <- parameter(0.4)
  gamma <- parameter(0.1)
  cases <- data()
  cases ~ Poisson(incidence)
}, quiet = TRUE)
```

Each run of a stochastic model is different, so one run per value of
`beta` says little. `n_particles` sets the number of realisations to run
for each parameter set:

``` r

pars <- data.frame(beta = c(0.2, 0.3, 0.5))
res <- run_parameter_sets(sir, pars, times = 0:100,
                          fixed = list(gamma = 0.1), n_particles = 100,
                          dt = 0.25)

beta <- dplyr::select(tidy_pars(res), sample, beta = value)
traj <- dplyr::left_join(tidy_trajectories(res, vars = "I"), beta,
                         by = "sample")
traj
#> # A tibble: 30,300 × 8
#>    chain iteration sample particle  time variable value  beta
#>    <int>     <int>  <int>    <int> <int> <fct>    <dbl> <dbl>
#>  1     1         1      1        1     0 I           10   0.2
#>  2     1         1      1        2     0 I           10   0.2
#>  3     1         1      1        3     0 I           10   0.2
#>  4     1         1      1        4     0 I           10   0.2
#>  5     1         1      1        5     0 I           10   0.2
#>  6     1         1      1        6     0 I           10   0.2
#>  7     1         1      1        7     0 I           10   0.2
#>  8     1         1      1        8     0 I           10   0.2
#>  9     1         1      1        9     0 I           10   0.2
#> 10     1         1      1       10     0 I           10   0.2
#> # ℹ 30,290 more rows
```

There is now a `particle` column, with 100 realisations for each value
of `beta`:

``` r

ggplot(traj, aes(time, value, colour = factor(beta),
                 group = interaction(beta, particle))) +
  geom_line(alpha = 0.15) +
  scale_colour_met_d("Hokusai2") +
  labs(y = "I", colour = "beta") +
  guides(colour = guide_legend(override.aes = list(alpha = 1)))
```

![](parameter-sets_files/figure-html/unnamed-chunk-13-1.png)

[`summarise_trajectories()`](https://mrc-ide.github.io/tidyodin/reference/summarise_trajectories.md)
summarises over particles and draws, keeping any other columns as
groups. Because `beta` has been joined on, the summary is per value of
`beta`:

``` r

ggplot(summarise_trajectories(traj),
       aes(time, fill = factor(beta), colour = factor(beta))) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.3, colour = NA) +
  geom_line(aes(y = median)) +
  scale_colour_met_d("Hokusai2") +
  scale_fill_met_d("Hokusai2") +
  labs(y = "I", fill = "beta", colour = "beta")
```

![](parameter-sets_files/figure-html/unnamed-chunk-14-1.png)

A stochastic model can also be run without the noise, by passing
`deterministic = TRUE`. Random draws are then replaced by their
expectations and there is a single trajectory per parameter set.

## Running from monty output

The draws from a fit are another collection of parameter sets. Fit the
stochastic model to some case data with a particle filter, saving the
trajectories and the final state of each sample:

``` r

data <- data.frame(
  time = 1:20,
  cases = c(4, 8, 5, 12, 13, 19, 29, 34, 39, 42, 51, 44, 49, 38, 41, 33, 27,
            21, 22, 13))
filter <- dust_filter_create(sir, time_start = 0, data = data,
                             n_particles = 100, dt = 0.25)
packer <- monty_packer(c("beta", "gamma"), fixed = list(N = 1000, I0 = 10))
likelihood <- dust_likelihood_monty(filter, packer, save_trajectories = TRUE,
                                    save_state = TRUE)
prior <- monty_dsl({
  beta ~ Exponential(mean = 0.5)
  gamma ~ Exponential(mean = 0.2)
})
vcv <- matrix(c(0.051, 0.040, 0.040, 0.035), 2, 2)
sampler <- monty_sampler_random_walk(vcv)
samples <- monty_sample(likelihood + prior, sampler, 3000,
                        initial = c(0.7, 0.45), n_chains = 3)
#> 🎄 Sampling [▁▁▁] ■                                |   0% ETA:  1m
#> 🌲 Sampling [▃▁▁] ■■■■■                            |  13% ETA: 13s
#> 🎄 Sampling [█▁▁] ■■■■■■■■■■■                      |  35% ETA:  9s
#> 🌲 Sampling [█▆▁] ■■■■■■■■■■■■■■■■■■               |  58% ETA:  6s
#> 🎄 Sampling [██▃] ■■■■■■■■■■■■■■■■■■■■■■■■■        |  80% ETA:  3s
#> ✔ Sampled 9000 steps across 3 chains in 13.5s
#> 
samples <- monty_samples_thin(samples, burnin = 1000, thinning_factor = 5)

fit <- tidy_trajectories(samples, filter, vars = "incidence")
```

``` r

cols <- met.brewer("Demuth", 9)
cols_scenario <- c("fit" = cols[8], "baseline" = cols[7],
                   "projection" =  cols[7],
                  "30% lower transmission" = cols[5])
```

### Continuing a fit

[`continue_parameter_sets()`](https://mrc-ide.github.io/tidyodin/reference/continue_parameter_sets.md)
carries on from the final state and time of a set of samples, with each
sample continuing from its own state using its own parameters. The
model, its time step and the time of the last data point are taken from
the filter, and the packer says how to turn each sample into parameters
for the model. This needs the final state, so the likelihood must have
been created with `save_state = TRUE`.

Here each posterior sample is projected forward 20 days:

``` r

projection <- continue_parameter_sets(samples, times = 20:40, obj = filter,
                                      packer = packer)

both <- dplyr::bind_rows(
  fit = fit,
  projection = tidy_trajectories(projection, vars = "incidence"),
  .id = "period")

ggplot(both, aes(time, value)) +
  geom_line(aes(group = interaction(sample, period), colour = period),
            alpha = 0.03) +
  geom_point(aes(y = cases), data = data) +
  scale_colour_manual(values = cols_scenario) +
  labs(y = "incidence") +
  guides(colour = guide_legend(override.aes = list(alpha = 1)))
```

![](parameter-sets_files/figure-html/unnamed-chunk-17-1.png)

The result can itself be continued, and `n_particles` runs several
realisations forward from each sample’s state.

### Counterfactuals

A counterfactual reruns the model with some parameters changed. Convert
the samples to a data frame with one row per sample, and change the
parameters there:

``` r

pars <- posterior::as_draws_df(samples)
pars
#> # A draws_df: 400 iterations, 3 chains, and 2 variables
#>    beta gamma
#> 1  0.69  0.57
#> 2  1.15  0.88
#> 3  0.83  0.50
#> 4  0.83  0.50
#> 5  0.83  0.50
#> 6  0.67  0.40
#> 7  0.86  0.58
#> 8  0.59  0.38
#> 9  0.54  0.32
#> 10 0.80  0.50
#> # ... with 1190 more draws
#> # ... hidden reserved variables {'.chain', '.iteration', '.draw'}

pars_reduced <- pars
pars_reduced$beta <- pars$beta * 0.7
```

Then run both sets from the start. Passing the filter in place of the
model means the time step and start time match the fit:

``` r

baseline <- run_parameter_sets(filter, pars, times = 0:40, packer = packer)
reduced <- run_parameter_sets(filter, pars_reduced, times = 0:40,
                              packer = packer)
```

The baseline is rerun rather than taken from the fit so that the
comparison is like for like: trajectories saved during a fit have been
filtered towards the data, whereas these are both free simulations.

``` r

scenarios <- dplyr::bind_rows(
  baseline = tidy_trajectories(baseline, vars = "incidence"),
  "30% lower transmission" = tidy_trajectories(reduced, vars = "incidence"),
  .id = "scenario")
scenarios$scenario <- factor(scenarios$scenario, unique(scenarios$scenario))

ggplot(summarise_trajectories(scenarios), aes(time, fill = scenario)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.3) +
  geom_line(aes(y = median, colour = scenario)) +
  scale_fill_manual(values = cols_scenario, aesthetics = c("fill", "colour")) +
  labs(y = "incidence")
```

![](parameter-sets_files/figure-html/unnamed-chunk-20-1.png)

The same changed parameters can be used from the end of the fit instead,
for an intervention that starts on day 20. Each sample still continues
from its own fitted state:

``` r

intervention <- continue_parameter_sets(samples, times = 20:40, obj = filter,
                                        packer = packer, pars = pars_reduced)

future <- dplyr::bind_rows(
  fit = fit,
  baseline = tidy_trajectories(projection, vars = "incidence"),
  "30% lower transmission" = tidy_trajectories(intervention,
                                                vars = "incidence"),
  .id = "scenario")
future$scenario <- factor(future$scenario, unique(future$scenario))

ggplot(summarise_trajectories(future), aes(time, fill = scenario)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.3) +
  geom_line(aes(y = median, colour = scenario)) +
  geom_point(aes(time, cases), data = data, inherit.aes = FALSE) +
  scale_fill_manual(values = cols_scenario, aesthetics = c("fill", "colour")) +
  labs(y = "incidence")
```

![](parameter-sets_files/figure-html/unnamed-chunk-21-1.png)

Parameters that are fixed in the packer, such as `N` here, can be
changed for a counterfactual with the `fixed` argument of either
function.
