# Tidy output from odin2, dust2 and monty

`dust2` returns model output as arrays, with state on the first
dimension and time on the last, and `monty` stores samples and
trajectories the same way. This package turns those arrays into
long-format tibbles, with one row per value, that can go straight into
`ggplot2`.

``` r

library(tidyodin)
library(odin2)
library(dust2)
library(monty)
library(ggplot2)
library(MetBrewer)
theme_set(theme_bw())
```

## A simulation

A stochastic SIR model that also tracks daily incidence, and can be
compared to case data:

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

Run 30 particles and tidy the result.
[`tidy_simulation()`](https://mrc-ide.github.io/tidyodin/reference/tidy_simulation.md)
needs the system and the times as well as the output, because the array
does not record either:

``` r

sys <- dust_system_create(sir, list(), n_particles = 30, dt = 0.25)
dust_system_set_state_initial(sys)
t <- 0:60
y <- dust_system_simulate(sys, t)
dim(y)
#> [1]  4 30 61

sim <- tidy_simulation(y, sys, t)
sim
#> # A tibble: 7,320 × 4
#>    particle  time variable  value
#>       <int> <int> <fct>     <dbl>
#>  1        1     0 S           990
#>  2        1     0 I            10
#>  3        1     0 R             0
#>  4        1     0 incidence     0
#>  5        2     0 S           990
#>  6        2     0 I            10
#>  7        2     0 R             0
#>  8        2     0 incidence     0
#>  9        3     0 S           990
#> 10        3     0 I            10
#> # ℹ 7,310 more rows
```

``` r

nms_variable <- unique(sim$variable)
cols_variable <- met.brewer("Demuth", length(nms_variable))
names(cols_variable) <- nms_variable

ggplot(sim, aes(time, value, group = particle)) +
  geom_line(aes(colour = variable), alpha = 0.3) +
  scale_colour_manual(values = cols_variable) +
  facet_wrap(vars(variable), scales = "free_y")
```

![](tidyodin_files/figure-html/unnamed-chunk-4-1.png)

[`summarise_trajectories()`](https://mrc-ide.github.io/tidyodin/reference/summarise_trajectories.md)
collapses over particles (and draws and chains, where present) for a
ribbon plot:

``` r

ggplot(summarise_trajectories(sim), aes(time)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = variable), alpha = 0.3) +
  geom_line(aes(y = median, colour = variable)) +
  scale_fill_manual(values = cols_variable, aesthetics = c("fill", "colour")) +
  facet_wrap(vars(variable), scales = "free_y")
```

![](tidyodin_files/figure-html/unnamed-chunk-5-1.png)

## Array variables

Variables with dimensions get one index column per dimension. `dims`
names those columns and `labels` turns an index into a labelled factor:

``` r

sir_age <- odin({
  update(S[]) <- S[i] - n_SI[i]
  update(I[]) <- I[i] + n_SI[i] - n_IR[i]
  update(R[]) <- R[i] + n_IR[i]
  p_SI <- 1 - exp(-beta * sum(I) / sum(N) * dt)
  p_IR <- 1 - exp(-gamma * dt)
  n_SI[] <- Binomial(S[i], p_SI)
  n_IR[] <- Binomial(I[i], p_IR)
  initial(S[]) <- N[i] - 5
  initial(I[]) <- 5
  initial(R[]) <- 0
  N <- parameter()
  beta <- parameter(0.4)
  gamma <- parameter(0.1)
  n_age <- parameter(2)
  dim(S, I, R, n_SI, n_IR, N) <- n_age
}, quiet = TRUE)

sys <- dust_system_create(sir_age, list(N = c(300, 700)), n_particles = 10)
dust_system_set_state_initial(sys)
y <- dust_system_simulate(sys, t)

sim_age <- tidy_simulation(y, sys, t, dims = "age",
                           labels = list(age = c("children", "adults")))
sim_age
#> # A tibble: 3,660 × 5
#>    particle  time variable age      value
#>       <int> <int> <fct>    <fct>    <dbl>
#>  1        1     0 S        children   295
#>  2        1     0 S        adults     695
#>  3        1     0 I        children     5
#>  4        1     0 I        adults       5
#>  5        1     0 R        children     0
#>  6        1     0 R        adults       0
#>  7        2     0 S        children   295
#>  8        2     0 S        adults     695
#>  9        2     0 I        children     5
#> 10        2     0 I        adults       5
#> # ℹ 3,650 more rows

ggplot(sim_age, aes(time, value, colour = age,
                    group = interaction(age, particle))) +
  geom_line(alpha = 0.4) +
  facet_wrap(vars(variable)) +
  scale_colour_met_d("Kandinsky")
```

![](tidyodin_files/figure-html/unnamed-chunk-6-1.png)

## A fit

Fit the SIR model to some case data with a particle filter, saving the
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
```

In this model `beta` and `gamma` are strongly correlated in the
posterior, so the random walk proposal is given a matching covariance
(taken from a short pilot run) to help the chains mix:

``` r

vcv <- matrix(c(0.051, 0.040, 0.040, 0.035), 2, 2)
sampler <- monty_sampler_random_walk(vcv)
samples <- monty_sample(likelihood + prior, sampler, 3000,
                        initial = c(0.7, 0.45), n_chains = 3)
#> 🎄 Sampling [▁▁▁] ■                                |   0% ETA:  1m
#> 🌲 Sampling [▃▁▁] ■■■■■                            |  12% ETA:  8s
#> 🎄 Sampling [█▃▁] ■■■■■■■■■■■■■■                   |  45% ETA:  5s
#> 🌲 Sampling [██▃] ■■■■■■■■■■■■■■■■■■■■■■■■         |  78% ETA:  2s
#> ✔ Sampled 9000 steps across 3 chains in 9s
#> 
samples <- monty_samples_thin(samples, burnin = 1000, thinning_factor = 5)
```

Parameters, with chain and iteration recorded for trace plots:

``` r

pars <- tidy_pars(samples)
pars
#> # A tibble: 2,400 × 5
#>    chain iteration sample parameter value
#>    <int>     <int>  <int> <fct>     <dbl>
#>  1     1         1      1 beta      0.675
#>  2     1         1      1 gamma     0.441
#>  3     1         2      2 beta      0.675
#>  4     1         2      2 gamma     0.441
#>  5     1         3      3 beta      1.08 
#>  6     1         3      3 gamma     0.818
#>  7     1         4      4 beta      0.558
#>  8     1         4      4 gamma     0.348
#>  9     1         5      5 beta      0.558
#> 10     1         5      5 gamma     0.348
#> # ℹ 2,390 more rows

ggplot(pars, aes(iteration, value, colour = factor(chain))) +
  geom_line(alpha = 0.5) +
  facet_wrap(vars(parameter), scales = "free_y") +
  scale_colour_met_d("Egypt") +
  labs(colour = "chain")
```

![](tidyodin_files/figure-html/unnamed-chunk-9-1.png)

The fitted trajectories need the filter too, as the samples do not
record the names of the state variables or the times:

``` r

fit <- tidy_trajectories(samples, filter, vars = "incidence")
fit
#> # A tibble: 24,000 × 6
#>    chain iteration sample  time variable  value
#>    <int>     <int>  <int> <int> <fct>     <dbl>
#>  1     1         1      1     1 incidence     8
#>  2     1         1      1     2 incidence     7
#>  3     1         1      1     3 incidence     7
#>  4     1         1      1     4 incidence    13
#>  5     1         1      1     5 incidence    13
#>  6     1         1      1     6 incidence    19
#>  7     1         1      1     7 incidence    31
#>  8     1         1      1     8 incidence    40
#>  9     1         1      1     9 incidence    40
#> 10     1         1      1    10 incidence    37
#> # ℹ 23,990 more rows

ggplot(fit, aes(time, value)) +
  geom_line(aes(group = sample), alpha = 0.03,
            colour = cols_variable["incidence"]) +
  geom_point(aes(y = cases), data = data) +
  labs(y = "incidence")
```

![](tidyodin_files/figure-html/unnamed-chunk-10-1.png)

## Models written for odin (v1)

Models written for the original `odin` package work too. Their output
already records the times and the variable names, so
[`tidy_simulation()`](https://mrc-ide.github.io/tidyodin/reference/tidy_simulation.md)
needs only the output and the model. Variables made with `output()` are
included alongside the state.

``` r

sir_v1 <- odin::odin({
  deriv(S) <- -beta * S * I / N
  deriv(I) <- beta * S * I / N - gamma * I
  deriv(R) <- gamma * I
  initial(S) <- N - 1
  initial(I) <- 1
  initial(R) <- 0
  output(prevalence) <- I / N
  N <- user(1000)
  beta <- user(0.4)
  gamma <- user(0.1)
}, verbose = FALSE)

mod <- sir_v1$new()
tidy_simulation(mod$run(0:60), mod)
#> # A tibble: 244 × 3
#>     time variable       value
#>    <dbl> <fct>          <dbl>
#>  1     0 S          999      
#>  2     0 I            1      
#>  3     0 R            0      
#>  4     0 prevalence   0.001  
#>  5     1 S          999.     
#>  6     1 I            1.35   
#>  7     1 R            0.117  
#>  8     1 prevalence   0.00135
#>  9     2 S          998.     
#> 10     2 I            1.82   
#> # ℹ 234 more rows
```

[`run_parameter_sets()`](https://mrc-ide.github.io/tidyodin/reference/run_parameter_sets.md)
and
[`continue_parameter_sets()`](https://mrc-ide.github.io/tidyodin/reference/continue_parameter_sets.md)
take an odin (v1) generator in place of an odin2 one, and return the
same structure, so everything in
[`vignette("parameter-sets")`](https://mrc-ide.github.io/tidyodin/articles/parameter-sets.md)
applies. For a discrete-time odin (v1) model, `n_particles` runs
replicates.

``` r

scenarios <- run_parameter_sets(sir_v1, data.frame(beta = c(0.2, 0.3, 0.4)),
                                0:60)
beta <- dplyr::select(tidy_pars(scenarios), sample, beta = value)
traj <- dplyr::left_join(tidy_trajectories(scenarios, vars = "prevalence"),
                         beta, by = "sample")
ggplot(traj, aes(time, value, colour = factor(beta))) +
  geom_line() +
  scale_colour_met_d("Hokusai2") +
  labs(y = "Prevalence", colour = "beta")
```

![](tidyodin_files/figure-html/odin1-sets-1.png)

## Next steps

[`vignette("parameter-sets")`](https://mrc-ide.github.io/tidyodin/articles/parameter-sets.md)
shows how to run a model over many parameter sets, for sensitivity
analyses, projections from a fit and counterfactuals, with output in
this same format.
