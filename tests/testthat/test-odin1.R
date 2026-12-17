test_that("tidy an odin (v1) ODE simulation", {
  mod <- model1("ode")$new()
  t <- seq(0, 20, by = 2)
  y <- mod$run(t)
  res <- tidy_simulation(y, mod)

  expect_named(res, c("time", "variable", "value"))
  expect_equal(levels(res$variable), c("S", "I"))
  expect_equal(res$time[res$variable == "I"], t)
  expect_equal(res$value[res$variable == "I"], unname(y[, "I"]))
  expect_equal(tidy_simulation(y, mod, t), res)

  ## The same model in odin2 gives the same tidy output
  sys <- dust2::dust_system_create(model("ode"), list())
  dust2::dust_system_set_state_initial(sys)
  expect_equal(res, tidy_simulation(dust2::dust_system_simulate(sys, t),
                                    sys, t),
               tolerance = 1e-5)
})


test_that("array and output variables from odin (v1)", {
  mod <- model1("age")$new()
  y <- mod$run(0:5)
  res <- tidy_simulation(y, mod, dims = c("age", "vax"),
                         labels = list(age = c("child", "adult")))
  ## Levels follow the model's own order, as in the output columns
  expect_equal(levels(res$variable),
               unique(sub("\\[.*", "", colnames(y)[-1])))
  expect_setequal(levels(res$variable), c("S", "I", "R", "prevalence"))
  expect_named(res, c("time", "variable", "age", "vax", "value"))
  expect_equal(nrow(res), 6 * (6 + 6 + 2 + 1))
  i <- res$variable == "S" & res$age == "adult" & res$vax == 3 & res$time == 5
  expect_equal(res$value[i], unname(y[6, "S[2,3]"]))
  expect_true(all(is.na(res$age[res$variable == "prevalence"])))

  sub <- tidy_simulation(y, mod, vars = "prevalence")
  expect_equal(sub$value, unname(y[, "prevalence"]))
})


test_that("odin (v1) replicates become particles", {
  mod <- model1("sir")$new()
  set.seed(1)
  y <- mod$run(0:10, replicate = 4)
  res <- tidy_simulation(y, mod)
  expect_named(res, c("particle", "time", "variable", "value"))
  expect_equal(nrow(res), 4 * 11 * 3)
  i <- res$particle == 3 & res$variable == "R"
  expect_equal(res$value[i], unname(y[, "R", 3]))
})


test_that("odin (v1) output is checked", {
  mod <- model1("ode")$new()
  y <- mod$run(0:3)
  expect_error(tidy_simulation(y, mod, 1:4), "does not match the times")
  expect_error(tidy_simulation(unname(y), mod), "expected the output")
  expect_error(tidy_simulation(y[, -1], mod), "expected the output")
  expect_error(tidy_simulation(y, NULL), "or an odin model")
})


test_that("run an odin (v1) model over parameter sets", {
  gen <- model1("ode")
  t <- seq(0, 20, by = 2)
  grid <- data.frame(beta = c(0.2, 0.4, 0.8))
  res <- run_parameter_sets(gen, grid, t, fixed = list(gamma = 0.3))

  expect_s3_class(res, "monty_samples")
  expect_equal(dim(res$pars), c(1, 3, 1))
  expect_equal(dim(res$observations$trajectories), c(2, 11, 3, 1))
  expect_equal(dim(res$observations$state), c(2, 3, 1))

  y <- gen$new(user = list(beta = 0.8, gamma = 0.3))$run(t)
  expect_equal(res$observations$trajectories[, , 3, 1],
               t(unname(y[, -1])))
  expect_equal(res$observations$state[, 3, 1], unname(y[11, -1]))

  tidy <- tidy_trajectories(res)
  expect_named(tidy, c("chain", "iteration", "sample", "time", "variable",
                       "value"))
  expect_equal(tidy$value[tidy$variable == "I" & tidy$sample == 3],
               unname(y[, "I"]))

  ## The same runs in odin2 agree
  res2 <- run_parameter_sets(model("ode"), grid, t,
                             fixed = list(gamma = 0.3))
  expect_equal(res$observations, res2$observations, tolerance = 1e-5)
})


test_that("odin (v1) runs keep output variables out of the state", {
  gen <- model1("age")
  t <- 0:10
  res <- run_parameter_sets(gen, data.frame(beta = c(0.2, 0.5)), t)
  meta <- attr(res, "tidyodin")
  expect_equal(length(meta$names_trajectories), 15)
  expect_equal(length(meta$names_state), 14)
  expect_false("prevalence" %in% meta$names_state)

  res <- run_parameter_sets(gen, data.frame(beta = c(0.2, 0.5)), t,
                            save_trajectories = c("R", "prevalence"))
  expect_equal(attr(res, "tidyodin")$names_trajectories,
               c("R[1]", "R[2]", "prevalence"))
  tidy <- tidy_trajectories(res, dims = "age")
  expect_equal(levels(tidy$variable), c("R", "prevalence"))
  expect_error(
    run_parameter_sets(gen, data.frame(beta = 0.2), t,
                       save_trajectories = "Z"),
    "Unknown variable")
  expect_error(
    run_parameter_sets(gen, data.frame(n_age = c(2, 3)), t),
    "same state")
})


test_that("odin (v1) run options", {
  gen <- model1("ode")
  grid <- data.frame(beta = c(0.2, 0.4))

  ## Starting before the first time saved
  res <- run_parameter_sets(gen, grid, 5:10)
  y <- gen$new(user = list(beta = 0.4))$run(0:10)
  expect_equal(res$observations$trajectories[, , 2, 1],
               t(unname(y[6:11, -1])), tolerance = 1e-5)
  res <- run_parameter_sets(gen, grid, 5:10, time_start = 5)
  expect_equal(res$observations$trajectories[1, 1, , 1], c(999, 999))

  ## Arguments for $run()
  res1 <- run_parameter_sets(gen, grid, 0:10,
                             ode_control = list(method = "ode45"))
  expect_equal(res1$observations$trajectories[, 11, 2, 1],
               unname(y[11, -1]), tolerance = 1e-5)

  expect_error(run_parameter_sets(gen, grid, 0:10, ode_control = 1),
               "must be a list")
  expect_error(run_parameter_sets(gen, grid, 0:10, dt = 0.5),
               "can't be used")
  expect_error(run_parameter_sets(gen, grid, 0:10, deterministic = TRUE),
               "can't be used")
  expect_error(run_parameter_sets(gen, grid, 0:10, n_particles = 2),
               "discrete-time")
  expect_error(run_parameter_sets(gen, grid, 0:10, time_start = 5),
               "no earlier than")
  expect_error(run_parameter_sets(gen, grid, c(2, 1)),
               "increasing")
})


test_that("stochastic odin (v1) models with several particles", {
  gen <- model1("sir")
  grid <- data.frame(beta = c(0.2, 0.4, 0.8))
  res <- run_parameter_sets(gen, grid, 0:10, n_particles = 5, seed = 1)
  expect_equal(dim(res$observations$trajectories), c(3, 5, 11, 3, 1))
  expect_equal(dim(res$observations$state), c(3, 5, 3, 1))
  expect_equal(
    run_parameter_sets(gen, grid, 0:10, n_particles = 5, seed = 1),
    res)

  set.seed(1)
  y <- gen$new(user = list(beta = 0.2))$run(0:10, replicate = 5)
  expect_equal(res$observations$trajectories[, , , 1, 1],
               aperm(unname(y[, -1, ]), c(2, 3, 1)))

  tidy <- tidy_trajectories(res)
  expect_named(tidy, c("chain", "iteration", "sample", "particle", "time",
                       "variable", "value"))
  ## Summarised over samples and particles
  expect_equal(nrow(summarise_trajectories(tidy)), 3 * 11)
})


test_that("continue an odin (v1) run", {
  gen <- model1("ode")
  grid <- data.frame(beta = c(0.2, 0.4))
  full <- run_parameter_sets(gen, grid, 0:20)
  first <- run_parameter_sets(gen, grid, 0:10)
  rest <- continue_parameter_sets(first, 11:20)
  expect_equal(rest$observations$trajectories,
               full$observations$trajectories[, 12:21, , , drop = FALSE],
               tolerance = 1e-5)
  expect_equal(attr(rest, "tidyodin")$times, 11:20)

  ## From an explicit state, with new parameters
  state <- matrix(c(500, 500, 900, 100), 2)
  from <- continue_parameter_sets(first, 11:12, state = state, time = 10,
                                  pars = data.frame(beta = c(0, 0)))
  expect_equal(from$observations$trajectories[2, , 1, 1],
               500 * exp(-0.1 * 1:2), tolerance = 1e-5)
})


test_that("continue a stochastic odin (v1) run with its particles", {
  gen <- model1("sir")
  grid <- data.frame(beta = c(0.2, 0.8))
  first <- run_parameter_sets(gen, grid, 0:10, n_particles = 3, seed = 1)
  rest <- continue_parameter_sets(first, 11:20, seed = 2)
  expect_equal(dim(rest$observations$trajectories), c(3, 3, 10, 2, 1))
  ## Each particle continues from its own state, so the population of
  ## each is kept
  n_first <- apply(first$observations$state, c(2, 3), sum)
  n_rest <- apply(rest$observations$state, c(2, 3), sum)
  expect_equal(n_rest, n_first)
  expect_equal(n_rest, matrix(1000, 3, 2))
})
