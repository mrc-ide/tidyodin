#' Tidy the output of a dust2 or odin simulation
#'
#' Convert the array returned by [dust2::dust_system_simulate()] (or the
#' state returned by [dust2::dust_system_state()]), or the output of an
#' odin (v1) model's `$run()` method, into a long-format tibble with one
#' row per variable, time, particle and group.
#'
#' A dust2 array on its own does not say whether its middle dimensions
#' are particles or parameter groups, nor what its times were, so the
#' system that produced it and the times are needed too.
#'
#' Output from an odin (v1) model already carries its times and the
#' names of its variables, so `times` can be left out. Variables created
#' with `output()` are included alongside the state, and the replicates
#' of a discrete-time model run with `replicate` become particles.
#'
#' @param y An array returned by [dust2::dust_system_simulate()], or by
#'   [dust2::dust_system_state()] if `times` is `NULL`. Or the matrix (or
#'   array, with `replicate`) returned by an odin (v1) model's `$run()`.
#'
#' @param sys The `dust_system` that produced `y`, or the odin (v1)
#'   model (created with `generator$new()`) that produced it.
#'
#' @param times The times passed to [dust2::dust_system_simulate()].
#'   Use `NULL` if `y` is a state with no time dimension. For an odin
#'   (v1) model the times are read from `y` and this can be left out;
#'   if given, it must match them.
#'
#' @param index_state The `index_state` used to produce `y`, if any.
#'   Not used for odin (v1) models.
#'
#' @param vars Optional character vector of variables to keep, for
#'   example `c("I", "incidence")`. Selecting variables before reshaping
#'   is much cheaper than filtering afterwards.
#'
#' @param dims Optional names for the dimensions of array variables.
#'   Either an unnamed character vector applied by position to every
#'   array variable (`c("age", "vax")`), or a named list giving the
#'   dimension names of each variable
#'   (`list(S = c("age", "vax"), R = "age")`). Dimensions that are not
#'   named produce columns `index1`, `index2`, and so on.
#'
#' @param labels Optional named list of labels for dimensions, for
#'   example `list(age = c("child", "adult"))`. Labelled dimensions
#'   become factors. Use the name `group` to label parameter groups.
#'
#' @return A tibble with columns `group` and `particle` (where the
#'   system has them), `time`, `variable` (a factor, with levels in the
#'   order the model stores its state), one column per array
#'   dimension (`NA` for variables without that dimension) and `value`.
#'
#' @export
#' @examplesIf requireNamespace("odin2", quietly = TRUE) && interactive()
#' sir <- odin2::odin({
#'   deriv(S) <- -beta * S * I / N
#'   deriv(I) <- beta * S * I / N - gamma * I
#'   initial(S) <- N - 1
#'   initial(I) <- 1
#'   N <- parameter(1000)
#'   beta <- parameter(0.4)
#'   gamma <- parameter(0.1)
#' })
#' sys <- dust2::dust_system_create(sir, list())
#' dust2::dust_system_set_state_initial(sys)
#' t <- seq(0, 100)
#' y <- dust2::dust_system_simulate(sys, t)
#' tidy_simulation(y, sys, t)
#'
#' @examplesIf requireNamespace("odin", quietly = TRUE) && interactive()
#' # The same model written for odin (v1)
#' gen <- odin::odin({
#'   deriv(S) <- -beta * S * I / N
#'   deriv(I) <- beta * S * I / N - gamma * I
#'   initial(S) <- N - 1
#'   initial(I) <- 1
#'   N <- user(1000)
#'   beta <- user(0.4)
#'   gamma <- user(0.1)
#' })
#' mod <- gen$new()
#' tidy_simulation(mod$run(0:100), mod)
tidy_simulation <- function(y, sys, times = NULL, index_state = NULL,
                            vars = NULL, dims = NULL, labels = NULL) {
  if (is_odin1_model(sys)) {
    return(tidy_odin1_simulation(y, times, vars, dims, labels))
  }
  if (!inherits(sys, "dust_system")) {
    cli::cli_abort(
      "{.arg sys} must be a {.cls dust_system} or an odin model")
  }
  names <- sys$packer_state$names()
  if (!is.null(index_state)) {
    names <- names[index_state]
  }
  trailing <- list()
  if (sys$preserve_particle_dimension) {
    trailing$particle <- seq_len(sys$n_particles)
  }
  if (sys$preserve_group_dimension) {
    trailing$group <- seq_len(sys$n_groups)
  }
  if (!is.null(times)) {
    trailing$time <- times
  }
  melt_state(y, names, trailing, vars = vars, dims = dims, labels = labels)
}


#' Tidy the trajectories from a particle filter
#'
#' Convert the trajectories held by a filter or unfilter after
#' [dust2::dust_likelihood_run()] into a long-format tibble. Times and
#' group names are read from the filter.
#'
#' @param obj A `dust_likelihood` object, created by
#'   [dust2::dust_filter_create()] or [dust2::dust_unfilter_create()],
#'   that has been run with `save_trajectories = TRUE`.
#'
#' @param select_random_particle Logical, passed to
#'   [dust2::dust_likelihood_last_trajectories()]: return a single
#'   randomly selected particle rather than all of them.
#'
#' @param index_state The `index_state` passed to
#'   [dust2::dust_likelihood_run()], if any.
#'
#' @inheritParams tidy_simulation
#'
#' @return A tibble with columns `group` and `particle` (where present),
#'   `time`, `variable`, one column per array dimension and `value`.
#'   Times are the times of the data.
#'
#' @export
tidy_filter <- function(obj, select_random_particle = FALSE,
                        index_state = NULL, vars = NULL, dims = NULL,
                        labels = NULL) {
  if (!inherits(obj, "dust_likelihood")) {
    cli::cli_abort("{.arg obj} must be a {.cls dust_likelihood}")
  }
  names <- likelihood_state_names(obj)
  y <- dust2::dust_likelihood_last_trajectories(
    obj, select_random_particle = select_random_particle)
  if (!is.null(index_state)) {
    names <- names[index_state]
  }
  trailing <- likelihood_trailing(
    obj, particle = !(select_random_particle && inherits(obj, "dust_filter")))
  trailing$time <- obj$inputs$time
  melt_state(y, names, trailing, vars = vars, dims = dims, labels = labels)
}


likelihood_state_names <- function(obj, call = rlang::caller_env()) {
  packer <- obj$packer_state
  if (is.null(packer)) {
    cli::cli_abort(
      c("The filter has not been run yet, so its state is not known",
        i = paste("A newly created filter learns the names of its state",
                  "variables the first time it is run"),
        i = paste("Run it once with {.fn dust2::dust_likelihood_run},",
                  "using any valid parameters, then try again")),
      call = call)
  }
  packer$names()
}


## The particle and group dimensions of trajectories from a likelihood
likelihood_trailing <- function(obj, particle = TRUE) {
  trailing <- list()
  if (particle && isTRUE(obj$preserve_particle_dimension)) {
    trailing$particle <- seq_len(obj$n_particles)
  }
  if (isTRUE(obj$preserve_group_dimension)) {
    trailing$group <- obj$groups %||% seq_len(obj$n_groups)
  }
  trailing
}
