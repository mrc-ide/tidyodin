## Support for models written with the original odin package (odin v1).
##
## odin v1 returns a matrix with one row per time and one column per
## variable, the first column holding the time ("t" for ODE models, "step"
## for discrete-time models). Variables come first, in the model's order,
## followed by any output() variables. Discrete-time models run with
## `replicate` return an array of time x variable x replicate.
##
## Everything here converts that layout into the one dust2 uses (state
## first, then particle, then time), so the rest of the package needs no
## changes.

is_odin1_model <- function(x) {
  inherits(x, "odin_model")
}


is_odin1_generator <- function(x) {
  inherits(x, "odin_generator")
}


## Split odin v1 output into its times, the names of the columns that
## are not time, and an array of variable x time x replicate.
odin1_output <- function(y, call = rlang::caller_env()) {
  d <- dim(y)
  nms <- dimnames(y)[[2]]
  if (!is.numeric(y) || !(length(d) %in% c(2, 3)) || is.null(nms) ||
        !(nms[[1]] %in% c("t", "step"))) {
    cli::cli_abort(
      c(paste("Can't tidy {.arg y}: expected the output of an odin model's",
              "{.code $run()}"),
        i = paste("This is a matrix (or, with {.arg replicate}, an array)",
                  "whose first column is {.val t} or {.val step}"),
        i = "Run the model with {.code use_names = TRUE}, the default"),
      call = call)
  }
  n_rep <- if (length(d) == 3) d[[3]] else 1L
  y <- array(y, c(d[[1]], d[[2]], n_rep))
  list(times = y[, 1, 1],
       names = nms[-1],
       x = aperm(y[, -1, , drop = FALSE], c(2, 1, 3)),
       n_replicates = if (length(d) == 3) n_rep else NULL)
}


tidy_odin1_simulation <- function(y, times, vars, dims, labels,
                                  call = rlang::caller_env()) {
  out <- odin1_output(y, call)
  if (!is.null(times) && !isTRUE(all.equal(as.numeric(times), out$times,
                                           check.attributes = FALSE))) {
    cli::cli_abort(
      c("{.arg times} does not match the times in {.arg y}",
        i = paste("For odin models the times are read from {.arg y}, so",
                  "{.arg times} can be left out")),
      call = call)
  }
  trailing <- list(time = out$times)
  if (is.null(out$n_replicates)) {
    dim(out$x) <- dim(out$x)[1:2]
  } else {
    trailing$particle <- seq_len(out$n_replicates)
  }
  melt_state(out$x, out$names, trailing, vars = vars, dims = dims,
             labels = labels, call = call)
}


## The odin v1 counterpart of the dust2 part of simulate_sets(): run
## each parameter set and return the trajectories, final state and names
## laid out as dust2 would, as
##   trajectories: variable x particle x time x run
##   state:        state x particle x run
simulate_sets_odin1 <- function(spec, pars_list, times, state, time_start,
                                n_particles, save_trajectories, seed,
                                call) {
  if (!is.null(spec$dt)) {
    cli::cli_abort(
      c("{.arg dt} can't be used with an odin (v1) model",
        i = paste("Set the time step inside the model, or give",
                  "{.arg times} in steps for a discrete-time model")),
      call = call)
  }
  if (isTRUE(spec$deterministic)) {
    cli::cli_abort(
      "{.arg deterministic} can't be used with an odin (v1) model",
      call = call)
  }
  if (!is.null(spec$ode_control) && !is.list(spec$ode_control)) {
    cli::cli_abort(
      paste("For an odin (v1) model, {.arg ode_control} must be a list of",
            "arguments to the model's {.code $run()} method, for example",
            "{.code list(method = \"ode45\")}"),
      call = call)
  }
  if (any(times < time_start) || is.unsorted(times)) {
    cli::cli_abort(
      "{.arg times} must be increasing and no earlier than {time_start}",
      call = call)
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }
  ## odin v1 starts at the first time it is given
  t_run <- if (times[[1]] > time_start) c(time_start, times) else times
  keep <- seq_along(t_run) > length(t_run) - length(times)

  n_sets <- length(pars_list)
  run_one <- function(mod, y0, replicate) {
    args <- c(list(t_run), spec$ode_control)
    if (!is.null(y0)) {
      args$y <- y0
    }
    if (replicate > 1) {
      args$replicate <- replicate
    }
    out <- odin1_output(do.call(mod$run, args), call)
    out$x <- out$x[, keep, , drop = FALSE]
    out
  }

  res <- vector("list", n_sets)
  n_state <- NULL
  for (i in seq_len(n_sets)) {
    mod <- spec$generator$new(user = pars_list[[i]])
    n_state_i <- length(mod$initial(time_start))
    ## Discrete-time models run in steps, and take `replicate`
    discrete <- names(formals(mod$run))[[1]] == "step"
    if (n_particles > 1 && !discrete) {
      cli::cli_abort(
        c(paste("{.arg n_particles} can only be more than 1 for a",
                "discrete-time odin model"),
          i = "ODE models are deterministic, so one particle is enough"),
        call = call)
    }
    if (is.null(state)) {
      out <- run_one(mod, NULL, n_particles)
    } else {
      ## Each particle continues from its own state
      runs <- lapply(seq_len(n_particles), function(k) {
        run_one(mod, state[, k, i], 1)
      })
      out <- runs[[1]]
      out$x <- array(unlist(lapply(runs, `[[`, "x")),
                     c(dim(out$x)[1:2], n_particles))
    }
    if (i == 1) {
      names_all <- out$names
      n_state <- n_state_i
    } else if (!identical(out$names, names_all) || n_state_i != n_state) {
      cli::cli_abort(
        c("Every parameter set must produce a model with the same state",
          x = "Parameter set {i} has different variables to parameter set 1"),
        call = call)
    }
    res[[i]] <- out$x
  }

  names_state <- names_all[seq_len(n_state)]
  index <- seq_along(names_all)
  if (is.character(save_trajectories)) {
    variables <- parse_names(names_all)$variable
    unknown <- setdiff(save_trajectories, variables)
    if (length(unknown) > 0) {
      cli::cli_abort(
        c("Unknown variable{?s} in {.arg save_trajectories}: {.val {unknown}}",
          i = "Available: {.val {unique(variables)}}"),
        call = call)
    }
    index <- which(variables %in% save_trajectories)
  }

  n_times <- length(times)
  ## variable x time x particle x run
  x <- array(unlist(res), c(length(names_all), n_times, n_particles, n_sets))
  y <- aperm(x[index, , , , drop = FALSE], c(1, 3, 2, 4))
  state_end <- x[seq_len(n_state), n_times, , , drop = FALSE]
  dim(state_end) <- c(n_state, n_particles, n_sets)

  list(y = y, state_end = state_end, names_state = names_state,
       names_trajectories = names_all[index])
}
