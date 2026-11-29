sweep_state <- function(observed, components) {
  caches <- lapply(components, function(z)
    SegreCP:::.rank1_vector(z$lambda, z$U))
  list(components = components, caches = caches,
    residual = array(Reduce(`+`, caches) - as.numeric(observed), dim(observed)))
}

sweep_reference <- function(state, order_i, alpha) {
  components <- state$components
  for (i in order_i) {
    proposal <- SegreCP:::rgd_step_fused_cpp(state$residual,
      components[[i]]$U, components[[i]]$lambda, alpha)
    next_component <- SegreCP:::.canonicalize_component(
      list(lambda = proposal$lambda, U = proposal$U))
    SegreCP:::update_rank1_cache_inplace_cpp(state$residual,
      state$caches[[i]], next_component$lambda, next_component$U)
    components[[i]] <- next_component
  }
  state$components <- components
  state$objective <- 0.5 * sum(state$residual * state$residual)
  state
}

sweep_component_arrays <- function(components) {
  lapply(components, function(z) rank1_array(z$lambda, z$U))
}

test_that("the compiled sweep equals one-at-a-time updates", {
  set.seed(431)
  cases <- list(
    list(dims = c(4L, 5L), rank = 2L),
    list(dims = c(4L, 3L, 5L), rank = 3L),
    list(dims = c(5L, 4L, 3L, 4L), rank = 3L),
    list(dims = c(4L, 3L, 5L, 4L), rank = 2L),
    list(dims = c(4L, 5L, 4L, 5L, 4L), rank = 4L),
    list(dims = c(3L, 4L, 3L, 4L), rank = 1L)
  )
  for (case in cases) {
    dims <- case$dims; rank <- case$rank
    components <- lapply(seq_len(rank), function(i)
      list(lambda = 0.8 + i / rank, U = lapply(dims, unit_vector)))
    observed <- reconstruct_cp(components) + array(rnorm(prod(dims), sd = 0.12), dims)
    original_components <- serialize(components, NULL)
    for (alpha in c(0.1, 0.5, 1)) {
      reference <- sweep_state(observed, components)
      candidate <- SegreCP:::decomposition_contractions_cpp(observed, components)
      candidate$components <- components
      for (iteration in 1:5) {
        order_i <- if (iteration %% 2L) rev(seq_len(rank)) else
          order(vapply(reference$components, `[[`, numeric(1), "lambda"),
                decreasing = TRUE)
        reference <- sweep_reference(reference, order_i, alpha)
        before <- serialize(candidate$components, NULL)
        result <- SegreCP:::rgd_sweep_gs_batch_cpp(observed,
          candidate$contractions, candidate$components, as.integer(order_i),
          alpha)
        expect_identical(serialize(candidate$components, NULL), before)
        expect_equal(sweep_component_arrays(result$components),
          sweep_component_arrays(reference$components), tolerance = 3e-11)
        expect_equal(result$objective, reference$objective, tolerance = 3e-12)
        expect_identical(result$contractions,
          SegreCP:::decomposition_contractions_cpp(observed,
            result$components)$contractions)
        candidate <- result
      }
    }
    expect_identical(serialize(components, NULL), original_components)
  }
})

test_that("the sweep corrections allow zero inner products of factors", {
  set.seed(432)
  truth <- orthogonal_cp_tensor(c(4L, 5L, 3L, 4L), c(2, 1.5, 1))
  components <- truth$components
  components[[2L]]$U[[1L]] <- -components[[2L]]$U[[1L]]
  observed <- truth$array + array(rnorm(length(truth$array), sd = 0.03), dim(truth$array))
  for (alpha in c(0.5, 1)) {
    reference <- sweep_reference(sweep_state(observed, components), c(3L, 1L, 2L), alpha)
    start <- SegreCP:::decomposition_contractions_cpp(observed, components)
    result <- SegreCP:::rgd_sweep_gs_batch_cpp(observed, start$contractions,
      components, c(3L, 1L, 2L), alpha)
    expect_equal(sweep_component_arrays(result$components),
      sweep_component_arrays(reference$components), tolerance = 3e-12)
    expect_equal(result$objective, reference$objective, tolerance = 3e-12)
    expect_true(all(vapply(result$components, function(z) z$lambda > 0, logical(1))))
  }
})

test_that("near-zero residuals give the one-at-a-time updates", {
  set.seed(433)
  dims <- c(5L, 4L, 3L, 4L)
  components <- lapply(c(3, 2, 1), function(weight)
    list(lambda = weight, U = lapply(dims, unit_vector)))
  observed <- reconstruct_cp(components) + array(rnorm(prod(dims), sd = 1e-13), dims)
  for (alpha in c(0.5, 1)) {
    reference <- sweep_reference(sweep_state(observed, components), c(2L, 3L, 1L), alpha)
    start <- SegreCP:::decomposition_contractions_cpp(observed, components)
    result <- SegreCP:::rgd_sweep_gs_batch_cpp(observed, start$contractions,
      components, c(2L, 3L, 1L), alpha)
    expect_equal(sweep_component_arrays(result$components),
      sweep_component_arrays(reference$components), tolerance = 1e-14)
  }
})

test_that("the initial state multiplies factors in the order of make_rank1_vec_cpp", {
  set.seed(434)
  cases <- list(
    list(dims = c(3L, 4L), rank = 1L),
    list(dims = c(1L, 4L, 3L), rank = 2L),
    list(dims = c(4L, 3L, 5L, 4L), rank = 3L),
    list(dims = c(3L, 4L, 3L, 4L), rank = 5L),
    list(dims = c(2L, 3L, 2L, 3L, 2L, 3L), rank = 7L)
  )
  for (case in cases) {
    dims <- case$dims; rank <- case$rank
    components <- lapply(seq_len(rank), function(i)
      list(lambda = 1 + i / rank, U = lapply(dims, unit_vector)))
    clean <- array(Reduce(`+`, lapply(components, function(z)
      SegreCP:::.rank1_vector(z$lambda, z$U))), dims)
    noise <- array(rnorm(prod(dims)), dims)
    for (sigma in c(0, 1e-13, 0.2)) {
      observed <- clean + sigma * noise
      original <- serialize(list(observed, components), NULL)
      expected <- sweep_state(observed, components)
      fused <- SegreCP:::initialize_decomposition_state_cpp(observed, components)
      expect_identical(fused$caches, expected$caches)
      expect_identical(fused$residual, expected$residual)
      expect_equal(fused$objective,
        0.5 * sum(expected$residual * expected$residual), tolerance = 3e-14)
      expect_identical(serialize(list(observed, components), NULL), original)
      expect_equal(fused$residual,
        array(Reduce(`+`, fused$caches) - as.numeric(observed), dims), tolerance = 0)
    }
  }
})

test_that("the initial state checks its inputs", {
  truth <- orthogonal_cp_tensor(c(3L, 4L, 3L), c(2, 1))
  wrong <- truth$components
  wrong[[1L]]$U[[2L]] <- wrong[[1L]]$U[[2L]][-1L]
  expect_error(SegreCP:::initialize_decomposition_state_cpp(truth$array, wrong),
    "dimensions")
  wrong <- truth$components
  wrong[[1L]]$lambda <- 0
  expect_error(SegreCP:::initialize_decomposition_state_cpp(truth$array, wrong),
    "positive finite")
})

test_that("the residual contractions equal dense contractions", {
  set.seed(436)
  cases <- list(
    list(dims = c(4L, 3L, 5L), rank = 2L),
    list(dims = c(1L, 4L, 3L, 2L), rank = 3L),
    list(dims = c(2L, 150L, 150L), rank = 2L)
  )
  for (case in cases) {
    dims <- case$dims
    components <- lapply(seq_len(case$rank), function(i)
      list(lambda = 1 + i, U = lapply(dims, unit_vector)))
    observed <- array(rnorm(prod(dims)), dims)
    residual <- reconstruct_cp(components) - observed
    state <- SegreCP:::decomposition_contractions_cpp(observed, components)
    expect_equal(state$objective, 0.5 * sum(residual^2), tolerance = 1e-14)
    for (i in seq_along(components)) {
      U <- components[[i]]$U
      expect_equal(state$contractions$full[[i]],
        sum(residual * rank1_array(1, U)), tolerance = 1e-13)
      for (k in seq_along(dims)) {
        unfolded <- matrix(aperm(residual, c(k, seq_along(dims)[-k])), dims[[k]])
        expect_equal(state$contractions$g[[i]][[k]],
          as.numeric(unfolded %*% Reduce(kronecker, rev(U[-k]))),
          tolerance = 1e-13)
      }
    }
  }
})
