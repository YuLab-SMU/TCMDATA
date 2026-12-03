test_that("artifact exports warn on real assignment failures and continue", {
  ids <- paste0("tcm_export_warning_test_", Sys.getpid(), c("_locked", "_success", "_missing"))
  expect_false(any(vapply(ids, exists, logical(1), envir = globalenv(), inherits = FALSE)))
  expect_false(any(vapply(ids, artifact_exists, logical(1))))
  on.exit({
    for (id in ids) {
      if (exists(id, envir = globalenv(), inherits = FALSE)) {
        if (bindingIsLocked(id, globalenv())) unlockBinding(id, globalenv())
        rm(list = id, envir = globalenv())
      }
      for (env in list(.tcm_artifact_env, .tcm_artifact_meta_env)) {
        if (exists(id, envir = env, inherits = FALSE)) rm(list = id, envir = env)
      }
    }
  }, add = TRUE)

  save_tcm_artifact(base::sum, artifact_type = "function", artifact_id = ids[1])
  save_tcm_artifact(base::mean, artifact_type = "function", artifact_id = ids[2])
  assign(ids[1], base::identity, envir = globalenv())
  lockBinding(ids[1], globalenv())

  status <- logical(2)
  expect_warning(
    for (i in seq_len(2)) {
      status[i] <- .with_tcm_artifact_export_warning(
        ids[i], assign(ids[i], load_tcm_artifact(ids[i]), envir = globalenv())
      )
    },
    paste0("Failed to export artifact '", ids[1], "' to \\.GlobalEnv: .*locked binding")
  )
  expect_identical(status, c(FALSE, TRUE))
  expect_identical(get(ids[1], envir = globalenv()), base::identity)
  expect_identical(get(ids[2], envir = globalenv()), base::mean)
  expect_identical(load_tcm_artifact(ids[1]), base::sum)

  expect_warning(
    missing <- .with_tcm_artifact_export_warning(
      ids[3], assign(ids[3], load_tcm_artifact(ids[3]), envir = globalenv())
    ),
    paste0("Failed to export artifact '", ids[3], "' to \\.GlobalEnv: Artifact '", ids[3], "' not found")
  )
  expect_false(missing)
  expect_false(exists(ids[3], envir = globalenv(), inherits = FALSE))

  unlockBinding(ids[1], globalenv())
  expect_silent(success <- .with_tcm_artifact_export_warning(
    ids[1], assign(ids[1], load_tcm_artifact(ids[1]), envir = globalenv())
  ))
  expect_true(success)
  expect_identical(get(ids[1], envir = globalenv()), base::sum)
})
