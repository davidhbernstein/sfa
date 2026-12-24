## A worker told its library path must not load sfa first: it would come from
## the worker's default library, whatever version that holds.

test_that("setting a worker's library path does not load sfa there", {
  skip_on_cran()
  cl <- parallel::makeCluster(1)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  ## Base functions only: one defined here could itself load sfa there.
  ask <- function(what) parallel::clusterCall(cl, eval, call(what))[[1]]

  expect_false("sfa" %in% ask("loadedNamespaces"))
  sfa:::.set_worker_lib(cl)
  expect_false("sfa" %in% ask("loadedNamespaces"))
  ## The session's paths come first. A worker may add its own site library
  ## after them (R CMD check hides that one from the session).
  expect_identical(head(ask(".libPaths"), length(.libPaths())), .libPaths())
})
