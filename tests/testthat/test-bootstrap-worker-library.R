## A worker told its library path must not load sfa first: it would come from
## the worker's default library, whatever version that holds.

test_that("setting a worker's library path does not load sfa there", {
  skip_on_cran()
  cl <- parallel::makeCluster(1)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  loaded <- function() loadedNamespaces()
  paths <- function() .libPaths()
  environment(loaded) <- environment(paths) <- globalenv()

  parallel::clusterCall(cl, sfa:::.worker_lib_setter(), .libPaths())
  expect_false("sfa" %in% parallel::clusterCall(cl, loaded)[[1]])
  expect_identical(parallel::clusterCall(cl, paths)[[1]], .libPaths())
})
