## "sfareg" is an S3 class, and texreg's extract() is an S4 generic.
methods::setOldClass("sfareg")
## esfm() returns c("esfm", "sfareg"). S4 dispatch does not walk an S3 class
## vector it was never told about, so without this texreg::extract() fell
## through to texreg's default and refused an esfm() fit.
methods::setOldClass(c("esfm", "sfareg"))

.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "sfa version ", utils::packageVersion("sfa"), "\n",
    "Type citation('sfa') for citing this package in publications."
  )
}

## sandwich is in Suggests, so its generics cannot be imported. Register the
## methods at load time when it is present -- the standard pattern for making
## an optional package's generics work without depending on it.
.onLoad <- function(libname, pkgname) {
  if (requireNamespace("sandwich", quietly = TRUE)) {
    registerS3method("bread", "sfareg", bread_reported_sfareg,
      envir = asNamespace("sandwich")
    )
    registerS3method("estfun", "sfareg", estfun_reported_sfareg,
      envir = asNamespace("sandwich")
    )
  }
  ## texreg::extract is an S4 generic.
  if (requireNamespace("texreg", quietly = TRUE)) {
    tryCatch(
      methods::setMethod(texreg::extract,
        signature = "sfareg",
        definition = function(model, ...) .extract_sfareg(model, ...)
      ),
      error = function(e) NULL
    )
  }
  invisible()
}
