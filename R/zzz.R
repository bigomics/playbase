##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## Welcome message and package load-time setup.
.onLoad <- function(...) {
  options(quietly = T)

  ## Bind the hpGSEA entry point for R/gset-hpgsea.R. That code calls
  ## `hpgsea()` unqualified, the form the DESCRIPTION dependency scanner
  ## (dev/functions.R via renv) detects; renv misses `hpgsea::hpgsea`, and
  ## the CI "Update DESCRIPTION imports" step rewrites Imports: from that
  ## scan, so `hpgsea` can be missing from Imports: even though the code
  ## needs it. Binding it here (a no-op when an import/importFrom already
  ## provides it) keeps the package working with or without that entry.
  ns <- topenv(environment())
  ## inherits = TRUE: an importFrom binding lives in the imports environment,
  ## a parent of the namespace, and already provides the function
  if (!exists("hpgsea", envir = ns, inherits = TRUE) &&
      requireNamespace("hpgsea", quietly = TRUE)) {
    assign("hpgsea", get("hpgsea", envir = asNamespace("hpgsea")), envir = ns)
  }
}
