##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

## Welcome message and package load-time setup.
.onLoad <- function(...) {
  options(quietly = T)

  ## Bind the hpGSEA entry point for R/gset-hpgsea.R. That code calls
  ## `hpgsea()` unqualified, the form the DESCRIPTION dependency scanner
  ## (dev/functions.R via renv) detects; renv misses `hpgsea::hpgsea`. A
  ## plain importFrom(hpgsea, hpgsea) in NAMESPACE is enough at load time,
  ## but R CMD build/check drops it from NAMESPACE while hpgsea has no entry
  ## in Imports: (and the CI import sync can remove that entry). Binding the
  ## function into the namespace here works in both states.
  ns <- topenv(environment())
  if (!exists("hpgsea", envir = ns, inherits = FALSE)) {
    assign("hpgsea", get("hpgsea", envir = asNamespace("hpgsea")), envir = ns)
  }
}
