##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

#' Fit Contrasts with All Gene Set Enrichment Methods
#'
#' This function fits contrasts using multiple gene set enrichment methods, such as fisher, ssgsea, gsva, spearman, camera, fry, gsea.permPH, gsea.permGS, gseaPR, and hpgsea.
#'
#' Pre-ranked GSEA uses "hpgsea", which replaced the former "fgsea" call.
#' "fgsea" is still accepted as an alias that maps to "hpgsea".
#'
#' @param gmt The gene set matrix.
#' @param X The gene expression matrix.
#' @param G The gene annotation matrix.
#' @param design The experimental design matrix.
#' @param contr.matrix The contrast matrix.
#' @param methods A character vector specifying the gene set enrichment methods to use.
#'   An empty vector (such as methods = character(0)) runs no tests and returns
#'   empty gene-set results. NULL or "*" means: all supported methods.
#'   "fgsea" is accepted as an alias for "hpgsea". Note that this is not a
#'   like-for-like swap: hpgsea's enrichment score is the area under the
#'   running-sum curve rather than its maximum deviation, and hpgsea reports
#'   no leading edge, so the "LEADING GENES" column is not produced.
#' @param mc.threads The number of threads to use for parallel computing.
#' @param mc.cores The number of CPU cores to use for parallel computing.
#' @param batch.correct Logical indicating whether to correct for batch effects.
#'
#' @return A list containing the results of the gene set enrichment analyses for each method.
#'
#' @export
gset.fitContrastsWithAllMethods <- function(gmt,
                                            X,
                                            G,
                                            design,
                                            contr.matrix,
                                            methods,
                                            mc.threads = 1,
                                            mc.cores = NULL,
                                            use.replaid = FALSE,
                                            batch.correct = TRUE) {
  ALL.GENESET.METHODS <- c(
    "fisher", "ssgsea", "gsva", "spearman", "camera", "fry", "hpgsea"
  )

  timings <- c()

  if (is.null(mc.cores)) {
    ## Multi-thread on gsva makes RAM usage go up (crashing
    ## computations) and in most cases it's slower due to overheads
    mc.cores <- 1
  }
  message("using ", mc.cores, " number of cores")
  message("using ", mc.threads, " number of threads")

  if (is.null(methods) || (length(methods) > 0 && methods[1] == "*")) {
    methods <- ALL.GENESET.METHODS
  }
  if ("fgsea" %in% methods) {
    message("NOTE: 'fgsea' is replaced by 'hpgsea'. Using 'hpgsea' instead.")
    methods <- union(setdiff(methods, "fgsea"), "hpgsea")
  }
  methods <- intersect(methods, ALL.GENESET.METHODS)
  ## hpgsea is not on CRAN, so it may legitimately be absent. Drop it here,
  ## once, with a clear message: attempting it per contrast would emit a
  ## block of all-NA rows per contrast, which downstream consumers can misread
  ## as "nothing enriched" instead of "the engine did not run".
  if ("hpgsea" %in% methods && !hp.available()) {
    message("[gset.fitContrastsWithAllMethods] 'hpgsea' is not installed; ",
            "skipping it. Install it with: ",
            "remotes::install_github('pnnl/hpgsea')")
    methods <- setdiff(methods, "hpgsea")
  }
  message("calculating methods:", paste(methods, collapse = " "))

  ## Nothing to test (methods = character(0), or none of the given methods
  ## are supported)? Return empty results instead of failing on the first
  ## empty result list below. NULL and "*" still mean: all methods.
  if (length(methods) == 0) {
    message("[gset.fitContrastsWithAllMethods] no gene-set methods to test. Skipping")
    res <- list(
      meta = list(),
      sig.counts = list(),
      outputs = list(),
      matrices = list(),
      timings = matrix(numeric(0), nrow = 0, ncol = 5)
    )
    return(res)
  }

  ## If degenerate set design to NULL
  if (!is.null(design) && ncol(design) >= ncol(X)) {
    ## "no-replicate" design!!!
    message("WARNING: degenerate design. setting design to NULL")
    contr.matrix <- design %*% contr.matrix
    design <- NULL
  }

  if (!is.null(design)) {
    exp.matrix <- (design %*% contr.matrix)[colnames(X), , drop = FALSE]
  } else {
    exp.matrix <- contr.matrix[colnames(X), , drop = FALSE]
  }

  all.results <- list()
  zx.gsva <- zx.ssgsea <- zx.rnkcorr <- NULL
  res.gsva <- res.ssgsea <- res.rnkcorr <- NULL

  gg <- setdiff(rownames(X), c("", NA))
  gg <- intersect(rownames(G), rownames(X))
  G <- G[gg, names(gmt), drop = FALSE]
  X <- X[gg, , drop = FALSE]

  ## --------------------------------------------------------------
  ## Fit single-sample methods: GSVA, ssGSEA, spearman
  ## --------------------------------------------------------------

  if ("spearman" %in% methods) {
    message("fitting contrasts using spearman/limma... ")
    ## single-sample gene set enrichment using (fast) rank correlation
    xx1 <- X - rowMeans(X, na.rm = TRUE)
    xx1 <- t(matrixStats::colRanks(xx1))
    ## NOTE IK: 3.2025 should we use averageCLR????
    tt <- system.time({
      zx.rnkcorr <- cor_sparse_matrix(G, xx1)
      rownames(zx.rnkcorr) <- colnames(G)
      colnames(zx.rnkcorr) <- colnames(X)
      if (nrow(zx.rnkcorr) > 10) {
        zx.rnkcorr.norm <- try(scale(limma::normalizeQuantiles(zx.rnkcorr)), silent = TRUE)
        if (!"try-error" %in% class(zx.rnkcorr.norm)) zx.rnkcorr <- zx.rnkcorr.norm
        rm(zx.rnkcorr.norm)
      }
      cm1 <- intersect(names(gmt), rownames(zx.rnkcorr))
      cm2 <- intersect(colnames(X), colnames(zx.rnkcorr))
      zx.rnkcorr <- zx.rnkcorr[cm1, cm2, drop = FALSE]
      nas <- apply(zx.rnkcorr, 1, function(x) sum(is.na(x)))
      jj <- which(nas < ncol(zx.rnkcorr))
      zx.rnkcorr <- zx.rnkcorr[jj, , drop = FALSE]
      all.results[["spearman"]] <- gset.fitContrastsWithLIMMA(
        zx.rnkcorr,
        contr.matrix,
        design = design,
        trend = TRUE,
        conform.output = TRUE
      )
    })
    timings <- rbind(timings, c("spearman", tt))
  }

  if ("gsva" %in% methods) {
    message("fitting contrasts using GSVA/limma... ")

    ## check if we have the new version of GSVA
    tt <- system.time({
      if (use.replaid) {
        dbg("using replaid.gsva...")
        zx.gsva <- try({
          plaid::replaid.gsva(as.matrix(X), G, tau = 0)
        })
      } else {
        dbg("using GSVA::gsva...")
        new.gsva <- exists("gsvaParam", where = asNamespace("GSVA"), mode = "function")
        zx.gsva <- NULL
        if (new.gsva) {
          zx.gsva <- try({
            bpparam <- BiocParallel::MulticoreParam(mc.cores)
            ## Some genesets will have size = 1. Set minSize=2 ?? (AZ)
            GSVA::gsva(GSVA::gsvaParam(exprData = as.matrix(X), geneSets = gmt, minSize = 1),
              BPPARAM = bpparam
            )
          })
        } else {
          zx.gsva <- try({
            GSVA::gsva(as.matrix(X), gmt, method = "gsva", parallel.sz = mc.cores, verbose = FALSE)
          })
        }
      }
      dbg("gsva computation done!")
      if (!"try-error" %in% class(zx.gsva)) {
        if (nrow(zx.gsva) > 10) zx.gsva <- scale(limma::normalizeQuantiles(zx.gsva))
        jj <- match(names(gmt), rownames(zx.gsva))
        zx.gsva <- zx.gsva[jj, colnames(X), drop = FALSE] ## make sure..
        rownames(zx.gsva) <- names(gmt)
        zx.gsva[is.na(zx.gsva)] <- 0
        all.results[["gsva"]] <- gset.fitContrastsWithLIMMA(
          zx.gsva,
          contr.matrix,
          design = design,
          trend = TRUE,
          conform.output = TRUE
        )
      }
    })
    timings <- rbind(timings, c("gsva", tt))
  }

  if ("ssgsea" %in% methods) {
    message("fitting contrasts using ssGSEA/limma... ")
    tt <- system.time({
      nmissing <- sum(is.na(X))
      if (nmissing > 0) {
        message("Found ", nmissing, " missing values in X. Removing prior to GSVA::ssgsea.")
      }
      if (use.replaid) {
        dbg("using replaid.ssgsea...")
        zx.ssgsea <- try({
          plaid::replaid.ssgsea(as.matrix(X), G, alpha = 0)
        })
      } else {
        dbg("using GSVA::ssgsea...")
        zx.ssgsea <- try(GSVA::gsva(as.matrix(X),
          gmt,
          method = "ssgsea",
          parallel.sz = mc.cores,
          verbose = FALSE
        ))
      }
      dbg("ssgsea computation done!")

      if (!"try-error" %in% class(zx.ssgsea)) {
        if (nrow(zx.ssgsea) > 10) zx.ssgsea <- scale(limma::normalizeQuantiles(zx.ssgsea))
        kk <- match(names(gmt), rownames(zx.ssgsea))
        zx.ssgsea <- zx.ssgsea[kk, colnames(X), drop = FALSE]
        rownames(zx.ssgsea) <- names(gmt)
        zx.ssgsea[is.na(zx.ssgsea)] <- 0
        all.results[["ssgsea"]] <- gset.fitContrastsWithLIMMA(
          zx.ssgsea,
          contr.matrix,
          design,
          trend = TRUE,
          conform.output = TRUE
        )
      }
    })
    timings <- rbind(timings, c("ssgsea", tt))
  }


  ## --------------------------------------------------------------
  ## Fit remaining methods
  ## --------------------------------------------------------------

  k <- 1
  fitThisContrastWithMethod <- function(method, k) {
    jj <- which(exp.matrix[, k] != 0)
    yy <- 1 * (exp.matrix[jj, k] > 0)
    xx <- X[, jj]
    ref <- 0
    timings <- c()
    res <- list()

    ## Standard Fisher exact test
    if ("fisher" %in% method) {
      ## calculate significant genes with LIMMA (we need all genes for GSEA-PR)
      lfc <- 0
      lfc05 <- 0.2
      fdr <- 0.25 ## OLD thresholds
      lfc05 <- 0.0
      fdr <- 0.05 ## NEW thresholds (since oct2021)
      suppressWarnings(suppressMessages(
        limma0 <- try(gx.limma(xx, yy,
          fdr = 1.0, lfc = 0,
          ref = ref, trend = TRUE, verbose = 0
        ), silent = TRUE) ## trend true for NGS
      ))
      if ("try-error" %in% class(limma0)) {
        suppressWarnings(suppressMessages(
          limma0 <- gx.limma(xx, yy,
            fdr = 1.0, lfc = 0,
            ref = ref, trend = FALSE, verbose = 0
          )
        ))
      }

      which.up <- which(limma0[, "adj.P.Val"] <= fdr & limma0[, "logFC"] > lfc05)
      which.dn <- which(limma0[, "adj.P.Val"] <= fdr & limma0[, "logFC"] < -lfc05)
      genes.up <- rownames(limma0)[which.up]
      genes.dn <- rownames(limma0)[which.dn]

      ## Always take at least first 100.. (HACK??!!!)
      if (length(genes.dn) < 100) {
        genes.dn0 <- rownames(limma0)[order(limma0[, "logFC"])]
        genes.dn <- utils::head(unique(c(genes.dn, genes.dn0)), 100)
      }
      if (length(genes.up) < 100) {
        genes.up0 <- rownames(limma0)[order(-limma0[, "logFC"])]
        genes.up <- utils::head(unique(c(genes.up, genes.up0)), 100)
      }

      tt <- system.time({
        output <- gset.fisher2(
          genes.up, genes.dn,
          # genesets = G,
          genesets = gmt,
          fdr = 1.0,
          background = rownames(X),
          check.background = FALSE,
          min.genes = 0,
          max.genes = 99999,
          report.genes = FALSE,
          verbose = 0
        )
      })

      timings <- rbind(timings, c("fisher", tt))
      output <- output[match(names(gmt), rownames(output)), ]
      rownames(output) <- names(gmt)
      output <- output[, c("sign", "p.value", "q.value", "odd.ratio", "overlap")]
      colnames(output) <- c("score", "p.value", "q.value", "odd.ratio", "overlap")
      res[["fisher"]] <- output
    }

    ## ----------------------------------------------------
    ## LIMMA methods
    ## ----------------------------------------------------
    if ("camera" %in% method) {
      cdesign <- cbind(Intercept = 1, Group = yy)
      tt <- system.time({
        suppressWarnings(suppressMessages(
          output <- limma::camera(xx, gmt, cdesign, contrast = 2)
        ))
      })
      timings <- rbind(timings, c("camera", tt))
      ## note: camera does not provide any score!!!!
      output$score <- c(-1, 1)[1 + 1 * (output$Direction == "Up")] * -log10(output$PValue)
      output <- output[match(names(gmt), rownames(output)), ]
      rownames(output) <- names(gmt)
      output <- output[, c("score", "PValue", "FDR", "NGenes", "Direction")]
      colnames(output) <- c("score", "p.value", "q.value", "NGenes", "Direction")
      res[["camera"]] <- output
    }

    if ("fry" %in% method) {
      cdesign <- cbind(Intercept = 1, Group = yy)
      tt <- system.time(
        output <- limma::fry(xx, gmt, cdesign, contrast = 2)
      )
      timings <- rbind(timings, c("fry", tt))
      ## note: camera does not provide any logFC!!!!
      output$score <- c(-1, 1)[1 + 1 * (output$Direction == "Up")] * -log10(output$PValue)
      output <- output[match(names(gmt), rownames(output)), ]
      rownames(output) <- names(gmt)
      output <- output[, c("score", "PValue", "FDR", "NGenes", "Direction")]
      colnames(output) <- c("score", "p.value", "q.value", "NGenes", "Direction")
      res[["fry"]] <- output
    }

    ## fast GSEA
    if ("hpgsea" %in% method) {
      rnk <- rowMeans(xx[, which(yy == 1), drop = FALSE], na.rm = TRUE) - rowMeans(xx[, which(yy == 0), drop = FALSE], na.rm = TRUE)
      rnk <- rnk + 1e-8 * stats::rnorm(length(rnk))
      if (any(is.na(rnk))) rnk <- rnk[which(!is.na(rnk))]
      tt <- system.time(output <- try(hp.gsea(gmt, rnk, nperm = 10000), silent = TRUE))
      if (inherits(output, "try-error")) {
        ## Report the failure as all-NA rows instead of dropping the method,
        ## so the remaining methods of this run are still usable. A warning,
        ## not a message: the run continues, but hpgsea contributes no
        ## evidence for this contrast. The meta-analysis below takes the max
        ## p/q across methods with na.rm = TRUE, so an all-NA hpgsea column is
        ## silently skipped there -- the combined score simply loses hpgsea
        ## rather than reporting that the engine did not run.
        cond <- attr(output, "condition")
        why <- if (inherits(cond, "condition")) conditionMessage(cond) else "unknown error"
        warning(
          "[gset.fitContrastsWithAllMethods] hpgsea failed for contrast '",
          colnames(contr.matrix)[k], "'; reporting all-NA rows, so hpgsea ",
          "contributes no evidence to this contrast's meta-analysis: ", why,
          call. = FALSE
        )
        output <- data.frame(
          pathway = names(gmt), NES = NA_real_, pval = NA_real_,
          padj = NA_real_, size = NA_integer_
        )
      }
      timings <- rbind(timings, c("hpgsea", tt))
      output <- output[match(names(gmt), output$pathway), ]
      rownames(output) <- names(gmt)
      output <- output[, c("NES", "pval", "padj", "size")]
      colnames(output) <- c("score", "p.value", "q.value", "SIZE")
      res[["hpgsea"]] <- output
    }

    res2 <- list(results = res, timings = timings)
    return(res2)
  }

  fitContrastsWithMethod <- function(method) {
    message("fitting contrasts using ", method, "...")
    results <- list()
    timings <- c()
    k <- 1
    ncontrasts <- ncol(contr.matrix)
    for (k in 1:ncontrasts) {
      res <- fitThisContrastWithMethod(method = method, k)
      results[[k]] <- res$results[[1]]
      timings <- rbind(timings, res$timings)
      names(results)[k] <- colnames(contr.matrix)[k]
    }
    return(list(results = results, timings = timings))
  }

  names(all.results)
  methods2 <- setdiff(methods, names(all.results))
  methods2 <- setdiff(methods2, c("gsva", "ssgsea")) ## not do

  for (m in methods2) {
    res <- fitContrastsWithMethod(method = m)
    all.results[[m]] <- res$results
    timings <- rbind(timings, res$timings)
  }

  ## --------------------------------------------------------------
  ## Reshape matrices by comparison
  ## --------------------------------------------------------------
  tests <- names(all.results[[1]])
  ntest <- length(tests)

  # align if needed
  for (m in 1:length(all.results)) {
    for (k in 1:length(all.results[[m]])) {
      ii <- match(names(gmt), rownames(all.results[[m]][[k]]))
      all.results[[m]][[k]] <- all.results[[m]][[k]][ii, ]
    }
  }

  # gather matrices
  P <- lapply(tests, function(k) do.call(cbind, lapply(all.results, function(x) x[[k]][, "p.value"])))
  Q <- lapply(tests, function(k) do.call(cbind, lapply(all.results, function(x) x[[k]][, "q.value"])))
  S <- lapply(tests, function(k) do.call(cbind, lapply(all.results, function(x) x[[k]][, "score"])))
  for (i in 1:ntest) {
    rownames(P[[i]]) <- names(gmt)
    rownames(Q[[i]]) <- names(gmt)
    rownames(S[[i]]) <- names(gmt)
  }
  names(P) <- names(Q) <- names(S) <- tests

  ## --------------------------------------------------------------
  ## Compute sig counts (by method)
  ## --------------------------------------------------------------
  message("computing sigcounts... ")

  methods <- colnames(Q[[1]])
  nmethod <- length(methods)
  pv.list <- sort(c(1e-16, 10**seq(-8, -2, 2), 0.05, 0.1, 0.2, 0.5, 1))
  sig.counts <- list()
  i <- 1
  fdr <- 0.05
  lfc <- 1e-3
  for (i in 1:nmethod) {
    q0 <- sapply(Q, function(x) x[, i])
    s0 <- sapply(S, function(x) x[, i])
    if (nrow(Q[[1]]) == 1) {
      q0 <- matrix(q0, nrow = nrow(Q[[1]]), dimnames = list(rownames(Q[[1]]), names(Q)))
      s0 <- matrix(s0, nrow = nrow(S[[1]]), dimnames = list(rownames(S[[1]]), names(S)))
    }
    q0[is.na(q0)] <- 1
    s0[is.na(s0)] <- 0
    up0 <- sapply(pv.list, function(p) Matrix::colSums(q0 <= p & s0 > 0, na.rm = TRUE))
    dn0 <- sapply(pv.list, function(p) Matrix::colSums(q0 <= p & s0 < 0, na.rm = TRUE))
    ns0 <- sapply(pv.list, function(p) Matrix::colSums(q0 > p, na.rm = TRUE))
    both0 <- sapply(pv.list, function(p) Matrix::colSums(q0 <= p & abs(s0) > 0, na.rm = TRUE))
    if (ncol(q0) == 1) {
      up0 <- matrix(up0, nrow = 1)
      dn0 <- matrix(dn0, nrow = 1)
      ns0 <- matrix(ns0, nrow = 1)
      both0 <- matrix(both0, nrow = 1)
      rownames(up0) <- rownames(dn0) <- rownames(ns0) <- rownames(both0) <- colnames(q0)[1]
    }
    colnames(up0) <- colnames(dn0) <- colnames(ns0) <- colnames(both0) <- pv.list
    m <- methods[i]
    sig.counts[[m]] <- list(both = both0, up = up0, down = dn0, notsig = ns0)
  }

  ## --------------------------------------------------
  ## meta analysis, aggregate p-values
  ## --------------------------------------------------
  message("computing meta-p values... \n")

  all.meta <- list()
  i <- 1
  for (i in 1:ntest) {
    pv <- P[[i]]
    qv <- Q[[i]]
    fc <- S[[i]]
    meta.p <- apply(pv, 1, max, na.rm = TRUE) ## maximum p-statistic (simple & fast)
    meta.q <- apply(qv, 1, max, na.rm = TRUE) ## maximum q-statistic (simple & fast)
    ## max(..., na.rm = TRUE) returns -Inf for a row on which *every* method
    ## is NA, which happens when a method reports all-NA rows (see the
    ## all-NA fallback below "fast GSEA") and no other method produced a
    ## value for that set. -Inf would read as "infinitely significant"
    ## downstream, so keep those rows NA ("no evidence") instead.
    meta.p[is.infinite(meta.p) & meta.p < 0] <- NA_real_
    meta.q[is.infinite(meta.q) & meta.q < 0] <- NA_real_
    ss.rank <- function(x) scale(sign(x) * rank(abs(x), na.last = "keep"), center = FALSE)
    if (nrow(S[[i]]) == 1) {
      meta.fx <- S[[i]]
    } else {
      meta.fx <- rowMeans(apply(S[[i]], 2, ss.rank), na.rm = TRUE)
    }
    meta <- data.frame(fx = meta.fx, p = meta.p, q = meta.q)
    rownames(fc) <- NULL ## saves memory...
    rownames(pv) <- NULL
    rownames(qv) <- NULL
    all.meta[[i]] <- data.frame(meta = meta, fc = I(fc), p = I(pv), q = I(qv))
    rownames(all.meta[[i]]) <- rownames(S[[i]])
  }
  names(all.meta) <- tests

  ## --------------------------------------------------
  ## Add meta matrices (this becomes quite large...)
  ## --------------------------------------------------

  message("computing meta-matrix... ")
  m <- list(gsva = zx.gsva, ssgsea = zx.ssgsea, rnkcorr = zx.rnkcorr)
  m <- m[which(!sapply(m, is.null))]

  ## average *relative* expression of geneset members. Note: since
  ## v.3.5.0 we use average relative expression instead of average
  ## expression.
  ng <- Matrix::colSums(G != 0)
  mX <- X - rowMeans(X, na.rm = TRUE) ## see note above
  meta.matrix <- as.matrix(Matrix::t(G != 0) %*% mX) / ng

  m[["meta"]] <- meta.matrix

  timings <- as.matrix(timings)
  rownames(timings) <- timings[, 1]
  timings0 <- matrix(timings[, -1], nrow = nrow(timings))
  timings0 <- matrix(as.numeric(timings0), nrow = nrow(timings0))
  rownames(timings0) <- rownames(timings)
  if (nrow(timings0) > 1 && sum(duplicated(rownames(timings0)) > 0)) {
    timings0 <- do.call(rbind, tapply(1:nrow(timings0), rownames(timings0), function(i) colSums(timings0[i, , drop = FALSE])))
  }

  res <- list(
    meta       = all.meta,
    sig.counts = sig.counts,
    outputs    = all.results,
    matrices   = m,
    timings    = timings0
  )

  return(res)
}


#' Fit Contrasts with LIMMA
#'
#' This function fits contrasts using the LIMMA package and performs statistical analysis on gene expression data.
#'
#' @param gsetX A gene expression dataset.
#' @param contr.matrix Contrast matrix specifying the contrasts of interest.
#' @param design Design matrix specifying the experimental design. Default is \code{NULL}.
#' @param trend Logical indicating whether to use trend estimation in the empirical Bayes smoothing. Default is \code{TRUE}.
#' @param conform.output Logical indicating whether to conform the output table columns. Default is \code{FALSE}.
#'
#' @return A list of tables containing the results of statistical analysis for each contrast.
#'
#' @export
gset.fitContrastsWithLIMMA <- function(gsetX, contr.matrix, design,
                                       trend = TRUE, conform.output = FALSE) {
  if (!is.null(design)) {
    message("fitting gset.LIMMA contrasts with design matrix... ")
    vfit <- limma::lmFit(gsetX, design)
    vfit <- limma::contrasts.fit(vfit, contrasts = contr.matrix)
    ## efit <- limma::eBayes(vfit, trend = trend, robust = TRUE)
    efit <- try({
      limma::eBayes(vfit, trend = trend, robust = TRUE)
    })
    if ("try-error" %in% class(efit)) {
      efit <- limma::eBayes(vfit, trend = trend, robust = FALSE)
    }

    tables <- list()
    i <- 1
    exp.matrix <- (design %*% contr.matrix)
    for (i in 1:ncol(contr.matrix)) {
      top <- limma::topTable(efit, coef = i, sort.by = "none", number = Inf, adjust.method = "BH")
      rownames(top) <- rownames(gsetX)
      j1 <- which(exp.matrix[, i] > 0)
      j0 <- which(exp.matrix[, i] < 0)
      mean1 <- rowMeans(gsetX[, j1, drop = FALSE], na.rm = TRUE)
      mean0 <- rowMeans(gsetX[, j0, drop = FALSE], na.rm = TRUE)
      ## top <- top[rownames(gsetX), , drop = FALSE]
      top <- cbind(top, "AveExpr0" = mean0, "AveExpr1" = mean1)
      tables[[i]] <- top
    }
    names(tables) <- colnames(contr.matrix)
  } else {
    message("fitting gset.LIMMA contrasts without design.... ")
    i <- 1
    tables <- list()
    for (i in 1:ncol(contr.matrix)) {
      design0 <- cbind(1, contr.matrix[, i])
      colnames(design0) <- c("ref", colnames(contr.matrix)[i])
      vfit <- try(limma::lmFit(gsetX, design0), silent = TRUE)
      efit <- try(limma::eBayes(vfit, trend = trend, robust = TRUE), silent = TRUE)
      top <- try(limma::topTable(efit, coef = 2, sort.by = "none", number = Inf, adjust.method = "BH"),
        silent = TRUE
      )
      j1 <- which(contr.matrix[, i] > 0)
      j0 <- which(contr.matrix[, i] < 0)
      mean1 <- rowMeans(gsetX[, j1, drop = FALSE], na.rm = TRUE)
      mean0 <- rowMeans(gsetX[, j0, drop = FALSE], na.rm = TRUE)
      if (!"try-error" %in% class(top)) {
        top <- top[rownames(gsetX), , drop = FALSE]
      } else {
        top <- data.frame(matrix(NA, nrow = nrow(gsetX), ncol = 6))
        rownames(top) <- rownames(gsetX)
        colnames(top) <- c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")
      }
      top <- cbind(top, "AveExpr0" = mean0, "AveExpr1" = mean1)
      tables[[i]] <- top
    }
    names(tables) <- colnames(contr.matrix)
  }

  if (conform.output == TRUE) {
    for (i in 1:length(tables)) {
      jj <- match(rownames(gsetX), rownames(tables[[i]]))
      k1 <- c("logFC", "P.Value", "adj.P.Val", "AveExpr0", "AveExpr1")
      k2 <- c("score", "p.value", "q.value", "AveExpr0", "AveExpr1")
      tables[[i]] <- tables[[i]][jj, k1]
      colnames(tables[[i]]) <- k2
    }
  }

  return(tables)
}


#' @export
shortstring <- function(s, n) {
  s <- as.character(s)
  ifelse(nchar(s) <= n, s, paste0(substring(s, 1, n), "..."))
}


## ======================================================================
## ======================================================================
## ======================================================================
