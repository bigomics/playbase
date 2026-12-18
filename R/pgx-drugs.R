##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##


#' @title Compute drug enrichment from expression data
#'
#' @param X Numeric gene expression matrix
#' @param drugs Character vector of drug names
#' @param nmin Minimum number of genes per drug set
#' @param methods Methods for enrichment (rank, gsea)
#'
#' @return List with enrichment results for each drug
#'
#' @description Computes enrichment of drug gene sets in expression data using
#' rank correlation or GSEA.
#'
#' @details This function takes a gene expression matrix and a set of drugs. It extracts
#' gene sets for each drug from MSigDB. Enrichment is computed by:
#'
#' 1) Rank correlation of drug set ranks with experiment ranks.
#' 2) GSEA using the drug sets as gene sets.
#'
#' Drugs with fewer than nmin genes are filtered out. The output is a list
#' containing the enrichment results for each drug.
#'
#' @export
pgx.computeDrugEnrichment <- function(pgx, X = NULL, xdrugs = NULL,
                                      drug_info = NULL,
                                      methods = c("GSEA", "cor"), ## deprecated
                                      nmin = 15, nprune = 250, contrast = NULL) {
  ## 'pgx'   : can be ngs object or fold-change matrix
  ## X       : drugs profiles (may have multiple for one drug)
  ## xdrugs  : drug associated with profile

  if (!all(c("gx.meta", "genes") %in% names(pgx))) {
    stop("[pgx.computeDrugEnrichment] FATAL. not a pgx object")
  }

  if (is.null(X)) {
    X <- playdata::L1000_ACTIVITYS_N20D1011    
  }
  if(is.null(xdrugs)) {
    xdrugs <- gsub("[_@].*$", "", colnames(X))
  }

  FC <- pgx.getMetaMatrix(pgx)$fc
  FC <- FC[!duplicated(rownames(FC)), , drop = FALSE]
  FC <- collapse_by_humansymbol(FC, annot = pgx$genes)

  if (is.null(contrast)) {
    contrast <- colnames(FC)
  }
  contrast <- intersect(contrast, colnames(FC))
  FC <- FC[, contrast, drop = FALSE]

  ## test for overlap
  gg <- intersect(rownames(X), rownames(FC))
  if (length(gg) < 20) {
    message("WARNING::: pgx.computeDrugEnrichment : not enough common genes!!")
    return(NULL)
  }

  if( !all(sub("[@_].*","",colnames(X)) == xdrugs) ) {
    colnames(X) <- paste0(xdrugs,"@",colnames(X))
  }
  fc_colnames <- colnames(FC)
  enr <- metaLINCS::computeConnectivityEnrichment(
    FC, names = rownames(FC), mDrugEnrich = X, 
    nmin = nmin, nprune = nprune) 

  if (!is.null(enr) && !is.null(fc_colnames) && ncol(enr$X) == length(fc_colnames)) {
    colnames(enr$X) <- colnames(enr$P) <- colnames(enr$Q) <- fc_colnames
  }

  if (!is.null(enr) && !is.null(enr$stats) && length(dim(enr$stats)) < 2) {
    enr$stats <- matrix(enr$stats, ncol = length(fc_colnames),
                        dimnames = list(names(enr$stats), fc_colnames))
  }

  ## attach annotation
  if(is.null(drug_info)) {
    message("[pgx.computeDrugEnrichment] creating MoA annotation")
    ##is.l1000 <- grepl("activity|drug|ChemPert", f, ignore.case = TRUE)
    l1000_info <- playdata::L1000_REPURPOSING_DRUGS
    ## rownames(enr$X) may carry a "drug@profile" prefix (see the colnames(X)
    ## disambiguation above); strip it before matching against pert_iname.
    prof <- sub("[@_].*", "", rownames(enr$X))
    is.l1000 <- mean(prof %in% l1000_info$pert_iname) > 0.20
    if (is.l1000) {
      drug_info <- l1000_info
      drug_info$drug <- drug_info$pert_iname
      rownames(drug_info) <- drug_info$pert_iname
    } else {
      ## gene perturbation OE/LIG/SH
      dd <- rownames(enr$X)
      d1 <- dd
      d2 <- sub("-.*", "", dd)
      drug_info <- data.frame(drug = dd, moa = d1, target = d2)
      rownames(drug_info) <- dd
    }
  } else {
    if(!"drug" %in% colnames(drug_info) && "pert_iname" %in% colnames(drug_info)) {
      drug_info$drug <- drug_info$pert_iname
    }
    if( !all( c("drug", "moa", "target") %in% colnames(drug_info))) {
      message("[pgx.computeDrugEnrichment] ERROR: drug_info must have columns: drug, moa, target")
      return(NULL)
    }
    drug_info <- drug_info[!duplicated(drug_info$drug), , drop = FALSE]
    rownames(drug_info) <- drug_info$drug
    message("[pgx.computeDrugEnrichment] using provided MoA annotation")
  }
  drug_info <- drug_info[, c("drug", "moa", "target")]
  drug_info <- drug_info[match(rownames(enr$X), rownames(drug_info)), ]
  rownames(drug_info) <- rownames(enr$X)
  
  ## Compute the MoA enrichment
  message("[pgx.computeDrugEnrichment] computing MoA enrichment")
  drug_info$pert_iname <- drug_info$drug  ## need...
  moa <- metaLINCS::computeMoaEnrichment(enr, annot = drug_info)
  drug_info$pert_iname <- NULL
  
  ## Compute 2D UMAP positions for drug profiles (required by CMAP scatter plot)
  clust <- NULL
  sel_profiles <- rownames(enr$stats)
  xsel_idx <- match(sel_profiles, colnames(X))
  xsel_idx <- xsel_idx[!is.na(xsel_idx)]
  if (length(xsel_idx) >= 5) {
    cX <- X[gg, xsel_idx, drop = FALSE]
    cX[is.na(cX)] <- 0
    cX <- cX - rowMeans(cX)
    ok <- apply(cX, 2, sd) > 0
    cX <- cX[, ok, drop = FALSE]
    if (ncol(cX) >= 5) {
      nn <- min(15L, ncol(cX) - 1L)
      clust <- try(
        uwot::umap2(t(cX), fast_sgd = TRUE, verbose = FALSE, n_neighbors = nn),
        silent = TRUE
      )
      if (inherits(clust, "try-error")) {
        clust <- NULL
      } else {
        rownames(clust) <- colnames(cX)
      }
    }
  }

  results <- list()
  results$cor <- NULL
  results$GSEA <- NULL
  ##results$cor <- list(NULL)
  ##results$GSEA <- enr[c("X","Q","P","size")]
  results$X <- enr$X
  results$Q <- enr$Q
  results$P <- enr$P
  results$size <- enr$size
  results$stats <- enr$stats
  results$drug <- enr$drug
  results$moa <- moa
  results$annot <- drug_info
  results$clust <- clust

  message("[pgx.computeDrugEnrichment] done!")

  return(results)
}



#' Update older versions of pgx$drugs with cluster and MOA results
#'
#' @export
pgx.update_drugs_results <- function(pgx) {

  if(is.null(pgx$drugs)) {
    return(pgx)
  }

  for(db in names(pgx$drugs)) {
    if(!is.null(pgx$drugs[[db]]$moa)) next
    dbg("[pgx.update_drugs_results] updating MOA enrichment for ", db)
    res <- pgx$drugs[[db]]
    pgx$drugs[[db]][['moa']] <- metaLINCS::computeMoaEnrichment(res)
  }
  
  return(pgx)
}


#' @export
pgx.getDrugConnectivityTable <- function(pgx, contrast, db=1,
                                         drugs = NULL,
                                         filter = FALSE)
{
  if(is.null(drugs)) {
    drugs <- pgx$drugs
  }
  dr <- drugs[[db]]
  nes <- dr$X[, contrast]
  pv <- dr$P[, contrast]
  qv <- dr$Q[, contrast]
  drug <- rownames(dr$X)
  if (is.null(ncol(dr$stats))) {
    stats <- dr$stats
  } else {
    stats <- dr$stats[, contrast]
  }
  annot <- dr$annot
  
  ## ## !!!SHOULD MAYBE BE DONE IN PREPROCESSING???
  ## if (is.null(annot)) {
  ##   warning("[getActiveDSEA] WARNING:: missing drug annotation in PGX file!")
  ##   annot <- read.csv(file.path(FILESX, "cmap/L1000_repurposing_drugs.txt"),
  ##     sep = "\t", comment.char = "#"
  ##   )
  ##   rownames(annot) <- annot$pert_iname
  ## }

  nes[is.na(nes)] <- 0
  qv[is.na(qv)] <- 1
  pv[is.na(pv)] <- 1
  
  ## ## compile results matrix
  jj <- match(toupper(drug), toupper(rownames(annot)))
  annot <- annot[jj, c("moa", "target")]
  dt <- data.frame(drug = drug, NES = nes, pval = pv, padj = qv, annot)
  dt <- dt[order(-dt$NES), ]
    
  if (filter) {
    sel <- which(dt$moa != "" | dt$target != "")
    dt <- dt[sel, , drop = FALSE]
  }

  dsea <- list(table = dt, clust = dr$clust, stats = stats)
  return(dsea)
}

#' Plot drug connectivity as enrichment plots
#'
#' @export
pgx.plotDrugConnectivity <- function(pgx, contrast,
                                     db = "L1000/activity",
                                     drugs = NULL,
                                     nplots = 25) {
  if (!"drugs" %in% names(pgx)) {
    stop("pgx does not have drug enrichment results")
  }

  if (!db %in% names(pgx$drugs)) {
    stop("pgx$drugs does not have database db = ", db)
  }

  res <- pgx$drugs[[db]]  
  metaLINCS::plotDrugConnectivity(
    res, contr=contrast, drugs=drugs, nplots=nplots)
}

#' Plot MOA enrichment as barplot
#'
#' @export
pgx.plotDrugMOA <- function(pgx, contrast,
                            db = "L1000/activity",
                            type=c("drugClass","targetGene")[1],
                            ntop = 20) {
  if (!"drugs" %in% names(pgx)) {
    stop("pgx does not have drug enrichment results")
  }

  if (!db %in% names(pgx$drugs)) {
    stop("pgx$drugs does not have database db = ", db)
  }

  if (!"moa" %in% names(pgx$drugs[[db]])) {
    stop("pgx$drugs missing MOA tables")
    moa <- metaLINCS::computeMoaEnrichment(pgx$drugs[[db]])     
  } else {
    moa <- pgx$drugs[[db]]$moa
  }
  metaLINCS::plotMOA(moa, contr=contrast, ntop=ntop, type=type)
}

#' Create annotation for drug combinations
#'
#' @title Create annotation for drug combinations
#'
#' @param combo Character vector of drug combinations (separated by '+')
#' @param annot0 Data frame with annotation for individual drugs
#'
#' @return Data frame with annotation for the drug combinations
#'
#' @description Creates annotation for drug combinations by combining annotation
#'   from individual drugs.
#'
#' @details This function takes a vector of drug combinations and an annotation
#'   data frame for individual drugs. It splits the combinations into individual
#'   drugs, looks up their annotation, and combines it into annotation for the combos.
#'
#'   For example, if combo is 'DrugA + DrugB', it will look up mode of action (moa)
#'   and targets for DrugA and DrugB, and combine them into moa and targets for
#'   the combination. NA values are removed.
#'
#' @export
pgx.createComboDrugAnnot <- function(combo, annot0) {
  drugs <- strsplit(combo, split = "[+]")
  drug1 <- sapply(drugs, "[", 1)
  drug2 <- sapply(drugs, "[", 2)
  j1 <- match(drug1, rownames(annot0))
  j2 <- match(drug2, rownames(annot0))
  cmoa <- paste(annot0[j1, "moa"], "+", annot0[j2, "moa"])
  ctarget <- paste(annot0[j1, "target"], "+", annot0[j2, "target"])
  cmoa <- gsub("NA [+] NA", "", cmoa)
  ctarget <- gsub("NA [+] NA", "", ctarget)
  annot1 <- data.frame(drug = combo, moa = cmoa, target = ctarget)
  rownames(annot1) <- combo
  return(annot1)
}


#' Returns MOA enrichment matrix from pgx object
#'
#' @export
pgx.getMOAmatrix <- function(pgx, db=1, type=c("drugClass","targetGene")[1]) {
  moa <- pgx$drugs[[db]]$moa
  if(is.null(moa)) {
    message("[pgx.getMOAmatrix] WARNING: pgx object has no MOA results")
    moa <- metaLINCS::computeMoaEnrichment(pgx$drugs[[db]]) 
  }
  mm <- lapply(moa, function(m) m[[type]])
  pp <- lapply(mm, function(m) m$pathway)
  pp <- Reduce(intersect, pp)
  X <- NULL
  if(length(pp)) {
    mm <- lapply(mm, function(m) m[match(pp,m$pathway),,drop=FALSE])
    X <- sapply(mm, function(m) m$NES)
    if(!is.null(X) && nrow(X)) rownames(X) <- pp
  }
  X
}

#' Returns MOA enrichment matrix from pgx object
#'
#' @export
pgx.getDrugMOATable <- function(pgx, contrast, db=1, drugs=NULL,
                            type=c("drugClass","targetGene")[1]) {
  if(is.null(drugs)) {
    if(is.null(pgx$drugs)) {
      message("[pgx.getDrugMOATable] ERROR: pgx object has not drugs results")
      return(NULL)
    }
    drugs <- pgx$drugs
  }
  if(is.null(drugs[[db]]$moa)) {
    message("[pgx.getDrugMOATable] ERROR: pgx$drugs object has not MOA results")
    return(NULL)
  }

  moa <- drugs[[db]]$moa[[contrast]][[type]]
  moa <- moa[order(-abs(moa$NES)), ]
  return(moa)
}


#' @export
pgx.plotMOAactivationMap <- function(pgx,
                                     dmethod = 1,
                                     type=c("drugClass","targetGene")[1],
                                     contrast = NULL,
                                     nterms = 40,
                                     nfc = 20,
                                     normalize = FALSE,
                                     colorbar = FALSE,
                                     rotate = FALSE,
                                     plotlib = "base") {
  if (is.null(pgx$drugs)) {
    return(NULL)
  }

  ## get MOA matrix
  M <- pgx.getMOAmatrix(pgx, db=dmethod, type=type)
  res <- pgx$drugs[[dmethod]]
  res$X <- M
  res$Q <- M*0  

  plt <- NULL  
  if(plotlib == "plotly") {
    plt <- metaLINCS.plotlyActivationMap(
      res, contrast=contrast, nterms=nterms, nfc=nfc,
      normalize = normalize, drugs = pgx$drugs,
      colorbar = colorbar, rotate = rotate)
  } else {    
    metaLINCS::plotActivationMap(
      res, nterms=nterms, nfc=nfc, rot = !rotate)    
  }
  return(plt)
}


#' @export
pgx.plotDrugActivationMap <- function(pgx,
                                      dmethod = 1,
                                      contrast = NULL,
                                      nterms = 40,
                                      nfc = 20,
                                      normalize = FALSE,
                                      drugs = NULL,
                                      colorbar = FALSE,
                                      rotate = FALSE,
                                      plotlib = "plotly") {
  if (is.null(pgx$drugs)) {
    return(NULL)
  }
  res <- pgx$drugs[[dmethod]]

  if(plotlib == "plotly") {
    metaLINCS.plotlyActivationMap(
      res, contrast=contrast, nterms=nterms, nfc=nfc,
      normalize = normalize, drugs = drugs,
      colorbar = colorbar, rotate = rotate)
  } else {
    metaLINCS::plotActivationMap(
      res, nterms=nterms, nfc=nfc, rot = rotate)    
  }
}


## This should perhaps go to the metaLINCS package...
metaLINCS.plotlyActivationMap <- function(res, contrast = NULL,
                                          nterms=40, nfc=20,
                                          normalize = FALSE,
                                          drugs = NULL,
                                          colorbar = FALSE,
                                          rotate = FALSE) {   

  nes <- res$X
  qv <- res$Q  
  ctx <- colnames(nes)
  ctx <- sort(ctx[!grepl("^IA:", ctx)])
  nes <- nes[, ctx, drop = FALSE]
  qv <- qv[, ctx, drop = FALSE]
  
  score <- nes * (1 - qv)**2
  score[is.na(score)] <- 0

  ## sort by score
  if(is.null(contrast)) contrast <- colnames(score)
  ss <- rowMeans(score[, contrast,drop=FALSE]**2, na.rm=TRUE)
  score <- score[order(-ss), , drop = FALSE] 
    
  ## filter with table selection/search
  if (is.null(drugs)) {
    ii <- intersect(drugs, rownames(score))
    if(length(ii)) {
      score <- score[ii, , drop = FALSE]
    }
  }
  if (nrow(score) <= 1) {
    return(NULL)
  }
  
  score <- head(score, nterms) ## max number of terms
  score <- score[, head(order(-colSums(score**2)), nfc), drop = FALSE] ## max contr
  score <- score + 1e-3 * matrix(rnorm(length(score)), nrow(score), ncol(score))
  
  if (normalize) {
    score <- t(t(score) / (1e-8 + sqrt(colMeans(score**2))))
  }
  score <- sign(score) * abs(score)**3 ## fudging
  score <- score / (1e-8 + max(abs(score), na.rm = TRUE))
  
  if (NCOL(score) > 1) {
    d1 <- dist(score) ## euclidean
    d2 <- dist(t(score))
    d1[is.na(d1)] <- mean(d1,na.rm=TRUE)
    d2[is.na(d2)] <- mean(d2,na.rm=TRUE)
    ii <- hclust(d1)$order
    jj <- hclust(d2)$order
    score <- score[ii, jj, drop = FALSE]
  } else {
    score <- score[order(-score[, 1]), , drop = FALSE]
  }
  score <- score[nrow(score):1, , drop = FALSE]
  
  if(rotate) {
    score <- t(score)
  }

  colnames(score) <- substring(colnames(score), 1, 30)
  rownames(score) <- substring(rownames(score), 1, 50)
  color.scale <- list(
    list(0, "#3a5fcd"),
    list(0.25, "#ebeffa"),
    list(0.5, "white"),
    list(0.66, "#faeeee"),
    list(0.83, "#ebbbbb"),
    list(1, "#cd5555")
  )
  x_axis <- colnames(score)
  y_axis <- rownames(score)
  fig <- plotly::plot_ly(
    x = x_axis, y = y_axis,
    z = score, type = "heatmap",
    colorscale = color.scale,
    showscale = colorbar,
    zmin = -1, zmax = 1
  )
  return(fig)
}
