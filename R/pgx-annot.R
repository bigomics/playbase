##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

#' Get probetype annotation for organism and datatype. For multi-omics
#' probe names must be prefixed with data type.
#'
#' Forwards to `playbase.annotation::getProbeAnnotation()`.
#' @export
getProbeAnnotation <- function(organism,
                               probes,
                               datatype,
                               meth_type = NULL,
                               probetype = "",
                               ortholog_species = "Human",
                               annot_table = NULL) {
  playbase.annotation::getProbeAnnotation(
    organism = organism,
    probes = probes,
    datatype = .pgx_pipeline_datatype(datatype),
    meth_type = meth_type,
    probetype = probetype,
    ortholog_species = ortholog_species,
    annot_table = annot_table
  )
}


#' Cleanup annotation
#'
cleanupAnnotation <- function(genes) {
  if (is.null(genes)) {
    return(NULL)
  }

  ## add missing columns if needed, then reorder
  columns <- c(
    "feature", "symbol", "ortholog", "gene_title", ## "gene_biotype",
    ## "map", "pos", "tx_len",
    "chr", "source", "gene_name"
  )
  missing.cols <- setdiff(columns, colnames(genes))
  missing.cols
  for (a in missing.cols) genes[[a]] <- NA
  #  genes <- genes[, columns]
  #  colnames(genes) <- columns

  # gene_name should ALWAYS be assigned to feature for compatibility
  # with gene_name legacy implementation
  genes$gene_name <- genes$feature

  # add space after ; to conform with playbase <= 1.3.2
  genes$gene_title <- gsub(";[ ]*", "; ", genes$gene_title)

  # trim whitespace
  char.cols <- which(sapply(genes, class) == "character")
  for (k in char.cols) {
    genes[[k]] <- trimws(genes[[k]])
  }

  # rename protein-coding to protein_coding to confirm with playbase <= v1.3.2
  ## genes$gene_biotype <- sub("protein-coding", "protein_coding", genes$gene_biotype)

  # replace NA in gene_ortholog by "" to conform with old
  # pgx objects. For collapsing to symbol this is important.
  genes$ortholog[is.na(genes$ortholog)] <- ""
  if (!is.null(genes$human_ortholog)) genes$human_ortholog[is.na(genes$human_ortholog)] <- ""

  # replace NA or empty symbol by "{feature}" so there is always a readable symbol name
  ii <- which(genes$symbol %in% c(NA, "", "-"))
  genes$symbol[ii] <- paste0("{", genes$feature[ii], "}")
  genes$gene_title[ii] <- ""

  # if organism is human, ortholog should be NA (matching old
  # playbase annot). NEED RETHINK (this is not very consistent).
  if (is.null(genes$ortholog)) genes$ortholog <- NA

  ## reorder
  ordered.cols <- c(columns, setdiff(colnames(genes), columns))
  genes <- genes[, ordered.cols]

  ## Attempt: remove "pos", "tx_len"
  ##  keep <- colnames(genes)[!colnames(genes) %in% c("pos", "tx_len")]
  ##  genes <- genes[, keep]

  genes
}


## ================================================================================
## ================== GET ORTHOLOG FUNCTIONS ======================================
## ================================================================================

#' @title Get human ortholog from given symbols of organism by
#'   aggregation of multiple methods. This package needs internet
#'   connection.
#'
#' @description Forwards to `playbase.annotation::getHumanOrtholog()`.
#'
#' @export
getHumanOrtholog <- function(organism, symbols,
                             ortho.methods = c("homologene","gprofiler","babelgene",
                               "gprofiler2","uppercase"),
                             verbose = 1) {
  playbase.annotation::getHumanOrtholog(
    organism = organism,
    symbols = symbols,
    ortho.methods = ortho.methods,
    verbose = verbose
  )
}
#' Return n example features (symbols) for given organism
#' 
#' @export
getExampleFeatures <- function(organism, n=20, db=c("gprofiler","orgdb")) {
  if(organism %in% MAIN_ORGANISMS && length(db)==2) {
    db <- c("orgdb","gprofiler")
  }
  f <- NULL
  for(d in db) {
    if(d == "orgdb") {
      f <- try(getExampleFeatures.ORGDB(organism, n=n, protein.coding=TRUE,
        type="SYMBOL"), silent=TRUE)
    }
    if(d == "gprofiler") {
      f <- try(getExampleFeatures.GPROFILER(organism, n=n), silent=TRUE)
    }
    if(d == "uniprot") {
      f <- try(getExampleFeatures.UNIPROT(organism, n=n), silent=TRUE)
    }
    if(inherits(f,"try-error")) f <- NULL
    if(!is.null(f)) break
  }
  return(f)
}

getExampleFeatures.ORGDB <- function(organism, n, protein.coding=TRUE, type="SYMBOL") {
  organism <- normalizeOrganism(organism)
  orgdb <- getOrgDb(organism, use.ah = NULL)
  if (is.null(orgdb)) {
    message("[getGeneAnnotation.ANNOTHUB] ERROR: orgdb == NULL: ", is.null(orgdb))
    return(NULL)
  } else {
    message(paste0("[getGeneAnnotation.ANNOTHUB] OrgDb for '",organism,"' retrieved..."))
  }

  cols <- c(type, "SYMBOL", "ALIAS", "GENETYPE")
  cols <- intersect(cols, AnnotationDbi::keytypes(orgdb))
  if("SYMBOL" %in% cols) {
    cols <- setdiff(cols, c("ALIAS"))    
  }
  
  ez <- AnnotationDbi::keys(orgdb, keytype="ENTREZID")
  ez <- head( sample(ez), 10*n)
  
  suppressMessages(suppressWarnings(
    annot <- AnnotationDbi::select(
      orgdb,
      keys = ez,
      columns = unique(cols),
      keytype = "ENTREZID"
    )
  ))

  if("GENETYPE" %in% cols && protein.coding) {
    annot <- annot[grep("protein", annot$GENETYPE),]
  }
  symbol.name <- cols[1]
  symbols <- unique(annot[,symbol.name])
  head(symbols, n)
}

getExampleFeatures.GPROFILER <- function(organism, n) {
  species_id <- .map_gprofiler_id(organism)  
  if(is.null(species_id)) {
    message("[getExampleFeatures.GPROFILER] unknown species")
    return(NULL)
  }
  query = c("GO:0008150")  ## biological process
  out <- try(gprofiler2::gconvert(query, organism=species_id,
    mthreshold=Inf, target="ENSG"))
  sample(out$name, n)
}

#' Taxonomy ID for UniProt.ws queries. Prefer our own species table:
#' it's exact and sidesteps species_name strings (e.g. "Cricetulus
#' barabensis_griseus") that don't match UniProt's own species names
#' for pattern search. Returns NULL if not found.
getTaxId.UNIPROT <- function(organism) {
  ## playbase no longer ships its own species table (moved to
  ## playbase.annotation); fall back straight to the live UniProt lookup.
  organism <- normalizeOrganism(organism)
  sp <- try(UniProt.ws::availableUniprotSpecies(pattern = organism), silent = TRUE)
  if (inherits(sp, "try-error") || is.null(sp) || nrow(sp) == 0) return(NULL)
  sp[1, "Taxon Node"]
}

#' Example features (UniProt accessions) for organisms with no OrgDb
#' package and no g:Profiler entry. Last-resort fallback: pulls a random
#' sample of that organism's UniProt.ws keys directly.
getExampleFeatures.UNIPROT <- function(organism, n) {
  if (!requireNamespace("UniProt.ws", quietly = TRUE)) {
    message("[getExampleFeatures.UNIPROT] UniProt.ws not installed; skipping")
    return(NULL)
  }

  taxid <- getTaxId.UNIPROT(organism)
  if (is.null(taxid)) {
    message("[getExampleFeatures.UNIPROT] unknown species")
    return(NULL)
  }
  up <- try(UniProt.ws::UniProt.ws(taxId = taxid), silent = TRUE)
  if (inherits(up, "try-error")) {
    message("[getExampleFeatures.UNIPROT] could not connect for taxId ", taxid)
    return(NULL)
  }
  pp <- UniProt.ws::keys(up, "UniProtKB")
  if (length(pp) == 0) return(NULL)
  sample(pp, min(n, length(pp)))
}

