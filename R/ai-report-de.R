##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

# =============================================================================
# Differential-expression AI report
# =============================================================================

.de_annotate_genes <- function(pgx, features) {
  annot <- pgx$genes
  out <- data.frame(feature = features, symbol = features, title = "",
                    stringsAsFactors = FALSE)
  if (is.null(annot) || !nrow(annot)) return(out)

  idx <- match(features, rownames(annot))
  if ("symbol" %in% colnames(annot)) {
    symbols <- as.character(annot[idx, "symbol"])
    keep <- !is.na(symbols) & nzchar(symbols)
    out$symbol[keep] <- symbols[keep]
  }
  title_col <- intersect(c("gene_title", "gene_name", "description"),
                         colnames(annot))[1]
  if (!is.na(title_col)) {
    titles <- as.character(annot[idx, title_col])
    titles[is.na(titles)] <- ""
    out$title <- titles
  }
  out
}

.de_gene_table <- function(pgx, mx, direction, n = 12L) {
  keep <- is.finite(mx$meta.fx) & is.finite(mx$meta.q)
  keep <- keep & if (direction == "up") mx$meta.fx > 0 else mx$meta.fx < 0
  candidates <- which(keep)
  if (!length(candidates)) return(data.frame())

  ord <- candidates[order(mx$meta.q[candidates], -abs(mx$meta.fx[candidates]),
                          na.last = TRUE)]
  ord <- head(ord, n)
  info <- .de_annotate_genes(pgx, rownames(mx)[ord])

  qmat <- as.matrix(mx$q)
  fcmat <- as.matrix(mx$fc)
  support <- rowSums(qmat[ord, , drop = FALSE] < 0.05, na.rm = TRUE)
  sign_consistent <- rowMeans(
    sign(fcmat[ord, , drop = FALSE]) == sign(mx$meta.fx[ord]),
    na.rm = TRUE
  )

  data.frame(
    gene = info$symbol,
    annotation = info$title,
    logFC = omicsai::omicsai_format_num(mx$meta.fx[ord], 3L),
    q = omicsai::omicsai_format_pvalue(mx$meta.q[ord]),
    ## avg.1 is the side of the contrast assigned +1 (logFC > 0 = elevated
    ## there); avg.0 is the side assigned -1 (the reference). Name the columns
    ## after those sides, not after position: the "first" named group in the
    ## contrast title is whichever level `table()` sorts first, so labelling
    ## avg.1 as "second" states the direction backwards whenever that group
    ## sorts after the reference.
    avg_up = omicsai::omicsai_format_num(mx$avg.1[ord], 3L),
    avg_down = omicsai::omicsai_format_num(mx$avg.0[ord], 3L),
    significant_methods = paste0(support, "/", ncol(qmat)),
    sign_agreement = paste0(round(100 * sign_consistent), "%"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

# Describe the two sides of a contrast in the direction it was fitted, so the
# report can state which group a positive logFC belongs to. `meta.fx` > 0 means
# the feature is elevated on the +1 side of contr.matrix (samples summarised in
# mx$avg.1) relative to the -1 side (mx$avg.0). The plain "a vs b" group listing
# is alphabetical via table(), which can put the reference first and so reads as
# the opposite direction; this states the fitted direction explicitly.
.de_contrast_direction <- function(pgx, contrast) {
  fallback <- .ai_report_get(pgx, "contrast_groups", contrast = contrast)
  cm <- pgx$model.parameters$contr.matrix
  if (is.null(cm) || is.null(contrast) || !contrast %in% colnames(cm)) {
    return(fallback)
  }
  cm <- cm[, contrast]
  if (!all(cm %in% c(-1, 0, 1)) || !any(cm > 0) || !any(cm < 0)) return(fallback)
  ## single-column frames come back as bare vectors, so index by position
  labels <- pgx$contrasts[[contrast]]
  if (length(labels) != length(cm)) return(fallback)
  keep <- !is.na(labels) & nzchar(labels)
  labels <- as.character(labels[keep])
  side <- as.numeric(cm[keep])
  top <- function(vals) {
    tab <- sort(table(vals), decreasing = TRUE)
    if (!length(tab)) return(NA_character_)
    names(tab)[1]
  }
  up <- top(labels[side > 0])
  down <- top(labels[side < 0])
  if (is.na(up) || is.na(down) || identical(up, down)) return(fallback)
  paste0("up = ", up, " (positive logFC, avg_up) ; down = ", down,
         " (negative logFC, avg_down). ", fallback)
}

.de_contrast_summary <- function(pgx, slice) {
  rows <- lapply(names(slice$meta), function(contrast) {
    mx <- slice$meta[[contrast]]
    good <- is.finite(mx$meta.fx) & is.finite(mx$meta.q)
    significant <- good & mx$meta.q < 0.05
    data.frame(
      contrast = contrast,
      modeled_groups = .de_contrast_direction(pgx, contrast),
      tested = sum(good),
      significant = sum(significant),
      up = sum(significant & mx$meta.fx > 0),
      down = sum(significant & mx$meta.fx < 0),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.de_cross_contrast_table <- function(pgx, slice, n = 35L) {
  contrasts <- names(slice$meta)
  features <- rownames(slice$meta[[1]])
  fx <- sapply(slice$meta, function(mx) mx$meta.fx)
  q <- sapply(slice$meta, function(mx) mx$meta.q)

  if (is.null(dim(fx))) {
    fx <- matrix(fx, ncol = 1L, dimnames = list(features, contrasts))
    q <- matrix(q, ncol = 1L, dimnames = list(features, contrasts))
  } else {
    rownames(fx) <- features
    rownames(q) <- features
  }

  sig_count <- rowSums(q < 0.05, na.rm = TRUE)
  score <- sig_count * 10 + apply(abs(fx), 1L, max, na.rm = TRUE)
  keep <- head(order(score, decreasing = TRUE), n)
  info <- .de_annotate_genes(pgx, rownames(fx)[keep])
  formatted <- apply(fx[keep, , drop = FALSE], c(1L, 2L),
                     omicsai::omicsai_format_num, digits = 3L)

  data.frame(
    gene = info$symbol,
    significant_contrasts = sig_count[keep],
    formatted,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.de_contrast_detail <- function(pgx, slice, ntop, feature = "gene") {
  labels <- c(gene = feature)
  details <- vapply(names(slice$meta), function(contrast) {
    mx <- slice$meta[[contrast]]
    up <- .de_gene_table(pgx, mx, "up", n = ntop)
    down <- .de_gene_table(pgx, mx, "down", n = ntop)
    up_table <- if (nrow(up)) {
      paste(omicsai::omicsai_format_mdtable(up, col_labels = labels), collapse = "\n")
    } else {
      "(none)"
    }
    down_table <- if (nrow(down)) {
      paste(omicsai::omicsai_format_mdtable(down, col_labels = labels), collapse = "\n")
    } else {
      "(none)"
    }
    paste0(
      "## ", contrast, "\n\n",
      "Modeled groups: ", .de_contrast_direction(pgx, contrast), "\n\n",
      "### Reliable upregulated markers\n\n",
      up_table, "\n\n",
      "### Reliable downregulated markers\n\n",
      down_table
    )
  }, character(1))
  paste(details, collapse = "\n\n---\n\n")
}

de_build_report_tables <- function(slice, pgx, ntop = 50L, cross_n = 50L) {
  if (!requireNamespace("omicsai", quietly = TRUE)) {
    stop("omicsai package required for AI report generation", call. = FALSE)
  }
  contrasts <- names(slice$meta %||% list())
  if (!length(contrasts)) {
    stop("DE report requires at least one contrast", call. = FALSE)
  }

  vocab <- omicsai::omicsai_datatype_vocab(pgx$datatype)
  feature <- vocab$feature

  sample_metadata <- .ai_report_get(pgx, "sample_metadata")
  contrast_summary <- .de_contrast_summary(pgx, slice)
  cross_contrast <- .de_cross_contrast_table(pgx, slice, n = cross_n)
  contrast_detail <- .de_contrast_detail(pgx, slice, ntop = ntop,
                                         feature = feature)
  params <- c(list(
    experiment_info = .ai_report_get(
      pgx, "experiment_info",
      slice = slice,
      n_contrasts = length(contrasts),
      fallback = "(unnamed)"
    ),
    contrast_summary_table = paste(
      omicsai::omicsai_format_mdtable(contrast_summary), collapse = "\n"
    ),
    cross_contrast_table = paste(
      omicsai::omicsai_format_mdtable(
        cross_contrast, col_labels = c(gene = feature)), collapse = "\n"
    ),
    contrast_detail = contrast_detail
  ), vocab)

  template <- omicsai::omicsai_load_template(
    .ai_report_prompt_path("de", "de_report_data.md")
  )
  list(
    text = omicsai::omicsai_substitute_template(template, params),
    data = list(
      sample_metadata = sample_metadata,
      contrast_summary = contrast_summary,
      cross_contrast = cross_contrast
    )
  )
}

de_build_methods <- function(slice, pgx) {
  build_report_methods("de", "de_methods.md",
                       params = .methods_params(pgx, slice, "de"))
}

#' Assemble the differential-expression report prompt.
#' @keywords internal
de_assemble_prompt <- function(slice, pgx, ai) {
  if (!requireNamespace("omicsai", quietly = TRUE)) {
    stop("omicsai package required for AI report generation", call. = FALSE)
  }
  ntop <- min(as.integer(ai$ntop), 50L)
  data_block <- de_build_report_tables(slice, pgx, ntop = ntop)$text
  .ai_report_build_prompt(pgx, "de", data_block)
}

#' Build the LLM jobs for the differential-expression report.
#' @keywords internal
ai.de.build_jobs <- function(pgx, slice, ai) {
  contrasts <- names(slice$meta %||% list())
  if (!length(contrasts)) {
    message("[ai.de.build_jobs] no contrasts in pgx$gx.meta$meta -- skipping")
    return(NULL)
  }
  methods_text <- de_build_methods(slice, pgx)
  list(.ai_report_job(
    module = "de", slot = "de",
    bp = de_assemble_prompt(slice, pgx, ai),
    finalize = function(report) paste(report, methods_text, sep = "\n\n")
  ))
}

ai.de.create_report <- function(pgx, slice, ai) {
  .ai_report_create_report_compat("de", pgx, slice, ai)
}
