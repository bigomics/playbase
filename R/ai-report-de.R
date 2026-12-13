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
    avg_positive = omicsai::omicsai_format_num(mx$avg.1[ord], 3L),
    avg_negative = omicsai::omicsai_format_num(mx$avg.0[ord], 3L),
    significant_methods = paste0(support, "/", ncol(qmat)),
    sign_agreement = paste0(round(100 * sign_consistent), "%"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

# Pair the recorded fit weights with the sample labels, by ID rather than row
# position. Neither alphabetical label order nor the display name defines sign.
.de_modeled_groups <- function(pgx, contrast) {
  labels <- pgx$contrasts
  model <- pgx$model.parameters
  # Legacy designs can have group-level contr.matrix rows; exp.matrix is
  # the corresponding sample-level fit matrix when it is stored.
  weights <- model$exp.matrix
  if (!contrast %in% colnames(weights) || is.null(rownames(weights))) {
    weights <- model$contr.matrix
  }
  unknown <- "Direction unavailable (missing signed weights or named groups)"
  if (!contrast %in% colnames(weights) || !contrast %in% colnames(labels) ||
      is.null(rownames(weights)) || is.null(rownames(labels))) return(unknown)

  w <- weights[, contrast]
  groups <- trimws(as.character(labels[match(rownames(weights), rownames(labels)), contrast]))
  positive <- which(is.finite(w) & w > 0)
  negative <- which(is.finite(w) & w < 0)
  used <- c(positive, negative)
  if (!length(positive) || !length(negative) ||
      anyNA(groups[used]) || any(!nzchar(groups[used]))) return(unknown)
  # Old PGX objects can store signed codes instead of names. Do not invent
  # group labels for those objects based on the display name of the contrast.
  named_groups <- unique(groups[used])
  if (all(named_groups %in% c("-1", "0", "1")) && "-1" %in% named_groups) return(unknown)

  describe <- function(idx) {
    counts <- table(groups[idx])
    paste0(names(counts), " (n=", as.integer(counts), ")", collapse = ", ")
  }
  paste0("Positive: ", describe(positive), "; negative: ", describe(negative))
}

.de_contrast_summary <- function(pgx, slice) {
  rows <- lapply(names(slice$meta), function(contrast) {
    mx <- slice$meta[[contrast]]
    good <- is.finite(mx$meta.fx) & is.finite(mx$meta.q)
    significant <- good & mx$meta.q < 0.05
    data.frame(
      contrast = contrast,
      modeled_groups = .de_modeled_groups(pgx, contrast),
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

.de_contrast_detail <- function(pgx, slice, groups, ntop, feature = "gene") {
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
      "Modeled direction: ", groups[[contrast]], "\n\n",
      "### Reliable upregulated markers\n\n",
      up_table, "\n\n",
      "### Reliable downregulated markers\n\n",
      down_table
    )
  }, character(1))
  paste(details, collapse = "\n\n---\n\n")
}

.de_direction_guidance <- function() {
  paste(
    "For simple contrasts, the first named group means the positive-weight side in the evidence below.",
    "Positive logFC means higher on that side; negative logFC means lower, relative to the negative-weight side.",
    "Do not infer direction from the contrast name or assign group-specific changes when direction is unavailable.",
    "The avg_positive and avg_negative columns describe the corresponding sides.",
    "For interaction contrasts (IA:), do not infer the direction of the interaction from pooled logFC or group averages.",
    sep = "\n"
  )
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
  groups <- stats::setNames(contrast_summary$modeled_groups, contrast_summary$contrast)
  contrast_detail <- .de_contrast_detail(pgx, slice, groups, ntop = ntop,
                                         feature = feature)
  contrasts_block <- paste(
    .de_direction_guidance(),
    "",
    paste0("- ", names(groups), ": ", groups, collapse = "\n"),
    sep = "\n"
  )
  params <- c(list(
    experiment_info = .ai_report_get(
      pgx, "experiment_info",
      slice = slice,
      n_contrasts = length(contrasts),
      fallback = "(unnamed)",
      contrasts_block = contrasts_block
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
  bp <- .ai_report_build_prompt(pgx, "de", data_block)
  # The shared interpretation fragment refers to the "first named group".
  # Define that term at the same prompt level as the shared instruction.
  bp$system <- paste(bp$system, "## Contrast direction", .de_direction_guidance(), sep = "\n\n")
  bp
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
