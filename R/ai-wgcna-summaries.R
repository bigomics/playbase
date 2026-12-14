##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##

# =============================================================================
# Durable per-module WGCNA AI summaries
# =============================================================================
#
# These are distinct from the multi-module WGCNA *report* (ai-report-wgcna.R):
# one short summary per co-expression module, precomputed at compute time and
# stored so the board can render them instantly instead of calling the LLM live.
#
# Storage (sibling of the report slots, keyed by module name):
#   pgx$ai$wgcna$extras$<module>
#   pgx$ai$wgcna_mox$extras$<module>       (module names are layer-prefixed,
#                                           e.g. GXblue/MIblue/PXblue, so a flat
#                                           map is collision-free across layers)
# Each entry: list(summary, prompt, usage, model, created_at, edited, edited_at)
#
# The data block is built from the same per-module primitives the report uses
# (extract_module_data / .compute_module_data / .render_module_block), so there
# is a single source of truth and the board keeps no parallel extraction code.


# -----------------------------------------------------------------------------
# Prompt assembly (per module)
# -----------------------------------------------------------------------------

# Is this the WGCNA grey module (unassigned features)? Vectorised. Handles both
# label conventions: colour names ("grey"/"MEgrey"/"gray") and integer labels,
# where WGCNA reserves label 0 (ME0) for the grey/unassigned module -- the same
# convention playbase uses elsewhere via WGCNA::labels2colors().
.wgcna_is_grey <- function(module) {
  is_colour_grey <- grepl("gr[ae]y$", tolower(module))
  suffix <- suppressWarnings(as.integer(sub("^ME", "", module)))
  is_label0_grey <- !is.na(suffix) & suffix == 0L
  is_colour_grey | is_label0_grey
}

# Ad-hoc, omics-adapted note for the grey module. The grey module is not a true
# co-expression module, so we do not run the biological-interpretation data
# block on it; we inject a short neutral note instead. Substitution goes through
# the omicsai backend (never hand-rolled string assembly), and modality nouns
# come from omicsai_datatype_vocab() so the wording adapts to transcriptomics /
# proteomics / metabolomics / methylomics.
.wgcna_grey_data_block <- function(wgcna, module, vocab) {
  n_genes <- length(wgcna$me.genes[[module]])
  # Name the module by its colour (MEgrey), matching how non-grey blocks label
  # ME_color, even when the stored key is an integer label such as ME0.
  me_color <- display_module(module, wgcna)
  omicsai::omicsai_substitute_template(
    paste(
      "Module {{ME_color}} is the WGCNA grey module. In weighted",
      "gene co-expression network analysis the grey module is not a genuine",
      "co-expression module: it is the container for the {{n_genes}}",
      "{{features}} that could not be confidently assigned to any module and",
      "therefore has no coherent eigengene, trait association, or enrichment",
      "signature. Summarise it in two to three sentences as unassigned",
      "background {{features}}, and explicitly avoid inferring any biological",
      "function, pathway, or trait relevance for this module.",
      sep = " "
    ),
    list(
      ME_color = me_color,
      n_genes = as.character(n_genes),
      features = vocab$features %||% "features"
    )
  )
}

# Build the system+board prompt for one module's summary. Mirrors the live board
# card (summary_prompt with an interpretation context) but takes an
# already-rendered/lazy data block so grey and non-grey share one path. `context`
# selects the WGCNA-flavour interpretation fragment (standard / consensus /
# preservation / multiomics), so every flavour routes through this one assembler.
.wgcna_summary_build_prompt <- function(data_block, vocab, species,
                                        context = "wgcna/wgcna_interpretation") {
  prompt <- omicsai::summary_prompt(
    role    = omicsai::frag("system_base", vocab),
    task    = NULL,
    species = species,
    context = omicsai::frag(context, vocab),
    data    = data_block
  )
  omicsai::build_prompt(prompt)
}

# Shape one LLM result into a durable extras entry.
.wgcna_summary_entry <- function(res, ai) {
  list(
    summary    = res$report,
    prompt     = res$prompt,
    usage      = res$usage,
    model      = ai$llm_model,
    created_at = as.numeric(Sys.time()),
    edited     = FALSE,
    edited_at  = ""
  )
}

# Build the module data block for one module: the grey note for grey modules,
# otherwise the rendered per-module template. `md` is the precomputed
# .compute_module_data() element (recomputed for a single module when absent).
.wgcna_module_data_block <- function(wgcna, pgx, module, vocab, md = NULL) {
  if (.wgcna_is_grey(module)) {
    return(.wgcna_grey_data_block(wgcna, module, vocab))
  }
  if (is.null(md)) md <- .compute_module_data(wgcna, pgx, module)[[module]]
  .render_module_block(md, module, wgcna)
}

# Generate one module's summary entry. `md` is the precomputed
# .compute_module_data() element for this module (NULL for grey, which does not
# use a data block). `wgcna` must already have annotation + stats filled.
.wgcna_one_module_summary <- function(pgx, wgcna, module, ai, vocab, species, md = NULL) {
  data_block <- .wgcna_module_data_block(wgcna, pgx, module, vocab, md = md)
  bp <- .wgcna_summary_build_prompt(data_block, vocab, species)
  res <- .ai_report_run_prompt(bp, ai)
  .wgcna_summary_entry(res, ai)
}


# -----------------------------------------------------------------------------
# Slot-level generation (one single-omics WGCNA object -> named extras list)
# -----------------------------------------------------------------------------

# Summarise every module of a single-omics WGCNA object. `existing` carries
# forward already-stored entries; unless ai$force is TRUE, present modules are
# kept as-is (this also preserves user-edited summaries). Grey is included.
.wgcna_summarize_modules <- function(pgx, wgcna, ai, existing = NULL, annot = NULL) {
  wgcna <- wgcna.ensureStats(wgcna)
  # Multi-omics layers carry no per-layer annotation; inject the parent object's
  # annotation (or pgx$genes) so symbol/function resolution works per layer.
  if (is.null(wgcna$annot)) wgcna$annot <- annot %||% pgx$genes

  modules <- names(wgcna$me.genes)
  if (length(modules) == 0) return(existing %||% list())

  out <- existing %||% list()
  vocab   <- omicsai::omicsai_datatype_vocab(pgx$datatype)
  species <- omicsai::omicsai_species_prompt(pgx$organism)

  todo <- if (isTRUE(ai$force)) modules else modules[!modules %in% names(out)]
  if (length(todo) == 0) return(out)

  # Compute per-module data once for all non-grey todo modules (shares top/M).
  nongrey <- todo[!.wgcna_is_grey(todo)]
  md_all <- if (length(nongrey) > 0) {
    .compute_module_data(wgcna, pgx, nongrey)
  } else {
    list()
  }

  for (mod in todo) {
    out[[mod]] <- tryCatch(
      .wgcna_one_module_summary(pgx, wgcna, mod, ai, vocab, species, md = md_all[[mod]]),
      error = function(e) {
        msg <- paste0("[pgx.update_wgcna_summaries] module '", mod,
                      "' failed: ", conditionMessage(e))
        if (identical(ai$on_error, "abort")) stop(msg, call. = FALSE)
        if (identical(ai$on_error, "warn")) warning(msg, call. = FALSE)
        else info(msg)
        out[[mod]]  # keep any prior entry on failure
      }
    )
  }
  out
}

# -----------------------------------------------------------------------------
# Public entry points
# -----------------------------------------------------------------------------

#' Build the system + board prompt for one WGCNA module summary.
#'
#' Exposes the exact prompt the durable generator uses, so the board's live and
#' "Regenerate" paths assemble their prompt from playbase (single source of
#' truth) instead of re-deriving module data. The returned parts feed straight
#' into `omicsai::omicsai_config(system_prompt = )` and the AI text card.
#'
#' `board_type` dispatches to a WGCNA-flavour-specific data block and
#' interpretation context: `"standard"` (single-omics), `"multiomics"` (one
#' layer's module plus its cross-omics coordination), `"consensus"` (trait links
#' preserved across groups), and `"preservation"` (whether a reference module
#' reproduces in the test group). Each non-standard flavour has a different
#' object shape and dedicated extractors.
#'
#' @param pgx PGX object (organism, datatype, annotation fallback).
#' @param wgcna A WGCNA object: a standard slot for `"standard"`, a full
#'   multi-omics object (`pgx$wgcna_mox`) for `"multiomics"`, a consensus object
#'   for `"consensus"`, a preservation object for `"preservation"`.
#' @param module Module name such as `"MEblue"` / `"GXblue"`.
#' @param annot Optional annotation table; used when `wgcna$annot` is absent
#'   (standard only).
#' @param board_type One of `"standard"`, `"multiomics"`, `"consensus"`,
#'   `"preservation"`.
#' @return `list(system = <character>, board = <character>)`.
#' @export
wgcna.module_summary_prompt <- function(pgx, wgcna, module, annot = NULL,
                                        board_type = c("standard", "multiomics",
                                                       "consensus",
                                                       "preservation")) {
  board_type <- match.arg(board_type)
  if (identical(board_type, "multiomics")) {
    return(.wgcna_multiomics_prompt(pgx, wgcna, module))
  }
  if (identical(board_type, "consensus")) {
    return(.wgcna_consensus_prompt(pgx, wgcna, module))
  }
  if (identical(board_type, "preservation")) {
    return(.wgcna_preservation_prompt(pgx, wgcna, module))
  }
  wgcna <- wgcna.ensureStats(wgcna)
  if (is.null(wgcna$annot)) wgcna$annot <- annot %||% pgx$genes
  vocab   <- omicsai::omicsai_datatype_vocab(pgx$datatype)
  species <- omicsai::omicsai_species_prompt(pgx$organism)
  data_block <- .wgcna_module_data_block(wgcna, pgx, module, vocab)
  .wgcna_summary_build_prompt(data_block, vocab, species)
}

#' Find the multi-omics WGCNA layer that owns a (layer-prefixed) module.
#'
#' Module names in a `wgcna_mox` object are layer-prefixed and globally unique
#' (e.g. `GXblue` in the `gx` layer). Returns the layer sub-object that contains
#' the module, or `NULL` if none does.
#'
#' @param mox A multi-omics WGCNA object with a `$layers` list.
#' @param module Layer-prefixed module name.
#' @return The single-omics layer object, or `NULL`.
#' @export
wgcna.mox_layer_for_module <- function(mox, module) {
  if (is.null(mox$layers)) return(NULL)
  for (ln in names(mox$layers)) {
    if (module %in% names(mox$layers[[ln]]$me.genes)) return(mox$layers[[ln]])
  }
  NULL
}

#' Precompute durable per-module AI summaries for a PGX object.
#'
#' Iterates the standard (`pgx$wgcna`) and multi-omics (`pgx$wgcna_mox`, per
#' layer x module) WGCNA slots and stores one summary per module under
#' `pgx$ai$<slot>$extras$<module>`, alongside the existing report slots.
#' Consensus and Preservation are intentionally excluded: their objects are
#' computed live in the board from user input and are handled ephemerally.
#'
#' Existing entries are preserved unless `ai$force` is TRUE (which regenerates
#' all), so a compute-time refresh never clobbers user-edited summaries.
#'
#' @param pgx PGX object.
#' @param ai Report-generation options; `NULL` returns `pgx` unchanged.
#' @return PGX object with `pgx$ai$wgcna$extras` / `pgx$ai$wgcna_mox$extras`
#'   populated where those slots exist.
#' @export
pgx.update_wgcna_summaries <- function(pgx, ai = NULL) {
  if (is.null(ai)) return(pgx)
  ai <- .ai_resolve_defaults(ai)
  if (is.null(pgx$ai)) pgx$ai <- list()

  if (!is.null(pgx$wgcna)) {
    info("[pgx.update_wgcna_summaries] summarising standard WGCNA modules...")
    pgx$ai$wgcna$extras <- .wgcna_summarize_modules(
      pgx, pgx$wgcna, ai,
      existing = pgx$ai$wgcna$extras
    )
    pgx$ai$wgcna$extras <- .wgcna_add_module_titles(
      pgx, pgx$wgcna, pgx$ai$wgcna$extras, ai
    )
  }

  if (!is.null(pgx$wgcna_mox)) {
    info("[pgx.update_wgcna_summaries] summarising multi-omics WGCNA modules...")
    pgx$ai$wgcna_mox$extras <- .wgcna_mox_summarize(
      pgx, pgx$wgcna_mox, ai,
      existing = pgx$ai$wgcna_mox$extras
    )
    pgx$ai$wgcna_mox$extras <- .wgcna_add_module_titles(
      pgx, pgx$wgcna_mox, pgx$ai$wgcna_mox$extras, ai
    )
  }

  pgx
}

# Attach short module descriptions to a slot's extras. Titles are derived from
# the summaries that were just generated, so they are a finishing touch rather
# than the deliverable.
#
# `on_error` is applied in two places, each for what only it can see:
# - wgcna.create_module_titles() (ask_title) sees each provider error and, under
#   "abort", re-raises it; otherwise it records that module's title as NA.
# - this wrapper sees that re-raised error and lets it propagate unchanged, so
#   the caller gets the provider's own failure rather than a re-wrapped one.
#   Under "warn"/"skip" nothing normally reaches it; if something else raises,
#   it is reported per policy and the summaries are kept as generated.
.wgcna_add_module_titles <- function(pgx, wgcna, extras, ai) {
  if (is.null(extras) || length(extras) == 0) return(extras)
  ## add short module descriptions (note: perhaps we should add in summary)
  descr <- tryCatch(
    wgcna.create_module_titles(
      wgcna, ai$llm_model, extras = extras, from = "extras", ai = ai
    ),
    error = function(e) {
      ## an "abort" from ask_title propagates unchanged; anything else here is
      ## an unexpected failure and is reported without discarding summaries
      if (identical(ai$on_error, "abort")) stop(e)
      msg <- paste0("[pgx.update_wgcna_summaries] module titles failed: ",
                    conditionMessage(e))
      if (identical(ai$on_error, "warn")) warning(msg, call. = FALSE) else info(msg)
      NULL
    }
  )
  if (is.null(descr)) return(extras)
  for (m in names(descr)) {
    if (is.na(descr[[m]])) next
    if (is.null(extras[[m]])) next
    extras[[m]]$title <- descr[[m]]
  }
  extras
}

#' Create 3-6 word AI-generated descriptions of WGCNA modules using
#' available summary or from GSEA analysis. Note: this is not a module
#' summary, just a short description of the module (e.g. to use as
#' title).
#'
#' @param wgcna WGCNA result object (used for the GSEA fallback only).
#' @param model LLM model id passed to \code{omicsai::omicsai_config()}.
#' @param extras Named list of module summaries (e.g.
#'   \code{pgx$ai$wgcna$extras} or \code{pgx$ai$wgcna_mox$extras}), each with a
#'   \code{$summary} field.
#' @param from Either \code{"extras"} (use \code{extras}) or anything else to
#'   fall back to \code{wgcna$gsea}.
#' @param ai Optional resolved AI options (from \code{.ai_resolve_defaults()});
#'   its credential and timeout settings are reused for the title calls.
#' @return A named character vector of titles, \code{NULL} when there is nothing
#'   to title, or \code{NA} for an individual module whose call failed. A
#'   provider failure is recorded as \code{NA}, never raised: titles are a
#'   cosmetic addition to summaries that have already been produced.
wgcna.create_module_titles <- function(wgcna, model, extras=NULL, from="extras",
                                       ai = NULL) {
  desc <- character(0)
  has.extras <- !is.null(extras)

  cc <- paste(
    "Create a title describing the overall biological function in 3-6 words.",
    "Just in plain text, no markup. Just title. Input:",
    collapse = " "
  )
  if(!(from == "extras" && has.extras) && is.null(wgcna$gsea)) {
    message("[wgcna.create_module_titles] ERROR. No module summaries found.")
    return(NULL)
  }

  if (!requireNamespace("omicsai", quietly = TRUE)) {
    message("[wgcna.create_module_titles] omicsai package required for titles.")
    return(NULL)
  }
  ## The title prompt shares the report conditions (credentials, deadline,
  ## retries) so a BYOK key or a short timeout set for the summaries applies
  ## here too, instead of silently reaching for the deployment's own key.
  cfg_args <- list(model = model)
  if (!is.null(ai)) {
    cfg_args$credentials     <- ai$credentials
    cfg_args$timeout_seconds <- ai$timeout_seconds
    cfg_args$retries         <- ai$retries
  }
  cfg <- do.call(omicsai::omicsai_config, cfg_args)

  ask_title <- function(question) {
    ## omicsai returns an `omicsai_result` whose `$text` is the answer; a plain
    ## string is accepted too so a different backend does not lose the title.
    ans <- tryCatch({
      res <- omicsai::omicsai_gen_text(question, config = cfg)
      if (is.character(res)) res else res$text
    }, error = function(e) {
      ## This is the only place each provider error is visible, so `on_error`
      ## decides here: "abort" re-raises (the wrapper then lets it through
      ## unchanged), "warn"/"skip" record the module's title as NA so the
      ## summaries already generated are kept.
      if (!is.null(ai) && identical(ai$on_error, "abort")) stop(e)
      message("[wgcna.create_module_titles] title generation failed: ",
              conditionMessage(e))
      NULL
    })
    ## omicsai also signals some failures by returning no text or an
    ## "Error: ..." string rather than throwing (an unreachable provider, a bad
    ## key); either way there is no title to record.
    if (is.null(ans) || length(ans) == 0) return(NA_character_)
    ans <- trimws(paste(ans, collapse = " "))
    if (!nzchar(ans) || identical(ans, "NA") || grepl("^Error:", ans)) {
      return(NA_character_)
    }
    ans
  }

  if(from == "extras" && has.extras) {
    message("creating titles using summaries in extras")
    for(m in names(extras)) {
      summ <- extras[[m]]$summary
      desc[m] <- ask_title(paste(cc, paste(summ %||% "", collapse = " ")))
    }
  } else {
    message("creating titles using gsea results")
    for(m in names(wgcna$me.genes)) {
      gsea <- wgcna$gsea[[m]]
      ## A module can be in me.genes but missing from gsea (or have an empty
      ## table). Titling off an empty prompt would ask the model to invent a
      ## function, so such a module is left untitled.
      topsets <- if (is.null(gsea)) NULL else utils::head(rownames(gsea), 100)
      if (length(topsets) == 0) {
        desc[m] <- NA_character_
        next
      }
      topsets <- gsub(".*[:]|\\(.*","",topsets)
      topsets <- paste0(trimws(topsets), collapse="; ")
      if (!nzchar(trimws(topsets))) {
        desc[m] <- NA_character_
        next
      }
      desc[m] <- ask_title(paste(cc, topsets))
    }
  }

  return(desc)
}

