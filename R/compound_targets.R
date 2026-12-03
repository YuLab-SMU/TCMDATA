#' Retrieve compound-associated targets from PubChem
#'
#' Retrieve BioAssay target records for SMILES or CIDs and annotate genes
#' and species. Activity refers to the reported assay outcome and does not
#' establish direct binding. Separate assay records are retained.
#'
#' @param x A vector of SMILES strings or PubChem CIDs. Repeated inputs are
#'   queried once, in order of first occurrence.
#' @param from Input type, either \code{"smiles"} or \code{"cid"}.
#' @param taxid NCBI taxonomy ID, e.g. 9606 for human. NULL keeps all species.
#' @param activity Assay outcome(s) to retain, default \code{"Active"}.
#'   Use NULL to keep all outcomes.
#' @param assay_details Include assay description, protocol and source.
#' @seealso [get_chembl_targets()], [get_compound_targets()]
#' @return A data.frame containing compound, target, species, assay, activity
#'   and PubMed identifiers. Activity values are in micromolar. Missing
#'   annotations remain NA; records without a gene or protein target are
#'   excluded. The \code{query_info} attribute records filters and row counts.
#'   Multiple inputs return one combined table, with per-compound query
#'   information in \code{attr(result, "query_info")$queries}.
#'   A successful query with no matching records returns a zero-row data.frame.
#' @importFrom dplyr bind_rows
#' @importFrom stats na.omit
#' @examples
#' \dontrun{
#' targets <- get_pubchem_targets("CC(=O)OC1=CC=CC=C1C(=O)O", taxid = 9606)
#' genes <- unique(na.omit(targets$gene_symbol))
#' targets <- get_pubchem_targets("2244", from = "cid", assay_details = TRUE)
#' targets <- get_pubchem_targets(c("2244", "3672"), from = "cid", taxid = 9606)
#' }
#' @export
get_pubchem_targets <- function(x,
                                from = c("smiles", "cid"),
                                taxid = NULL,
                                activity = "Active",
                                assay_details = FALSE) {
  from <- match.arg(from)
  x <- .validate_target_input(x, from, taxid)
  .validate_pubchem_filters(activity, assay_details)

  if (length(x) > 1L) {
    results <- lapply(x, get_pubchem_targets, from = from, taxid = taxid,
                      activity = activity, assay_details = assay_details)
    out <- do.call(rbind, results)
    rownames(out) <- NULL
    attr(out, "query_info") <- list(
      source = "PubChem BioAssay", endpoint = .pug_base, accessed_at = Sys.time(),
      input = x, from = from, taxid = taxid, activity = activity,
      assay_details = assay_details,
      queries = lapply(results, attr, which = "query_info"), returned = nrow(out)
    )
    return(out)
  }

  cid <- .compound_target_cid(x, from)
  out <- data.frame(
    input_smiles = character(), cid = character(), gene_id = character(),
    gene_symbol = character(), gene_name = character(), target_accession = character(),
    target_name = character(), taxid = integer(), organism = character(),
    aid = character(), sid = character(), panel_member_id = character(),
    assay_name = character(), assay_type = character(), activity_outcome = character(),
    activity_name = character(), activity_value_um = numeric(), pubmed_id = character()
  )
  info <- list(source = "PubChem BioAssay", endpoint = .pug_base,
               accessed_at = Sys.time(), input = x, from = from, cid = cid,
               taxid = taxid, activity = activity, assay_details = assay_details,
               retrieved = 0L, after_activity = 0L, without_target = 0L,
               unknown_taxonomy = 0L, returned = 0L)
  finish <- function(out) {
    if (assay_details && !"assay_description" %in% names(out)) {
      for (name in c("assay_description", "assay_protocol", "assay_source"))
        out[[name]] <- rep(NA_character_, nrow(out))
    }
    info$returned <- nrow(out)
    attr(out, "query_info") <- info
    rownames(out) <- NULL
    out
  }
  response <- pug_request(sprintf("compound/cid/%s/assaysummary/JSON", cid),
                          allow_not_found = TRUE)
  if (is.null(response)) return(finish(out))
  columns <- response$Table$Columns$Column
  cells <- response$Table$Row$Cell
  if (is.null(columns)) stop("PubChem returned an unexpected assay table.")
  if (!length(cells)) return(finish(out))
  if (any(lengths(cells) != length(columns))) stop("PubChem returned incomplete assay rows.")
  records <- as.data.frame(do.call(rbind, cells), stringsAsFactors = FALSE)
  names(records) <- columns
  mapping <- c(cid = "CID", gene_id = "Target GeneID", target_accession = "Target Accession",
               aid = "AID", sid = "SID", panel_member_id = "Panel Member ID",
               assay_name = "Assay Name", assay_type = "Assay Type",
               activity_outcome = "Activity Outcome", activity_name = "Activity Name",
               activity_value_um = "Activity Value [uM]", pubmed_id = "PubMed ID")
  if (!all(mapping %in% columns)) stop("PubChem assay table is missing expected columns.")
  records[records == ""] <- NA_character_
  info$retrieved <- nrow(records)
  if (!is.null(activity)) records <- records[records[["Activity Outcome"]] %in% activity, , drop = FALSE]
  info$after_activity <- nrow(records)
  has_target <- !is.na(records[["Target GeneID"]]) | !is.na(records[["Target Accession"]])
  info$without_target <- sum(!has_target)
  records <- records[has_target, , drop = FALSE]
  if (!nrow(records)) return(finish(out))
  out <- out[rep(NA_integer_, nrow(records)), , drop = FALSE]
  for (name in names(mapping)) out[[name]] <- records[[mapping[[name]]]]
  out$input_smiles <- if (from == "smiles") x else NA_character_
  out$activity_value_um <- as.numeric(out$activity_value_um)

  summaries <- function(ids, domain) {
    ids <- unique(ids[!is.na(ids)])
    pattern <- if (domain == "gene") "^[1-9][0-9]*$" else "^[A-Za-z0-9_.-]+$"
    if (any(!grepl(pattern, ids))) stop("Unexpected PubChem target identifier.")
    namespace <- if (domain == "gene") "geneid" else "accession"
    key <- if (domain == "gene") "Gene" else "Protein"
    batches <- split(ids, ceiling(seq_along(ids) / 50))
    result <- lapply(batches, function(batch) {
      result <- pug_request(sprintf("%s/%s/%s/summary/JSON", domain, namespace,
                                    paste(batch, collapse = ",")))
      result[[paste0(key, "Summaries")]][[paste0(key, "Summary")]]
    })
    as.data.frame(bind_rows(result))
  }
  if (any(!is.na(out$gene_id))) {
    genes <- summaries(out$gene_id, "gene")
    if (!all(c("GeneID", "Symbol", "Name", "TaxonomyID", "Taxonomy") %in% names(genes)))
      stop("PubChem returned an unexpected gene summary.")
    index <- match(out$gene_id, genes$GeneID)
    out$gene_symbol <- genes$Symbol[index]
    out$gene_name <- genes$Name[index]
    out$taxid <- genes$TaxonomyID[index]
    out$organism <- genes$Taxonomy[index]
  }
  protein_only <- is.na(out$gene_id) & !is.na(out$target_accession)
  if (any(protein_only)) {
    proteins <- summaries(out$target_accession[protein_only], "protein")
    if (!all(c("ProteinAccession", "Name", "TaxonomyID", "Taxonomy") %in% names(proteins)))
      stop("PubChem returned an unexpected protein summary.")
    index <- match(out$target_accession[protein_only], proteins$ProteinAccession)
    out$target_name[protein_only] <- proteins$Name[index]
    out$taxid[protein_only] <- proteins$TaxonomyID[index]
    out$organism[protein_only] <- proteins$Taxonomy[index]
  }
  info$unknown_taxonomy <- sum(is.na(out$taxid))
  if (!is.null(taxid)) {
    if (info$unknown_taxonomy)
      warning(info$unknown_taxonomy, " record(s) excluded because target taxonomy is unknown.")
    out <- out[out$taxid %in% taxid, , drop = FALSE]
  }
  if (assay_details && nrow(out)) {
    aids <- unique(out$aid)
    if (anyNA(aids) || any(!grepl("^[1-9][0-9]*$", aids))) stop("Unexpected PubChem AID.")
    batches <- split(aids, ceiling(seq_along(aids) / 20))
    details <- lapply(batches, function(batch) {
      result <- pug_request(sprintf("assay/aid/%s/description/JSON", paste(batch, collapse = ",")))
      descr <- result$PC_AssayContainer$assay$descr
      if (is.null(descr$aid$id)) stop("PubChem returned an unexpected assay description.")
      text <- function(name) {
        if (is.null(descr[[name]])) return(rep(NA_character_, nrow(descr)))
        vapply(descr[[name]], function(value) {
          if (!length(value) || all(is.na(value))) NA_character_ else paste(value, collapse = "\n")
        }, character(1))
      }
      data.frame(aid = as.character(descr$aid$id), assay_description = text("description"),
                 assay_protocol = text("protocol"),
                 assay_source = if (is.null(descr$aid_source$db$name)) NA_character_ else descr$aid_source$db$name)
    })
    details <- as.data.frame(bind_rows(details))
    if (!all(aids %in% details$aid)) stop("PubChem returned incomplete assay descriptions.")
    out <- cbind(out, details[match(out$aid, details$aid), -1, drop = FALSE])
  }
  finish(out)
}

#' Retrieve compound-associated targets from ChEMBL
#'
#' Match SMILES directly in ChEMBL and retrieve IC50, Ki, Kd and EC50 records.
#'
#' @param x Vector of SMILES strings. Repeated inputs are queried once.
#' @param max_nm Maximum standard activity value in nM; default 10000 (10 uM).
#' @param organism Target organism; default \code{"Homo sapiens"}.
#' @seealso [get_pubchem_targets()], [get_compound_targets()]
#' @return A combined data.frame of activity records, with input SMILES,
#'   molecule and target IDs, target names, measurements and assay IDs.
#'   Gene symbols, UniProt accessions and target types are added from ChEMBL
#'   target annotations, with one row per activity, component and gene symbol.
#'   Unavailable annotations remain NA. Complex components share the original
#'   activity ID and measurement. The \code{query_info} attribute records
#'   matched IDs, original \code{activity_records} and expanded \code{returned} counts.
#' @importFrom httr2 request req_url_query req_timeout req_retry resp_status req_error req_perform resp_body_json
#' @importFrom stats setNames
#' @details Uses ChEMBL SMILES flexmatch and the first returned molecule;
#'   multiple matches generate a warning. Measurements must have units nM
#'   and relation \code{"="}. All activity pages are retrieved.
#'   Transient HTTP 500/502/503/504 responses are retried at most twice.
#'   Failed requests stop the call. No matches return an empty data.frame.
#'   Assay associations do not by themselves establish direct binding.
#' @examples
#' \dontrun{
#' smiles <- c("CC(=O)Oc1ccccc1C(=O)O", "Cn1cnc2c1c(=O)n(C)c(=O)n2C")
#' targets <- get_chembl_targets(smiles, max_nm = 10000)
#' }
#' @export
get_chembl_targets <- function(x, max_nm = 10000, organism = "Homo sapiens") {
  x <- .validate_target_input(x, "smiles", NULL)
  .validate_chembl_filters(max_nm, organism)
  empty <- .chembl_empty_targets()
  queries <- vector("list", length(x))

  results <- lapply(seq_along(x), function(i) {
    response <- .chembl_request("molecule.json",
      list(molecule_structures__canonical_smiles__flexmatch = x[i]))
    molecules <- response$molecules
    if (is.null(molecules) || is.null(response$page_meta$total_count))
      stop("Unexpected ChEMBL molecule response.")
    queries[[i]] <<- list(input_smiles = x[i], molecule_chembl_id = NA_character_,
                         matches = response$page_meta$total_count,
                         activity_records = 0L, returned = 0L)
    if (!length(molecules)) {
      if (response$page_meta$total_count != 0L) stop("Incomplete ChEMBL molecule response.")
      return(empty)
    }
    mid <- .chembl_value(molecules[[1]], "molecule_chembl_id")
    if (is.na(mid)) stop("Missing ChEMBL molecule ID.")
    if (response$page_meta$total_count > 1L)
      warning("Multiple ChEMBL matches for ", x[i], "; using ", mid, ".", call. = FALSE)
    queries[[i]]$molecule_chembl_id <<- mid
    query <- list(molecule_chembl_id = mid, target_organism = organism,
                  standard_type__in = "IC50,Ki,Kd,EC50", standard_units = "nM",
                  standard_relation = "=", standard_value__lte = max_nm)
    activities <- .chembl_records("activity", query)
    queries[[i]]$activity_records <<- length(activities)
    if (!length(activities)) return(empty)
    rows <- lapply(activities, function(a) {
      row <- empty[NA_integer_, , drop = FALSE]
      row$input_smiles <- x[i]
      row$molecule_chembl_id <- mid
      row$target_name <- .chembl_value(a, "target_pref_name")
      row$organism <- .chembl_value(a, "target_organism")
      row$standard_value_nM <- as.numeric(.chembl_value(a, "standard_value"))
      row$pchembl_value <- as.numeric(.chembl_value(a, "pchembl_value"))
      for (field in c("target_chembl_id", "activity_id", "assay_chembl_id",
                      "standard_type", "standard_relation", "standard_units",
                      "activity_comment", "data_validity_comment", "document_chembl_id"))
        row[[field]] <- .chembl_value(a, field)
      row$source <- "ChEMBL"
      row
    })
    do.call(rbind, rows)
  })
  out <- do.call(rbind, results)
  activity_records <- nrow(out)
  ids <- unique(out$target_chembl_id[!is.na(out$target_chembl_id)])
  if (length(ids)) {
    annotations <- do.call(rbind, lapply(ids, .chembl_target_annotation))
    columns <- names(out)
    out$.activity_order <- seq_len(nrow(out))
    annotations$.component_order <- seq_len(nrow(annotations))
    fields <- c("gene_symbol", "target_accession", "target_type", "component_id")
    out <- merge(out[, !names(out) %in% fields, drop = FALSE], annotations,
                 by = "target_chembl_id", all.x = TRUE, sort = FALSE)
    out <- out[order(out$.activity_order, out$.component_order), columns, drop = FALSE]
  }
  rownames(out) <- NULL
  for (i in seq_along(x)) queries[[i]]$returned <- sum(out$input_smiles == x[i])
  attr(out, "query_info") <- list(
    source = "ChEMBL", endpoint = "https://www.ebi.ac.uk/chembl/api/data/",
    accessed_at = Sys.time(), max_nm = max_nm, organism = organism,
    queries = queries, activity_records = activity_records, returned = nrow(out)
  )
  out
}

#' Retrieve compound targets by database
#'
#' Query PubChem and/or ChEMBL and keep their assay evidence in separate tables.
#' Records shared by the databases are not independent experimental evidence.
#'
#' @inheritParams get_chembl_targets
#' @inheritParams get_pubchem_targets
#' @param x Vector of SMILES strings, or CIDs for PubChem-only queries.
#' @param source Database to query: \code{"all"} (default), \code{"pubchem"},
#'   or \code{"chembl"}. ChEMBL requires SMILES input.
#' @return A named list of data.frames, with \code{pubchem} and/or \code{chembl}
#'   elements. A single source still returns a list. Use the source-specific
#'   functions to obtain a data.frame directly. Retrieval errors stop the call.
#' @details \code{taxid}, \code{activity} and \code{assay_details} apply to PubChem;
#'   \code{max_nm} and \code{organism} apply to ChEMBL.
#'   Species filters are independent: PubChem defaults to all species, while
#'   ChEMBL defaults to human. For human-only results from both sources, set
#'   \code{taxid = 9606} and \code{organism = "Homo sapiens"}.
#' @seealso [get_pubchem_targets()], [get_chembl_targets()]
#' @examples
#' \dontrun{
#' smiles <- c("CC(=O)Oc1ccccc1C(=O)O", "Cn1cnc2c1c(=O)n(C)c(=O)n2C")
#' targets <- get_compound_targets(smiles, taxid = 9606)
#' head(targets$pubchem)
#' head(targets$chembl)
#' targets <- get_compound_targets("2244", from = "cid", source = "pubchem")
#' }
#' @export
get_compound_targets <- function(x, from = c("smiles", "cid"),
                                 source = c("all", "pubchem", "chembl"), taxid = NULL,
                                 activity = "Active", assay_details = FALSE,
                                 max_nm = 10000, organism = "Homo sapiens") {
  from <- match.arg(from)
  source <- match.arg(source)
  if (source != "pubchem" && from != "smiles")
    stop("ChEMBL requires SMILES; use `from = 'smiles'` or `source = 'pubchem'`.")
  x <- .validate_target_input(x, from, taxid)
  if (source != "pubchem")
    .validate_chembl_filters(max_nm, organism)
  if (source != "chembl")
    .validate_pubchem_filters(activity, assay_details)
  out <- list()
  if (source != "chembl")
    out$pubchem <- get_pubchem_targets(x, from, taxid, activity, assay_details)
  if (source != "pubchem")
    out$chembl <- get_chembl_targets(x, max_nm, organism)
  out
}

.validate_target_input <- function(x, from, taxid) {
  if (!length(x) || anyNA(x))
    stop("`x` must contain non-empty identifiers without missing values.")
  if (!is.character(x) && !(from == "cid" && is.numeric(x) && is.null(dim(x))))
    stop("`x` must be a character vector of SMILES or a character/numeric vector of CIDs.")
  if (!is.null(dim(x))) stop("`x` must be a vector of identifiers.")
  x <- trimws(as.character(x))
  if (!length(x) || anyNA(x) || any(!nzchar(x)))
    stop("`x` must contain non-empty identifiers without missing values.")
  if (from == "cid" && any(!grepl("^[1-9][0-9]*$", x)))
    stop("`x` must be a positive PubChem CID.")
  if (!is.null(taxid) && (length(taxid) != 1L || is.na(taxid) ||
                         !grepl("^[1-9][0-9]*$", as.character(taxid))))
    stop("`taxid` must be a single positive taxonomy ID or NULL.")
  unique(x)
}

.validate_pubchem_filters <- function(activity, assay_details) {
  if (!is.null(activity) && (!is.character(activity) || !length(activity) ||
                            anyNA(activity) || any(!nzchar(trimws(activity)))))
    stop("`activity` must contain non-empty assay outcomes or be NULL.")
  if (!is.logical(assay_details) || length(assay_details) != 1L || is.na(assay_details))
    stop("`assay_details` must be TRUE or FALSE.")
}

.compound_target_cid <- function(x, from) {
  ids <- if (from == "smiles") {
    pug_request("compound/smiles/cids/JSON", method = "POST", body = list(smiles = x))$IdentifierList$CID
  } else {
    pug_request(sprintf("compound/cid/%s/JSON", x))$PC_Compounds$id$id$cid
  }
  cid <- unique(as.character(ids))
  if (length(cid) != 1L || !grepl("^[1-9][0-9]*$", cid))
    stop("Expected one CID; supply an explicit CID if the structure is ambiguous.")
  cid
}

.validate_chembl_filters <- function(max_nm, organism) {
  if (!is.numeric(max_nm) || length(max_nm) != 1L || !is.finite(max_nm) || max_nm <= 0)
    stop("`max_nm` must be a finite positive number.")
  if (!is.character(organism) || length(organism) != 1L || is.na(organism) || !nzchar(trimws(organism)))
    stop("`organism` must be a non-empty organism name.")
}

.chembl_empty_targets <- function() {
  fields <- c(
    "input_smiles", "molecule_chembl_id", "target_chembl_id", "target_name",
    "gene_symbol", "target_accession", "component_id", "target_type", "organism",
    "activity_id", "assay_chembl_id", "standard_type", "standard_relation",
    "standard_value_nM", "standard_units", "pchembl_value", "activity_comment",
    "data_validity_comment", "document_chembl_id", "source")
  out <- as.data.frame(setNames(rep(list(character()), length(fields)), fields))
  for (name in c("standard_value_nM", "pchembl_value")) out[[name]] <- numeric()
  out
}

.chembl_value <- function(record, field) {
  value <- record[[field]]
  if (is.null(value) || !length(value)) return(NA_character_)
  if (length(value) != 1L || is.list(value)) stop("Unexpected ChEMBL field: ", field)
  as.character(value)
}

.chembl_target_annotation <- function(id) {
  if (!grepl("^CHEMBL[1-9][0-9]*$", id)) stop("Unexpected ChEMBL target ID: ", id)
  target <- .chembl_request(paste0("target/", id, ".json"))
  if (!identical(target$target_chembl_id, id)) stop("Unexpected ChEMBL target response: ", id)
  components <- target$target_components
  if (!length(components)) components <- list(NULL)
  do.call(rbind, lapply(components, function(component) {
    synonyms <- Filter(function(s) identical(s$syn_type, "GENE_SYMBOL"),
                       component$target_component_synonyms)
    genes <- unique(vapply(synonyms, .chembl_value, character(1), "component_synonym"))
    genes <- genes[!is.na(genes) & nzchar(genes)]
    if (!length(genes)) genes <- NA_character_
    data.frame(target_chembl_id = id, gene_symbol = genes,
               target_accession = .chembl_value(component, "accession"),
               component_id = .chembl_value(component, "component_id"),
               target_type = .chembl_value(target, "target_type"))
  }))
}

.chembl_request <- function(path, query = list()) {
  req <- request(paste0("https://www.ebi.ac.uk/chembl/api/data/", path))
  req <- do.call(req_url_query, c(list(req), query))
  req <- req_timeout(req, 60)
  req <- req_retry(req, max_tries = 3L,
    is_transient = function(resp) resp_status(resp) %in% c(500L, 502L, 503L, 504L),
    backoff = function(attempt) 2^attempt)
  req <- req_error(req, body = function(resp) paste("ChEMBL endpoint:", path))
  Sys.sleep(0.25)
  response <- req_perform(req)
  resp_body_json(response, simplifyVector = FALSE)
}

.chembl_records <- function(resource, query = list(), page_size = 1000L) {
  query$limit <- page_size
  records <- list()
  total <- NULL
  repeat {
    page <- .chembl_request(paste0(resource, ".json"), query)
    meta <- page$page_meta
    if (is.null(meta$total_count) || is.null(page$activities))
      stop("Unexpected ChEMBL ", resource, " response.")
    if (is.null(total)) total <- meta$total_count
    if (!identical(total, meta$total_count)) stop("ChEMBL record count changed during pagination.")
    rows <- page$activities
    records <- c(records, rows)
    if (length(records) == total) break
    if (!length(rows) || length(records) > total || is.null(meta$`next`))
      stop("Incomplete ChEMBL pagination for ", resource, ".")
    query$offset <- length(records)
  }
  ids <- vapply(records, .chembl_value, character(1), "activity_id")
  if (anyNA(ids) || anyDuplicated(ids)) stop("Missing or repeated ChEMBL record IDs.")
  records
}
