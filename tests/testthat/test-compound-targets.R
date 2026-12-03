test_that("compound target inputs are validated before querying", {
  expect_error(get_pubchem_targets(character()), "non-empty")
  expect_error(get_pubchem_targets(c("CCO", NA_character_)), "non-empty")
  expect_error(get_pubchem_targets(NA_character_), "non-empty")
  expect_error(get_pubchem_targets(" "), "non-empty")
  expect_error(get_pubchem_targets(c("CCO", " ")), "non-empty")
  expect_error(get_pubchem_targets(c("2244", "bad"), from = "cid"), "positive PubChem CID")
  expect_error(get_pubchem_targets("2244/JSON", from = "cid"), "positive PubChem CID")
  expect_error(get_pubchem_targets(0, from = "cid"), "positive PubChem CID")
  expect_error(get_pubchem_targets("CCO", taxid = c(9606, 10090)), "taxonomy ID")
  expect_error(get_pubchem_targets("CCO", taxid = NA), "taxonomy ID")
  expect_error(get_pubchem_targets("CCO", activity = NA_character_), "assay outcomes")
  expect_error(get_pubchem_targets("CCO", activity = character()), "assay outcomes")
  expect_error(get_pubchem_targets("CCO", assay_details = NA), "TRUE or FALSE")
  expect_error(get_pubchem_targets("CCO", assay_details = 1), "TRUE or FALSE")
  expect_error(get_pubchem_targets(list("CCO")), "character vector")
  expect_error(get_pubchem_targets(2244), "character vector")
  expect_error(get_pubchem_targets(matrix("CCO")), "vector of identifiers")
  expect_error(get_pubchem_targets("CCO", activity = " "), "assay outcomes")
  expect_error(get_compound_targets("CCO", activity = " "), "assay outcomes")
  expect_error(get_compound_targets("CCO", assay_details = NA), "TRUE or FALSE")
})

test_that("live multi-compound queries return one combined data.frame", {
  skip_if(Sys.getenv("TCMDATA_TEST_PUBCHEM") != "true", "Live PubChem tests are opt-in")
  skip_if_not_installed("httr")

  cids <- c("2244", "3672")
  combined <- get_pubchem_targets(c(cids, cids[1]), from = "cid", taxid = 9606)
  expect_identical(class(combined), "data.frame")
  expect_identical(unique(combined$cid), cids)
  expect_true(all(combined$taxid == 9606))
  info <- attr(combined, "query_info")
  expect_length(info$queries, 2L)
  expect_identical(info$source, "PubChem BioAssay")
  expect_identical(info$input, cids)
  expect_identical(info$from, "cid")
  expect_equal(info$taxid, 9606)
  expect_equal(sum(vapply(info$queries, `[[`, integer(1), "returned")), nrow(combined))
  expect_equal(info$returned, nrow(combined))

  for (cid in cids) {
    single <- get_pubchem_targets(cid, from = "cid", taxid = 9606)
    rows <- combined[combined$cid == cid, , drop = FALSE]
    expect_named(rows, names(single))
    expect_identical(unname(as.matrix(rows)), unname(as.matrix(single)))
  }

  # 混合有结果与空结果的真实结构，检查来源及空表列结构。
  smiles <- c("[He]", "CC(=O)OC1=CC=CC=C1C(=O)O")
  mixed <- get_pubchem_targets(smiles, taxid = 9606)
  expect_identical(unique(mixed$cid), "2244")
  expect_true(all(mixed$input_smiles == smiles[2]))
  expect_equal(nrow(mixed), sum(combined$cid == "2244"))
  expect_equal(attr(mixed, "query_info")$queries[[1]]$returned, 0L)

  empty <- get_pubchem_targets(c("[He]", "[Ne]"), assay_details = TRUE, taxid = 1)
  expect_identical(class(empty), "data.frame")
  expect_equal(nrow(empty), 0L)
  expect_length(attr(empty, "query_info")$queries, 2L)
  expect_true(all(c("assay_description", "assay_protocol", "assay_source") %in% names(empty)))
  cat("\nMerged human Active rows by CID:\n")
  print(table(combined$cid))
})

test_that("live PubChem target queries preserve assay evidence", {
  skip_if(Sys.getenv("TCMDATA_TEST_PUBCHEM") != "true", "Live PubChem tests are opt-in")
  skip_if_not_installed("httr")

  # 直接查询真实数据，不固定随数据库更新变化的记录数量。
  smiles <- "CC(=O)OC1=CC=CC=C1C(=O)O"
  active <- get_pubchem_targets(smiles)
  expect_identical(class(active), "data.frame")
  expect_gt(nrow(active), 0L)
  expect_true(all(active$cid == "2244"))
  expect_true(all(active$input_smiles == smiles))
  expect_true(all(active$activity_outcome == "Active"))
  expect_true(all(!is.na(active$gene_id) | !is.na(active$target_accession)))
  expect_type(active$activity_value_um, "double")

  human <- get_pubchem_targets("2244", from = "cid", taxid = 9606, assay_details = TRUE)
  expected <- active[active$taxid %in% 9606, , drop = FALSE]
  expect_identical(class(human), "data.frame")
  expect_equal(nrow(human), nrow(expected))
  expect_equal(human$aid, expected$aid)
  expect_equal(human$gene_id, expected$gene_id)
  expect_true(all(human$taxid == 9606))
  expect_true(all(is.na(human$input_smiles)))
  expect_true(all(c("assay_description", "assay_protocol", "assay_source") %in% names(human)))
  expect_true(any(!is.na(human$assay_description)))
  expect_true(any(!is.na(human$assay_source)))
  expect_true(all(c("ITGA2B", "ITGB3") %in% human$gene_symbol))

  all_records <- get_pubchem_targets("2244", from = "cid", activity = NULL)
  expect_gte(nrow(all_records), nrow(active))
  expect_true("Inactive" %in% all_records$activity_outcome)
  expect_equal(sum(all_records$activity_outcome %in% "Active"), nrow(active))
  info <- attr(all_records, "query_info")
  expect_equal(info$retrieved, info$after_activity)
  expect_equal(info$after_activity - info$without_target, nrow(all_records))
  expect_equal(info$returned, nrow(all_records))

  # 人类以外的分类限制应返回相同列结构的空表。
  empty <- get_pubchem_targets("2244", from = "cid", taxid = 1, assay_details = TRUE)
  expect_identical(class(empty), "data.frame")
  expect_equal(nrow(empty), 0L)
  expect_named(empty, names(human))
  expect_type(empty$activity_value_um, "double")

  cat(sprintf("\nLive aspirin query: %d active rows; %d human active rows (%d genes); %d target-associated rows across all outcomes.\n",
              nrow(active), nrow(human), length(unique(na.omit(human$gene_id))), nrow(all_records)))
})

test_that("live PubChem errors remain distinct from missing assay data", {
  skip_if(Sys.getenv("TCMDATA_TEST_PUBCHEM") != "true", "Live PubChem tests are opt-in")
  skip_if_not_installed("httr")

  expect_error(get_pubchem_targets("999999999", from = "cid"), "404")
  expect_null(pug_request("compound/cid/999999999/JSON", allow_not_found = TRUE))
  expect_error(pug_request("compound/cid/0/JSON", allow_not_found = TRUE), "400")
})
