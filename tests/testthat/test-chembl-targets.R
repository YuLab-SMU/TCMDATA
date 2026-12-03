test_that("ChEMBL and dispatcher inputs fail before network requests", {
  expect_error(get_chembl_targets(character()), "non-empty")
  expect_error(get_chembl_targets(c("CCO", NA)), "non-empty")
  expect_error(get_chembl_targets("CCO", max_nm = Inf), "max_nm")
  expect_error(get_chembl_targets("CCO", max_nm = 0), "max_nm")
  expect_error(get_chembl_targets("CCO", max_nm = NA), "max_nm")
  expect_error(get_chembl_targets("CCO", organism = NA), "organism")
  expect_error(get_chembl_targets("CCO", organism = " "), "organism")
  expect_error(get_compound_targets("2244", from = "cid"), "ChEMBL requires SMILES")
  expect_error(get_compound_targets("CCO", source = "other"), "arg")
  expect_error(get_compound_targets("CCO", max_nm = NA), "max_nm")
  expect_error(get_compound_targets(NA), "non-empty")
})

test_that("live ChEMBL SMILES queries merge real aspirin and caffeine records", {
  skip_if(Sys.getenv("TCMDATA_TEST_CHEMBL") != "true", "Live ChEMBL tests are opt-in")
  skip_if_not_installed("httr2")
  smiles <- c("CC(=O)Oc1ccccc1C(=O)O", "Cn1cnc2c1c(=O)n(C)c(=O)n2C")
  expect_warning(
    expect_warning(result <- get_compound_targets(c(smiles, smiles[1]), source = "chembl"),
                   "using CHEMBL25"),
    "using CHEMBL113")
  expect_named(result, "chembl")
  ch <- result$chembl
  expect_identical(class(ch), "data.frame")
  expect_gt(nrow(ch), 0L)
  expect_setequal(ch$input_smiles, smiles)
  expect_identical(unique(ch$input_smiles), smiles)
  expect_setequal(ch$molecule_chembl_id, c("CHEMBL25", "CHEMBL113"))
  expect_true(all(ch$organism == "Homo sapiens"))
  expect_true(all(ch$standard_type %in% c("IC50", "Ki", "Kd", "EC50")))
  expect_true(all(ch$standard_units == "nM"))
  expect_true(all(ch$standard_relation == "="))
  expect_true(all(ch$standard_value_nM <= 10000))
  expect_type(ch$standard_value_nM, "double")
  expect_true(all(ch$source == "ChEMBL"))
  expect_equal(anyDuplicated(ch[c("input_smiles", "activity_id", "component_id", "gene_symbol")]), 0L)
  expect_false(any(grepl(";", ch$gene_symbol), na.rm = TRUE))
  info <- attr(ch, "query_info")
  expect_length(info$queries, 2L)
  expect_equal(info$returned, nrow(ch))
  expect_equal(info$activity_records, nrow(unique(ch[c("input_smiles", "activity_id")])))
  expect_true(all(c("gene_symbol", "target_accession", "target_type") %in% names(ch)))
  expect_true(all(ch$gene_symbol[ch$target_chembl_id == "CHEMBL230"] == "PTGS2"))
  expect_true(all(ch$gene_symbol[ch$target_chembl_id == "CHEMBL221"] == "PTGS1"))
  complex <- unique(ch[ch$target_chembl_id == "CHEMBL2093869",
                      c("gene_symbol", "target_accession", "target_type")])
  expect_equal(nrow(complex), 2L)
  expect_setequal(complex$gene_symbol, c("ITGA2B", "ITGB3"))
  expect_equal(complex$target_accession[match(c("ITGA2B", "ITGB3"), complex$gene_symbol)],
               c("P08514", "P05106"))
  expect_true(all(complex$target_type == "PROTEIN COMPLEX"))
  pair <- ch[ch$target_chembl_id == "CHEMBL2093869", ]
  expect_true(all(table(pair$activity_id) == 2L))
  nonprotein <- ch[ch$target_chembl_id %in% c("CHEMBL613424", "CHEMBL372"), ]
  expect_gt(nrow(nonprotein), 0L)
  expect_true(all(is.na(nonprotein$gene_symbol)))
  expect_true(all(is.na(nonprotein$target_accession)))

  # 用实际分页响应核对原始字段与完整性。
  for (q in info$queries) {
    query <- list(molecule_chembl_id = q$molecule_chembl_id,
                  target_organism = "Homo sapiens", standard_type__in = "IC50,Ki,Kd,EC50",
                  standard_units = "nM", standard_relation = "=", standard_value__lte = 10000)
    raw <- .chembl_records("activity", query, page_size = 10L)
    rows <- ch[ch$input_smiles == q$input_smiles, ]
    ids <- vapply(raw, .chembl_value, character(1), "activity_id")
    expect_equal(q$returned, nrow(rows))
    expect_equal(q$activity_records, length(ids))
    expect_setequal(unique(rows$activity_id), ids)
    raw <- raw[match(rows$activity_id, ids)]
    expect_equal(rows$standard_value_nM,
                 vapply(raw, function(a) as.numeric(a$standard_value), numeric(1)))
    expect_equal(rows$target_name, vapply(raw, .chembl_value, character(1), "target_pref_name"))
    expect_equal(rows$target_chembl_id, vapply(raw, .chembl_value, character(1), "target_chembl_id"))
  }

  # 实际化合物在极低阈值下应保留空表的列结构。
  expect_warning(empty <- get_chembl_targets(smiles[1], max_nm = 1e-12),
                 "Multiple ChEMBL matches")
  expect_identical(class(empty), "data.frame")
  expect_equal(nrow(empty), 0L)
  expect_named(empty, names(ch))
  expect_equal(attr(empty, "query_info")$activity_records, 0L)
  expect_equal(attr(empty, "query_info")$returned, 0L)
  expect_equal(attr(empty, "query_info")$queries[[1]]$returned, 0L)
  print(table(ch$molecule_chembl_id))
})
