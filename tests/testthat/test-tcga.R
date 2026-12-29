test_that("getRawTCGAData validates project input", {
  expect_error(getRawTCGAData(NULL))
  expect_error(getRawTCGAData(""))
  expect_error(getRawTCGAData(NA_character_))
  expect_error(getRawTCGAData(123))
})

test_that(".build_gdc_files_filter constructs expected GDC filter clauses", {
  flt <- CBN2Path:::.build_gdc_files_filter("TCGA-BLCA")
  expect_equal(flt$op, "and")
  expect_length(flt$content, 5L)

  fields <- vapply(flt$content, function(x) x$content$field, character(1L))
  expect_equal(
    fields,
    c(
      "cases.project.project_id",
      "files.data_category",
      "files.data_type",
      "files.analysis.workflow_type",
      "files.access"
    )
  )
  for (clause in flt$content) {
    expect_equal(clause$op, "in")
    expect_true(is.list(clause$content$value))
  }
  expect_equal(flt$content[[1L]]$content$value, list("TCGA-BLCA"))
  expect_equal(flt$content[[5L]]$content$value, list("open"))
})

test_that(".read_gdc_maf_file parses MAF gz files cleanly and preserves T alleles", {
  maf_path <- tempfile(fileext = ".maf.gz")
  on.exit(unlink(maf_path), add = TRUE)
  con <- gzfile(maf_path, "wt")
  writeLines(
    c(
      "#version gdc-1.0.0",
      "#comment line",
      "Hugo_Symbol\tVariant_Classification\tReference_Allele\tTumor_Seq_Allele2\tTumor_Sample_UUID",
      "TP53\tMissense_Mutation\tT\tG\tsample-1",
      "ARID1A\tNonsense_Mutation\tC\tT\tsample-1",
      "PIK3CA\tSilent\tT\tT\tsample-2"
    ),
    con = con
  )
  close(con)

  df <- CBN2Path:::.read_gdc_maf_file(maf_path)
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 3L)
  expect_type(df$Reference_Allele, "character")
  expect_type(df$Tumor_Seq_Allele2, "character")
  expect_equal(df$Reference_Allele, c("T", "C", "T"))
  expect_equal(df$Tumor_Seq_Allele2, c("G", "T", "T"))

  gmat <- generateTCGAMatrix(df, c("TP53", "ARID1A"))
  expect_equal(dim(gmat), c(2L, 2L))
  expect_equal(unname(gmat[1L, ]), c(1, 1))
  expect_equal(unname(gmat[2L, ]), c(0, 0))

  empty_maf <- tempfile(fileext = ".maf.gz")
  on.exit(unlink(empty_maf), add = TRUE)
  con2 <- gzfile(empty_maf, "wt")
  writeLines(
    c(
      "#version gdc-1.0.0",
      "Hugo_Symbol\tVariant_Classification\tTumor_Sample_UUID"
    ),
    con = con2
  )
  close(con2)
  expect_null(CBN2Path:::.read_gdc_maf_file(empty_maf))
})

test_that(".rbind_maf_tables handles identical, differing, and empty inputs", {
  expect_equal(CBN2Path:::.rbind_maf_tables(list()), data.frame())
  expect_equal(CBN2Path:::.rbind_maf_tables(list(NULL)), data.frame())

  d1 <- data.frame(Hugo_Symbol = "TP53", Tumor_Sample_UUID = "s1", stringsAsFactors = FALSE)
  d2 <- data.frame(Hugo_Symbol = "ARID1A", Tumor_Sample_UUID = "s2", stringsAsFactors = FALSE)
  same <- CBN2Path:::.rbind_maf_tables(list(d1, d2))
  expect_equal(nrow(same), 2L)
  expect_equal(rownames(same), c("1", "2"))

  d3 <- data.frame(Hugo_Symbol = "KDM6A", Extra = "x", stringsAsFactors = FALSE)
  diff_cols <- CBN2Path:::.rbind_maf_tables(list(d1, NULL, d3))
  expect_equal(nrow(diff_cols), 2L)
  expect_equal(names(diff_cols), c("Hugo_Symbol", "Tumor_Sample_UUID", "Extra"))
  expect_true(is.na(diff_cols$Extra[1L]))
  expect_true(is.na(diff_cols$Tumor_Sample_UUID[2L]))
})
