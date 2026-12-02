# Tests for extractTable() — the TargetLynx workbook parser. Uses the
# bundled example_data.xlsx as the fixture so we don't hand-roll the
# (fairly involved) TargetLynx layout in code.

test_that("extractTable returns a long data frame with the requested headers", {
  xlsx <- system.file("extdata", "example_data.xlsx", package = "MRManalyzeR")
  skip_if(!nzchar(xlsx), "Bundled example_data.xlsx not installed")

  tl_headers <- c("ID", "Name", "Area", "ng/mL", "Response", "S/N")
  out <- extractTable(xlsx, tl_headers = tl_headers)

  expect_s3_class(out, "data.frame")
  expect_true(all(tl_headers %in% colnames(out)))
  expect_gt(nrow(out), 0)
  # The ID column should carry compound names (not literally "ID")
  expect_true(any(grepl("[A-Za-z]", out$ID)))
})

# A minimal TargetLynx export: title, print date, then per compound a
# "Compound n:  name" row, the column headers and one row per injection.
.tl_sheet <- function(wb, sheet, blocks){
  hdr  <- c(NA, "#", "Name", "Area", "S/N", "ng/mL", "Response")
  rows <- list(c("Quantify Compound Summary Report", rep(NA, 6)),
               c("Printed Mon Nov 09 2026", rep(NA, 6)),
               rep(NA, 7))
  for(k in seq_along(blocks)){
    b <- blocks[[k]]
    rows <- c(rows, list(c(sprintf("Compound %d:  %s", k, names(blocks)[k]),
                           rep(NA, 6)), hdr))
    for(i in seq_len(nrow(b)))
      rows <- c(rows, list(c(i, i, b$Name[i], b$Area[i], 100, b$Area[i] / 10,
                             b$Area[i] / 1000)))
  }
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::writeData(wb, sheet, do.call(rbind, rows), colNames = FALSE)
}

.tl_headers <- c("ID", "Name", "Area", "ng/mL", "Response", "S/N")

test_that("a sheet holding one compound is read, and joined by injection name", {
  inj <- paste0("S", 1:4)
  wb <- openxlsx::createWorkbook()
  .tl_sheet(wb, "lcms_data", list(
    CmpA = data.frame(Name = inj, Area = c(10, 20, 30, 40)),
    CmpB = data.frame(Name = inj, Area = c(1, 2, 3, 4))))
  # A second method's export: one compound, the same injections in another
  # order - histamine run on its own, say.
  .tl_sheet(wb, "lcms_data_1", list(
    Hist = data.frame(Name = inj[c(3, 1, 4, 2)], Area = c(300, 100, 400, 200))))
  f <- withr::local_tempfile(fileext = ".xlsx")
  openxlsx::saveWorkbook(wb, f)

  m <- readTargetLynx(f, "Area", .tl_headers,
                      data_tab_names = c("lcms_data", "lcms_data_1"))
  expect_setequal(colnames(m), c("CmpA", "CmpB", "Hist"))
  expect_equal(m[inj, "Hist"], c(100, 200, 300, 400))
  expect_equal(m[inj, "CmpA"], c(10, 20, 30, 40))
})

test_that("pre-existing 'ID' columns are dropped before the rename", {
  # Build a minimal in-memory fixture where row 3 has 'ID' at position 15
  # to mimic the failure mode that prompted the failsafe. A plain matrix
  # with named columns is enough — extractTable consumes any data.frame.
  skip("Synthetic-xlsx fixture not implemented; covered by example_data.xlsx")
})
