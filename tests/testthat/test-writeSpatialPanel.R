make_panel_wb <- function(fm, file = tempfile(fileext = ".xlsx")){
  openxlsx::write.xlsx(list(feature_metadata = fm), file)
  file
}

panel_fm <- function(){
  data.frame(
    Compound = c("Alpha-1", "Alpha-2", "Alpha-3", "Beta 1,2", "Gamma", "IS-A",
                 "Delta", "Eps"),
    SRM1 = c("351.2 > 271.1", "351.2 > 271.1", "351.2 > 271.1", "319.2 > 179.1",
             "333.2 > 189.1", "339.26 > 214.15", "500.1 > 200.2", "NEW"),
    Polarity = c(rep("Negative", 6), "Positive", "Negative"),
    CE = c(16, 18, NA, NA, 17, 25, 30, 10),
    Cone = c(17, 20, NA, NA, 30, 25, 35, 10),
    CE_LC = c(60, 60, 60, 40, 30, 25, 50, 10),          # other settings, not used by default
    Cone_LC = c(40, 40, 40, 26, 30, 25, 40, 10),
    Report = c("YES", "YES", "NO", "YES", "NO", "YES", "YES", "YES"),
    spatial_panel = c("YES", "NO", "NO", "NO", "YES", "YES", "YES", "NO"),
    stringsAsFactors = FALSE)
}

test_that("writes one instrument CSV per polarity, named by date and label", {
  out <- withr::local_tempdir()
  p <- suppressMessages(writeSpatialPanel(make_panel_wb(panel_fm()), label = "test panel",
                                          out_dir = out, date = as.Date("2026-01-02")))
  expect_equal(basename(attr(p, "files")),
               c("20260102_test_panel_neg.csv", "20260102_test_panel_pos.csv"))
  raw <- readBin(attr(p, "files")[1], "raw", 1e5)
  txt <- rawToChar(raw)
  expect_true(grepl("\r\n", txt, fixed = TRUE))
  expect_false(grepl("\"", txt, fixed = TRUE))
  expect_true(all(as.integer(raw) < 128))
  lines <- strsplit(txt, "\r\n", fixed = TRUE)[[1]]
  expect_equal(lines[1], "transition_name,Parent,Daughter,CE,Cone V,Polarity")
  expect_equal(lines[2], "Alpha-1 || Alpha-2,351.2,271.1,16,17,Negative")
  expect_equal(length(lines), 4)   # header, Alpha-1 || Alpha-2, Gamma, IS-A
})

test_that("a selected compound keeps its channel and its own settings", {
  out <- withr::local_tempdir()
  p <- suppressMessages(writeSpatialPanel(make_panel_wb(panel_fm()), label = "x",
                                          out_dir = out))
  expect_true("Gamma" %in% p$transition_name)
  expect_equal(p$CE[p$transition_name == "Gamma"], 17)
  expect_equal(p$members[1], "Alpha-1; Alpha-2")
})

test_that("detected_col = NULL names channels after the selection only", {
  out <- withr::local_tempdir()
  p <- suppressMessages(writeSpatialPanel(make_panel_wb(panel_fm()), label = "x",
                                          out_dir = out, detected_col = NULL))
  expect_equal(p$transition_name[1], "Alpha-1")
})

test_that("features overrides the YES/NO column", {
  out <- withr::local_tempdir()
  p <- suppressMessages(writeSpatialPanel(make_panel_wb(panel_fm()), label = "x",
                                          out_dir = out, features = c("Gamma", "Delta")))
  expect_equal(p$transition_name, c("Gamma", "Delta"))
})

test_that("a channel without CE/cone stops; commas become underscores", {
  out <- withr::local_tempdir()
  expect_error(writeSpatialPanel(make_panel_wb(panel_fm()), label = "x",
                                 out_dir = out, features = "Beta 1,2"),
               "CE/Cone for Beta 1_2")
})

test_that("other settings columns are used only when asked for", {
  out <- withr::local_tempdir()
  p <- suppressMessages(writeSpatialPanel(make_panel_wb(panel_fm()), label = "x",
                                          out_dir = out, features = "Beta 1,2",
                                          ce_col = "CE_LC", cone_col = "Cone_LC"))
  expect_equal(c(p$CE, p$`Cone V`), c(40, 26))
})

test_that("a compound without settings takes them from its channel", {
  out <- withr::local_tempdir()
  p <- suppressMessages(writeSpatialPanel(make_panel_wb(panel_fm()), label = "x",
                                          out_dir = out, features = "Alpha-3"))
  expect_equal(p$transition_name, "Alpha-3 || Alpha-1 || Alpha-2")
  expect_equal(c(p$CE, p$`Cone V`), c(16, 17))
})

test_that("named workbooks add a Type column", {
  out <- withr::local_tempdir()
  p <- suppressMessages(writeSpatialPanel(c(Lipids = make_panel_wb(panel_fm())),
                                          label = "x", out_dir = out))
  first <- readLines(attr(p, "files")[1], n = 1)
  expect_equal(first, "transition_name,Parent,Daughter,CE,Cone V,Type,Polarity")
  expect_true(all(p$Type == "Lipids"))
})

test_that("unusable transitions are skipped and existing files are protected", {
  out <- withr::local_tempdir()
  wb <- make_panel_wb(panel_fm())
  expect_warning(suppressMessages(writeSpatialPanel(wb, label = "x", out_dir = out,
                                                    features = c("Eps", "Gamma"))),
                 "Eps")
  expect_error(writeSpatialPanel(wb, label = "x", out_dir = out,
                                 features = "Gamma"),
               "already exist")
})

test_that("no selection gives a clear error", {
  out <- withr::local_tempdir()
  fm <- panel_fm()
  fm$spatial_panel <- "NO"
  expect_error(writeSpatialPanel(make_panel_wb(fm), label = "x", out_dir = out),
               "no features chosen")
})
