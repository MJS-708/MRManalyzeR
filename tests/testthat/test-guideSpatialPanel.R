make_guide_de <- function(){
  grp <- rep(c("ctrl", "trt"), each = 6)
  n <- length(grp)
  noise <- c(-0.2, 0.2, 0, -0.1, 0.1, 0)
  m <- data.frame(A  = c(10 + noise, 20 + noise),   # changed: log2FC exactly 1
                  B  = rep(10 + noise, 2),          # same channel as A, unchanged
                  C  = rep(NA_real_, n),            # never detected
                  D  = rep(8 + noise, 2),           # the only one in its branch
                  IS = rep(100 + noise, 2))         # internal standard
  qc <- data.frame(A = 15, B = 10, C = NA_real_, D = 8, IS = 100)
  m <- rbind(m, qc, qc)
  rownames(m) <- paste0("S", seq_len(nrow(m)))
  sm <- data.frame(Sample_ID = rownames(m), Group = c(grp, NA, NA),
                   Sample_type = c(rep("Sample", n), "QC", "QC"),
                   row.names = rownames(m))
  fm <- data.frame(Compound = names(m),
                   SRM1 = c("351.2 > 271.1", "351.2 > 271.1", "319.2 > 115.1",
                            "295.2 > 171.1", "339.26 > 214.15"),
                   Polarity = "Negative",
                   CE = c(16, 16, NA, NA, 25),               # no settings for D
                   Cone = c(17, 17, NA, NA, 25),
                   PUFA = c("AA", "AA", "AA", "LA", NA),
                   Primary = c("COX", "COX", "5-LOX", "CYP|| 15-LOX", NA),
                   row.names = names(m))
  struct::DatasetExperiment(data = m, sample_meta = sm, variable_meta = fm)
}
guide_comps <- list(list(name = "trt_vs_ctrl", method = "welch",
                         compare = list(factor = "Group", levels = c("ctrl", "trt"))))

test_that("the guide suggests with reasons but leaves the decision empty", {
  f <- withr::local_tempfile(fileext = ".xlsx")
  g <- suppressMessages(guideSpatialPanel(make_guide_de(), guide_comps, f,
                                          always = "IS"))
  expect_equal(openxlsx::getSheetNames(f), c("spatial_guide", "settings"))
  expect_true(all(is.na(g$spatial_panel)))
  s <- stats::setNames(g$suggest, g$Compound)
  expect_equal(unname(s[c("A", "B", "C", "D", "IS")]),
               c("YES", "NO", "NO", "YES", "YES"))
  r <- stats::setNames(g$reason, g$Compound)
  expect_match(r[["A"]], "^changed: trt_vs_ctrl log2FC 1.00, p ")
  expect_equal(r[["B"]], "detected, not changed")
  expect_match(r[["C"]], "^not detected")
  expect_match(r[["D"]], "^pathway coverage: LA / ")
  expect_equal(r[["IS"]], "always included")
  expect_equal(g$shared_channel[g$Compound == "A"], "B")
  expect_equal(g$detected_max[g$Compound == "C"], 0)
  expect_equal(g$Compound[1:3], c("IS", "A", "D"))   # suggestions first, by priority
})

test_that("CE/cone are carried through and a budget marks what fits", {
  f <- withr::local_tempfile(fileext = ".xlsx")
  g <- suppressMessages(guideSpatialPanel(make_guide_de(), guide_comps, f,
                                          always = "IS", budget = 2))
  a <- g[g$Compound == "A", ]
  expect_equal(c(a$CE, a$Cone), c(16, 17))
  expect_true(is.na(g$CE[g$Compound == "D"]))
  expect_equal(stats::setNames(g$within_budget, g$Compound)[c("IS", "A", "D")],
               c(IS = "YES", A = "YES", D = "NO"))
})

test_that("writeSpatialPanel reads the guide, needs a decision, and records it", {
  f <- withr::local_tempfile(fileext = ".xlsx")
  out <- withr::local_tempdir()
  suppressMessages(guideSpatialPanel(make_guide_de(), guide_comps, f, always = "IS"))
  expect_error(writeSpatialPanel(f, label = "t", out_dir = out), "suggests 3")
  expect_error(writeSpatialPanel(f, label = "t", out_dir = out,
                                 features = c("A", "D", "IS")),
               "for D")                                  # D has no CE/cone
  p <- suppressMessages(writeSpatialPanel(f, label = "t", out_dir = out,
                                          features = c("A", "IS")))
  expect_equal(p$transition_name[p$members == "A; B"], "A || B")
  expect_equal(p$CE[p$members == "A; B"], 16)
  back <- openxlsx::read.xlsx(f, "spatial_guide")
  dec <- stats::setNames(back$spatial_panel, back$Compound)
  expect_equal(unname(dec[c("A", "B", "C", "D", "IS")]),
               c("YES", "NO", "NO", "NO", "YES"))
  expect_true(all(back$decided_by == "features"))
  expect_equal(back$panel_file[back$Compound == "A"], basename(attr(p, "files")))
  # the decision now in the workbook is enough for a rerun
  p2 <- suppressMessages(writeSpatialPanel(f, label = "t2", out_dir = out))
  expect_equal(nrow(p2), nrow(p))
})

test_that("comparisons are checked and an existing guide is protected", {
  f <- withr::local_tempfile(fileext = ".xlsx")
  expect_error(guideSpatialPanel(make_guide_de(), list(), f), "comparisons")
  suppressMessages(guideSpatialPanel(make_guide_de(), guide_comps, f))
  expect_error(guideSpatialPanel(make_guide_de(), guide_comps, f), "exists")
})
