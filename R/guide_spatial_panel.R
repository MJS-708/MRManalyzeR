#' Guide the choice of features for a spatial MRM panel
#'
#' Collects, for every feature of one or more processed LC-MS datasets, the
#' evidence for putting it on an MRM panel for spatial acquisition (mass
#' spectrometry imaging without chromatography, e.g. DESI- or MALDI-MRM), and
#' writes it to a workbook for you to decide. Nothing is chosen for you: the
#' guide fills a `suggest` column with a reason, and the `spatial_panel` column
#' stays empty until you set it, in Excel or through [writeSpatialPanel()] with
#' `prompt = TRUE` (suggestions pre-ticked) or `features`.
#' [writeSpatialPanel()] then reads the guide directly and records the decision
#' in it.
#'
#' For each feature the guide reports:
#' \itemize{
#'   \item detection: the share of biological samples with a value, per group;
#'   \item change with treatment: log2 fold change, p-value and BH-adjusted
#'     p-value for each comparison, from [runStats()];
#'   \item pathway branch: the combinations of the `pathway_cols` values
#'     (e.g. fatty acid / enzyme);
#'   \item the spatial channel: other compounds on the same transition at
#'     unit resolution, which imaging without chromatography cannot separate
#'     (`(n.d.)` = not detected);
#'   \item the feature-metadata columns named in `keep_cols`, unchanged - by
#'     default the transition's collision energy and cone voltage (`CE`,
#'     `Cone`) and the retention time.
#' }
#'
#' Suggestion rules, applied in this order (each threshold is an argument):
#' \enumerate{
#'   \item compounds named in `always`: YES;
#'   \item detected in fewer than `min_detected` of every group's samples: NO;
#'   \item changed in any comparison (p below `p_cut` and |log2FC| at least
#'     `min_log2fc`): YES;
#'   \item pathway coverage: each branch with no YES gets its best-detected
#'     member: YES;
#'   \item otherwise: NO.
#' }
#' Suggested rows come first, ranked within each polarity (`priority`:
#' `always`, then changed by p-value, then coverage by detection). With
#' `budget`, `within_budget` marks the suggestions that fit in that many
#' channels per polarity; nothing is dropped.
#'
#' @param datasets A processed `struct::DatasetExperiment`, a path to one
#'   saved as `.RDS` or `.xlsx` by [runMRManalyzeR()], or a named list of
#'   these (names fill the `Type` column). Use the dataset before imputation:
#'   a missing value means not detected.
#' @param comparisons Comparisons in the format of the YAML
#'   `stats_report: comparisons:` block: a list of entries (`name`, `method`,
#'   `compare = list(factor, levels)`, optionally `subset`, `paired` and
#'   `subject`), or the block itself.
#' @param file Output `.xlsx` path.
#' @param min_detected Share of a group's samples that must have a value.
#' @param p_cut,use_adjusted,min_log2fc What counts as changed.
#'   `use_adjusted = TRUE` tests the BH-adjusted p-value instead of the raw
#'   one.
#' @param pathway_cols Feature-metadata columns that define a pathway branch.
#'   Values separated by `||` place a feature in several branches.
#' @param ignore_values Values of `pathway_cols` that mean "unknown".
#' @param keep_cols Further feature-metadata columns copied into the guide
#'   when present.
#' @param always Compounds always suggested (e.g. internal standards).
#' @param budget Optional number of channels per polarity.
#' @param group_col Sample-metadata column for detection. Defaults to the
#'   first comparison's factor.
#' @param sample_type_col,sample_labels Biological samples; others (QCs,
#'   blanks) are left out. Ignored when the column is absent.
#' @param compound_col,transition_col,polarity_col Feature-metadata columns,
#'   as in [writeSpatialPanel()].
#' @param tol m/z tolerance for "the same transition".
#' @param overwrite Replace an existing `file`.
#' @return Invisibly, the guide as a data frame (the `spatial_guide` sheet). The
#'   workbook also has a `settings` sheet recording how it was made.
#' @seealso [writeSpatialPanel()] to write the panel once you have decided.
#' @examples
#' set.seed(1)
#' m <- data.frame(PGE2 = c(rnorm(4, 10), rnorm(4, 20)),
#'                 PGD2 = rnorm(8, 10), TXB2 = rnorm(8, 5),
#'                 row.names = paste0("S", 1:8))
#' sm <- data.frame(Sample_ID = rownames(m),
#'                  Group = rep(c("ctrl", "trt"), each = 4),
#'                  row.names = rownames(m))
#' fm <- data.frame(Compound = names(m),
#'                  SRM1 = c("351.2 > 271.1", "351.2 > 271.1", "369.2 > 169.1"),
#'                  Polarity = "Negative", CE = c(16, 16, 15),
#'                  Cone = c(17, 17, 26), PUFA = "AA", Primary = "COX",
#'                  row.names = names(m))
#' de <- struct::DatasetExperiment(data = m, sample_meta = sm,
#'                                 variable_meta = fm)
#' comps <- list(list(name = "trt_vs_ctrl", method = "welch",
#'                    compare = list(factor = "Group",
#'                                   levels = c("ctrl", "trt"))))
#' f <- file.path(tempdir(), "spatial_guide.xlsx")
#' guide <- guideSpatialPanel(de, comps, f, overwrite = TRUE)
#' guide[, c("Compound", "suggest", "reason")]
#' @export
guideSpatialPanel <- function(datasets, comparisons, file,
                              min_detected = 0.5, p_cut = 0.05,
                              use_adjusted = FALSE, min_log2fc = 0,
                              pathway_cols = c("PUFA", "Primary"),
                              ignore_values = c("", "---"),
                              keep_cols = c("CE", "Cone", "RT"),
                              always = NULL, budget = NULL, group_col = NULL,
                              sample_type_col = "Sample_type",
                              sample_labels = "Sample",
                              compound_col = "Compound",
                              transition_col = "SRM1",
                              polarity_col = "Polarity", tol = 0.5,
                              overwrite = FALSE){
  if(file.exists(file) && !isTRUE(overwrite))
    stop("guideSpatialPanel: ", file, " exists; use overwrite = TRUE to replace it.",
         call. = FALSE)
  comps <- .guide_comparisons(comparisons)
  comp_names <- vapply(comps, function(cp) as.character(cp$name %||% "comparison"), "")
  if(is.null(group_col)) group_col <- comps[[1]]$compare$factor
  if(is.character(datasets)) datasets <- as.list(datasets)
  else if(!is.list(datasets)) datasets <- list(datasets)
  types <- names(datasets)

  # --- Evidence per dataset ---------------------------------------------------
  parts <- lapply(seq_along(datasets), function(k){
    de <- datasets[[k]]
    if(is.character(de)) de <- loadDataset(de)
    .check_de(de, "guideSpatialPanel")
    if(sample_type_col %in% colnames(de$sample_meta))
      de <- subsetDataset(de, conditions = stats::setNames(list(sample_labels),
                                                           sample_type_col),
                          drop_empty_features = FALSE)
    dat <- as.data.frame(de$data)
    sm <- as.data.frame(de$sample_meta)
    vm <- as.data.frame(de$variable_meta)
    feats <- colnames(dat)
    if(all(feats %in% rownames(vm))) vm <- vm[feats, , drop = FALSE]
    if(!group_col %in% names(sm))
      stop("guideSpatialPanel: '", group_col, "' is not a sample-metadata column.",
           call. = FALSE)
    vcol <- function(col)
      if(!is.null(col) && col %in% names(vm)) vm[[col]] else rep(NA, nrow(vm))

    # Detection: share of each group's samples with a value
    grp <- as.character(sm[[group_col]])
    lv <- unique(unlist(lapply(comps, function(cp)
      if(identical(cp$compare$factor, group_col)) as.character(cp$compare$levels))))
    if(!length(lv)) lv <- sort(unique(grp[!is.na(grp)]))
    det <- matrix(vapply(lv, function(g){
      idx <- which(grp %in% g)
      if(!length(idx)) rep(NA_real_, length(feats))
      else unname(colMeans(!is.na(dat[idx, , drop = FALSE])))
    }, numeric(length(feats))), nrow = length(feats))
    best <- apply(det, 1, function(r) if(all(is.na(r))) NA_integer_ else which.max(r))
    det_max <- apply(det, 1, function(r) if(all(is.na(r))) NA_real_ else max(r, na.rm = TRUE))
    det_txt <- apply(det, 1, function(r)
      paste(lv, ifelse(is.na(r), "n/a", paste0(round(100 * r), "%")), collapse = " | "))

    # Change: one block of columns per comparison
    st <- runStats(de, list(comparisons = list(enabled = TRUE, entries = comps)))$stats
    met <- do.call(cbind, lapply(comp_names, function(nm){
      s <- st[st$comparison == nm, , drop = FALSE]
      post <- s$method %in% c("tukey", "pairwise_wilcoxon")
      main <- s[!post, , drop = FALSE]
      m <- main[match(feats, main$feature), , drop = FALSE]
      l2 <- m$log2FC
      if(any(post)){                 # 3+ groups: the pair with the smallest p
        ph <- s[post, , drop = FALSE]
        ph <- ph[order(ph$p_value), , drop = FALSE]
        ph <- ph[!duplicated(ph$feature), , drop = FALSE]
        l2 <- ph$log2FC[match(feats, ph$feature)]
      }
      out <- data.frame(l2, m$p_value, m$p_adj)
      names(out) <- paste(nm, c("log2FC", "p", "p_adj"))
      out
    }))

    mz <- .parse_transition(vcol(transition_col))
    keep <- intersect(unique(c(pathway_cols, keep_cols)), names(vm))
    part <- data.frame(
      Type = if(!is.null(types) && nzchar(types[k])) types[k] else NA_character_,
      Compound = as.character(if(compound_col %in% names(vm)) vm[[compound_col]] else feats),
      Polarity = .norm_polarity(vcol(polarity_col)),
      SRM1 = as.character(vcol(transition_col)),
      parent = mz$parent, daughter = mz$daughter,
      detected_max = det_max, detected_by_group = det_txt,
      best_group = lv[best], stringsAsFactors = FALSE)
    extra <- as.data.frame(lapply(vm[keep], as.character), check.names = FALSE,
                           stringsAsFactors = FALSE)
    cbind(part, met, extra)
  })
  g <- as.data.frame(dplyr::bind_rows(parts), check.names = FALSE)
  conv <- intersect(c(pathway_cols, keep_cols), names(g))   # numbers back to numbers
  g[conv] <- lapply(g[conv], utils::type.convert, as.is = TRUE)
  n <- nrow(g)

  usable <- !is.na(g$parent) & !is.na(g$daughter) & !is.na(g$Polarity)
  detected <- !is.na(g$detected_max) & g$detected_max >= min_detected
  g$detected <- ifelse(detected, "YES", "NO")
  ch <- .spatial_channels(g$Polarity, g$parent, g$daughter, which(usable), tol)
  g$shared_channel <- vapply(seq_len(n), function(i){
    if(is.na(ch[i])) return("")
    o <- setdiff(which(ch %in% ch[i]), i)
    paste(unique(paste0(g$Compound[o], ifelse(detected[o], "", " (n.d.)"))),
          collapse = " | ")
  }, "")

  # --- Pathway branches ------------------------------------------------------
  pc <- intersect(pathway_cols, names(g))
  split_vals <- function(v){
    v <- trimws(unlist(strsplit(as.character(v), "||", fixed = TRUE)))
    unique(v[!is.na(v) & !v %in% ignore_values])
  }
  br <- lapply(seq_len(n), function(i){
    if(!length(pc)) return(character())
    sets <- lapply(pc, function(cl) split_vals(g[[cl]][i]))
    if(any(lengths(sets) == 0)) return(character())
    unname(apply(expand.grid(sets, stringsAsFactors = FALSE), 1, paste,
                 collapse = " / "))
  })
  g$branch <- vapply(br, paste, "", collapse = " | ")

  # --- Suggestions -----------------------------------------------------------
  pcol <- if(isTRUE(use_adjusted)) "p_adj" else "p"
  pmat <- as.matrix(g[paste(comp_names, pcol)])
  min_p <- apply(pmat, 1, function(r) if(all(is.na(r))) NA_real_ else min(r, na.rm = TRUE))
  changed <- rep(NA_character_, n)
  best_p <- rep(Inf, n)
  for(nm in comp_names){
    p <- g[[paste(nm, pcol)]]
    l2 <- g[[paste(nm, "log2FC")]]
    ok <- !is.na(p) & p < p_cut &
      (min_log2fc <= 0 | (!is.na(l2) & abs(l2) >= min_log2fc))
    upd <- ok & p < best_p
    changed[upd] <- sprintf("changed: %s log2FC %s, %s %s", nm,
                            formatC(l2[upd], digits = 2, format = "f"), pcol,
                            formatC(p[upd], digits = 2, format = "g"))
    best_p[upd] <- p[upd]
  }
  suggest <- rep("NO", n)
  reason <- rep("", n)
  rule <- rep(NA_integer_, n)
  reason[!usable] <- "no transition or polarity"
  nd <- usable & !detected
  reason[nd] <- ifelse(is.na(g$detected_max[nd]), "not measured",
                       sprintf("not detected (best: %s %d%%)", g$best_group[nd],
                               round(100 * g$detected_max[nd])))
  cg <- usable & detected & !is.na(changed)
  suggest[cg] <- "YES"; reason[cg] <- changed[cg]; rule[cg] <- 2L
  if(length(always)){
    miss <- setdiff(always, g$Compound)
    if(length(miss))
      warning("guideSpatialPanel: `always` not found: ", paste(miss, collapse = ", "),
              call. = FALSE)
    a <- usable & g$Compound %in% always
    suggest[a] <- "YES"; reason[a] <- "always included"; rule[a] <- 1L
  }
  covered <- unique(unlist(br[suggest == "YES"]))
  for(b in sort(unique(unlist(br[usable & detected])))){
    if(b %in% covered) next
    cand <- which(usable & detected & suggest == "NO" &
                    vapply(br, function(x) b %in% x, TRUE))
    if(!length(cand)) next
    pick <- cand[order(-g$detected_max[cand], min_p[cand], na.last = TRUE)][1]
    suggest[pick] <- "YES"; rule[pick] <- 3L
    reason[pick] <- paste("pathway coverage:",
                          paste(setdiff(br[[pick]], covered), collapse = "; "))
    covered <- union(covered, br[[pick]])
  }
  rest <- usable & detected & suggest == "NO"
  reason[rest] <- "detected, not changed"

  # --- Priority and channel budget per polarity -----------------------------
  priority <- rep(NA_integer_, n)
  within <- rep(NA_character_, n)
  for(pol in unique(g$Polarity[suggest == "YES"])){
    idx <- which(suggest == "YES" & g$Polarity %in% pol)
    key <- ifelse(rule[idx] == 2L, min_p[idx],
                  ifelse(rule[idx] == 3L, -g$detected_max[idx], 0))
    idx <- idx[order(rule[idx], key)]
    priority[idx] <- seq_along(idx)
    if(!is.null(budget)){
      fits <- list()
      for(i in idx){
        key_ch <- as.character(ch[i])
        if(is.null(fits[[key_ch]])) fits[[key_ch]] <- length(fits) < budget
        within[i] <- if(fits[[key_ch]]) "YES" else "NO"
      }
    }
  }
  yes <- suggest == "YES"
  counts <- if(any(yes)) tapply(ch[yes], g$Polarity[yes], function(x) length(unique(x)))
            else integer()

  # --- The guide sheet -------------------------------------------------------
  metric_cols <- unlist(lapply(comp_names, function(nm) paste(nm, c("log2FC", "p", "p_adj"))))
  carried <- intersect(keep_cols, names(g))
  out <- data.frame(spatial_panel = rep(NA_character_, n), suggest = suggest,
                    reason = reason, priority = priority,
                    stringsAsFactors = FALSE)
  if(!is.null(budget)) out$within_budget <- within
  out <- cbind(out,
               g[c("Type", "Compound", "Polarity", "SRM1", "shared_channel",
                   "detected", "detected_max", "detected_by_group")],
               g[metric_cols],
               data.frame(branch = g$branch, stringsAsFactors = FALSE),
               g[carried],
               data.frame(spatial_name = rep(NA_character_, n), stringsAsFactors = FALSE),
               g[setdiff(intersect(pathway_cols, names(g)), carried)])
  ord <- order(!yes, ifelse(yes, g$Polarity, NA), priority, seq_len(n),
               na.last = TRUE)
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL

  wbk <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wbk, "spatial_guide")
  openxlsx::writeData(wbk, "spatial_guide", out, keepNA = FALSE,
                      headerStyle = openxlsx::createStyle(textDecoration = "bold",
                                                          fgFill = "#DDEBF7",
                                                          border = "bottom"))
  col_of <- function(x) { j <- match(x, names(out)); j[!is.na(j)] }
  rows <- seq_len(n) + 1
  if(n){
    openxlsx::dataValidation(wbk, "spatial_guide", cols = 1, rows = rows,
                             type = "list", value = '"YES,NO"')
    openxlsx::conditionalFormatting(wbk, "spatial_guide", cols = 2, rows = rows,
                                    type = "contains", rule = "YES",
                                    style = openxlsx::createStyle(bgFill = "#E2EFDA"))
    fmt <- function(cols, numFmt)
      openxlsx::addStyle(wbk, "spatial_guide", openxlsx::createStyle(numFmt = numFmt),
                         rows = rows, cols = col_of(cols), gridExpand = TRUE)
    fmt("detected_max", "0%")
    fmt(paste(comp_names, "log2FC"), "0.00")
    fmt(c(paste(comp_names, "p"), paste(comp_names, "p_adj")), "0.0000")
  }
  openxlsx::freezePane(wbk, "spatial_guide", firstActiveRow = 2,
                       firstActiveCol = col_of("Compound") + 1)
  openxlsx::addFilter(wbk, "spatial_guide", rows = 1, cols = seq_len(ncol(out)))
  openxlsx::setColWidths(wbk, "spatial_guide", cols = seq_len(ncol(out)),
                         widths = "auto")
  openxlsx::setColWidths(wbk, "spatial_guide",
                         cols = col_of(c("reason", "shared_channel", "detected_by_group",
                                         "branch")),
                         widths = 32)

  version <- tryCatch(as.character(utils::packageVersion("MRManalyzeR")),
                      error = function(e) "")
  src <- vapply(seq_along(datasets), function(k){
    lab <- if(is.character(datasets[[k]])) basename(datasets[[k]]) else "DatasetExperiment"
    if(!is.null(types) && nzchar(types[k])) paste0(types[k], ": ", lab) else lab
  }, "")
  info <- data.frame(
    setting = c("created", "MRManalyzeR", "datasets", "comparisons", "detection by",
                "detected if", "changed if", "pathway_cols", "ignore_values",
                "carried columns", "always", "budget per polarity",
                "suggested channels"),
    value = c(format(Sys.time(), "%Y-%m-%d %H:%M"), version,
              paste(src, collapse = "; "),
              paste(vapply(comps, function(cp)
                sprintf("%s (%s: %s, %s)", cp$name %||% "comparison",
                        cp$compare$factor,
                        paste(cp$compare$levels, collapse = " vs "),
                        cp$method %||% "default test"), ""), collapse = "; "),
              group_col,
              sprintf("a value in >= %s of one group's samples", min_detected),
              sprintf("%s < %s and |log2FC| >= %s", pcol, p_cut, min_log2fc),
              paste(pathway_cols, collapse = ", "),
              paste(sprintf("'%s'", ignore_values), collapse = ", "),
              paste(carried, collapse = ", "),
              paste(always, collapse = ", "),
              if(is.null(budget)) "" else as.character(budget),
              if(length(counts)) paste(names(counts), counts, collapse = "; ") else "none"),
    stringsAsFactors = FALSE)
  openxlsx::addWorksheet(wbk, "settings")
  openxlsx::writeData(wbk, "settings", info,
                      headerStyle = openxlsx::createStyle(textDecoration = "bold"))
  openxlsx::setColWidths(wbk, "settings", cols = 1:2, widths = c(22, 90))
  openxlsx::saveWorkbook(wbk, file, overwrite = TRUE)

  message(sprintf("guideSpatialPanel: %s: %d features, %d suggested (%s). Set spatial_panel, then run writeSpatialPanel().",
                  basename(file), n, sum(yes),
                  if(length(counts)) paste(sprintf("%s %d channels", tolower(names(counts)), counts),
                                           collapse = ", ") else "none"))
  invisible(out)
}

# Comparison entries from a list of entries, one entry, or the YAML block.
.guide_comparisons <- function(x){
  if(is.list(x) && !is.null(x$comparisons)) x <- x$comparisons
  if(is.list(x) && !is.null(x$compare)) x <- list(x)
  else if(is.list(x) && (!is.null(x$entries) || !is.null(x$enabled)))
    x <- .section_entries(x, "comparisons")
  ok <- is.list(x) && length(x) > 0 &&
    all(vapply(x, function(e) is.list(e) && !is.null(e$compare$factor) &&
                 !is.null(e$compare$levels), TRUE))
  if(!ok)
    stop("guideSpatialPanel: give the comparisons as in the YAML, e.g. ",
         "list(list(name = 'trt_vs_ctrl', method = 'welch', ",
         "compare = list(factor = 'Group', levels = c('ctrl', 'trt')))).",
         call. = FALSE)
  x
}
