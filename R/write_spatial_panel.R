#' Write MRM panels for spatial acquisition
#'
#' Writes the transition lists that an MRM imaging acquisition reads (mass
#' spectrometry imaging without chromatography, e.g. DESI- or MALDI-MRM), one
#' CSV per polarity, from a [guideSpatialPanel()] workbook or from the
#' feature-metadata sheet of one or more study workbooks. Without
#' chromatography, transitions with the same polarity whose precursor and
#' product agree within `tol` (unit resolution) are measured as one channel.
#' Each such channel is written once and named after every compound measured
#' in it (`"A || B"`), so the panel states what each channel contains.
#'
#' Features are chosen in one of three ways: a YES/NO column (`select_col`,
#' e.g. filled in Excel), a vector of compound names (`features`, e.g. agreed
#' in a chat), or interactively in the R console (`prompt = TRUE`, which
#' pre-ticks the column's YES rows or, when it is empty, the guide's
#' suggestions). A guide's suggestions are never used until you confirm them
#' by one of these routes. With `record = TRUE` the final choice is written
#' back into guide workbooks (`select_col`, `decided_by` and `panel_file`), so
#' the workbook keeps the decision; close the workbook in Excel first.
#'
#' The files are plain ASCII with Windows line endings and no quoting, as the
#' instrument expects. Commas in names are replaced by `_`. The collision
#' energy and cone voltage of each transition are read from `ce_col` and
#' `cone_col` (`CE` and `Cone`); a channel takes them from its selected
#' compound, or from another compound measured in the same channel. Channels
#' without them stop the write, so missing settings are filled in
#' deliberately.
#'
#' @param workbooks Character vector of `.xlsx` paths. Name the elements
#'   (e.g. `c(Oxylipins = "oxylipins.xlsx", IS = "standards.xlsx")`) to set
#'   the panel's `Type` column.
#' @param label Panel name; files are written as
#'   `<date>_<label>_<neg|pos>.csv`.
#' @param out_dir Output folder. Defaults to the folder of the first workbook.
#' @param features Optional character vector of compound names to include.
#'   Takes precedence over `select_col`.
#' @param select_col,select_value Workbook column, and its value, marking the
#'   features to include.
#' @param prompt If `TRUE`, choose the features in the R console.
#' @param suggest_col Column of suggestions used to pre-tick the console list
#'   when `select_col` is empty (as written by [guideSpatialPanel()]).
#' @param sheet Sheet names to look for; the first one present in each
#'   workbook is read.
#' @param compound_col,transition_col,polarity_col Columns holding the
#'   compound name, the transition as `"precursor > product"` and the
#'   polarity.
#' @param ce_col,cone_col Columns holding the collision energy and cone
#'   voltage to write.
#' @param name_col Optional column with a channel name to use instead of the
#'   joined compound names (used when it is filled for any compound in the
#'   channel).
#' @param detected_col,detected_value Column (the first one present) and value
#'   marking detected compounds; those sharing a selected channel are added to
#'   its name. `NULL` names each channel after the selected compounds only.
#' @param type_col Column used for the panel's `Type` when the workbooks are
#'   not named.
#' @param record Write the final choice back into guide workbooks.
#' @param decided_by Label recorded with the choice. Defaults to how it was
#'   made: `"workbook"`, `"features"` or `"prompt"`.
#' @param tol m/z tolerance for "the same transition".
#' @param date Date used in the file names.
#' @param overwrite Replace existing files of the same name.
#' @return Invisibly, a data frame with one row per channel: the panel columns
#'   plus `members` (every compound in the channel, selected ones first). The
#'   written paths are in `attr(, "files")`.
#' @seealso [guideSpatialPanel()] to see the evidence for each feature first.
#' @examples
#' fm <- data.frame(
#'   Compound = c("PGE2", "PGD2", "TXB2"),
#'   SRM1 = c("351.2 > 271.1", "351.2 > 271.1", "369.2 > 169.1"),
#'   Polarity = "Negative", CE = c(16, 16, 15), Cone = c(17, 17, 26),
#'   Report = "YES", spatial_panel = c("YES", "NO", "YES"))
#' wb <- file.path(tempdir(), "features.xlsx")
#' openxlsx::write.xlsx(list(feature_metadata = fm), wb)
#' panel <- writeSpatialPanel(wb, label = "example", out_dir = tempdir(),
#'                            overwrite = TRUE)
#' panel
#' @export
writeSpatialPanel <- function(workbooks, label,
                              out_dir = dirname(workbooks[[1]]),
                              features = NULL,
                              select_col = "spatial_panel", select_value = "YES",
                              prompt = FALSE, suggest_col = "suggest",
                              sheet = c("spatial_guide", "feature_metadata"),
                              compound_col = "Compound",
                              transition_col = "SRM1",
                              ce_col = "CE", cone_col = "Cone",
                              polarity_col = "Polarity",
                              name_col = "spatial_name",
                              detected_col = c("detected", "Report"),
                              detected_value = "YES", type_col = "Type",
                              record = TRUE, decided_by = NULL,
                              tol = 0.5, date = Sys.Date(), overwrite = FALSE){
  if(missing(label) || length(label) != 1 || is.na(label) || !nzchar(label))
    stop("writeSpatialPanel: give the panel a `label`.", call. = FALSE)
  label <- gsub("[^A-Za-z0-9._-]+", "_", label)
  if(!dir.exists(out_dir))
    stop("writeSpatialPanel: out_dir does not exist: ", out_dir, call. = FALSE)

  # --- One table of features from every workbook --------------------------
  types <- names(workbooks)
  tab <- do.call(rbind, lapply(seq_along(workbooks), function(i){
    path <- workbooks[[i]]
    sh <- intersect(sheet, openxlsx::getSheetNames(path))[1]
    if(is.na(sh))
      stop("writeSpatialPanel: ", basename(path), " has no sheet called ",
           paste(sheet, collapse = " or "), call. = FALSE)
    fm <- openxlsx::read.xlsx(path, sheet = sh, check.names = FALSE,
                              sep.names = " ")
    miss <- setdiff(c(compound_col, transition_col, polarity_col), names(fm))
    if(length(miss))
      stop("writeSpatialPanel: ", basename(path), " has no column(s) ",
           paste(miss, collapse = ", "), call. = FALSE)
    first <- function(cols){
      cols <- cols[cols %in% names(fm)]
      if(length(cols)) cols[1] else NULL
    }
    get <- function(col){
      if(!is.null(col) && col %in% names(fm)) trimws(as.character(fm[[col]]))
      else rep(NA_character_, nrow(fm))
    }
    type <- if(!is.null(types) && nzchar(types[i])) rep(types[i], nrow(fm))
            else get(type_col)
    data.frame(src = i, row = seq_len(nrow(fm)), nrows = nrow(fm), sheet = sh,
               compound = get(compound_col), transition = get(transition_col),
               ce = suppressWarnings(as.numeric(get(ce_col))),
               cone = suppressWarnings(as.numeric(get(cone_col))),
               polarity = .norm_polarity(get(polarity_col)),
               own_name = get(name_col), select = get(select_col),
               suggest = get(suggest_col),
               detected = get(if(is.null(detected_col)) NULL else first(detected_col)),
               type = type, stringsAsFactors = FALSE)
  }))
  tab <- tab[!is.na(tab$compound) & nzchar(tab$compound), , drop = FALSE]
  mz <- .parse_transition(tab$transition)
  tab$parent <- mz$parent
  tab$daughter <- mz$daughter
  usable <- !is.na(tab$parent) & !is.na(tab$daughter) & !is.na(tab$polarity)

  # --- Which features -------------------------------------------------------
  is_value <- function(v, value) !is.na(v) & toupper(v) %in% toupper(value)
  how <- "workbook"
  if(!is.null(features)){
    unknown <- setdiff(features, tab$compound)
    if(length(unknown))
      stop("writeSpatialPanel: not in the workbook(s): ",
           paste(unknown, collapse = ", "), call. = FALSE)
    sel <- tab$compound %in% features
    how <- "features"
  } else {
    sel <- is_value(tab$select, select_value)
  }
  if(isTRUE(prompt)){
    choices <- unique(tab$compound[usable])
    pre <- if(any(sel)) tab$compound[sel] else tab$compound[is_value(tab$suggest, "YES")]
    picked <- utils::select.list(choices, preselect = intersect(choices, pre),
                                 multiple = TRUE, graphics = FALSE,
                                 title = "Features for the spatial panel")
    sel <- tab$compound %in% picked
    how <- "prompt"
  }
  if(any(sel & !usable))
    warning("writeSpatialPanel: skipped, no 'precursor > product' or polarity: ",
            paste(tab$compound[sel & !usable], collapse = ", "), call. = FALSE)
  sel <- sel & usable
  if(!any(sel)){
    n_sug <- sum(is_value(tab$suggest, "YES"))
    stop("writeSpatialPanel: no features chosen. Set the '", select_col,
         "' column, pass `features`, or use prompt = TRUE",
         if(n_sug) sprintf(" (the guide suggests %d; prompt = TRUE pre-ticks them)", n_sug),
         ".", call. = FALSE)
  }
  det <- usable & is_value(tab$detected, detected_value)

  # --- Channels: same polarity, precursor and product within tol ----------
  ch <- .spatial_channels(tab$polarity, tab$parent, tab$daughter,
                          c(which(sel), which(det & !sel)), tol)
  clean <- function(x){
    x <- gsub(",", "_", gsub("\"", "", x, fixed = TRUE), fixed = TRUE)
    trimws(iconv(x, to = "ASCII//TRANSLIT", sub = ""))
  }
  panel <- do.call(rbind, lapply(unique(ch[sel]), function(k){
    i <- which(ch %in% k)
    lead <- i[sel[i]][1]
    members <- unique(c(tab$compound[i[sel[i]]], tab$compound[i[!sel[i]]]))
    own <- tab$own_name[i][!is.na(tab$own_name[i]) & nzchar(tab$own_name[i])]
    set <- i[!is.na(tab$ce[i]) & !is.na(tab$cone[i])]
    set <- set[order(!sel[set])]              # selected compounds' own values first
    data.frame(transition_name = clean(if(length(own)) own[1]
                                       else paste(members, collapse = " || ")),
               Parent = tab$parent[lead], Daughter = tab$daughter[lead],
               CE = if(length(set)) tab$ce[set[1]] else NA_real_,
               `Cone V` = if(length(set)) tab$cone[set[1]] else NA_real_,
               Type = tab$type[lead], Polarity = tab$polarity[lead],
               members = paste(members, collapse = "; "),
               check.names = FALSE, stringsAsFactors = FALSE)
  }))
  no_set <- is.na(panel$CE) | is.na(panel$`Cone V`)
  if(any(no_set))
    stop("writeSpatialPanel: no ", ce_col, "/", cone_col, " for ",
         paste(panel$transition_name[no_set], collapse = ", "),
         ". Fill in the collision energy and cone voltage of these transitions.",
         call. = FALSE)

  # --- Write one file per polarity ----------------------------------------
  pols <- intersect(c("Negative", "Positive"), panel$Polarity)
  files <- file.path(out_dir, sprintf("%s_%s_%s.csv",
                                      format(as.Date(date), "%Y%m%d"), label,
                                      c(Negative = "neg", Positive = "pos")[pols]))
  if(!isTRUE(overwrite) && any(file.exists(files)))
    stop("writeSpatialPanel: ", paste(basename(files[file.exists(files)]), collapse = ", "),
         " already exist(s) in ", out_dir, "; use overwrite = TRUE to replace.",
         call. = FALSE)
  for(j in seq_along(pols)){
    d <- panel[panel$Polarity == pols[j], , drop = FALSE]
    cols <- c("transition_name", "Parent", "Daughter", "CE", "Cone V",
              if(any(!is.na(d$Type))) "Type", "Polarity")
    body <- vapply(seq_len(nrow(d)), function(r)
      paste(vapply(cols, function(cl){
        v <- d[[cl]][r]
        if(is.na(v)) "" else as.character(v)
      }, ""), collapse = ","), "")
    con <- file(files[j], open = "wb")
    writeLines(c(paste(cols, collapse = ","), body), con, sep = "\r\n")
    close(con)
    shared <- sum(grepl(";", d$members, fixed = TRUE))
    message("writeSpatialPanel: ", basename(files[j]), ": ", nrow(d),
            if(nrow(d) == 1) " channel" else " channels",
            if(shared) sprintf(" (%d measure more than one compound)", shared) else "")
  }

  # --- Keep the decision in guide workbooks -------------------------------
  if(isTRUE(record)){
    who <- if(is.null(decided_by)) how else decided_by
    file_of <- stats::setNames(basename(files), pols)
    for(k in unique(tab$src[tab$sheet == "spatial_guide"])){
      w <- tab$src == k
      n_k <- tab$nrows[w][1]
      put <- function(values){ v <- rep("", n_k); v[tab$row[w]] <- values; v }
      cols <- list(put(ifelse(sel[w], "YES", "NO")),
                   put(rep(who, sum(w))),
                   put(ifelse(sel[w], unname(file_of[tab$polarity[w]]), "")))
      names(cols) <- c(select_col, "decided_by", "panel_file")
      .record_choice(workbooks[[k]], "spatial_guide", cols)
    }
  }
  attr(panel, "files") <- files
  invisible(panel)
}

# "precursor > product" text as two numbers.
.parse_transition <- function(x){
  x <- trimws(as.character(x))
  x[is.na(x)] <- ""
  mz <- regmatches(x, regexec("^([0-9.]+)\\s*>\\s*([0-9.]+)$", x))
  part <- function(k) suppressWarnings(as.numeric(vapply(mz, function(m)
    if(length(m) == 3) m[k] else NA_character_, "")))
  list(parent = part(2), daughter = part(3))
}

# "Negative" / "Positive" from any spelling starting neg / pos.
.norm_polarity <- function(x){
  p <- tolower(substr(trimws(as.character(x)), 1, 3))
  ifelse(p %in% "neg", "Negative", ifelse(p %in% "pos", "Positive", NA_character_))
}

# Channel id per row: rows visited in `order` join the first earlier row with
# the same polarity and precursor/product within `tol`; other rows stay NA.
.spatial_channels <- function(polarity, parent, daughter, order, tol){
  ch <- rep(NA_integer_, length(parent))
  n <- 0L
  for(i in order){
    hit <- which(!is.na(ch) & polarity == polarity[i] &
                   abs(parent - parent[i]) <= tol &
                   abs(daughter - daughter[i]) <= tol)
    ch[i] <- if(length(hit)) ch[hit[1]] else (n <- n + 1L)
  }
  ch
}

# Write named columns into a sheet (replacing a column of the same name, or
# adding it at the end) and save the workbook in place.
.record_choice <- function(path, sheet, cols){
  res <- tryCatch({
    wb <- openxlsx::loadWorkbook(path)
    hdr <- as.character(unlist(openxlsx::read.xlsx(path, sheet = sheet, rows = 1,
                                                   colNames = FALSE,
                                                   skipEmptyCols = FALSE)))
    for(nm in names(cols)){
      j <- match(nm, hdr)
      if(is.na(j)){ hdr <- c(hdr, nm); j <- length(hdr) }
      x <- data.frame(cols[[nm]], stringsAsFactors = FALSE)
      names(x) <- nm
      openxlsx::writeData(wb, sheet, x, startCol = j, startRow = 1,
                          colNames = TRUE)
    }
    openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
    TRUE
  }, error = function(e) conditionMessage(e))
  if(!isTRUE(res))
    warning("writeSpatialPanel: could not record the choice in ", basename(path),
            " (", res, "). Is it open in Excel?", call. = FALSE)
  invisible(isTRUE(res))
}
