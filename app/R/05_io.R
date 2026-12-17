# ---------------------------------------------------------------------------
# Reading and checking user uploads
# ---------------------------------------------------------------------------

#' Read a user file: CSV/TSV/TXT, PANGAEA .tab (metadata header skipped) or an Excel sheet (XLS/XLSX).
#' Header rows and the first data row are found automatically (see 10_detect.R), so instrument
#' exports with several header rows work; each column is named from all its header rows.
#' All columns are returned as text; attributes: "ree_mapping" (suggested column per element),
#' "ree_candidates", "sheets", "sheet", "sheet_ree" (REE found per sheet), "source" (PANGAEA citation).
read_user_file <- function(path, name = basename(path), sheet = NULL) {
  r <- read_ree_table(path, name, sheet)
  df <- r$df
  if (!ncol(df)) stop("No table found in the file.")
  attr(df, "ree_mapping") <- r$mapping
  attr(df, "ree_candidates") <- r$candidates
  attr(df, "sheets") <- r$sheets
  attr(df, "sheet") <- r$sheet
  attr(df, "sheet_ree") <- r$sheet_ree
  attr(df, "spreadsheet_cols") <- r$spreadsheet_cols
  df
}

#' Citation, DOI and licence from the metadata block of a PANGAEA file
parse_pangaea_header <- function(h) {
  key <- sub("^([^\t:]+):\t.*$", "\\1", h)
  key[!grepl("^[^\t:]+:\t", h)] <- NA_character_
  field <- function(k) {
    i <- which(key == k)[1]
    if (is.na(i)) return(NA_character_)
    j <- i
    while (j < length(h) && is.na(key[j + 1]) && startsWith(h[j + 1], "\t")) j <- j + 1
    trimws(gsub("\\s+", " ", paste(sub("^[^\t]*\t", "", h[i:j]), collapse = " ")))
  }
  cit <- field("Citation")
  first_cit <- sub("[ ,;]+$", "", sub("\\s+In: .*$", "", cit))   # the dataset itself, not the bundle it is part of
  doi <- regmatches(first_cit, regexpr("10\\.[0-9]{4,}/[^ ,;]+", first_cit))
  list(type = "PANGAEA", citation = first_cit, doi = if (length(doi)) sub("[.,]$", "", doi) else NA_character_,
       licence = field("License"))
}

#' Map column names to REE symbols ("La", "La_ppm", "Nd (ppb)", "Yb [mg/kg]", "139La", ...; ratios such
#' as "Ce/Ce*" or "La/Yb" are not taken for the element). First matching column per element.
detect_ree_columns <- function(nms) {
  e <- cell_element(nms)
  ok <- !is.na(e) & e %in% REE
  out <- setNames(nms[ok], e[ok])
  out <- out[!duplicated(names(out))]
  out[REE[REE %in% names(out)]]
}

#' Name of the yttrium column ("Y", "Y_ppm", "Y (ppb)" ...), or NULL
detect_y_column <- function(nms) {
  e <- cell_element(nms)
  hit <- nms[!is.na(e) & e == "Y"]
  if (length(hit)) hit[1] else NULL
}

#' Most likely sample-ID column (last header part "Sample Name", "Sample label", "sample", "Label" ...)
guess_id_column <- function(nms) {
  last <- tolower(trimws(sub("^.*\\|", "", nms)))
  pats <- c("^sample.?name$", "^sample.?label$", "^sample.?code(/label)?$", "^sample.?id$", "^sample$", "^label$",
            "^name$", "^id$", "^event$")
  for (p in pats) { k <- which(grepl(p, last)); if (length(k)) return(nms[k[1]]) }
  NULL
}

#' Sort labels "naturally" and case-insensitively: sample2 < sample10, a < B
natural_sort <- function(x) {
  x <- unique(as.character(x))
  key <- vapply(x, function(s) {
    parts <- regmatches(s, gregexpr("[0-9]+|[^0-9]+", s))[[1]]
    paste(ifelse(grepl("^[0-9]+$", parts), formatC(suppressWarnings(as.numeric(parts)), width = 15, flag = "0", format = "f", digits = 0),
                 tolower(parts)), collapse = "")
  }, character(1))
  x[order(key, x)]
}

#' Classify unit strings or basis words per value: "mass", "molar" or NA
#' ("mass"/"molar"/"mole", or units such as "ppm", "mg/kg", "ng/g", "pmol/kg", "nmol/kg")
classify_basis <- function(u) {
  u <- trimws(as.character(u))
  ifelse(grepl("^(molar|mole?s?)$|mol", u, ignore.case = TRUE), "molar",
  ifelse(grepl("^mass$|ppm|ppb|ppt|g/g|g/kg|g/t|g g|mg|\u00b5g|ug|ng|pg", u, ignore.case = TRUE), "mass", NA_character_))
}

#' Unit named anywhere in a column name: list(unit = text found or NA, class = "mass"/"molar"/"counts"/NA)
unit_in_name <- function(nm) {
  pats <- c(molar = "(?<![A-Za-z])(p|n|\u00b5|u|m)?mol(/(k?g|l|ml))?(?![A-Za-z])",
            mass = "(?<![A-Za-z])(ppm|ppb|ppt|(p|n|\u00b5|u|m)?g/(k?g|t|l|ml)|g/t)(?![A-Za-z])",
            counts = "(?<![A-Za-z])(cps|counts?|intensity)(?![A-Za-z])")
  for (k in names(pats)) {
    m <- regmatches(nm, regexpr(pats[[k]], nm, perl = TRUE, ignore.case = TRUE))
    if (length(m)) return(list(unit = m, class = k))
  }
  list(unit = NA_character_, class = NA_character_)
}

#' Name of a column giving the basis or unit per row ("basis", "unit" or "units", any case), or NULL
find_basis_column <- function(nms) {
  hit <- nms[tolower(trimws(nms)) %in% c("basis", "unit", "units")]
  if (length(hit)) hit[1] else NULL
}

#' Unit basis from the units in the REE column names ("La [mg/kg]", "Nd_pmol/kg", "Ce (ppb)" ...)
#' @return list(basis = "mass"/"molar"/"mixed"/NA, units = distinct unit strings found)
guess_basis_from_units <- function(cols) {
  cols <- cols[!is.na(cols)]
  ui <- lapply(cols, unit_in_name)
  u <- unname(vapply(ui, `[[`, character(1), "unit")); cls <- unname(vapply(ui, `[[`, character(1), "class"))
  units <- unique(u[!is.na(u)])
  if (!length(cols) || all(is.na(cls))) return(list(basis = NA_character_, units = units))
  if (all(cls == "counts", na.rm = TRUE) && !anyNA(cls)) return(list(basis = "counts", units = units))
  if (anyNA(cls) || length(unique(cls)) > 1) return(list(basis = "mixed", units = units))
  list(basis = cls[1], units = units)
}

#' Guess the two ratio columns of a table of pre-computed ratios
guess_ratio_columns <- function(nms) {
  x <- grep("HREE|HLREE|H[/_.]?L|slope", nms, ignore.case = TRUE, value = TRUE)
  y <- grep("MREE|bulge", nms, ignore.case = TRUE, value = TRUE)
  list(x = if (length(x)) x[1] else NA_character_, y = if (length(y)) y[1] else NA_character_)
}

to_number <- function(v) {
  if (is.numeric(v)) return(v)
  suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(v)), fixed = TRUE)))
}

#' Read an own normalising reference: a file with exactly one row and the 14 REE (mass basis, ppm)
read_norm_file <- function(path, name = basename(path)) {
  df <- read_user_file(path, name)
  df <- df[rowSums(!is.na(df)) > 0, , drop = FALSE]
  if (nrow(df) != 1) stop("The reference file must contain exactly one data row (found ", nrow(df), ").")
  cols <- detect_ree_columns(names(df))
  miss <- setdiff(REE, names(cols))
  if (length(miss)) stop("Own reference: missing column(s) ", paste(miss, collapse = ", "), ".")
  v <- vapply(REE, function(el) to_number(df[[cols[[el]]]]), numeric(1))
  if (any(!is.finite(v) | v <= 0)) stop("Own reference: all values must be positive numbers.")
  v
}

#' Turn an upload into plot-ready data.
#' @param mode "concentrations" or "ratios"
#' @param cfg calculation options, see `default_cfg()`
#' @param lambda also compute the lambda coordinates (-lambda1, -lambda2; slow for large files)
#' @return list(data, messages, mapping, extra, conc, meas): `mapping` lists which file column was used
#'   for which element, `extra` holds all other columns of the file, `conc` the Y + La..Lu table and
#'   `meas` a logical matrix of measured values (all row-aligned with `data`; `data$row` is the row
#'   number in the uploaded file)
#' @param mapping optional named character vector element -> column (La..Lu, optionally Y; NA = not
#'   used). Default: the suggestion stored with the file (attr "ree_mapping") or the column names.
prepare_user_data <- function(df, mode = "concentrations", basis = "mass", cfg = default_cfg(),
                              group_col = NULL, id_col = NULL, xcol = NULL, ycol = NULL, lambda = FALSE,
                              mapping = NULL) {
  msgs <- character()
  map_in <- mapping
  keep <- rowSums(!is.na(df)) > 0
  row_id <- which(keep)                       # row number in the file (header not counted)
  df <- df[keep, , drop = FALSE]
  if (nrow(df) == 0) stop("The file contains no data rows.")
  sample <- if (!is.null(id_col) && id_col %in% names(df)) as.character(df[[id_col]]) else
    sprintf("row%03d", row_id)
  group <- if (!is.null(group_col) && group_col %in% names(df)) as.character(df[[group_col]]) else
    rep("my data", nrow(df))
  group[is.na(group) | group == ""] <- "(no group)"
  mapping <- data.frame(element = character(), column = character(), stringsAsFactors = FALSE)
  conc <- NULL; meas <- NULL

  if (mode == "ratios") {
    if (is.null(xcol) || is.na(xcol) || !xcol %in% names(df)) stop("Pick the HREE/LREE column.")
    if (is.null(ycol) || is.na(ycol) || !ycol %in% names(df)) stop("Pick the MREE/MREE* column.")
    out <- data.frame(row = row_id, sample = sample, group = group, x = to_number(df[[xcol]]),
                      y = to_number(df[[ycol]]), stringsAsFactors = FALSE)
    mapping <- data.frame(element = c("HREE/LREE", "MREE/MREE*"), column = c(xcol, ycol),
                          stringsAsFactors = FALSE)
    used <- c(xcol, ycol)
    if (isTRUE(lambda)) msgs <- c(msgs, "Lambda space needs REE concentrations; it is not available for pre-computed ratios.")
  } else {
    ree_map <- map_in
    if (is.null(ree_map)) {
      # suggestion stored when the file was read; elements whose column is gone (renamed or added
      # afterwards) are taken from the column names
      by_name <- c(detect_ree_columns(names(df)), Y = detect_y_column(names(df)) %||% NA_character_)
      ree_map <- attr(df, "ree_mapping")
      if (is.null(ree_map)) ree_map <- by_name else {
        gone <- setdiff(names(by_name), names(ree_map)[!is.na(ree_map) & ree_map %in% names(df)])
        ree_map[gone] <- by_name[gone]
      }
    }
    ree_map <- ree_map[!is.na(ree_map) & ree_map %in% names(df)]
    cols <- ree_map[intersect(REE, names(ree_map))]
    miss <- check_ree_columns(names(cols), cfg)
    if (length(miss)) {
      stop("Missing REE column(s): ", paste(miss, collapse = ", "),
           ". Assign them under 'Column mapping', or name the columns with the element symbol (e.g. 'La', 'La_ppm').")
    }
    conc <- as.data.frame(matrix(NA_real_, nrow(df), length(REE), dimnames = list(NULL, REE)))
    for (el in names(cols)) conc[[el]] <- to_number(df[[cols[[el]]]])
    ycol_name <- if ("Y" %in% names(ree_map)) ree_map[["Y"]] else NULL
    conc$Y <- if (!is.null(ycol_name)) to_number(df[[ycol_name]]) else NA_real_    # spectra tab only
    # entries that are not numbers ("<0.001", "n.d.") become missing; keep the text for the results table
    txt <- character(nrow(df))
    for (el in c(if (!is.null(ycol_name)) "Y", names(cols))) {
      raw <- trimws(as.character(df[[if (el == "Y") ycol_name else cols[[el]]]]))
      bad <- !is.na(raw) & nzchar(raw) & is.na(conc[[el]])
      txt[bad] <- paste0(txt[bad], ifelse(nzchar(txt[bad]), "; ", ""), el, ": ", raw[bad])
    }
    n_txt <- sum(nzchar(txt))
    if (n_txt) msgs <- c(msgs, sprintf("%d sample(s) have non-numeric REE entries (e.g. '%s'); they are treated as missing and listed in the results table.",
                                     n_txt, sub("^[A-Za-z]+: ", "", strsplit(txt[nzchar(txt)][1], "; ")[[1]][1])))
    cm <- as.matrix(conc[, c("Y", REE)])
    nonpos <- sum(!is.na(cm) & cm <= 0, na.rm = TRUE)
    if (nonpos) msgs <- c(msgs, sprintf("%d zero/negative concentration value(s) were treated as missing.", nonpos))
    meas <- !is.na(cm) & cm > 0; dimnames(meas) <- list(NULL, c("Y", REE))
    bcol <- find_basis_column(names(df))
    b <- rep_len(tolower(trimws(as.character(basis))), nrow(df))
    if (!is.null(bcol)) {                      # per-row basis or unit column ("basis", "unit", "units")
      bc <- classify_basis(df[[bcol]])
      braw <- trimws(as.character(df[[bcol]]))
      unrec <- is.na(bc) & !is.na(braw) & nzchar(braw)
      if (any(unrec)) msgs <- c(msgs, sprintf(
        "%d row(s) with an unrecognised entry in the '%s' column use the basis selected above.", sum(unrec), bcol))
      b[!is.na(bc)] <- bc[!is.na(bc)]
    }
    lg <- if (identical(cfg$gd_method, "BLambdaR")) lambda_gd_anomaly(conc, b) else NULL
    r <- ree_ratios(conc, b, cfg, lambda_gd_anom = lg)
    sum_ree <- rowSums(ifelse(meas[, REE, drop = FALSE], cm[, REE, drop = FALSE], 0))   # sum of the measured REE
    sum_ree[rowSums(meas[, REE, drop = FALSE]) == 0] <- NA_real_
    rough_els <- attr(r, "rough_els")
    out <- data.frame(row = row_id, sample = sample, group = group, x = r$HREE_LREE, y = r$MREE_MREEstar,
                      Ce_Ceanom = r$Ce_Ceanom, La_Laanom = r$La_Laanom, Eu_Euanom = r$Eu_Euanom,
                      Gd_Gdstar = r$Gd_Gdstar, Gd_anth = r$Gd_anth, REE_rough = r$REE_rough,
                      n_estimated = r$n_estimated, n_REE_measured = rowSums(meas[, REE, drop = FALSE]),
                      sum_REE = unname(sum_ree), basis = rep_len(b, nrow(df)), non_numeric = txt, stringsAsFactors = FALSE)
    if (isTRUE(lambda)) {
      bl <- blambda(conc, b, anomalies = c(Gd = identical(cfg$gd, "ignore")))
      out$lx <- -bl$lambda1; out$ly <- -bl$lambda2
      out$lambda_rough <- bl$lambda_rough
      out <- cbind(out, bl[, c("lambda0", "lambda1", "lambda2", "lambda3", "lambda4", "tau1", "tau2", "tau3", "tau4")])
    }
    mapping <- data.frame(element = names(cols), column = unname(cols), stringsAsFactors = FALSE)
    mapping <- mapping[match(REE[REE %in% mapping$element], mapping$element), ]
    used <- unname(cols)
    if (!is.null(ycol_name)) {
      mapping <- rbind(data.frame(element = "Y", column = ycol_name, stringsAsFactors = FALSE), mapping)
      used <- c(used, ycol_name)
    }
    nm <- setdiff(REE, names(cols))
    if (length(nm)) msgs <- c(msgs, sprintf("Not mapped: %s.", paste(nm, collapse = ", ")))
    if (identical(cfg$gap, "interpolate") && any(out$n_estimated > 0, na.rm = TRUE)) {
      msgs <- c(msgs, sprintf("%d sample(s) have estimated Pr/Tb/Tm/Lu (log-linear interpolation of neighbours).",
                              sum(out$n_estimated > 0, na.rm = TRUE)))
    }
    if (identical(cfg$gap, "groupmean") && any(out$n_estimated > 0, na.rm = TRUE)) {
      msgs <- c(msgs, sprintf("%d sample(s) lack some of the elements in the HREE/MREE/LREE groups (group means use the rest).",
                              sum(out$n_estimated > 0, na.rm = TRUE)))
    }
    left_out <- setdiff(ROUGH_ELEMENTS, rough_els)
    if (length(left_out) && is.null(cfg$rough_els))
      msgs <- c(msgs, sprintf("REE roughness without %s (missing in most samples), for your data and the reference data alike.",
                              paste(left_out, collapse = ", ")))
    if (nrow(out) && !any(is.finite(out$REE_rough))) {
      msgs <- c(msgs, "REE roughness could not be calculated (too few of Pr, Nd, Sm, Gd, Tb, Dy, Ho, Er, Tm, Yb and Lu measured).")
    }
  }
  extra <- df[, setdiff(names(df), used), drop = FALSE]
  list(data = out, messages = msgs, mapping = mapping, extra = extra, conc = conc, meas = meas,
       rough_els = if (mode == "ratios") NULL else rough_els)
}

#' Combine several uploaded tables into one (e.g. sediment and water-column data in separate files).
#' The mapped REE (and Y) columns of each file are renamed to the element symbols, so that the files
#' line up; all other columns are kept (missing in the other files). Added columns: `file` (file name),
#' `Sample ID` (the sample-ID column guessed in each file) and `basis` (unit basis per row: from a basis
#' or unit column of the file, else from the units in its REE column names; NA if unknown, then the
#' basis chosen in the app is used).
#' @param dfs list of tables from read_user_file(); @param names file names
#' @return one table (all columns as text) with the attributes "ree_mapping", "ree_candidates" and
#'   "files" (data.frame: file, rows, n_REE, basis)
combine_user_files <- function(dfs, names) {
  names <- make.unique(basename(names), sep = " ")
  els <- c(REE, "Y")
  info <- data.frame(file = names, rows = 0L, n_REE = 0L, basis = NA_character_, stringsAsFactors = FALSE)
  parts <- lapply(seq_along(dfs), function(i) {
    df <- dfs[[i]]
    m <- attr(df, "ree_mapping"); m <- m[!is.na(m) & m %in% names(df)]
    keep <- df[rowSums(!is.na(df)) > 0, , drop = FALSE]
    out <- keep
    # columns named like an element symbol that are not the mapped column must not clash with it
    clash <- setdiff(intersect(names(out), names(m)), m)
    names(out)[names(out) %in% clash] <- paste0(names(out)[names(out) %in% clash], " (unused)")
    names(out)[match(m, names(out))] <- names(m)
    bcol <- find_basis_column(names(keep))
    b <- if (!is.null(bcol)) classify_basis(keep[[bcol]]) else {
      ub <- guess_basis_from_units(m[intersect(REE, names(m))])$basis
      rep(if (isTRUE(ub %in% c("mass", "molar"))) ub else NA_character_, nrow(keep))
    }
    if (!is.null(bcol)) out[[bcol]] <- NULL
    idg <- guess_id_column(names(keep))
    sid <- if (!is.null(idg)) as.character(keep[[idg]]) else rep(NA_character_, nrow(keep))
    info$rows[i] <<- nrow(keep); info$n_REE[i] <<- sum(names(m) %in% REE)
    ub <- unique(stats::na.omit(b)); info$basis[i] <<- if (length(ub) == 1) ub else if (length(ub) > 1) "per row" else NA_character_
    out <- out[, setdiff(names(out), c("file", "Sample ID", "basis")), drop = FALSE]
    cbind(data.frame(file = rep(names[i], nrow(keep)), `Sample ID` = sid, basis = b,
                     check.names = FALSE, stringsAsFactors = FALSE), out)
  })
  cols <- unique(unlist(lapply(parts, names)))
  cols <- c(c("file", "Sample ID", "basis"), intersect(els, cols), setdiff(cols, c("file", "Sample ID", "basis", els)))
  parts <- lapply(parts, function(p) { for (cn in setdiff(cols, names(p))) p[[cn]] <- NA_character_; p[, cols, drop = FALSE] })
  res <- do.call(rbind, parts); rownames(res) <- NULL
  if (all(is.na(res[["Sample ID"]]))) res[["Sample ID"]] <- NULL
  present <- intersect(els, names(res))
  mp <- setNames(rep(NA_character_, length(els)), els); mp[present] <- present
  attr(res, "ree_mapping") <- mp
  attr(res, "ree_candidates") <- setNames(lapply(els, function(e) if (e %in% present) e else character()), els)
  attr(res, "files") <- info
  res
}
