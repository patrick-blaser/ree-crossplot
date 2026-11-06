# ---------------------------------------------------------------------------
# Reading data sheets with unknown layout (instrument exports, multi-row headers)
# and suggesting which column holds which REE.
#
# read_sheet()       -> cells of one table (CSV/TSV/TXT, PANGAEA .tab, XLS/XLSX sheet) as text
# structure_sheet()  -> finds the header block and the first data row, builds one name per column
#                       from all header rows (e.g. "139 La [ He ] · Conc. [ ppb ]")
# suggest_ree_mapping() -> ranks the candidate columns for each element
# ---------------------------------------------------------------------------

REE_NAMES <- c(La = "lanthanum", Ce = "cerium", Pr = "praseodymium", Nd = "neodymium", Sm = "samarium",
               Eu = "europium", Gd = "gadolinium", Tb = "terbium", Dy = "dysprosium", Ho = "holmium",
               Er = "erbium", Tm = "thulium", Yb = "ytterbium", Lu = "lutetium", Y = "yttrium")
# isotopes usually measured for each REE (first = preferred when several are available)
PREF_MASS <- c(La = 139, Ce = 140, Pr = 141, Nd = 146, Sm = 147, Eu = 153, Gd = 157, Tb = 159, Dy = 163,
               Ho = 165, Er = 166, Tm = 169, Yb = 172, Lu = 175, Y = 89)
# an element symbol on its own, optionally with a one-letter prefix for dissolved/particulate/total
# ("dNd", "pLa", "tCe")
REE_SYM_PATTERN <- "(?<![A-Za-z])[dpt]?(La|Ce|Pr|Nd|Sm|Eu|Gd|Tb|Dy|Ho|Er|Tm|Yb|Lu|Y)(?![a-z])"
# a lowercase word after the symbol is fine ("La diss", "Nd dissolved", "La ppm"), except these
NOT_CONC_WORDS <- "lab|id|no|nr|number|sample|anom|anomaly|ratio|star|rank|flag|qc|code|order|index"

#' Element (La..Lu or Y) named in one header cell, or NA. A cell names an element when the symbol
#' stands on its own ("La", "139La", "La139(LR)", "1:139La", "139  La  [ He ]", "La_ppm", "La [mg/kg]")
#' or the element name is written out ("Lanthanum [mg/kg]"). Cells naming two different elements
#' (ratios such as "La/Yb", "Ce/Ce*") and internal standards ("Tm (ISTD)") give NA.
cell_element <- function(x) {
  x <- as.character(x)
  out <- rep(NA_character_, length(x))
  for (i in seq_along(x)) {
    s <- x[i]
    if (is.na(s) || !nzchar(trimws(s))) next
    if (grepl("ISTD|internal", s, ignore.case = TRUE)) next
    if (grepl("*", s, fixed = TRUE)) next                           # anomalies such as Ce/Ce*
    parts <- strsplit(s, "/", fixed = TRUE)[[1]]                    # ratios such as La/Yb, 1:147Sm/1:149Sm
    if (length(parts) > 1 && sum(grepl(REE_SYM_PATTERN, parts, perl = TRUE)) >= 2) next
    m <- gregexpr(REE_SYM_PATTERN, s, perl = TRUE)
    syms <- sub("^[dpt]", "", regmatches(s, m)[[1]])
    if (length(syms)) {
      pos <- m[[1]] + attr(m[[1]], "match.length")
      ok <- vapply(seq_along(syms), function(k) {
        rest <- substring(s, pos[k])
        # "Nd lab #", "Ce anomaly": a following word that marks something other than a concentration
        w <- regmatches(rest, regexpr("^[ _.]+[a-z\u00b5]+", rest))
        if (!length(w)) return(TRUE)
        !grepl(paste0("^[ _.]+(", NOT_CONC_WORDS, ")$"), w)
      }, logical(1))
      syms <- unique(syms[ok])
    }
    nm <- names(REE_NAMES)[vapply(REE_NAMES, function(n) grepl(paste0("\\b", n, "\\b"), s, ignore.case = TRUE), logical(1))]
    syms <- unique(c(syms, nm))
    if (length(syms) == 1) out[i] <- syms
  }
  out
}

#' First isotope mass in a header cell (an integer between 85 and 180), or NA
cell_mass <- function(x) {
  vapply(as.character(x), function(s) {
    if (is.na(s)) return(NA_real_)
    n <- suppressWarnings(as.numeric(regmatches(s, gregexpr("(?<![0-9.])[0-9]{2,3}(?![0-9.])", s, perl = TRUE))[[1]]))
    n <- n[is.finite(n) & n >= 85 & n <= 180]
    if (length(n)) n[1] else NA_real_
  }, numeric(1), USE.NAMES = FALSE)
}

#' Numbers, or entries standing for a value below/above a limit ("<0.001", "n.d.", "bdl")
is_num_like <- function(v) {
  v <- trimws(as.character(v))
  is_num_text(v) | grepl("^[<>\u2264\u2265]\\s*[0-9.,]+", v) |
    tolower(v) %in% c("n.d.", "nd", "n.d", "bdl", "b.d.l.", "<dl", "<lod", "<loq", "-", "--", "na", "n/a", "nan")
}

is_num_text <- function(v) {
  v <- trimws(as.character(v))
  ok <- !is.na(v) & nzchar(v)
  r <- rep(FALSE, length(v))
  r[ok] <- !is.na(suppressWarnings(as.numeric(gsub(",", ".", v[ok], fixed = TRUE))))
  r
}

#' Sheet names of a workbook (NULL for text files)
sheet_names <- function(path, name = basename(path)) {
  ext <- tolower(tools::file_ext(name))
  if (!ext %in% c("xls", "xlsx")) return(NULL)
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Excel files need the readxl package; please save the sheet as CSV.")
  readxl::excel_sheets(path)
}

#' All cells of one table as a character matrix (no header interpretation).
#' PANGAEA metadata headers ("/* ... */") are removed; their citation is kept in attr(, "source").
read_sheet <- function(path, name = basename(path), sheet = NULL, n_max = Inf) {
  ext <- tolower(tools::file_ext(name))
  if (ext %in% c("xls", "xlsx")) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("Excel files need the readxl package; please save the sheet as CSV.")
    d <- suppressMessages(readxl::read_excel(path, sheet = if (is.null(sheet)) 1 else sheet,
                                             col_names = FALSE, col_types = "text", .name_repair = "minimal",
                                             n_max = n_max))
    m <- as.matrix(as.data.frame(d, stringsAsFactors = FALSE))
    if (!length(m)) m <- matrix(character(), 0, 0)
    dimnames(m) <- NULL
    return(m)
  }
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(lines)) lines[1] <- sub("^\ufeff", "", lines[1])
  first <- which(nzchar(trimws(lines)))[1]
  if (is.na(first)) stop("The file is empty.")
  src <- NULL
  if (startsWith(trimws(lines[first]), "/*")) {               # PANGAEA metadata header
    end <- which(trimws(lines) == "*/" | grepl("\\*/\\s*$", lines))
    end <- end[end >= first][1]
    if (is.na(end)) stop("The file starts with a '/*' header that is never closed ('*/').")
    src <- parse_pangaea_header(lines[first:end])
    lines <- lines[-seq_len(end)]
  }
  lines <- lines[nzchar(trimws(lines))]
  if (!length(lines)) stop("The file contains no data table.")
  probe <- head(lines, 30)
  cnt <- function(ch) sum(lengths(regmatches(probe, gregexpr(ch, probe, fixed = TRUE))))
  seps <- c(`,` = cnt(","), `;` = cnt(";"), `\t` = cnt("\t"))
  sep <- if (!is.null(src)) "\t" else names(which.max(seps))
  if (max(seps) == 0) sep <- ""                                   # single column / whitespace
  ncol_max <- max(lengths(strsplit(probe, if (sep == "") "[[:space:]]+" else sep, fixed = sep != "")), 1)
  con <- textConnection(lines, encoding = "UTF-8"); on.exit(close(con))
  d <- utils::read.table(con, header = FALSE, sep = sep, quote = if (is.null(src)) "\"" else "",
                         comment.char = "", colClasses = "character", fill = TRUE, strip.white = TRUE,
                         na.strings = character(), check.names = FALSE, blank.lines.skip = TRUE,
                         col.names = paste0("V", seq_len(max(ncol_max, 1))), flush = FALSE)
  m <- as.matrix(d); dimnames(m) <- NULL
  if (sep == ";") attr(m, "decimal_comma") <- TRUE
  if (!is.null(src)) attr(m, "source") <- src
  m
}

col_letter <- function(j) {
  vapply(j, function(k) { s <- ""; while (k > 0) { r <- (k - 1) %% 26; s <- paste0(LETTERS[r + 1], s); k <- (k - 1) %/% 26 }; s },
         character(1))
}

#' Find header rows and data rows of a cell matrix and name the columns.
#' @return list(df = data.frame of text with one name per column, header_rows, data_start,
#'   element = element named in each column header (NA if none), mass = isotope mass per column)
structure_sheet <- function(m) {
  m[is.na(m)] <- ""
  m <- trimws(m)
  nr <- nrow(m); nc <- ncol(m)
  empty <- list(df = data.frame(), header_rows = integer(), data_start = 1L, element = character(), mass = numeric())
  if (!nr || !nc) return(empty)
  # drop columns that are completely empty
  keepc <- colSums(matrix(nzchar(m), nr, nc)) > 0
  idx <- which(keepc); m <- m[, keepc, drop = FALSE]; nc <- ncol(m)
  top <- seq_len(min(40, nr))
  el <- matrix(NA_character_, length(top), nc)
  for (r in top) {                                     # only text cells can name an element
    tx <- nzchar(m[r, ]) & !is_num_text(m[r, ])
    if (any(tx)) el[r, tx] <- cell_element(m[r, tx])
  }
  n_el <- apply(el, 1, function(v) length(unique(v[!is.na(v) & v != "Y"])))
  if (max(n_el) >= 3) {
    r_el <- which(n_el == max(n_el))[1]
    cand <- which(!is.na(el[r_el, ]))
  } else {                                             # no REE header found: first row is the header
    r_el <- 1L; cand <- seq_len(nc)
  }
  mass_row <- cell_mass(m[r_el, ])
  header_like <- function(r) {
    v <- m[r, cand]; ne <- nzchar(v)
    if (!any(ne)) return(NA)                           # empty in the candidate columns
    num <- is_num_like(v[ne])
    if (mean(num) < 0.5) return(TRUE)
    mm <- mass_row[cand][ne]; nv <- suppressWarnings(as.numeric(v[ne]))
    ok <- is.finite(mm) & is.finite(nv)
    is_mass <- sum(ok) >= 3 && mean(abs(nv[ok] - mm[ok]) < 0.5) >= 0.8    # a row of isotope masses
    if (is_mass) mass_rows <<- c(mass_rows, r)
    is_mass
  }
  mass_rows <- integer()
  last_h <- r_el; r <- r_el + 1
  while (r <= nr && r <= r_el + 10) {
    h <- header_like(r)
    if (isTRUE(h)) { last_h <- r; r <- r + 1; next }
    if (is.na(h)) {                                    # empty: header only if a header row follows
      nxt <- r + 1
      while (nxt <= nr && is.na(header_like(nxt)) && nxt <= r_el + 10) nxt <- nxt + 1
      if (nxt <= nr && isTRUE(header_like(nxt))) { last_h <- nxt; r <- nxt + 1; next }
    }
    break
  }
  first_h <- r_el                                      # text rows directly above belong to the header
  while (first_h > 1 && first_h > r_el - 3 && mean(is_num_like(m[first_h - 1, nzchar(m[first_h - 1, ])])) < 0.5 &&
         any(nzchar(m[first_h - 1, ]))) first_h <- first_h - 1
  hr <- first_h:last_h
  data_start <- last_h + 1
  h <- m[hr, , drop = FALSE]
  for (r in intersect(mass_rows, hr)) {                # numbers in mass rows (masses, run counters) add nothing to the names
    i <- match(r, hr); h[i, is_num_text(h[i, ])] <- ""
  }
  # merged header cells (e.g. "139 La [He]" over "Conc." and "Conc. RSD"): fill to the right where
  # a lower header row has an entry
  if (nrow(h) > 1) {
    for (i in seq_len(nrow(h) - 1)) {
      below <- apply(h[(i + 1):nrow(h), , drop = FALSE], 2, function(v) any(nzchar(v)))
      for (j in seq_len(nc)[-1]) if (!nzchar(h[i, j]) && below[j] && nzchar(h[i, j - 1])) h[i, j] <- h[i, j - 1]
    }
  }
  nm <- apply(h, 2, function(v) { v <- gsub("\\s+", " ", v[nzchar(v)]); paste(unique(v), collapse = " | ") })
  nm[!nzchar(nm)] <- paste0("column ", col_letter(idx[!nzchar(nm)]))
  nm <- make.unique(nm, sep = " #")
  els <- apply(h, 2, function(v) { e <- unique(stats::na.omit(cell_element(v))); if (length(e) == 1) e else NA_character_ })
  ms <- apply(h, 2, function(v) { x <- stats::na.omit(cell_mass(v)); if (length(x)) x[1] else NA_real_ })
  body <- if (data_start <= nr) m[data_start:nr, , drop = FALSE] else m[0, , drop = FALSE]
  body <- body[rowSums(matrix(nzchar(body), nrow(body))) > 0, , drop = FALSE]    # blank lines
  df <- as.data.frame(body, stringsAsFactors = FALSE)
  names(df) <- nm
  df[] <- lapply(df, function(v) { v[!nzchar(v)] <- NA_character_; v })
  list(df = df, header_rows = hr, data_start = data_start, element = setNames(els, nm), mass = setNames(ms, nm),
       spreadsheet_cols = setNames(col_letter(idx), nm))
}

#' Rank the candidate columns for each REE (and Y).
#' @return list(mapping = named character vector element -> column (NA if none), candidates = list
#'   element -> columns ordered by score)
suggest_ree_mapping <- function(st) {
  df <- st$df; els <- st$element; ms <- st$mass
  nms <- names(df)
  # columns whose header names no element: fall back to the classic name detection ("La", "La_ppm")
  if (!length(els) || all(is.na(els))) {
    els <- setNames(cell_element(nms), nms); ms <- setNames(cell_mass(nms), nms)
  }
  numfrac <- vapply(df, function(v) { ne <- !is.na(v) & nzchar(v); if (!any(ne)) 0 else mean(is_num_text(v[ne])) }, numeric(1))
  nnum <- vapply(df, function(v) sum(is_num_text(v)), numeric(1))
  score <- function(col, e) {
    s <- 2 * numfrac[[col]]
    if (grepl("conc|ppm|ppb|ppt|g/g|g/kg|mol|g/l|g/ml", col, ignore.case = TRUE)) s <- s + 3
    if (grepl("rsd|%|\\bsd\\b|stdev|std ?dev|stderr|std ?err|error|\\berr\\b|\\b[12]s\\b|sigma|uncert|\\bunc\\b|\\blod\\b|\\bloq\\b|\\bdl\\b|detection|blank|\\bbkg\\b",
              col, ignore.case = TRUE)) s <- s - 5
    if (grepl("cps|counts|intensity", col, ignore.case = TRUE)) s <- s - 1
    if (grepl("normali[sz]ed|\\bnorm\\b|/ ?(paas|pass|chondrite|shale|nasc|eus)\\b|_n\\b", col, ignore.case = TRUE)) s <- s - 2
    if (is.finite(ms[[col]])) s <- s + if (ms[[col]] == PREF_MASS[[e]]) 1 else 0.5
    s
  }
  targets <- c(REE, "Y")
  cands <- setNames(lapply(targets, function(e) {
    cc <- nms[!is.na(els) & els == e & nnum > 0]
    if (!length(cc)) return(character())
    sc <- vapply(cc, score, numeric(1), e = e)
    cc[order(-sc, match(cc, nms))]
  }), targets)
  mapping <- vapply(cands, function(cc) if (length(cc)) cc[1] else NA_character_, character(1))
  list(mapping = mapping, candidates = cands)
}

#' Read and structure a file in one go; for workbooks the sheet with the most REE is used unless
#' `sheet` is given.
#' @return list(df, mapping, candidates, sheet, sheets, sheet_score, source, header_rows, data_start)
read_ree_table <- function(path, name = basename(path), sheet = NULL) {
  sheets <- sheet_names(path, name)
  one <- function(sh) {
    m <- read_sheet(path, name, sh)
    st <- structure_sheet(m)
    sg <- suggest_ree_mapping(st)
    list(st = st, sg = sg, src = attr(m, "source"), n_ree = sum(!is.na(sg$mapping[REE])))
  }
  if (is.null(sheets)) {
    r <- one(NULL); scores <- NULL; sh <- NULL
  } else {
    # count the REE in the top rows of every sheet (fast), then read the chosen sheet completely
    n_top <- vapply(sheets, function(s) tryCatch({
      st <- structure_sheet(read_sheet(path, name, s, n_max = 45))
      as.integer(sum(!is.na(suggest_ree_mapping(st)$mapping[REE])))
    }, error = function(e) 0L), integer(1))
    scores <- setNames(n_top, sheets)
    if (is.null(sheet) || !sheet %in% sheets) {
      bonus <- ifelse(grepl("conc|final|result|corr|sample|smpl", sheets, ignore.case = TRUE), 1, 0) -
               ifelse(grepl("raw|drift|std|blank|tpb|cps|count|calib", sheets, ignore.case = TRUE), 1, 0)
      sh <- sheets[which.max(n_top * 10 + bonus)]
    } else sh <- sheet
    r <- one(sh)
  }
  df <- r$st$df
  if (!is.null(r$src)) attr(df, "source") <- r$src
  list(df = df, mapping = r$sg$mapping, candidates = r$sg$candidates, sheet = sh, sheets = sheets,
       sheet_ree = scores, header_rows = r$st$header_rows, data_start = r$st$data_start,
       spreadsheet_cols = r$st$spreadsheet_cols)
}
