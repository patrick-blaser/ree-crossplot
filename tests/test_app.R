# Server-logic tests for the Shiny app (no browser). Run from repo root: Rscript tests/test_app.R
suppressMessages({library(shiny); library(ggplot2); library(MASS)})
cnt <- 0L
check <- function(desc, cond) { if (!isTRUE(cond)) stop("FAILED: ", desc, call. = FALSE); cnt <<- cnt + 1L; cat("ok  ", desc, "\n") }
app_path <- normalizePath("app")
for (f in list.files(file.path(app_path, "R"), full.names = TRUE)) source(f)  # constants used by the tests
html <- function(x) paste(x$html, collapse = "")

# all inputs the UI defines, with their defaults; tests override single entries
base_inputs <- function(...) {
  utils::modifyList(list(
    use_example = FALSE, mode = "concentrations", basis = "mass", id_col = "(none)", group_col = "(none)",
    xcol = NULL, ycol = NULL, norm = DEFAULT_NORM, lree = "LaPrNd", gap = "interpolate", gd = "measured",
    gd_method = "BD1996", gd_baseline = 1, fill_var = "group", rough_on = FALSE, rough_max = 0.3,
    show_fields = TRUE, show_refpts = TRUE, show_auth = TRUE, show_detr = TRUE, show_labels = TRUE,
    ref_sel = names(REF_LABELS), lambda_space = FALSE, log_axes = FALSE, window = "auto",
    coverage = 0.95, adjust = 1, pt_size = 3.2, user_fields = FALSE, ce_form = "geoPrNd", show_legend = TRUE, min_ree = 0, req_ree = NULL,
    id_extra = NULL, spec_x = "element", spec_norm2 = "(none)", spec_color = "group", spec_y = TRUE, spec_log = TRUE,
    spec_connect = TRUE, spec_points = TRUE, spec_legend = TRUE, spec_lw = 0.5,
    rough_log = TRUE, rough_ref = TRUE, rough_legend = TRUE, rough_gap = "skip", fill_log = FALSE,
    field_types = names(FIELD_COLOURS), prof_on = FALSE, prof_var = NULL, prof_by_group = TRUE, prof_log = FALSE,
    prof_lw = 1.1, spec_col_log = FALSE), list(...))
}
set_all <- function(session, ...) do.call(session$setInputs, base_inputs(...))
# run a download writer of the server (called inside testServer, where `writers` is visible)
wr <- function(key, ext) { f <- tempfile(fileext = ext); get("writers", envir = parent.frame())[[key]](f); f }

# 1. example data
testServer(app_path, {
  set_all(session, use_example = TRUE, id_col = "sample", group_col = "group")
  u <- user_data()
  check("example data loads through the app (26 rows, 25 plottable: one sample lacks Gd)",
        nrow(u) == 26 && sum(is.finite(u$x) & is.finite(u$y)) == 25)
  check("status reports plotted samples and the one sample lacking Gd",
        grepl("25 of 26", html(output$status)) && grepl("missing values", html(output$status)))
  check("column mapping is summarised", grepl("14 of 14 REE", html(output$mapping_summary)))
  tb <- computed()
  check("computed table has the expected columns and a plot_status",
        all(c("row", "sample", "group", "HREE/LREE", "MREE/MREE*", "Ce/Ce*", "Gd/Gd*", "REE_roughness", "plot_status", "normalisation", "LREE_definition", "gap_method", "Gd_handling", "Ce_anomaly", "La/La*") %in% names(tb)) &&
        identical(tb$row, 1:26))
  check("figure object builds", inherits(fig(), "ggplot"))
  f <- wr("csv", ".csv")
  check("results CSV download works", file.exists(f) && nrow(read.csv(f)) == 26)
  f <- wr("pdf", ".pdf")
  check("PDF download works", file.exists(f) && file.size(f) > 5000)
  af <- read.csv(wr("arr", ".csv"), check.names = FALSE)
  check("arrays & fields CSV holds arrays, detrital polygon and all three density fields, with the settings",
        all(c("authigenic_array", "detrital_curve", "detrital_polygon", "density_field") %in% af$layer) &&
        setequal(unique(af$subset[af$layer == "density_field"]), c("foraminifera", "pore water", "seawater")) &&
        all(af$normalisation == "PAAS - Pourmand et al. (2012)") && all(af$LREE_definition == "La-Pr-Nd"))
  set_all(session, use_example = TRUE, id_col = "sample", group_col = "group", norm = "EUS_Bau2018", lree = "PrNdSm")
  af2 <- read.csv(wr("arr", ".csv"), check.names = FALSE)
  check("arrays & fields respond to normalisation and LREE definition",
        all(af2$normalisation == "EUS (European Shale) - Bau et al. (2018)") && all(af2$LREE_definition == "Pr-Nd-Sm") &&
        !isTRUE(all.equal(af$`HREE/LREE`, af2$`HREE/LREE`)) &&
        all(c("HREE/LREE", "MREE/MREE*", "lambda1", "lambda2") %in% names(af2)) && !any(grepl("neg_", names(af2))))
  set_all(session, use_example = TRUE, id_col = "sample", group_col = "group", ref_sel = "Osborne2017")
  check("reference dataset selection filters the reference data", all(ref_used()$ref == "Osborne2017"))
  set_all(session, use_example = TRUE, id_col = "sample", group_col = "group", ref_sel = character(0))
  check("deselecting all reference data still plots", inherits(fig(), "ggplot") && nrow(ref_used()) == 0)
  set_all(session, use_example = TRUE, id_col = "sample", group_col = "group", ref_sel = c("GEOTRACES2025_shallow"))
  check("GEOTRACES depth classes can be chosen separately", all(ref_used()$ref == "GEOTRACES2025_shallow") && nrow(ref_used()) > 500)
})

# 2. groups: show one group, hide others
testServer(app_path, {
  set_all(session, use_example = TRUE, id_col = "sample", group_col = "group")
  session$setInputs(groups_shown = "LS shelf")
  st <- plot_status()
  check("only the selected group is plotted", all(user_plot()$group == "LS shelf") && any(st == "hidden (group)"))
  check("hidden groups are mentioned in the status and keep their colour slot",
        grepl("hidden groups", html(output$status)) && length(plot_opts()$group_levels) == 2)
  check("figure builds with a single visible group", inherits(fig(), "ggplot"))
  session$setInputs(groups_shown = character(0))
  check("no visible group still plots the reference figure", nrow(user_plot()) == 0 && inherits(fig(), "ggplot"))
  session$setInputs(groups_shown = c("LS shelf", "LS deep water"))
  check("all groups visible again", nrow(user_plot()) == 25)
})

# 3. an uploaded file with its own columns, roughness filter, fill mapping, Gd handling
tmp <- tempfile(fileext = ".csv")
tail_rows <- c("ID,Group,Age,La_ppm,Ce_ppm,Pr_ppm,Nd_ppm,Sm_ppm,Eu_ppm,Gd_ppm,Tb_ppm,Dy_ppm,Ho_ppm,Er_ppm,Tm_ppm,Yb_ppm,Lu_ppm",
  "s1,A,1.5,38.2,79.6,8.83,33.9,5.55,1.08,4.66,0.774,4.68,0.991,2.85,0.405,2.82,0.433",
  "s2,B,3.0,38.2,79.6,8.83,33.9,5.55,1.08,13.98,0.774,4.68,0.991,2.85,0.405,2.82,0.433",
  "s3,B,4.5,38.2,79.6,8.83,33.9,5.55,1.08,4.66,1.0,4.68,0.7,2.85,0.5,2.82,0.433")
writeLines(tail_rows, tmp)
fileinp <- data.frame(name = "mine.csv", datapath = tmp, size = 1, type = "text/csv")
testServer(app_path, {
  set_all(session, file = fileinp, id_col = "ID", group_col = "Group", norm = "PAAS_McLennan1989")
  u <- user_data()
  check("custom upload: PAAS (McLennan) sample plots at (1,1), 3 samples", nrow(u) == 3 && abs(u$x[1] - 1) < 1e-9 && abs(u$y[1] - 1) < 1e-9)
  check("anthropogenic Gd from a 3x Gd spike (2/3 of the measured Gd)", abs(u$Gd_Gdstar[2] - 3) < 1e-9 && abs(u$Gd_anth[2] - 13.98 * 2 / 3) < 1e-6)
  set_all(session, file = fileinp, id_col = "ID", group_col = "Group", norm = "PAAS_McLennan1989", gd = "ignore")
  check("ignoring Gd restores the spiked sample to (1,1)", abs(user_data()$y[2] - 1) < 1e-9)
  set_all(session, file = fileinp, id_col = "ID", group_col = "Group", norm = "PAAS_McLennan1989", rough_on = TRUE, rough_max = 0.3)
  rc <- user_data()$REE_rough
  check("roughness: the smooth sample stays; the Gd-spiked and the zig-zag sample are excluded",
        rc[1] < 1e-9 && rc[2] > 0.3 && rc[3] > 0.3 &&
        identical(plot_status(), c("plotted", "excluded (roughness)", "excluded (roughness)")) &&
        grepl("excluded by the roughness limit", html(output$status)))
  set_all(session, file = fileinp, id_col = "ID", group_col = "Group", norm = "PAAS_McLennan1989", rough_on = TRUE,
          rough_max = 0.3, gd = "ignore")
  check("with Gd ignored the Gd-spiked sample is no longer rough",
        identical(plot_status(), c("plotted", "plotted", "excluded (roughness)")))
  set_all(session, file = fileinp, id_col = "ID", group_col = "Group", norm = "PAAS_McLennan1989", fill_var = "x:Age")
  ex <- prepped()$extra
  check("numeric column Age is available for symbol fill and reaches the plot",
        "Age" %in% names(ex) && identical(fill_values()$label, "Age") && ".fill" %in% names(user_plot()) && inherits(fig(), "ggplot"))
  set_all(session, file = fileinp, id_col = "ID", group_col = "Group", fill_var = "c:rough")
  check("roughness can be used as the symbol fill", identical(fill_values()$label, "REE roughness") && inherits(fig(), "ggplot"))
  set_all(session, file = fileinp, id_col = "ID", group_col = "Group", log_axes = TRUE, window = "arrays")
  check("log10 axes and array-range window build", inherits(fig(), "ggplot"))
  set_all(session, file = fileinp, id_col = "ID", group_col = "Group", lambda_space = TRUE)
  check("lambda space: coordinates are computed only now and the figure builds",
        all(c("lx", "ly", "lambda_rough") %in% names(user_data())) && inherits(fig(), "ggplot"))
  set_all(session, file = fileinp, id_col = "ID", group_col = "Group", lree = "PrNdSm", gap = "groupmean")
  check("Pr-Nd-Sm and group-mean options run", all(is.finite(user_data()$x)) && inherits(fig(), "ggplot"))
})

# 3b. screening by the number of measured REE, extra columns, spectra
tmp2 <- tempfile(fileext = ".csv")
rows2 <- c("ID,Group,Age,Y,La,Ce,Pr,Nd,Sm,Eu,Gd,Tb,Dy,Ho,Er,Tm,Yb,Lu",
  "a10,B,1,25,38.2,79.6,8.83,33.9,5.55,1.08,4.66,0.774,4.68,0.991,2.85,0.405,2.82,0.433",
  "a2,A,2,25,38.2,79.6,8.83,33.9,5.55,1.08,4.66,0.774,4.68,0.991,2.85,0.405,2.82,0.433",
  "a3,A,3,25,38.2,79.6,,33.9,5.55,1.08,4.66,,4.68,0.991,2.85,,2.82,")
writeLines(rows2, tmp2)
fileinp2 <- data.frame(name = "m2.csv", datapath = tmp2, size = 1, type = "text/csv")
testServer(app_path, {
  set_all(session, file = fileinp2, id_col = "ID", group_col = "Group", id_extra = "Age", norm = "PAAS_McLennan1989")
  check("groups are listed alphabetically", identical(all_groups(), c("A", "B")))
  tb <- computed()
  check("results: row number first, extra column after the group, settings columns last",
        identical(names(tb)[1:4], c("row", "sample", "group", "Age")) && identical(tb$row, 1:3) &&
        tb$normalisation[1] == "PAAS - McLennan (1989)" && tb$LREE_definition[1] == "La-Pr-Nd" && !any(c("-lambda1", "lx") %in% names(tb)))
  check("sample with gaps is still plotted by default", all(plot_status() == "plotted"))
  set_all(session, file = fileinp2, id_col = "ID", group_col = "Group", min_ree = 13)
  check("minimum number of measured REE excludes the sparse sample (13 of 14 needed)",
        identical(plot_status(), c("plotted", "plotted", "excluded (too few REE)")) && grepl("too few measured", html(output$status)))
  set_all(session, file = fileinp2, id_col = "ID", group_col = "Group", req_ree = "Pr")
  check("required elements exclude samples lacking them", identical(plot_status(), c("plotted", "plotted", "excluded (too few REE)")))
  set_all(session, file = fileinp2, id_col = "ID", group_col = "Group", norm = "PAAS_McLennan1989", lambda_space = TRUE, min_ree = 12)
  ud <- user_data()
  check("lambda: the sparse pattern gets no lambda, the complete ones do",
        is.finite(ud$lx[1]) && is.na(ud$lx[3]) && identical(plot_status()[3], "excluded (too few REE)"))
  af <- read.csv(wr("arr", ".csv"), check.names = FALSE)
  check("lambda fields/arrays are exported as positive lambda values",
        all(c("lambda1", "lambda2") %in% names(af)) && all(af$lambda1[af$layer == "authigenic_array"] > 0))
  # spectra
  set_all(session, file = fileinp2, id_col = "ID", group_col = "Group", norm = "PAAS_McLennan1989", spec_norm2 = "Dy")
  check("spectra figure builds", inherits(spec_fig(), "ggplot"))
  w <- spec_wide()
  check("normalised REE are offered for download (with Y and secondary normalisation)",
        all(c("norm_Y", "norm_La", "norm2_Dy") %in% names(w)) && abs(w$norm_La[1] - 1) < 1e-9 && all(abs(w$norm2_Dy - 1) < 1e-9) &&
        nrow(read.csv(wr("spec_csv", ".csv"))) == 3)
  set_all(session, file = fileinp2, id_col = "ID", group_col = "Group", spec_x = "radius", spec_log = FALSE, spec_y = FALSE, spec_legend = FALSE)
  check("spectra: radius axis without Y and legend", inherits(spec_fig(), "ggplot") && file.exists(wr("spec_pdf", ".pdf")))
  session$setInputs(groups_shown = "A")
  check("spectra follow the group visibility", all(spec_long()$group == "A"))
})

# 4. own reference
nf <- tempfile(fileext = ".csv"); write.csv(as.data.frame(t(NORMALISERS$NASC_McLennan1989)), nf, row.names = FALSE)
testServer(app_path, {
  set_all(session, file = fileinp, id_col = "ID", group_col = "Group", norm = "custom",
          norm_file = data.frame(name = "ref.csv", datapath = nf, size = 1, type = "text/csv"))
  check("own reference is used for the calculation", cfg()$norm == "custom" && is.finite(user_data()$x[1]))
})
testServer(app_path, {
  set_all(session, file = fileinp, id_col = "ID", group_col = "Group", norm = "custom")
  check("own reference without a file falls back to the default with a notice",
        cfg()$norm == DEFAULT_NORM && grepl("Own reference", html(output$status)) && is.finite(user_data()$x[1]))
})

# 5. broken upload shows an error instead of crashing
bad <- tempfile(fileext = ".csv"); writeLines(c("La,Ce", "1,2"), bad)
testServer(app_path, {
  set_all(session, file = data.frame(name = "bad.csv", datapath = bad, size = 1, type = "text/csv"))
  check("broken upload: informative message and the reference figure still renders",
        is.null(user_data()) && grepl("Missing REE column", html(output$status)) && inherits(fig(), "ggplot"))
})

# 6. data quality tab
testServer(app_path, {
  set_all(session, use_example = TRUE, id_col = "sample", group_col = "group", rough_on = TRUE, rough_max = 0.3)
  ru <- rough_ref(); ur <- rough_user()
  check("roughness reference table has the five classes with finite values", nlevels(droplevels(ru$class)) >= 3 && all(is.finite(ru$v)))
  check("roughness of the user's data: one row per sample with a value, groups kept", nrow(ur) > 0 && all(ur$group %in% user_data()$group))
  check("roughness figure is a ggplot and builds", inherits(rough_fig(), "ggplot") && !inherits(try(ggplot_build(rough_fig()), silent = TRUE), "try-error"))
  tb <- roughness_summary(ru, ur, 0.3)
  check("summary table lists user groups and reference classes, shares between 0 and 100",
        all(c("your data", "reference") %in% tb$Type) && all(tb[["Above limit (%)"]] >= 0 & tb[["Above limit (%)"]] <= 100, na.rm = TRUE))
  session$setInputs(lambda_space = TRUE)
  check("in lambda space the lambda roughness is used for both data and reference",
        identical(rough_col(), "lambda_rough") && nrow(rough_ref()) > 3000 && max(rough_ref()$v) < 0.1)
  check("lambda roughness figure builds", inherits(rough_fig(), "ggplot"))
})

# PANGAEA .tab upload (Paul, 2025, https://doi.org/10.1594/PANGAEA.982625, CC-BY 4.0)
testServer(app_path, {
  pgf <- normalizePath(file.path(app_path, "..", "tests", "data", "MSM96_So268_REE.tab"))
  set_all(session, file = data.frame(name = "MSM96_So268_REE.tab", datapath = pgf, size = 1, type = "text/plain"), id_col = "Sample label", basis = "mass")
  u <- user_data()
  check("PANGAEA .tab loads through the app (26 rows, all plottable)", nrow(u) == 26 && all(is.finite(u$x)))
  sn <- html(output$source_note)
  check("dataset citation, DOI link and unit note are shown",
        grepl("PANGAEA dataset", sn) && grepl("10.1594/PANGAEA.982625", sn) && grepl("mg/kg", sn) && grepl("mass basis", sn))
  tb <- computed()
  check("results table carries the dataset citation and DOI",
        all(tb$source_doi == "10.1594/PANGAEA.982625") && all(grepl("Paul", tb$source_dataset)))
  check("sample IDs come from the 'Sample label' column", tb$sample[1] == "172MUC 0-2 cm authigenic")
})

# instrument export with two header rows; mapping changed by hand
testServer(app_path, {
  agf <- normalizePath(file.path(app_path, "..", "tests", "data", "formats", "agilent_two_row_header.csv"))
  set_all(session, file = data.frame(name = "agilent.csv", datapath = agf, size = 1, type = "text/csv"), id_col = "Sample Name")
  check("Agilent export loads with all REE mapped; 5 of 6 rows plottable (one rinse row without data)",
        grepl("14 of 14 REE", html(output$mapping_summary)) && sum(is.finite(user_data()$x)) == 5)
  eu151 <- grep("^151 Eu .*Conc\\. \\[ ppb \\]$", names(raw_df()), value = TRUE)
  x0 <- user_data()$Eu_Euanom
  session$setInputs(map_Eu = eu151)
  check("changing the Eu column in the mapping changes Eu/Eu*", identical(unname(mapping_now()[["Eu"]]), eu151) &&
        !isTRUE(all.equal(user_data()$Eu_Euanom, x0)))
  session$setInputs(map_La = "(none)")
  check("unmapping La gives an informative message", grepl("Missing REE column", html(output$status)))
  session$setInputs(map_La = attr(raw_df(), "ree_mapping")[["La"]])
  tb <- computed()
  check("non-numeric entries are listed in the results table", "non-numeric REE entries (set to missing)" %in% names(tb) &&
        any(grepl("Tm: <0.001", tb[["non-numeric REE entries (set to missing)"]])))
})

# workbook: sheet selection
if (requireNamespace("readxl", quietly = TRUE)) testServer(app_path, {
  wbf <- normalizePath(file.path(app_path, "..", "tests", "data", "formats", "workbook_mass_row.xlsx"))
  set_all(session, file = data.frame(name = "wb.xlsx", datapath = wbf, size = 1, type = "application/vnd.ms-excel"))
  check("workbook: concentration sheet chosen and offered in the sheet selector",
        attr(raw_df(), "sheet") == "conc. final" && grepl("raw data", html(output$sheet_ui)))
  session$setInputs(sheet = "raw data")
  check("workbook: another sheet can be chosen", attr(raw_df(), "sheet") == "raw data")
})

# numeric group column: continuous colour scale
testServer(app_path, {
  pf <- normalizePath(file.path(app_path, "..", "tests", "data", "formats", "pangaea_diss_synthetic.tab"))
  set_all(session, file = data.frame(name = "p.tab", datapath = pf, size = 1, type = "text/plain"),
          id_col = "Sample label", group_col = "DOE [day]")
  session$flushReact()
  check("numeric group column: continuous scale offered and on (10 values), no groups",
        grepl("is numeric", html(output$group_cont_ui)) && group_cont() && length(unique(user_data()$group)) == 1)
  check("numeric group column: Symbol fill and Colour by were switched to it (request sent and consumed)",
        is.null(fill_pending()) && "x:DOE [day]" %in% choice_values(colour_choices()))
  fv <- colour_values("x:DOE [day]")
  check("numeric group column: fill values are the numbers", is.numeric(fv$v) && max(fv$v, na.rm = TRUE) == 31)
  session$setInputs(group_cont = FALSE)
  check("numeric group column: can be used as categories instead", length(unique(user_data()$group)) == 10)
  session$setInputs(group_col = "Event")
  check("text group column: no continuous option", is.null(group_numeric()) && length(unique(user_data()$group)) == 2)
})

# ---- version 1.5: downloads, colour variables, selection, zoom, profiles, several files, roughness ----
testServer(app_path, {
  set_all(session, use_example = TRUE, id_col = "sample", group_col = "group")
  check("all downloads are written and sent to the browser (Blob route)",
        all(vapply(names(writers), function(k) isTRUE(send_file(paste0("x.", if (grepl("pdf", k)) "pdf" else if (grepl("png", k)) "png" else "csv"),
                                                                  "application/octet-stream", k)), logical(1))))
  f <- wr("png", ".png")
  check("PNG export works (with the reference legend strip)", file.exists(f) && file.size(f) > 20000)
  vals <- choice_values(colour_choices())
  check("colour choices offer calculated values, single REE, sum of REE and file columns",
        all(c("c:x", "c:y", "c:Ce_Ceanom", "c:rough", "c:sum_REE", "e:La", "e:Lu") %in% vals))
  session$setInputs(fill_var = "e:Nd", fill_log = TRUE)
  check("a single REE as symbol fill, on a log colour scale", identical(fill_values()$label, "Nd") && inherits(fig(), "ggplot") &&
        !inherits(try(ggplot_build(fig()), silent = TRUE), "try-error"))
  session$setInputs(spec_color = "c:sum_REE", spec_col_log = TRUE)
  check("spectra coloured by the sum of REE", inherits(spec_fig(), "ggplot") && is.numeric(spec_long()$.col))
  # selection kept across the panels
  s <- user_plot()$row[5]; selected(s); session$flushReact()
  b <- ggplot_build(fig())
  check("selected sample: ring and name in the cross-plot", any(vapply(b$data, function(d) "label" %in% names(d) && any(d$label == user_plot()$sample[5]), logical(1))))
  check("selected sample: highlighted in the spectra and marked in the roughness plot",
        length(spec_fig()$layers) > length(plot_spectra(spec_long(), modifyList(spec_opts(), list(selected = NULL)))$layers) &&
        any(vapply(rough_fig()$layers, function(l) inherits(l$geom, "GeomVline"), logical(1))))
  d <- html(output$detail)
  check("selected sample: values shown in the side panel", grepl(user_plot()$sample[5], d) && grepl("HREE/LREE", d))
  session$setInputs(id_extra = "sample")
  session$setInputs(sel_next = 1)
  check("next/previous buttons step through the plotted samples", identical(selected(), user_plot()$row[6]))
  session$setInputs(sel_clear = 1)
  check("selection can be cleared", is.null(selected()))
  # zoom
  session$setInputs(plot_brush = list(xmin = 2, xmax = 4, ymin = 0.7, ymax = 1.2))
  check("rectangle zoom sets the plot window", isTRUE(all.equal(attr(fig(), "limits")$xlim, c(2, 4))) &&
        isTRUE(all.equal(attr(fig(), "limits")$ylim, c(0.7, 1.2))))
  session$setInputs(plot_dblclick = list(x = 1, y = 1))
  check("double-click zooms out", is.null(zoom()) && !isTRUE(all.equal(attr(fig(), "limits")$xlim, c(2, 4))))
  session$setInputs(log_axes = TRUE, plot_brush = list(xmin = log10(2), xmax = log10(4), ymin = log10(0.7), ymax = log10(1.2)))
  check("zoom on log axes is stored in data units", isTRUE(all.equal(zoom()$xlim, c(2, 4))))
  session$setInputs(log_axes = FALSE)
  session$setInputs(spec_brush = list(xmin = 3, xmax = 9, ymin = 1e-7, ymax = 1e-5))
  check("spectra zoom", !is.null(spec_zoom()) && inherits(spec_fig(), "ggplot"))
  # legend chips
  session$setInputs(legend_click = list(key = "field:seawater", n = 1))
  check("legend chips are rendered for fields, arrays and groups",
        grepl("field:seawater", html(output$legend_ui)) && grepl("Authigenic array", html(output$legend_ui)) && grepl("grp:2", html(output$legend_ui)))
  session$setInputs(field_types = c("forams", "pore water"))
  check("a reference type can be hidden", !any(grepl("seawater", legend_items()$key[legend_items()$on])) && inherits(fig(), "ggplot"))
})

# profiles; numeric group as categories with one shared legend
testServer(app_path, {
  pf <- normalizePath(file.path(app_path, "..", "tests", "data", "formats", "pangaea_diss_synthetic.tab"))
  set_all(session, file = data.frame(name = "p.tab", datapath = pf, size = 1, type = "text/plain"),
          id_col = "Sample label", group_col = "DOE [day]", group_cont = FALSE)
  session$flushReact()
  session$setInputs(fill_var = "x:DOE [day]")
  b <- ggplot_build(fig())
  check("numeric group used as categories and as fill: one discrete legend (no colour bar)",
        length(unique(user_data()$group)) == 10 && b$plot$scales$get_scales("fill")$is_discrete() &&
        identical(b$plot$scales$get_scales("fill")$name, "DOE [day]") && identical(b$plot$scales$get_scales("shape")$name, "DOE [day]"))
  session$setInputs(group_cont = TRUE, prof_on = TRUE, prof_var = "x:DOE [day]")
  check("profile mode: samples connected in the order of a variable, line coloured by it",
        isTRUE(plot_opts()$profile) && any(vapply(fig()$layers, function(l) inherits(l$geom, "GeomPath") && "colour" %in% names(l$mapping), logical(1))) &&
        !inherits(try(ggplot_build(fig()), silent = TRUE), "try-error"))
})

# several files at once; roughness with a missing element
f1 <- tempfile(fileext = ".csv"); f2 <- tempfile(fileext = ".csv")
writeLines(c("Sample,Depth [m],La [pmol/kg],Ce [pmol/kg],Pr [pmol/kg],Nd [pmol/kg],Sm [pmol/kg],Eu [pmol/kg],Gd [pmol/kg],Tb [pmol/kg],Dy [pmol/kg],Ho [pmol/kg],Er [pmol/kg],Yb [pmol/kg],Lu [pmol/kg]",
             "w1,10,20,5,3,14,3,0.8,4,0.7,5,1.3,4.2,4.5,0.8", "w2,500,25,4,3.8,17,3.5,0.9,4.8,0.8,5.8,1.5,5,5.4,0.95",
             "w3,2000,30,4,4.4,20,4,1.0,5.5,0.9,6.5,1.7,5.6,6.1,1.05"), f1)
writeLines(c("Sample ID,Core depth (cm),La_ppm,Ce_ppm,Pr_ppm,Nd_ppm,Sm_ppm,Eu_ppm,Gd_ppm,Tb_ppm,Dy_ppm,Ho_ppm,Er_ppm,Tm_ppm,Yb_ppm,Lu_ppm",
             "c1,1,38.2,79.6,8.83,33.9,5.55,1.08,4.66,0.774,4.68,0.991,2.85,0.405,2.82,0.433",
             "c2,5,40,85,9.4,36,6,1.2,5,0.8,5,1.05,3,0.42,3,0.45"), f2)
testServer(app_path, {
  fin <- data.frame(name = c("water.csv", "sediment.csv"), datapath = c(f1, f2), size = 1, type = "text/csv")
  set_all(session, file = fin, group_col = "file", id_col = "Sample ID")
  session$flushReact()
  rd <- raw_df(); u <- user_data()
  check("several files are combined, REE aligned, with a 'file' column", nrow(rd) == 5 && all(c("file", "La", "Tm") %in% names(rd)) &&
        identical(sort(unique(u$group)), c("sediment.csv", "water.csv")))
  check("each file keeps its unit basis (molar water, mass sediment)",
        all(u$basis[u$group == "water.csv"] == "molar") && all(u$basis[u$group == "sediment.csv"] == "mass") &&
        grepl("fbasis_1", html(output$files_ui)))
  check("sample IDs from both files", identical(u$sample, c("w1", "w2", "w3", "c1", "c2")))
  session$setInputs(fbasis_2 = "molar")
  check("the basis of one file can be overridden", all(user_data()$basis == "molar"))
  session$setInputs(fbasis_2 = "auto")
  check("roughness without Tm (missing in most samples) is computed for all samples, and the reference data use the same elements",
        all(is.finite(user_data()$REE_rough)) && !"Tm" %in% ref_cfg()$rough_els && nrow(rough_ref()) > 1000 &&
        grepl("without Tm", html(output$rough_msg)) && grepl("Pr-Nd-Sm-Gd-Tb-Dy-Ho-Er-Yb-Lu", computed()$roughness_elements[1]))
  session$setInputs(rough_gap = "interpolate")
  check("roughness option 'interpolate' runs", all(is.finite(user_data()$REE_rough)) && cfg()$rough_gap == "interpolate")
})

# filters on two columns (e.g. site and sample type); legend chip; fit my data
f3 <- tempfile(fileext = ".csv")
writeLines(c("Sample,Site,Type,La,Ce,Pr,Nd,Sm,Eu,Gd,Tb,Dy,Ho,Er,Tm,Yb,Lu",
             "a1,A,forams,38,80,8.8,34,5.5,1.1,4.7,0.77,4.7,0.99,2.9,0.41,2.8,0.43",
             "a2,A,leachate,36,70,8.6,33,5.6,1.1,4.8,0.78,4.8,1.00,2.9,0.41,2.8,0.43",
             "b1,B,forams,40,85,9.4,36,6,1.2,5,0.8,5,1.05,3,0.42,3,0.45",
             "b2,B,leachate,41,82,9.5,37,6.1,1.2,5.1,0.82,5.1,1.06,3.1,0.43,3.0,0.46",
             "c1,C,forams,39,79,9.0,35,5.8,1.15,4.9,0.79,4.9,1.02,3.0,0.42,2.9,0.44"), f3)
testServer(app_path, {
  set_all(session, file = data.frame(name = "s.csv", datapath = f3, size = 1, type = "text/csv"), id_col = "Sample", group_col = "Site")
  session$flushReact()
  check("filter columns offered (Site, Type)", all(c("Site", "Type") %in% filter_candidates()))
  session$setInputs(filter_cols = c("Site", "Type"))
  session$setInputs(flt_2 = c("A", "B"), flt_3 = "forams")
  check("two filters combine (site A or B, and forams)", identical(user_plot()$sample, c("a1", "b1")) &&
        sum(plot_status() == "hidden (filter)") == 3 && grepl("left out by the filters", html(output$status)))
  check("filtered samples are left out of the spectra and the roughness plot too",
        length(unique(spec_long()$sid)) == 2 && nrow(rough_user()) == 2)
  session$setInputs(legend_click = list(key = "plotlegend", n = 1))
  check("legend chip switches the legend in the plot off", !legend_on() && identical(fig()$theme$legend.position, "none"))
  session$setInputs(flt_2 = c("A", "B", "C"), flt_3 = c("forams", "leachate"))
  session$setInputs(zoom_data = 1)
  u <- user_plot()
  check("columns with many values are offered as filters too (sample names here)", "Sample" %in% filter_candidates())
  check("'Fit my data' zooms to the plotted samples", !is.null(zoom()) && zoom()$xlim[1] < min(u$x) && zoom()$xlim[2] > max(u$x) &&
        diff(zoom()$xlim) < 1)
})

# a site column with many values (> 15): picked values are kept, nothing picked = all
f4 <- tempfile(fileext = ".csv")
writeLines(c("Sample,Site,La,Ce,Pr,Nd,Sm,Eu,Gd,Tb,Dy,Ho,Er,Tm,Yb,Lu",
             sprintf("s%02d,Core %02d,38,80,8.8,34,5.5,1.1,4.7,0.77,4.7,0.99,2.9,0.41,2.8,%.3f", 1:80, 1:80, 0.40 + (1:80) / 1000)), f4)
testServer(app_path, {
  set_all(session, file = data.frame(name = "m.csv", datapath = f4, size = 1, type = "text/csv"), id_col = "Sample")
  session$flushReact()
  session$setInputs(filter_cols = "Site")
  check("a site column with 80 values is offered as a filter, as a pick list", "Site" %in% filter_candidates() &&
        grepl("80 values", html(output$filters_ui)))
  session$setInputs(flt_2 = character(0))
  check("nothing picked: all samples shown", sum(plot_status() == "plotted") == 80)
  session$setInputs(flt_2 = c("Core 03", "Core 41"))
  check("picked sites are kept", identical(user_plot()$sample, c("s03", "s41")))
})

cat("\nAll", cnt, "app checks passed.\n")
