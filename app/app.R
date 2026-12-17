# REE analysis tool: MREE/MREE* vs HREE/LREE cross-plot with authigenic and detrital arrays, spectra and data quality
# Interactive R Shiny app (runs in the browser via shinylive/webR; see README)
library(shiny)
library(ggplot2)
library(MASS)
if (FALSE) { library(readxl); library(jsonlite) }   # listed so that shinylive bundles the packages

# R/*.R is sourced automatically by shiny (>= 1.5), in file-name order
ref_all      <- load_reference()
endm         <- load_endmembers()
arrays_lam   <- read.csv("data/arrays_lambda.csv")
ref_sets     <- ref_all[ref_all$ref %in% names(REF_LABELS), ]
example_path <- "data/example_user_data.csv"
radii        <- load_radii()
APP_VERSION  <- "1.5"

NORM_CHOICES <- setNames(names(NORMALISER_LABELS), NORMALISER_LABELS)
GD_METHODS <- c("Bau & Dulski (1996): 0.33 Sm + 0.67 Tb" = "BD1996",
                "Geometric Sm–Tb: Sm^(1/3) Tb^(2/3) (Barrat & Bayon 2024)" = "BDgeo",
                "Sm²/Nd (Kulaksız & Bau 2007; Barrat & Bayon 2024)" = "SmNd",
                "Tb²/Dy (Barrat & Bayon 2024)" = "TbDy",
                "Polynomial fit without Gd, Ce, Eu (experimental)" = "BLambdaR")
# computed quantities offered for colouring (column of the prepared data = label)
CALC_CHOICES <- c(x = "HREE/LREE", y = "MREE/MREE*", Ce_Ceanom = "Ce/Ce*", La_Laanom = "La/La*", Eu_Euanom = "Eu/Eu*",
                  Gd_Gdstar = "Gd/Gd*", Gd_anth = "Gd anthropogenic (input units)", rough = "roughness",
                  sum_REE = "ΣREE (measured, input units)", n_REE_measured = "Number of measured REE",
                  lambda1 = "λ1", lambda2 = "λ2", lambda3 = "λ3", lambda4 = "λ4")

section <- function(num, title, ..., open = FALSE) {
  tags$details(class = "sect", open = if (open) NA else NULL,
               tags$summary(tags$span(class = "sect-num", num), tags$span(class = "sect-title", title)),
               div(class = "sect-body", ...))
}
dl_button <- function(id, label) actionButton(id, label, icon = icon("download"), class = "btn-dl")
plot_box <- function(..., cls = NULL) div(class = paste("plot-box", cls), ...,
  tags$button(class = "box-reset", title = "Reset the plot size to the window", type = "button",
              onclick = "this.parentNode.style.height='';", HTML("&#8634;")))

# "Funded by the European Union" emblem (flag with 12 stars and text), drawn as inline SVG
eu_emblem <- function(h = 30) {
  w <- h * 1.5; r <- h / 3; so <- h / 18; si <- so * 0.382
  star <- function(cx, cy) {
    a <- seq(-pi / 2, 3 * pi / 2, length.out = 11)[-11]; rr <- rep(c(so, si), 5)
    paste(sprintf("%.2f,%.2f", cx + rr * cos(a), cy + rr * sin(a)), collapse = " ")
  }
  ang <- seq(0, 2 * pi, length.out = 13)[-13]
  stars <- vapply(ang, function(t) sprintf('<polygon points="%s" fill="#FFCC00"/>', star(w / 2 + r * cos(t), h / 2 + r * sin(t))), "")
  HTML(sprintf('<svg class="eu-flag" width="%.0f" height="%.0f" viewBox="0 0 %.2f %.2f" role="img" aria-label="Flag of the European Union"><rect width="%.2f" height="%.2f" fill="#003399"/>%s</svg>',
               w, h, w, h, w, h, paste(stars, collapse = "")))
}

# small SVG swatches for the legend chips
swatch_svg <- function(kind, colour, shape = 21) {
  inner <- switch(kind,
    field    = sprintf('<rect x="2" y="4" width="20" height="12" rx="2" fill="%s" fill-opacity="0.25" stroke="%s" stroke-width="1.4"/>', colour, colour),
    points   = sprintf('<circle cx="12" cy="10" r="3.2" fill="%s"/>', colour),
    dashed   = '<line x1="1" y1="10" x2="23" y2="10" stroke="black" stroke-width="2.4" stroke-dasharray="5,3"/>',
    detrital = '<rect x="2" y="4" width="20" height="12" fill="#8c8c8c" fill-opacity="0.35"/><line x1="2" y1="10" x2="22" y2="10" stroke="black" stroke-width="1.3"/>',
    legend   = '<rect x="2.5" y="2.5" width="19" height="15" rx="1.5" fill="white" stroke="#43546a" stroke-width="1.3"/><circle cx="7" cy="7.5" r="2" fill="#eaa31c" stroke="black" stroke-width="0.7"/><line x1="11" y1="7.5" x2="19" y2="7.5" stroke="#43546a" stroke-width="1.4"/><polygon points="7,10.8 9.2,14.4 4.8,14.4" fill="#028c91" stroke="black" stroke-width="0.7"/><line x1="11" y1="12.8" x2="19" y2="12.8" stroke="#43546a" stroke-width="1.4"/>',
    group    = switch(as.character(shape),
      `21` = sprintf('<circle cx="12" cy="10" r="5.5" fill="%s" stroke="black" stroke-width="1.2"/>', colour),
      `22` = sprintf('<rect x="6.5" y="4.5" width="11" height="11" fill="%s" stroke="black" stroke-width="1.2"/>', colour),
      `23` = sprintf('<polygon points="12,3.5 18.5,10 12,16.5 5.5,10" fill="%s" stroke="black" stroke-width="1.2"/>', colour),
      `24` = sprintf('<polygon points="12,3.5 18.5,15.5 5.5,15.5" fill="%s" stroke="black" stroke-width="1.2"/>', colour),
      `25` = sprintf('<polygon points="5.5,4.5 18.5,4.5 12,16.5" fill="%s" stroke="black" stroke-width="1.2"/>', colour),
      sprintf('<circle cx="12" cy="10" r="5.5" fill="%s" stroke="black" stroke-width="1.2"/>', colour)))
  HTML(sprintf('<svg width="24" height="20" viewBox="0 0 24 20" aria-hidden="true">%s</svg>', inner))
}
chip <- function(key, label, svg, on = TRUE, title = NULL) {
  tags$button(type = "button", class = paste("chip", if (!on) "off"), title = title %||% "Click to show or hide",
              onclick = sprintf("Shiny.setInputValue('legend_click', {key: %s, n: Math.random()}, {priority: 'event'});",
                                jsonlite::toJSON(key, auto_unbox = TRUE)),
              svg, tags$span(label))
}

APP_CSS <- "
  :root { --navy: #0b2a43; --cyan: #a9d6e5; --teal: #1f7a8c; --teal2: #028c91; --slate: #43546a; --line: #dbe3ea; --soft: #f4f7f9; }
  body { font-family: Inter, Carlito, Calibri, 'Segoe UI', Roboto, 'Helvetica Neue', Arial, sans-serif; font-size: 14px; color: #1b2a36; background: #fff; }
  .container-fluid { padding: 0; }
  a { color: var(--teal); }
  .app-header { background: var(--navy); color: #fff; padding: 14px 22px 12px 22px; }
  .app-header .accent { width: 56px; height: 3px; background: var(--cyan); margin-bottom: 8px; }
  .app-header h1 { font-size: 23px; font-weight: 600; margin: 0; letter-spacing: 0.2px; }
  .app-header .sub { color: var(--cyan); font-size: 13.5px; margin-top: 2px; }
  .app-header .cite { color: #d3e3ec; font-size: 12px; margin-top: 7px; max-width: 1200px; line-height: 1.45; }
  .app-header .cite b { color: #fff; }
  .app-grid { display: grid; grid-template-columns: 340px minmax(0, 1fr) 300px; gap: 18px; padding: 14px 18px 8px 18px; align-items: start; }
  .app-side, .app-detail { position: sticky; top: 8px; max-height: calc(100vh - 16px); overflow-y: auto; }
  .app-main { min-width: 0; container-type: inline-size; }
  @media (max-width: 1300px) { .app-grid { grid-template-columns: 320px minmax(0, 1fr); }
                               .app-detail { grid-column: 2; position: static; max-height: none; } }
  @media (max-width: 860px)  { .app-grid { grid-template-columns: minmax(0, 1fr); }
                               .app-side { position: static; max-height: none; } .app-detail { grid-column: 1; } }
  details.sect { border: 1px solid var(--line); border-radius: 4px; margin-bottom: 8px; background: #fff; }
  details.sect > summary { cursor: pointer; padding: 8px 10px; list-style: none; display: flex; align-items: baseline; gap: 8px; }
  details.sect > summary::-webkit-details-marker { display: none; }
  details.sect > summary::after { content: '+'; margin-left: auto; color: var(--teal); font-weight: 600; }
  details.sect[open] > summary::after { content: '\\2013'; }
  details.sect[open] > summary { border-bottom: 1px solid var(--line); box-shadow: inset 3px 0 0 var(--cyan); }
  .sect-num { color: var(--teal); font-weight: 700; font-size: 11px; letter-spacing: 1px; }
  .sect-title { text-transform: uppercase; font-size: 11.5px; letter-spacing: 1.1px; font-weight: 600; color: var(--navy); }
  .sect-body { padding: 8px 10px 2px 10px; }
  .sect-body .form-group { margin-bottom: 8px; }
  .sect-body h5 { margin: 10px 0 4px 0; font-weight: 600; font-size: 11px; color: var(--slate); text-transform: uppercase; letter-spacing: 0.8px; }
  .small-note { color: #5a6a78; font-size: 12px; margin: 2px 0 8px 0; }
  .status-ok { color: #2a6f4f; } .status-warn { color: #9a5b00; } .status-err { color: #a12; font-weight: 600; }
  details.map-box { border: 1px dashed #c5cfd8; border-radius: 4px; padding: 4px 8px; margin: 4px 0 8px 0; }
  details.map-box > summary { cursor: pointer; font-size: 12.5px; }
  details.map-box .form-group { margin-bottom: 4px; } details.map-box label { font-size: 12px; margin-bottom: 1px; }
  details.map-box .selectize-input { font-size: 11.5px; min-height: 26px; padding: 3px 6px; }
  details.map-box .selectize-dropdown { font-size: 11.5px; }
  .files-box { background: var(--soft); border-radius: 4px; padding: 6px 8px; margin: 0 0 8px 0; font-size: 12px; }
  .files-box .form-group { margin-bottom: 4px; } .files-box label { font-size: 12px; font-weight: 600; }
  .nav-tabs { border-bottom: 1px solid var(--line); }
  .nav-tabs > li > a { color: var(--slate); border-radius: 0; font-size: 13px; text-transform: uppercase; letter-spacing: 0.8px; padding: 8px 14px; }
  .nav-tabs > li.active > a, .nav-tabs > li.active > a:hover, .nav-tabs > li.active > a:focus {
     color: var(--navy); font-weight: 600; border: 1px solid var(--line); border-top: 3px solid var(--teal); border-bottom-color: #fff; }
  .tab-content { padding-top: 10px; }
  .plot-tools { display: flex; align-items: center; gap: 12px; flex-wrap: wrap; font-size: 12px; color: #5a6a78; margin-bottom: 6px; }
  .plot-tools .btn-link { padding: 0; font-size: 12px; color: var(--teal); }
  .plot-box { --off: 250px; --aspect: 78cqw; position: relative; height: calc(100vh - var(--off));
              height: clamp(360px, min(calc(100vh - var(--off)), var(--aspect)), 1800px);
              min-height: 300px; resize: vertical; overflow: hidden; border: 1px solid var(--line); border-radius: 4px; }
  .plot-box.box-spec { --off: 340px; --aspect: 62cqw; } .plot-box.box-rough { --off: 330px; --aspect: 55cqw; }
  .plot-box .shiny-plot-output { height: 100% !important; }
  .plot-box .box-reset { position: absolute; right: 18px; bottom: 2px; border: none; background: transparent; color: #8a99a6; font-size: 15px; padding: 0 2px; z-index: 5; }
  .plot-box .box-reset:hover { color: var(--teal); }
  .legend-row { margin: 8px 0 2px 0; display: flex; flex-wrap: wrap; align-items: center; }
  .legend-row .lg-lab { font-size: 11px; text-transform: uppercase; letter-spacing: 0.8px; color: var(--slate); margin-right: 8px; font-weight: 600; }
  .chip { display: inline-flex; align-items: center; gap: 5px; border: 1px solid var(--line); background: #fff; border-radius: 14px;
          padding: 2px 10px 2px 5px; margin: 0 6px 6px 0; font-size: 12.5px; cursor: pointer; color: #1b2a36; }
  .chip:hover { border-color: var(--teal); }
  .chip.off { opacity: 0.4; } .chip.off span { text-decoration: line-through; }
  .dl-row { margin-top: 6px; }
  .btn-dl { background: var(--teal); color: #fff; border: none; border-radius: 3px; margin: 0 6px 6px 0; font-size: 12.5px; padding: 5px 11px; }
  .btn-dl:hover, .btn-dl:focus { background: var(--navy); color: #fff; }
  .lam-note { display: none; color: #b3261e; font-size: 12px; margin: -4px 0 8px 0; }
  body.lam .lam-note { display: block; } body.lam .lam-off { opacity: 0.45; }
  .spec-opts .form-group { margin-bottom: 6px; }
  .chk-row { display: flex; flex-wrap: wrap; gap: 0 18px; }
  .chk-row .shiny-input-container { width: auto !important; margin-bottom: 0; }
  .chk-row .checkbox { margin: 4px 0; }
  .card { border: 1px solid var(--line); border-radius: 4px; background: #fff; }
  .card-head { background: var(--navy); color: #fff; padding: 7px 10px; border-radius: 4px 4px 0 0; }
  .card-head .lbl { font-size: 10.5px; text-transform: uppercase; letter-spacing: 1.1px; color: var(--cyan); }
  .card-head .nm { font-size: 15px; font-weight: 600; word-break: break-word; }
  .card-body { padding: 8px 10px; font-size: 12.5px; }
  .card-body h6 { font-size: 10.5px; text-transform: uppercase; letter-spacing: 0.9px; color: var(--teal); margin: 10px 0 3px 0; font-weight: 700; }
  .kv { width: 100%; border-collapse: collapse; } .kv td { padding: 2px 4px; border-bottom: 1px solid #eef2f5; vertical-align: top; }
  .kv td:first-child { color: #5a6a78; width: 52%; } .kv td:last-child { font-variant-numeric: tabular-nums; word-break: break-word; }
  .ree-grid { display: grid; grid-template-columns: repeat(5, 1fr); gap: 2px 6px; font-size: 11.5px; }
  .ree-grid div b { color: var(--slate); font-weight: 600; margin-right: 3px; }
  .sel-nav { display: flex; gap: 6px; margin-top: 8px; } .sel-nav .btn { font-size: 12px; padding: 3px 9px; }
  .grp-dot { display: inline-block; width: 10px; height: 10px; border-radius: 50%; margin-right: 5px; border: 1px solid #333; }
  table.table { font-size: 12.5px; }
  .app-footer { border-top: 1px solid var(--line); margin-top: 18px; padding: 12px 18px 16px 18px; font-size: 12px; color: #5a6a78;
                display: flex; flex-wrap: wrap; gap: 10px 26px; align-items: center; }
  .app-footer .eu { display: flex; align-items: center; gap: 8px; } .app-footer .eu-txt { line-height: 1.25; }
  .app-footer .eu-txt b { color: #1b2a36; font-weight: 600; }
"

APP_JS <- "
  // grey out (and annotate) the options that have no effect while lambda space is selected
  $(document).on('shiny:inputchanged', function(e) { if (e.name === 'lambda_space') { $('body').toggleClass('lam', !!e.value); } });
  // downloads: the file arrives as base64 and is saved through a Blob link (works in Chrome, Firefox and Safari,
  // also inside the Shinylive iframe, where the download route of downloadHandler() is not reliable)
  Shiny.addCustomMessageHandler('ree-download', function(m) {
    try {
      var bin = atob(m.data), n = bin.length, bytes = new Uint8Array(n);
      for (var i = 0; i < n; i++) bytes[i] = bin.charCodeAt(i);
      var blob = new Blob([bytes], {type: m.mime});
      if (window.navigator && window.navigator.msSaveOrOpenBlob) { window.navigator.msSaveOrOpenBlob(blob, m.name); return; }
      var url = URL.createObjectURL(blob), a = document.createElement('a');
      a.href = url; a.download = m.name; a.rel = 'noopener'; a.style.display = 'none';
      document.body.appendChild(a); a.click();
      setTimeout(function() { URL.revokeObjectURL(url); a.remove(); }, 10000);
    } catch (err) { alert('The download could not be started: ' + err); }
  });
  // re-draw a plot when its box is resized by dragging its lower edge
  $(function() {
    if (!window.ResizeObserver) return;
    var t = null;
    var ro = new ResizeObserver(function() { clearTimeout(t); t = setTimeout(function() { $(window).trigger('resize'); }, 200); });
    document.querySelectorAll('.plot-box').forEach(function(el) { ro.observe(el); });
  });
"

ui <- fluidPage(
  title = "REE analysis tool",
  tags$head(tags$style(HTML(APP_CSS)), tags$script(HTML(APP_JS))),
  div(class = "app-header",
    div(class = "accent"),
    tags$h1("REE analysis tool"),
    div(class = "sub", "MREE/MREE* vs HREE/LREE cross-plot · REE spectra · data quality"),
    div(class = "cite", HTML("<b>Please cite Blaser et al. (2020)</b> when you use this tool or figures made with it (full reference under <i>About &amp; references</i>). ",
        "The diagram goes back to Martin et al. (2010); Du et al. (2016) added the authigenic and detrital arrays, ",
        "and Blaser et al. (2020) the reference fields of foraminifera, pore water and seawater. Citing the earlier two papers is optional but appreciated."))),
  div(class = "app-grid",
    # ---- left: options ---------------------------------------------------------------------------------
    div(class = "app-side",
      section("1", "Your data", open = TRUE,
        fileInput("file", NULL, multiple = TRUE, accept = c(".csv", ".tsv", ".txt", ".tab", ".xlsx", ".xls"),
                  buttonLabel = "Browse…", placeholder = "CSV / TSV / Excel / PANGAEA .tab"),
        div(class = "small-note", style = "margin-top:-6px;", "Several files can be selected together (e.g. sediment and water-column data); they are combined, with a column 'file'."),
        uiOutput("sheet_ui"),
        checkboxInput("use_example", "Use example data (Labrador Sea seawater, Filippova et al. 2017)", FALSE),
        radioButtons("mode", NULL, inline = TRUE,
                     choices = c("REE concentrations" = "concentrations", "Pre-computed ratios" = "ratios")),
        conditionalPanel("input.mode == 'concentrations'",
          radioButtons("basis", "Concentration units are per …", inline = TRUE,
                       choices = c("mass (ppm, ng/g, …)" = "mass", "mole (pmol/kg, …)" = "molar")),
          div(class = "small-note", "A column named 'basis' or 'unit' in the file (mass/molar, or units such as ppm, mg/kg, pmol/kg) overrides this per row; otherwise units in the column names are used."),
          uiOutput("files_ui")),
        conditionalPanel("input.mode == 'ratios'",
          selectInput("xcol", "HREE/LREE column", choices = NULL),
          selectInput("ycol", "MREE/MREE* column", choices = NULL)),
        selectInput("id_col", "Sample ID column", choices = "(none)"),
        selectizeInput("id_extra", "Further columns (results table and selected sample)", choices = NULL, multiple = TRUE,
                       options = list(placeholder = "optional")),
        uiOutput("status"),
        uiOutput("source_note"),
        conditionalPanel("input.mode == 'concentrations'",
          tags$details(class = "map-box", tags$summary(uiOutput("mapping_summary", inline = TRUE)),
            div(class = "small-note", "Suggested from the column headers; change any element if needed. ",
                "Columns with RSD, SD, errors or counts are ranked last. Pm is not used."),
            do.call(tagList, lapply(split(c(REE, "Y"), ceiling(seq_along(c(REE, "Y")) / 2)), function(pair)
              fluidRow(lapply(pair, function(el) column(6, selectizeInput(paste0("map_", el), el, choices = NULL,
                                                                           options = list(placeholder = "(not mapped)")))))))))),
      section("2", "Shape · fill · line", open = TRUE,
        h5("Shape"),
        selectInput("group_col", "Shape by (groups)", choices = "(none)"),
        uiOutput("group_cont_ui"),
        fluidRow(column(7, sliderInput("pt_size", "Size", min = 1, max = 8, value = 3.2, step = 0.2, ticks = FALSE)),
                 column(5, div(style = "padding-top:22px;", checkboxInput("user_fields", "Density field per group", FALSE)))),
        h5("Fill"),
        selectInput("fill_var", "Fill by", choices = c("Group (categorical)" = "group")),
        checkboxInput("fill_log", "Logarithmic colour scale", FALSE),
        h5("Line"),
        checkboxInput("prof_on", "Connect samples (profiles, e.g. depth transects, cores)", FALSE),
        conditionalPanel("input.prof_on",
          selectInput("prof_var", "Order and colour by", choices = NULL),
          checkboxInput("prof_by_group", "One line per shape group (e.g. station, core)", TRUE),
          fluidRow(column(7, sliderInput("prof_lw", "Width", min = 0.3, max = 3, value = 1.1, step = 0.1, ticks = FALSE)),
                   column(5, div(style = "padding-top:22px;", checkboxInput("prof_log", "Log colours", FALSE))))),
        div(class = "small-note", "Fill and line colours: any calculated value, single REE concentration, ΣREE or numeric column. A fill that is constant within each shape group shares the shape legend.")),
      section("3", "Filter & screening",
        selectizeInput("filter_cols", "Filter by columns", choices = NULL, multiple = TRUE,
                       options = list(placeholder = "e.g. site, sample type")),
        uiOutput("filters_ui"),
        uiOutput("groups_ui"),
        h5("Roughness"),
        checkboxInput("rough_on", "Exclude samples rougher than …", FALSE),
        sliderInput("rough_max", "REE roughness limit", min = 0, max = 1.5, value = 0.3, step = 0.01),
        radioButtons("rough_gap", "Elements missing for the roughness",
                     choices = c("Leave out (those missing in most samples, for all samples)" = "skip",
                                 "Interpolate within each sample" = "interpolate")),
        div(class = "small-note", "Roughness = visible jaggedness of the REE pattern (Pr–Nd–Sm and Gd–Lu), a sign of poor data quality (see the Data quality tab). ",
            "Left-out elements are skipped for your data and the reference data alike, and the value is rescaled to the full definition. Interpolated elements add almost nothing to the roughness."),
        h5("Measured elements"),
        sliderInput("min_ree", "Minimum number of measured REE (of 14)", min = 0, max = 14, value = 0, step = 1),
        selectizeInput("req_ree", "Elements that must be measured", choices = REE, multiple = TRUE,
                       options = list(placeholder = "optional")),
        div(class = "small-note", "Measured values only (interpolated gaps do not count). In λ space, patterns with fewer than 10 usable elements give no λ at all. Filters and screening apply to your data only.")),
      section("4", "Normalisation & ratios",
        div(class = "lam-off",
          selectInput("norm", "Normalise to", choices = NORM_CHOICES, selected = DEFAULT_NORM),
          conditionalPanel("input.norm == 'custom'",
            fileInput("norm_file", NULL, accept = c(".csv", ".tsv", ".txt"), buttonLabel = "Browse…",
                      placeholder = "one row, La–Lu (and optionally Y), ppm (mass basis)"),
            div(class = "small-note", "Own reference: one data row with the 14 REE (La … Lu, optionally Y) in mass units (ppm).")),
          div(class = "lam-note", "Not used in λ space (λ uses CI chondrite, O'Neill 2016). Still used on the Spectra tab."),
          radioButtons("lree", "LREE in HREE/LREE",
                       choices = c("La – Pr – Nd (Martin et al. 2010)" = "LaPrNd", "Pr – Nd – Sm" = "PrNdSm")),
          div(class = "lam-note", "Not used in λ space."),
          selectInput("gap", "Missing elements (Pr, Tb, Tm, Lu …)",
                      choices = c("Interpolate from neighbours" = "interpolate",
                                  "Mean of measured group members" = "groupmean",
                                  "Not allowed (sample is dropped)" = "none")),
          div(class = "lam-note", "Not used in λ space (only measured elements enter the fit).")),
        selectInput("ce_form", "Ce/Ce* (table only)",
                    choices = c("Geometric from Pr and Nd: Ce Nd / Pr² (Barrat & Bayon 2024)" = "geoPrNd",
                                "Arithmetic La–Pr: 2 Ce / (La + Pr) (Martin et al. 2010)" = "arithLaPr",
                                "Geometric La–Pr: Ce / √(La Pr)" = "geoLaPr"))),
      section("5", "Plot",
        checkboxInput("lambda_space", "Lambda space (experimental): −λ1 vs −λ2 instead of the ratios", FALSE),
        div(class = "small-note", "λ values after O'Neill (2016), fitted as in Anenburg & Williams (2022). Related web app for exploring and calculating λ values: ",
            tags$a(href = "https://lambdar.rses.anu.edu.au/blambdar/", target = "_blank", rel = "noopener", "BLambdaR"), "."),
        conditionalPanel("!input.lambda_space", checkboxInput("log_axes", "log10 axes (both)", FALSE)),
        h5("Reference fields"),
        sliderInput("coverage", "Share of data inside field outlines", min = 0.5, max = 0.99, value = 0.95, step = 0.01),
        sliderInput("adjust", "Field smoothness (bandwidth multiplier)", min = 0.5, max = 3, value = 1.0, step = 0.1)),
      section("6", "Reference layers",
        checkboxInput("show_fields", "Density fields (published data)", TRUE),
        checkboxInput("show_refpts", "Individual reference points", TRUE),
        checkboxGroupInput("field_types", "Reference types shown", inline = TRUE,
                           choices = setNames(names(FIELD_COLOURS), FIELD_LABELS[names(FIELD_COLOURS)]), selected = names(FIELD_COLOURS)),
        checkboxInput("show_auth", "Authigenic array", TRUE),
        checkboxInput("show_detr", "Detrital array", TRUE),
        checkboxInput("show_labels", "End-member labels (GAC, MORB, CPS)", TRUE),
        div(class = "small-note", "The legend chips below the plot switch these layers, too."),
        checkboxGroupInput("ref_sel", "Reference data included",
                           choices = setNames(names(REF_LABELS), REF_LABELS), selected = names(REF_LABELS))),
      section("7", "Anthropogenic Gd",
        radioButtons("gd", "Gadolinium in the ratios", choices = c("Use measured Gd" = "measured", "Ignore Gd (replace by estimate)" = "ignore")),
        div(class = "lam-off",
          selectInput("gd_method", "Natural Gd (Gd*) from", choices = GD_METHODS),
          numericInput("gd_baseline", "Natural Gd/Gd* baseline (1 = none)", value = 1, min = 0.5, max = 3, step = 0.01),
          div(class = "lam-note", "Not used in λ space (only the choice to ignore Gd, which leaves Gd out of the fit).")),
        div(class = "small-note", "Natural samples typically give 1.1–1.2 with Bau & Dulski. The method and baseline are used for the anthropogenic Gd in the table (Gd/Gd*, Gd_anthropogenic) and, if Gd is ignored, for its replacement."))
    ),
    # ---- centre: plots and tables -----------------------------------------------------------------------
    div(class = "app-main",
      tabsetPanel(id = "tabs",
        tabPanel("Cross-plot", value = "plot",
          div(class = "plot-tools",
              tags$span("Drag a rectangle to zoom · double-click to zoom out · click a sample to select it · drag the lower edge to resize"),
              actionLink("zoom_data", "Fit my data", class = "btn-link"),
              actionLink("zoom_reset", "Reset zoom", class = "btn-link")),
          plot_box(plotOutput("plot", height = "100%", click = "plot_click", dblclick = "plot_dblclick",
                              brush = brushOpts("plot_brush", resetOnNew = TRUE, fill = "#a9d6e5", stroke = "#1f7a8c", opacity = 0.3))),
          uiOutput("legend_ui"),
          div(class = "dl-row",
            dl_button("dl_pdf", "Figure (PDF)"), dl_button("dl_png", "Figure (PNG)"),
            dl_button("dl_csv", "Results (CSV)"), dl_button("dl_arr", "Arrays & fields (CSV)"))),
        tabPanel("Spectra", value = "spectra",
          uiOutput("spec_msg"),
          div(class = "spec-opts",
            fluidRow(
              column(4, selectInput("spec_x", "x axis", choices = c("Element" = "element", "Ionic radius (Shannon 1976)" = "radius"))),
              column(4, selectInput("spec_norm2", "Secondary normalisation to …", choices = c("(none)", SPEC_ELEMENTS))),
              column(4, selectInput("spec_color", "Colour by", choices = c("Group (categorical)" = "group")))),
            fluidRow(
              column(8, div(class = "chk-row",
                     checkboxInput("spec_y", "Show Y", TRUE), checkboxInput("spec_log", "log10 y axis", TRUE),
                     checkboxInput("spec_connect", "Connect across missing elements", TRUE),
                     checkboxInput("spec_points", "Mark the measured elements", TRUE),
                     checkboxInput("spec_legend", "Show legend", TRUE),
                     checkboxInput("spec_col_log", "Log colour scale", FALSE))),
              column(4, sliderInput("spec_lw", "Line width", min = 0.1, max = 2, value = 0.5, step = 0.1)))),
          div(class = "plot-tools",
              tags$span("Click a line to select its sample · drag a rectangle to zoom · double-click to zoom out"),
              actionLink("spec_zoom_reset", "Reset zoom", class = "btn-link")),
          plot_box(plotOutput("spec_plot", height = "100%", click = "spec_click", dblclick = "spec_dblclick",
                              brush = brushOpts("spec_brush", resetOnNew = TRUE, fill = "#a9d6e5", stroke = "#1f7a8c", opacity = 0.3)), cls = "box-spec"),
          div(class = "small-note", "Uses the normalising reference and the unit basis chosen on the left, and the same samples as the cross-plot (hidden groups and screened samples are left out). Measured values only: gaps are not interpolated. Molar data are taken as pmol/kg."),
          div(class = "dl-row",
            dl_button("dl_spec_pdf", "Spectra (PDF)"), dl_button("dl_spec_png", "Spectra (PNG)"),
            dl_button("dl_spec_csv", "Normalised REE (CSV)"))),
        tabPanel("Data quality", value = "quality",
          uiOutput("rough_msg"),
          div(class = "chk-row",
            checkboxInput("rough_log", "Logarithmic axis", TRUE),
            checkboxInput("rough_ref", "Show reference data", TRUE),
            checkboxInput("rough_legend", "Show legend", TRUE)),
          div(class = "plot-tools", tags$span("Click near a tick to select its sample")),
          plot_box(plotOutput("rough_plot", height = "100%", click = "rough_click"), cls = "box-rough"),
          div(class = "small-note", HTML("Distribution of the roughness of your data (filled, one curve per group; ticks mark the individual samples) compared with the reference data (dashed). ",
              "The dotted line is the limit set under <i>3 · Filter &amp; screening</i>. Roughness grows with measurement noise, contamination and interferences, but also with falling concentrations: ",
              "seawater is naturally rougher than foraminifera, so compare your data with the reference curve of the same kind of sample. Each curve has unit area; curves need at least 5 different values (smaller groups appear as ticks only).")),
          tableOutput("rough_table"),
          div(class = "dl-row", dl_button("dl_rough_pdf", "Roughness plot (PDF)"))),
        tabPanel("Computed values", value = "table", tableOutput("table")),
        tabPanel("About & references", value = "about", about_ui())
      )
    ),
    # ---- right: selected sample -----------------------------------------------------------------------
    div(class = "app-detail", uiOutput("detail"))
  ),
  div(class = "app-footer",
    div(HTML("<b style='color:#1b2a36'>Patrick Blaser</b> · GEOMAR Helmholtz Centre for Ocean Research Kiel and University of Lausanne · "),
        tags$a(href = "mailto:patrick.blaser@unil.ch", "patrick.blaser@unil.ch"), " · ",
        tags$a(href = "https://github.com/patrick-blaser/ree-crossplot", target = "_blank", rel = "noopener", "source code"),
        sprintf(" · version %s", APP_VERSION)),
    div(class = "eu", eu_emblem(26),
        div(class = "eu-txt", tags$b("Funded by the European Union"), tags$br(),
            "Horizon Europe · Marie Skłodowska-Curie grant agreement No. 101065424 (OxyQuant)")))
)

server <- function(input, output, session) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
  none <- function(v) if (is.null(v) || identical(v, "(none)") || !nzchar(v)) NULL else v

  # ---- calculation options ---------------------------------------------------------------
  norm_custom <- reactive({
    if (!identical(input$norm, "custom") || is.null(input$norm_file)) return(NULL)
    tryCatch(read_norm_file(input$norm_file$datapath, input$norm_file$name), error = function(e) e)
  })
  norm_msg <- reactive({
    if (!identical(input$norm, "custom")) return(NULL)
    v <- norm_custom()
    if (is.null(v)) "Own reference: no file loaded yet - PAAS (Pourmand) is used meanwhile."
    else if (inherits(v, "error")) paste0(conditionMessage(v), " PAAS (Pourmand) is used meanwhile.") else NULL
  })
  cfg <- reactive({
    v <- norm_custom()
    use_custom <- identical(input$norm, "custom") && is.numeric(v)
    default_cfg(norm = if (identical(input$norm, "custom") && !use_custom) DEFAULT_NORM else (input$norm %||% DEFAULT_NORM),
                norm_custom = if (use_custom) v else NULL,
                lree = input$lree %||% "LaPrNd", gap = input$gap %||% "interpolate",
                gd = input$gd %||% "measured", gd_method = input$gd_method %||% "BD1996",
                gd_baseline = if (is.finite(input$gd_baseline %||% 1)) input$gd_baseline %||% 1 else 1,
                ce_form = input$ce_form %||% "geoPrNd", rough_gap = input$rough_gap %||% "skip")
  })
  lambda_on <- reactive(isTRUE(input$lambda_space))
  space <- reactive(if (lambda_on()) "lambda" else "ratio")
  log_on <- reactive(isTRUE(input$log_axes) && !lambda_on())

  # ---- user data: one or several files ------------------------------------------------------
  files_read <- reactive({
    if (isTRUE(input$use_example)) return(list(dfs = list(read_user_file(example_path)), names = basename(example_path)))
    f <- input$file; req(f)
    if (nrow(f) == 1) {
      sh <- input$sheet
      return(list(dfs = list(read_user_file(f$datapath[1], f$name[1], sheet = if (is.null(sh) || !nzchar(sh)) NULL else sh)),
                  names = f$name[1]))
    }
    dfs <- lapply(seq_len(nrow(f)), function(i)
      tryCatch(read_user_file(f$datapath[i], f$name[i]), error = function(e) stop(f$name[i], ": ", conditionMessage(e), call. = FALSE)))
    list(dfs = dfs, names = f$name)
  })
  raw_df <- reactive({
    fr <- files_read()
    if (length(fr$dfs) == 1) fr$dfs[[1]] else combine_user_files(fr$dfs, fr$names)
  })
  files_info <- reactive({ df <- tryCatch(raw_df(), error = function(e) NULL); if (is.null(df)) NULL else attr(df, "files") })
  output$sheet_ui <- renderUI({
    fr <- tryCatch(files_read(), error = function(e) NULL)
    if (is.null(fr) || length(fr$dfs) != 1) return(NULL)
    df <- fr$dfs[[1]]; sheets <- attr(df, "sheets")
    if (length(sheets) < 2) return(NULL)
    nre <- attr(df, "sheet_ree")
    lab <- if (is.null(nre)) sheets else sprintf("%s (%d REE)", sheets, nre[sheets])
    selectInput("sheet", "Sheet", choices = setNames(sheets, lab), selected = attr(df, "sheet"))
  })
  output$files_ui <- renderUI({
    fi <- files_info(); if (is.null(fi)) return(NULL)
    div(class = "files-box",
      div(class = "small-note", style = "margin:0 0 4px 0;", sprintf("%d files combined (REE columns aligned by element). Unit basis per file:", nrow(fi))),
      lapply(seq_len(nrow(fi)), function(i) {
        det <- if (is.na(fi$basis[i])) "not found: setting above" else fi$basis[i]
        selectInput(paste0("fbasis_", i), sprintf("%s (%d rows, %d REE)", fi$file[i], fi$rows[i], fi$n_REE[i]),
                    choices = setNames(c("auto", "mass", "molar"), c(sprintf("auto (%s)", det), "mass", "mole")),
                    selected = isolate(input[[paste0("fbasis_", i)]]) %||% "auto")
      }))
  })
  # the data with the per-file unit basis applied
  data_in <- reactive({
    df <- raw_df(); fi <- attr(df, "files")
    if (!is.null(fi)) for (i in seq_len(nrow(fi))) {
      v <- input[[paste0("fbasis_", i)]]
      if (!is.null(v) && v %in% c("mass", "molar")) df$basis[df$file == fi$file[i]] <- v
    }
    df
  })

  # column mapping: suggestion from the file, adjustable per element
  map_state <- reactiveVal(NULL)
  mapping_now <- reactive({
    df <- raw_df(); m <- map_state(); sug <- attr(df, "ree_mapping")
    if (is.null(m) || !identical(attr(m, "cols"), names(df))) return(sug)
    m
  })

  observeEvent(input$file, updateCheckboxInput(session, "use_example", value = FALSE))

  legend_on <- reactiveVal(TRUE)      # legend of the user data inside the cross-plot
  selected <- reactiveVal(NULL)       # row number (data$row) of the selected sample, kept across the panels
  zoom <- reactiveVal(NULL)           # cross-plot zoom (data units)
  spec_zoom <- reactiveVal(NULL)      # spectra zoom (axis units)

  observeEvent(raw_df(), {
    df <- tryCatch(raw_df(), error = function(e) NULL)
    req(df)
    selected(NULL); zoom(NULL); spec_zoom(NULL)
    nms <- names(df)
    sug <- attr(df, "ree_mapping"); cands <- attr(df, "ree_candidates")
    m0 <- sug; attr(m0, "cols") <- nms; map_state(m0)
    for (el in c(REE, "Y")) {
      cc <- cands[[el]] %||% character()
      ch <- c(list(`(not mapped)` = "(none)"),
              if (length(cc)) list(Suggested = setNames(as.list(cc), cc)),
              list(`Other columns` = setNames(as.list(setdiff(nms, cc)), setdiff(nms, cc))))
      updateSelectizeInput(session, paste0("map_", el), choices = ch,
                           selected = if (is.na(sug[[el]])) "(none)" else sug[[el]])
    }
    id_guess <- guess_id_column(nms)
    updateSelectInput(session, "id_col", choices = c("(none)", nms),
                      selected = if (!is.null(id_guess)) id_guess else "(none)")
    multi <- !is.null(attr(df, "files"))
    # unit basis from the column names (e.g. "La [mg/kg]"), unless a 'basis' column decides per row
    if (!multi && is.null(find_basis_column(nms))) {
      ub <- guess_basis_from_units(sug[REE])
      if (ub$basis %in% c("mass", "molar")) updateRadioButtons(session, "basis", selected = ub$basis)
    }
    nonree <- setdiff(nms, stats::na.omit(sug))
    updateSelectInput(session, "group_col", choices = c("(none)", nonree),
                      selected = if ("group" %in% nms) "group" else if (multi) "file" else "(none)")
    updateSelectizeInput(session, "id_extra", choices = nonree, selected = character(0))
    updateSelectizeInput(session, "filter_cols", selected = character(0))
    g <- guess_ratio_columns(nms)
    updateSelectInput(session, "xcol", choices = nms, selected = g$x)
    updateSelectInput(session, "ycol", choices = nms, selected = g$y)
    enough <- length(check_ree_columns(names(sug[REE])[!is.na(sug[REE])], isolate(cfg()))) == 0
    updateRadioButtons(session, "mode", selected = if (enough || is.na(g$x)) "concentrations" else "ratios")
  })

  lapply(c(REE, "Y"), function(el) {
    id <- paste0("map_", el)
    observeEvent(input[[id]], {
      m <- map_state(); df <- tryCatch(raw_df(), error = function(e) NULL)
      if (is.null(m) || is.null(df)) return()
      v <- input[[id]]
      if (identical(v, "(none)") || !nzchar(v)) v <- NA_character_ else if (!v %in% names(df)) return()
      if (identical(unname(m[el]), v)) return()
      m[el] <- v; map_state(m)
    }, ignoreInit = TRUE)
  })
  output$mapping_summary <- renderUI({
    df <- tryCatch(raw_df(), error = function(e) NULL)
    if (is.null(df)) return(tags$span("Column mapping (load data first)"))
    m <- mapping_now(); n <- sum(!is.na(m[REE]))
    dup <- m[!is.na(m)]; dup <- unique(dup[duplicated(dup)])
    tagList(tags$b(sprintf("Column mapping: %d of 14 REE%s", n, if (!is.na(m[["Y"]])) " + Y" else "")),
            " – click to check or change",
            if (length(dup)) tags$span(class = "status-warn", sprintf(" (one column used for several elements: %s)", paste(dup, collapse = ", "))))
  })

  prepped <- reactive({
    df <- data_in()
    tryCatch(
      prepare_user_data(df, input$mode, input$basis, cfg(), if (group_cont()) NULL else none(input$group_col), none(input$id_col),
                        input$xcol, input$ycol, lambda = lambda_on(), mapping = mapping_now()),
      error = function(e) list(error = conditionMessage(e)))
  })
  # reference data: measured Gd and interpolated gaps; shale standard, LREE definition and the roughness
  # elements follow the user's choice (so that the roughness values are comparable)
  ref_cfg <- reactive({
    c <- cfg(); c$gd <- "measured"; c$gd_method <- "BD1996"; c$gap <- "interpolate"
    p <- tryCatch(prepped(), error = function(e) NULL)
    c$rough_els <- if (!is.null(p) && is.null(p$error) && !is.null(p$rough_els)) p$rough_els else ROUGH_ELEMENTS
    c
  })

  # a numeric group column (e.g. "DOE [day]", depth, age) is shown as a continuous colour scale
  group_numeric <- reactive({
    df <- tryCatch(raw_df(), error = function(e) NULL); gc <- input$group_col
    if (is.null(df) || is.null(gc) || !gc %in% names(df)) return(NULL)
    raw <- trimws(as.character(df[[gc]])); raw <- raw[!is.na(raw) & nzchar(raw)]
    v <- to_number(raw)
    if (!length(raw) || mean(is.finite(v)) < 0.8 || length(unique(v[is.finite(v)])) < 3) return(NULL)
    list(col = gc, n = length(unique(v[is.finite(v)])))
  })
  output$group_cont_ui <- renderUI({
    gn <- group_numeric(); if (is.null(gn)) return(NULL)
    checkboxInput("group_cont", sprintf("'%s' is numeric (%d values): continuous colour scale instead of groups", gn$col, gn$n),
                  value = gn$n > 6)
  })
  group_cont <- reactive({
    gn <- group_numeric(); if (is.null(gn)) return(FALSE)
    if (is.null(input$group_cont)) gn$n > 6 else isTRUE(input$group_cont)
  })
  # a numeric group column sets Symbol fill and Colour by to it: as a continuous scale, or (used as categories)
  # as one legend with the group symbols filled by their value
  fill_pending <- reactiveVal(NULL)
  observeEvent(list(group_cont(), input$group_col), {
    gn <- group_numeric()
    if (!is.null(gn)) fill_pending(paste0("x:", gn$col))
    else if (startsWith(isolate(input$fill_var) %||% "", "x:") || startsWith(isolate(input$spec_color) %||% "", "x:")) fill_pending("group")
  }, ignoreInit = TRUE)

  user_all <- reactive({
    p <- tryCatch(prepped(), error = function(e) NULL)
    if (is.null(p) || !is.null(p$error)) return(NULL)
    p$data
  })
  user_data <- user_all   # (kept for the tests)

  all_groups <- reactive({
    u <- user_all(); if (is.null(u)) return(character())
    g <- natural_sort(u$group)
    v <- suppressWarnings(as.numeric(g))           # numeric group labels (depths, days ...) in numeric order
    if (length(g) > 1 && all(is.finite(v))) g[order(v)] else g
  })

  # group visibility
  output$groups_ui <- renderUI({
    g <- all_groups()
    if (length(g) < 2) return(NULL)
    tagList(
      h5(sprintf("Shape groups shown (%s)", input$group_col %||% "")),
      div(class = "small-note", actionLink("grp_all", "all"), " · ", actionLink("grp_none", "none"),
          " · or click the chips below the plot"),
      checkboxGroupInput("groups_shown", NULL, choices = g, selected = isolate(input$groups_shown) %||% g))
  })
  observeEvent(all_groups(), {
    g <- all_groups()
    if (length(g) >= 2) updateCheckboxGroupInput(session, "groups_shown", choices = g, selected = g)
  })
  observeEvent(input$grp_all, updateCheckboxGroupInput(session, "groups_shown", selected = all_groups()))
  observeEvent(input$grp_none, updateCheckboxGroupInput(session, "groups_shown", selected = character(0)))
  # ---- filters on any columns of the file (e.g. site and sample type); a sample must pass all of them ----
  filter_candidates <- reactive({
    df <- tryCatch(data_in(), error = function(e) NULL); if (is.null(df)) return(character())
    m <- mapping_now(); used <- stats::na.omit(unname(m))
    cand <- setdiff(names(df), used)
    # every column with at least two different entries (sites, sample types, stations, depths ...)
    cand[vapply(cand, function(cn) { v <- trimws(as.character(df[[cn]])); v <- v[!is.na(v) & nzchar(v)]
                                     length(unique(v)) >= 2 }, logical(1))]
  })
  observeEvent(filter_candidates(), {
    cur <- intersect(isolate(input$filter_cols), filter_candidates())
    updateSelectizeInput(session, "filter_cols", choices = filter_candidates(), selected = cur)
  })
  filter_id <- function(cn) paste0("flt_", match(cn, names(raw_df())))
  filter_values <- function(df, cn) {
    v <- trimws(as.character(df[[cn]])); v[is.na(v) | !nzchar(v)] <- "(empty)"; v
  }
  FILTER_BOXES <- 15     # up to this many values: tick boxes; more: pick the values to keep (empty = all)
  output$filters_ui <- renderUI({
    cols <- intersect(input$filter_cols, filter_candidates()); if (!length(cols)) return(NULL)
    df <- data_in()
    tagList(lapply(cols, function(cn) {
      lv <- natural_sort(unique(filter_values(df, cn))); id <- filter_id(cn)
      prev <- intersect(isolate(input[[id]]), lv)
      if (length(lv) > FILTER_BOXES)
        selectizeInput(id, sprintf("%s (%d values: pick those to keep)", cn, length(lv)), choices = lv, multiple = TRUE,
                       selected = prev, options = list(placeholder = "all values", plugins = list("remove_button")))
      else checkboxGroupInput(id, cn, choices = lv, inline = TRUE, selected = if (length(prev)) prev else lv)
    }))
  })
  filter_ok <- reactive({
    u <- user_all(); if (is.null(u)) return(NULL)
    ok <- rep(TRUE, nrow(u)); df <- data_in()
    for (cn in intersect(input$filter_cols, filter_candidates())) {
      sel <- input[[filter_id(cn)]]; v <- filter_values(df, cn)
      # not rendered yet, or a long list with nothing picked: all values
      if (is.null(sel) || (!length(sel) && length(unique(v)) > FILTER_BOXES)) next
      ok <- ok & v[u$row] %in% sel
    }
    ok
  })

  groups_shown <- reactive({
    g <- all_groups()
    if (length(g) < 2) g else (input$groups_shown %||% g)
  })

  # colour, fill and profile variables: calculated values, single REE, ΣREE and numeric file columns
  colour_choices <- reactive({
    out <- list(Group = c("Group (categorical)" = "group"))
    p <- tryCatch(prepped(), error = function(e) NULL)
    if (is.null(p) || !is.null(p$error)) return(out)
    d <- p$data
    useful <- function(v) { v <- v[is.finite(v)]; length(v) > 0 && length(unique(v)) > 1 }
    calc <- character()
    for (k in names(CALC_CHOICES)) {
      col <- if (k == "rough") (if (lambda_on()) "lambda_rough" else "REE_rough") else k
      if (col %in% names(d) && is.numeric(d[[col]]) && useful(d[[col]])) {
        lab <- if (k == "rough") (if (lambda_on()) "Lambda roughness" else "REE roughness") else CALC_CHOICES[[k]]
        calc <- c(calc, setNames(paste0("c:", k), lab))
      }
    }
    if (length(calc)) out$Calculated <- calc
    if (!is.null(p$conc)) {
      el <- Filter(function(e) e %in% names(p$conc) && useful(p$conc[[e]]), c(REE, "Y"))
      if (length(el)) out$`Concentrations (input units)` <- setNames(paste0("e:", el), el)
    }
    fc <- character()
    for (nm in names(p$extra)) {
      v <- to_number(p$extra[[nm]])
      if (mean(is.finite(v)) >= 0.5 && length(unique(v[is.finite(v)])) > 2) fc <- c(fc, setNames(paste0("x:", nm), nm))
    }
    if (length(fc)) out$`File columns` <- fc
    out
  })
  choice_values <- function(ch) unlist(lapply(ch, unname), use.names = FALSE)
  observeEvent(colour_choices(), {
    ch <- colour_choices(); vals <- choice_values(ch); want <- isolate(fill_pending())
    keep <- function(v, dflt = "group") if (!is.null(v) && v %in% vals) v else dflt
    if (!is.null(want) && want %in% vals) {
      fill_pending(NULL)
      updateSelectInput(session, "fill_var", choices = ch, selected = want)
      updateSelectInput(session, "spec_color", choices = ch, selected = want)
    } else {
      updateSelectInput(session, "fill_var", choices = ch, selected = keep(isolate(input$fill_var)))
      updateSelectInput(session, "spec_color", choices = ch, selected = keep(isolate(input$spec_color)))
    }
    pch <- ch[names(ch) != "Group"]
    pv <- choice_values(pch); plab <- unlist(lapply(pch, names), use.names = FALSE)
    cur <- isolate(input$prof_var)
    # default profile variable: a depth, age or pressure column if there is one
    guess <- pv[grepl("depth|age|press", plab, ignore.case = TRUE)]
    sel <- if (!is.null(cur) && cur %in% pv) cur else if (length(guess)) guess[1] else if (length(pv)) pv[1] else NULL
    updateSelectInput(session, "prof_var", choices = if (length(pch)) pch else list(), selected = sel)
  })
  observeEvent(lambda_on(), {
    if (lambda_on()) {
      updateSliderInput(session, "rough_max", label = "Lambda roughness limit", min = 0, max = 0.1, value = 0.03, step = 0.001)
      updateSliderInput(session, "min_ree", value = 12)    # the 9-parameter fit needs well-measured patterns
    } else {
      updateSliderInput(session, "rough_max", label = "REE roughness limit", min = 0, max = 1.5, value = 0.3, step = 0.01)
      updateSliderInput(session, "min_ree", value = 0)
    }
  }, ignoreInit = TRUE)

  rough_col <- reactive(if (lambda_on()) "lambda_rough" else "REE_rough")

  # samples with too few measured REE (NULL if the screening is off or no concentrations were given)
  too_few <- reactive({
    p <- tryCatch(prepped(), error = function(e) NULL)
    if (is.null(p) || !is.null(p$error) || is.null(p$meas)) return(NULL)
    mz <- input$min_ree %||% 0; rq <- input$req_ree
    if (mz <= 0 && length(rq) == 0) return(NULL)
    bad <- rowSums(p$meas[, REE, drop = FALSE]) < mz
    if (length(rq)) bad <- bad | !apply(p$meas[, rq, drop = FALSE], 1, all)
    bad
  })

  # which samples are drawn, and why the others are not
  plot_status <- reactive({
    u <- user_all(); req(u)
    uc <- .space_cols(space())
    st <- rep("plotted", nrow(u))
    st[!is.finite(u[[uc[1]]]) | !is.finite(u[[uc[2]]])] <- "not plottable (missing values)"
    thin <- too_few()
    if (!is.null(thin)) st[thin] <- "excluded (too few REE)"
    rc <- rough_col()
    if (isTRUE(input$rough_on) && rc %in% names(u)) {
      st[st == "plotted" & is.finite(u[[rc]]) & u[[rc]] > (input$rough_max %||% Inf)] <- "excluded (roughness)"
    }
    st[st == "plotted" & !(u$group %in% groups_shown())] <- "hidden (group)"
    fo <- filter_ok()
    if (!is.null(fo)) st[st == "plotted" & !fo] <- "hidden (filter)"
    st
  })

  #' values and legend title of a colour variable (NULL for the categorical groups)
  colour_values <- function(choice) {
    u <- user_all(); if (is.null(u)) return(NULL)
    fv <- choice %||% "group"
    if (identical(fv, "group")) return(NULL)
    if (fv %in% c("rough", "c:rough")) return(list(v = u[[rough_col()]], label = if (lambda_on()) "lambda roughness" else "REE roughness"))
    if (identical(fv, "gdstar")) fv <- "c:Gd_Gdstar"
    if (startsWith(fv, "c:")) {
      k <- sub("^c:", "", fv)
      return(if (k %in% names(u)) list(v = u[[k]], label = CALC_CHOICES[[k]] %||% k) else NULL)
    }
    if (startsWith(fv, "e:")) {
      el <- sub("^e:", "", fv); cc <- tryCatch(prepped()$conc, error = function(e) NULL)
      return(if (!is.null(cc) && el %in% names(cc)) list(v = cc[[el]], label = el) else NULL)
    }
    if (startsWith(fv, "x:")) {
      nm <- sub("^x:", "", fv); ex <- tryCatch(prepped()$extra, error = function(e) NULL)
      return(if (!is.null(ex) && nm %in% names(ex)) list(v = to_number(ex[[nm]]), label = nm) else NULL)
    }
    NULL
  }
  fill_values <- reactive(colour_values(input$fill_var))
  prof_values <- reactive(if (isTRUE(input$prof_on)) colour_values(input$prof_var) else NULL)

  user_plot <- reactive({
    u <- user_all()
    if (is.null(u)) return(NULL)
    fl <- fill_values()
    if (!is.null(fl)) u$.fill <- fl$v
    pv <- prof_values()
    if (!is.null(pv)) u$.prof <- pv$v
    u[plot_status() == "plotted", , drop = FALSE]
  })

  output$status <- renderUI({
    if (!isTRUE(input$use_example) && is.null(input$file)) {
      return(tagList(div(class = "small-note", "No data loaded – showing the reference plot only."),
                     lapply(norm_msg(), function(m) div(class = "status-warn", m))))
    }
    rd <- tryCatch(raw_df(), error = function(e) e)
    if (inherits(rd, "error")) return(div(class = "status-err", conditionMessage(rd)))
    p <- tryCatch(prepped(), error = function(e) list(error = conditionMessage(e)))
    if (!is.null(p$error)) return(div(class = "status-err", p$error))
    st <- plot_status()
    n <- length(st)
    lines <- list(div(class = "status-ok", sprintf("%d of %d samples plotted.", sum(st == "plotted"), n)))
    cnt <- function(pat, txt) if (any(st == pat)) div(class = "status-warn", sprintf("%d %s", sum(st == pat), txt))
    lines <- c(lines, list(cnt("not plottable (missing values)", "sample(s) could not be plotted (missing values)."),
                           cnt("excluded (too few REE)", "sample(s) excluded (too few measured REE)."),
                           cnt("excluded (roughness)", "sample(s) excluded by the roughness limit."),
                           cnt("hidden (group)", "sample(s) in hidden groups."),
                           cnt("hidden (filter)", "sample(s) left out by the filters.")))
    if (sum(st == "plotted") > 0) {
      u <- user_plot(); l <- attr(fig(), "limits"); uc <- .space_cols(space())
      if (!is.null(l)) {
        out <- sum(u[[uc[1]]] < l$xlim[1] | u[[uc[1]]] > l$xlim[2] | u[[uc[2]]] < l$ylim[1] | u[[uc[2]]] > l$ylim[2])
        if (out) lines <- c(lines, list(div(class = "status-warn", sprintf("%d plotted sample(s) lie outside the plot window%s.", out,
                                                                          if (!is.null(zoom())) " (zoomed)" else ""))))
      }
    }
    tagList(lines, lapply(norm_msg(), function(m) div(class = "status-warn", m)),
            lapply(p$messages, function(m) div(class = "status-warn", m)))
  })

  # provenance and unit messages for the loaded file
  source_info <- reactive({
    df <- tryCatch(raw_df(), error = function(e) NULL)
    if (is.null(df)) return(NULL)
    src <- attr(df, "source")
    nms <- names(df)
    ub <- if (is.null(attr(df, "files")) && is.null(find_basis_column(nms))) guess_basis_from_units(mapping_now()[REE]) else NULL
    list(src = src, ub = ub)
  })
  output$source_note <- renderUI({
    si <- source_info(); if (is.null(si) || identical(input$mode, "ratios")) return(NULL)
    out <- list()
    if (!is.null(si$src)) {
      doi <- si$src$doi
      out <- c(out, list(div(class = "small-note", tags$b("PANGAEA dataset: "), si$src$citation,
        if (!is.na(doi)) tagList(" (", tags$a(href = paste0("https://doi.org/", doi), target = "_blank", "doi"), ")"),
        if (!is.na(si$src$licence) && grepl("CC-BY|Attribution", si$src$licence))
          " Licence CC-BY: please cite the dataset.")))
    }
    ub <- si$ub
    if (!is.null(ub) && length(ub$units)) {
      if (ub$basis %in% c("mass", "molar")) {
        out <- c(out, list(div(class = "status-ok", sprintf("Units read from the column names: %s (%s basis selected).",
                                                           paste(ub$units, collapse = ", "), ub$basis))))
        if (ub$basis == "molar" && !any(grepl("pmol", ub$units)))
          out <- c(out, list(div(class = "status-warn", "The Spectra tab takes molar data as pmol/kg: its absolute values are scaled accordingly; ratios are unaffected.")))
      } else if (identical(ub$basis, "counts")) {
        out <- c(out, list(div(class = "status-warn", sprintf("The REE columns hold intensities (%s), not concentrations. Element sensitivities differ, so patterns and ratios of uncalibrated counts are not meaningful.",
                                                             paste(ub$units, collapse = ", ")))))
      } else if (identical(ub$basis, "mixed")) {
        out <- c(out, list(div(class = "status-warn", sprintf("The REE columns have different units (%s): check them, or add a 'basis' column.",
                                                             paste(ub$units, collapse = ", ")))))
      }
    }
    tagList(out)
  })

  # ---- reference data, arrays ------------------------------------------------------------------
  ref_used <- reactive({
    r <- ref_sets[ref_sets$ref %in% input$ref_sel, ]
    reference_ratios(r, ref_cfg())
  })
  arrays <- reactive({
    a <- list(authigenic = authigenic_array(endm, cfg()), detrital = detrital_array(endm, cfg()))
    attach_lambda(a, arrays_lam)
  })

  fill_range <- reactive({
    fl <- fill_values(); if (is.null(fl)) return(NULL)
    v <- fl$v[is.finite(fl$v)]; if (length(v)) range(v) else NULL
  })
  plot_opts <- reactive({
    pv <- prof_values()
    list(space = space(), log = log_on(), window = "auto",
         fields = isTRUE(input$show_fields), ref_points = isTRUE(input$show_refpts),
         field_types = input$field_types %||% character(0),
         authigenic = isTRUE(input$show_auth), detrital = isTRUE(input$show_detr),
         labels = isTRUE(input$show_labels), coverage = input$coverage, adjust = input$adjust,
         point_size = input$pt_size, user_fields = input$user_fields,
         group_levels = all_groups(), legend = legend_on(),
         fill_label = tryCatch(fill_values()$label, error = function(e) NULL),
         fill_log = isTRUE(input$fill_log), fill_range = fill_range(),
         profile = !is.null(pv), profile_label = pv$label, profile_by_group = isTRUE(input$prof_by_group),
         profile_same = identical(input$prof_var, input$fill_var), profile_log = isTRUE(input$prof_log),
         profile_lw = input$prof_lw %||% 1.1)
  })
  fig_base <- reactive(plot_martin(ref_used(), arrays(), user_plot(), plot_opts()))
  fig <- reactive(martin_view(fig_base(), user_plot(), list(space = space(), log = log_on(), zoom = zoom(), selected = selected(),
                                                            point_size = input$pt_size %||% 3.2)))
  output$plot <- renderPlot(fig(), res = 110)

  # reference legend (chips in the app; strip below exported figures)
  legend_items <- reactive({
    o <- plot_opts()
    present <- intersect(names(FIELD_COLOURS), unique(ref_used()$type))
    ref_legend_items(c(o, list(types_present = present)))
  })
  export_legend <- reactive(plot_ref_legend(legend_items()))
  group_colours <- reactive({
    g <- all_groups(); if (!length(g)) return(NULL)
    cols <- setNames(rep_len(USER_COLOURS, length(g)), g)
    fl <- fill_values()
    if (!is.null(fl) && !is.null(user_all())) {
      per <- vapply(split(fl$v, user_all()$group), function(v) { v <- unique(v[is.finite(v)]); if (length(v) == 1) v else NA_real_ }, numeric(1))
      cols[] <- if (length(g) >= 2 && all(is.finite(per[g]))) value_colours(per[g], fill_range(), isTRUE(input$fill_log)) else "#c8c8c8"
    }
    list(col = cols, shape = setNames(rep_len(USER_SHAPES, length(g)), g))
  })
  output$legend_ui <- renderUI({
    it <- legend_items()
    ref_row <- div(class = "legend-row", tags$span(class = "lg-lab", "Reference"),
      lapply(seq_len(nrow(it)), function(i) chip(it$key[i], it$label[i], swatch_svg(it$kind[i], it$colour[i]), it$on[i])))
    g <- all_groups(); gc <- group_colours()
    leg_chip <- chip("plotlegend", "Legend in plot", swatch_svg("legend", "#43546a"), legend_on(),
                     title = "Show or hide the legend of your data inside the plot")
    grp_row <- if (length(g) >= 1) {
      sh <- groups_shown()
      div(class = "legend-row", tags$span(class = "lg-lab", "Your data"), leg_chip,
          if (length(g) >= 2 && length(g) <= 40)
            lapply(seq_along(g), function(i) chip(paste0("grp:", i), g[i], swatch_svg("group", gc$col[[g[i]]], gc$shape[[g[i]]]), g[i] %in% sh)))
    }
    tagList(ref_row, grp_row)
  })
  observeEvent(input$legend_click, {
    k <- input$legend_click$key %||% ""
    if (k == "plotlegend") legend_on(!legend_on())
    else if (startsWith(k, "field:")) {
      tp <- sub("^field:", "", k); ft <- input$field_types %||% character(0)
      updateCheckboxGroupInput(session, "field_types", selected = if (tp %in% ft) setdiff(ft, tp) else c(ft, tp))
    } else if (k == "auth") updateCheckboxInput(session, "show_auth", value = !isTRUE(input$show_auth))
    else if (k == "detr") updateCheckboxInput(session, "show_detr", value = !isTRUE(input$show_detr))
    else if (startsWith(k, "grp:")) {
      g <- all_groups(); i <- suppressWarnings(as.integer(sub("^grp:", "", k)))
      if (is.finite(i) && i <= length(g)) {
        sh <- groups_shown()
        updateCheckboxGroupInput(session, "groups_shown", selected = if (g[i] %in% sh) setdiff(sh, g[i]) else c(sh, g[i]))
      }
    }
  })

  # ---- zoom and selection --------------------------------------------------------------------------
  observeEvent(input$plot_brush, {
    b <- input$plot_brush; req(b)
    inv <- if (log_on()) function(v) 10^v else identity
    if (abs(b$xmax - b$xmin) > 0 && abs(b$ymax - b$ymin) > 0)
      zoom(list(xlim = inv(sort(c(b$xmin, b$xmax))), ylim = inv(sort(c(b$ymin, b$ymax)))))
  })
  observeEvent(input$plot_dblclick, zoom(NULL))
  observeEvent(input$zoom_reset, zoom(NULL))
  observeEvent(list(space(), log_on()), zoom(NULL), ignoreInit = TRUE)
  # zoom to the plotted samples (with a margin)
  observeEvent(input$zoom_data, {
    u <- user_plot(); if (is.null(u) || !nrow(u)) return()
    uc <- .space_cols(space()); lg <- log_on()
    tr <- if (lg) log10 else identity; inv <- if (lg) function(v) 10^v else identity
    rng <- function(v) { v <- tr(v[is.finite(v) & (!lg | v > 0)]); if (!length(v)) return(NULL)
                         r <- range(v); d <- diff(r); if (d == 0) d <- max(abs(r[1]) * 0.1, 0.05); inv(r + c(-1, 1) * 0.08 * d) }
    xr <- rng(u[[uc[1]]]); yr <- rng(u[[uc[2]]])
    if (!is.null(xr) && !is.null(yr)) zoom(list(xlim = xr, ylim = yr))
  })
  observeEvent(input$plot_click, {
    u <- user_plot(); cl <- input$plot_click
    if (is.null(u) || !nrow(u)) { selected(NULL); return() }
    uc <- .space_cols(space()); tr <- if (log_on()) log10 else identity
    u$X <- tr(u[[uc[1]]]); u$Y <- tr(u[[uc[2]]])
    np <- nearPoints(u, cl, xvar = "X", yvar = "Y", threshold = 12, maxpoints = 1)
    selected(if (nrow(np)) np$row[1] else NULL)
  })

  # ---- computed values table ---------------------------------------------------------------------
  settings_cols <- reactive({
    cf <- cfg(); re <- ref_cfg()$rough_els
    data.frame(normalisation = norm_label(cf),
               LREE_definition = c(LaPrNd = "La-Pr-Nd", PrNdSm = "Pr-Nd-Sm")[[cf$lree]],
               gap_method = c(interpolate = "interpolate", groupmean = "group mean", none = "none")[[cf$gap]],
               Gd_handling = if (identical(cf$gd, "ignore")) "ignored (replaced by estimate)" else "measured",
               Gd_star_method = unname(names(GD_METHODS)[match(cf$gd_method, GD_METHODS)]),
               Gd_baseline = cf$gd_baseline,
               Ce_anomaly = c(geoPrNd = "Ce Nd / Pr^2", arithLaPr = "2 Ce / (La + Pr)", geoLaPr = "Ce / sqrt(La Pr)")[[cf$ce_form]],
               roughness_elements = paste(re, collapse = "-"),
               roughness_missing = if (identical(cf$rough_gap, "interpolate")) "interpolated" else "left out",
               plot_space = space(), stringsAsFactors = FALSE)
  })

  computed <- reactive({
    p <- prepped(); u <- user_all(); req(u)
    out <- u
    out$plot_status <- plot_status()
    out$lx <- NULL; out$ly <- NULL       # plotted coordinates -lambda1/-lambda2; lambda1/lambda2 are in the table
    num <- vapply(out, is.numeric, logical(1))
    num[intersect(names(num), c("row", "n_estimated", "n_REE_measured"))] <- FALSE
    out[num] <- lapply(out[num], function(v) signif(v, 5))
    nm <- c(x = "HREE/LREE", y = "MREE/MREE*", Ce_Ceanom = "Ce/Ce*", La_Laanom = "La/La*", Eu_Euanom = "Eu/Eu*",
            Gd_Gdstar = "Gd/Gd*", Gd_anth = "Gd_anthropogenic (input units)", REE_rough = "REE_roughness",
            sum_REE = "sum_REE_measured (input units)", non_numeric = "non-numeric REE entries (set to missing)")
    if ("non_numeric" %in% names(out) && !any(nzchar(out$non_numeric))) out$non_numeric <- NULL
    names(out)[match(names(nm), names(out), nomatch = 0)] <- nm[names(nm) %in% names(out)]
    ids <- c("row", "sample", "group")
    ex <- p$extra[, intersect(input$id_extra, names(p$extra)), drop = FALSE]
    if ("file" %in% names(p$extra) && !"file" %in% names(ex)) ex <- cbind(p$extra[, "file", drop = FALSE], ex)
    ex <- ex[, setdiff(names(ex), c(ids, names(out))), drop = FALSE]
    res <- cbind(out[ids], ex, out[setdiff(names(out), ids)], settings_cols(), row.names = NULL)
    src <- tryCatch(attr(raw_df(), "source"), error = function(e) NULL)
    if (!is.null(src)) { res$source_dataset <- src$citation; res$source_doi <- src$doi }
    res
  })
  output$table <- renderTable(computed(), digits = 3)

  # arrays and fields of the current configuration, in one long table (lambda1/lambda2 are given
  # as lambda values, i.e. without the sign used for the plot axes)
  arrays_fields <- reactive({
    a <- arrays(); cf <- cfg(); sp <- space()
    meta <- data.frame(normalisation = norm_label(cf),
                       LREE_definition = c(LaPrNd = "La-Pr-Nd", PrNdSm = "Pr-Nd-Sm")[[cf$lree]],
                       plot_space = sp, stringsAsFactors = FALSE)
    row <- function(layer, subset, piece, r, hl, mm, l1, l2)
      data.frame(layer = layer, subset = subset, piece = piece, r = r, `HREE/LREE` = hl, `MREE/MREE*` = mm,
                 lambda1 = l1, lambda2 = l2, meta, row.names = NULL, check.names = FALSE)
    au <- a$authigenic; cv <- a$detrital$curves; dp <- a$detrital$polygon
    parts <- list(
      row("authigenic_array", "seawater-nodule mixing", NA, au$r, au$HREE_LREE, au$MREE_MREEstar, -au$lx, -au$ly),
      row("detrital_curve", cv$curve, NA, cv$r, cv$HREE_LREE, cv$MREE_MREEstar, -cv$lx, -cv$ly),
      row("detrital_polygon", "GAC-MORB-CPS", NA, dp$r, dp$HREE_LREE, dp$MREE_MREEstar, -dp$lx, -dp$ly))
    ru <- ref_used(); uc <- .space_cols(sp)
    for (tp in names(FIELD_COLOURS)) {
      s <- ru[ru$type == tp & is.finite(ru[[uc[1]]]) & is.finite(ru[[uc[2]]]), ]
      poly <- hdr_polygons(s[[uc[1]]], s[[uc[2]]], input$coverage, input$adjust)
      if (is.null(poly)) next
      parts[[length(parts) + 1]] <- if (identical(sp, "lambda"))
        row("density_field", FIELD_NAMES[[tp]], poly$piece, NA, NA, NA, -poly$x, -poly$y) else
        row("density_field", FIELD_NAMES[[tp]], poly$piece, NA, poly$x, poly$y, NA, NA)
    }
    out <- do.call(rbind, parts)
    out$field_coverage <- ifelse(out$layer == "density_field", input$coverage, NA)
    out$field_bandwidth_multiplier <- ifelse(out$layer == "density_field", input$adjust, NA)
    out
  })

  # ---- data quality tab --------------------------------------------------------------------------
  rough_label <- reactive(if (lambda_on()) "Lambda roughness" else "REE roughness")
  rough_ref <- reactive({
    if (!isTRUE(input$rough_ref)) return(NULL)
    ru <- ref_used(); rc <- rough_col()
    if (!rc %in% names(ru) || nrow(ru) == 0) return(NULL)
    d <- data.frame(class = ref_class(ru), v = ru[[rc]])
    d[is.finite(d$v), , drop = FALSE]
  })
  rough_user <- reactive({
    u <- user_all(); rc <- rough_col()
    if (is.null(u) || !rc %in% names(u)) return(NULL)
    ok <- u$group %in% groups_shown() & is.finite(u[[rc]]) & (filter_ok() %||% TRUE)
    if (!any(ok)) return(NULL)
    data.frame(group = u$group[ok], v = u[[rc]][ok], row = u$row[ok], sample = u$sample[ok], stringsAsFactors = FALSE)
  })
  rough_fig <- reactive({
    su <- NULL; sv <- NA_real_
    s <- selected(); u <- user_all()
    if (!is.null(s) && !is.null(u) && s %in% u$row) { sv <- u[[rough_col()]][u$row == s]; su <- u$sample[u$row == s] }
    plot_roughness(rough_ref(), rough_user(),
                   list(log = isTRUE(input$rough_log), limit = input$rough_max %||% NA_real_, limit_on = isTRUE(input$rough_on),
                        label = rough_label(), group_levels = all_groups(), legend = isTRUE(input$rough_legend),
                        selected_value = sv, selected_label = su))
  })
  output$rough_plot <- renderPlot({
    validate(need(!is.null(rough_ref()) || !is.null(rough_user()), "Load REE concentrations (or tick the reference data) to see the roughness distribution."))
    suppressWarnings(rough_fig())
  }, res = 110)
  observeEvent(input$rough_click, {
    cl <- input$rough_click; ru <- rough_user()
    if (is.null(ru) || is.null(cl$x)) return()
    tr <- if (isTRUE(input$rough_log)) function(v) log10(pmax(v, 1e-12)) else identity
    d <- abs(tr(ru$v) - cl$x); dom <- abs(diff(unlist(cl$domain[c("left", "right")])))
    i <- which.min(d)
    selected(if (length(i) && d[i] < 0.015 * max(dom, 1e-9)) ru$row[i] else NULL)
  })
  output$rough_table <- renderTable(roughness_summary(rough_ref(), rough_user(), input$rough_max %||% NA_real_), digits = 3, na = "")
  output$rough_msg <- renderUI({
    if (identical(input$mode, "ratios") && (isTRUE(input$use_example) || !is.null(input$file)))
      return(div(class = "status-warn", "Pre-computed ratios carry no roughness: only the reference data are shown."))
    u <- user_all()
    if (is.null(u) || isTRUE(identical(input$mode, "ratios"))) return(NULL)
    rc <- rough_col()
    msgs <- list()
    re <- ref_cfg()$rough_els
    if (!lambda_on() && length(setdiff(ROUGH_ELEMENTS, re)))
      msgs <- c(msgs, list(div(class = "small-note", sprintf("Roughness without %s (missing in most of your samples); the reference curves use the same elements.",
                                                            paste(setdiff(ROUGH_ELEMENTS, re), collapse = ", ")))))
    if (!rc %in% names(u) || !any(is.finite(u[[rc]])))
      return(tagList(msgs, div(class = "status-warn", "No roughness could be calculated for your data (too few of Pr, Nd, Sm, Gd, Tb, Dy, Ho, Er, Tm, Yb, Lu measured; in λ space at least 10 usable elements).")))
    n0 <- sum(!is.finite(u[[rc]]))
    tagList(msgs, if (n0) div(class = "status-warn", sprintf("%d sample(s) without roughness value (elements missing) are not shown%s.", n0,
                                                           if (identical(input$rough_gap, "skip") && !lambda_on()) "; choose 'Interpolate within each sample' under 3 · Filter & screening to include them" else "")))
  })

  # ---- spectra tab -----------------------------------------------------------------------------
  spec_ref_short <- reactive(sub(" - .*$", "", norm_label(cfg())))
  spec_norm2 <- reactive(if (identical(input$spec_norm2, "(none)") || is.null(input$spec_norm2)) NULL else input$spec_norm2)

  spec_all <- reactive({              # all rows of the upload, normalised
    p <- prepped(); req(is.null(p$error), !is.null(p$conc))
    ree_spectra(p$conc, p$data$basis, cfg(), spec_norm2())
  })
  spec_values <- reactive({ sp <- spec_all(); if (is.null(sp$n2)) sp$n else sp$n2 })
  spec_keep <- reactive(!(plot_status() %in% c("hidden (group)", "hidden (filter)", "excluded (roughness)", "excluded (too few REE)")))

  spec_long <- reactive({
    p <- prepped(); u <- user_all(); m <- spec_values(); keep <- spec_keep()
    cv <- colour_values(input$spec_color)
    meta <- data.frame(sid = u$row, row = u$row, sample = u$sample, group = u$group, stringsAsFactors = FALSE)
    if (!is.null(cv)) meta$.col <- cv$v
    spectra_long(m[keep, , drop = FALSE], meta[keep, , drop = FALSE], radii)
  })
  spec_opts <- reactive({
    cv <- colour_values(input$spec_color)
    ref <- spec_ref_short(); n2 <- spec_norm2()
    ylab <- if (is.null(n2)) sprintf("REE / %s", ref) else sprintf("(REE / %s) / (%s / %s)", ref, n2, ref)
    list(x = input$spec_x %||% "element", log = isTRUE(input$spec_log), show_y = isTRUE(input$spec_y),
         connect = isTRUE(input$spec_connect), points = isTRUE(input$spec_points),
         legend = isTRUE(input$spec_legend), line_size = input$spec_lw %||% 0.5, ylab = ylab,
         colour_label = if (is.null(cv)) NULL else cv$label, group_levels = all_groups(),
         colour_log = isTRUE(input$spec_col_log), selected = selected(), zoom = spec_zoom())
  })
  spec_fig <- reactive(plot_spectra(spec_long(), spec_opts()))
  output$spec_plot <- renderPlot({
    p <- tryCatch(prepped(), error = function(e) NULL)
    validate(need(!is.null(p) && is.null(p$error) && !is.null(p$conc),
                  if (identical(input$mode, "ratios")) "The spectra need REE concentrations, not pre-computed ratios." else
                    "Load REE concentrations to see their patterns."))
    suppressWarnings(spec_fig())
  }, res = 110)
  observeEvent(input$spec_click, {
    sid <- tryCatch(nearest_spectrum(spec_long(), input$spec_click, spec_opts()), error = function(e) NULL)
    selected(sid)
  })
  observeEvent(input$spec_brush, {
    b <- input$spec_brush; req(b)
    if (abs(b$xmax - b$xmin) > 0 && abs(b$ymax - b$ymin) > 0)
      spec_zoom(list(xlim = sort(c(b$xmin, b$xmax)), ylim = sort(c(b$ymin, b$ymax))))
  })
  observeEvent(input$spec_dblclick, spec_zoom(NULL))
  observeEvent(input$spec_zoom_reset, spec_zoom(NULL))
  observeEvent(list(input$spec_x, input$spec_log, input$spec_norm2, input$spec_y), spec_zoom(NULL), ignoreInit = TRUE)
  output$spec_msg <- renderUI({
    p <- tryCatch(prepped(), error = function(e) NULL)
    if (is.null(p) || !is.null(p$error) || is.null(p$conc)) return(NULL)
    msgs <- character()
    if (isTRUE(input$spec_y) && !is.finite(norm_y(cfg())))
      msgs <- c(msgs, "The chosen reference has no Y value: Y is not shown.")
    else if (isTRUE(input$spec_y) && !any(p$meas[, "Y"]))
      msgs <- c(msgs, "No Y column found in the file (a column named Y, Y_ppm, ...).")
    lapply(msgs, function(m) div(class = "status-warn", m))
  })

  spec_wide <- reactive({             # normalised REE of every row of the upload
    p <- prepped(); u <- user_all(); sp <- spec_all(); n2 <- spec_norm2()
    out <- data.frame(row = u$row, sample = u$sample, group = u$group, plot_status = plot_status(), basis = u$basis,
                      normalisation = norm_label(cfg()), secondary_normalisation = if (is.null(n2)) "none" else n2,
                      stringsAsFactors = FALSE)
    cols <- if (any(is.finite(sp$n[, "Y"]))) SPEC_ELEMENTS else REE
    nn <- signif(sp$n[, cols, drop = FALSE], 5); colnames(nn) <- paste0("norm_", cols)
    out <- cbind(out, nn)
    if (!is.null(sp$n2)) { n2m <- signif(sp$n2[, cols, drop = FALSE], 5); colnames(n2m) <- paste0("norm2_", cols); out <- cbind(out, n2m) }
    out
  })

  # ---- selected sample (right-hand panel) -----------------------------------------------------------
  output$detail <- renderUI({
    s <- selected(); u <- user_all()
    if (is.null(s) || is.null(u) || !s %in% u$row) {
      return(div(class = "card",
        div(class = "card-head", div(class = "lbl", "Selected sample"), div(class = "nm", "–")),
        div(class = "card-body", div(class = "small-note",
            "Click a sample in the cross-plot, a line in the spectra or a tick in the data-quality plot. ",
            "Its values appear here, and it stays highlighted in all three plots."))))
    }
    tb <- computed(); r <- tb[tb$row == s, , drop = FALSE]
    p <- prepped(); i <- which(u$row == s)
    fmt <- function(v) if (is.numeric(v)) format(signif(v, 4), trim = TRUE, scientific = abs(v) < 1e-3 & v != 0) else as.character(v)
    kv <- function(nms) {
      nms <- intersect(nms, names(r)); nms <- nms[vapply(nms, function(n) !is.na(r[[n]]) && nzchar(as.character(r[[n]])), logical(1))]
      if (!length(nms)) return(NULL)
      tags$table(class = "kv", lapply(nms, function(n) tags$tr(tags$td(n), tags$td(fmt(r[[n]])))))
    }
    core <- c("HREE/LREE", "MREE/MREE*", "Ce/Ce*", "La/La*", "Eu/Eu*", "Gd/Gd*", "Gd_anthropogenic (input units)", "REE_roughness",
              "lambda_rough", "lambda1", "lambda2", "sum_REE_measured (input units)", "n_REE_measured", "n_estimated", "basis",
              "non-numeric REE entries (set to missing)")
    extra_sel <- setdiff(intersect(c("file", input$id_extra), names(r)), c("row", "sample", "group"))
    conc <- if (!is.null(p$conc)) p$conc[i, intersect(c(REE, "Y"), names(p$conc)), drop = FALSE] else NULL
    st <- r$plot_status
    gcol <- group_colours()$col[[as.character(r$group)]] %||% "#c8c8c8"
    plotted <- u$row[plot_status() == "plotted"]; k <- match(s, plotted)
    div(class = "card",
      div(class = "card-head", div(class = "lbl", "Selected sample"), div(class = "nm", r$sample)),
      div(class = "card-body",
        div(tags$span(class = "grp-dot", style = sprintf("background:%s", gcol)), tags$b(r$group),
            tags$span(class = "small-note", sprintf(" · row %d", r$row))),
        if (!identical(st, "plotted")) div(class = "status-warn", st),
        tags$h6("Computed"), kv(core),
        if (length(extra_sel)) tagList(tags$h6("Further columns"), kv(extra_sel)),
        if (!is.null(conc)) tagList(tags$h6(sprintf("Concentrations (%s basis, input units)", r$basis %||% "")),
          div(class = "ree-grid", lapply(names(conc), function(el) {
            v <- conc[[el]]; if (!is.finite(v)) return(NULL)
            div(tags$b(el), format(signif(v, 3), trim = TRUE))
          }))),
        checkboxInput("detail_all", "All columns of the file", isolate(input$detail_all) %||% FALSE),
        if (isTRUE(input$detail_all) && !is.null(p$extra) && ncol(p$extra)) {
          ex <- p$extra[i, , drop = FALSE]
          tags$table(class = "kv", lapply(names(ex), function(n) if (!is.na(ex[[n]]) && nzchar(as.character(ex[[n]])))
            tags$tr(tags$td(n), tags$td(as.character(ex[[n]])))))
        },
        div(class = "sel-nav",
          actionButton("sel_prev", "◀", class = "btn-default", title = "Previous plotted sample"),
          actionButton("sel_next", "▶", class = "btn-default", title = "Next plotted sample"),
          actionButton("sel_clear", "Clear", class = "btn-default"),
          if (!is.na(k)) tags$span(class = "small-note", style = "align-self:center;", sprintf("%d / %d", k, length(plotted))))))
  })
  step_sel <- function(d) {
    u <- user_all(); req(u)
    plotted <- u$row[plot_status() == "plotted"]; if (!length(plotted)) return()
    k <- if (is.null(selected())) NA_integer_ else match(selected(), plotted)
    selected(plotted[if (is.na(k)) 1 else ((k - 1 + d) %% length(plotted)) + 1])
  }
  observeEvent(input$sel_prev, step_sel(-1))
  observeEvent(input$sel_next, step_sel(1))
  observeEvent(input$sel_clear, selected(NULL))

  # ---- downloads (sent to the browser and saved there through a Blob link) ------------------------------
  writers <- list(
    pdf      = function(f) save_figure(f, fig(), export_legend(), "pdf", width = 9, height = 6.6),
    png      = function(f) save_figure(f, fig(), export_legend(), "png", width = 9, height = 6.6, res = 300),
    csv      = function(f) utils::write.csv(computed(), f, row.names = FALSE),
    arr      = function(f) utils::write.csv(arrays_fields(), f, row.names = FALSE, na = ""),
    spec_csv = function(f) utils::write.csv(spec_wide(), f, row.names = FALSE, na = ""),
    spec_pdf = function(f) save_figure(f, suppressWarnings(spec_fig()), NULL, "pdf", width = 9, height = 6),
    spec_png = function(f) save_figure(f, suppressWarnings(spec_fig()), NULL, "png", width = 9, height = 6, res = 300),
    rough_pdf = function(f) save_figure(f, suppressWarnings(rough_fig()), NULL, "pdf", width = 9, height = 5.5))
  send_file <- function(name, mime, key) {
    f <- tempfile(fileext = paste0(".", tools::file_ext(name)))
    ok <- tryCatch({ suppressWarnings(writers[[key]](f)); file.exists(f) && file.size(f) > 0 },
                   error = function(e) { showNotification(paste("Download failed:", conditionMessage(e)), type = "error"); FALSE })
    if (!ok) return(invisible(FALSE))
    session$sendCustomMessage("ree-download", list(name = name, mime = mime,
                                                   data = jsonlite::base64_enc(readBin(f, "raw", file.size(f)))))
    unlink(f)
    invisible(TRUE)
  }
  observeEvent(input$dl_pdf, send_file("ree_crossplot.pdf", "application/pdf", "pdf"))
  observeEvent(input$dl_png, send_file("ree_crossplot.png", "image/png", "png"))
  observeEvent(input$dl_csv, send_file("ree_results.csv", "text/csv", "csv"))
  observeEvent(input$dl_arr, send_file("ree_arrays_and_fields.csv", "text/csv", "arr"))
  observeEvent(input$dl_spec_csv, send_file("ree_normalised.csv", "text/csv", "spec_csv"))
  observeEvent(input$dl_spec_pdf, send_file("ree_spectra.pdf", "application/pdf", "spec_pdf"))
  observeEvent(input$dl_spec_png, send_file("ree_spectra.png", "image/png", "spec_png"))
  observeEvent(input$dl_rough_pdf, send_file("ree_roughness.pdf", "application/pdf", "rough_pdf"))
}

shinyApp(ui, server)
