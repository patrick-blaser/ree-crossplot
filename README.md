# REE analysis tool

An interactive R Shiny tool for the analysis of rare earth element (REE) concentration patterns, aimed in particular at seawater and authigenic samples. It places your data on the MREE/MREE\* (mid-REE enrichment) vs HREE/LREE (heavy-REE enrichment) cross-plot (Martin et al., 2010; arrays added by Du et al., 2016; reference fields added by Blaser et al., 2020, Fig. 3), together with

- the marine **authigenic array** (seawater to Fe-Mn nodule mixing),
- the **detrital array** (MORB, Greenland Archaean crust and Canadian Precambrian shield mixing),
- kernel-density **fields** of published foraminifera, pore water and seawater data (including GEOTRACES IDP2025 seawater, split at 200 m).

It also plots the normalised REE spectra, screens the quality of the data (REE roughness), estimates anthropogenic gadolinium, and returns all calculated values. The app runs entirely in the browser (Shinylive / WebAssembly), so uploaded data never leave your computer.

**Use it online:** [patrick-blaser.github.io/Other/REE-crossplot](https://patrick-blaser.github.io/Other/REE-crossplot)

## How to cite

The MREE/MREE\* vs HREE/LREE diagram was introduced by Martin et al. (2010); Du et al. (2016) added the authigenic and detrital arrays, and Blaser et al. (2020) the reference fields of foraminifera, pore water and seawater. **Whoever uses this tool or its figures should cite Blaser et al. (2020)**; citing Martin et al. (2010) and Du et al. (2016) as well is optional but appreciated. The lambda option follows O'Neill (2016) and Anenburg and Williams (2022); see also the original web app [BLambdaR](https://lambdar.rses.anu.edu.au/blambdar/).

## Using the app

The window has three columns: the options on the left, the plots in the middle and the selected sample on the right (on narrow screens they are stacked). The sidebar has seven collapsible sections.

1. **Your data**: upload a CSV/TSV, an Excel sheet (XLS/XLSX; choose the sheet if there are several) or a PANGAEA `.tab` file (or tick *Use example data*; uploading a file unticks it). Several files can be selected at once (e.g. sediment and water-column data): their REE columns are aligned by element, a column `file` is added and used as the default group, and the unit basis is read per file (each can be set by hand). Then choose concentrations or ratios, the unit basis (mass or molar; a column named `basis` or `unit` with mass/molar or units such as ppm, mg/kg or pmol/kg sets it per row, otherwise units in the column names are used), the sample-ID column and further columns to carry into the results. Instrument exports with several header rows (e.g. `139 La [ He ]` over `Conc. [ ppb ]` and `Conc. RSD`, run-prefixed isotopes such as `1:146Nd`, a row of masses under the element names) are read directly: the header block and the first data row are found automatically, and each column is named from all its header rows. Under *Column mapping* the app suggests one column per element (concentrations before RSD, SD or count columns; usual isotopes such as 146Nd or 153Eu first), and every suggestion can be changed. Qualifiers after the symbol (`La diss [pmol/kg]`, `Nd dissolved`, `Dy total`) and d/p/t prefixes (`dNd`) are recognised, while sums such as `LREE diss` and columns such as `Ce anomaly` are not taken for elements. A numeric group column (e.g. `DOE [day]`, depth or age) is shown as a continuous colour scale for the symbol fill and the spectra instead of separate groups; untick the box below the group column to use its values as categories (then one legend shows each group symbol filled with the colour of its value). Entries that are not numbers (e.g. `<0.001`, `n.d.`) are treated as missing and listed per sample in the results table. For PANGAEA files the metadata header is skipped and the dataset citation and DOI are shown and written into the results table; columns such as `Ce/Ce*` or `La/Yb` are not mistaken for the elements.
2. **Shape · fill · line**: the main look of your data in one place. *Shape* by a group column (symbol size, optional density field per group); *Fill* by the groups or by any calculated value (ratios, anomalies, roughness, ΣREE, number of measured REE, λ), single REE concentration or numeric column (e.g. age, depth), on a linear or log scale; *Line*: connect samples as **profiles** (e.g. a depth transect or a core) in the order of a variable, one line per shape group, coloured by that variable. A fill that is constant within each shape group (e.g. a numeric group column used as categories) shares the shape legend instead of adding a colour bar.
3. **Filter & screening**: filter by any number of columns (e.g. site *and* sample type; a sample must pass all filters). Columns with up to 15 values show tick boxes; longer ones a list in which you pick the values to keep (nothing picked = all), the shape groups shown, an optional roughness limit and how elements missing for the roughness are handled (left out, or interpolated within each sample), a minimum number of measured REE and required elements. Filters and screening apply to your data only.
4. **Normalisation & ratios**: normalising reference (PAAS Pourmand et al. 2012 by default; PAAS McLennan 1989, NASC, EUS Bau et al. 2018, CI chondrites after Pourmand 2012 or O'Neill 2016, or your own one-row reference file), LREE definition (La-Pr-Nd or Pr-Nd-Sm) gap method (interpolate, group mean, none) and the Ce/Ce\* definition.
5. **Plot**: λ space (experimental), log10 axes (both axes together), coverage and smoothness of the reference fields. The plot window is set by zooming in the plot (see below).
6. **Reference layers**: density fields, reference points, the reference types shown, arrays, end-member labels, and the individual reference datasets.
7. **Anthropogenic Gd**: use or ignore measured Gd, the method for natural Gd (Bau and Dulski 1996, its geometric version, Sm²/Nd, Tb²/Dy, or BLambdaR, experimental) and the natural Gd/Gd\* baseline.

Options that have no effect in λ space are greyed out and annotated while λ space is ticked.

The plots fill the browser window and can be resized by dragging their lower edge (↺ resets the size). **Drag a rectangle to zoom** into the cross-plot or the spectra; double-click (or *Reset zoom*) zooms out, and *Fit my data* zooms to your plotted samples. The names of the reference fields and arrays are given in a legend below the cross-plot instead of inside it: **click an entry to hide or show the layer** (the same works for your groups, and the *Legend in plot* chip switches the legend of your data inside the plot). Exported figures carry this legend below the plot.

**Selecting a sample**: click a sample in the cross-plot, a line in the spectra or a tick in the data-quality plot. It stays highlighted in all three plots (ring and name, line drawn on top, marker on the roughness axis), and its calculated values, the further columns chosen under *Your data*, its concentrations and optionally all columns of the file are shown on the right; ◀ ▶ step through the plotted samples.

The **Spectra** tab plots the REE patterns of your data (normalised to the chosen reference, optionally to one element; element or ionic-radius axis after Shannon, 1976; Y optional), with the same samples and group colours as the cross-plot, or coloured by any of the variables above.

The **Data quality** tab shows the distribution of the roughness values (density curves) of your data, one curve per group, against the reference data (foraminifera, pore water, seawater compilations, GEOTRACES shallow and deep), with the roughness limit as a vertical line and a table of medians, 90th percentiles and the share of samples above the limit. In λ space it shows the λ roughness.

Downloads: figure (PDF, PNG), results table (CSV), arrays and fields in the current configuration (CSV), spectra (PDF, PNG), the normalised REE (CSV) and the roughness plot (PDF). The files are created in the browser session and saved through a Blob link, which works in Chrome, Edge, Firefox and Safari, also when the tool is embedded in a web page. The results table lists every row of the upload in the original order; the column `row` is the row number in your file (header not counted) and identifies a sample uniquely. The calculation settings (including the elements used for the roughness) are written into the table.

## Methods in brief

| Quantity | Definition (shale-normalised values) |
|---|---|
| HREE/LREE | (Tm + Yb + Lu) / LREE, with LREE = La + Pr + Nd (default) or Pr + Nd + Sm |
| MREE/MREE\* | (Gd + Tb + Dy) / ((HREE + LREE) / 2) |
| Anomalies (table only) | geometric, after Barrat and Bayon (2024): Ce/Ce\* = Ce·Nd / Pr² (arithmetic 2 Ce / (La + Pr) and Ce / sqrt(La Pr) selectable), La/La\* = La·Nd² / Pr³, Eu/Eu\* = Eu / sqrt(Sm·Gd) |
| Gd/Gd\* | Gd / Gd\*, with Gd\* = 0.33 Sm + 0.67 Tb (Bau and Dulski, 1996) by default; alternatives Sm^(1/3) Tb^(2/3), Sm²/Nd, Tb²/Dy (Barrat and Bayon, 2024) or BLambdaR |
| Anthropogenic Gd | Gd · max(0, 1 − baseline / (Gd/Gd\*)), in the input units |
| ΣREE | sum of the measured REE (La–Lu), in the input units (colour option and table) |
| REE roughness | square root of the summed squared deviations of Nd, Tb, Dy, Ho, Er, Tm and Yb from the mean of their neighbours (chains Pr-Nd-Sm and Gd-Lu); a measure of the visible jaggedness of poor-quality patterns (contamination, counting statistics, interferences); unpublished screening measure. Elements missing in most samples are left out for all samples and the reference data (neighbours then skip them, weighted by distance in the chain, and the sum is scaled by 7 / number of terms), or missing elements are interpolated within each sample |
| λ space | −λ1 and −λ2 from a base-R port of BLambdaR (Anenburg and Williams, 2022; O'Neill, 2016 radii); computed only when ticked |

**Units.** Mass data are normalised to mass-based standards, molar data (pmol/kg) to the standard divided by atomic mass. Mixing the two biases HREE/LREE by about 18%.

**Gaps.** Missing Pr, Tb, Ho, Er, Tm, Lu are placed on the log-linear line through their neighbours as a function of atomic number (Pm omitted, Barrat and Bayon, 2024), or replaced by group means, or left empty.

**Arrays and fields.** Arrays are linear mixtures in normalised space, recomputed for the chosen standard and LREE definition. Fields are 2-D kernel density estimates (`MASS::kde2d`) enclosing the chosen share of the data. Reference layers always use measured Gd and interpolated gaps; only the standard and LREE definition follow your choice.

To reproduce Fig. 3 of Blaser et al. (2020), choose PAAS McLennan (1989) and untick the GEOTRACES datasets.

## Verification

`tests/run_tests.R` covers the core calculations, lambda module, arrays, fields and file reading (including a PANGAEA `.tab` file and synthetic instrument exports in `tests/data/`); `tests/test_app.R` exercises the Shiny server logic. From the repository root:

```sh
export LC_ALL=C.UTF-8
Rscript tests/run_tests.R
Rscript tests/test_app.R
Rscript tests/render_check.R figure.png   # args: out.png [norm] [lree] [space] [log] [example]
```

## Run locally

```r
install.packages(c("shiny", "ggplot2", "MASS"))
shiny::runApp("app")
```

## Deployment

The app is published with GitHub Pages: each push to the repository runs the workflow `.github/workflows/deploy.yml`, which runs the tests, exports the app with `shinylive::export("app", "_site")` and publishes it at [patrick-blaser.github.io/ree-crossplot](https://patrick-blaser.github.io/ree-crossplot/) (*Settings > Pages > Source*: **GitHub Actions**; progress in the *Actions* tab, or start it by hand with *Run workflow*). The tool is presented, with a short introduction and the citation request, at [patrick-blaser.github.io/Other/REE-crossplot](https://patrick-blaser.github.io/Other/REE-crossplot).

## R functions

`functions/REE_functions.R` contains the calculations of the app as stand-alone R functions with the same options and defaults, for scripted and reproducible work outside the app:

- `REE_ratios()`: HREE/LREE, MREE/MREE\*, Ce/Ce\*, La/La\*, Eu/Eu\*, Gd/Gd\*, anthropogenic Gd, REE roughness (arguments `rough_els`, `rough_gap` as in the app), ΣREE and the screening flags;
- `REE_lambda()`: λ0–λ4 and τ1–τ4 (BLambdaR port) with λ roughness;
- `REE_spectrum()`: normalised REE patterns as a table and a ggplot2 figure;
- `REE_read()`: reads CSV, TSV, Excel and PANGAEA `.tab` files exactly as the app does (multi-row headers, metadata header skipped, dataset citation kept) and stores the suggested column per element in `attr(x, "ree_mapping")`, which the other functions use; override it with their `cols` argument.

```r
source("functions/REE_functions.R")
res <- REE_ratios(mydata, basis = "molar", norm = "EUS_Bau2018", rough_max = 0.3)
lam <- REE_lambda(mydata, basis = "molar")
sp  <- REE_spectrum(mydata, basis = "molar", colour = "depth", keep = res$screen == "ok")
```

Only base R is needed (ggplot2 for `REE_spectrum()`). See `functions/examples.R` for more examples, including the MREE/MREE\* vs HREE/LREE cross-plot and the roughness distribution. `functions/test_functions.R` checks that the functions reproduce the app's results for 400 random option combinations on three data sets, the λ parameters, the spectra and a PANGAEA file.

## Rebuilding the reference data

`Rscript data-raw/build_data.R` rebuilds `app/data/` from the compilation files and the GEOTRACES subset in `data-raw/` (GEOTRACES: quality flag "no problem reported", La and depth present; 118 rows duplicating compilation seawater removed).

## Limitations

- The fields are recomputed on each change and feel somewhat slower in the browser (WebAssembly) than in a local R session.
- The lambda space, λ roughness (default limit 0.03), REE roughness and the BLambdaR Gd option are experimental.
- Upload size follows the Shiny default (5 MB); select the REE columns before uploading large files.
- Y of the shale standards (spectra tab only) is taken from the author's REE_spectrum() function and not independently verified; molar data are taken as pmol/kg on the spectra tab.
- The plot is a diagnostic, not a source apportionment.

## Licence and data

Code: MIT, see `LICENSE`. The GEOTRACES IDP2025 subset in `data-raw/` and `app/data/` is redistributed under the Creative Commons Attribution 4.0 licence of the IDP2025 ([Fair Use Agreement](https://www.geotraces.org/idp-fair-use-document/)); please cite it as given in the references. The other reference data are compiled from the publications listed below. The test file `tests/data/MSM96_So268_REE.tab` is a PANGAEA dataset (Paul, 2025; CC-BY 4.0).

## References

- Abbott, A.N., Haley, B.A., McManus, J., Reimers, C.E., 2015. The sedimentary flux of dissolved rare earth elements to the ocean. Geochim. Cosmochim. Acta 154, 186–200. https://doi.org/10.1016/j.gca.2015.01.010
- Anenburg, M., Williams, M.J., 2022. Quantifying the tetrad effect, shape components, and Ce–Eu–Gd anomalies in rare earth element patterns. Math. Geosci. 54, 47–70. https://doi.org/10.1007/s11004-021-09959-5
- Barrat, J.-A., Bayon, G., Tripier, R., Rouget, M.-L., Ben Salem, D., 2026. Anthropogenic gadolinium contamination in tap water across the Paris megacity: Rare earth elements trace sources and mixing. Environ. Pollut. 405, 128606. https://doi.org/10.1016/j.envpol.2026.128606
- Barrat, J.-A., Bayon, G., 2024. Practical guidelines for representing and interpreting rare earth abundances in environmental and biological studies. Chemosphere 352, 141487. https://doi.org/10.1016/j.chemosphere.2024.141487
- Bau, M., Dulski, P., 1996. Anthropogenic origin of positive gadolinium anomalies in river waters. Earth Planet. Sci. Lett. 143, 245–255. https://doi.org/10.1016/S0012-821X(96)00127-6
- Bau, M., Schmidt, K., Koschinsky, A., Hein, J., Kuhn, T., Usui, A., 2014. Discriminating between different genetic types of marine ferro-manganese crusts and nodules based on rare earth elements and yttrium. Chem. Geol. 381, 1–9. https://doi.org/10.1016/j.chemgeo.2014.05.004
- Bau, M., Schmidt, K., Pack, A., Bendel, V., Kraemer, D., 2018. The European Shale: An improved data set for normalisation of rare earth element and yttrium concentrations in environmental and biological samples from Europe. Appl. Geochem. 90, 142–149. https://doi.org/10.1016/j.apgeochem.2018.01.008
- Blaser, P., Gutjahr, M., Pöppelmeier, F., Frank, M., Kaboth-Bahr, S., Lippold, J., 2020. Labrador Sea bottom water provenance and REE exchange during the past 35,000 years. Earth Planet. Sci. Lett. 542, 116299. https://doi.org/10.1016/j.epsl.2020.116299
- Crocket, K.C., Hill, E., Abell, R.E., Johnson, C., Gary, S.F., Brand, T., Hathorne, E.C., 2018. Rare Earth Element Distribution in the NE Atlantic: Evidence for Benthic Sources, Longevity of the Seawater Signal, and Biogeochemical Cycling. Front. Mar. Sci. 5, 147. https://doi.org/10.3389/fmars.2018.00147
- Du, J., Haley, B.A., Mix, A.C., 2016. Neodymium isotopes in authigenic phases, bottom waters and detrital sediments in the Gulf of Alaska and their implications for paleo-circulation reconstruction. Geochim. Cosmochim. Acta 193, 14–35. https://doi.org/10.1016/j.gca.2016.08.005
- Filippova, A., Frank, M., Kienast, M., Rickli, J., Hathorne, E., Yashayaev, I.M., Pahnke, K., 2017. Water mass circulation and weathering inputs in the Labrador Sea based on coupled Hf–Nd isotope compositions and rare earth element distributions. Geochim. Cosmochim. Acta 199, 164–184. https://doi.org/10.1016/j.gca.2016.11.024
- Gale, A., Dalton, C.A., Langmuir, C.H., Su, Y., Schilling, J.-G., 2013. The mean composition of ocean ridge basalts. Geochem. Geophys. Geosyst. 14, 489–518. https://doi.org/10.1029/2012GC004334
- GEOTRACES Intermediate Data Product Group, 2025. The GEOTRACES Intermediate Data Product 2025 (IDP2025). NERC EDS British Oceanographic Data Centre NOC. https://doi.org/10.5285/42c92148-8d03-8be6-e063-7086abc09f0c
- Hathorne, E.C., Stichel, T., Brück, B., Frank, M., 2015. Rare earth element distribution in the Atlantic sector of the Southern Ocean: The balance between particle scavenging and vertical supply. Mar. Chem. 177, 157–171. https://doi.org/10.1016/j.marchem.2015.03.011
- Kulaksız, S., Bau, M., 2007. Contrasting behaviour of anthropogenic gadolinium and natural rare earth elements in estuaries and the gadolinium input into the North Sea. Earth Planet. Sci. Lett. 260, 361–371. https://doi.org/10.1016/j.epsl.2007.06.016
- Martin, E.E., Blair, S.W., Kamenov, G.D., Scher, H.D., Bourbon, E., Basak, C., Newkirk, D.N., 2010. Extraction of Nd isotopes from bulk deep sea sediments for paleoceanographic studies on Cenozoic time scales. Chem. Geol. 269, 414–431. https://doi.org/10.1016/j.chemgeo.2009.10.016
- McLennan, S.M., 1989. Chapter 7. Rare earth elements in sedimentary rocks: influence of provenance and sedimentary processes, in: Geochemistry and Mineralogy of Rare Earth Elements. De Gruyter, Berlin, Boston. https://doi.org/10.1515/9781501509032-010
- Nance, W.B., Taylor, S.R., 1976. Rare earth element patterns and crustal evolution—I. Australian post-Archean sedimentary rocks. Geochim. Cosmochim. Acta 40, 1539–1551.
- O'Neill, H.St.C., 2016. The smoothness and shapes of chondrite-normalized rare earth element patterns in basalts. J. Petrol. 57, 1463–1508. https://doi.org/10.1093/petrology/egw047
- Osborne, A.H., Hathorne, E.C., Schijf, J., Plancherel, Y., Böning, P., Frank, M., 2017. The potential of sedimentary foraminiferal rare earth element patterns to trace water masses in the past. Geochem. Geophys. Geosyst. 18, 1550–1568. https://doi.org/10.1002/2016GC006782
- Palmer, M.R., 1985. Rare earth elements in foraminifera tests. Earth Planet. Sci. Lett. 73, 285–298. https://doi.org/10.1016/0012-821X(85)90077-9
- Paul, S.A.L., 2025. Rare earth element and yttrium concentrations in leach fractions of sediment cores from the Atlantic (MSM96) and Pacific (SO268) [dataset]. PANGAEA. https://doi.org/10.1594/PANGAEA.982625
- Pourmand, A., Dauphas, N., Ireland, T.J., 2012. A novel extraction chromatography and MC-ICP-MS technique for rapid analysis of REE, Sc and Y: Revising CI-chondrite and Post-Archean Australian Shale (PAAS) abundances. Chem. Geol. 291, 38–54. https://doi.org/10.1016/j.chemgeo.2011.08.011
- Shannon, R.D., 1976. Revised effective ionic radii and systematic studies of interatomic distances in halides and chalcogenides. Acta Crystallogr. A 32, 751–767. https://doi.org/10.1107/S0567739476001551
- Shaw, D.M., Cramer, J.J., Higgins, M.D., Truscott, M.G., 1986. Composition of the Canadian Precambrian shield and the continental crust of the earth. Geol. Soc. Lond. Spec. Publ. 24, 275–282. https://doi.org/10.1144/GSL.SP.1986.024.01.24
- Taylor, S.R., McLennan, S.M., 1985. The Continental Crust: Its Composition and Evolution. Blackwell, Oxford.
- Wedepohl, K.H., Heinrichs, H., Bridgwater, D., 1991. Chemical characteristics and genesis of the quartz-feldspathic rocks in the Archean crust of Greenland. Contrib. Mineral. Petrol. 107, 163–179. https://doi.org/10.1007/BF00310705
- Zheng, X.-Y., Plancherel, Y., Saito, M.A., Scott, P.M., Henderson, G.M., 2016. Rare earth elements (REEs) in the tropical South Atlantic and quantitative deconvolution of their non-conservative behavior. Geochim. Cosmochim. Acta 177, 217–237. https://doi.org/10.1016/j.gca.2016.01.018
