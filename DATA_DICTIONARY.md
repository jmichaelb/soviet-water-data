# Data dictionary (Soviet review subset of h2o_db)

Every public file and column, with units and the closed vocabularies. `h2o_db.check()` enforces the vocabularies marked
*(checked)*. Layers: **layer 1** = the source as printed (or as distributed), converted to SI with temperatures on ITS-90;
**layer 2** = documented corrections (`policy/adjustments.csv`); the **fit profile** (`policy/measurement_policy.csv`) holds
the choices of one fit and is not a property of the data.

## Identifiers
| id | form | example |
|---|---|---|
| `PaperID` | first author(s) + year (+ letter) | `SanchezValle2013` |
| `dataset_id` | `PaperID:property` (or a named subset) | `SanchezValle2013:w` |
| `meas_id` | `dataset_id#nnnnn`, never reused | `SanchezValle2013:w#00001` |
| `doc_id` | a document that prints values: `PaperID`, or `PaperID:SM` (supplement), `WP2002:DataFiles`, `Sato1991:DB`, ... | `Knudson2012:SM` |

## measurements.csv — one row per measurement, layer 1
| column | unit | meaning |
|---|---|---|
| meas_id, dataset_id, PaperID | | identifiers |
| property | | what `value` is (codes below) |
| T_K | K (ITS-90) | temperature of the state; for `dh` the inlet (state 1) |
| P_MPa | MPa | pressure of the state; for `dh` the inlet |
| rho_kgm3 | kg/m³ | density where the source gives it as the state variable (isochoric data, shock states); for property `rho` it repeats `value` |
| value | `unit` | the measured (or derived/computed, see `derived`) quantity |
| unit | | SI unit of `value` |
| sigma | `unit` | the source's stated uncertainty of `value` (standard uncertainty where the source says so; otherwise as stated, kind in `u_note`); blank = none stated |
| sigma_rel | 1 | the stated uncertainty as a fraction, where the source gives it relative and no absolute value is stored |
| T2_K, P2_MPa | K, MPa | outlet (state 2) of a step measurement (`dh`, `dt`, `jt`) |
| T_step_K, P_step_MPa | K, MPa | printed heating or pressure step of a flow-calorimeter or interval measurement (the value is a mean over the step) |
| P_scale | | pressure gauge or scale as described by the source (free text) |
frequency_Hz | Hz | measurement frequency of sound-speed data (for dispersion); blank = not stated per row (the range, if stated, is in methods.freq_Hz_min/max); for the Brillouin sets a fit treats the per-row probe frequency 2 n w sin(θ/2)/λ0 with IAPWS-95 ρ
phase_state | phase description (vocabulary below): per row for single-phase liquid states, per dataset otherwise
| derived | 0/1 | 1 = not a direct measurement (smoothed, computed by the authors or a compiler, extrapolated) |
| duplicate_of | | the same measurement printed again (a republication or reprint): the meas_id of the row that is fitted; such rows are `held:duplicate` *(checked)* |
| obs_model | | how a model must evaluate the row when not a plain state point: `hugoniot` (principal Hugoniot state from the initial state in shock_states.csv; Rankine-Hugoniot), `hugoniot_precompressed`, `reshock` (second shock from the principal state), `fluid_inclusion` (sound speed in a fluid inclusion; the state is the inclusion density of series_id FI<rho>, corrected for the cavity with the model pressure), `isochore_difference` (entropy differences between consecutive temperatures on an isochore); `two_phase` (lever rule), `smoothed`, `computed`; `point` (the row is fitted as a point although its method is a step; the justification is in u_note); `step_T_sat` (an increment between two temperatures along the saturation line: `dalpha`); blank = the default of the row's method (methods.csv obs_model: `point`, `step_T_isobaric`, `step_T_isochoric`, `step_P_isothermal`, `step_P_isenthalpic`, `ref_difference`, `ratio`, `smoothed`, `computed`) |
| series_id | | run or block the row belongs to (targets of nuisance terms), e.g. `Vukalovich1963:H|T7-I` |
T_scale_as_stored | scale of `T_K`: `ITS-90 (converted from the print)` = converted here from the paper's scale (NIST T90-convert; Harvey, Int. J. Thermophys. 47, 175 (2026)); `ITS-90 (compiler)` = as converted by the compiler of the copy held; `ITS-90` / `ITS-90 (2006)` = printed on ITS-90 (sources from the 1990s on that name no scale are ITS-90 by convention); `n/a (calculation)` = computed state, no temperature scale; blank = no temperature (shock states without T)
| conversion | | every arithmetic step from the printed numbers to the stored SI values |
| u_note | | uncertainty details (kind, coverage, components) |
| remark | | notes on the row (state, run, oddities) |
| doc_id, doc_file, doc_row, doc_col | | where the canonical copy is printed: document, table/figure/file, row locator, column |
| flags | | data-quality facts, `;`-separated (vocabulary below) *(checked)* |

### property codes (unit)
`rho` density (kg/m³) · `w` speed of sound (m/s) · `cp`, `cv` isobaric, isochoric heat capacity (J/(kg K)) · `cv_2ph` two-phase isochoric heat capacity at the overall density · `H`, `U` enthalpy, internal energy (J/kg; each dataset on its own zero) · `s` entropy (J/(kg K)) · `PrhoT` pressure at (ρ, T) (MPa) · `psat` vapour pressure (MPa) · `rhosat_l`, `rhosat_v` saturated liquid/vapour density · `h_sat_l`, `h_sat_v`, `cp_sat_l`, `cp_sat_v`, `cv_sat_l`, `cv_sat_v`, `cv2_sat_l`, `cv2_sat_v`, `w_sat_l`, `w_sat_v` properties on the saturation curve (`cv2_*` = two-phase side) · `alpha` thermal expansivity (1/K) · `kappaT` isothermal compressibility (1/MPa) · `K_T` isothermal bulk modulus (MPa) · `dTdP_S` adiabatic dT/dP (K/MPa) · `jt` Joule–Thomson coefficient (K/MPa) · `dt` isothermal throttling coefficient (J/(kg MPa)) · `dh` enthalpy difference between state 1 and state 2 (J/kg) · `B2` second virial coefficient (m³/kg) · `C3` third virial coefficient (m⁶/kg²) · `Tm_iceI` ice Ih melting temperature (K) · `TH` homogeneous nucleation temperature (K) · `hugoniot`, `hugoniot_iceVII` shock state: `value` = P (MPa), with `rho_kgm3` and `T_K` where measured · `dnu_B` Brillouin frequency shift (GHz) · `rho_ratio` density relative to a reference state (1) · `phi0` limiting apparent molar volume (cm³/mol) · `d2psdT2` d²p_s/dT² (MPa/K²) · `pc` critical pressure (MPa) · `Tc` critical temperature (K) · `dpsdT_c` dp_s/dT at the critical point (MPa/K). · `dalpha` Osborne's caloric increment along saturation, α(T₂) − α(T₁) with α = h′ − T v′ dp_s/dT = h′ − β (J/kg; `T_K` = T₁, `T2_K` = T₂ of the even-temperature interval) · `beta_sat` β = T v′ dp_s/dT, `gamma_sat` γ = T v″ dp_s/dT (J/kg; Osborne's withdrawal calorimetry, h″ − h′ = γ − β)

### phase_state
`stable`, `metastable` (supercooled or superheated), `saturated`, `saturated_liquid`, `saturated_vapour`, `two-phase`, `critical`, `fluid`, `dilute gas`, `shocked`, `unknown`, and for calculations `ab initio`, `ab initio solid`, `ab initio superionic`. Since rows of single-phase liquid datasets are labelled per row: `metastable` below the melting temperature of the stable ice phase at the row's pressure (IAPWS R14-08 melting curves, ice Ih to VII; above 2.2 GPa the ice VII curve is itself uncertain), `metastable` also for a superheated row (P below p_s(T)) of a set the authors describe as superheated, else `stable`. Other labels are per dataset.

### flags *(checked; rebuilt by `h2o_db.write_flags()`)*
| flag | meaning | set by |
|---|---|---|
| `digitized` | read from a figure, not a table | automatic (document form / figure locator) |
`compilation-only` | layer 1 is read from a compilation, not from the original print (original not held, or the value is not printed in it) | automatic (row `doc_id` of kind `compilation`, or `datasets.source_basis`); not set on `digitized` rows: values read from a figure of an original that prints no table are the primary record (author's decision)
`unpublished` | the values were never published as numbers; the compiler's copy (communicated or supplied to the compiler) is the primary record, so the row is resolved, not compilation-only (author's decision) | automatic (`datasets.source_basis` beginning `unpublished`; or the authors supplied the compiler the numbers of an original that prints them only in a figure)
| `corrected:<origin>` | a layer-2 term applies; origin `author`, `compiler`, `convention`, `reanalysis` or `ours` | automatic (`policy/adjustments.csv`) |
| `misprint:corrected` | the printed value is a misprint and the layer-2 term corrects it | automatic (term note) |
| `misprint:unresolved` | the print is evidently wrong but the right value is not determinable | `row_flags.csv` |
| `source-inconsistent` | the source contradicts itself for this row (e.g. two figures disagree) | `row_flags.csv` |
| `suspect` | doubtful for a stated reason not covered above | `row_flags.csv` |

## datasets.csv
dataset_id, PaperID, property · `kind`: `measured`, `derived`, `computed` (calculation), `re-reduced` · `method_id` (→ methods.csv) · `canonical_doc` (the document layer 1 is read from) · `copy_docs` (other documents that print the same values) · `source_basis`: `original source (paper, supplement, author file or deposit)`, `compilation:<doc_id>` (original not held, or held but the values are the compilation's), `unpublished (...; primary record: compilation:<doc_id>)` (never published; the compiler's copy is primary), `original source ...; n of N rows compilation:<doc_id>` (some rows not printed in the original), `our re-reduction (fit option; layer 3, origin ours)`, `project calculation` · `n` rows · `note`, `description`.

## papers.csv, paper_refs.csv, documents.csv, doc_files.csv
- **papers**: PaperID, year, citation, `T_scale_orig` (the scale the paper printed on), `T_scale_basis` (how that was established: stated in the paper, or by publication year), isotope, curated (notes).
- **paper_refs**: one structured reference per paper: `authors` (all, "A. B. Surname; C. D. Surname"), `title` (as printed; Russian papers: the English-edition title, or a translation), `journal` (abbreviated; for Russian papers the original journal), `volume`, `pages` (first–last, or article number), `year` (of that printing), `doi` (blank where none exists), `confidence` (of the reference match), `source_url`, `note`, `entry_type` (article, proceedings, report, thesis, book, unpublished, calculation), `issue`, `container` (proceedings volume, thesis, report series or unpublished-data description), `translation` (English-edition citation of a Russian paper), `title_original` (transliterated original title, where known), `language` (of the print), `basis` (where the fields were read: citation read off the print, literature.bib, earlier refs, web lookup), `open_items` (what is still unknown). papers.citation and documents.citation are generated from these fields in one AIP/JPCRD style.
- **documents**: doc_id, `kind` (`paper`, `book`, `supplement`, `thesis`, `compilation`, `deposit`, `author file`, `personal communication`, `project calculation`), owner_PaperID, citation, doi, `n_canonical_rows` (measurements whose layer 1 is read from the document), `n_copy_rows` (rows where the document prints a measurement whose layer 1 is elsewhere: copies, republications, reanalyses). Both derived *(checked; rebuilt by `h2o_db.write_provenance_counts()`)*.
- **doc_files**: doc_id, doc_file, `form` (how the file was made: transcription, digitization, distributed file), `sha256` of the file held by the project (lets anyone holding a copy confirm it is the one used), `n_canonical_rows` (measurements read from that file; derived, checked). The source documents themselves are not distributed.

## copies.csv and reports.csv
- **copies**: every document that prints a measurement: meas_id, doc_id, doc_file, doc_row, doc_col, `role` (`canonical` = layer 1; `copy` = a compiler's or other author's copy; `republication` = the authors' own later printing; `reanalysis` = a published re-reduction, or the originating laboratory's documented re-processing; `canonical (only copy held)`), `value_diff` (relative difference from layer 1).
- **reports**: the same instances with the values as each document prints them (SI): T_K, P_MPa, rho_kgm3, value; `parse` (`layer1` for the canonical row, `parsed` read from the held file, `no_map`/`bad_row` not readable), printed decimals per column, column map. `raw` is the printed line of the held file (to be dropped from the public release).
- **reports_files**: column map per held file; `n` = rows read from that file (all roles), so it is not a canonical count. **report_coverage**: reports per dataset and document.

## discrepancies.csv — how each copy differs from layer 1
report_id, meas_id, dataset_id, doc_id, `column` (T_K, P_MPa, rho_kgm3, value or row), `basis` (layer 1), `report` (the copy), diff, rel, `tol` (printed rounding), `cls`:
`T-scale:<what the copier did>` (e.g. `different conversion of IPTS-48`, `IPTS-68 converted as if IPTS-48`, `reporter kept IPTS-68`, `converted twice (48->90)`) · `per-kelvin` (per-kelvin quantity rescaled with the T scale) · `unit:<factor>` (a unit conversion, e.g. calorie or kgf/cm² vs bar) · `layer-2 term carried` (the copy carries a correction recorded in layer 2) · `compiler_correction` · `transcription` (copy error) · `state_assignment` (value attached to a different state) · `conversion` (the copy's own SI conversion differs) · `compiler duplicate: ...` · `same document: two file formats` · `pre-publication value` (an author file's earlier value of a published state) · `unexplained`. Differences within the copy's printed rounding are not recorded.

## methods.csv, compiler_assessments.csv, author_uncertainty.csv
- **methods**: one row per measurement method of a paper: technique, apparatus, primary observables, reduction, printed quantity, observation model, thermometry, pressure measurement, sample, random and systematic uncertainty with their basis, smoothing, pages.
- **methods, empty and not-applicable fields**: in the free-text fields, `n/a (...)` = the field does not apply to this method (e.g. `reference_state` of an absolute quantity such as a density or a sound speed; `thermometry` of a shock state); blank = not yet read. `not stated` = the paper was read and does not say. In the structured fields the vocabulary carries the same distinction (`T_method` `not_stated` / `not_measured`).
- **methods, structured fields** (*checked*; `;` separates several values; blank = not yet read): `acoustic_technique` (`ultrasonic_pulse_echo`, `pulse_transit`, `fixed_path_interferometer`, `variable_path_interferometer`, `resonator`, `brillouin_platelet`, `brillouin_backscatter`, `brillouin_symmetric`, `brillouin_other`, `ISS_transient_grating`, `picosecond_acoustics`, `GHz_interferometry`, `other`) · `freq_Hz_min`, `freq_Hz_max` and `freq_basis` (`stated`, `from_shift`, `nominal`, `placeholder`) · `scatter_geometry` (angle and configuration, Brillouin), `lambda0_nm` (laser wavelength), `n_source` (where the refractive index came from, when w = Δν λ0 / (2 n sin(θ/2))) · `P_gauge` (`piston_gauge` (incl. dead-weight testers; `deadweight` merged into it), `manganin`, `strain_gauge`, `bourdon_gauge`, `oil_load`, `ruby_R1`, `Sm_SrB4O7`, `cBN_Raman`, `diamond_edge_Raman`, `xray_marker`, `fixed_point`, `computed`, `other`) · `P_scale_id` (→ pressure_scales.csv) · `P_gauge_Tcorr` (how the gauge's own temperature shift was handled: `none`, `not_needed` (gauge insensitive to T, e.g. SrB4O7, or gauge at room T), `differential_reference` (a reference marker at the same T), `model` (a published T correction, named in pressure_measurement), `not_stated`) · `P_read` (`in_situ`, `room_T_before_after`, `not_stated`) · `Pth_model` (thermal-pressure model when P was read at room T) · `T_method` (`PRT`, `thermocouple`, `thermistor`, `radiometry`, `phase_boundary`, `not_measured`, `not_stated`, `other`; type and placement in thermometry) · `heating` (`bath`, `resistive_external`, `resistive_internal`, `laser`, `none`).
- **pressure_scales.csv**: one row per pressure calibration (ruby, SrB4O7, cBN, diamond edge, x-ray markers): gauge, original reference, functional form and coefficients, calibration basis, hydrostatic condition, P and T range, temperature dependence of the gauge, stated uncertainty, stated differences from other scales, source and page.
- **methods, `equilibration`** (free text): how long a state was held, or a run lasted, before or while it was read, as the paper states it (with page where known): waiting times per state, time to steady state of a flow loop, heating rates near the critical point. Blank = not yet read for this field; `not stated` = read and not given. Filled first for the near-critical p-v-T and calorimetry sets and for sets whose other method fields already quoted a time; most of the other method rows are still blank.
- **author_uncertainty**: the authors' own uncertainty statements in a structured form (begun for c_p, Δh and c_v; since the stage-D readings also ρ, psat, w and others; the `author_sigma` recipe still reads only the c_p, Δh and c_v rows): dataset_id, `applies_to` (`all` or a table), `u_random_rel`, `u_systematic_rel` (relative; `a-b` = a stated range), `kind` *(checked)*: `bound` (maximum or summed error), `standard` (k = 1), `expanded` (with `coverage_k`), `sd` (standard deviation of the scatter only), `not stated` (a number without its kind), `qualitative`, `none`; for pressure and temperature: `u_P_abs_MPa`, `u_P_rel`, `u_P_scale_rel` (the uncertainty of the pressure scale itself at the run's pressure), `u_T_K`, `propagated_P_T` (yes = the stated u(w) already includes u(P), u(T)); `per_row` = yes when measurements.sigma carries the authors' per-row value; `note` (the statement, with page). Quotes are in methods.csv.
- **compiler_assessments**: what Sato 1991 and Wagner & Pruss 2002 said about each dataset (category, uncertainty as printed, points, ranges). `scope`: `own publication` (the compiler's line for this paper) or `another publication of these points` (the compiler assessed a reprint or a later paper with the same points; use the own-publication line where both exist).

## review_assessments.csv
The data-set assessments of a review paper, so that the counts printed in the paper are generated from the database. One row per data set: `review` (`SovietReview2026` = Brown, Soviet laboratories and the thermodynamics of water, in preparation), `order` (row order of the paper's table), `laboratory`, `dataset_id`, `range_text` (as printed), `n` (= the data set's rows in measurements.csv; checked), and counts in the paper's categories: `A` suitable for reference-level evaluation (with any correction stated in the paper), `C` comparison only, `D` not independent, `S` special state (two-phase, metastable, phase boundary, dispersion), `W` withdrawn or superseded by the authors; A+C+D+S+W = n (checked). `marks` = footnote marks on a category (`A:ast`), `note`. The review assesses against IAPWS-95 and the stated uncertainty; measurement_policy.csv records the current fit's choices, so the two differ by design. Tool: `code/review_assessments.py [db_dir] [tex_out_dir]` checks the table and writes the paper's appendix rows and total macros.

## Corrections
### corrections.csv (h2o_db policy/adjustments.csv) — layer 2 *(kinds and origins checked)*
dataset_id, `kind`, `value`, `P_isobars` (restrict to these isobars, MPa), `meas_ids` (restrict to these rows), `note` (evidence), `origin`, `origin_ref`.
- kinds: `vscale` value × (1 + v) · `vshift` value + v (unit of value) · `tshift` T + v (K) · `setP` P = v (MPa) · `setT` T = v (K) · `setV` value = v · `setRho` rho = v (kg/m³).
- origins: `author` (the authors' erratum or footnote) · `compiler` (a compiler's documented correction, e.g. W&P 2002) · `convention` (e.g. a printed 0.00 GPa taken as 0.101325 MPa) · `reanalysis` (a published re-reduction by others, or the originating laboratory's documented re-processing of its own raw data, e.g. Bollengier 2019 from the UW sound-speed database) · `ours` (our correction of a misprint or of a value, evidence in the note).
- `basis` — what the term rests on: `evidence` (the print's own content, an erratum, a documented gauge or scale factor: the value the source meant) · `re-reduction` (a published re-analysis of the measurements) · `convention` · `compiler-fitted` (an offset a compiler chose to bring the set into agreement with other data, e.g. W&P's Grindley & Lind factor "to join Kell & Whalley 1975") · `model-derived` (a compiler replaced the printed value by a model's, or re-anchored it to one, e.g. W&P's Wilson 1959 isotherm shifts onto IAPWS-95 and Novikov & Avdonin's first-row pressure from their p_s equation) · `offset` (a systematic offset stated for a whole set, by a compiler or in the authors' erratum, that the fit treats as uncertain: recorded but not applied, so the data stay as published; the block's `adjustment` column notes it as `offset <kind>=<value> (prior centre, not applied)`, and policy/fit_nuisances.csv carries it as `prior_mean` of the matching nuisance: Grindley & Lind 1971 densities, W&P factor; Sirota & Mal'tsev 1962a, −0.05 K on the four near-critical isobars).
- `nuisance_prior`, `nuisance_group` — empty: nuisances on corrected data are declared in policy/fit_nuisances.csv (select `adjref:`), and check rejects a value here.

policy/fit_nuisances.csv `form` (with `form_par`): blank = a relative level (vscale); `offset` (additive, `scale`); `offset_linT` (additive, linear in T: `scale`, `T0`, `dT`); `scale_linT` (relative level linear in T, y_true = y (1 + b (T - T0)/dT); `T0`, `dT`).

policy/fit_nuisances.csv `prior_mean`: centre of the nuisance's Gaussian prior, in the parameter's unit (blank = 0); set where an earlier evaluation's offset of data stored as published becomes the prior (adjustments.csv basis `offset`). The fitted value is then the total offset from the published data.

## review_categories.csv — the assessment category of every row of a review
One row per measurement of each review data set: `review`, `dataset_id`, `meas_id`, `category` (A reference-level, C comparison
only, D not independent, S special state, W withdrawn; paper Table tab:categories), `note` (why, where a row's category differs
from the rest of its kind). The per-set counts of review_assessments.csv must equal the counts here (checked by
review_assessments.py). Built once from the fit profile, which had been aligned with the review; master data since, independent
of the fit profile.

## nuisances.csv (h2o_db review_nuisances.csv) — recommended nuisances and priors of a review
One row per nuisance parameter recommended by a review (`review`, e.g. SovietReview2026, paper Table tab:nuisances). The fixed
corrections are in `policy/adjustments.csv`; a nuisance measures any remaining departure from the corrected values, so every
prior is centred on zero. Information for users of the data: the fit configuration (`policy/fit_nuisances.csv`) is separate.
`nuisance_id` · `dataset_ids` (`;`-separated) · `select` (all rows, or the isobars / per-isobar groups it applies to, P_MPa as stored) ·
`form` (`level`: y = y_pub (1 + b); `level linear in T`: y = y_pub [1 + b0 + b1 (T − T0)/dT]; `temperature offset`: evaluated at
T_pub + beta; `enthalpy offset`: h = h_pub + h0; `level on i - i_k`: level on the enthalpy difference from the condensate; `anchored level`: a level per group that is not estimated and has no prior, set so that the group matches the equation of state being fitted at a stated anchor state, for data that took their level from an outside table or equation) ·
`parameter` · `params` (constants of the form) · `prior_centre`, `prior_sd`, `unit` (Gaussian prior) · `shared` (which points share
one parameter) · `basis` (where the width comes from) · `note`.

## row_flags.csv
Manual data-quality flags: meas_id, flag (`misprint:unresolved`, `source-inconsistent`, `suspect`), note, basis.

## Glossary — words used in notes and remarks
| term | meaning |
|---|---|
| layer 1, layer 2 | the print in SI on ITS-90; documented corrections (policy/adjustments.csv) |
| fit profile | policy/measurement_policy.csv: the choices of one fit (which rows, which sigma), not a property of the data |
| screen, screening | the comparison of every held row with the current fit (z = residual / sigma); rows consistent with it and with better data were released (`screen <date>`) |
| copy | another document that prints the same values (copies.csv); `copy used by the current fit` = the copy the fit read |
| class | in discrepancies.csv, how a copy differs from layer 1 (vocabulary there) |
| author's decision, database author | a decision by the project lead (the database author), dated where known; the database author is not an author of the paper in question |
| D2026mmdd-nnn | an entry of the project's decision log (not distributed); policy_note and hold_categories.csv give the public reason |
| W&P, IAPWS-95 inputs | Wagner & Pruss 2002 and the data files of IAPWS-95 (WP2002:DataFiles) |

- **shock_states.csv**: per shock row (meas_id) the shock state (principal, reshock, precompressed), U_s, U_p and their uncertainties, u(rho), and the initial state P0, T0, rho0, from the consolidated shock table (data/shock/shock_consolidated.csv).

## Controlled vocabularies
Four columns take a fixed token; the free text that used to fill them is kept verbatim in a note column beside each. `check()` rejects any other value.
- **doc_files.form** (+ `form_note`): `transcription` (typed from the print or page images) · `digitized` (read from a figure) · `distributed` (the file as published or sent: publisher supplement, author file, e-mail text) · `distributed_annotated` (a distributed file with comment markers added) · `supplied_by_authors` (numbers the authors gave a compiler, not published by them) · `project_output` (made by this project).
- **measurement_policy.sigma_fit_origin** (+ `sigma_fit_note`): the token before any `:` is one of `stated` (`stated:author`), `compiler` (`compiler:WP2002`, `compiler:Holten2014`, `compiler:Sato1991`), `compilation`, `class`, `screen`, `propagated`, `assigned`, `override`, `fit_choice`, `file`, `same_as`, `scatter`, `residual`, `reanalysis`, `layer1`, `dataset_basis`, `project_calculation`, `none` (no sigma; held rows).
- **compiler_assessments.scope** (+ `scope_note`): `own_publication` · `other_publication` (another publication of the same points; the note names it).
- **methods.info_from** (+ `info_note`): `original` · `two_readings` · `one_reading` · `source_record` · `method_paper`.

## File conventions
- Text files are UTF-8 without BOM, LF line ends, one final newline (files distributed by others stay byte-identical).
- Column names are unique and none is empty: names the print repeats (side-by-side panels, repeat columns) carry `__2`, `__3`; an unprinted corner heading is named. Tables kept in the printed transposed orientation (Kell 1985 Table 4, Sirota & Grishkov 1966 Table 4) have the printed first row as their first line.
- Tables keep the printed tokens (decimal commas, raised dots, subscript guard digits, dashes for empty cells).
