---
title: "D3 v2 — Dust deposition database from marine sediments"
subtitle: "Process, data cleaning decisions and results"
date: "7 December 2026"
---

# 1. Aim

The brief ("Data Science project – marine sediments") asks for a database of dust mass accumulation rates
(DMAR) from marine sediment cores on PANGAEA. It also asks for the notebooks that build it and a conda
environment to run them.

The work follows the method of the example notebook D3v1_01 (core GeoB3722) and of Costa et al. (2020), applied
to every suitable PANGAEA dataset.

This document describes each step in the order it was done. For each step it gives:

* what was done;
* every decision taken to clean the data, with the reason;
* how many datasets or samples each decision affected.

All numbers come from the PANGAEA search and downloads of 6 December 2026.

**In short:**

| | |
|---|---|
| PANGAEA datasets screened | 1,166 |
| D-Sample datasets accepted | 209 |
| Other datasets of the same cores (ages, grain size) | 1,024 with ages or δ18O, 194 with grain size |
| Sediment cores (sites) | 445 |
| D-Samples (unique) | 6,688 |
| Samples with a reliable DMAR | 4,713, at 405 sites |
| Sites with a Late Holocene value (0–5 ka) / an LGM value (18.5–23.5 ka) | 351 / 98 |

# 2. Where the data is

The folder rules of the project (`README_FIRST.txt`) were followed.

| Stage | Folder | Content |
|---|---|---|
| Raw (never modified) | `03_Data/Raw/pangaea/tab/` | 1,223 PANGAEA data files exactly as downloaded (31 MB) |
| | `03_Data/Raw/pangaea/metadata/` | PANGAEA metadata (XML) of every dataset examined |
| Intermediate (logs of the selection) | `03_Data/Intermediate/` | search results, accept/reject reason per dataset, core ↔ dataset links, download log, dropped samples |
| Processed (clean, standardised) | `03_Data/Processed/D3v2/` | `sites`, `datasets`, `d_samples`, `a_samples`, `age_models`, `x_samples`, `dmar` (CSV + `paleodust_D3v2.sqlite`), and per-core tables in the D3v1 format (`D3_tables/`) |
| Outputs | `07_Outputs/` | figures, one summary page per core, reports |

**Principle:**

* No value is deleted silently.
* A rejected dataset keeps its reason in `01_candidate_datasets.csv`.
* A doubtful sample stays in `dmar.csv` with flag columns that say why it is not used.

# 3. The process, step by step

## Step 1 — Search PANGAEA (notebook 01)

**What.** The PANGAEA search service was queried with every name variant listed in the brief, 17 queries in total:

* `Thorium-230`, `230Th`, `Th-230`, `Thorium 230`
* `230Th excess`, `230Thxs`
* `Thorium-232`, `232Th`
* `Uranium-238`, `238U`
* `Uranium, authigenic`, `authigenic uranium`

Each was searched both as free text and as an exact parameter name.

**Result.** 1,166 candidate datasets (`Intermediate/01_candidate_datasets.csv`; queries in `01_search_queries.csv`).

## Step 2 — Classify the datasets (notebook 01)

**What.** Every candidate was classified from its metadata alone: variable names, units, comments, the type of
archive and the location.

| Decision | Reason | Datasets rejected* |
|---|---|---|
| A **D-Sample** dataset must contain 230Th + 232Th + 238U, **or** 230Th_xs (or 230Th_xs,0) + 232Th | definition in the brief | 910 |
| The variables must be in **sediment units** (dpm/g, Bq/kg, mg/kg, ppm, …). Water-column units (dpm/m³, …) do not count | seawater and particle data are not sediment | (included above) |
| Reject other archives named in the title: corals, speleothems, Mn nodules and crusts, sediment traps, lakes, loess, rocks, … | the method applies to marine sediments only | 339 |
| Reject water-column profiles | not sediment | 188 |
| Reject events above sea level | not marine | 72 |
| A dataset must give a sediment depth, an age or a sample label | a sample that cannot be placed in a core cannot be used | 301 |
| 9 datasets excluded by hand after reading them (e.g. hydrothermal sediments, Mn deposits, a laboratory leaching experiment). Each reason is written in `classify.MANUAL_EXCLUDE` | these passed the automatic rules but are not dust records | 9 |

\* A dataset can fail several rules, so the column does not add up.

**Element concentrations accepted.** Many authors report thorium and uranium as element concentrations
(e.g. mg/kg) instead of isotope activities. These are converted exactly:

* 1 ppm Th = 0.2443 dpm/g of 232Th (natural Th is ~100 % 232Th);
* 1 ppm U = 0.741 dpm/g of 238U (natural U is 99.27 % 238U).

Bq/kg is converted with × 0.06 to dpm/g.

**Near misses.** 23 datasets contain 230Th but only one of 232Th or 238U. Following the brief, they are not
used. They are listed in notebook 01 in case the professor wants them.

**Result.** 209 D-Sample datasets, covering 453 core labels.

## Step 3 — Find ages and grain size for the same cores (notebook 02)

**What.** PANGAEA identifies a core by its *event label* (e.g. `GeoB3722-2`). For every core label with
D-Samples, all other datasets with the same label were retrieved and classified:

* **A-Samples:** age model, 14C or other dated ages, δ18O;
* **X-Samples:** grain size.

**Why.** Age models are often published as separate datasets that carry no Th/U variables. A search for Th/U
alone does not find them, and without ages no DMAR can be computed.

**Result.** 3,801 datasets of the same cores were found. 1,024 contain ages or δ18O and 194 contain grain size.
The links are in `02_site_dataset_links.csv`.

## Step 4 — Download (notebook 02)

**What.** Each D, A and X dataset was downloaded once as a PANGAEA text file, without changes.

| Outcome | Datasets |
|---|---|
| downloaded | 1,223 |
| login-protected on PANGAEA, not downloadable | 24 |
| skipped: two very large pollen compilations (> 2 million values) unrelated to dust | 2 |

The log is in `03_download_log.csv`.

## Step 5 — Harmonise into standard tables (notebook 03)

**What.** Every file was read column by column using its parameter header. The values were then written into
one set of tables with the same names and units.

| Decision | Reason | Samples affected |
|---|---|---|
| All activities converted to **dpm/g** and all depths to **m**. All ages are in **ka**. The original units are kept in the column `units_original` | one unit system for the whole database | all |
| All errors stored as **absolute 1σ**. PANGAEA "standard deviation" columns are taken as 1σ unless their comment says 2σ, and relative errors (%) are converted | PANGAEA convention; consistent error propagation | all with errors |
| Where an error column is missing, a 5 % (2σ) error is assumed and flagged `activity_errors_assumed` | needed for the uncertainty calculation; never used silently | 1,115 |
| Each sample is assigned to a core by its event label. If the file has no event column, the label comes from the dataset's metadata | some files give the label only in the header | — |
| Samples whose own row lacks the D-Sample variables are dropped (the dataset may qualify while single rows are incomplete) | the brief's rule applied per sample, not just per dataset | **151 samples dropped** (5 cores), see `04_incomplete_samples_dropped.csv` |
| If a sample's top and bottom depth are not reported, it is treated as a 1 cm slice around the given depth | needed to give the sample an age range | 4,371 (column `depth_interval`) |
| **Duplicates:** the same sample published in two datasets (same core, depth within 3 mm, Th within 3 %). The copy from the dataset with the most variables is kept and the other is marked `duplicate_of` | compilations republish original data | **290 duplicates** removed from the calculation |
| Ocean basin from latitude/longitude (Atlantic, Pacific, Indian, Southern < 40°S, Arctic, Mediterranean) | needed to choose the lithogenic U/Th ratio | all sites |
| Water depth from the core's metadata; when missing, from a water-depth column of the data | needed for the 230Th normalisation | 138 samples still without water depth |

**Quality level per core** (after Costa et al. 2020, Table 1). The score is 0–3, with one point each for:

* meeting the D-Sample criterion;
* reported analytical errors;
* an independent chronology (14C or δ18O).

The result is level 1: 62 cores, level 2: 249, level 3: 134.

**Result.** 445 cores with 6,978 D-Samples (6,688 after removing duplicates), plus 31,510 A-Samples, 180,725
age-model points and 144,125 grain-size values. By type:

* D only: 76
* D+A: 113
* D+X: 135
* D+A+X: 121

## Step 6 — Give every sample an age (notebook 04)

| Decision | Reason | Samples |
|---|---|---|
| Use the age published with the Th/U data when there is one | the authors' own chronology for those samples | 4,008 |
| Otherwise interpolate linearly in depth from the core's age model. When a core has several age models (122 cores), the one that covers the most D-Sample depths is chosen, preferring a dataset named "age model" and then the most points. Ages outside the age model are extrapolated linearly and flagged `age_extrapolated` | same approach as D3v1_01; the choice is recorded in `age_models.selection_reason` | 1,246 (174 extrapolated) |
| Undated samples from the top 5 cm of a core are treated as core tops of Late Holocene age (2.5 ± 2.5 ka) | as in Costa et al. (2020); many core-top studies give no age | 383 |
| Where no age error is reported, a 10 % (2σ) error is assumed | as in the D3v1_01 example | 4,859 |
| Samples that still have no age get no DMAR (`flag_no_age`) | DMAR needs the age for the decay correction | 1,051 |

## Step 7 — Calculate DMAR (notebook 04)

The calculation reproduces D3v1_01. It applies these updates from Costa et al. (2020) (all constants in
`src/paleodust/config.py`):

| Quantity | Value or equation | Change from D3v1_01 |
|---|---|---|
| lithogenic (238U/232Th) ratio | Atlantic 0.6, Pacific 0.7, Southern Ocean 0.4, others 0.6 (± 0.1) | regional instead of one value |
| authigenic 230Th | Costa et al. (2020) eq. 5b, with (234U/238U) of seawater = 1.1468 | D3v1 used eq. 5a |
| β230 (230Th production) | 2.562 × 10⁻⁵ dpm cm⁻³ ka⁻¹ | D3v1 used 2.555 × 10⁻⁵ |
| SBMAR | β230 · water depth / 230Th_xs,0 | same |
| EC (dust fraction) | 232Th [g/g] / 13 ppm (± 28 %) | same |
| DMAR | EC · SBMAR, in g m⁻² a⁻¹ | same |

| Decision | Reason | Samples |
|---|---|---|
| When the authors report only 230Th_xs or 230Th_xs,0, the calculation starts from their value | their corrections are usually site-specific | 1,995 |
| Negative authigenic U (238U smaller than the lithogenic correction) is set to 0 and flagged | a negative concentration is impossible; the regional ratio is too high for these sites | 1,436 |
| **Uncertainties by Monte Carlo** (2,000 random draws of every input: isotopes, age, lithogenic ratio, β230, decay constant, 232Th in dust). The 2σ range is reported. The D3v1 sum of relative errors is also kept for comparison | handles the non-linear equations correctly; D3v1's sum overstates the error | all |

The median 2σ relative error of DMAR is 32 % by Monte Carlo and 41 % by the D3v1 method.

## Step 8 — Quality control (notebook 04)

Every sample is kept in `dmar.csv`. Two final columns decide which values are used:

* `dmar_valid`: a positive DMAR could be computed within the range of the method.
* `dmar_reliable`: valid **and** the 2σ relative error is ≤ 100 % **and** the 230Th excess is clearly
  above zero. Only reliable values are used in the maps and site summaries.

| Flag | Rule | Reason | Samples |
|---|---|---|---|
| `flag_no_age` | no age could be assigned | see Step 6 | 1,051 |
| `flag_no_water_depth` | no water depth | SBMAR needs it | 138 |
| `flag_negative_xs` | 230Th_xs ≤ 0 | no 230Th excess, so the method fails → not valid | 339 |
| `flag_too_old` | age > 500 ka | beyond ~6.6 half-lives of 230Th the excess has decayed → not valid | 104 |
| `flag_xs_unresolved` | 230Th_xs,0 < 0.1 dpm/g, or its 2σ range reaches 0 | division by a near-zero value gave absurd DMAR (up to 38,000 g m⁻² a⁻¹) → not reliable | 669 |
| `flag_ec_gt1` | EC > 1 | more 232Th than pure dust contains, i.e. river or ice-rafted input → value is an upper bound; kept and flagged | 531 (66 cores) |
| `flag_negative_u_auth` | authigenic U < 0, set to 0 | see Step 7 | 1,436 |

**How the samples are narrowed down:**

| Stage | Samples |
|---|---|
| D-Samples read from the files | 7,129 |
| after dropping incomplete samples (151) | 6,978 |
| after removing duplicates (290) | 6,688 |
| with an age | 5,637 |
| DMAR computed (age, water depth and 230Th excess available) | 5,594 |
| DMAR valid | 5,225 |
| **DMAR reliable** | **4,713 at 405 cores** |

## Step 9 — Validation (notebook 04)

1. **Against the example notebook.** The function `dmar.legacy_d3v1()` is a line-by-line copy of D3v1_01. On
   GeoB3722 it gives identical numbers, so the new code starts from the professor's method.
2. **Against the authors' own values.** For 166 samples at 39 cores the original authors also published a
   230Th-normalised flux. Our SBMAR is 0.93 times theirs (10–90 %: 0.84–0.98). Most of the gap is expected:
   older studies used β230 = 2.67 × 10⁻⁵, which alone gives a factor of 0.96 (figure
   `fig4_validation_vs_author_fluxes.png`).
3. **Scientific sense:**
   * The median reliable DMAR is lowest in the open Pacific (0.32 g m⁻² a⁻¹) and highest near dust sources and
     margins: Atlantic 11.8, Arctic 12.2.
   * At the 72 cores with both time windows, LGM dust is a median 2.0 times the Late Holocene value, and higher
     at 86 % of the cores. This matches the known glacial increase in dust.

## Step 10 — Outputs (notebook 05)

* **Figures in `07_Outputs/figures/`:**
  * the site map;
  * an overview of the whole database (sample types, basins, data availability, time span, resolution);
  * Late Holocene and LGM DMAR maps;
  * the validation plot.
* **Site summaries in `07_Outputs/site_summaries/`.** `all_site_summaries.pdf` has one page per core in the
  layout of the D3v1_01 example slide: map, metadata, sample depths, age model, SBMAR, EC and DMAR with
  uncertainty boxes. There is also a separate PDF for each of the 405 cores with reliable DMAR.
* **Per-core tables** in the D3v1 format (`D3_tables/`) and the full database as SQLite.

# 4. Problems found along the way

* **Bug in the example notebook D3v1_01.** It writes results with chained assignment
  (`calc_table[Ac][di] = ...`), which current pandas silently ignores. As a result, the stored GeoB3722 output has
  empty age, SBMAR and DMAR columns. D3 v2 writes them correctly with `.loc`.
* **The earlier student pipeline (06_Previous_Projects) has three gaps:**
  * it accepted datasets with any single Th/U variable;
  * it dropped data reported as element concentrations (ppm, mg/kg);
  * it did not find age models published as separate datasets.

  D3 v2 handles all three (Steps 2 and 3).
* **Absurd DMAR values** (up to 38,000 g m⁻² a⁻¹) came from samples with almost no 230Th excess. They are now
  caught by the 0.1 dpm/g and 500 ka rules (Step 8).

# 5. Decisions for the professor to confirm

These are listed with details in `00_Project_Management/Questions_for_Professor.txt`. All of them can be
changed in one place (`config.py`) and the database recalculated with one command.

1. Costa et al. (2020) constants and eq. 5b instead of the D3v1_01 values.
2. Monte Carlo uncertainties instead of the sum of relative errors.
3. 232Th in dust: 13 ppm (D3v1_01) or 14 ± 1 ppm (Kienast et al. 2016, ThoroMap). 14 ppm would lower all DMAR by 7 %.
4. Regional lithogenic ratios or site-specific ratios from the original papers. With the regional ratios, 21 % of
   the samples have negative authigenic U.
5. Whether cores with EC > 1 should be excluded or kept with the flag.
6. Core tops as Late Holocene; the 500 ka and 0.1 dpm/g limits.
7. Whether the 23 near-miss datasets and the 24 login-protected datasets should be added.
8. Whether the IRD project brief is part of this work (it has not been started).

# 6. How to reproduce

```bash
conda env create -f 08_Environment/environment.yml
conda activate paleodust
python -m ipykernel install --user --name paleodust
python scripts/run_pipeline.py            # rebuild everything from the downloaded files
python scripts/run_pipeline.py --online   # also repeat the PANGAEA search and download
```

Alternatively, run the notebooks `02_Notebooks/D3v2/01` to `05` in order. They are saved with their outputs.

# References

Costa, K. M. et al. (2020) 230Th normalization: new insights on an essential tool for quantifying sedimentary
fluxes in the modern and Quaternary ocean. *Paleoceanography and Paleoclimatology*, 35, e2019PA003820.

Kienast, S. S., Winckler, G., Lippold, J., Albani, S. and Mahowald, N. M. (2016) Tracing dust input to the
global ocean using thorium isotopes in marine sediments: ThoroMap. *Global Biogeochemical Cycles*, 30,
doi:10.1002/2016GB005408.
