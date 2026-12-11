# D3 v2 — Dust deposition database from marine sediments (PANGAEA)

**Stage:** Retrieval and organization of paleoclimate data from public repositories
**Date:** 6 December 2026 **Data source:** PANGAEA (search and downloads of 6 Dec 2026)

## 1. Summary

| | |
|---|---|
| PANGAEA datasets screened | 1,166 candidates from 17 keyword queries |
| D-Sample datasets (230Th+232Th+238U, or 230Th_xs+232Th) | 209 |
| Sites (cores) with D-Samples | 445 |
| D-Samples | 6,978 (6,688 after removing 290 duplicates reported in two datasets) |
| Other datasets of the same cores (A/X-Samples) | 1,024 with ages/δ18O, 194 with grain size |
| Downloaded | 1,223 datasets, 31 MB of data (+ metadata XML); 24 login-protected, 2 skipped |
| Sites by type | D only 76 · D+A 113 · D+X 135 · D+A+X 121 |
| DMAR computed and reliable | 4,713 samples at 405 sites |
| Late Holocene (0–5 ka) / LGM (18.5–23.5 ka) | 351 / 98 sites |

Median LGM/Late-Holocene DMAR ratio over the 72 sites with both windows: **2.0** (higher in the LGM
at 86 % of the sites), consistent with the known glacial increase in dust deposition.

## 2. Data retrieval (notebooks 01–02)

**Search.** The PANGAEA search API was queried with every variant listed in the brief (`Thorium-230`, `230Th`,
`Th-230`, `Thorium 230`, `230Th excess`, `230Thxs`, `Thorium-232`, `232Th`, `Uranium-238`, `238U`,
`Uranium, authigenic`, `authigenic uranium`), both as free text and as exact parameter names.

**Classification** uses the metadata of each dataset (parameter names, units and comments, events):

* D-Sample = marine sediment with **230Th, 232Th and 238U**, or with **230Th_xs (or xs,0) and 232Th**.
  The rule is applied per dataset and then again per sample.
* Variables count only in sediment units. Seawater units such as dpm/m³ are rejected.
* Element concentrations (`Thorium`, `Uranium` in mg/kg, µg/kg, …) are accepted as 232Th and 238U and
  converted exactly: 1 ppm Th = 0.244 dpm/g 232Th, and 1 ppm U = 0.741 dpm/g 238U.
* Other archives are excluded by title (corals, speleothems, Mn nodules/crusts, sediment traps, water column, …)
  and by a short documented manual list (`classify.MANUAL_EXCLUDE`).
* 23 "near misses" (230Th with only one of 232Th/238U) are listed in notebook 01 but not used.

**A- and X-Samples.** PANGAEA identifies a core by its event label. For each of the 453 D-Sample site labels,
every dataset with the same label was retrieved and classified:

* A-Samples: an age model (`AGE`, `Age model`, `Calendar age`), dated ages (`Age, dated`, 14C) or δ18O.
* X-Samples: grain-size variables.

This step recovers age models that are published as separate datasets, which the previous pipeline missed.

All files are stored exactly as served (`03_Data/Raw/pangaea/tab/`, `…/metadata/`).

## 3. Harmonisation (notebook 03)

The standard tables are in `03_Data/Processed/D3v2/`:

| table | content |
|---|---|
| `datasets` | each PANGAEA dataset used, with its dataset DOI, publication DOI, first author and role (D/A/X) |
| `sites` | site name, latitude, longitude, water depth, basin, sample-type availability, Costa et al. (2020) quality level, results summary |
| `d_samples` | top, bottom and centre depth; 230Th, 232Th, 238U, 234U, 230Th_xs, 230Th_xs,0, authigenic U in dpm/g with 1σ errors; original units |
| `a_samples` | 14C and other dated ages, and δ18O, against depth |
| `age_models` | all published depth–age series per site; one is flagged `selected` |
| `x_samples` | grain-size variables (long format) |
| `dmar` | every calculated quantity and flag per D-Sample |

**Rules used in harmonisation:**

* All errors are stored as absolute 1σ. PANGAEA standard deviations are taken as 1σ unless the comment states
  2σ, and relative errors in % are converted.
* Sample top and bottom depths are kept when reported. Otherwise the sample is assumed to be a 1 cm slice, and this is flagged.
* Duplicates are the same core, a depth within 3 mm, and Th values within 3 %. The original dataset is kept.

Per-site tables in exactly the D3v1_01 format are in `D3_tables/<site>/`. All tables are also in
`paleodust_D3v2.sqlite`.

## 4. DMAR calculation (notebook 04)

**Ages.** The calculation uses the ages published with the D-Samples where they exist (4,008 samples). Otherwise it
interpolates linearly from the selected age model of the core (1,246 samples).

For age uncertainties, the reported values are used where available; otherwise a 10 % (2σ) error is assumed, as in the D3v1_01 example. Undated
samples from the top 5 cm are treated as core tops of Late Holocene age (2.5 ± 2.5 ka; 383 samples), following
Costa et al. (2020).

**Equations.** The calculation follows D3v1_01 with the updates of Costa et al. (2020):

* the lithogenic (238U/232Th) ratio is 0.6 for the Atlantic, 0.7 for the Pacific and 0.4 for the Southern Ocean (±0.1);
* authigenic 230Th uses eq. 5b, which includes the 234U/238U disequilibrium;
* β230 = 2.562 × 10⁻⁵ dpm cm⁻³ ka⁻¹;
* SBMAR = β230 · water depth / 230Th_xs,0;
* EC = 232Th [g/g] / 13 ppm;
* DMAR = EC · SBMAR.

When only 230Th_xs or 230Th_xs,0 is reported (1,995 samples), the chain starts from that value.

**Uncertainties.** All inputs are propagated by Monte Carlo (2,000 draws): the isotopes, the age, the lithogenic
ratio, β230, λ230 and the 232Th content of dust. The median 2σ relative error of DMAR is 32 %. The D3v1
quadrature sum gives 41 % and is also reported.

**Validation.**

1. `dmar.legacy_d3v1()` reproduces the original D3v1_01 calculation exactly (example site GeoB3722).
2. For 166 samples at 39 sites, the authors also published their own 230Th-normalised flux. The recomputed
   SBMAR is 0.93× theirs (10–90 %: 0.84–0.98). The difference is mostly expected: older studies used
   β230 = 2.67 × 10⁻⁵, which alone gives a factor of 0.96.

**Quality flags** (in `dmar.csv`):

| flag | samples | meaning / action |
|---|---|---|
| `flag_negative_u_auth` | 1,436 | 238U < lithogenic correction → authigenic U set to 0 |
| `flag_xs_unresolved` | 669 | 230Th_xs,0 < 0.1 dpm/g or its 2σ range reaches 0 → not reliable |
| `flag_negative_xs` | 339 | 230Th_xs ≤ 0 → no DMAR |
| `flag_too_old` | 104 | age > 500 ka → outside the range of the method |
| `flag_ec_gt1` | 531 (66 sites) | more 232Th than dust can supply (fluvial or ice-rafted input) → DMAR is an upper bound |
| `activity_errors_assumed` | 1,115 | no Th/U errors reported → 5 % (2σ) assumed |

`dmar_reliable` = the value is valid, its 2σ relative error is ≤ 100 % and 230Th_xs is resolved.

**Median reliable DMAR by basin (g m⁻² a⁻¹):** Pacific 0.32, Southern 4.3, Indian 5.6, Atlantic 11.8,
Arctic 12.2.

The low open-ocean Pacific values and the high values near continental margins agree with
the known pattern of dust deposition.

## 5. Outputs (notebook 05)

* `07_Outputs/figures/`:
  * `fig1_site_map.png`: sites by sample type
  * `fig2_ensemble_overview.png`: sample types, basins, data availability, samples per site, time span and resolution
  * `fig3_dmar_time_slices.png`: Late Holocene and LGM maps
  * `fig4_validation_vs_author_fluxes.png`
* `07_Outputs/site_summaries/all_site_summaries.pdf`: one page per site, in the layout of the D3v1_01 example
  slide (map, metadata, resolution box plots, A/D/X sample depths, age model, SBMAR and EC profiles, DMAR time
  series with uncertainty boxes). There is also one PDF per site with a reliable DMAR.

## 6. Limitations and next steps

* Only PANGAEA has been searched so far. NOAA NCEI and Zenodo are next, and the compilation of Costa et al. (2020)
  is a natural cross-check.
* The 232Th content of dust follows D3v1_01 (13 ppm, ±28 %). Kienast et al. (2016) recommend 14 ± 1 ppm for
  fine dust, which is one setting in `config.py` and would lower all EC and DMAR values by 7 %.
* ThoroMap (Kienast et al., 2016) is a global Late Holocene/LGM dust-flux compilation from the same method and
  is the natural benchmark for the time-slice results.
* The lithogenic ratio and the 232Th content of dust are regional or global constants. Site-specific values
  from the original papers would reduce the 21 % of samples with negative authigenic U.
* High-EC margin sites need an assessment of spatial representativeness before they are used for model benchmarking.
* For the thesis, the SQLite file is a first prototype of the infrastructure. A server database (for example PostgreSQL/PostGIS) and an
  interactive viewer are the natural next steps.
* Bug found in D3v1_01: chained assignment (`calc_table[Ac][di] = …`) is silently ignored by recent pandas, so the stored
  GeoB3722 output has empty ages, SBMAR and DMAR. D3 v2 uses `.loc`.

## References

Costa, K. M. et al. (2020) 230Th normalization: new insights on an essential tool for quantifying sedimentary fluxes
in the modern and Quaternary ocean. *Paleoceanography and Paleoclimatology*, 35, e2019PA003820.

Kienast, S. S., Winckler, G., Lippold, J., Albani, S. and Mahowald, N. M. (2016) Tracing dust input to the global
ocean using thorium isotopes in marine sediments: ThoroMap. *Global Biogeochemical Cycles*, 30,
doi:10.1002/2016GB005408.

McGee, D. et al. (2013) The magnitude, timing and abruptness of changes in North African dust deposition over the
last 20,000 yr. *EPSL*, 371–372, 163–176.

Albani, S. et al. (2015) Twelve thousand years of dust: the Holocene global dust cycle constrained by natural
archives. *Climate of the Past*, 11, 869–903.
