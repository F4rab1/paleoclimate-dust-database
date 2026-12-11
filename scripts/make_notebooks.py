"""Generate the D3 v2 notebooks (02_Notebooks/D3v2). Run once; then execute with nbconvert."""
from pathlib import Path

import nbformat as nbf

OUT = Path(__file__).resolve().parents[1] / "02_Notebooks" / "D3v2"
OUT.mkdir(parents=True, exist_ok=True)

SETUP = """import sys, warnings
from pathlib import Path
sys.path.insert(0, str(Path.cwd().parents[1] / "src"))   # Thesis_Work/src
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from IPython.display import Image, display
from paleodust import config, pipeline
pd.set_option("display.max_colwidth", 90, "display.width", 200, "display.max_columns", 40)
I, P = config.INTERMEDIATE, config.PROCESSED"""


def nb(name, cells):
    n = nbf.v4.new_notebook()
    n.metadata["kernelspec"] = {"name": "paleodust", "display_name": "Python (paleodust)", "language": "python"}
    n.cells = [nbf.v4.new_markdown_cell(c[3:]) if c.startswith("MD:") else nbf.v4.new_code_cell(c) for c in cells]
    nbf.write(n, OUT / name)


# --------------------------------------------------------------------------- 01
nb("01_search_and_classify.ipynb", [
    """MD:# D3 v2 — Step 1: search PANGAEA for D-Samples and classify the hits

**Goal (project brief §1.1):** find every PANGAEA dataset of *marine sediments* that contains the raw
variables needed to compute the Dust Mass Accumulation Rate (DMAR):

* **230Th, 232Th and 238U** (all three), **or**
* **230Th excess (or 230Th_xs,0) + 232Th** when the raw triplet is not available.

**Method**
1. Query the PANGAEA search engine with all keyword variants of the brief (`Thorium-230`, `230Th`, `Th-230`,
   `230Th excess`, `230Thxs`, `Thorium-232`, `232Th`, `Uranium-238`, `238U`, `authigenic uranium` …), both as
   free text and as exact *parameter names*.
2. Read the metadata (XML) of every hit: parameter names **and units**, events (core label, latitude,
   longitude, water depth), publication DOI.
3. Classify each dataset from its metadata only (`paleodust/classify.py`):
   * a variable counts only if it is in a **sediment unit** (dpm/g, Bq/kg, mBq/g, mg/kg, µg/kg, pg/g …) —
     seawater units (dpm/m³) are rejected;
   * element concentrations `Thorium`/`Uranium` in mass units are accepted as 232Th / 238U (natural Th is
     ~100 % 232Th, natural U is 99.27 % 238U) and are converted exactly to activities later;
   * the dataset must be locatable in a core (sediment depth, age or sample label);
   * titles revealing other archives (corals, speleothems, Mn nodules/crusts, sediment traps, water column,
     lakes…) are rejected, plus a short documented manual exclusion list.

`RERUN = True` repeats the online search (≈1 min); otherwise the saved results are loaded.""",
    SETUP,
    "RERUN = False\nif RERUN:\n    pipeline.step1_search()\ncand = pd.read_csv(I / '01_candidate_datasets.csv')\nqueries = pd.read_csv(I / '01_search_queries.csv')\nqueries",
    "MD:## Results of the search",
    """print(f"unique candidate datasets: {len(cand)}")
print(f"D-Sample datasets:          {cand.is_D.sum()}  (raw triplet: {(cand.is_D & cand.D_raw_triplet).sum()}, "
      f"230Th_xs + 232Th only: {(cand.is_D & ~cand.D_raw_triplet).sum()})")
print(f"site-events in D datasets:  {cand.loc[cand.is_D, 'n_events'].sum()}")""",
    "MD:### Why the other candidates were rejected (a dataset can have several reasons)",
    """reasons = cand.loc[~cand.is_D, 'reject_reason'].str.split('; ').explode()
reasons.str.replace(r'manual: .*', 'manual exclusion (see classify.MANUAL_EXCLUDE)', regex=True).value_counts().to_frame('datasets')""",
    "MD:### Near misses\nDatasets that contain 230Th and one of 232Th / 238U but not the full combination required by the brief. They are **not** included, but listed here so that the decision can be reviewed with the supervisor.",
    "cand.loc[cand.near_miss, ['dataset_id', 'title', 'variables_found']]",
    "MD:### The D-Sample datasets",
    "d = cand[cand.is_D]\nd[['dataset_id', 'doi', 'first_author', 'year', 'n_events', 'D_raw_triplet', 'title']].sort_values('dataset_id').reset_index(drop=True)",
])

# --------------------------------------------------------------------------- 02
nb("02_link_and_download.ipynb", [
    """MD:# D3 v2 — Step 2: find A- and X-Samples of the same cores, and download everything

**Goal (brief §1.1):** *"If a site is downloaded (because it includes the D-Samples), also download all the other
pieces of information that fit A/X Samples and metadata for the same sediment cores."*

PANGAEA identifies a core by its **event label** (e.g. `OC437-07_GC49`). For every D-Sample site we search
all datasets carrying the same event label, then classify each one:

* **A-Samples**: depth–age model (`AGE`, `Age model`, `Calendar age`), dated ages (`Age, dated`, 14C), δ18O;
* **X-Samples**: grain-size / particle-size variables (`Size fraction`, `Sand/Silt/Clay`, `Grain size, mean`, sortable silt…).

All D, A and X datasets are then downloaded as the exact PANGAEA text export (`03_Data/Raw/pangaea/tab/<id>.tab`),
never modified afterwards. Metadata XML is kept in `03_Data/Raw/pangaea/metadata/`.""",
    SETUP,
    "RERUN = False\nif RERUN:\n    pipeline.step2_link()\n    pipeline.step3_download()\nlinks = pd.read_csv(I / '02_site_dataset_links.csv')\nlinked = pd.read_csv(I / '02_linked_datasets.csv')\ndl = pd.read_csv(I / '03_download_log.csv')",
    """print(f"D-Sample site labels searched:           {links.event_label.nunique()}")
print(f"datasets of the same cores found:        {linked.dataset_id.nunique()}")
print(f"  of which contain A-Samples (ages/δ18O): {linked.is_A.sum()}")
print(f"  of which contain X-Samples (grain size): {linked.is_X.sum()}")
per_site = links.groupby('event_label').agg(n_datasets=('dataset_id', 'nunique'), A=('is_A', 'sum'), X=('is_X', 'sum'))
per_site.describe().round(1)""",
    "MD:Example — everything PANGAEA holds for core `OC437-07_GC49` (McGee et al., 2013):",
    "links[links.event_label == 'OC437-07_GC49'][['dataset_id', 'title', 'is_D', 'is_A', 'is_X']]",
    "MD:## Download log",
    """print(dl.status.str.split(':').str[0].value_counts().to_string())
tab_bytes = sum(p.stat().st_size for p in config.RAW_TAB.glob('*.tab'))
xml_bytes = sum(p.stat().st_size for p in config.RAW_META.glob('*.xml'))
print(f"\\nraw data on disk: {tab_bytes/1e6:.1f} MB in {len(list(config.RAW_TAB.glob('*.tab')))} .tab files"
      f" + {xml_bytes/1e6:.1f} MB of metadata XML")""",
    "MD:Datasets that could not be downloaded (login-protected on PANGAEA, or skipped because they are huge unrelated compilations):",
    "dl[dl.status != 'ok'].merge(linked[['dataset_id', 'title']], on='dataset_id', how='left').query('status != \"cached\"')",
])

# --------------------------------------------------------------------------- 03
nb("03_harmonize_database.ipynb", [
    """MD:# D3 v2 — Step 3: harmonise into one standard database and describe the ensemble of sites

Every downloaded table is parsed column by column (`paleodust/harmonize.py`). The column header of a PANGAEA
file lists each parameter with its **unit and comment**, which is used to:

| what | rule |
|---|---|
| activities | converted to **dpm/g** (Bq/kg × 0.06; mg/kg × specific activity, e.g. 1 ppm 232Th = 0.244 dpm/g, 1 ppm U = 0.741 dpm/g 238U) |
| uncertainties | stored as **absolute 1σ** (`*_sd`); PANGAEA "standard deviation/error" taken as 1σ unless the comment says 2σ; relative % errors converted |
| depths | metres; top/bottom of the slice kept when reported, otherwise centre ± 0.5 cm (flag `depth_interval = assumed 1 cm slice`) |
| ages | ka BP; age models, dated ages (14C, other) and δ18O kept separately |
| duplicates | the same sample reported in two datasets (same core, depth ±3 mm, Th within 3 %) is flagged `duplicate_of`, the original is kept |

Output tables (`03_Data/Processed/D3v2/`): `datasets`, `sites`, `d_samples`, `a_samples`, `age_models`, `x_samples`.""",
    SETUP,
    "tables = pipeline.step4_build()",
    "S, D, A, AM, X, DS = (tables[k] for k in ('sites', 'd', 'a', 'age_models', 'x', 'datasets'))",
    "MD:## The standard tables\n### D-Samples",
    "D.head()",
    "MD:Original units encountered and converted to dpm/g:",
    "D.units_original.str.split('; ').explode().value_counts().head(15).to_frame('samples')",
    "MD:### A-Samples (dated ages and δ18O) and age models",
    "display(A.type.value_counts().to_frame('A-samples'))\nAM[AM.selected].groupby('site_id').size().describe().round(1).to_frame('points in the selected age model per site')",
    "MD:### X-Samples (grain size)",
    "X.variable.value_counts().head(10).to_frame('values')",
    "MD:### Sites (metadata required by the brief: lat, lon, site name, water depth, depths, dataset DOI, publication DOI, first author)",
    "S[['site_id', 'latitude', 'longitude', 'water_depth_m', 'basin', 'depth_min_m', 'depth_max_m', 'D_datasets', 'pub_dois', 'first_authors', 'category', 'quality_level']].head(10)",
    """MD:## Description of the ensemble of sites (brief: *"the first step after download is to pull out some description of the ensemble of sites, in terms of types of samples (D/A/X) available"*)

`quality_level` follows Costa et al. (2020, Table 1): one point each for (1) raw 230Th/232Th/238U or 230Th_xs provided,
(2) Th/U uncertainties provided, (3) chronology from 14C or δ18O.""",
    "pd.crosstab(S.basin, S.category, margins=True)",
    "pd.crosstab(S.category, S.quality_level, margins=True)",
    "from paleodust import plots\nfig = plots.map_sites(S, config.FIGURES / 'fig1_site_map.png'); plt.show()",
    "MD:The time coverage and resolution of the ensemble (which need the ages) are shown at the end of notebook 04.",
])

# --------------------------------------------------------------------------- 04
nb("04_dmar_calculation.ipynb", [
    """MD:# D3 v2 — Step 4: ages, 230Th normalisation and DMAR with uncertainties

### Chain of calculations (as in `D3v1_01.ipynb`, constants from Costa et al., 2020)
| quantity | equation |
|---|---|
| 230Th_lith | (238U/232Th)_lith × 232Th — ratio 0.6 Atlantic, 0.7 Pacific, 0.4 Southern Ocean (±0.1) |
| 238U_auth | 238U − 230Th_lith (set to 0 if negative, flagged) |
| 230Th_auth | 238U_auth × [(1−e^(−λ230 t)) + λ230/(λ230−λ234)(e^(−λ234 t)−e^(−λ230 t))((234U/238U)_sw − 1)] (eq. 5b) |
| 230Th_xs | 230Th − 230Th_lith − 230Th_auth |
| 230Th_xs,0 | 230Th_xs × e^(λ230 t) |
| SBMAR | β230 × water depth / 230Th_xs,0 (β230 = 0.02562 dpm m⁻³ a⁻¹) |
| EC | 232Th [g/g] / 13 ppm |
| **DMAR** | **EC × SBMAR** [g m⁻² a⁻¹] |

### Improvements with respect to D3v1_01
* **eq. 5b** (with 234U/238U disequilibrium) instead of 5a (Costa et al. recommend 5b; 5a always underestimates 230Th_auth);
* **Monte Carlo** propagation of all uncertainties (2000 draws) instead of adding relative errors in quadrature;
  the D3v1 quadrature value is still reported (`dmar_re2s_d3v1_quadrature`) for comparison;
* age interpolation brackets the sample depth (np.interp) rather than taking the two nearest points;
* explicit quality flags (`flag_*`, `dmar_valid`, `dmar_reliable`).

### Validation first: the D3v1_01 example site GeoB3722
`dmar.legacy_d3v1()` is a line-by-line port of the original notebook. It reproduces the original notebook loop exactly.
**Note:** the CSV stored in `D3v1_01/data_syntheses/` has *empty age, SBMAR and DMAR columns*: in the original code
the ages are written with chained assignment (`calc_table[Ac][di] = …`), which recent pandas versions silently
ignore. Writing with `calc_table.loc[di, Ac] = …` fixes it.""",
    SETUP,
    """from paleodust import dmar
b = config.ROOT / '02_Notebooks' / 'D3v1_01'
info = pd.read_csv(b / 'data_tables/GeoB3722/GeoB3722_info_table.txt', sep='\\t', header=None, index_col=0)[1].to_dict()
DS3 = pd.read_csv(b / 'data_tables/GeoB3722/GeoB3722_DS_table.txt', sep='\\t')
Age3 = pd.read_csv(b / 'data_tables/GeoB3722/GeoB3722_age_model_table.txt', sep='\\t')
legacy = dmar.legacy_d3v1(info, DS3, Age3)
ref = pd.read_csv(b / 'data_syntheses/GeoB3722_calc_table.csv', index_col=0)
print('EC identical to the stored D3v1 output:', np.allclose(legacy['EC [g/g]'], ref['EC [g/g]']))
print('Age/SBMAR/DMAR in the stored D3v1 output are empty:', ref['DMAR [g/m2/a]'].isna().all())
legacy[['Depth center [m]', 'Age center [ka B.P.]', 'SBMAR [g/m2/a]', 'EC [g/g]', 'DMAR [g/m2/a]', 'DMAR R.E. [frac., 2σ]']].round(3).head(8)""",
    "MD:## Run the calculation on the whole database",
    "R, S = pipeline.step5_dmar()",
    "MD:### Where do the ages come from?",
    "R.age_source.fillna('no age available').str.replace(r'\\d+', '#', regex=True).value_counts().to_frame('D-samples')",
    "MD:### Calculation path and quality flags",
    """display(R.calc_path.value_counts().to_frame('D-samples'))
flags = ['flag_no_age', 'flag_no_water_depth', 'flag_negative_u_auth', 'flag_negative_xs', 'flag_too_old',
         'flag_xs_unresolved', 'flag_ec_gt1', 'activity_errors_assumed', 'dmar_valid', 'dmar_reliable']
R[flags].sum().to_frame('D-samples')""",
    """MD:* `flag_negative_u_auth`: 238U lower than the lithogenic correction → regional (238U/232Th)_lith probably too high for that site; 238U_auth set to 0.
* `flag_xs_unresolved`: 230Th_xs,0 < 0.1 dpm/g or its 2σ lower bound ≤ 0 — the denominator of SBMAR is not resolved (e.g. old Arctic sediments).
* `flag_too_old`: age > 500 ka, beyond the useful range of 230Th.
* `flag_ec_gt1`: more 232Th than pure dust can provide → fluvial/ice-rafted lithogenic input; DMAR is then an *upper bound* of dust deposition (spatial representativeness to be assessed).
* `dmar_reliable` = valid, 2σ relative error ≤ 100 %, 230Th_xs resolved.""",
    "MD:## Results",
    """ok = R[R.dmar_reliable]
print(f"reliable DMAR: {len(ok)} samples at {ok.site_id.nunique()} sites")
ok.groupby(ok.site_id.map(S.set_index('site_id').basin))[['sbmar', 'ec', 'dmar']].median().round(3)""",
    "MD:### Uncertainty: Monte Carlo vs D3v1 quadrature (2σ relative error of DMAR)",
    """fig, ax = plt.subplots(figsize=(5, 4))
m = ok.dmar_re2s_d3v1_quadrature.notna()
ax.scatter(ok.dmar_re2s_d3v1_quadrature[m], ok.dmar_re2s[m], s=6, color='#257de0', alpha=0.4)
ax.plot([0, 2], [0, 2], color='#666666', lw=0.8); ax.set_xlim(0, 2); ax.set_ylim(0, 2)
ax.set_xlabel('D3v1 quadrature R.E. (2σ)'); ax.set_ylabel('Monte Carlo R.E. (2σ)')
ax.set_title('DMAR relative uncertainty', loc='left'); plt.show()
print('median quadrature:', ok.dmar_re2s_d3v1_quadrature.median().round(3), '| median Monte Carlo:', ok.dmar_re2s.median().round(3))""",
    """MD:### Independent check against the authors' own 230Th-normalised fluxes
Some datasets also report the authors' 230Th-normalised mass flux (g cm⁻² ka⁻¹ = 10 g m⁻² a⁻¹). Our SBMAR is
recomputed from the raw isotopes, so the agreement is a check of the whole chain (units, ages, constants).""",
    """v = R[R.author_th_flux.notna() & np.isfinite(R.sbmar) & R.dmar_valid]
ratio = v.sbmar / (v.author_th_flux * 10)
print(f"{len(v)} samples at {v.site_id.nunique()} sites: median ratio ours/authors = {ratio.median():.3f} "
      f"(10-90 %: {ratio.quantile(.1):.2f}-{ratio.quantile(.9):.2f})")
fig, ax = plt.subplots(figsize=(5, 4.5))
ax.scatter(v.author_th_flux * 10, v.sbmar, s=10, color='#257de0', alpha=0.6)
lim = [0.5, max(v.sbmar.max(), (v.author_th_flux*10).max()) * 1.2]
ax.plot(lim, lim, color='#666666', lw=0.8); ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel('authors\\' 230Th-normalised flux [g m$^{-2}$ a$^{-1}$]'); ax.set_ylabel('D3 v2 SBMAR [g m$^{-2}$ a$^{-1}$]')
ax.set_title('Recomputed vs published fluxes', loc='left')
fig.savefig(config.FIGURES / 'fig4_validation_vs_author_fluxes.png', bbox_inches='tight'); plt.show()""",
    """MD:The ~7 % lower values are expected: older studies used β230 = 2.67 × 10⁻⁵ dpm cm⁻³ ka⁻¹ (Francois et al., 2004)
instead of 2.562 × 10⁻⁵ (Costa et al., 2020) — this alone gives a factor 0.96 — plus small differences in the
lithogenic/authigenic corrections.""",
    "MD:## Ensemble overview including time coverage and resolution",
    "from paleodust import plots\nfig = plots.overview(S, R, config.FIGURES / 'fig2_ensemble_overview.png'); plt.show()",
])

# --------------------------------------------------------------------------- 05
nb("05_outputs_site_summaries_time_slices.ipynb", [
    """MD:# D3 v2 — Step 5: outputs — per-site summary sheets, time slices, D3-format tables, SQLite

* `07_Outputs/site_summaries/all_site_summaries.pdf` — one page per site (layout of the D3v1_01 example slide:
  map, metadata, resolution box plots, A/D/X sample depths, age model, SBMAR & EC profiles, DMAR time series with
  age and DMAR uncertainties); individual PDFs for every site with a reliable DMAR.
* `07_Outputs/figures/fig3_dmar_time_slices.png` — mean DMAR in the Late Holocene (0–5 ka) and LGM (18.5–23.5 ka).
* `03_Data/Processed/D3v2/D3_tables/<site>/` — per-site tables in exactly the D3v1_01 format
  (`info_table`, `DS_table`, `AS_table`, `age_model_table`, `XS_table`, `calc_table`).
* `03_Data/Processed/D3v2/paleodust_D3v2.sqlite` — all tables in one SQLite database (first step towards the
  thesis infrastructure).""",
    SETUP,
    "RERUN_SHEETS = False   # True regenerates all ~450 summary pages (≈10 min)\npipeline.step6_export()\nif RERUN_SHEETS:\n    pipeline.step7_figures()",
    "MD:## Example site sheets",
    """from paleodust import plots
S = pd.read_csv(P / 'sites.csv'); R = pd.read_csv(P / 'dmar.csv', low_memory=False)
A = pd.read_csv(P / 'a_samples.csv', low_memory=False); AM = pd.read_csv(P / 'age_models.csv', low_memory=False)
X = pd.read_csv(P / 'x_samples.csv', low_memory=False); DSt = pd.read_csv(P / 'datasets.csv')
for site in ['OC437-07_GC49', 'ODP 983' if 'ODP 983' in set(S.site_id) else S.loc[S.n_DMAR_reliable.idxmax(), 'site_id']]:
    fig = plots.site_summary(site, S, R, A, AM, X, DSt); plt.show()""",
    "MD:## Time slices (Late Holocene vs LGM)",
    "display(Image(config.FIGURES / 'fig3_dmar_time_slices.png'))",
    """both = S[(S.DMAR_LH_n > 0) & (S.DMAR_LGM_n > 0)].copy()
both['LGM_over_LH'] = both.DMAR_LGM_mean / both.DMAR_LH_mean
print(f"{len(both)} sites have both time slices; median LGM/Holocene DMAR ratio = {both.LGM_over_LH.median():.2f}")
both.groupby('basin').LGM_over_LH.agg(['count', 'median']).round(2)""",
    """MD:A glacial/interglacial ratio above 1 almost everywhere is the expected signal (glacial dust fluxes were
2–4× higher on global average; e.g. Kohfeld & Harrison 2001, Albani et al. 2015).""",
    "MD:## The SQLite database — example query",
    """import sqlite3
con = sqlite3.connect(P / 'paleodust_D3v2.sqlite')
q = '''SELECT s.basin, COUNT(DISTINCT d.site_id) AS sites, COUNT(*) AS samples,
          ROUND(AVG(d.dmar), 2) AS mean_dmar
       FROM dmar d JOIN sites s ON s.site_id = d.site_id
       WHERE d.dmar_reliable = 1 AND d.age_c BETWEEN 18.5 AND 23.5
       GROUP BY s.basin ORDER BY sites DESC'''
display(pd.read_sql(q, con)); con.close()""",
    "MD:## Files delivered",
    """for p in sorted(P.glob('*')):
    if p.is_file():
        print(f"{p.name:30s} {p.stat().st_size/1e6:7.2f} MB")
print('D3_tables/ :', len(list((P / 'D3_tables').iterdir())), 'site folders')
print('site summary PDFs:', len(list(config.SITE_SUMMARIES.glob('*.pdf'))))""",
])
print("notebooks written to", OUT)
