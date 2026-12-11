# D3 v2 — Database of past dust deposition from marine sediments (PANGAEA)

Stage project: *Retrieval and organization of paleoclimate data from public repositories*.
This folder contains the data, code, notebooks and outputs that compile dust mass accumulation rates
(DMAR) from marine sediment cores on PANGAEA.

## Deliverables (as requested in "Data Science project – marine sediments")

| Deliverable | Where |
|---|---|
| Organised data files | `03_Data/Raw/pangaea/` (exact downloads), `03_Data/Intermediate/` (search/link logs), `03_Data/Processed/D3v2/` (standardised tables, per-site D3 tables, SQLite) |
| Notebooks | `02_Notebooks/D3v2/01…05_*.ipynb` (executed, with outputs) |
| Conda environment (yml) | `08_Environment/environment.yml` (minimal) and `environment_exact.yml` (exact versions) |
| **Process and cleaning decisions (start here)** | `07_Outputs/D3v2_Process_and_Decisions.pdf` (also `.docx`, `.md`) |
| Report (methods + results) | `07_Outputs/D3v2_report.md` |
| Figures and site summaries | `07_Outputs/figures/`, `07_Outputs/site_summaries/` |

## How to reproduce

```bash
conda env create -f 08_Environment/environment.yml      # creates env "paleodust"
conda activate paleodust
python -m ipykernel install --user --name paleodust      # makes the env visible to Jupyter
# then open and run the notebooks in 02_Notebooks/D3v2 in order (01 → 05), or:
python scripts/run_pipeline.py            # offline: rebuild everything from the downloaded files
python scripts/run_pipeline.py --online   # also repeat the PANGAEA search, linking and download
```

## Workflow

| Step | Notebook | Code | Output |
|---|---|---|---|
| 1. Search PANGAEA for D-Samples and classify them | `01_search_and_classify` | `pipeline.step1_search`, `classify.py` | `Intermediate/01_*.csv` |
| 2. Find A/X-Samples of the same cores; download | `02_link_and_download` | `step2_link`, `step3_download` | `Raw/pangaea/`, `Intermediate/02_*, 03_*` |
| 3. Harmonise into standard tables; describe the sites | `03_harmonize_database` | `harmonize.py`, `database.py` | `Processed/D3v2/*.csv` |
| 4. Ages, 230Th normalisation, DMAR with uncertainties | `04_dmar_calculation` | `dmar.py` | `Processed/D3v2/dmar.csv` |
| 5. Site sheets, time slices, D3 tables, SQLite | `05_outputs_site_summaries_time_slices` | `plots.py`, `step6/7` | `07_Outputs/`, `D3_tables/`, `.sqlite` |

Code lives in the package `src/paleodust/`; constants (decay constants, β230, lithogenic ratios, 232Th in
dust, QC thresholds) are all in `src/paleodust/config.py`.

## Folder map

```
00_Project_Management/  work log, material inventory, questions for the supervisor
01_Project_Proposal/    stage + thesis proposal
02_Notebooks/           D3v2/ (this work), D3v1_01/ (original), IRD/, Atlantic sediment cores/
03_Data/Raw/            exact downloads (never modified) — pangaea/tab, pangaea/metadata, data_tables
03_Data/Intermediate/   search hits, classification, site↔dataset links, download log
03_Data/Processed/      D3v2/ standardised database; lippold_2024_* (earlier exploration)
04_Papers/              Costa et al. 2020, Kienast et al. 2016
05_Project_Instructions/ project briefs (marine sediments, IRD)
06_Previous_Projects/   marine_sediments-main (earlier student pipeline)
07_Outputs/             figures, site summaries, report
08_Environment/         conda environment files
src/paleodust/          python package; scripts/ command-line runners
```
