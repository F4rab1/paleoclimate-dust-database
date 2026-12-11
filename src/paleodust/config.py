"""Project paths and physical constants for the paleo-dust database (D3 v2).

All constants are documented with their source so that any value can be
changed in one place and the whole database recalculated.
"""
from pathlib import Path
import numpy as np

# --------------------------------------------------------------------------
# Paths (everything is relative to the Thesis_Work folder)
# --------------------------------------------------------------------------
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "03_Data"
RAW = DATA / "Raw" / "pangaea"
RAW_META = RAW / "metadata"          # one XML metadata file per PANGAEA dataset
RAW_TAB = RAW / "tab"                # one exact text download per PANGAEA dataset
INTERMEDIATE = DATA / "Intermediate"
PROCESSED = DATA / "Processed" / "D3v2"
OUTPUTS = ROOT / "07_Outputs"
FIGURES = OUTPUTS / "figures"
SITE_SUMMARIES = OUTPUTS / "site_summaries"

for _p in (RAW_META, RAW_TAB, INTERMEDIATE, PROCESSED, FIGURES, SITE_SUMMARIES):
    _p.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------------------------------
# PANGAEA access
# --------------------------------------------------------------------------
ES_URL = "https://ws.pangaea.de/es/pangaea/_search"
TAB_URL = "https://doi.pangaea.de/10.1594/PANGAEA.{id}?format=textfile"
USER_AGENT = "paleodust-d3v2/1.0 (academic research; python-requests)"
REQUEST_PAUSE_S = 0.25               # be polite to the server

# --------------------------------------------------------------------------
# Radioactive decay constants  [1/ka]
# --------------------------------------------------------------------------
HALF_LIFE_TH230_KA = 75.584          # Cheng et al. (2013), +-0.110 ka (2 sigma)
HALF_LIFE_U234_KA = 245.620          # Cheng et al. (2013)
LAMBDA230 = np.log(2) / HALF_LIFE_TH230_KA          # 0.0091706 /ka (as in D3v1_01)
LAMBDA230_RE = 0.110 / HALF_LIFE_TH230_KA           # relative error, as in D3v1_01
LAMBDA234 = np.log(2) / HALF_LIFE_U234_KA
U234_U238_SEAWATER = 1.1468          # Andersen et al. (2010), used by Costa et al. (2020) eq. 5b

# --------------------------------------------------------------------------
# 230Th production rate in the water column
# Costa et al. (2020) eq. 1d: 2.562e-5 +- 0.05e-5 dpm cm-3 ka-1
#   = 0.02562 dpm m-3 a-1  (D3v1_01 used 0.0255529 from Kienast et al. 2016)
# --------------------------------------------------------------------------
BETA230 = 0.02562                    # dpm / m3 / a
BETA230_RE = 0.0005 / 0.02562

# --------------------------------------------------------------------------
# Specific activities [dpm per gram of the pure nuclide]
#   A = lambda * N_A / M
# --------------------------------------------------------------------------
N_AVOGADRO = 6.02214076e23
MIN_PER_YEAR = 365.2422 * 24 * 60


def _specific_activity_dpm_per_g(half_life_years, molar_mass):
    lam_per_min = np.log(2) / (half_life_years * MIN_PER_YEAR)
    return lam_per_min * N_AVOGADRO / molar_mass


SA_TH232 = _specific_activity_dpm_per_g(1.40e10, 232.038)    # ~2.44e5 dpm/g
SA_U238 = _specific_activity_dpm_per_g(4.468e9, 238.051)     # ~7.46e5 dpm/g
SA_TH230 = _specific_activity_dpm_per_g(75584, 230.033)      # ~4.57e10 dpm/g
SA_U234 = _specific_activity_dpm_per_g(245620, 234.041)      # ~1.38e10 dpm/g
U238_MASS_FRACTION_NATURAL_U = 0.992742                      # natural U is 99.27 % 238U
TH232_MASS_FRACTION_NATURAL_TH = 1.0                         # natural Th is ~100 % 232Th

# --------------------------------------------------------------------------
# Dust content from 232Th (as in D3v1_01)
#   232Th concentration in dust/upper continental crust: 13 ppm,
#   relative error 3/10.7 (D3v1_01, after Taylor & McLennan / McGee et al.)
# --------------------------------------------------------------------------
TH232_IN_DUST = 13e-6                # g/g
TH232_IN_DUST_RE = 3 / 10.7

# --------------------------------------------------------------------------
# Lithogenic (238U/232Th) activity ratio, Costa et al. (2020) sect. 2.3.1
# after Henderson & Anderson (2003). Absolute error 0.1.
# --------------------------------------------------------------------------
LITH_RATIO = {"Atlantic": 0.6, "Pacific": 0.7, "Southern": 0.4,
              "Indian": 0.6, "Mediterranean": 0.6, "Arctic": 0.6}
LITH_RATIO_ABS_ERR = 0.1

# --------------------------------------------------------------------------
# Default uncertainties when a dataset does not provide any
#   (always flagged in the output tables, never silently used)
# --------------------------------------------------------------------------
DEFAULT_AGE_RE_2S = 0.10             # as in the D3v1_01 example (GeoB3722)
DEFAULT_ACTIVITY_RE_2S = 0.05        # flagged "assumed"

# Undated surface samples (core tops): treated as Late Holocene, as in Costa et al. (2020)
CORE_TOP_MAX_DEPTH_M = 0.05          # bottom of sample within the top 5 cm
CORE_TOP_AGE_KA = (0.0, 5.0)         # assumed age range (centre 2.5 ka, 2 sigma = 2.5 ka)

# Limits of applicability / reliability
MAX_AGE_TH_NORMALISATION_KA = 500.0  # ~6.6 half-lives of 230Th; beyond this 230Th_xs is unresolvable
MAX_DMAR_RE2S_RELIABLE = 1.0
MIN_TH230XS0 = 0.1                   # dpm/g; below this the 230Th excess is not resolvable         # 2-sigma relative error above 100 % -> 'not reliable'

# Time slices used e.g. by Costa et al. (2020)
TIME_SLICES = {"Late Holocene (0-5 ka)": (0.0, 5.0),
               "LGM (18.5-23.5 ka)": (18.5, 23.5)}
