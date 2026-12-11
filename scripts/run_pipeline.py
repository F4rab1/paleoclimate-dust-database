"""Run the full D3 v2 workflow from the command line.

    conda activate paleodust
    python scripts/run_pipeline.py            # offline steps only (uses downloaded data)
    python scripts/run_pipeline.py --online   # also repeat search, linking and download on PANGAEA
"""
import argparse
import sys
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
warnings.filterwarnings("ignore")

from paleodust import pipeline  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--online", action="store_true", help="repeat PANGAEA search/link/download")
ap.add_argument("--no-sheets", action="store_true", help="skip the per-site summary PDFs")
args = ap.parse_args()

if args.online:
    pipeline.step1_search()
    pipeline.step2_link()
    pipeline.step3_download()
pipeline.step4_build()
pipeline.step5_dmar()
pipeline.step6_export()
if not args.no_sheets:
    pipeline.step7_figures()
