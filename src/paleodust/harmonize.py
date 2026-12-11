"""Harmonise downloaded PANGAEA tables into the standard D3 v2 tables.

Conventions of the standardised tables
--------------------------------------
* depths in metres below sea floor, ages in ka BP
* activities in dpm/g; uncertainties stored as ABSOLUTE 1-sigma values (column suffix `_sd`)
  - PANGAEA "standard deviation/error" columns are taken as 1 sigma unless the column
    comment states 2 sigma (then divided by 2)
  - relative errors (%) are converted to absolute values
* every assumption is flagged in a dedicated column
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from . import classify, config, pangaea

D_VARS = ["th230", "th232", "u238", "u234", "th230xs", "th230xs0", "u_auth"]
# when several columns map to the same variable, prefer isotope-specific + activity columns
_ELEMENT_NAMES = {"thorium", "uranium"}


def _num(s):
    return pd.to_numeric(s, errors="coerce")


def _single_event_label(header):
    ev = header.get("Event(s)")
    if not ev:
        return None
    return ev[0].split(" * ")[0].strip()


def standardize_dataset(ds_id: int):
    """Parse one downloaded dataset into a per-row table of standard variables.

    Returns dict with:
      'rows'  : DataFrame, one row per data row, standard columns (see module doc)
      'd18o'  : long DataFrame of d18O values
      'xs'    : long DataFrame of grain-size variables
      'units' : dict var -> original unit (for provenance)
    or None if the file is not available.
    """
    path = config.RAW_TAB / f"{ds_id}.tab"
    if not path.exists():
        return None
    header, cols, data = pangaea.read_tab(path)
    rec = [classify.recognise(c) for c in cols]

    out = pd.DataFrame(index=data.index)
    units, chosen = {}, {}

    # ---- event label
    ev_cols = [i for i, r in enumerate(rec) if r and r["var"] == "event"]
    meta_p = config.RAW_META / f"{ds_id}.xml"
    meta_labels = []
    if meta_p.exists():
        meta_labels = [e["event_label"] for e in pangaea.parse_metadata(meta_p.read_text())["events"]]
    if ev_cols:
        out["event_label"] = data[ev_cols[0]].astype(str).str.strip()
    elif len(meta_labels) == 1:
        out["event_label"] = meta_labels[0]
    else:
        lab = _single_event_label(header)
        out["event_label"] = lab.split(" (")[0] if lab else None

    # ---- simple numeric variables (depth, sample label, water depth)
    for var in ("depth", "depth_top", "depth_bot", "depth_comp"):
        idx = [i for i, r in enumerate(rec) if r and r["var"] == var and r.get("factor")]
        if idx:
            out[var] = _num(data[idx[0]]) * rec[idx[0]]["factor"]
    idx = [i for i, r in enumerate(rec) if r and r["var"] == "sample_label"]
    if idx:
        out["sample_label"] = data[idx[0]]
    idx = [i for i, r in enumerate(rec) if r and r["var"] == "water_depth"]
    if idx:
        out["water_depth_col"] = _num(data[idx[0]]).abs()

    # ---- D-variables with their errors
    for var in D_VARS:
        vals = [i for i, r in enumerate(rec) if r and r["var"] == var and r["role"] == "value"]
        if not vals:
            continue
        # preference: isotope-named before element-named, activity before mass units
        vals.sort(key=lambda i: (cols[i]["name"].lower() in _ELEMENT_NAMES,
                                 rec[i].get("unit_kind") != "activity", i))
        i = vals[0]
        f = rec[i]["factor"]
        out[var] = _num(data[i]) * f
        units[var] = cols[i]["unit"]
        chosen[var] = cols[i]["name"]
        # the error column belongs to the chosen value column: same base name
        base = cols[i]["name"].lower()
        errs = [j for j, r in enumerate(rec) if r and r["var"] == var and r["role"] in ("err_abs", "err_rel")
                and classify.split_error(cols[j]["name"])[0].lower() == base]
        if errs:
            j = errs[0]
            e = _num(data[j])
            if rec[j]["role"] == "err_rel":
                e = e / 100.0 * out[var]
            else:
                e = e * f
            e = e / rec[j].get("sigma", 1)
            out[f"{var}_sd"] = e
            out[f"{var}_err_sigma_stated"] = rec[j].get("sigma", 1)

    # ---- ages (age model values) published with the data
    for var in ("age", "age_dated", "age_14c"):
        vals = [i for i, r in enumerate(rec) if r and r["var"] == var and r["role"] == "value"
                and r.get("factor")]
        if not vals:
            continue
        i = vals[0]
        f = rec[i]["factor"]
        out[var] = _num(data[i]) * f
        units[var] = cols[i]["unit"]
        base = classify.split_error(cols[i]["name"])[0].lower()
        errs = [j for j, r in enumerate(rec) if r and r["var"] == var and r["role"] in ("err_abs", "err_rel")]
        asym = [j for j, r in enumerate(rec) if r and r["var"] == var and r["role"] == "err_asym"]
        if errs:
            j = errs[0]
            e = _num(data[j])
            if rec[j]["role"] == "err_rel":
                e = e / 100.0 * out[var]
            else:
                e = e * (rec[j].get("factor") or f)
            out[f"{var}_sd"] = e / rec[j].get("sigma", 1)
        elif len(asym) == 2:
            fa = rec[asym[0]].get("factor") or f
            out[f"{var}_sd"] = (_num(data[asym[0]]).abs() + _num(data[asym[1]]).abs()) / 2 * fa
    # age range given as min/max -> centre and half range (taken as 2 sigma)
    amin = [i for i, r in enumerate(rec) if r and r["var"] == "age_min" and r.get("factor")]
    amax = [i for i, r in enumerate(rec) if r and r["var"] == "age_max" and r.get("factor")]
    if amin and amax and "age" not in out:
        lo = _num(data[amin[0]]) * rec[amin[0]]["factor"]
        hi = _num(data[amax[0]]) * rec[amax[0]]["factor"]
        out["age"] = (lo + hi) / 2
        out["age_sd"] = (hi - lo) / 4
    idx = [i for i, r in enumerate(rec) if r and r["var"] == "dated_material"]
    if idx:
        out["dated_material"] = data[idx[0]]

    # ---- authors' 230Th-normalised flux (cross-check only)
    idx = [i for i, r in enumerate(rec) if r and r["var"] == "author_th_flux"]
    if idx:
        out["author_th_flux"] = _num(data[idx[0]])
        units["author_th_flux"] = cols[idx[0]]["unit"]

    # ---- d18O (long format)
    d18 = []
    for i, r in enumerate(rec):
        if r and r["var"] == "d18o":
            v = _num(data[i])
            m = v.notna()
            if m.any():
                d18.append(pd.DataFrame({"row": data.index[m], "species": r["species"],
                                         "unit": cols[i]["unit"], "value": v[m]}))
    d18 = pd.concat(d18) if d18 else pd.DataFrame(columns=["row", "species", "unit", "value"])

    # ---- grain size (long format)
    xs = []
    for i, r in enumerate(rec):
        if r and r["var"] == "grain_size":
            v = _num(data[i])
            m = v.notna()
            if m.any():
                xs.append(pd.DataFrame({"row": data.index[m], "variable": r["label"],
                                        "unit": cols[i]["unit"], "value": v[m]}))
    xs = pd.concat(xs) if xs else pd.DataFrame(columns=["row", "variable", "unit", "value"])

    out["dataset_id"] = ds_id
    out["row"] = data.index
    return {"rows": out, "d18o": d18, "xs": xs, "units": units, "chosen": chosen}


# ---------------------------------------------------------------------------
# Site attributes
# ---------------------------------------------------------------------------
def ocean_basin(lat, lon):
    """Coarse ocean basin from coordinates (used only to pick the lithogenic U/Th ratio)."""
    if lat is None or lon is None or np.isnan(lat) or np.isnan(lon):
        return None
    if lat <= -40:
        return "Southern"
    if lat >= 66 and not (-45 < lon < 20 and lat < 72):
        return "Arctic"
    if 30 <= lat <= 47 and -5.6 <= lon <= 42:
        return "Mediterranean"
    if 20 <= lon <= 147 and lat < 30:
        if lon > 100 and lat > -10 and not (lon < 130 and -10 < lat < 0 and lon < 120):
            # SE Asian seas and western Pacific
            return "Pacific" if lon > 105 or lat > 5 else "Indian"
        if lon > 129 and lat < -10:
            return "Pacific" if lon > 147 else "Indian"
        return "Indian"
    if lon >= 147 or lon <= -70:
        # American side: Caribbean / Gulf of Mexico belong to the Atlantic
        if -100 <= lon <= -70 and 8 <= lat <= 32:
            if lon > -84 or lat > 17:
                return "Atlantic"
        if lon > -70:
            return "Atlantic"
        if lon <= -70 and lat > 50 and lon > -100:
            return "Atlantic"  # Hudson Bay / Labrador
        if -82 < lon <= -70 and lat < -50:
            return "Southern"
        return "Pacific"
    if 100 <= lon < 147 and lat >= 30:
        return "Pacific"
    return "Atlantic"


def normalise_label(label: str) -> str:
    """Normalised core label used to detect the same core reported under slightly different labels."""
    return re.sub(r"[^A-Z0-9]", "", str(label).upper())
