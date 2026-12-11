"""Recognise PANGAEA parameters and classify datasets into D / A / X samples.

D-Samples (dust):  230Th, 232Th, 238U   (or 230Th_xs / 230Th_xs0 + 232Th)
A-Samples (age):   age model (depth-age), dated ages (14C, calibrated), d18O
X-Samples (size):  grain size / particle size distributions
"""
from __future__ import annotations

import re

import numpy as np

from . import config

# ---------------------------------------------------------------------------
# Units
# ---------------------------------------------------------------------------
# activity units -> dpm/g
ACTIVITY_UNITS = {
    "dpm/g": 1.0, "dpm/kg": 1e-3, "dpm/mg": 1e3,
    "bq/kg": 0.06, "mbq/g": 0.06, "bq/g": 60.0, "mbq/kg": 6e-5,
}
# mass-concentration units -> g/g
MASS_UNITS = {
    "mg/kg": 1e-6, "µg/g": 1e-6, "ug/g": 1e-6, "ppm": 1e-6, "mg/g": 1e-3, "%": 1e-2,
    "µg/kg": 1e-9, "ug/kg": 1e-9, "ng/g": 1e-9, "ppb": 1e-9,
    "ng/kg": 1e-12, "pg/g": 1e-12, "fg/g": 1e-15,
}
# dpm/g per (g nuclide / g sediment)
SPECIFIC_ACTIVITY = {
    "th230": config.SA_TH230,
    "th232": config.SA_TH232 * config.TH232_MASS_FRACTION_NATURAL_TH,
    "u238": config.SA_U238 * config.U238_MASS_FRACTION_NATURAL_U,
    "u234": config.SA_U234,
    "u_auth": config.SA_U238 * config.U238_MASS_FRACTION_NATURAL_U,
}


def unit_factor(var: str, unit: str | None):
    """Factor converting a value in `unit` to dpm/g for variable `var`.

    Returns (factor, kind) with kind 'activity' or 'mass'; (None, None) if unsupported.
    """
    if unit is None:
        return None, None
    u = unit.strip().lower().replace("μ", "µ")
    if u in ACTIVITY_UNITS:
        return ACTIVITY_UNITS[u], "activity"
    if u in MASS_UNITS and var in SPECIFIC_ACTIVITY:
        return MASS_UNITS[u] * SPECIFIC_ACTIVITY[var], "mass"
    return None, None


def depth_factor(unit):
    u = (unit or "m").strip().lower()
    return {"m": 1.0, "cm": 0.01, "mm": 0.001, "mcd": 1.0, "mbsf": 1.0, "rmcd": 1.0}.get(u)


def age_factor(unit):
    """Factor to convert an age to ka BP. Returns None for unsupported (e.g. AD/CE)."""
    u = (unit or "ka").strip().lower()
    return {"ka bp": 1.0, "ka": 1.0, "kyr": 1.0, "a bp": 1e-3, "a": 1e-3, "yr bp": 1e-3,
            "ma": 1e3, "ka bp (calibrated)": 1.0}.get(u)


# ---------------------------------------------------------------------------
# Parameter recognition
# ---------------------------------------------------------------------------
_ERR_SUFFIX = re.compile(
    r"(?:,\s*|\s+)(standard deviation|standard error|error|uncertainty|std dev|1 sigma|2 sigma|"
    r"error, relative|relative error|standard deviation, relative|error to older|error to younger)$",
    re.I)

D_NAMES = {
    "th230": [r"thorium-230", r"thorium-230, total", r"230th", r"th-230"],
    "th232": [r"thorium-232", r"thorium-232, total", r"232th", r"th-232", r"thorium"],
    "u238": [r"uranium-238", r"uranium-238, total", r"238u", r"u-238", r"uranium"],
    "u234": [r"uranium-234"],
    "th230xs": [r"thorium-230 excess", r"thorium-230, excess", r"230th excess", r"230thxs"],
    "th230xs0": [r"thorium-230 excess, decay-corrected", r"thorium-230 excess, decay corrected",
                 r"thorium-230 excess, initial", r"thorium-230 excess, at time of deposition",
                 r"thorium-230 excess, decay-corrected to time of deposition"],
    "u_auth": [r"uranium, authigenic", r"uranium-238, authigenic", r"authigenic uranium"],
}
# 'thorium' / 'uranium' (element) only accepted with mass units
ELEMENT_ONLY = {"thorium": "th232", "uranium": "u238"}

_D_LOOKUP = {}
for var, names in D_NAMES.items():
    for n in names:
        _D_LOOKUP[n] = var


def split_error(name: str):
    """'Thorium-230, standard deviation' -> ('Thorium-230', 'standard deviation')."""
    m = _ERR_SUFFIX.search(name)
    if not m:
        return name, None
    return name[:m.start()].strip(), m.group(1).lower()


def sigma_level(comment: str | None, name: str = "") -> int:
    """Infer whether an error is 1 or 2 sigma from a column comment (default: 1)."""
    s = f"{comment or ''} {name}".lower()
    if re.search(r"2\s*(σ|sigma|s\.?d|se|s\.e|std)|2-sigma|95\s*%|2sd|2se|±2", s):
        return 2
    return 1


def recognise(param: dict) -> dict | None:
    """Map one PANGAEA parameter (dict with name/unit/comment) to a standard variable.

    Returns {'var': ..., 'role': 'value'|'err_abs'|'err_rel', 'sigma': 1|2, ...} or None.
    """
    name = (param.get("name") or "").strip()
    unit = param.get("unit")
    low = name.lower()
    base, err = split_error(name)
    base_low = base.lower()

    # ---- depth & event
    if low in ("event label", "event"):
        return {"var": "event", "role": "value"}
    if low in ("depth, sediment/rock", "depth sed"):
        return {"var": "depth", "role": "value", "factor": depth_factor(unit)}
    if low in ("depth, top/min", "depth, sediment/rock, top/minimum", "depth, top"):
        return {"var": "depth_top", "role": "value", "factor": depth_factor(unit)}
    if low in ("depth, bottom/max", "depth, sediment/rock, bottom/maximum", "depth, bottom"):
        return {"var": "depth_bot", "role": "value", "factor": depth_factor(unit)}
    if low == "depth, composite" or low == "depth, composite, top":
        return {"var": "depth_comp", "role": "value", "factor": depth_factor(unit)}
    if low in ("sample label", "sample code/label", "sample id", "sample, optional label"):
        return {"var": "sample_label", "role": "value"}
    if low in ("depth, water", "depth water equivalent", "elevation"):
        return {"var": "water_depth", "role": "value"}

    # ---- D-Samples
    is_rel = err is not None and ("relative" in err or (unit or "").strip() == "%")
    var = _D_LOOKUP.get(base_low)
    if var in ("th232", "u238") and base_low in ELEMENT_ONLY:
        # element concentration: only accepted with mass units
        if err is None and (unit or "").strip().lower().replace("μ", "µ") not in MASS_UNITS:
            return None
    if var is not None:
        if err is None:
            f, kind = unit_factor(var, unit)
            if f is None:
                return None  # e.g. dpm/m**3 (seawater) or unknown unit
            return {"var": var, "role": "value", "factor": f, "unit_kind": kind}
        if err in ("error to older", "error to younger"):
            return None
        return {"var": var, "role": "err_rel" if is_rel else "err_abs",
                "sigma": sigma_level(param.get("comment"), name), "unit": unit}

    # ---- authors' 230Th-normalised mass flux (useful for cross-checks)
    if base_low in ("thorium-230, flux normalized", "mass accumulation rate, 230th normalized",
                    "accumulation rate, mass, thorium-230 normalized"):
        if err is None:
            return {"var": "author_th_flux", "role": "value", "unit": unit}
        return None

    # ---- A-Samples: ages
    if base_low in ("age", "age model", "age model, optional", "calendar age", "age, calendar",
                    "age, calibrated", "age, calendar years", "median probability age", "age, mean"):
        if err is None:
            return {"var": "age", "role": "value", "factor": age_factor(unit), "unit": unit}
        if err in ("error to older", "error to younger"):
            return {"var": "age", "role": "err_asym", "factor": age_factor(unit)}
        return {"var": "age", "role": "err_rel" if is_rel else "err_abs",
                "sigma": sigma_level(param.get("comment"), name), "factor": age_factor(unit)}
    if base_low in ("age, minimum/young", "calendar age, minimum/young"):
        return {"var": "age_min", "role": "value", "factor": age_factor(unit)}
    if base_low in ("age, maximum/old", "calendar age, maximum/old"):
        return {"var": "age_max", "role": "value", "factor": age_factor(unit)}
    if re.match(r"^age, (dated|14c|radiocarbon)", base_low) and "material" not in base_low \
            and "comment" not in base_low and "reservoir" not in base_low:
        kind = "age_14c" if ("14c" in base_low or "radiocarbon" in base_low) else "age_dated"
        if "range" in base_low:
            return None
        if err in ("error to older", "error to younger"):
            return {"var": kind, "role": "err_asym", "factor": age_factor(unit)}
        if err is None:
            return {"var": kind, "role": "value", "factor": age_factor(unit), "unit": unit}
        return {"var": kind, "role": "err_rel" if is_rel else "err_abs",
                "sigma": sigma_level(param.get("comment"), name), "factor": age_factor(unit)}
    if base_low in ("age, dated material", "dated material"):
        return {"var": "dated_material", "role": "value"}
    if "δ18o" in low or "delta 18o" in low or "d18o" in low:
        if err is not None or "water" in low or "seawater" in low or "ice volume" in low \
                or "residual" in low or "ivc" in low or "δ18osw" in low:
            return None
        return {"var": "d18o", "role": "value", "species": base, "unit": unit}

    # ---- X-Samples: grain size
    if re.match(r"^(grain size|size fraction|particle size|sand|silt|clay|"
                r"lithogenic, grain size|terrigenous, grain size|mean grain size|"
                r"median, grain size|mode, grain size|sortable silt|sortable-silt|mud)\b", low) and err is None:
        label = name + (f" [{param['comment']}]" if param.get("comment") else "")
        return {"var": "grain_size", "role": "value", "unit": unit, "label": label}
    return None


def summarise_parameters(params: list[dict]) -> dict:
    """Summarise which standard variables a dataset contains (from metadata only)."""
    found = {}
    for p in params:
        r = recognise(p)
        if r and r["role"] == "value":
            found.setdefault(r["var"], []).append(p["name"])
    return found


# Words in titles that identify archives or matrices that are NOT marine sediment
NON_SEDIMENT_WORDS = re.compile(
    r"\b(corals?|porites|microatolls?|sponges?|ceratoporella|reefs?|speleothems?|stalagmites?|"
    r"stalactites?|seawater|sea water|water column|dissolved|particulate|sediment traps?|traps?|"
    r"porewaters?|pore waters?|ice cores?|lakes?|loess|peat|basalts?|lavas?|volcanic rocks?|"
    r"zircons?|nodules?|ferromanganese|crusts?|hydrothermal|molluscs?|shells?|teeth|tooth|bones?|"
    r"travertines?|tufas?|groundwaters?|rivers?|soils?|islands? features?|beach(es)?)\b",
    re.I)


# Datasets excluded after manual inspection of title/abstract (documented reasons)
MANUAL_EXCLUDE = {
    927589: "U/Th dating of Holocene reef/microatoll features (corals), French Polynesia",
    807125: "U/Th ages of cold-water corals from Galway Mound",
    698980: "powdery material around ferromanganese plates (not sediment)",
    816011: "Mn deposits (DSDP 54-424)",
    816012: "hydrothermal nontronitic clay",
    737081: "metalliferous (hydrothermal) sediments, 232Th not a dust tracer",
    759103: "metalliferous (hydrothermal) sediments, 232Th not a dust tracer",
    753761: "laboratory particle-size fractions, not bulk down-core samples",
    911542: "laboratory leaching experiment",
}


def classify_dataset(meta: dict) -> dict:
    """Decide whether a dataset contains D-, A- and/or X-samples (metadata only)."""
    found = summarise_parameters(meta["parameters"])
    has = {k: k in found for k in
           ("th230", "th232", "u238", "u234", "th230xs", "th230xs0", "u_auth", "age",
            "age_dated", "age_14c", "d18o", "grain_size", "depth", "depth_top", "depth_bot",
            "depth_comp")}
    has_depth = has["depth"] or has["depth_top"] or has["depth_bot"] or has["depth_comp"]
    # a D-sample must be locatable in the core: by depth, by age, or at least by a sample label
    locatable = has_depth or has["age"] or "sample_label" in found
    raw_triplet = has["th230"] and has["th232"] and has["u238"]
    xs_pair = (has["th230xs"] or has["th230xs0"]) and has["th232"]

    elevs = [e["elevation_m"] for e in meta["events"] if e["elevation_m"] is not None]
    below_sea = bool(elevs) and np.nanmedian(elevs) < 0
    title = meta.get("title") or ""
    non_sed = bool(NON_SEDIMENT_WORDS.search(title))
    water_profile = (meta.get("elevation_name") or "").upper() == "DEPTH, WATER"

    reasons = []
    if not (raw_triplet or xs_pair):
        reasons.append("missing Th230/Th232/U238 (or Th230xs+Th232) in sediment units")
    if not locatable:
        reasons.append("no sediment depth, age or sample label")
    if water_profile and not (raw_triplet or xs_pair):
        reasons.append("water-column profile")
    if non_sed:
        reasons.append("title indicates non-marine-sediment archive")
    if elevs and not below_sea:
        reasons.append("event above sea level")

    if meta.get("id") in MANUAL_EXCLUDE:
        reasons.append("manual: " + MANUAL_EXCLUDE[meta["id"]])
    is_d = not reasons
    near_miss = (not is_d) and has["th230"] and not non_sed and (has["th232"] or has["u238"]) \
        and not (elevs and not below_sea)
    is_a = has_depth and (has["age"] or has["age_dated"] or has["age_14c"] or has["d18o"])
    is_x = has_depth and has["grain_size"]
    return {
        "is_D": is_d, "is_A": is_a, "is_X": is_x,
        "D_raw_triplet": raw_triplet, "D_xs_pair": xs_pair,
        "reject_reason": "; ".join(reasons) if reasons else None,
        "near_miss": near_miss,
        **{f"has_{k}": v for k, v in has.items()},
        "variables_found": "; ".join(sorted(found)),
    }
