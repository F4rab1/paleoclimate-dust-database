"""Build the standardised D3 v2 tables (sites, D/A/X samples, age models).

Output (03_Data/Processed/D3v2):
  datasets.csv      every PANGAEA dataset used, with its role (D/A/X) and references
  sites.csv         one row per site (core), metadata + sample-type availability
  d_samples.csv     dust samples: depths, 230Th/232Th/238U (+derived) activities, 1-sigma errors
  a_samples.csv     age samples: dated ages (14C, other) and d18O vs depth
  age_models.csv    all published depth-age series per site (one flagged as selected)
  x_samples.csv     size samples (grain size), long format
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from tqdm.auto import tqdm

from . import config, harmonize, pangaea

D_COLS = ["th230", "th232", "u238", "u234", "th230xs", "th230xs0", "u_auth"]
ASSUMED_HALF_THICKNESS_M = 0.005   # 1-cm slice when only the sample centre depth is reported


def _load_meta(ds_id):
    p = config.RAW_META / f"{ds_id}.xml"
    return pangaea.parse_metadata(p.read_text()) if p.exists() else None


def _standardize_all(ids):
    out = {}
    for i in tqdm(sorted(set(int(x) for x in ids)), desc="standardise"):
        try:
            r = harmonize.standardize_dataset(i)
        except Exception as exc:  # noqa: BLE001
            print(f"  ! dataset {i}: {exc}")
            r = None
        if r is not None:
            out[i] = r
    return out


def _depths(df):
    """Centre/top/bottom depth with flags on how they were obtained."""
    d = df.get("depth")
    top, bot = df.get("depth_top"), df.get("depth_bot")
    comp = df.get("depth_comp")
    centre = d if d is not None else pd.Series(np.nan, index=df.index)
    if top is not None and bot is not None:
        centre = centre.fillna((top + bot) / 2)
    if comp is not None:
        centre = centre.fillna(comp)
    has_interval = (top is not None and bot is not None)
    t = top if top is not None else pd.Series(np.nan, index=df.index)
    b = bot if bot is not None else pd.Series(np.nan, index=df.index)
    flag = np.where(t.notna() & b.notna(), "reported", "assumed 1 cm slice")
    t = t.fillna(centre - ASSUMED_HALF_THICKNESS_M).clip(lower=0)
    b = b.fillna(centre + ASSUMED_HALF_THICKNESS_M)
    flag = np.where(centre.isna(), "no depth", flag)
    return centre, t, b, flag


def build(verbose=True):
    cand = pd.read_csv(config.INTERMEDIATE / "01_candidate_datasets.csv")
    linked = pd.read_csv(config.INTERMEDIATE / "02_linked_datasets.csv")
    links = pd.read_csv(config.INTERMEDIATE / "02_site_dataset_links.csv")
    dl = pd.read_csv(config.INTERMEDIATE / "03_download_log.csv")
    ok_ids = set(dl.loc[dl.status.isin(["ok", "cached"]), "dataset_id"].astype(int))

    d_ids = set(cand.loc[cand.is_D, "dataset_id"].astype(int))
    a_ids = set(linked.loc[linked.is_A, "dataset_id"].astype(int))
    x_ids = set(linked.loc[linked.is_X, "dataset_id"].astype(int))
    std = _standardize_all((d_ids | a_ids | x_ids) & ok_ids)

    # ------------------------------------------------------------------ D-samples
    drows = []
    for i in sorted(d_ids):
        if i not in std:
            continue
        r = std[i]["rows"].copy()
        present = [c for c in D_COLS if c in r]
        r = r[r[present].notna().any(axis=1)]
        if r.empty:
            continue
        r["units_original"] = "; ".join(f"{k}={v}" for k, v in std[i]["units"].items())
        drows.append(r)
    D = pd.concat(drows, ignore_index=True)
    D["depth_m"], D["depth_top_m"], D["depth_bot_m"], D["depth_interval"] = _depths(D)
    D = D.rename(columns={"event_label": "site_id", "age": "age_pub_ka", "age_sd": "age_pub_sd_ka"})
    D["sample_id"] = D.dataset_id.astype(str) + "_" + D.row.astype(str)
    for c in D_COLS:
        if c not in D:
            D[c] = np.nan
        if f"{c}_sd" not in D:
            D[f"{c}_sd"] = np.nan
    D = _flag_duplicates(D)
    keep = (["sample_id", "site_id", "dataset_id", "sample_label", "depth_m", "depth_top_m",
             "depth_bot_m", "depth_interval", "age_pub_ka", "age_pub_sd_ka"]
            + [x for c in D_COLS for x in (c, f"{c}_sd")]
            + ["author_th_flux", "water_depth_col", "units_original", "duplicate_of"])
    D = D[[c for c in keep if c in D]]
    D = D[D.site_id.notna() & (D.site_id != "nan")]
    # sample-level D criterion (project brief): 230Th+232Th+238U, or 230Th_xs(0)+232Th
    crit = (D[["th230", "th232", "u238"]].notna().all(axis=1)
            | ((D.th230xs.notna() | D.th230xs0.notna()) & D.th232.notna()))
    pd.DataFrame({"reason": ["sample lacks 230Th+232Th+238U and 230Th_xs+232Th"],
                  "n_samples_dropped": [int((~crit).sum())],
                  "n_sites_dropped": [int(D.site_id.nunique() - D[crit].site_id.nunique())]}
                 ).to_csv(config.INTERMEDIATE / "04_incomplete_samples_dropped.csv", index=False)
    D = D[crit]

    # ------------------------------------------------------------------ sites
    site_ids = sorted(D.site_id.unique())
    S = _site_table(site_ids, D, d_ids, links)

    # ------------------------------------------------------------------ A-samples + age models
    arows, amodels = [], []
    site_set = set(site_ids)
    lk = links[links.event_label.isin(site_set)]
    for i in sorted((a_ids | d_ids) & set(std)):
        rows = std[i]["rows"]
        rows = rows[rows.event_label.isin(site_set)]
        if rows.empty:
            continue
        meta = _load_meta(i)
        title = (meta or {}).get("title") or ""
        c, t, b, flag = _depths(rows)
        if "age" in rows and rows["age"].notna().sum() >= 2:
            am = pd.DataFrame({"site_id": rows.event_label, "dataset_id": i, "depth_m": c,
                               "age_ka": rows["age"],
                               "age_sd_ka": rows["age_sd"] if "age_sd" in rows else np.nan,
                               "is_D_dataset": i in d_ids, "title": title})
            amodels.append(am.dropna(subset=["age_ka"]))
        for var in ("age_dated", "age_14c"):
            if var in rows and rows[var].notna().any():
                is14c = var == "age_14c" or any(w in title.lower() for w in
                                                ("14c", "radiocarbon", "ams", "c-14"))
                a = pd.DataFrame({"site_id": rows.event_label, "dataset_id": i,
                                  "type": "14C" if is14c else "dated age",
                                  "depth_m": c, "depth_top_m": t, "depth_bot_m": b,
                                  "value": rows[var], "unit": "ka",
                                  "sd": rows.get(f"{var}_sd", np.nan),
                                  "label": rows.get("dated_material", None), "title": title})
                arows.append(a.dropna(subset=["value"]))
        d18 = std[i]["d18o"]
        if len(d18):
            d18 = d18[d18.row.isin(rows.row)]
            if len(d18):
                base = pd.DataFrame({"row": rows.row, "site_id": rows.event_label, "depth_m": c,
                                     "depth_top_m": t, "depth_bot_m": b})
                d18 = d18.merge(base, on="row")
                arows.append(pd.DataFrame({"site_id": d18.site_id, "dataset_id": i, "type": "d18O",
                                           "depth_m": d18.depth_m, "depth_top_m": d18.depth_top_m,
                                           "depth_bot_m": d18.depth_bot_m, "value": d18.value,
                                           "unit": d18.unit, "sd": np.nan, "label": d18.species,
                                           "title": title}))
    A = pd.concat(arows, ignore_index=True) if arows else pd.DataFrame()
    AM = pd.concat(amodels, ignore_index=True) if amodels else pd.DataFrame()
    AM = _select_age_models(AM, D)

    # ------------------------------------------------------------------ X-samples
    xrows = []
    for i in sorted(x_ids & set(std)):
        xs = std[i]["xs"]
        rows = std[i]["rows"]
        rows = rows[rows.event_label.isin(site_set)]
        if xs.empty or rows.empty:
            continue
        c, t, b, _ = _depths(rows)
        base = pd.DataFrame({"row": rows.row, "site_id": rows.event_label, "depth_m": c,
                             "depth_top_m": t, "depth_bot_m": b})
        x = xs.merge(base, on="row")
        x["dataset_id"] = i
        xrows.append(x.drop(columns="row"))
    X = pd.concat(xrows, ignore_index=True) if xrows else pd.DataFrame()

    # ------------------------------------------------------------------ availability per site
    S = _availability(S, D, A, AM, X)

    # ------------------------------------------------------------------ datasets table
    used = set(D.dataset_id) | set(A.dataset_id if len(A) else []) | set(AM.dataset_id if len(AM) else []) \
        | set(X.dataset_id if len(X) else [])
    allmeta = pd.concat([cand, linked]).drop_duplicates("dataset_id")
    DS = allmeta[allmeta.dataset_id.isin(used)].copy()
    DS["role_D"] = DS.dataset_id.isin(set(D.dataset_id))
    DS["role_A"] = DS.dataset_id.isin(set(A.dataset_id if len(A) else []) | set(AM.dataset_id if len(AM) else []))
    DS["role_X"] = DS.dataset_id.isin(set(X.dataset_id if len(X) else []))
    DS = DS[["dataset_id", "doi", "title", "authors", "first_author", "year", "pub_doi",
             "pub_first_author", "pub_year", "parent_doi", "n_events", "role_D", "role_A", "role_X",
             "variables_found"]]

    out = config.PROCESSED
    DS.to_csv(out / "datasets.csv", index=False)
    S.to_csv(out / "sites.csv", index=False)
    D.to_csv(out / "d_samples.csv", index=False)
    A.to_csv(out / "a_samples.csv", index=False)
    AM.to_csv(out / "age_models.csv", index=False)
    X.to_csv(out / "x_samples.csv", index=False)
    if verbose:
        print(f"sites: {len(S)} | D-samples: {len(D)} ({D.duplicate_of.isna().sum()} unique) | "
              f"A-samples: {len(A)} | age-model points: {len(AM)} | X-sample values: {len(X)} | "
              f"datasets used: {len(DS)}")
    return {"datasets": DS, "sites": S, "d": D, "a": A, "age_models": AM, "x": X}


# ---------------------------------------------------------------------------
def _flag_duplicates(D):
    """Flag D-samples reported twice (same site, same depth, same 232Th/230Th) in two datasets.

    The sample kept is the one from the dataset with the most raw variables, then the one
    from the dataset with fewer sites (original publication rather than compilation)."""
    D = D.copy()
    D["duplicate_of"] = None
    nvar = D[["th230", "th232", "u238"]].notna().sum(axis=1)
    nev = D.groupby("dataset_id").site_id.transform("nunique") if "site_id" in D else 1
    D["_rank"] = -nvar * 1000 + nev
    for site, g in D.groupby("site_id"):
        if g.dataset_id.nunique() < 2:
            continue
        g = g.sort_values(["_rank", "dataset_id"])
        kept = []
        for idx, r in g.iterrows():
            dup = None
            for k in kept:
                q = D.loc[k]
                if q.dataset_id == r.dataset_id:
                    continue
                if pd.notna(r.depth_m) and pd.notna(q.depth_m) and abs(r.depth_m - q.depth_m) <= 0.003:
                    same = []
                    for v in ("th232", "th230", "th230xs", "th230xs0"):
                        if pd.notna(r[v]) and pd.notna(q[v]) and q[v] != 0:
                            same.append(abs(r[v] / q[v] - 1) < 0.03)
                    if same and all(same):
                        dup = q.sample_id
                        break
            if dup is None:
                kept.append(idx)
            else:
                D.at[idx, "duplicate_of"] = dup
    return D.drop(columns="_rank")


def _site_table(site_ids, D, d_ids, links):
    rows = []
    for s in site_ids:
        ds = sorted(D.loc[D.site_id == s, "dataset_id"].unique())
        info = None
        pubs, authors = [], []
        for i in ds:
            m = _load_meta(i)
            if m is None:
                continue
            if m["pub_doi"]:
                pubs.append(m["pub_doi"])
            authors.append(m["pub_first_author"] or m["first_author"])
            for e in m["events"]:
                if e["event_label"] == s and info is None:
                    info = e
        info = info or {}
        lat, lon = info.get("latitude"), info.get("longitude")
        elev = info.get("elevation_m")
        wd = -elev if elev is not None and elev < 0 else np.nan
        if np.isnan(wd):
            w = D.loc[D.site_id == s, "water_depth_col"] if "water_depth_col" in D else pd.Series(dtype=float)
            wd = w.median() if w.notna().any() else np.nan
        basin = harmonize.ocean_basin(lat, lon) if lat is not None else None
        rows.append({
            "site_id": s, "latitude": lat, "longitude": lon, "water_depth_m": wd,
            "water_depth_source": "event elevation" if elev is not None and elev < 0 else
            ("data column" if not np.isnan(wd) else "missing"),
            "basin": basin, "campaign": info.get("campaign"), "basis": info.get("basis"),
            "device": info.get("device"), "location": info.get("location"),
            "lith_ratio_238U_232Th": config.LITH_RATIO.get(basin, 0.6),
            "lith_ratio_abs_err": config.LITH_RATIO_ABS_ERR,
            "D_datasets": "|".join(map(str, ds)),
            "pub_dois": "|".join(sorted(set(pubs))),
            "first_authors": "|".join(sorted(set(a for a in authors if a))),
            "label_norm": harmonize.normalise_label(s),
        })
    return pd.DataFrame(rows)


def _select_age_models(AM, D):
    """Choose one published depth-age series per site to date the D-samples."""
    if AM.empty:
        return AM
    AM = AM.dropna(subset=["depth_m", "age_ka"]).copy()
    AM["selected"] = False
    AM["selection_reason"] = None
    for s, g in AM.groupby("site_id"):
        d = D.loc[(D.site_id == s) & D.depth_m.notna(), "depth_m"]
        scores = []
        for i, h in g.groupby("dataset_id"):
            if h.depth_m.nunique() < 2:
                continue
            lo, hi = h.depth_m.min(), h.depth_m.max()
            cover = ((d >= lo - 0.01) & (d <= hi + 0.01)).mean() if len(d) else 0
            title = str(h.title.iloc[0]).lower()
            named = any(w in title for w in ("age model", "age-depth", "chronolog", "age determination",
                                             "stratigraph"))
            scores.append(((round(cover, 2), named, bool(h.is_D_dataset.iloc[0]), len(h)), i))
        if not scores:
            continue
        scores.sort(reverse=True)
        (cover, named, isd, n), best = scores[0]
        AM.loc[(AM.site_id == s) & (AM.dataset_id == best), "selected"] = True
        AM.loc[(AM.site_id == s) & (AM.dataset_id == best), "selection_reason"] = (
            f"covers {cover:.0%} of D-sample depths; "
            + ("dataset named as age model; " if named else "")
            + ("published with the D-samples; " if isd else "") + f"{n} points")
    return AM


def _availability(S, D, A, AM, X):
    S = S.copy()
    Du = D[D.duplicate_of.isna()]
    g = Du.groupby("site_id")
    S["n_D_samples"] = S.site_id.map(g.size()).fillna(0).astype(int)
    S["depth_min_m"] = S.site_id.map(g.depth_top_m.min())
    S["depth_max_m"] = S.site_id.map(g.depth_bot_m.max())
    raw = Du[["th230", "th232", "u238"]].notna().all(axis=1)
    S["D_raw_triplet"] = S.site_id.map(raw.groupby(Du.site_id).any()).fillna(False)
    xs = (Du.th230xs.notna() | Du.th230xs0.notna()) & Du.th232.notna()
    S["D_xs_only"] = ~S.D_raw_triplet & S.site_id.map(xs.groupby(Du.site_id).any()).fillna(False)
    S["D_errors_reported"] = S.site_id.map(Du[["th230_sd", "th232_sd"]].notna().all(axis=1)
                                           .groupby(Du.site_id).any()).fillna(False)
    S["age_in_D_dataset"] = S.site_id.map(Du.age_pub_ka.notna().groupby(Du.site_id).any()).fillna(False)
    sel = AM[AM.selected] if len(AM) else AM
    S["age_model_dataset"] = S.site_id.map(sel.groupby("site_id").dataset_id.first()) if len(sel) else None
    S["n_age_model_points"] = S.site_id.map(sel.groupby("site_id").size()).fillna(0).astype(int) if len(sel) else 0
    for t, col in (("14C", "n_14C"), ("dated age", "n_dated_other"), ("d18O", "n_d18O")):
        sub = A[A.type == t] if len(A) else A
        S[col] = S.site_id.map(sub.groupby("site_id").size()).fillna(0).astype(int) if len(sub) else 0
    S["n_X_variables"] = S.site_id.map(X.groupby("site_id").variable.nunique()).fillna(0).astype(int) if len(X) else 0
    S["has_A"] = S.age_in_D_dataset | (S.n_age_model_points > 0) | (S.n_14C > 0) | (S.n_dated_other > 0) | (S.n_d18O > 0)
    S["has_X"] = S.n_X_variables > 0
    S["category"] = np.select([S.has_A & S.has_X, S.has_A, S.has_X], ["D+A+X", "D+A", "D+X"], "D only")
    # quality level following Costa et al. (2020), Table 1
    chron = (S.n_14C > 0) | (S.n_d18O > 0)
    S["quality_level"] = ((S.D_raw_triplet | S.D_xs_only).astype(int) + S.D_errors_reported.astype(int)
                          + chron.astype(int))
    return S
