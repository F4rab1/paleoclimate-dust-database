"""Step functions of the D3 v2 workflow (search -> link -> download).

Each step reads the previous step's output from 03_Data/Intermediate and writes
its own, so every step can be re-run independently from the notebooks.
"""
from __future__ import annotations

import json
import time

import pandas as pd
from tqdm.auto import tqdm

from . import classify, config, pangaea

# Search queries for D-Samples (keyword variations requested in the project brief)
D_QUERIES = [
    'ft-parameter-name:"Thorium-230"', 'ft-parameter-name:"Thorium-230 excess"',
    'ft-parameter-shortname:"230Th"', 'ft-parameter-shortname:"230Th xs"',
    '"Thorium-230"', '"230Th"', '"Th-230"', '"230Th excess"', '"Thorium-230 excess"',
    '"230Thxs"', '"Thorium 230"', '"Thorium-232"', '"232Th"', '"Uranium-238"', '"238U"',
    '"Uranium, authigenic"', '"authigenic uranium"',
]


def _save_xml(ds_id, xml):
    p = config.RAW_META / f"{ds_id}.xml"
    if not p.exists():
        p.write_text(xml, encoding="utf-8")


def _dataset_row(meta, src, extra=None):
    ev = meta["events"]
    row = {
        "dataset_id": meta["id"], "doi": meta["doi"], "title": meta["title"],
        "authors": meta["authors"], "first_author": meta["first_author"], "year": meta["year"],
        "pub_doi": meta["pub_doi"], "pub_first_author": meta["pub_first_author"],
        "pub_year": meta["pub_year"], "parent_doi": meta["parent_doi"],
        "n_events": len(ev), "event_labels": "|".join(e["event_label"] or "" for e in ev),
        "n_datapoints": src.get("nDataPoints"), "login_option": src.get("sp-loginOption"),
        "n_parameters": len(meta["parameters"]),
    }
    row.update(classify.classify_dataset(meta))
    if extra:
        row.update(extra)
    return row


# ---------------------------------------------------------------------------
def step1_search(verbose=True):
    """Search PANGAEA for D-Sample candidates and classify them from their metadata."""
    hits, per_query = {}, []
    for q in tqdm(D_QUERIES, desc="search"):
        hs = pangaea.search(q)
        new = [h for h in hs if h["_id"] not in hits]
        for h in hs:
            hits[h["_id"]] = h
        per_query.append({"query": q, "hits": len(hs), "new_unique": len(new)})
    rows, events = [], []
    for h in hits.values():
        meta = pangaea.parse_metadata(h["_source"]["xml"])
        _save_xml(meta["id"], h["_source"]["xml"])
        rows.append(_dataset_row(meta, h["_source"]))
        for e in meta["events"]:
            events.append({"dataset_id": meta["id"], **e})
    cand = pd.DataFrame(rows).sort_values("dataset_id")
    cand.to_csv(config.INTERMEDIATE / "01_candidate_datasets.csv", index=False)
    pd.DataFrame(per_query).to_csv(config.INTERMEDIATE / "01_search_queries.csv", index=False)
    ev = pd.DataFrame(events)
    ev.to_csv(config.INTERMEDIATE / "01_candidate_events.csv", index=False)
    if verbose:
        print(f"{len(cand)} unique candidate datasets; {cand.is_D.sum()} D-Sample datasets "
              f"({ev[ev.dataset_id.isin(cand[cand.is_D].dataset_id)].event_label.nunique()} site labels)")
    return cand, pd.DataFrame(per_query)


# ---------------------------------------------------------------------------
def step2_link(verbose=True):
    """For every D-Sample site (event label), find all other PANGAEA datasets of the same core."""
    cand = pd.read_csv(config.INTERMEDIATE / "01_candidate_datasets.csv")
    ev = pd.read_csv(config.INTERMEDIATE / "01_candidate_events.csv")
    d_ids = set(cand.loc[cand.is_D, "dataset_id"])
    labels = sorted(ev.loc[ev.dataset_id.isin(d_ids), "event_label"].dropna().unique())

    # cache: label -> dataset ids (metadata itself is kept as XML in 03_Data/Raw/pangaea/metadata)
    cache_p = config.INTERMEDIATE / "_link_cache.json"
    cache = json.loads(cache_p.read_text()) if cache_p.exists() else {}
    seen_meta = {}
    links = []
    for lab in tqdm(labels, desc="link"):
        if lab not in cache:
            q = 'ft-event-label:"%s"' % lab.replace('"', "")
            try:
                hs = pangaea.search(q, page_size=200, max_hits=2000)
            except Exception as exc:  # noqa: BLE001
                print("search failed for", lab, exc)
                continue
            for h in hs:
                _save_xml(int(h["_id"]), h["_source"]["xml"])
            cache[lab] = [[int(h["_id"]), h["_source"].get("nDataPoints"), h["_source"].get("sp-loginOption")]
                          for h in hs]
            time.sleep(config.REQUEST_PAUSE_S)
        for i, ndp, login in cache[lab]:
            if i not in seen_meta:
                meta = pangaea.parse_metadata((config.RAW_META / f"{i}.xml").read_text(encoding="utf-8"))
                seen_meta[i] = _dataset_row(meta, {"nDataPoints": ndp, "sp-loginOption": login})
            r = seen_meta[i]
            # make sure this dataset really contains this exact event label
            if lab not in str(r["event_labels"]).split("|"):
                continue
            links.append({"event_label": lab, "dataset_id": i})
    cache_p.write_text(json.dumps(cache))
    links = pd.DataFrame(links).drop_duplicates()
    linked = pd.DataFrame(seen_meta.values())
    linked["is_D"] = linked["dataset_id"].isin(d_ids)
    links = links.merge(linked[["dataset_id", "title", "is_D", "is_A", "is_X", "n_events",
                                "n_datapoints"]], on="dataset_id", how="left")
    links.to_csv(config.INTERMEDIATE / "02_site_dataset_links.csv", index=False)
    linked.to_csv(config.INTERMEDIATE / "02_linked_datasets.csv", index=False)
    if verbose:
        print(f"{len(labels)} D-site labels -> {len(linked)} distinct datasets of the same cores "
              f"(A: {linked.is_A.sum()}, X: {linked.is_X.sum()})")
    return links, linked


# ---------------------------------------------------------------------------
def step3_download(max_datapoints=2_000_000, workers=4, verbose=True):
    """Download the exact text exports of all D, A and X datasets (a few in parallel)."""
    from concurrent.futures import ThreadPoolExecutor

    linked = pd.read_csv(config.INTERMEDIATE / "02_linked_datasets.csv")
    cand = pd.read_csv(config.INTERMEDIATE / "01_candidate_datasets.csv")
    want = pd.concat([cand[cand.is_D], linked[linked.is_A | linked.is_X | linked.is_D]])
    want = want.drop_duplicates("dataset_id")
    todo, log = [], []
    for _, r in want.iterrows():
        if pd.notna(r.n_datapoints) and r.n_datapoints > max_datapoints:
            log.append({"dataset_id": r.dataset_id, "status": "skipped: too large"})
        else:
            todo.append(int(r.dataset_id))

    def _one(i):
        path, status = pangaea.download_tab(i)
        return {"dataset_id": i, "status": status, "bytes": path.stat().st_size if path else None}

    with ThreadPoolExecutor(max_workers=workers) as ex:
        for res in tqdm(ex.map(_one, todo), total=len(todo), desc="download"):
            log.append(res)
    log = pd.DataFrame(log)
    log.to_csv(config.INTERMEDIATE / "03_download_log.csv", index=False)
    if verbose:
        print(log.status.str.split(":").str[0].value_counts().to_string())
        print(f"total downloaded: {log.bytes.sum() / 1e6:.1f} MB")
    return log


# ---------------------------------------------------------------------------
def step4_build(verbose=True):
    """Harmonise all downloaded tables into the standard D3 v2 tables."""
    from . import database
    return database.build(verbose=verbose)


def _safe(name):
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in str(name))


def step5_dmar(n_mc=2000, verbose=True):
    """Assign ages, compute SBMAR / EC / DMAR with uncertainties, summarise per site."""
    import numpy as np
    from . import dmar
    P = config.PROCESSED
    D = pd.read_csv(P / "d_samples.csv", low_memory=False)
    AM = pd.read_csv(P / "age_models.csv", low_memory=False)
    S = pd.read_csv(P / "sites.csv")
    R = dmar.compute(dmar.assign_ages(D, AM), S, n_mc=n_mc)
    R.to_csv(P / "dmar.csv", index=False)

    # per-site summary of the results
    ok = R[R.dmar_reliable]
    g = ok.groupby("site_id")
    S["n_DMAR_reliable"] = S.site_id.map(g.size()).fillna(0).astype(int)
    S["age_min_ka"] = S.site_id.map(g.age_top.min())
    S["age_max_ka"] = S.site_id.map(g.age_bot.max())
    S["DMAR_median"] = S.site_id.map(g.dmar.median())
    for name, (lo, hi) in config.TIME_SLICES.items():
        key = "DMAR_LH" if lo == 0 else "DMAR_LGM"
        w = ok[(ok.age_c >= lo) & (ok.age_c <= hi)].groupby("site_id").dmar
        S[key + "_mean"] = S.site_id.map(w.mean())
        S[key + "_n"] = S.site_id.map(w.size()).fillna(0).astype(int)
    S["has_ec_gt1"] = S.site_id.map(R.groupby("site_id").flag_ec_gt1.any()).fillna(False)
    S.to_csv(P / "sites.csv", index=False)
    if verbose:
        print(f"{len(R)} unique D-samples: {R.dmar_valid.sum()} with DMAR, {len(ok)} reliable "
              f"at {ok.site_id.nunique()} sites")
        print(f"sites with Late Holocene value: {(S.DMAR_LH_n > 0).sum()}, LGM: {(S.DMAR_LGM_n > 0).sum()}")
    return R, S


def step6_export(verbose=True):
    """Export per-site tables in the D3v1_01 layout and a SQLite database."""
    import sqlite3
    import numpy as np
    from . import dmar as M
    P = config.PROCESSED
    S = pd.read_csv(P / "sites.csv"); R = pd.read_csv(P / "dmar.csv", low_memory=False)
    A = pd.read_csv(P / "a_samples.csv", low_memory=False)
    AM = pd.read_csv(P / "age_models.csv", low_memory=False)
    X = pd.read_csv(P / "x_samples.csv", low_memory=False)
    out = P / "D3_tables"
    out.mkdir(exist_ok=True)
    for _, s in S.iterrows():
        d = out / _safe(s.site_id)
        d.mkdir(exist_ok=True)
        n = _safe(s.site_id)
        info = pd.Series({"Site Name": s.site_id, "Lat [deg. N]": s.latitude, "Lon [deg. E]": s.longitude,
                          "Elevation [m]": -s.water_depth_m if pd.notna(s.water_depth_m) else np.nan,
                          "Area": s.basin, "Lith. Corr.": s.lith_ratio_238U_232Th,
                          "Lith. Corr. Abs. Err.": s.lith_ratio_abs_err,
                          "References": s.pub_dois, "Notes": f"category {s.category}; quality {s.quality_level}/3"})
        info.to_csv(d / f"{n}_info_table.txt", sep="\t", header=False)
        r = R[R.site_id == s.site_id].sort_values("depth_m")
        re2 = lambda v, e: 2 * r[e] / r[v].abs()  # noqa: E731
        ds = pd.DataFrame({"Sample ID": r.sample_label.fillna(r.sample_id) if "sample_label" in r else r.sample_id,
                           M.Dtop: r.depth_top_m, M.Dbot: r.depth_bot_m, M.Dc: r.depth_m,
                           "Confidence level": r.dataset_id.map(lambda i: 3),
                           "ATh230 [dpm/g]": r.th230, "ATh230 R.E. [frac., 2σ]": re2("th230", "th230_sd"),
                           "ATh232 [dpm/g]": r.th232, "ATh232 R.E. [frac., 2σ]": re2("th232", "th232_sd"),
                           "AU234 [dpm/g]": r.u234, "AU234 R.E. [frac., 2σ]": re2("u234", "u234_sd"),
                           "AU238 [dpm/g]": r.u238, "AU238 R.E. [frac., 2σ]": re2("u238", "u238_sd")})
        ds.to_csv(d / f"{n}_DS_table.txt", sep="\t", index=False)
        am = AM[(AM.site_id == s.site_id) & AM.selected]
        if len(am):
            pd.DataFrame({"Depth [m]": am.depth_m, "Age [ka B.P.]": am.age_ka,
                          "Age R.E. [frac., 2σ]": (2 * am.age_sd_ka / am.age_ka.abs()).fillna(config.DEFAULT_AGE_RE_2S)}
                         ).to_csv(d / f"{n}_age_model_table.txt", sep="\t", index=False)
        a = A[(A.site_id == s.site_id) & A.type.isin(["14C", "dated age"])]
        if len(a):
            pd.DataFrame({"Sample ID": a.label, M.Dtop: a.depth_top_m, M.Dbot: a.depth_bot_m, M.Dc: a.depth_m,
                          "Age [ka B.P.]": a.value, "Age R.E. [frac., 2σ]": 2 * a.sd / a.value.abs(),
                          "Type": a.type.map({"14C": 0, "dated age": 1})}
                         ).to_csv(d / f"{n}_AS_table.txt", sep="\t", index=False)
        x = X[X.site_id == s.site_id]
        if len(x):
            x.pivot_table(index=["depth_m", "depth_top_m", "depth_bot_m"], columns="variable",
                          values="value", aggfunc="first").reset_index().to_csv(
                d / f"{n}_XS_table.txt", sep="\t", index=False)
        calc = pd.DataFrame({M.Dtop: r.depth_top_m, M.Dbot: r.depth_bot_m, M.Dc: r.depth_m,
                             M.Atop: r.age_top, M.Abot: r.age_bot, M.Ac: r.age_c,
                             M.AcRE: 2 * r.age_sd / r.age_c.abs(),
                             "Th230xs0 [dpm/g]": r.th230xs0, M.SBMAR: r.sbmar, M.SBMARRE: r.sbmar_re2s,
                             M.EC: r.ec, M.ECRE: r.ec_re2s, M.DMAR: r.dmar, M.DMARRE: r.dmar_re2s,
                             "DMAR reliable": r.dmar_reliable})
        calc.to_csv(d / f"{n}_calc_table.csv", index=False)

    # SQLite database (first step towards the thesis infrastructure)
    db = P / "paleodust_D3v2.sqlite"
    if db.exists():
        db.unlink()
    con = sqlite3.connect(db)
    for name in ("datasets", "sites", "d_samples", "a_samples", "age_models", "x_samples", "dmar"):
        pd.read_csv(P / f"{name}.csv", low_memory=False).to_sql(name, con, index=False)
    for t, c in (("d_samples", "site_id"), ("a_samples", "site_id"), ("age_models", "site_id"),
                 ("x_samples", "site_id"), ("dmar", "site_id"), ("sites", "site_id")):
        con.execute(f"CREATE INDEX idx_{t}_{c} ON {t}({c})")
    con.commit(); con.close()
    if verbose:
        print(f"D3-format tables for {len(S)} sites in {out.relative_to(config.ROOT)}; "
              f"SQLite database {db.name} ({db.stat().st_size / 1e6:.1f} MB)")


def step7_figures(max_sites=None, verbose=True):
    """Global map, ensemble overview, time-slice maps, and one summary sheet per site."""
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from . import plots
    P = config.PROCESSED
    S = pd.read_csv(P / "sites.csv"); R = pd.read_csv(P / "dmar.csv", low_memory=False)
    A = pd.read_csv(P / "a_samples.csv", low_memory=False)
    AM = pd.read_csv(P / "age_models.csv", low_memory=False)
    X = pd.read_csv(P / "x_samples.csv", low_memory=False)
    DS = pd.read_csv(P / "datasets.csv")
    F = config.FIGURES
    plt.close(plots.map_sites(S, F / "fig1_site_map.png"))
    plt.close(plots.overview(S, R, F / "fig2_ensemble_overview.png"))
    fig, _ = plots.map_time_slices(R, S, F / "fig3_dmar_time_slices.png"); plt.close(fig)
    sites = S.sort_values(["category", "site_id"], ascending=[False, True]).site_id.tolist()
    if max_sites:
        sites = sites[:max_sites]
    with PdfPages(config.SITE_SUMMARIES / "all_site_summaries.pdf") as pdf:
        for s in tqdm(sites, desc="site sheets"):
            fig = plots.site_summary(s, S, R, A, AM, X, DS)
            pdf.savefig(fig)
            if S.set_index("site_id").loc[s, "n_DMAR_reliable"] > 0:
                fig.savefig(config.SITE_SUMMARIES / f"{_safe(s)}_summary.pdf")
            plt.close(fig)
    if verbose:
        print("figures written to", F.relative_to(config.ROOT), "and", config.SITE_SUMMARIES.relative_to(config.ROOT))
