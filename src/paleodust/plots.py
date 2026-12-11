"""Figures: ensemble overview, maps, and the per-site summary sheet (D3v1_01 layout)."""
from __future__ import annotations

import textwrap

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PatchCollection
from matplotlib.colors import LogNorm, ListedColormap
from matplotlib.patches import Rectangle

# ---- palette (validated reference palette; first three slots are safe for all-pairs use)
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
GREY, TEXT, TEXT2, GRID = "#9c9c9c", "#191919", "#666666", "#e6e6e6"
SEQ_BLUE = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
CATEGORY_STYLE = {   # colour + marker (marker = secondary encoding, never colour alone)
    "D only": (GREY, "o"), "D+A": (BLUE, "s"), "D+A+X": (ORANGE, "^"), "D+X": (AQUA, "D")}

mpl.rcParams.update({
    "font.size": 8, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT, "xtick.color": TEXT2,
    "ytick.color": TEXT2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.titlesize": 9,
    "axes.titleweight": "bold", "legend.frameon": False, "savefig.dpi": 200,
    "pdf.fonttype": 42,
})


def _basemap(ax):
    ax.set_global()
    ax.add_feature(cfeature.LAND, facecolor="#f2f2f2", edgecolor="none", zorder=0)
    ax.coastlines(linewidth=0.4, color=TEXT2)
    ax.gridlines(linewidth=0.3, color=GRID)


# ---------------------------------------------------------------------------
def map_sites(S, path=None, title="Marine sediment sites with D-Samples (230Th, 232Th, 238U)"):
    fig = plt.figure(figsize=(11, 5.6))
    ax = fig.add_subplot(1, 1, 1, projection=ccrs.Robinson())
    _basemap(ax)
    for cat, (col, mk) in CATEGORY_STYLE.items():
        s = S[S.category == cat]
        if len(s):
            ax.scatter(s.longitude, s.latitude, s=26, c=col, marker=mk, edgecolor="white",
                       linewidth=0.6, transform=ccrs.PlateCarree(), zorder=3,
                       label=f"{cat} ({len(s)} sites)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.12), ncol=4, fontsize=8)
    ax.set_title(title, loc="left")
    fig.text(0.01, 0.01, "D = dust samples (Th/U), A = age samples (age model, 14C, δ18O), "
             "X = size samples (grain size).  Source: PANGAEA.", color=TEXT2, fontsize=7)
    if path:
        fig.savefig(path, bbox_inches="tight")
    return fig


def overview(S, R, path=None):
    """Ensemble description: sample types, basins, sample counts, time coverage, resolution."""
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.2), constrained_layout=True)
    # (a) categories
    order = ["D only", "D+A", "D+X", "D+A+X"]
    cnt = S.category.value_counts().reindex(order).fillna(0)
    ax = axs[0, 0]
    ax.barh(order, cnt.values, color=[CATEGORY_STYLE[c][0] for c in order], height=0.6)
    for y, v in enumerate(cnt.values):
        ax.text(v, y, f" {int(v)}", va="center", color=TEXT)
    ax.set_title("(a) Sites by available sample types", loc="left"); ax.set_xlabel("number of sites")
    ax.grid(axis="y", visible=False); ax.invert_yaxis()
    # (b) basins
    b = S.basin.value_counts()
    ax = axs[0, 1]
    ax.barh(b.index, b.values, color=BLUE, height=0.6)
    for y, v in enumerate(b.values):
        ax.text(v, y, f" {v}", va="center", color=TEXT)
    ax.set_title("(b) Sites by ocean basin", loc="left"); ax.set_xlabel("number of sites")
    ax.grid(axis="y", visible=False); ax.invert_yaxis()
    # (c) data availability matrix
    ax = axs[0, 2]
    items = {"230Th+232Th+238U (raw)": S.D_raw_triplet.mean(),
             "only 230Th_xs(0)+232Th": S.D_xs_only.mean(),
             "Th/U errors reported": S.D_errors_reported.mean(),
             "ages with D-samples": S.age_in_D_dataset.mean(),
             "separate age model": (S.n_age_model_points > 0).mean(),
             "14C dates": (S.n_14C > 0).mean(), "δ18O": (S.n_d18O > 0).mean(),
             "grain size (X)": S.has_X.mean(),
             "reliable DMAR computed": S.site_id.isin(R.loc[R.dmar_reliable, "site_id"]).mean()}
    ax.barh(list(items), np.array(list(items.values())) * 100, color=BLUE, height=0.6)
    for y, v in enumerate(items.values()):
        ax.text(v * 100, y, f" {v * 100:.0f}%", va="center", color=TEXT)
    ax.set_xlim(0, 110); ax.set_xlabel("% of sites"); ax.invert_yaxis(); ax.grid(axis="y", visible=False)
    ax.set_title("(c) What is available per site", loc="left")
    # (d) D-samples per site
    ax = axs[1, 0]
    ax.hist(S.n_D_samples, bins=np.logspace(0, np.log10(max(S.n_D_samples.max(), 2)) + 0.05, 20),
            color=BLUE, edgecolor="white")
    ax.set_xscale("log"); ax.set_xlabel("D-samples per site"); ax.set_ylabel("sites")
    ax.set_title("(d) Number of D-samples per site", loc="left")
    # (e) time coverage of each site with ages
    ax = axs[1, 1]
    g = R[np.isfinite(R.age_c)].groupby("site_id").agg(a0=("age_top", "min"), a1=("age_bot", "max"))
    g = g.sort_values("a1")
    ax.hlines(np.arange(len(g)), g.a0, g.a1, color=BLUE, linewidth=1)
    for lo, hi in ((0, 5), (18.5, 23.5)):
        ax.axvspan(lo, hi, color=ORANGE, alpha=0.12, linewidth=0)
    ax.set_xscale("symlog", linthresh=10); ax.set_xlim(0, max(g.a1.max() * 1.1, 30))
    ax.set_xlabel("age [ka BP] (linear to 10 ka, then log)"); ax.set_ylabel("sites (sorted)")
    ax.set_yticks([]); ax.set_title(f"(e) Time span of the {len(g)} dated sites", loc="left")
    ax.text(0.98, 0.02, "undated core tops assumed 0–5 ka", transform=ax.transAxes, ha="right",
            color=TEXT2, fontsize=7)
    ax.text(2.5, len(g) * 1.01, "LH", ha="center", color=TEXT2, fontsize=7)
    ax.text(21, len(g) * 1.01, "LGM", ha="center", color=TEXT2, fontsize=7)
    # (f) time resolution
    ax = axs[1, 2]
    rs = R[np.isfinite(R.age_c)].sort_values(["site_id", "age_c"])
    integ = (rs.age_bot - rs.age_top).groupby(rs.site_id).median()
    step = rs.groupby("site_id").age_c.apply(lambda a: np.median(np.diff(a)) if len(a) > 1 else np.nan)
    data = [integ[integ > 0].dropna(), step[step > 0].dropna()]
    bp = ax.boxplot(data, vert=False, widths=0.5, patch_artist=True,
                    medianprops={"color": TEXT}, flierprops={"markersize": 3, "markeredgecolor": GREY})
    for p in bp["boxes"]:
        p.set_facecolor("#cce3fd"); p.set_edgecolor(BLUE)
    ax.set_yticks([1, 2], ["each sample\nintegrates", "one sample\nevery"])
    ax.set_xscale("log"); ax.set_xlabel("ka (median per site)")
    ax.set_title("(f) Time resolution across sites", loc="left")
    if path:
        fig.savefig(path, bbox_inches="tight")
    return fig


def map_time_slices(R, S, path=None):
    """Mean DMAR per site in the Late Holocene and LGM windows (Costa et al., 2020 definitions)."""
    from . import config
    v = R[R.dmar_reliable & np.isfinite(R.age_c)]
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.2), subplot_kw={"projection": ccrs.Robinson()},
                            constrained_layout=True)
    vals = []
    for name, (lo, hi) in config.TIME_SLICES.items():
        m = v[(v.age_c >= lo) & (v.age_c <= hi)].groupby("site_id").dmar.mean()
        vals.append((name, m))
    allv = pd.concat([m for _, m in vals])
    norm = LogNorm(vmin=max(allv.quantile(0.02), 1e-3), vmax=allv.quantile(0.98))
    cmap = ListedColormap(SEQ_BLUE)
    for ax, (name, m) in zip(axs, vals):
        _basemap(ax)
        ss = S.set_index("site_id").loc[m.index]
        sc = ax.scatter(ss.longitude, ss.latitude, c=m.values, cmap=cmap, norm=norm, s=30,
                        edgecolor=TEXT2, linewidth=0.4, transform=ccrs.PlateCarree(), zorder=3)
        ax.set_title(f"{name}: mean DMAR at {len(m)} sites", loc="left")
    cb = fig.colorbar(sc, ax=axs, shrink=0.8, pad=0.02)
    cb.set_label("DMAR [g m$^{-2}$ a$^{-1}$] (log scale)")
    if path:
        fig.savefig(path, bbox_inches="tight")
    return fig, vals


# ---------------------------------------------------------------------------
def site_summary(site, S, R, A, AM, X, DS, path=None):
    """One-page summary of a site, following the layout of the D3v1_01 example slide."""
    s = S.set_index("site_id").loc[site]
    r = R[R.site_id == site].sort_values("depth_m")
    a = A[A.site_id == site] if len(A) else A
    am = AM[(AM.site_id == site) & AM.selected] if len(AM) else AM
    x = X[X.site_id == site] if len(X) else X
    fig = plt.figure(figsize=(13, 7.5), constrained_layout=True)
    gs0 = fig.add_gridspec(2, 2, height_ratios=[1.5, 2], width_ratios=[3, 1.15])
    gs00 = gs0[0, 0].subgridspec(1, 3, width_ratios=[1.5, 1, 1])
    gs01 = gs0[0, 1].subgridspec(3, 1)
    gs11 = gs0[1, 1].subgridspec(2, 1)
    core_depth = np.nanmax([r.depth_bot_m.max(), a.depth_bot_m.max() if len(a) else np.nan,
                            am.depth_m.max() if len(am) else np.nan, 0.01])

    # --- map
    ax = fig.add_subplot(gs00[0, 0], projection=ccrs.PlateCarree())
    ax.set_global(); ax.add_feature(cfeature.LAND, facecolor="#f2f2f2", edgecolor="none")
    ax.coastlines(linewidth=0.3, color=TEXT2)
    ax.plot(s.longitude, s.latitude, marker="o", color=ORANGE, markersize=6, markeredgecolor="white",
            transform=ccrs.PlateCarree())
    ax.set_title(f"{site}", loc="left")

    # --- metadata text
    tax = fig.add_subplot(gs00[0, 1]); tax.axis("off")
    ds_ids = str(s.D_datasets).split("|")
    meta = [f"Lat {s.latitude:.3f}°, Lon {s.longitude:.3f}°",
            f"Water depth: {s.water_depth_m:.0f} m" if pd.notna(s.water_depth_m) else "Water depth: n/a",
            f"Basin: {s.basin}  (238U/232Th)lith = {s.lith_ratio_238U_232Th}±0.1",
            f"Category: {s.category}   Quality level: {s.quality_level}/3",
            f"D-samples: {s.n_D_samples}   age-model pts: {s.n_age_model_points}",
            f"14C: {s.n_14C}  δ18O: {s.n_d18O}  X vars: {s.n_X_variables}",
            "Calc path: " + ", ".join(sorted(r.calc_path.unique())),
            "Ages: " + (str(r.age_source.dropna().iloc[0])[:45] if r.age_source.notna().any() else "none"),
            "Authors: " + str(s.first_authors)[:40]]
    for i, d in enumerate(ds_ids[:2]):
        meta.append(f"D data: doi:10.1594/PANGAEA.{d}")
    if isinstance(s.pub_dois, str):
        meta += ["Publ.: doi:" + p for p in s.pub_dois.split("|")[:2]]
    tax.text(0, 1, "\n".join(meta), va="top", fontsize=6.8, color=TEXT, family="DejaVu Sans")

    # --- resolution statistics
    gs001 = gs00[0, 2].subgridspec(2, 1)
    p1, p2 = fig.add_subplot(gs001[0]), fig.add_subplot(gs001[1])
    rr = r[np.isfinite(r.age_c)].sort_values("age_c")
    for ax_, dat, ttl in ((p1, (rr.age_bot - rr.age_top), "Every sample integrates … [ka]"),
                          (p2, rr.age_c.diff().dropna(), "One sample every … [ka]")):
        dat = dat[np.isfinite(dat)]
        if len(dat):
            bp = ax_.boxplot(dat, vert=False, widths=0.5, patch_artist=True,
                             medianprops={"color": TEXT}, flierprops={"markersize": 3})
            bp["boxes"][0].set_facecolor("#cce3fd"); bp["boxes"][0].set_edgecolor(BLUE)
        ax_.set_title(ttl, loc="left", fontsize=7.5, fontweight="normal"); ax_.set_yticks([])

    # --- depth bars of A/D/X samples
    def bars(ax_, tops, bots, colors, label):
        sl = [Rectangle((t, 0), max(b - t, core_depth / 400), 1) for t, b in zip(tops, bots)
              if np.isfinite(t) and np.isfinite(b)]
        ax_.add_collection(PatchCollection(sl, facecolor=colors, edgecolor="none"))
        ax_.set_xlim(0, core_depth); ax_.set_ylim(0, 1); ax_.set_yticks([]); ax_.set_ylabel(label)
        ax_.grid(False)
    pa = fig.add_subplot(gs01[0]); pd_ = fig.add_subplot(gs01[1], sharex=pa); px = fig.add_subplot(gs01[2], sharex=pa)
    if len(a):
        col = a.type.map({"14C": BLUE, "dated age": AQUA, "d18O": "#d0d0d0"}).fillna(GREY)
        order = a.assign(c=col).sort_values("type", key=lambda t: t.map({"d18O": 0, "dated age": 1, "14C": 2}))
        bars(pa, order.depth_top_m, order.depth_bot_m, list(order.c), "AS")
    else:
        bars(pa, [], [], [], "AS"); pa.text(0.5, 0.5, "no A-samples", transform=pa.transAxes, ha="center", color=TEXT2)
    bars(pd_, r.depth_top_m, r.depth_bot_m, ORANGE, "DS")
    if len(x):
        xd = x.drop_duplicates(["depth_m"])
        bars(px, xd.depth_top_m, xd.depth_bot_m, AQUA, "XS")
    else:
        bars(px, [], [], [], "XS"); px.text(0.5, 0.5, "no X-samples", transform=px.transAxes, ha="center", color=TEXT2)
    px.set_xlabel("Depth [m]")
    pa.set_title("Sample depths  (AS: blue 14C, aqua other dates, grey δ18O)", loc="left",
                 fontsize=7.5, fontweight="normal")

    # --- age model (inside the stats column bottom-right of the top row would be cramped -> overlay)
    # SBMAR and EC profiles vs depth
    psb, pec = fig.add_subplot(gs11[0]), fig.add_subplot(gs11[1])
    for ax_, k, lab in ((psb, "sbmar", "SBMAR [g m$^{-2}$ a$^{-1}$]"), (pec, "ec", "EC [g/g]")):
        ok = np.isfinite(r[k]) & np.isfinite(r.depth_m)
        if ok.any():
            ax_.fill_between(r.depth_m[ok], r[f"{k}_lo2s"][ok], r[f"{k}_hi2s"][ok], color=BLUE, alpha=0.18,
                             linewidth=0)
            ax_.plot(r.depth_m[ok], r[k][ok], color=BLUE, linewidth=1.5, marker="o", markersize=2.5)
        ax_.set_ylabel(lab); ax_.set_xlim(0, core_depth)
    pec.set_xlabel("Depth center [m]")

    # --- DMAR time series + age model inset
    gs10 = gs0[1, 0].subgridspec(1, 2, width_ratios=[3, 1])
    pdm = fig.add_subplot(gs10[0]); pam = fig.add_subplot(gs10[1])
    v = r[r.dmar_reliable & np.isfinite(r.age_c)]
    if len(v):
        lo2, hi2 = v.dmar_lo2s, v.dmar_hi2s
        w = (v.age_bot - v.age_top).clip(lower=0)
        rect2 = [Rectangle((t, l), ww, h - l) for t, ww, l, h in zip(v.age_top, w, lo2, hi2)]
        lo1 = v.dmar - (v.dmar - lo2) / 2; hi1 = v.dmar + (hi2 - v.dmar) / 2
        rect1 = [Rectangle((t, l), ww, h - l) for t, ww, l, h in zip(v.age_top, w, lo1, hi1)]
        pdm.add_collection(PatchCollection(rect2, facecolor=BLUE, alpha=0.15, edgecolor="none"))
        pdm.add_collection(PatchCollection(rect1, facecolor=BLUE, alpha=0.35, edgecolor="none"))
        pdm.errorbar(v.age_c, v.dmar, xerr=2 * v.age_sd, fmt="none", ecolor=GREY, elinewidth=0.6, capsize=0)
        pdm.plot(v.age_c, v.dmar, color=BLUE, linestyle=":", linewidth=1)
        pdm.hlines(v.dmar, v.age_top, v.age_bot, color=ORANGE, linewidth=2)
        pdm.set_xlim(max(0, v.age_top.min() - 0.5), v.age_bot.max() + 0.5)
        pdm.set_ylim(0, np.nanpercentile(hi2, 98) * 1.1)
    else:
        pdm.text(0.5, 0.5, "no reliable DMAR (no age, no water depth, or 230Th excess not resolved)",
                 transform=pdm.transAxes, ha="center", color=TEXT2)
    pdm.set_xlabel("Age center [ka B.P.]"); pdm.set_ylabel("DMAR [g m$^{-2}$ a$^{-1}$]")
    pdm.set_title("DMAR: orange = sample age interval, boxes = 1σ / 2σ (Monte Carlo), grey = 2σ age",
                  loc="left", fontsize=8, fontweight="normal")
    if len(am):
        pam.plot(am.depth_m, am.age_ka, color=GREY, marker=".", linestyle=":", markersize=3,
                 label="selected age model")
    if np.isfinite(r.age_c).any():
        pam.plot(r.depth_m, r.age_c, color=ORANGE, marker="o", markersize=2.5, linestyle="none",
                 label="D-sample ages")
    a14 = a[a.type == "14C"] if len(a) else a
    if len(a14):
        pam.plot(a14.depth_m, a14.value, "+", color=BLUE, markersize=6, label="14C dates (as reported)")
    if pam.get_legend_handles_labels()[0]:
        pam.legend(fontsize=6, loc="upper left")
    pam.set_xlim(0, core_depth); pam.set_xlabel("Depth [m]"); pam.set_ylabel("Age [ka B.P.]")
    pam.set_title("Age model", loc="left")
    fig.suptitle(f"D3 v2 site summary — {site}", x=0.01, ha="left", fontsize=11, fontweight="bold")
    if path:
        fig.savefig(path)
    return fig
