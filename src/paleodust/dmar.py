"""Dust Mass Accumulation Rate (DMAR) from 230Th normalisation.

Equations (Costa et al., 2020; same structure as D3v1_01.ipynb):
  230Th_lith  = (238U/232Th)_lith * 232Th                                    eq. 3
  238U_auth   = 238U - 230Th_lith                                            eq. 4
  230Th_auth  = 238U_auth * [ (1-e^{-l230 t})
                 + l230/(l230-l234) (e^{-l234 t}-e^{-l230 t}) ((234U/238U)_sw - 1) ]   eq. 5b
                (eq. 5a, used in D3v1_01, drops the second term)
  230Th_xs    = 230Th - 230Th_lith - 230Th_auth                              eq. 2
  230Th_xs0   = 230Th_xs * e^{l230 t}                                       eq. 6
  SBMAR       = beta230 * z / 230Th_xs0          [g m-2 a-1]                eq. 7
  232Th [g/g] = 232Th [dpm/g] / specific activity of 232Th
  EC          = 232Th [g/g] / 232Th in dust (13 ppm)                        (eolian content)
  DMAR        = EC * SBMAR                       [g m-2 a-1]

Uncertainties are propagated by Monte Carlo (all inputs drawn from normal distributions);
the D3v1_01 quadrature estimate is also reported for continuity.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import config

# Column names identical to the D3v1_01 notebook, used for the per-site calc tables/plots
Atop, Abot, Ac = "Age top [ka B.P.]", "Age bottom [ka B.P.]", "Age center [ka B.P.]"
AcRE = "Age center R.E. [frac., 2σ]"
Dtop, Dbot, Dc = "Depth top [m]", "Depth bottom [m]", "Depth center [m]"
SBMAR, SBMARRE = "SBMAR [g/m2/a]", "SBMAR R.E. [frac., 2σ]"
EC, ECRE = "EC [g/g]", "EC R.E. [frac., 2σ]"
DMAR, DMARRE = "DMAR [g/m2/a]", "DMAR R.E. [frac., 2σ]"


# ---------------------------------------------------------------------------
# 1. Ages for the D-samples
# ---------------------------------------------------------------------------
def _interp(x, xp, fp):
    """Linear interpolation with linear extrapolation at both ends."""
    xp, fp = np.asarray(xp, float), np.asarray(fp, float)
    y = np.interp(x, xp, fp)
    if len(xp) >= 2:
        lo, hi = x < xp[0], x > xp[-1]
        y = np.where(lo, fp[0] + (x - xp[0]) * (fp[1] - fp[0]) / (xp[1] - xp[0]), y)
        y = np.where(hi, fp[-1] + (x - xp[-1]) * (fp[-1] - fp[-2]) / (xp[-1] - xp[-2]), y)
    return y


def _clean_series(depth, age, sd=None):
    df = pd.DataFrame({"d": depth, "a": age, "s": sd if sd is not None else np.nan}).dropna(subset=["d", "a"])
    df = df.groupby("d", as_index=False).mean().sort_values("d")
    return df


def assign_ages(D: pd.DataFrame, AM: pd.DataFrame) -> pd.DataFrame:
    """Give every D-sample a centre/top/bottom age and a 1-sigma age uncertainty.

    Priority: (1) ages published together with the D-samples; (2) the selected age model
    of the site, linearly interpolated (and extrapolated, flagged) to the sample depths.
    """
    D = D.copy()
    for c in ("age_c", "age_top", "age_bot", "age_sd", "age_source", "age_sd_source", "age_extrapolated"):
        D[c] = np.nan if c not in ("age_source", "age_sd_source") else None
    D["age_extrapolated"] = False
    sel = AM[AM.selected] if len(AM) else AM
    for s, g in D.groupby("site_id"):
        idx = g.index
        own = _clean_series(g.depth_m, g.age_pub_ka, g.get("age_pub_sd_ka"))
        am = sel[sel.site_id == s]
        am = _clean_series(am.depth_m, am.age_ka, am.age_sd_ka) if len(am) else pd.DataFrame()
        if g.age_pub_ka.notna().any():
            ref, src = (own, "published with D-samples") if len(own) >= 2 else (am, "published with D-samples")
            D.loc[idx, "age_c"] = g.age_pub_ka
            D.loc[idx, "age_source"] = src
            if len(ref) >= 2:
                D.loc[idx, "age_top"] = _interp(g.depth_top_m, ref.d, ref.a)
                D.loc[idx, "age_bot"] = _interp(g.depth_bot_m, ref.d, ref.a)
            if "age_pub_sd_ka" in g and g.age_pub_sd_ka.notna().any():
                D.loc[idx, "age_sd"] = g.age_pub_sd_ka
                D.loc[idx, "age_sd_source"] = "reported"
        elif len(am) >= 2 and g.depth_m.notna().any():
            D.loc[idx, "age_c"] = _interp(g.depth_m, am.d, am.a)
            D.loc[idx, "age_top"] = _interp(g.depth_top_m, am.d, am.a)
            D.loc[idx, "age_bot"] = _interp(g.depth_bot_m, am.d, am.a)
            D.loc[idx, "age_source"] = "interpolated from age model " + str(int(sel[sel.site_id == s].dataset_id.iloc[0]))
            D.loc[idx, "age_extrapolated"] = ((g.depth_m < am.d.min() - 1e-6) | (g.depth_m > am.d.max() + 1e-6)).values
            if am.s.notna().sum() >= 2:
                D.loc[idx, "age_sd"] = _interp(g.depth_m, am.d[am.s.notna()], am.s[am.s.notna()])
                D.loc[idx, "age_sd_source"] = "interpolated from age model"
    # undated core-top samples -> Late Holocene (flagged)
    ct = D.age_c.isna() & (D.depth_bot_m <= config.CORE_TOP_MAX_DEPTH_M)
    a0, a1 = config.CORE_TOP_AGE_KA
    D.loc[ct, "age_c"] = (a0 + a1) / 2
    D.loc[ct, "age_top"], D.loc[ct, "age_bot"] = a0, a1
    D.loc[ct, "age_sd"] = (a1 - a0) / 4
    D.loc[ct, "age_source"] = "assumed core top (Late Holocene)"
    D.loc[ct, "age_sd_source"] = "assumed core top"
    # fill missing top/bottom ages with the centre age; missing uncertainties with the default
    D["age_top"] = D.age_top.fillna(D.age_c)
    D["age_bot"] = D.age_bot.fillna(D.age_c)
    swap = D.age_top > D.age_bot
    D.loc[swap, ["age_top", "age_bot"]] = D.loc[swap, ["age_bot", "age_top"]].values
    miss = D.age_c.notna() & D.age_sd.isna()
    D.loc[miss, "age_sd"] = D.loc[miss, "age_c"].abs() * config.DEFAULT_AGE_RE_2S / 2
    D.loc[miss, "age_sd_source"] = f"assumed {config.DEFAULT_AGE_RE_2S:.0%} (2σ)"
    D["age_c"] = D.age_c.astype(float)
    return D


# ---------------------------------------------------------------------------
# 2. Core equations (vectorised; work on scalars, 1-D arrays or MC matrices)
# ---------------------------------------------------------------------------
def th230_auth_factor(t, eq="5b", lam230=config.LAMBDA230, lam234=config.LAMBDA234):
    f = 1.0 - np.exp(-lam230 * t)
    if eq == "5b":
        f = f + lam230 / (lam230 - lam234) * (np.exp(-lam234 * t) - np.exp(-lam230 * t)) \
            * (config.U234_U238_SEAWATER - 1.0)
    return f


def calc_chain(th230, th232, u238, th230xs, th230xs0, t, z, lith, beta, lam230, th_dust, eq="5b"):
    """Return dict of all intermediate quantities. Any input may be an array (MC)."""
    th_lith = lith * th232
    # negative authigenic U is unphysical (lithogenic ratio too high for the site): set to zero
    u_auth = np.clip(u238 - th_lith, 0, None)
    th_auth = u_auth * th230_auth_factor(t, eq, lam230=lam230)
    xs_raw = th230 - th_lith - th_auth
    # path selection: raw triplet -> xs -> xs0
    xs = np.where(np.isfinite(xs_raw), xs_raw, th230xs)
    xs0_from_xs = xs * np.exp(lam230 * t)
    xs0 = np.where(np.isfinite(xs0_from_xs), xs0_from_xs, th230xs0)
    sbmar = beta * z / xs0                                   # g / m2 / a
    th232_gg = th232 / config.SA_TH232
    ec = th232_gg / th_dust
    return {"th230_lith": th_lith, "u238_auth": u_auth, "th230_auth": th_auth, "th230xs": xs,
            "th230xs0": xs0, "sbmar": sbmar, "th232_gg": th232_gg, "ec": ec, "dmar": ec * sbmar}


# ---------------------------------------------------------------------------
# 3. Full calculation with Monte Carlo uncertainty
# ---------------------------------------------------------------------------
def compute(D: pd.DataFrame, S: pd.DataFrame, n_mc: int = 2000, eq: str = "5b", seed: int = 42):
    """Compute 230Th-normalised SBMAR, EC and DMAR for every (non-duplicate) D-sample."""
    rng = np.random.default_rng(seed)
    D = D[D.duplicate_of.isna()].copy()
    site = S.set_index("site_id")
    z = D.site_id.map(site.water_depth_m).astype(float).values
    lith = D.site_id.map(site.lith_ratio_238U_232Th).astype(float).values
    t = D.age_c.astype(float).values

    def val(c):
        return D[c].astype(float).values

    def sd(c, default_re2s=config.DEFAULT_ACTIVITY_RE_2S):
        v, s = val(c), val(c + "_sd")
        assumed = np.isfinite(v) & ~np.isfinite(s)
        s = np.where(assumed, np.abs(v) * default_re2s / 2, s)
        return s, assumed

    th230, th232, u238 = val("th230"), val("th232"), val("u238")
    xsr, xs0r = val("th230xs"), val("th230xs0")
    # if the raw triplet is incomplete, do not mix: use the authors' xs / xs0
    raw_ok = np.isfinite(th230) & np.isfinite(th232) & np.isfinite(u238)
    th230_in = np.where(raw_ok, th230, np.nan)
    xs_in = np.where(raw_ok, np.nan, xsr)
    xs0_in = np.where(raw_ok | np.isfinite(xsr), np.nan, xs0r)

    central = calc_chain(th230_in, th232, u238, xs_in, xs0_in, t, z, lith,
                         config.BETA230, config.LAMBDA230, config.TH232_IN_DUST, eq)

    # ---- Monte Carlo
    s230, a230 = sd("th230"); s232, a232 = sd("th232"); s238, a238 = sd("u238")
    sxs, axs = sd("th230xs"); sxs0, axs0 = sd("th230xs0")
    ts = D.age_sd.astype(float).values
    n = len(D)

    def draw(mu, sigma):
        return mu[None, :] + rng.standard_normal((n_mc, n)) * np.nan_to_num(sigma)[None, :]

    mc = calc_chain(draw(th230_in, s230), draw(th232, s232), draw(u238, s238),
                    draw(xs_in, sxs), draw(xs0_in, sxs0), np.clip(draw(t, ts), 0, None), z[None, :],
                    draw(lith, np.full(n, config.LITH_RATIO_ABS_ERR / 2)),
                    config.BETA230 * (1 + rng.standard_normal((n_mc, 1)) * config.BETA230_RE / 2),
                    config.LAMBDA230 * (1 + rng.standard_normal((n_mc, 1)) * config.LAMBDA230_RE / 2),
                    config.TH232_IN_DUST * (1 + rng.standard_normal((n_mc, 1)) * config.TH232_IN_DUST_RE / 2),
                    eq)

    out = D.copy()
    out["calc_path"] = np.select([raw_ok, np.isfinite(xs_in), np.isfinite(xs0_in)],
                                 ["raw 230Th-232Th-238U", "author 230Th_xs", "author 230Th_xs0"], "none")
    out["lith_ratio"] = lith
    out["water_depth_m"] = z
    out["activity_errors_assumed"] = (a230 | a232 | a238 | axs | axs0)
    for k, v in central.items():
        out[k] = v
    for k in ("th230xs0", "sbmar", "ec", "dmar"):
        lo, hi = np.nanpercentile(mc[k], [2.275, 97.725], axis=0)
        out[f"{k}_lo2s"], out[f"{k}_hi2s"] = lo, hi
        with np.errstate(divide="ignore", invalid="ignore"):
            out[f"{k}_re2s"] = (hi - lo) / 2 / np.abs(out[k])
    # D3v1_01-style quadrature relative error (for continuity with the original notebook)
    with np.errstate(divide="ignore", invalid="ignore"):
        re = lambda s, v: 2 * s / np.abs(v)  # noqa: E731
        age_re = re(ts, t)
        lith_re = np.sqrt(re(s232, th232) ** 2 + (config.LITH_RATIO_ABS_ERR / lith) ** 2)
        uauth_re = np.sqrt(re(s238, u238) ** 2 + lith_re ** 2)
        thauth_re = np.sqrt(uauth_re ** 2 + config.LAMBDA230_RE ** 2 + age_re ** 2)
        xs_re = np.sqrt(re(s230, th230) ** 2 + thauth_re ** 2 + lith_re ** 2)
        xs0_re = np.sqrt(xs_re ** 2 + config.LAMBDA230_RE ** 2 + age_re ** 2)
        sbmar_re = np.sqrt(xs0_re ** 2 + config.BETA230_RE ** 2)
        ec_re = np.sqrt(re(s232, th232) ** 2 + config.TH232_IN_DUST_RE ** 2)
        out["dmar_re2s_d3v1_quadrature"] = np.sqrt(ec_re ** 2 + sbmar_re ** 2)
    # quality flags
    out["flag_negative_xs"] = out.th230xs <= 0
    out["flag_no_age"] = ~np.isfinite(t)
    out["flag_no_water_depth"] = ~np.isfinite(z)
    out["flag_negative_u_auth"] = (out.u238 - out.th230_lith) < 0   # before clipping to zero
    out["flag_too_old"] = out.age_c > config.MAX_AGE_TH_NORMALISATION_KA
    out["dmar_valid"] = (np.isfinite(out.dmar) & (out.dmar > 0) & ~out.flag_negative_xs
                         & ~out.flag_too_old & np.isfinite(out.dmar_re2s))
    out["flag_ec_gt1"] = out.ec > 1     # more 232Th than pure dust: non-eolian lithogenic input
    out["flag_xs_unresolved"] = (out.th230xs0 < config.MIN_TH230XS0) | (out.th230xs0_lo2s <= 0)
    out["dmar_reliable"] = (out.dmar_valid & (out.dmar_re2s <= config.MAX_DMAR_RE2S_RELIABLE)
                            & ~out.flag_xs_unresolved)
    return out


# ---------------------------------------------------------------------------
# 4. Exact re-implementation of D3v1_01 (for validation only)
# ---------------------------------------------------------------------------
def legacy_d3v1(info: dict, DS: pd.DataFrame, Age: pd.DataFrame) -> pd.DataFrame:
    """Replicates the calculation cell of D3v1_01.ipynb (constants and steps unchanged)."""
    lam, lam_re = 0.009170554, 0.11 / 75.584
    beta, beta_re = 0.0255529, 0.0005 / 0.0255529
    a232, th_dust, th_dust_re = 246186, 13e-6, 3 / 10.7
    out = DS.iloc[:, :4].copy()
    dep, age, are = Age["Depth [m]"].values, Age["Age [ka B.P.]"].values, Age["Age R.E. [frac., 2σ]"].values

    def two_nearest(x):
        dd = np.abs(dep - x)
        c1 = int(np.nanargmin(dd)); dd = dd.astype(float); dd[c1] = np.nan
        c2 = int(np.nanargmin(dd))
        lo, hi = min(c1, c2), max(c1, c2)
        f = age[lo] + (x - dep[lo]) * (age[hi] - age[lo]) / (dep[hi] - dep[lo])
        return f, np.sqrt(are[lo] ** 2 + are[hi] ** 2)

    for col, name in ((Dc, "Age center"), (Dtop, "Age top"), (Dbot, "Age bottom")):
        res = [two_nearest(x) for x in DS[col].values]
        out[f"{name} [ka B.P.]"] = [r[0] for r in res]
        out[f"{name} R.E. [frac., 2σ]"] = [r[1] for r in res]
    t, tre = out[Ac].values, out[AcRE].values
    th230, th230re = DS["ATh230 [dpm/g]"].values, DS["ATh230 R.E. [frac., 2σ]"].values
    th232, th232re = DS["ATh232 [dpm/g]"].values, DS["ATh232 R.E. [frac., 2σ]"].values
    u238, u238re = DS["AU238 [dpm/g]"].values, DS["AU238 R.E. [frac., 2σ]"].values
    lc, lce = float(info["Lith. Corr."]), float(info["Lith. Corr. Abs. Err."])
    lith = th232 * lc; lith_re = np.sqrt(th232re ** 2 + (lce / lc) ** 2)
    ua = u238 - lith; ua_re = np.sqrt(u238re ** 2 + lith_re ** 2)
    ta = ua * (1 - np.exp(-lam * t)); ta_re = np.sqrt(ua_re ** 2 + lam_re ** 2 + tre ** 2)
    xs = th230 - ta - lith; xs_re = np.sqrt(th230re ** 2 + ta_re ** 2 + lith_re ** 2)
    xs0 = xs * np.exp(lam * t); xs0_re = np.sqrt(xs_re ** 2 + lam_re ** 2 + tre ** 2)
    sb = -float(info["Elevation [m]"]) * beta / xs0; sb_re = np.sqrt(xs0_re ** 2 + beta_re ** 2)
    ec = th232 / a232 / th_dust; ec_re = np.sqrt(th232re ** 2 + th_dust_re ** 2)
    out["Th230xs0 [dpm/g]"] = xs0
    out[SBMAR], out[SBMARRE] = sb, sb_re
    out[EC], out[ECRE] = ec, ec_re
    out[DMAR], out[DMARRE] = ec * sb, np.sqrt(ec_re ** 2 + sb_re ** 2)
    return out
