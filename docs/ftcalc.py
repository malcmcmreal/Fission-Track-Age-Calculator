"""
ftcalc – LA-ICP-MS fission-track age calculator (core maths, plots and exports).

Runs in the browser through Pyodide (numpy, pandas, matplotlib, openpyxl, xlsxwriter) and
equally in ordinary CPython. Ported from age_calculation.py, plotting.py and Simple_GUI.ipynb
(M. McMillan, University of Melbourne), with the fixes listed in README.md (“Method review”).

Ages follow the ξ (aggregate factor) approach of Hasebe et al. (2004):
    t = 1/λd · ln(1 + λd · ξ · ρs / [238U]),   ξ = M238 / (λf · N0 · d · R · q · 1e-6)
Zero-track grains use the EDM-equivalent induced count of Vermeesch (2017), exactly as
IsoplotR does. Central ages use Galbraith (2005, eq. 6.9), the same estimating equation as
IsoplotR’s continuous_mixture(), solved here by bisection so it always converges.
"""
import base64
import datetime as _dt
import io
import json
import math

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec as gs

VERSION = "1.1"

STATE = {"raw": {}, "sheets": [], "sheet": None, "grains": None, "lengths": None,
         "meta": {}, "res": None, "cfg": None}

MINERALS = {
    "Apatite": dict(R=7.17e-4, q=0.93, d=3.21),
    "Zircon": dict(R=5.4e-4, q=0.93, d=4.7),
    "Monazite": dict(R=5.39e-4, q=0.93, d=5.15),
}
DEFAULT_CFG = dict(R=7.17e-4, q=0.93, d=3.21, M=238.051, ld=1.55125e-10, lf=8.52e-17,
                   No=6.0221409e23, mineral="Apatite", uerr="2se", excluded=[],
                   etchant="5.5M HNO3", rmr0model="2007", eclmodel="2007", cap084=True,
                   pooled_err="poisson", ca_method="galbraith", xi_err=0.0,
                   lbad_exclude=True, decimals=1, u_total=False)

# ²³⁸U atoms per total-U mass: IsoplotR's absolute ζ uses M(U) × (1 + 238U/235U)/(238U/235U)
U_NAT, U238_U235 = 238.02891, 137.818

META_KEYS = ["Sample", "IGSN", "Analyst", "Collector", "Rock", "Country", "Region", "Lat",
             "Long", "Elevation", "Primary Std.", "Sec. Std.", "Mean Sec. Std.",
             "Sec. Std. Error", "Spot Size", "Lab", "Etchant", "Etch Time", "Etch Temp",
             "Date", "Software"]


def _j(obj):
    """JSON with NaN/inf -> null and numpy types made plain."""
    def conv(o):
        if isinstance(o, dict):
            return {str(k): conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating, float)):
            o = float(o)
            return o if math.isfinite(o) else None
        if isinstance(o, np.bool_):
            return bool(o)
        if isinstance(o, np.ndarray):
            return conv(o.tolist())
        if o is pd.NaT:
            return None
        return o
    return json.dumps(conv(obj))


# --------------------------------------------------------------------------- statistics
def _gammq(a, x):
    """Regularised upper incomplete gamma Q(a, x) (Numerical Recipes gser/gcf)."""
    if not (np.isfinite(a) and np.isfinite(x)) or a <= 0 or x < 0:
        return float("nan")
    if x == 0:
        return 1.0
    gln = math.lgamma(a)
    if x < a + 1:
        ap, s, d = a, 1.0 / a, 1.0 / a
        for _ in range(1000):
            ap += 1
            d *= x / ap
            s += d
            if abs(d) < abs(s) * 1e-15:
                break
        return max(0.0, 1.0 - s * math.exp(-x + a * math.log(x) - gln))
    b = x + 1 - a
    c, d = 1e300, 1.0 / b
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - gln) * h


def chi2_sf(x, k):
    return _gammq(k / 2.0, x / 2.0)


def chi2_stat(t, st):
    """Homogeneity χ² on log ages (Galbraith 2005; as IsoplotR central.default)."""
    z = np.log(t)
    s = st / t
    return float(np.sum((z / s) ** 2) - np.sum(z / s ** 2) ** 2 / np.sum(1 / s ** 2))


def central_age_galbraith(t, st):
    """Central age (Galbraith 2005, p.100, eq. 6.9): μ = Σwz/Σw, Σw²(z−μ)² = Σw,
    w = 1/(σ² + s²). Same equation IsoplotR solves; bisection on log σ always converges.
    Returns (age, 1σ, dispersion %, 1σ of dispersion %)."""
    t = np.asarray(t, float)
    st = np.asarray(st, float)
    z = np.log(t)
    s = st / t

    def mu_g(sig):
        w = 1.0 / (sig ** 2 + s ** 2)
        mu = np.sum(w * z) / np.sum(w)
        return mu, np.sum(w ** 2 * (z - mu) ** 2) - np.sum(w), w

    _, g0, _ = mu_g(0.0)
    if len(z) < 2 or g0 <= 0:
        sig = 0.0
    else:
        lo, hi = -14.0, math.log(10.0)
        while mu_g(math.exp(hi))[1] > 0 and hi < 10:
            hi += 1
        for _ in range(200):
            m = 0.5 * (lo + hi)
            if mu_g(math.exp(m))[1] > 0:
                lo = m
            else:
                hi = m
            if hi - lo < 1e-12:
                break
        sig = math.exp(0.5 * (lo + hi))
    mu, _, w = mu_g(sig)
    ca = math.exp(mu)
    ssig = 1 / math.sqrt(2 * sig ** 2 * np.sum(w ** 2)) if sig > 0 else float("nan")
    return ca, ca / math.sqrt(np.sum(w)), 100 * sig, 100 * ssig


def central_age_legacy(t, st, pooled):
    """The original sheet's Newton–Raphson routine (Seiler VBA port), kept for comparison."""
    z = np.log(np.asarray(t, float))
    s = np.asarray(st, float) / np.asarray(t, float)
    si, mu, it = 0.0, math.log(pooled), 20
    try:
      with np.errstate(all="ignore"):
          for _ in range(1, 17):
              c = z - mu
              b = si ** 2 + s ** 2
              dsi = si - np.sum(c ** 2 / b ** 2 - 1 / b) / np.sum(1 / b ** 2 - 2 * c ** 2 / b ** 3)
              si = 0 if si / mu > 100 else dsi
          for _ in range(1, it):
              w = 1 / (si ** 2 + s ** 2)
              denom = np.sum(w)
              mu = np.sum(z * w) / denom
              for _ in range(1, it):
                  c = z - mu
                  b = si ** 2 + s ** 2
                  dsi = si - np.sum(c ** 2 / b ** 2 - 1 / b) / np.sum(1 / b ** 2 - 2 * c ** 2 / b ** 3)
                  if si == 0:
                      break
                  if abs((dsi - si) / si) < 1e-5:
                      break
                  si = 0 if si / mu > 100 else dsi
          return math.exp(mu), math.sqrt(1 / denom) * math.exp(mu), 100 * si
    except Exception:
        return float("nan"), float("nan"), float("nan")


# --------------------------------------------------------------------------- reading
def _norm(s):
    return "".join(ch for ch in str(s).lower() if ch.isalnum() or ch in "?")


ALIASES_G = {
    "id": ["grain/micaid", "grainmicaid", "grainid", "grain"],
    "ns": ["tracks", "ns"],
    "area": ["area", "areacm2"],
    "density": ["density"],
    "dpar": ["gdpar", "dpar", "averagedparµmm", "averagedparμmm"],
    "dpar_sd": ["gdparstd", "dparstd", "dparstddeviation"],
    "note": ["gnote", "notes", "note"],
    "bad": ["bad?", "bad"],
    "cl": ["cl"],
    "rmr0": ["rmr0"],
    "sm": ["sm"], "sm_e": ["sm2std", "sm2se", "sm2sd", "sm1se"],
    "th": ["th"], "th_e": ["th2std", "th2se", "th2sd", "th1se"],
    "u": ["u"], "u_e": ["u2std", "u2se", "u2sd", "u1se"],
}
ALIASES_L = {
    "lid": ["lengthid"], "lno": ["lengthno"], "type": ["type"], "length": ["length"],
    "zdepth": ["zdepth"], "true": ["truelength"], "azimuth": ["azimuth"], "dip": ["dip"],
    "cang": ["cangle", "angletocaxis"], "ldpar": ["ldpar"], "ldpar_sd": ["ldparstd"],
    "lnote": ["lnote"], "lbad": ["bad?", "bad"],
}


def _block(raw, hdr_row, c0, c1, aliases):
    names = [_norm(v) for v in raw.iloc[hdr_row, c0:c1]]
    cols = {}
    for key, al in aliases.items():
        for a in al:
            if a in names:
                cols[key] = c0 + names.index(a)
                break
    body = raw.iloc[hdr_row + 1:, :]
    first = cols.get("id", cols.get("lid", c0))
    keep = []
    for i, v in enumerate(body.iloc[:, first]):
        if pd.isna(v) or str(v).strip() == "":
            break
        keep.append(i)
    body = body.iloc[keep]
    out = pd.DataFrame({k: body.iloc[:, c].values for k, c in cols.items()})
    return out, cols


def open_workbook(path):
    xl = pd.ExcelFile(path)
    STATE["raw"] = {}
    sheets = []
    for name in xl.sheet_names:
        raw = pd.read_excel(xl, sheet_name=name, header=None)
        STATE["raw"][name] = raw
        ok = any(_norm(v) in ("grain/micaid", "grainmicaid") for v in raw.iloc[:, 0].astype(str))
        n = 0
        if ok:
            try:
                n = len(_parse(raw)[0])
            except Exception:
                ok = False
        sheets.append(dict(name=name, ok=ok, n=n))
    STATE["sheets"] = sheets
    return _j(dict(sheets=sheets))


def _parse(raw):
    col0 = [_norm(v) for v in raw.iloc[:, 0]]
    hdr = next(i for i, v in enumerate(col0) if v in ("grain/micaid", "grainmicaid"))
    names = [_norm(v) for v in raw.iloc[hdr]]
    lstart = names.index("lengthid") if "lengthid" in names else raw.shape[1]
    g, gcols = _block(raw, hdr, 0, lstart, ALIASES_G)
    if lstart < raw.shape[1]:
        L, _ = _block(raw, hdr, lstart, raw.shape[1], ALIASES_L)
    else:
        L = pd.DataFrame(columns=list(ALIASES_L))
    meta = {}
    mrow = next((i for i, v in enumerate(col0) if v == "sample"), None)
    if mrow is not None and mrow + 1 < raw.shape[0]:
        for c in range(raw.shape[1]):
            k = raw.iat[mrow, c]
            if isinstance(k, str) and k.strip():
                v = raw.iat[mrow + 1, c]
                if isinstance(v, (pd.Timestamp, _dt.datetime, _dt.date)):
                    v = pd.Timestamp(v).strftime("%d/%m/%Y")
                meta[k.strip()] = None if (v is None or (isinstance(v, float) and np.isnan(v))) else v
    # aliases used by the notebook
    if "Sec. 2SE" in meta and "Sec. Std. Error" not in meta:
        meta["Sec. Std. Error"] = meta["Sec. 2SE"]

    g["id"] = g["id"].astype(str).str.strip()
    g["label"] = g["id"].str.replace("Grain", "", regex=False).str.strip()
    g["u_raw"] = g["u"].astype(str) if "u" in g else ""
    for k in ["ns", "area", "density", "dpar", "dpar_sd", "cl", "rmr0", "sm", "sm_e", "th", "th_e", "u", "u_e"]:
        g[k] = pd.to_numeric(g[k], errors="coerce") if k in g else np.nan
    for k in ["note", "bad"]:
        g[k] = g[k].where(g[k].notna(), "").astype(str).str.strip() if k in g else ""
    g["bad"] = g["bad"].str.lower().isin(["yes", "y", "true", "1", "x"])
    for k in ["lno", "length", "zdepth", "true", "azimuth", "dip", "cang", "ldpar", "ldpar_sd"]:
        L[k] = pd.to_numeric(L[k], errors="coerce") if k in L else np.nan
    for k in ["lid", "type", "lnote", "lbad"]:
        L[k] = L[k].where(L[k].notna(), "").astype(str).str.strip() if k in L else ""
    L["lbad"] = L["lbad"].str.lower().isin(["yes", "y", "true", "1", "x"])
    return g.reset_index(drop=True), L.reset_index(drop=True), meta


def select_sample(sheet):
    g, L, meta = _parse(STATE["raw"][sheet])
    STATE.update(sheet=sheet, grains=g, lengths=L, meta=meta, res=None)
    grains = [dict(id=r.id, label=r.label, ns=r.ns, area=r.area, U=r.u, bad=bool(r.bad), note=r.note)
              for r in g.itertuples()]
    warn = []
    if g["u_e"].isna().all():
        warn.append("No U uncertainty column found (expected U_2std or U_2SE).")
    return _j(dict(sheet=sheet, meta=meta, grains=grains, nlengths=int(L["true"].notna().sum()),
                   haveCl=bool(g["cl"].notna().any()), haveRmr0=bool(g["rmr0"].notna().any()),
                   warnings=warn))


# --------------------------------------------------------------------------- calculation
def xi_factor(c):
    """ξ in yr cm² ppm. With u_total, [U] is treated as total U (as NIST 612 calibration gives) and only the
    238U fraction is counted: M238 is replaced by M(U)·(1+R)/R = 239.757 g/mol (as IsoplotR does)."""
    M = U_NAT * (1 + U238_U235) / U238_U235 if c.get("u_total") else c["M"]
    return M / (c["lf"] * c["No"] * c["d"] * c["R"] * c["q"] * 1e-6)


def rmr0_from_dpar(dpar, etchant, model, cap=True):
    dpar = np.asarray(dpar, float)
    if etchant == "5M HNO3":
        d55 = 0.9231 * dpar + 0.2515          # 5.0 M → 5.5 M equivalent (Ketcham et al. 2007)
    elif etchant == "5.5M HNO3":
        d55 = dpar
    else:
        return np.full(dpar.shape, np.nan)
    with np.errstate(invalid="ignore"):
        if model == "2007":
            r = 0.84 * ((4.58 - d55) / 2.98) ** 0.21
        else:
            r = 1 - np.exp(0.647 * (d55 - 1.75) - 1.834)
    if cap:
        r = np.where(np.isfinite(r), np.minimum(r, 0.84), r)
    return r


def ecl_from_rmr0(rmr0, model):
    rmr0 = np.asarray(rmr0, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        if model == "2007":
            return 1 - ((rmr0 / 0.857015) ** (1 / 0.23) + 0.13)
        return (np.log(1 - rmr0) + 1.834) / 2.107


def _reasons(g):
    reason = pd.Series("", index=g.index, dtype=object)
    ustr = g["u_raw"].str.lower()
    reason[g["area"].isna() | (g["area"] <= 0)] = "Did not measure (no area)"
    m = (reason == "") & (ustr.str.contains("below") | ustr.str.contains("lod") | (g["u"] == 0))
    reason[m] = "[U] below detection limit"
    reason[(reason == "") & g["u"].isna()] = "Grain lost during LA-ICP-MS (no U)"
    reason[(reason == "") & ~(g["u_e"] > 0)] = "No U uncertainty"
    reason[(reason == "") & g["ns"].isna()] = "No track count"
    return reason


def compute(cfg_json):
    c = dict(DEFAULT_CFG)
    c.update(json.loads(cfg_json) if isinstance(cfg_json, str) else cfg_json)
    STATE["cfg"] = c
    g = STATE["grains"].copy()
    L = STATE["lengths"].copy()
    xi = xi_factor(c)
    ld = c["ld"]
    efac = 0.5 if c["uerr"] == "2se" else 1.0

    reason = _reasons(g)
    excl = set(map(str, c.get("excluded", [])))
    reason[(reason == "") & g["id"].isin(excl)] = "User removed (bad, lost or other)"
    g["reason"] = reason
    g["incl"] = reason == ""

    g["sU"] = g["u_e"] * efac
    g["sTh"] = g["th_e"] * efac
    g["sSm"] = g["sm_e"] * efac
    g["ps"] = g["ns"] / g["area"]
    with np.errstate(invalid="ignore", divide="ignore"):
        ri = g["u"] / (g["area"] * g["sU"] ** 2)     # EDM-equivalent ρi (Vermeesch 2017; IsoplotR)
        Ni = (g["u"] / g["sU"]) ** 2                # EDM-equivalent induced count
        zero = g["ns"] == 0
        t_pos = np.log(1 + xi * ld * g["ps"] / g["u"]) / ld * 1e-6
        t_zero = np.log(1 + xi * ld * ri * 0.5 / (Ni + 0.5)) / ld * 1e-6
        g["age"] = np.where(zero, t_zero, t_pos)
        g["age_se"] = np.where(zero, g["age"] * np.sqrt(1 / 0.5 + 1 / (Ni + 0.5)),
                               g["age"] * np.sqrt(1 / g["ns"] + (g["sU"] / g["u"]) ** 2))
    th = g["th"].fillna(0)
    sm = g["sm"].fillna(0)
    g["eU"] = g["u"] + 0.238 * th + 0.0012 * sm
    g["eU_se"] = np.sqrt(g["sU"] ** 2 + (0.238 * g["sTh"].fillna(0)) ** 2 + (0.0012 * g["sSm"].fillna(0)) ** 2)
    g["rmr0D"] = rmr0_from_dpar(g["dpar"], c["etchant"], c["rmr0model"], c["cap084"])
    g["eCl"] = ecl_from_rmr0(g["rmr0"], c["eclmodel"])
    bad_age = g["incl"] & ~(np.isfinite(g["age"]) & (g["age"] > 0) & np.isfinite(g["age_se"]))
    g.loc[bad_age, "reason"] = "Age could not be calculated"
    g.loc[bad_age, "incl"] = False

    k = g[g["incl"]]
    n = len(k)
    S = dict(n=n, xi=xi, zeta_isoplotr=200 * xi, n_total=len(g))
    rel_xi = c["xi_err"] / 100.0
    if n:
        ns_tot = k["ns"].sum()
        UA = (k["u"] * k["area"]).sum()
        pooled = np.log(1 + xi * ld * ns_tot / UA) / ld * 1e-6
        rel = math.sqrt((1 / ns_tot if ns_tot > 0 else np.nan) + ((k["area"] * k["sU"]) ** 2).sum() / UA ** 2)
        pooled_poisson = pooled * math.sqrt(rel ** 2 + rel_xi ** 2)
        # legacy: weighted scatter of single-grain ages (final_age in the original sheet)
        f = 1 / (np.sqrt(2 * np.pi) * k["age_se"] / k["age"])
        fk = f / f.sum()
        pooled_legacy = math.sqrt(((k["age"] - pooled) ** 2 * fk).sum()) / math.sqrt(n - 1) if n > 1 else np.nan
        X2 = chi2_stat(k["age"].values, k["age_se"].values) if n > 1 else np.nan
        P = chi2_sf(X2, n - 1) * 100 if n > 1 else np.nan
        ca, ca_se, disp, disp_se = central_age_galbraith(k["age"].values, k["age_se"].values)
        la, la_se, ldisp = central_age_legacy(k["age"].values, k["age_se"].values, pooled)
        if c["ca_method"] == "legacy":
            C, C_se, D, D_se = la, la_se, ldisp, np.nan
        else:
            C, C_se, D, D_se = ca, ca_se, disp, disp_se
        C_se = math.sqrt(C_se ** 2 + (C * rel_xi) ** 2) if np.isfinite(C_se) else C_se
        S.update(ns_tot=ns_tot, area_tot=k["area"].sum(), ps_mean=k["ps"].mean(),
                 pooled=pooled, pooled_se=pooled_poisson if c["pooled_err"] == "poisson" else pooled_legacy,
                 pooled_se_poisson=pooled_poisson, pooled_se_legacy=pooled_legacy,
                 chi2=X2, p=P, chi_pass=bool(P > 5) if np.isfinite(P) else None,
                 central=C, central_se=C_se, disp=D, disp_se=D_se,
                 central_galbraith=[ca, ca_se, disp], central_legacy=[la, la_se, ldisp],
                 U_mean=k["u"].mean(), U_sd=k["u"].std(ddof=0), Th_mean=k["th"].mean(), Th_sd=k["th"].std(ddof=0),
                 eU_mean=k["eU"].mean(), eU_sd=k["eU"].std(ddof=0),
                 dpar_mean=k["dpar"].mean(), dpar_sd=k["dpar"].std(ddof=0),
                 rmr0_mean=k["rmr0"].mean(), rmr0_sd=k["rmr0"].std(ddof=0),
                 rmr0D_mean=k["rmr0D"].mean(), rmr0D_sd=k["rmr0D"].std(ddof=0),
                 cl_mean=k["cl"].mean(), cl_sd=k["cl"].std(ddof=0),
                 eCl_mean=k["eCl"].mean(), eCl_sd=k["eCl"].std(ddof=0),
                 nzero=int((k["ns"] == 0).sum()))
    # lengths
    Lk = L[L["true"].notna()]
    if c["lbad_exclude"]:
        Lk = Lk[~Lk["lbad"]]
    if len(Lk):
        Lk = Lk.copy()
        Lk["rmr0D"] = rmr0_from_dpar(Lk["ldpar"], c["etchant"], c["rmr0model"], c["cap084"])
        edges = np.arange(0, 21, 1.0)
        counts, _ = np.histogram(Lk["true"].clip(0, 19.999), bins=edges)
        S.update(l_n=len(Lk), mtl=Lk["true"].mean(), mtl_sd=Lk["true"].std(ddof=1) if len(Lk) > 1 else np.nan,
                 mtl_se=Lk["true"].std(ddof=1) / math.sqrt(len(Lk)) if len(Lk) > 1 else np.nan,
                 l_dpar_mean=Lk["ldpar"].mean(), l_rmr0D_mean=Lk["rmr0D"].mean(),
                 l_rmr0D_sd=Lk["rmr0D"].std(ddof=1) if len(Lk) > 1 else np.nan,
                 l_hist=counts.tolist(), l_excluded=int(L["true"].notna().sum() - len(Lk)))
    else:
        S.update(l_n=0)
    STATE["res"] = dict(g=g, L=Lk, S=S, c=c)
    cols = ["id", "label", "incl", "reason", "bad", "note", "ns", "area", "ps", "u", "sU", "th", "sTh",
            "eU", "eU_se", "age", "age_se", "dpar", "dpar_sd", "cl", "rmr0", "rmr0D", "eCl"]
    rows = g[cols].replace({np.nan: None}).to_dict(orient="records")
    return _j(dict(summary=S, grains=rows))


# --------------------------------------------------------------------------- plotting
VARS = {
    "eU": ("eU", "eU_se", "[eU] (ppm)"), "U": ("u", "sU", "[U] (ppm)"),
    "Th": ("th", "sTh", "[Th] (ppm)"), "Dpar": ("dpar", "dpar_sd", "Dpar (µm)"),
    "eCl": ("eCl", None, "eCl (apfu)"), "Cl": ("cl", None, "Cl (wt%)"),
    "rmr0": ("rmr0", None, "rmr0"), "rmr0D": ("rmr0D", None, "rmr0 from Dpar"),
    "Ns": ("ns", None, "Ns (tracks)"), "ps": ("ps", None, "ρs (tracks cm⁻²)"),
    "age": ("age", "age_se", "Age (Ma)"),
}


class MidpointNormalize(matplotlib.colors.Normalize):
    """Colour scale centred on the mean (as in the original plotting.py)."""
    def __init__(self, vmin=None, vmax=None, vcenter=None, clip=False):
        self.vcenter = vcenter
        super().__init__(vmin, vmax, clip)

    def __call__(self, value, clip=None):
        x, y = [self.vmin, self.vcenter, self.vmax], [0, 0.5, 1]
        return np.ma.masked_array(np.interp(value, x, y))


def _norm_for(vals, mid):
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    if not len(v):
        return None
    lo, hi = v.min(), v.max()
    if hi <= lo:
        hi = lo + 1e-9
    if mid:
        return MidpointNormalize(vmin=lo, vmax=hi, vcenter=min(max(v.mean(), lo + 1e-12), hi - 1e-12))
    return matplotlib.colors.Normalize(lo, hi)


def _cbar(cb, vals, mid):
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    if mid and len(v) > 1 and v.max() > v.min():
        t = np.unique(np.r_[np.linspace(v.min(), v.mean(), 3), np.linspace(v.mean(), v.max(), 3)])
        cb.set_ticks(t)
        cb.set_ticklabels([f"{x:.3g}" for x in t])
    return cb


def _style(p):
    plt.rcdefaults()
    plt.rcParams.update({"font.size": p.get("font", 10), "axes.titlesize": p.get("font", 10) + 1,
                         "axes.labelsize": p.get("font", 10) + 1, "svg.fonttype": "none",
                         "pdf.fonttype": 42, "xtick.direction": p.get("ticks", "out"),
                         "ytick.direction": p.get("ticks", "out")})


def _age_text(S, p, removed):
    d = p.get("decimals", 1)
    cl = "Central Age" if STATE["res"]["c"]["ca_method"] != "legacy" else "Central Age (legacy)"
    lines = [f"Pooled Age = {S['pooled']:.{d}f} ± {S['pooled_se']:.{d}f} Ma",
             f"{cl} = {S['central']:.{d}f} ± {S['central_se']:.{d}f} Ma",
             f"χ² = {S['chi2']:.1f}", f"p(χ²) = {S['p']:.1f}% ({'Pass' if S['chi_pass'] else 'Fail'})",
             f"Disp. = {S['disp']:.1f}%", "", f"Grains = {S['n']}"]
    if removed and p.get("list_removed", True):
        lines.append("Removed: " + ", ".join(removed[:14]) + (" …" if len(removed) > 14 else ""))
    return "\n".join(lines)


def _bands(ax, S, p, horiz=True):
    if not p.get("bands", True):
        return
    k = 2 if p.get("sig", "1") == "2" else 1
    sig = "2σ" if k == 2 else "1σ"
    f = ax.axhspan if horiz else ax.axvspan
    if p.get("show_pooled", True):
        f(S["pooled"] - k * S["pooled_se"], S["pooled"] + k * S["pooled_se"], facecolor="none",
          edgecolor="k", linestyle="--", linewidth=1.2, alpha=0.6, label=f"Pooled ±{sig}", zorder=4)
    if p.get("show_central", True):
        f(S["central"] - k * S["central_se"], S["central"] + k * S["central_se"], color=p.get("band_color", "cornflowerblue"),
          alpha=0.25, label=f"Central ±{sig}", zorder=5)


def _ages_panel(ax, cax, k, S, p, var, removed, pts, tag):
    """Single-grain ages in ascending order, coloured by `var` (plotting.py panel a/c)."""
    k = k.sort_values("age").reset_index(drop=True)
    x = np.arange(len(k))
    kk = 2 if p.get("sig", "1") == "2" else 1
    if p.get("hist", True) and len(k) > 3:
        ax.hist(k["age"], bins=max(int(len(k) / 2), 3), color="grey", edgecolor="black",
                orientation="horizontal", alpha=0.2, zorder=0)
    col = VARS.get(var, (None,))[0]
    cvals = k[col].values.astype(float) if col else None
    ax.errorbar(x, k["age"], yerr=kk * k["age_se"], linestyle="None", c="k", alpha=0.25, linewidth=2.2, zorder=1)
    if col and np.isfinite(cvals).any():
        cmap = plt.get_cmap(p.get("cmap", "coolwarm")).copy()
        cmap.set_bad("yellow")
        sc = ax.scatter(x, k["age"], marker="s", c=cvals, cmap=cmap, norm=_norm_for(cvals, p.get("midnorm", True)),
                        plotnonfinite=True, s=p.get("msize", 120), alpha=0.65, zorder=2)
        cb = _cbar(plt.colorbar(sc, cax=cax), cvals, p.get("midnorm", True))
        cb.set_label(VARS[var][2])
    else:
        ax.scatter(x, k["age"], marker="s", color="lightgrey", edgecolor="k", s=p.get("msize", 120), alpha=0.8, zorder=2)
        cax.axis("off")
    if p.get("labels", True):
        for i, lab in enumerate(k["label"]):
            ax.annotate(lab, (x[i], k["age"][i]), fontsize=max(p.get("font", 10) - 2, 5), weight="bold",
                        ha="center", va="center", color="k", alpha=0.8, zorder=3)
    if p.get("ylog"):
        ax.set_yscale("log")
    _bands(ax, S, p)
    if p.get("legend", True):
        ax.legend(loc="upper right", fontsize=p.get("font", 10) - 1)
    if p.get("textbox", True):
        ax.text(0.01, 0.99, _age_text(S, p, removed), style="italic", ha="left", va="top",
                transform=ax.transAxes, fontsize=p.get("font", 10))
    ax.set_title(f"{p.get('title') or STATE['meta'].get('Sample') or STATE['sheet']} single-grain ages")
    ax.set_ylabel("Age (Ma)")
    ax.set_xlabel("Grains in ascending age order")
    for i, r in k.iterrows():
        pts.append(dict(ax=ax, x=x[i], y=r["age"], gid=r["id"], tag=tag))


def _var_panel(ax, k, p, var, pts, tag, logy=False):
    """Grain variable in age order with mean ± SD band (plotting.py panel b/d)."""
    k = k.sort_values("age").reset_index(drop=True)
    col, ecol, lab = VARS[var]
    x = np.arange(len(k))
    y = k[col].astype(float)
    if ecol:
        ax.errorbar(x, y, yerr=k[ecol], linestyle="None", linewidth=2.2, color="k", alpha=0.2, zorder=1)
    ax.scatter(x, y, marker="o", color="white", edgecolor="none", s=90, zorder=2)
    if p.get("labels", True):
        for i, lab_ in enumerate(k["label"]):
            if np.isfinite(y[i]):
                ax.annotate(lab_, (x[i], y[i]), fontsize=max(p.get("font", 10) - 2, 5), weight="bold",
                            ha="center", va="center", color="#942222", zorder=3)
    else:
        ax.scatter(x, y, marker="o", color="#942222", s=25, zorder=3)
    yy = y[np.isfinite(y)]
    if len(yy):
        m, s = yy.mean(), yy.std(ddof=0)
        if var == "Dpar":
            s = k.loc[np.isfinite(y) & (k["dpar_sd"] > 0), "dpar_sd"].mean()
        ax.axhspan(m - s, m + s, alpha=0.2, color="cornflowerblue")
        fmt = ".3f" if var in ("eCl", "rmr0", "rmr0D") else ".2f"
        ax.text(0.01, 0.98, f"mean {lab}: {m:{fmt}} ± {s:{fmt}}", transform=ax.transAxes, ha="left", va="top",
                style="italic", color="cornflowerblue", fontsize=p.get("font", 10))
    if logy and len(yy) and yy.min() > 0:
        ax.set_yscale("log")
        if var in ("eU", "U"):
            ax.axhline(1, linewidth=1, linestyle="--", color="#970000")
            ax.axhspan(min(yy.min(), 1) * 0.8, 1, alpha=0.1, color="r")
    ax.grid(which="major", axis="y", alpha=0.5, linestyle="--")
    ax.yaxis.set_label_position("right")
    ax.yaxis.tick_right()
    ax.set_title(f"{p.get('title') or STATE['meta'].get('Sample') or STATE['sheet']} {lab}")
    ax.set_ylabel(lab)
    ax.set_xlabel("Grains in ascending age order")
    for i, r in k.iterrows():
        if np.isfinite(y[i]):
            pts.append(dict(ax=ax, x=x[i], y=y[i], gid=r["id"], tag=tag))


def _plot_summary(fig, R, p, pts):
    g, S = R["g"], R["S"]
    k = g[g["incl"]]
    removed = g.loc[~g["incl"], "label"].tolist()
    v1 = p.get("cvar1", "eU")
    v2 = p.get("cvar2", "auto")
    if v2 == "auto":
        v2 = "eCl" if k["eCl"].notna().any() else "Dpar"
    rows = 2 if p.get("layout", "4") == "4" else 1
    spec = gs.GridSpec(ncols=3, nrows=rows, figure=fig, width_ratios=(10, 0.3, 10))
    _ages_panel(fig.add_subplot(spec[0, 0]), fig.add_subplot(spec[0, 1]), k, S, p, v1, removed, pts, "a")
    _var_panel(fig.add_subplot(spec[0, 2]), k, p, p.get("rvar1", "eU"), pts, "b", logy=p.get("rlog1", True))
    if rows == 2:
        pp = dict(p)
        pp["cmap"] = p.get("cmap2", "PiYG")
        _ages_panel(fig.add_subplot(spec[1, 0]), fig.add_subplot(spec[1, 1]), k, S, pp, v2, removed, pts, "c")
        rv2 = p.get("rvar2", "auto")
        _var_panel(fig.add_subplot(spec[1, 2]), k, p, v2 if rv2 == "auto" else rv2, pts, "d", logy=False)


def _nice_ticks(lo, hi, nmax=7):
    if not (np.isfinite(lo) and np.isfinite(hi)) or lo <= 0 or hi <= lo:
        return []
    for steps in ([1], [1, 5], [1, 2, 5], [1, 2, 3, 5], [1, 1.5, 2, 3, 5, 7]):
        ticks = []
        for e in range(int(math.floor(math.log10(lo))) - 1, int(math.ceil(math.log10(hi))) + 1):
            for s_ in steps:
                v = s_ * 10 ** e
                if lo <= v <= hi:
                    ticks.append(v)
        if len(ticks) >= 4:
            return sorted(set(ticks))[: nmax * 2: max(1, len(ticks) // nmax)] if len(ticks) > nmax else ticks
    lin = np.linspace(lo, hi, 5)
    return [float(f"{v:.2g}") for v in lin]


def _plot_radial(fig, R, p, pts):
    """Galbraith radial plot of the included grains (excluded shown as grey × if asked)."""
    g, S = R["g"], R["S"]
    ax = fig.add_subplot(111)
    z0 = math.log(S["central"])
    show = g[g["incl"] | (p.get("show_excl", True) & np.isfinite(g["age"]) & (g["age"] > 0))].copy()
    show["x"] = 1 / (show["age_se"] / show["age"])
    show["y"] = (np.log(show["age"]) - z0) * show["x"]
    k = show[show["incl"]]
    e = show[~show["incl"]]
    xmax = show["x"].max() * 1.05
    ax.axhspan(-2, 2, color=p.get("band_color", "cornflowerblue"), alpha=0.18, zorder=0, lw=0)
    ax.axhline(0, color="k", lw=0.8, ls="--", zorder=1)
    col = VARS.get(p.get("cvar1", "eU"), (None,))[0]
    if col and k[col].notna().any():
        cmap = plt.get_cmap(p.get("cmap", "coolwarm")).copy()
        cmap.set_bad("yellow")
        sc = ax.scatter(k["x"], k["y"], c=k[col].astype(float), cmap=cmap, norm=_norm_for(k[col], p.get("midnorm", True)),
                        plotnonfinite=True, s=p.get("msize", 120) * 0.5, edgecolor="k", linewidth=0.6, zorder=3)
        cb = _cbar(fig.colorbar(sc, ax=ax, pad=0.1, fraction=0.04), k[col], p.get("midnorm", True))
        cb.set_label(VARS[p.get("cvar1", "eU")][2])
    else:
        ax.scatter(k["x"], k["y"], facecolor="white", edgecolor="k", s=p.get("msize", 120) * 0.5, zorder=3)
    if len(e):
        ax.scatter(e["x"], e["y"], marker="x", color="0.6", s=40, zorder=2, label="excluded")
    if p.get("labels", False):
        for r in show.itertuples():
            ax.annotate(r.label, (r.x, r.y), xytext=(4, 3), textcoords="offset points", fontsize=max(p.get("font", 10) - 3, 5))
    ymax = max(2.5, np.nanmax(np.abs(show["y"]))) * 1.15
    tmin, tmax = show["age"].min(), show["age"].max()
    ax.set_xlim(0, xmax * 1.28)
    ax.set_ylim(-ymax, ymax)
    fig.canvas.draw()
    bb = ax.get_window_extent()
    for _ in range(3):
        x0, x1 = ax.get_xlim()
        y0, y1 = ax.get_ylim()
        sx, sy = bb.width / (x1 - x0), bb.height / (y1 - y0)
        rho = xmax * 1.06 * sx

        def onarc(t):
            m = math.log(t) - z0
            kk = rho / math.hypot(sx, sy * m)
            return kk, kk * m
        ys = [onarc(t)[1] for t in (tmin, tmax)]
        need = max(ymax, max(abs(v) for v in ys) * 1.12)
        ax.set_ylim(-need, need)
    ticks = _nice_ticks(tmin, tmax) or [tmin, tmax]
    ticks = sorted(set(ticks + ([S["central"]] if p.get("arc_central", False) else [])))
    arc = np.exp(np.linspace(math.log(tmin), math.log(tmax), 100))
    xy = np.array([onarc(t) for t in arc])
    ax.plot(xy[:, 0], xy[:, 1], color="k", lw=0.9, clip_on=False)[0].set_in_layout(False)
    for i, t in enumerate(ticks):
        x1_, y1_ = onarc(t)
        ax.plot([x1_, x1_ * 1.025], [y1_, y1_ * 1.025], color="k", lw=0.9, clip_on=False)[0].set_in_layout(False)
        lab = f"{t:g}" + (" Ma" if i == len(ticks) - 1 else "")
        ax.annotate(lab, (x1_ * 1.03, y1_ * 1.03), ha="left", va="center", fontsize=p.get("font", 10) - 1,
                    annotation_clip=False).set_in_layout(False)
    xc, yc = onarc(S["central"])
    ax.plot([0, xc], [0, yc], color="k", lw=0.8, ls=":")
    ax.set_yticks([-2, 0, 2])
    ax.set_ylabel("standardised estimate")
    ax.set_xlabel("precision (t/σ)")
    sec = ax.secondary_xaxis("top", functions=(lambda v: 100 / np.maximum(v, 1e-9), lambda v: 100 / np.maximum(v, 1e-9)))
    rel = [r for r in (100, 50, 30, 20, 15, 10, 7, 5, 3, 2) if 100 / r <= xmax * 1.25]
    sec.set_xticks(rel)
    sec.set_xlabel("relative error (%)")
    for sp in ("right",):
        ax.spines[sp].set_visible(False)
    d = p.get("decimals", 1)
    txt = (f"Central age = {S['central']:.{d}f} ± {S['central_se']:.{d}f} Ma (1σ)\n"
           f"dispersion = {S['disp']:.1f}%   n = {S['n']}\n"
           f"χ² = {S['chi2']:.1f},  p(χ²) = {S['p']:.1f}%")
    if p.get("textbox", True):
        ax.text(0.02, 0.98, txt, transform=ax.transAxes, ha="left", va="top", fontsize=p.get("font", 10),
                bbox=dict(facecolor="white", edgecolor="0.8", alpha=0.85))
    ax.set_title(p.get("title") or f"{STATE['meta'].get('Sample') or STATE['sheet']} radial plot")
    for r in show.itertuples():
        pts.append(dict(ax=ax, x=r.x, y=r.y, gid=r.id, tag="r"))


def _plot_kde(fig, R, p, pts):
    g, S = R["g"], R["S"]
    k = g[g["incl"]].sort_values("age")
    ax = fig.add_subplot(111)
    ages = k["age"].values
    logx = p.get("kde_log", True)
    lo, hi = ages.min(), ages.max()
    if logx:
        grid = np.exp(np.linspace(math.log(lo) - 0.6, math.log(hi) + 0.6, 600))
    else:
        span = hi - lo if hi > lo else hi
        grid = np.linspace(max(lo - 0.3 * span, 0), hi + 0.3 * span, 600)
    bins = int(p.get("bins") or 0) or max(int(math.sqrt(len(ages)) * 1.5), 5)
    if p.get("hist", True):
        hb = np.exp(np.linspace(math.log(grid[0]), math.log(grid[-1]), bins + 1)) if logx else np.linspace(grid[0], grid[-1], bins + 1)
        ax.hist(ages, bins=hb, color="0.85", edgecolor="0.4", zorder=0, label="histogram")
    ax2 = ax.twinx()
    zg = np.log(grid) if logx else grid
    zd = np.log(ages) if logx else ages
    if p.get("kde", True):
        bw = float(p.get("kde_bw") or 0)
        if bw <= 0:
            sd = np.std(zd, ddof=1) if len(zd) > 1 else 0.1
            bw = 1.06 * max(sd, 1e-3) * len(zd) ** -0.2   # Silverman
        dens = np.exp(-0.5 * ((zg[:, None] - zd[None, :]) / bw) ** 2).sum(1)
        dens /= dens.max()
        ax2.plot(grid, dens, color=p.get("kde_color", "#BE5103"), lw=2, label=f"KDE (bw={bw:.2g}{' log' if logx else ' Ma'})")
    if p.get("pdp", False):
        sz = (k["age_se"] / k["age"]).values if logx else k["age_se"].values
        dens = (np.exp(-0.5 * ((zg[:, None] - zd[None, :]) / sz[None, :]) ** 2) / sz[None, :]).sum(1)
        dens /= dens.max()
        ax2.plot(grid, dens, color="#2b6cb0", lw=1.5, ls="--", label="PDP")
    rug = 0.16 if p.get("rug", True) else 0.0
    ax2.set_ylim(-rug, 1.08)
    ax2.set_yticks([])
    top = ax.get_ylim()[1] if p.get("hist", True) else 1
    ax.set_ylim(-rug * top / 1.08 * 1.08, top * 1.08)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True, min_n_ticks=3))
    ax.set_yticks([t for t in ax.get_yticks() if t >= 0])
    if rug:
        ax2.axhline(0, color="0.6", lw=0.6)
        for i, r in enumerate(k.itertuples()):
            yy = -rug * (0.15 + 0.7 * (i % 5) / 4)
            ax2.plot([max(r.age - r.age_se, grid[0]), r.age + r.age_se], [yy, yy], color="0.45", lw=0.8)
            ax2.plot(r.age, yy, "|", color="k", ms=5)
            pts.append(dict(ax=ax2, x=r.age, y=yy, gid=r.id, tag="k"))
    _bands(ax, S, p, horiz=False)
    if logx:
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(matplotlib.ticker.LogLocator(subs=(1, 2, 5)))
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlim(grid[0], grid[-1])
    ax.set_xlabel("Age (Ma)")
    ax.set_ylabel("Count")
    if p.get("legend", True):
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=p.get("font", 10) - 1)
    ax.set_title(p.get("title") or f"{STATE['meta'].get('Sample') or STATE['sheet']} single-grain age distribution")


def _plot_scatter(fig, R, p, pts):
    g, S = R["g"], R["S"]
    xv = p.get("xvar", "eU")
    yv = p.get("yvar", "age")
    xc, xe, xl = VARS[xv]
    yc, ye, yl = VARS[yv]
    kk = 2 if p.get("sig", "1") == "2" else 1
    ax = fig.add_subplot(111)
    ok = np.isfinite(g[xc].astype(float)) & np.isfinite(g[yc].astype(float))
    k = g[g["incl"] & ok]
    e = g[~g["incl"] & ok] if p.get("show_excl", True) else g.iloc[0:0]
    ax.errorbar(k[xc], k[yc], xerr=kk * k[xe] if xe and p.get("xerr", True) else None,
                yerr=kk * k[ye] if ye else None, linestyle="None", color="k", alpha=0.3, lw=1, zorder=1)
    cv = p.get("cvar1", "Dpar")
    col = VARS.get(cv, (None,))[0]
    if col and k[col].notna().any():
        cmap = plt.get_cmap(p.get("cmap", "coolwarm")).copy()
        cmap.set_bad("yellow")
        sc = ax.scatter(k[xc], k[yc], c=k[col].astype(float), cmap=cmap, norm=_norm_for(k[col], p.get("midnorm", True)),
                        plotnonfinite=True, s=p.get("msize", 120) * 0.5, edgecolor="k", lw=0.6, zorder=3)
        _cbar(fig.colorbar(sc, ax=ax), k[col], p.get("midnorm", True)).set_label(VARS[cv][2])
    else:
        ax.scatter(k[xc], k[yc], facecolor="white", edgecolor="k", s=p.get("msize", 120) * 0.5, zorder=3)
    if len(e):
        ax.scatter(e[xc], e[yc], marker="x", color="0.6", s=40, zorder=2, label="excluded")
    if p.get("labels", True):
        for r in pd.concat([k, e]).itertuples():
            ax.annotate(r.label, (getattr(r, xc), getattr(r, yc)), xytext=(4, 3), textcoords="offset points",
                        fontsize=max(p.get("font", 10) - 3, 5))
    if yv == "age":
        _bands(ax, S, p)
    if xv == "age":
        _bands(ax, S, p, horiz=False)
    if p.get("xlog"):
        ax.set_xscale("log")
    if p.get("ylog"):
        ax.set_yscale("log")
    ax.set_xlabel(xl)
    ax.set_ylabel(yl)
    if p.get("legend", True) and (len(e) or p.get("bands", True)):
        ax.legend(loc="best", fontsize=p.get("font", 10) - 1)
    ax.set_title(p.get("title") or f"{STATE['meta'].get('Sample') or STATE['sheet']}: {yl} vs {xl}")
    for r in pd.concat([k, e]).itertuples():
        pts.append(dict(ax=ax, x=getattr(r, xc), y=getattr(r, yc), gid=r.id, tag="s"))


def _plot_lengths(fig, R, p, pts):
    L, S = R["L"], R["S"]
    if not S.get("l_n"):
        ax = fig.add_subplot(111)
        ax.text(0.5, 0.5, "No track-length data in this sheet", ha="center", va="center", transform=ax.transAxes)
        ax.axis("off")
        return
    two = p.get("lpanel", "both") == "both" and L["cang"].notna().any()
    ax = fig.add_subplot(1, 2 if two else 1, 1)
    bw = float(p.get("lbin") or 1)
    ax.hist(L["true"], bins=np.arange(0, 20 + bw, bw), color=p.get("lcolor", "#9aa7b8"), edgecolor="k", lw=0.6)
    m, s = S["mtl"], S["mtl_sd"]
    ax.axvline(m, color="#BE5103", lw=1.5)
    ax.axvspan(m - s, m + s, color="#BE5103", alpha=0.12)
    ax.set_xlim(0, 20)
    ax.set_xlabel("Track length (µm)")
    ax.set_ylabel("Count")
    ax.text(0.02, 0.98, f"MTL = {m:.2f} ± {S['mtl_se']:.2f} µm (SE)\nSD = {s:.2f} µm\nn = {S['l_n']}"
            + (f"\nDpar = {S['l_dpar_mean']:.2f} µm" if np.isfinite(S.get('l_dpar_mean', np.nan)) else ""),
            transform=ax.transAxes, ha="left", va="top", style="italic")
    ax.set_title(p.get("title") or f"{STATE['meta'].get('Sample') or STATE['sheet']} confined track lengths")
    if two:
        ax2 = fig.add_subplot(1, 2, 2)
        cv = L["ldpar"].astype(float)
        sc = ax2.scatter(L["cang"], L["true"], c=cv if cv.notna().any() else "0.5", cmap=p.get("cmap", "coolwarm"),
                         s=30, edgecolor="k", lw=0.4)
        if cv.notna().any():
            fig.colorbar(sc, ax=ax2).set_label("Dpar (µm)")
        ax2.set_xlim(0, 90)
        ax2.set_ylim(0, 20)
        ax2.set_xlabel("Angle to c-axis (°)")
        ax2.set_ylabel("Track length (µm)")
        ax2.set_title("Length vs angle to c-axis")


PLOTS = dict(summary=_plot_summary, radial=_plot_radial, kde=_plot_kde, scatter=_plot_scatter, lengths=_plot_lengths)
DEFAULT_SIZE = dict(summary=(15, 13), radial=(8, 6.5), kde=(8, 5), scatter=(8, 6), lengths=(10, 4.5))


def _figure(p):
    R = STATE["res"]
    if R is None or not R["S"].get("n"):
        raise ValueError("No grains to plot – check the grain selection.")
    _style(p)
    kind = p.get("kind", "summary")
    w, h = DEFAULT_SIZE[kind]
    w = float(p.get("width") or w)
    h = float(p.get("height") or h)
    if kind == "summary" and p.get("layout", "4") == "2" and not p.get("height"):
        h = h / 2
    fig = plt.figure(figsize=(w, h), layout="constrained")
    pts = []
    PLOTS[kind](fig, R, p, pts)
    return fig, pts


def render(plot_json, dpi=80):
    p = json.loads(plot_json)
    fig, pts = _figure(p)
    fig.set_dpi(dpi)
    fig.canvas.draw()
    W, H = fig.canvas.get_width_height()
    out = []
    for q in pts:
        try:
            X, Y = q["ax"].transData.transform((float(q["x"]), float(q["y"])))
        except Exception:
            continue
        if np.isfinite(X) and np.isfinite(Y):
            out.append(dict(gid=q["gid"], px=X / W, py=1 - Y / H, tag=q["tag"]))
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi)
    plt.close(fig)
    return _j(dict(data=base64.b64encode(buf.getvalue()).decode(), w=W, h=H, points=out))


def export_figure(plot_json, fmt="pdf", dpi=600):
    p = json.loads(plot_json)
    fig, _ = _figure(p)
    buf = io.BytesIO()
    meta = {"Creator": f"FT Age Calculator {VERSION}"} if fmt in ("pdf", "svg") else None
    fig.savefig(buf, format=fmt, dpi=int(dpi), transparent=bool(p.get("transparent", False)), metadata=meta)
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


# --------------------------------------------------------------------------- exports
def _meta(m):
    base = dict(STATE["meta"])
    base.update(json.loads(m) if isinstance(m, str) else (m or {}))
    return base


def _fnum(v, f="{:.1f}"):
    try:
        v = float(v)
        return f.format(v) if np.isfinite(v) else ""
    except Exception:
        return ""


def single_grain_table(R, dec):
    g = R["g"]
    k = g[g["incl"]]
    return pd.DataFrame({
        "grain": k["id"], "ns": k["ns"].astype(int), "area": k["area"], "ps": k["ps"].round(2),
        "uppm": k["u"].round(2), "uppm_se": k["sU"].round(2), "thppm": k["th"].round(2), "thppm_se": k["sTh"].round(2),
        "euppm": k["eU"].round(2), "euppm_se": k["eU_se"].round(2), "age": k["age"].round(dec),
        "age_sd": k["age_se"].round(dec), "dpar": k["dpar"].round(2), "dpar_sd": k["dpar_sd"].round(2),
        "rmr0": k["rmr0"].round(3), "rmr0D": k["rmr0D"].round(3), "cl_wt": k["cl"].round(3), "eCl": k["eCl"].round(3),
    })


def removed_table(R):
    g = R["g"]
    r = g[~g["incl"]]
    return pd.DataFrame({"Grain/Mica ID": r["id"], "Reason for removal": r["reason"], "Tracks": r["ns"],
                         "U": r["u_raw"], "G-Note": r["note"]})


def age_summary_csv(meta_json="{}"):
    R = STATE["res"]
    S = R["S"]
    m = _meta(meta_json)
    t = single_grain_table(R, R["c"]["decimals"] + 2)
    t = t.assign(sample=m.get("Sample") or STATE["sheet"], central_age=S["central"], central_age_sd=S["central_se"],
                 pooled_age=S["pooled"], pooled_age_sd=S["pooled_se"], chi_2=S["chi2"], pchi=S["p"], dispersion=S["disp"])
    return t.to_csv(index=False)


def lengths_csv():
    L = STATE["res"]["L"]
    if not len(L):
        return ""
    return pd.DataFrame({"length_no": L["lid"], "true_length": L["true"], "C_angle": L["cang"],
                         "dpar_avg": L["ldpar"], "rmr0": L["rmr0D"].round(3)}).to_csv(index=False)


def pooled_row(meta_json="{}"):
    """One row per sample, like pooled_age_summary.csv from the notebook."""
    R = STATE["res"]
    S, c = R["S"], R["c"]
    m = _meta(meta_json)
    d = c["decimals"]
    row = {
        "date_created": _dt.datetime.now().strftime("%H:%M:%S %d/%m/%Y"), "date_measured": m.get("Date"),
        "software": m.get("Software"), "sample_name": m.get("Sample") or STATE["sheet"], "igsn": m.get("IGSN"),
        "collector": m.get("Collector"), "analyst": m.get("Analyst"), "mineral": c["mineral"],
        "rock_type": m.get("Rock"), "country": m.get("Country"), "region": m.get("Region"),
        "latitude": m.get("Lat"), "longitude": m.get("Long"), "elevation_m": m.get("Elevation"),
        "Ustandard": m.get("Primary Std."), "IntU_standard": m.get("Sec. Std."), "IntU_mean": m.get("Mean Sec. Std."),
        "IntU_2SE": m.get("Sec. Std. Error"), "spot_size": m.get("Spot Size"), "lab_name": m.get("Lab"),
        "etchant": c["etchant"], "etching_time": m.get("Etch Time"), "etching_temp": m.get("Etch Temp"),
        "Xi": round(S["xi"], 7), "grains_tot": S["n"], "ns_tot": int(S.get("ns_tot", 0)),
        "area_tot": S.get("area_tot"), "ps_mean": S.get("ps_mean"), "uppm_mean": S.get("U_mean"), "uppm_sdm": S.get("U_sd"),
        "thppm_mean": S.get("Th_mean"), "thppm_sdm": S.get("Th_sd"), "euppm_mean": S.get("eU_mean"),
        "euppm_sdm": S.get("eU_sd"), "page": round(S["pooled"], d), "page_sd": round(S["pooled_se"], d),
        "page_sd_method": c["pooled_err"], "cage": round(S["central"], d), "cage_sd": round(S["central_se"], d),
        "cage_method": c["ca_method"], "X2": round(S["chi2"], 2), "PX2": round(S["p"], 2), "dispersion": round(S["disp"], 2),
        "dpar_mean": S.get("dpar_mean"), "dpar_sdm": S.get("dpar_sd"), "cl_wt_mean": S.get("cl_mean"),
        "cl_sdm": S.get("cl_sd"), "rmr0_mean": S.get("rmr0_mean"), "rmr0_sdm": S.get("rmr0_sd"),
        "rmr0D_mean": S.get("rmr0D_mean"), "rmr0D_sdm": S.get("rmr0D_sd"), "len_no": S.get("l_n"),
        "mtl": S.get("mtl"), "mtl_se": S.get("mtl_se"), "mtl_sd": S.get("mtl_sd"),
        "mtl_dpar_mean": S.get("l_dpar_mean"), "rmr0D_length_mean": S.get("l_rmr0D_mean"),
        "rmr0D_length_sdm": S.get("l_rmr0D_sd"), "eCl_mean": S.get("eCl_mean"), "eCl_sdm": S.get("eCl_sd"),
    }
    for kk, v in row.items():
        if isinstance(v, (float, np.floating)) and not np.isfinite(v):
            row[kk] = None
        elif isinstance(v, (np.floating,)):
            row[kk] = float(v)
        elif isinstance(v, (np.integer,)):
            row[kk] = int(v)
    return _j(row)


def isoplotr_session(meta_json="{}"):
    """IsoplotR GUI session (.json, as its Save/Open buttons use) and an R read.data() CSV for the current sample.
    LA-ICP-MS format 2: Ns, A (µm²), U (ppm) and its error given at 2σ (ierr = 2); ζ = 200·ξ (Ma, µm², ppm).
    Grains the user excluded are kept but marked in IsoplotR's (omit) column; auto-removed grains are left out."""
    R = STATE["res"]
    S, c, g = R["S"], R["c"], R["g"]
    m = _meta(meta_json)
    ok = g[np.isfinite(g["age"]) & (g["area"] > 0) & (g["u"] > 0) & (g["sU"] > 0)]
    ok = ok[ok["incl"] | ok["reason"].str.startswith("User")]
    try:
        spot = float(str(m.get("Spot Size") or "").replace("µm", "").replace("um", "").strip())
    except ValueError:
        spot = 30.0
    zeta = 200 * S["xi"]
    zeta_err2 = 2 * zeta * c["xi_err"] / 100.0           # 2σ, because ierr = 2 applies to ζ too
    Ns = [int(v) for v in ok["ns"]]
    A = [round(float(v) * 1e8, 4) for v in ok["area"]]
    U = [round(float(v), 6) for v in ok["u"]]
    sU2 = [round(2 * float(v), 6) for v in ok["sU"]]
    omit = ["x" if not v else "" for v in ok["incl"]]
    com = [str(v) for v in ok["id"]]
    mineral = c["mineral"].lower() if c["mineral"].lower() in ("apatite", "zircon") else "apatite"
    gcs = ["U-Pb", "Ar-Ar", "K-Ca", "Rb-Sr", "Sm-Nd", "Re-Os", "Lu-Hf", "U-Th-He", "Th-U", "detritals", "other"]
    session = {
        "settings": {"geochronometer": "fissiontracks", "plotdevice": "radial", "ierr": 2,
                     "fissiontracks": {"format": 2, "mineral": mineral}},
        "data": dict({k: {} for k in gcs}, fissiontracks={
            "ierr": 2, "age": [31.44, 0.18], "zeta": [round(zeta, 4), round(zeta_err2, 4)], "spotSize": spot,
            "data": {"Ns": Ns, "A": A, "U1": U, "err[U1]": sU2, "(C)": [], "(omit)": omit, "(comment)": com}}),
    }
    lines = ["zeta,err", f"{zeta:.4f},{zeta_err2:.4f}", "spotsize,", f"{spot:g},", "Ns,A,U,Uerr"]
    lines += [f"{a},{b},{u},{e}" for a, b, u, e, o in zip(Ns, A, U, sU2, omit) if not o]
    return _j(dict(session=json.dumps(session), csv="\n".join(lines) + "\n", n=len(Ns), n_omit=omit.count("x"),
                   zeta=zeta, spot=spot))


def batch(cfg_json, excl_json):
    """Compute every valid sheet with its own exclusions; returns pooled rows + current sheet restored."""
    cur = STATE["sheet"]
    cfg = json.loads(cfg_json)
    excl = json.loads(excl_json)
    rows, errs = [], []
    for s in STATE["sheets"]:
        if not s["ok"]:
            continue
        try:
            select_sample(s["name"])
            cc = dict(cfg)
            cc["excluded"] = excl.get(s["name"], STATE["grains"].loc[STATE["grains"]["bad"], "id"].tolist())
            compute(cc)
            rows.append(json.loads(pooled_row("{}")))
        except Exception as ex:
            errs.append(f"{s['name']}: {ex}")
    if cur:
        select_sample(cur)
        cc = dict(cfg)
        cc["excluded"] = excl.get(cur, [])
        compute(cc)
    csv = pd.DataFrame(rows).to_csv(index=False) if rows else ""
    return _j(dict(csv=csv, n=len(rows), errors=errs))


def summary_xlsx(meta_json="{}"):
    """Formatted summary workbook laid out like the original notebook export."""
    R = STATE["res"]
    S, c, g, L = R["S"], R["c"], R["g"], R["L"]
    m = _meta(meta_json)
    dec = c["decimals"]
    k = g[g["incl"]]
    sample = m.get("Sample") or STATE["sheet"]
    lat, lon = m.get("Lat"), m.get("Long")
    ll = f"{lat}, {lon}" if lat not in (None, "") and lon not in (None, "") else ""
    head = [
        ["Sample:", "", sample, "", "", "", "", "", "", "", "", "", "", "Analyst:", "", m.get("Analyst") or ""],
        ["IGSN:", "", m.get("IGSN") or "", "", "", "", "", "", "", "", "", "", "", "Collector:", "", m.get("Collector") or ""],
        ["Mineral:", "", c["mineral"], "", "", "", "", "", "", "", "", "", "", "Date Meas.:", "", m.get("Date") or ""],
        ["Rock Type:", "", m.get("Rock") or "", "", "", "", "", "", "", "", "", "", "", "Software:", "", m.get("Software") or ""],
        ["Lat/Long:", "", ll, "", "", "", "", "", "", "", "", "", "", "U Stand.:", "", m.get("Primary Std.") or ""],
        ["Elevation:", "", f"{m.get('Elevation')} m" if m.get("Elevation") not in (None, "", 0) else "", "", "", "", "", "",
         "", "", "", "", "", "Int. Stand.:", "",
         f"{m.get('Sec. Std.') or ''}, w/ mean [U]: {_fnum(m.get('Mean Sec. Std.'))} ± {_fnum(m.get('Sec. Std. Error'))}* ppm"
         if m.get("Sec. Std.") else ""],
        [""] * 16,
        ["Grain ID", "Ns", "Area (cm2)", "ρs (cm-2)", "[U] (ppm)", "±", "1SE", "[Th] (ppm)", "±", "1SE", "e[U] (ppm)", "±",
         "1SE", "Age (Ma)", "±", "1σ", "Dpar (µm)", "±", "1σ", "rmr0†", "rmr0ᴰ‡", "Cl (wt%)", "eCl (apfu)§"],
    ]
    body = []
    for r in k.itertuples():
        rd = lambda v, n: round(float(v), n) if pd.notna(v) else ""
        body.append([r.id, int(r.ns), r.area, rd(r.ps, 2), rd(r.u, 2), "±", rd(r.sU, 2), rd(r.th, 2), "±", rd(r.sTh, 2),
                     rd(r.eU, 2), "±", rd(r.eU_se, 2), rd(r.age, dec), "±", rd(r.age_se, dec), rd(r.dpar, 2), "±",
                     rd(r.dpar_sd, 2), rd(r.rmr0, 3), rd(r.rmr0D, 3), rd(r.cl, 3), rd(r.eCl, 3)])
    ref07 = "Ketcham et al., 2007" if c["rmr0model"] == "2007" else "Ketcham et al., 1999"
    foot_note = "*std. dev. of mean"
    if c["etchant"] in ("5M HNO3", "5.5M HNO3") and k["dpar"].notna().any():
        foot_note += f",   ‡rmr0ᴰ est. from Dpar ({ref07})"
    if k["rmr0"].notna().any():
        foot_note += (f",   †rmr0 proxy following {ref07},   §effective Cl (Ketcham et al., "
                      f"{2007 if c['eclmodel'] == '2007' else 1999}; McDannell et al., 2019)")
    cl = "Central Age =" if c["ca_method"] != "legacy" else "Central Age (legacy) ="
    foot = [
        [""] * 23,
        [S["n"], int(S["ns_tot"]), f"{S['area_tot']:.3E}", f"{S['ps_mean']:.3E}", _fnum(S["U_mean"]), "±", _fnum(S["U_sd"]) + "*",
         _fnum(S["Th_mean"]), "±", _fnum(S["Th_sd"]) + "*", _fnum(S["eU_mean"]), "±", _fnum(S["eU_sd"]) + "*", "", "", "",
         _fnum(S["dpar_mean"], "{:.2f}"), "±", _fnum(S["dpar_sd"], "{:.2f}") + "*", _fnum(S["rmr0_mean"], "{:.3f}"),
         _fnum(S["rmr0D_mean"], "{:.3f}"), _fnum(S["cl_mean"], "{:.3f}"), _fnum(S["eCl_mean"], "{:.3f}")],
        [foot_note] + [""] * 22,
        [""] * 23,
        ["χ2", "=", f"{S['chi2']:.1f}", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", ""],
        ["p(χ2)", "=", f"{S['p']:.1f}%", f"({'Pass' if S['chi_pass'] else 'Fail'})", "", "", "", "", "", "", "", "Pooled Age =",
         "", round(S["pooled"], dec), "±", round(S["pooled_se"], dec), "1σ", "Ma", "", "", "", "", ""],
        ["Dispersion", "=", f"{S['disp']:.1f}%", "", "", "", "", "", "", "", "", cl, "", round(S["central"], dec), "±",
         round(S["central_se"], dec), "1σ", "Ma", "", "", "", "", ""],
    ]
    rows = [r + [""] * (23 - len(r)) for r in head] + body + foot
    df = pd.DataFrame(rows)
    if S.get("l_n"):
        hist = S["l_hist"]
        lens = [""] * 7 + ["Length (µm)"] + [f"{i}-{i + 1}" for i in range(20)] + ["", "MTL (µm) =", "SE =", "SD =", "No. =",
                                                                                 "", "Dpar (avg) =", "rmr0ᴰ ="]
        cnts = [""] * 7 + ["Count"] + hist + ["", f"{S['mtl']:.2f}", _fnum(S["mtl_se"], "{:.2f}"), _fnum(S["mtl_sd"], "{:.2f}"),
                                             S["l_n"], "", _fnum(S["l_dpar_mean"], "{:.2f}"), _fnum(S["l_rmr0D_mean"], "{:.3f}")]
        nrow = max(len(df), len(lens))
        df = df.reindex(range(nrow)).fillna("")
        df[23] = pd.Series(lens).reindex(range(nrow)).fillna("")
        df[24] = pd.Series(cnts).reindex(range(nrow)).fillna("")

    var = pd.DataFrame({
        "Variable": ["M[238U]", "N₀", "d", "R", "q", "λd", "λf", "____", "ξ", "ζ (IsoplotR: ppm, µm², Ma)"],
        "Value": [c["M"], c["No"], c["d"], round(c["R"] * 1e4, 4), c["q"], c["ld"], c["lf"], "", f"{S['xi']:.4e}", f"{S['zeta_isoplotr']:.4e}"],
        "Unit": ["g/mol", "1/mol", "g/cm³", "µm", "—", "1/yr", "1/yr", "", "yr cm² ppm", "Ma µm² ppm"],
        "Comment": ["Molar mass 238U", "Avogadro's number", "Mineral density",
                    "Etchable range of one fission fragment (≈ half the unannealed confined track length)",
                    "Detection (etching/counting) efficiency", "Total 238U decay constant", "238U spontaneous fission decay constant",
                    "", "Aggregate factor ξ = M238U/(λf·N₀·d·R·q·1e-6) (Hasebe et al., 2004)",
                    "ζ to enter in IsoplotR (LA-ICP-MS, U in ppm, A in µm², ages in Ma; U errors as 2σ → ierr=2): ζ = 200·ξ"],
    })
    notes = pd.DataFrame({"Setting": [
        "Central age method", "Pooled age 1σ", "U uncertainty column", "ξ systematic error (%)", "rmr0 from Dpar",
        "rmr0 capped at 0.84", "eCl model", "Lengths marked Bad? excluded", "[U] treated as total U (238U abundance)",
        "Calculator version", "Created"],
        "Value": [
        "Galbraith (2005) eq. 6.9 (as IsoplotR)" if c["ca_method"] != "legacy" else "Legacy Newton–Raphson (original sheet)",
        "Poisson ΣNs + U errors" if c["pooled_err"] == "poisson" else "Legacy weighted scatter of single-grain ages",
        "2SE (halved)" if c["uerr"] == "2se" else "1SE", c["xi_err"], f"{c['etchant']}, {ref07}", c["cap084"],
        f"Ketcham {c['eclmodel']}", c["lbad_exclude"], bool(c.get("u_total")), VERSION, _dt.datetime.now().strftime("%Y-%m-%d %H:%M")]})

    buf = io.BytesIO()
    with pd.ExcelWriter(buf, engine="xlsxwriter",
                        engine_kwargs={"options": {"strings_to_urls": False, "strings_to_formulas": False}}) as w:
        df.to_excel(w, sheet_name="Summary", header=False, index=False)
        removed_table(R).to_excel(w, sheet_name="Removed_Grains", index=False)
        var.to_excel(w, sheet_name="Variables", index=False)
        notes.to_excel(w, sheet_name="Settings", index=False)
        single_grain_table(R, dec + 2).to_excel(w, sheet_name="Single_Grain_Body", index=False)
        if len(L):
            raw_l = L[["lid", "lno", "type", "length", "zdepth", "true", "azimuth", "dip", "cang", "ldpar", "ldpar_sd", "lnote"]]
            raw_l.columns = ["Length ID", "Length No", "Type", "Length", "z-depth", "True Length", "Azimuth", "Dip", "C-angle",
                             "L-Dpar", "L-Dpar_std", "L-Note"]
            raw_l.to_excel(w, sheet_name="Raw_Length_Data", index=False)
            q = pd.DataFrame({"ns": k["ns"].astype(int).values, "age": k["age"].round(dec).values,
                              "age_sd": k["age_se"].round(dec).values, "dpar": k["dpar"].values, "rmr0": k["rmr0"].values})
            l2 = pd.DataFrame({"length_no": L["lid"].values, "true_length": L["true"].values, "C_angle": L["cang"].values,
                               "dpar_avg": L["ldpar"].values, "rmr0": L["rmr0D"].round(3).values})
            pd.concat([q, l2], axis=1).to_excel(w, sheet_name="QTQt_Copy_Paste", index=False)
        wb = w.book
        ws = w.sheets["Summary"]
        sci = wb.add_format({"num_format": "0.000E+00"})
        bc = wb.add_format({"bold": True, "align": "center", "text_wrap": True})
        bl = wb.add_format({"bold": True, "align": "left"})
        ctr = wb.add_format({"align": "center"})
        rgt = wb.add_format({"align": "right"})
        lft = wb.add_format({"align": "left"})
        ws.set_column("A:A", 11)
        ws.set_column("B:B", 5, ctr)
        ws.set_column("C:D", 11, sci)
        for col, wd, f in (("E", 6, rgt), ("F", 2, ctr), ("G", 5, lft), ("H", 6, rgt), ("I", 2, ctr), ("J", 5, lft),
                           ("K", 6, rgt), ("L", 2, ctr), ("M", 5, lft), ("N", 8, rgt), ("O", 2, ctr), ("P", 5, lft),
                           ("Q", 5, rgt), ("R", 2, ctr), ("S", 4, lft)):
            ws.set_column(f"{col}:{col}", wd, f)
        ws.set_column("T:W", 8, ctr)
        ws.set_column("X:Y", 10, ctr)
        ws.set_row(0, 20, bl)
        ws.set_row(7, 28, bc)
        n = len(body)
        ws.set_row(n + 9, 20, bc)
        for r_ in (n + 12, n + 13, n + 14):
            ws.set_row(r_, None, bc)
        w.sheets["Variables"].set_column("D:D", 100, wb.add_format({"text_wrap": True, "valign": "top"}))
        w.sheets["Settings"].set_column("A:B", 40)
    return base64.b64encode(buf.getvalue()).decode()
