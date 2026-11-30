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

VERSION = "1.2"

STATE = {"raw": {}, "sheets": [], "sheet": None, "grains": None, "lengths": None,
         "meta": {}, "res": None, "cfg": None}

MINERALS = {
    "Apatite": dict(R=7.17e-4, q=0.93, d=3.21),
    "Zircon": dict(R=5.4e-4, q=0.93, d=4.7),
    "Monazite": dict(R=5.39e-4, q=0.93, d=5.15),
}
DEFAULT_CFG = dict(R=7.17e-4, q=0.93, d=3.21, M=238.051, ld=1.55125e-10, lf=8.52e-17,
                   No=6.0221409e23, mineral="Apatite", uerr="2se", excluded=[],
                   etchant="5.5M HNO3", rmr0model="2007", eclmodel="2007", cap084=False,
                   pooled_err="poisson", ca_method="galbraith", xi_err=0.0,
                   lbad_exclude=True, decimals=1, u_total=False, r_mode="fixed", cproj="auto", lexcluded=[], L0_ref=14.34, Dpar_ref=1.91, xi_mode="absolute", xi_cal=None)

# ²³⁸U atoms per total-U mass: IsoplotR's absolute ζ uses M(U) × (1 + 238U/235U)/(238U/235U)
U_NAT, U238_U235 = 238.02891, 137.818

DEFAULT_LAB = "Melbourne Thermochronology"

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


def normal_mixtures(z, sz, k):
    """Port of IsoplotR normal_mixtures() (Galbraith & Green 1990; Galbraith 2005): k-component mixture of
    normal means for estimates z with standard errors sz, by EM on the log scale. Returns peaks, their SEs,
    proportions, their SEs and the log-likelihood."""
    z = np.asarray(z, float)
    sz = np.asarray(sz, float)
    xu, yu = 1 / sz, z / sz
    n = len(yu)
    beta = np.linspace(z.min(), z.max(), k) if k > 1 else np.array([np.median(z)])
    pii = np.full(k, 1.0 / k)
    lnorm = lambda y, mu: -0.5 * (y - mu) ** 2 - 0.5 * math.log(2 * math.pi)

    def logL(lp):
        a0 = lp.max(1)
        return float(np.sum(a0 + np.log(np.exp(lp - a0[:, None]).sum(1))))
    L = -np.inf
    for _ in range(1000):
        lp = np.log(pii)[None, :] + lnorm(yu[:, None], beta[None, :] * xu[:, None])
        piu = np.exp(lp - lp.max(1)[:, None])
        piu /= piu.sum(1)[:, None]
        pii = piu.mean(0)
        beta = (piu * (xu * yu)[:, None]).sum(0) / (piu * (xu ** 2)[:, None]).sum(0)
        lp = np.log(pii)[None, :] + lnorm(yu[:, None], beta[None, :] * xu[:, None])
        newL = logL(lp)
        if np.isfinite(L) and ((newL - L) / newL) ** 2 < 1e-20:
            L = newL
            break
        L = newL
    aiu = xu[:, None] * (yu[:, None] - beta[None, :] * xu[:, None])
    biu = -(1 - (yu[:, None] - beta[None, :] * xu[:, None]) ** 2) * (xu ** 2)[:, None]
    # information matrix (IsoplotR get_peakfit_covmat), inverted as one block matrix
    Cu = np.zeros((k, k))
    for i in range(k):
        for j in range(k):
            Cu[i, j] = np.sum(piu[:, i] * piu[:, j] * aiu[:, i] * aiu[:, j] - (i == j) * biu[:, i] * piu[:, i])
    if k > 1:
        Au = np.zeros((k - 1, k - 1))
        Bu = np.zeros((k - 1, k))
        d = lambda i: piu[:, i] / pii[i] - piu[:, k - 1] / pii[k - 1]
        for i in range(k - 1):
            for j in range(k - 1):
                Au[i, j] = np.sum(d(i) * d(j))
            for j in range(k):
                Bu[i, j] = np.sum(piu[:, j] * aiu[:, j] * (d(i) - (i == j) / pii[j] + (j == k - 1) / pii[k - 1]))
        M = np.block([[Au, Bu], [Bu.T, Cu]])
    else:
        M = Cu
    try:
        E = np.linalg.inv(M)
        se_beta = np.sqrt(np.abs(np.diag(E)[k - 1:2 * k - 1]))
        if k > 1:
            J = -np.ones((1, k - 1))
            se_p = np.r_[np.sqrt(np.abs(np.diag(E)[:k - 1])), math.sqrt(abs((J @ E[:k - 1, :k - 1] @ J.T).item()))]
        else:
            se_p = np.zeros(1)
    except np.linalg.LinAlgError:
        se_beta, se_p = np.full(k, np.nan), np.full(k, np.nan)
    order = np.argsort(beta)
    return dict(peaks=beta[order], se=se_beta[order], props=pii[order], se_p=se_p[order], L=L,
                membership=order.argsort()[piu.argmax(1)], k=k)


def mixture_bic(z, sz, kmax=4):
    """IsoplotR BIC_fit(): smallest k after which BIC stops improving."""
    best, n = np.inf, len(z)
    for k in range(1, kmax + 1):
        try:
            f = normal_mixtures(z, sz, k)
        except Exception:
            return max(k - 1, 1)
        b = -2 * f["L"] + (2 * k - 1) * math.log(n)
        if b < best:
            best = b
        else:
            return k - 1
    return kmax


def _ncdf(x):
    return 0.5 * (1 + np.vectorize(math.erf)(np.asarray(x, float) / math.sqrt(2)))


def _minage_nll(par, z, s, Mz):
    """Negative log-likelihood of Galbraith's 3-parameter minimum age model (Galbraith 2005, Sec. 6.11;
    IsoplotR get_minage_L), in IsoplotR's transformed parameters (γ, logit π, log σ)."""
    gam = par[0]
    prop = 1 / (1 + math.exp(-par[1]))
    sig = math.exp(par[2])
    mu = gam
    AA = prop / np.sqrt(2 * np.pi * s ** 2)
    BB = -0.5 * ((z - gam) / s) ** 2
    CC = (1 - prop) / np.sqrt(2 * np.pi * (sig ** 2 + s ** 2))
    mu0 = (mu / sig ** 2 + z / s ** 2) / (1 / sig ** 2 + 1 / s ** 2)
    s0 = 1 / np.sqrt(1 / sig ** 2 + 1 / s ** 2)
    DD = 1 - _ncdf((gam - mu0) / s0)
    EE = 1 - _ncdf((gam - mu) / sig)
    FF = -0.5 * (z - mu) ** 2 / (sig ** 2 + s ** 2)
    fu = AA * np.exp(BB) + CC * (DD / EE) * np.exp(FF)
    fu = np.clip(fu, 1e-300, 1e300)
    return float(-np.sum(np.log(fu)))


def _nelder_mead(fun, x0, lo, hi, iters=3000):
    n = len(x0)
    clip = lambda x: np.minimum(np.maximum(x, lo), hi)
    pts = [clip(np.array(x0, float))]
    for i in range(n):
        x = np.array(pts[0])
        x[i] += 0.25 * (hi[i] - lo[i]) / 10 + 0.05
        pts.append(clip(x))
    vals = [fun(x) for x in pts]
    for _ in range(iters):
        o = np.argsort(vals)
        pts = [pts[i] for i in o]
        vals = [vals[i] for i in o]
        if abs(vals[-1] - vals[0]) < 1e-10 * (1 + abs(vals[0])) and np.max(np.abs(np.array(pts) - pts[0])) < 1e-8:
            break
        cen = np.mean(pts[:-1], axis=0)
        xr = clip(cen + (cen - pts[-1]))
        fr = fun(xr)
        if fr < vals[0]:
            xe = clip(cen + 2 * (cen - pts[-1]))
            fe = fun(xe)
            pts[-1], vals[-1] = (xe, fe) if fe < fr else (xr, fr)
        elif fr < vals[-2]:
            pts[-1], vals[-1] = xr, fr
        else:
            xc = clip(cen + 0.5 * (pts[-1] - cen))
            fc = fun(xc)
            if fc < vals[-1]:
                pts[-1], vals[-1] = xc, fc
            else:
                pts = [pts[0]] + [clip(pts[0] + 0.5 * (p_ - pts[0])) for p_ in pts[1:]]
                vals = [vals[0]] + [fun(p_) for p_ in pts[1:]]
    i = int(np.argmin(vals))
    return pts[i], vals[i]


def min_age_fit(t, st, trans="log"):
    """Galbraith's 3-parameter minimum age model (port of IsoplotR min_age_model, np = 3), fitted in the chosen
    transformation; uncertainties from the numerical Hessian, propagated to γ as in IsoplotR."""
    f, finv, sf, _ = TRANSFORMS[trans]
    t = np.asarray(t, float)
    st = np.asarray(st, float)
    z, s = f(t), sf(t, st)
    zs = np.sort(z)
    _, _, cdisp, _ = central_age_galbraith(np.exp(z), np.exp(z) * s) if trans == "log" else (0, 0, 100 * np.std(z) / max(abs(np.mean(z)), 1e-9), 0)
    sig0 = max(cdisp / 100.0, 1e-3) if trans == "log" else max(np.std(z, ddof=1), 1e-6)
    init = np.array([np.mean(zs[:2]), 0.0, math.log(sig0)])
    lo = np.array([zs[0], -20.0, init[2] - 20])
    hi = np.array([float(np.sum(z / s ** 2) / np.sum(1 / s ** 2)) if trans != "log" else math.log(central_age_galbraith(t, st)[0]),
                   20.0, init[2] + 2])
    hi[0] = max(hi[0], lo[0] + 1e-9)
    fun = lambda pr: _minage_nll(pr, z, s, zs[-1])
    best, val = None, np.inf
    for g0 in (init[0], zs[0] + 0.25 * (hi[0] - zs[0]), zs[0] + 0.6 * (hi[0] - zs[0])):
        x, v = _nelder_mead(fun, np.array([min(max(g0, lo[0]), hi[0]), init[1], init[2]]), lo, hi)
        if v < val:
            best, val = x, v
    if best[2] < -10:
        best[1] = 10
    h = np.array([1e-4, 1e-3, 1e-3])
    H = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            ei, ej = np.eye(3)[i] * h[i], np.eye(3)[j] * h[j]
            H[i, j] = (fun(best + ei + ej) - fun(best + ei - ej) - fun(best - ei + ej) + fun(best - ei - ej)) / (4 * h[i] * h[j])
    try:
        E = np.linalg.inv(H)
        J = np.diag([1.0, math.exp(best[1]) / (1 + math.exp(best[1])) ** 2, math.exp(best[2])])
        E = J @ E @ J.T
        sg = math.sqrt(E[0, 0]) if E[0, 0] > 0 else float("nan")
        sp = math.sqrt(E[1, 1]) if E[1, 1] > 0 else float("nan")
    except np.linalg.LinAlgError:
        sg = sp = float("nan")
    gam = best[0]
    age = float(finv(gam))
    age_se = age * sg if trans == "log" else (2 * gam * sg if trans == "sqrt" else sg)
    prop = 1 / (1 + math.exp(-best[1]))
    return dict(min=True, k=1, ages=np.array([age]), age_se=np.array([age_se]), props=np.array([prop]),
                se_p=np.array([sp]), sigma=math.exp(best[2]), L=-val, membership=np.zeros(len(t), int), trans=trans)


def _dct1d(dat):
    n = len(dat)
    w = np.r_[1, 2 * np.exp(-1j * np.arange(1, n) * np.pi / (2 * n))]
    d = np.r_[dat[0:n - 1:2], dat[n - 1:0:-2]] if n % 2 == 0 else np.r_[dat[0::2], dat[-2:0:-2]]
    return np.real(w * np.fft.fft(d))


def botev_bw(x):
    """Botev et al. (2010) diffusion bandwidth (port of IsoplotR botev())."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 3 or np.ptp(x) == 0:
        return max(np.std(x), 0.1) if len(x) else 0.1
    n = 512
    lo, hi = x.min(), x.max()
    rng = hi - lo
    MIN, MAX = lo - rng / 10, hi + rng / 10
    R = MAX - MIN
    mesh = MIN + np.arange(n + 1) * R / n
    N = len(np.unique(x))
    counts, _ = np.histogram(x, mesh)
    init = counts / N
    init = init / init.sum()
    a = _dct1d(init)
    II = np.arange(1, n) ** 2.0
    a2 = (a[1:n] / 2) ** 2

    def fixedpoint(tt):
        l = 7
        f = 2 * np.pi ** (2 * l) * np.sum(II ** l * a2 * np.exp(-II * np.pi ** 2 * tt))
        for s_ in range(l - 1, 1, -1):
            K0 = np.prod(np.arange(1, 2 * s_, 2)) / math.sqrt(2 * math.pi)
            const = (1 + 0.5 ** (s_ + 0.5)) / 3
            T = (2 * const * K0 / N / f) ** (2 / (3 + 2 * s_))
            f = 2 * np.pi ** (2 * s_) * np.sum(II ** s_ * a2 * np.exp(-II * np.pi ** 2 * T))
        return tt - (2 * N * math.sqrt(math.pi) * f) ** (-0.4)
    lo_t, hi_t = 1e-12, 0.1
    try:
        flo, fhi = fixedpoint(lo_t), fixedpoint(hi_t)
        if not (np.isfinite(flo) and np.isfinite(fhi)) or flo * fhi > 0:
            raise ValueError
        for _ in range(200):
            m = 0.5 * (lo_t + hi_t)
            fm = fixedpoint(m)
            if flo * fm <= 0:
                hi_t, fhi = m, fm
            else:
                lo_t, flo = m, fm
        tstar = 0.5 * (lo_t + hi_t)
    except Exception:
        tstar = 0.28 * N ** (-0.4)
    return math.sqrt(tstar) * R


def kde_curve(z, grid, bw, adaptive=True):
    """Gaussian KDE on grid; with Abramson (1982) adaptive bandwidths as in IsoplotR. Integrates to 1."""
    z = np.asarray(z, float)
    if adaptive and len(z) > 2:
        pil = np.exp(-0.5 * ((z[:, None] - z[None, :]) / bw) ** 2).sum(1) / (bw * math.sqrt(2 * math.pi))
        G = math.exp(np.mean(np.log(pil[pil > 0])))
        h = bw * np.sqrt(G / pil)
    else:
        h = np.full(len(z), bw)
    d = (np.exp(-0.5 * ((grid[:, None] - z[None, :]) / h[None, :]) ** 2) / (h[None, :] * math.sqrt(2 * math.pi))).sum(1)
    return d / len(z)


def kde_modes(grid, y, nmax=6, rel=0.05):
    i = np.where((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]))[0] + 1
    i = i[y[i] >= rel * y.max()]
    return i[np.argsort(-y[i])][:nmax]


TRANSFORMS = {
    "log": (np.log, np.exp, lambda t, s: s / t, "log"),
    "sqrt": (np.sqrt, np.square, lambda t, s: s / (2 * np.sqrt(t)), "square root"),
    "linear": (lambda t: t, lambda z: z, lambda t, s: s, "linear"),
}


def mixture_fit(t, st, k, trans="log"):
    """Mixture of k ages fitted in the radial plot's transformed space; peaks returned as ages with 1σ."""
    f, finv, sf, _ = TRANSFORMS[trans]
    t = np.asarray(t, float)
    st = np.asarray(st, float)
    z, sz = f(t), sf(t, st)
    if k == "auto":
        k = mixture_bic(z, sz, 4)
    k = int(max(1, min(k, len(t) // 2 or 1)))
    m = normal_mixtures(z, sz, k)
    ages = finv(m["peaks"])
    if trans == "log":
        age_se = ages * m["se"]
    elif trans == "sqrt":
        age_se = 2 * m["peaks"] * m["se"]
    else:
        age_se = m["se"]
    m.update(ages=ages, age_se=age_se, trans=trans)
    return m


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
    lab = str(meta.get("Lab") or "").strip()
    if not lab or lab.lower().replace(" ", "") in ("melbournethermochronolgy", "melbournethermochronology"):
        meta["Lab"] = DEFAULT_LAB                         # lab default (also fixes the template's misspelling)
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


# Ketcham et al. (2007a, Am. Mineral. 92, 789–798) c-axis projection, Table 1: (lc,alr, s1, e0, e1)
CPROJ = {
    "C1999": dict(lcalr=13.090, s1=0.4221, e0=-10.880, e1=1.632,
                  label="Carlson et al. (1999) data, 5.5 M HNO3 20 s 21 °C"),
    "B2003a1": dict(lcalr=12.241, s1=0.4947, e0=-8.029, e1=1.470,
                    label="Barbarand et al. (2003) analyst 1, 5.0 M HNO3 20 s 20 °C"),
    "B2003a3": dict(lcalr=12.521, s1=0.4773, e0=-7.905, e1=1.457,
                    label="Barbarand et al. (2003) analyst 3, 5.0 M HNO3 20 s 20 °C"),
}


def cproj_key(c):
    k = c.get("cproj", "auto")
    if k in CPROJ:
        return k
    return "B2003a1" if c.get("etchant") == "5M HNO3" else "C1999"


def _model_r(lc, th, P):
    """Length of the Ketcham (2007a) model curve for c-axis length lc at polar angle th (radians).
    Ellipse with semi-axes lc and la = e1·lc + e0 (Eq. 1a) up to φalr = s0·exp(s1·lc) (Eq. 1b), then a straight
    segment to the a-axis intercept Ia = la·sin²φalr (Eq. 2). s0 = (π/2)/exp(lc,alr·s1), so accelerated length
    reduction starts at lc,alr (the paper prints π; its Fig. 5 contours only match π/2)."""
    la = P["e1"] * lc + P["e0"]
    if la <= 0:
        return 0.0
    ell = lambda t: 1.0 / math.sqrt((math.cos(t) / lc) ** 2 + (math.sin(t) / la) ** 2)
    s0 = (math.pi / 2) / math.exp(P["lcalr"] * P["s1"])
    phi = s0 * math.exp(P["s1"] * lc)
    if phi >= math.pi / 2 or th <= phi:
        return ell(th)
    rp = ell(phi)
    xp, yp = rp * math.cos(phi), rp * math.sin(phi)
    ia = la * math.sin(phi) ** 2
    return ia / (math.sin(th) + math.cos(th) * (ia - yp) / xp)


def caxis_project(lengths, angles_deg, key="C1999"):
    """c-axis projected length lc,mod for each track: the lc whose model curve passes through (l, φ)."""
    P = CPROJ[key]
    out = np.full(len(lengths), np.nan)
    lo0 = -P["e0"] / P["e1"] + 1e-6
    for i, (l, a) in enumerate(zip(lengths, angles_deg)):
        if not (np.isfinite(l) and np.isfinite(a)) or l <= 0:
            continue
        a = abs(float(a)) % 180.0
        th = math.radians(180.0 - a if a > 90 else a)
        lo, hi = lo0, 30.0
        if _model_r(lo, th, P) >= l:
            out[i] = lo
            continue
        if _model_r(hi, th, P) < l:
            continue
        for _ in range(80):
            m = 0.5 * (lo + hi)
            if _model_r(m, th, P) < l:
                lo = m
            else:
                hi = m
        out[i] = 0.5 * (lo + hi)
    return out


def l0_from_dpar(dpar, etchant, projected=False):
    """Initial (unannealed) mean track length from Dpar: Carlson et al. (1999, Am. Mineral. 84, 1213, Eqs. 1–2),
    5.5 M HNO3 20 s 21 °C: l0,m = 15.63 + 0.283·Dpar, l0,c,mod = 16.10 + 0.205·Dpar (µm). No 5.0 M calibration
    exists there, so 5.0 M Dpar is converted to its 5.5 M equivalent first (0.9231·Dpar + 0.2515)."""
    d = np.asarray(dpar, float)
    if etchant == "5M HNO3":
        d = 0.9231 * d + 0.2515
    return 16.10 + 0.205 * d if projected else 15.63 + 0.283 * d


def l0_lab(dpar, etchant, L0_ref, Dpar_ref, projected=False):
    """Lab-calibrated initial length (Ketcham et al. 2009, Sec. 4): the analyst's own induced-track L0 measured on a
    reference apatite (Dpar_ref, same etching) shifted with the Carlson et al. (1999) slope: L0 + 0.283·(Dpar − Dpar_ref)
    (0.205 for c-axis projected lengths). Both Dpars are in the lab's own etching protocol, so no conversion is applied."""
    d = np.asarray(dpar, float)
    return L0_ref + (0.205 if projected else 0.283) * (d - Dpar_ref)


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
    ld = c["ld"]
    dpar_mean_all = g["dpar"].mean()
    r_note = f"fixed R = {c['R'] * 1e4:.3f} µm"
    if c.get("xi_mode") == "calibrated" and c.get("xi_cal"):
        R_cm = pd.Series(np.nan, index=g.index)
        xis = np.full(len(g), float(c["xi_cal"]))
        r_note = f"ξ calibrated on an age standard = {float(c['xi_cal']):.2f} yr cm² ppm (R, q, d, λf not used)"
    elif c.get("r_mode") in ("dpar_grain", "dpar_mean", "dpar_lab") and np.isfinite(dpar_mean_all):
        if c["r_mode"] == "dpar_mean":
            dp = pd.Series(dpar_mean_all, index=g.index)
        else:
            dp = g["dpar"].fillna(dpar_mean_all)
        if c["r_mode"] == "dpar_lab":
            l0 = l0_lab(dp, c["etchant"], float(c.get("L0_ref") or 14.34), float(c.get("Dpar_ref") or 1.91))
            how = f"lab L0 {float(c.get('L0_ref') or 14.34):.2f} µm at Dpar {float(c.get('Dpar_ref') or 1.91):.2f} µm + 0.283·ΔDpar"
        else:
            l0 = l0_from_dpar(dp, c["etchant"])
            how = "Carlson et al. (1999) Eq. 1, " + ("each grain" if c["r_mode"] == "dpar_grain" else "sample mean")
        R_cm = np.asarray(l0) / 2 * 1e-4                             # R = l0/2
        xis = np.array([xi_factor(dict(c, R=r)) for r in R_cm])
        r_note = f"R = l0/2 from Dpar ({how}); mean R = {np.mean(R_cm) * 1e4:.3f} µm"
    else:
        R_cm = pd.Series(c["R"], index=g.index)
        xis = np.full(len(g), xi_factor(c))
    g["R_um"] = np.asarray(R_cm) * 1e4
    g["xi"] = xis
    xi = float(np.mean(xis))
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
        t_pos = np.log(1 + g["xi"] * ld * g["ps"] / g["u"]) / ld * 1e-6
        t_zero = np.log(1 + g["xi"] * ld * ri * 0.5 / (Ni + 0.5)) / ld * 1e-6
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
    S = dict(n=n, xi=xi, zeta_isoplotr=200 * xi, n_total=len(g), r_note=r_note,
             R_mean=float(k["R_um"].mean()) if n else float(g["R_um"].mean()), r_mode=c.get("r_mode", "fixed"))
    rel_xi = c["xi_err"] / 100.0
    if n:
        ns_tot = k["ns"].sum()
        UA = (k["u"] * k["area"] / k["xi"]).sum()                 # Σ U·A/ξ (ξ may vary by grain with R from Dpar)
        pooled = np.log(1 + ld * ns_tot / UA) / ld * 1e-6
        rel = math.sqrt((1 / ns_tot if ns_tot > 0 else np.nan) + ((k["area"] * k["sU"] / k["xi"]) ** 2).sum() / UA ** 2)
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
    # lengths: every measured track gets a unique key; removed ones are kept (Lrm) for plotting
    L = L.copy()
    L["key"] = ["L%d" % i for i in range(len(L))]
    La = L[L["true"].notna()].copy()
    La["lreason"] = ""
    if c["lbad_exclude"]:
        La.loc[La["lbad"], "lreason"] = "Bad? = Yes"
    lex = set(map(str, c.get("lexcluded", [])))
    La.loc[(La["lreason"] == "") & La["key"].isin(lex), "lreason"] = "User removed"
    if len(La):
        La["lc"] = caxis_project(La["true"].values, La["cang"].values, cproj_key(c))
        La["rmr0D"] = rmr0_from_dpar(La["ldpar"], c["etchant"], c["rmr0model"], c["cap084"])
    Lrm = La[La["lreason"] != ""]
    Lk = La[La["lreason"] == ""]
    S["l_user_removed"] = int((La["lreason"] == "User removed").sum())
    if len(Lk):
        Lk = Lk.copy()
        ck = cproj_key(c)
        lcv = Lk["lc"].dropna()
        ldp = Lk["ldpar"].dropna()
        dref = ldp.mean() if len(ldp) else g["dpar"].mean()
        S.update(cproj=ck, cproj_label=CPROJ[ck]["label"], lc_n=len(lcv),
                 lc_mean=lcv.mean() if len(lcv) else np.nan,
                 lc_sd=lcv.std(ddof=1) if len(lcv) > 1 else np.nan,
                 lc_se=lcv.std(ddof=1) / math.sqrt(len(lcv)) if len(lcv) > 1 else np.nan,
                 lc0=float(l0_from_dpar(dref, c["etchant"], projected=True)) if np.isfinite(dref) else np.nan,
                 lc_hist=np.histogram(lcv.clip(0, 19.999), bins=np.arange(0, 21, 1.0))[0].tolist())
        edges = np.arange(0, 21, 1.0)
        counts, _ = np.histogram(Lk["true"].clip(0, 19.999), bins=edges)
        S.update(l_n=len(Lk), mtl=Lk["true"].mean(), mtl_sd=Lk["true"].std(ddof=1) if len(Lk) > 1 else np.nan,
                 mtl_se=Lk["true"].std(ddof=1) / math.sqrt(len(Lk)) if len(Lk) > 1 else np.nan,
                 l_dpar_mean=Lk["ldpar"].mean(), l_rmr0D_mean=Lk["rmr0D"].mean(),
                 l_rmr0D_sd=Lk["rmr0D"].std(ddof=1) if len(Lk) > 1 else np.nan,
                 l_hist=counts.tolist(), l_excluded=int(len(La) - len(Lk)))
    else:
        S.update(l_n=0)
    STATE["res"] = dict(g=g, L=Lk, Lrm=Lrm, S=S, c=c)
    cols = ["id", "label", "incl", "reason", "bad", "note", "ns", "area", "ps", "u", "sU", "th", "sTh",
            "eU", "eU_se", "age", "age_se", "dpar", "dpar_sd", "cl", "rmr0", "rmr0D", "eCl", "R_um"]
    rows = g[cols].replace({np.nan: None}).to_dict(orient="records")
    lrows = []
    if len(La):
        lrows = La[["key", "lid", "true", "cang", "lc", "ldpar", "lnote", "lreason"]].replace({np.nan: None}).to_dict(orient="records")
    return _j(dict(summary=S, grains=rows, lengths=lrows))


# --------------------------------------------------------------------------- plotting
VARS = {
    "eU": ("eU", "eU_se", "[eU] (ppm)"), "U": ("u", "sU", "[U] (ppm)"),       # eU = U + 0.238·Th + 0.0012·Sm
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
        pp["cmap"] = p.get("cmap2", "coolwarm")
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


PEAK_COLORS = ["#d62728", "#1f77b4", "#2ca02c", "#9467bd"]


def _plot_radial(fig, R, p, pts):
    """Galbraith radial plot (log, square-root or linear transformation) with optional mixture-model peaks."""
    g, S = R["g"], R["S"]
    ax = fig.add_subplot(111)
    trans = p.get("rtrans", "log")
    f, finv, sf, tname = TRANSFORMS[trans]
    kk0 = g[g["incl"]]
    if trans == "log":
        z0 = float(f(S["central"]))                       # IsoplotR: central age
    else:                                                 # Galbraith (1990) / RadialPlotter Eq. 4: weighted mean
        zz, ss = f(kk0["age"].values), sf(kk0["age"].values, kk0["age_se"].values)
        z0 = float(np.sum(zz / ss ** 2) / np.sum(1 / ss ** 2))
    zref_age = float(finv(z0))
    ok = np.isfinite(g["age"]) & (g["age"] > 0)
    show = g[ok & (g["incl"] | bool(p.get("show_excl", True)))].copy()
    show["x"] = 1 / sf(show["age"], show["age_se"])
    show["y"] = (f(show["age"]) - z0) * show["x"]
    k = show[show["incl"]]
    e = show[~show["incl"]]
    fit = None
    nmix = p.get("mix", "0")
    if nmix not in ("0", 0, None, "") and len(k) >= 4:
        try:
            if nmix == "min":
                fit = min_age_fit(k["age"].values, k["age_se"].values, trans)
            else:
                fit = mixture_fit(k["age"].values, k["age_se"].values, "auto" if nmix == "auto" else int(nmix), trans)
        except Exception:
            fit = None
    xmax = show["x"].max() * 1.05
    ax.axhspan(-2, 2, color=p.get("band_color", "cornflowerblue"), alpha=0.18, zorder=0, lw=0)
    ax.axhline(0, color="k", lw=0.8, ls="--", zorder=1)
    ms = p.get("msize", 120) * 0.5
    if fit is not None and p.get("mix_color", True) and not fit.get("min"):
        cols = [PEAK_COLORS[i % 4] for i in fit["membership"]]
        ax.scatter(k["x"], k["y"], c=cols, s=ms, edgecolor="k", linewidth=0.6, zorder=3)
    else:
        col = VARS.get(p.get("cvar1", "eU"), (None,))[0]
        if col and k[col].notna().any():
            cmap = plt.get_cmap(p.get("cmap", "coolwarm")).copy()
            cmap.set_bad("yellow")
            sc = ax.scatter(k["x"], k["y"], c=k[col].astype(float), cmap=cmap, norm=_norm_for(k[col], p.get("midnorm", True)),
                            plotnonfinite=True, s=ms, edgecolor="k", linewidth=0.6, zorder=3)
            cb = _cbar(fig.colorbar(sc, ax=ax, pad=0.1, fraction=0.04), k[col], p.get("midnorm", True))
            cb.set_label(VARS[p.get("cvar1", "eU")][2])
        else:
            ax.scatter(k["x"], k["y"], facecolor="white", edgecolor="k", s=ms, zorder=3)
    if len(e):
        ax.scatter(e["x"], e["y"], marker="x", color="0.6", s=40, zorder=2, label="removed")
    if p.get("labels", False):
        for r in show.itertuples():
            ax.annotate(r.label, (r.x, r.y), xytext=(4, 3), textcoords="offset points", fontsize=max(p.get("font", 10) - 3, 5))
    ymax = max(2.5, np.nanmax(np.abs(show["y"]))) * 1.15
    tmin, tmax = show["age"].min(), show["age"].max()
    if fit is not None:
        tmin, tmax = min(tmin, fit["ages"].min()), max(tmax, fit["ages"].max())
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
            m = float(f(t)) - z0
            kk = rho / math.hypot(sx, sy * m)
            return kk, kk * m
        ys = [onarc(t)[1] for t in (tmin, tmax)]
        need = max(ymax, max(abs(v) for v in ys) * 1.12)
        ax.set_ylim(-need, need)
    ticks = _nice_ticks(tmin, tmax) if trans == "log" else [float(v) for v in matplotlib.ticker.MaxNLocator(6).tick_values(tmin, tmax) if tmin <= v <= tmax]
    ticks = ticks or [tmin, tmax]
    arc = finv(np.linspace(float(f(tmin)), float(f(tmax)), 120))
    xy = np.array([onarc(t) for t in arc])
    ax.plot(xy[:, 0], xy[:, 1], color="k", lw=0.9, clip_on=False)[0].set_in_layout(False)
    for i, t in enumerate(ticks):
        x1_, y1_ = onarc(t)
        ax.plot([x1_, x1_ * 1.025], [y1_, y1_ * 1.025], color="k", lw=0.9, clip_on=False)[0].set_in_layout(False)
        ax.annotate(f"{t:g}" + (" Ma" if i == len(ticks) - 1 else ""), (x1_ * 1.03, y1_ * 1.03), ha="left", va="center",
                    fontsize=p.get("font", 10) - 1, annotation_clip=False).set_in_layout(False)
    xc, yc = onarc(zref_age)
    ax.plot([0, xc], [0, yc], color="k", lw=0.8, ls=":")
    d = p.get("decimals", 1)
    if fit is not None and fit.get("min"):
        xp_, yp_ = onarc(fit["ages"][0])
        ax.plot([0, xp_], [0, yp_], color=PEAK_COLORS[0], lw=1.8, zorder=4,
                label=f"Minimum age: {fit['ages'][0]:.{d}f} ± {fit['age_se'][0]:.{d}f} Ma (p = {fit['props'][0]:.2f})")
        ax.legend(loc="lower left", fontsize=p.get("font", 10) - 1, framealpha=0.9,
                  title=f"Minimum age model (3-parameter, {tname})", title_fontsize=p.get("font", 10) - 1)
    elif fit is not None:
        for i, (ta, ts, pr) in enumerate(zip(fit["ages"], fit["age_se"], fit["props"])):
            xp_, yp_ = onarc(ta)
            ax.plot([0, xp_], [0, yp_], color=PEAK_COLORS[i % 4], lw=1.6, zorder=4,
                    label=f"Peak {i + 1}: {ta:.{d}f} ± {ts:.{d}f} Ma ({100 * pr:.0f}%)")
        ax.legend(loc="lower left", fontsize=p.get("font", 10) - 1, framealpha=0.9,
                  title=f"{fit['k']}-component mixture ({tname})" + (" – BIC" if nmix == "auto" else ""),
                  title_fontsize=p.get("font", 10) - 1)
    elif len(e) and p.get("legend", True):
        ax.legend(loc="lower left", fontsize=p.get("font", 10) - 1)
    ax.set_yticks([-2, 0, 2])
    ax.set_ylabel("standardised estimate")
    ax.set_xlabel({"log": "precision (t/σ)", "sqrt": "precision (2√t/σ)", "linear": "precision (1/σ, Ma⁻¹)"}[trans])
    if trans == "log":
        sec = ax.secondary_xaxis("top", functions=(lambda v: 100 / np.maximum(v, 1e-9), lambda v: 100 / np.maximum(v, 1e-9)))
        sec.set_xticks([r for r in (100, 50, 30, 20, 15, 10, 7, 5, 3, 2) if 100 / r <= xmax * 1.25])
        sec.set_xlabel("relative error (%)")
    ax.spines["right"].set_visible(False)
    txt = (f"Central age = {S['central']:.{d}f} ± {S['central_se']:.{d}f} Ma (1σ)\n"
           f"dispersion = {S['disp']:.1f}%   n = {S['n']}\n"
           f"χ² = {S['chi2']:.1f},  p(χ²) = {S['p']:.1f}%" +
           ("" if trans == "log" else f"\n{tname} transformation; centre = weighted mean {zref_age:.{d}f} Ma"))
    if p.get("textbox", True):
        ax.text(0.02, 0.98, txt, transform=ax.transAxes, ha="left", va="top", fontsize=p.get("font", 10),
                bbox=dict(facecolor="white", edgecolor="0.8", alpha=0.85))
    ax.set_title(p.get("title") or f"{STATE['meta'].get('Sample') or STATE['sheet']} radial plot")
    for r in show.itertuples():
        ex, ey = onarc(r.age)
        pts.append(dict(ax=ax, x=r.x, y=r.y, gid=r.id, tag="r", ray=(ex, ey), age=float(r.age)))
    pts.append(dict(ax=ax, x=0.0, y=0.0, gid=None, tag="origin"))
    if fit is not None:
        STATE["mix"] = {kk: (v.tolist() if isinstance(v, np.ndarray) else v) for kk, v in fit.items()}
    else:
        STATE["mix"] = None


def _dist_axis(ax, logx, lo, hi):
    if logx:
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(matplotlib.ticker.LogLocator(subs=(1, 2, 5)))
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlim(lo, hi)


def _plot_kde(fig, R, p, pts):
    """Age distribution in the style of detrital geochronology: adaptive KDE (Botev bandwidth, Abramson kernels,
    as IsoplotR), optional histogram/PDP, labelled modes, mixture components, coloured rug and a cumulative age
    distribution (CAD) panel; or stacked KDEs of every sample in the workbook."""
    if p.get("dlayout", "single") == "stack":
        return _plot_stack(fig, R, p)
    g, S = R["g"], R["S"]
    k = g[g["incl"]].sort_values("age").reset_index(drop=True)
    ages, se = k["age"].values, k["age_se"].values
    logx = p.get("kde_log", True)
    f = np.log if logx else (lambda v: v)
    z = f(ages)
    bw = float(p.get("kde_bw") or 0) or botev_bw(z)
    span = z.max() - z.min()
    zlo, zhi = z.min() - max(2 * bw, 0.05 * span), z.max() + max(2 * bw, 0.05 * span)
    if not logx:
        zlo = max(zlo, 0)
    grid = np.linspace(zlo, zhi, 600)
    xs = np.exp(grid) if logx else grid
    cad = p.get("cad", True)
    spec = gs.GridSpec(2 if cad else 1, 1, figure=fig, height_ratios=(2.2, 1) if cad else (1,))
    ax = fig.add_subplot(spec[0])
    dens = kde_curve(z, grid, bw, adaptive=p.get("kde_adapt", True))
    kcol = p.get("kde_color", "#be5103")
    ymax = dens.max()
    if p.get("hist", True):
        nb = int(p.get("bins") or 0) or max(int(math.sqrt(len(z)) * 1.5), 5)
        edges = np.linspace(zlo, zhi, nb + 1)
        cnt, _ = np.histogram(z, bins=edges)
        hd = cnt / (len(z) * np.diff(edges))
        ax.bar(np.exp(edges[:-1]) if logx else edges[:-1], hd, width=np.diff(np.exp(edges)) if logx else np.diff(edges),
               align="edge", color="0.85", edgecolor="0.55", lw=0.6, zorder=0, label="histogram")
        ymax = max(ymax, hd.max())
    if p.get("pdp", False):
        sz = se / ages if logx else se
        pdp = (np.exp(-0.5 * ((grid[:, None] - z[None, :]) / sz[None, :]) ** 2) / (sz[None, :] * math.sqrt(2 * math.pi))).sum(1) / len(z)
        ax.plot(xs, pdp, color="#2b6cb0", lw=1.4, ls="--", label="PDP", zorder=3)
        ymax = max(ymax, pdp.max())
    if p.get("kde", True):
        ax.fill_between(xs, dens, color=kcol, alpha=0.25, lw=0, zorder=1)
        ax.plot(xs, dens, color=kcol, lw=2.2, zorder=4,
                label=f"KDE ({'adaptive, ' if p.get('kde_adapt', True) else ''}bw = {bw:.3g}{' log' if logx else ' Ma'})")
        if p.get("modes", True):
            for i in kde_modes(grid, dens, int(p.get("nmodes") or 4)):
                ax.annotate(f"{xs[i]:.{max(0, p.get('decimals', 1) - 1)}f}", (xs[i], dens[i]), xytext=(0, 4),
                            textcoords="offset points", ha="center", va="bottom", fontsize=p.get("font", 10) - 1,
                            color=kcol, weight="bold", zorder=6)
    fit = None
    dmix = p.get("dmix", "0")
    if dmix not in ("0", 0, None, "") and len(ages) >= 4:
        tr = "log" if logx else "linear"
        try:
            fit = min_age_fit(ages, se, tr) if dmix == "min" else mixture_fit(ages, se, "auto" if dmix == "auto" else int(dmix), tr)
        except Exception:
            fit = None
    if fit is not None and not fit.get("min"):
        zp = f(fit["ages"])
        sp = (fit["age_se"] / fit["ages"]) if logx else fit["age_se"]
        # each component drawn as a Gaussian of width = the typical single-grain error in that component
        sz = se / ages if logx else se
        for j, (zz, pr) in enumerate(zip(zp, fit["props"])):
            mem = np.array(fit["membership"]) == j
            w = float(np.sqrt(np.mean(sz[mem] ** 2))) if mem.any() else float(np.median(sz))
            comp = pr * np.exp(-0.5 * ((grid - zz) / w) ** 2) / (w * math.sqrt(2 * math.pi))
            ymax = max(ymax, comp.max())
            ax.plot(xs, comp, color=PEAK_COLORS[j % 4], lw=1.4, zorder=5,
                    label=f"Peak {j + 1}: {fit['ages'][j]:.{p.get('decimals', 1)}f} ± {fit['age_se'][j]:.{p.get('decimals', 1)}f} Ma ({100 * pr:.0f}%)")
            ax.axvline(fit["ages"][j], color=PEAK_COLORS[j % 4], lw=0.8, ls=":", zorder=2)
    elif fit is not None:
        ax.axvline(fit["ages"][0], color=PEAK_COLORS[0], lw=1.6, zorder=5,
                   label=f"Minimum age: {fit['ages'][0]:.{p.get('decimals', 1)}f} ± {fit['age_se'][0]:.{p.get('decimals', 1)}f} Ma")
    _bands(ax, S, p, horiz=False)
    # rug coloured by a grain variable
    rv = p.get("dcvar", "eU")
    col = VARS.get(rv, (None,))[0]
    ry = -0.06 * ymax
    if p.get("rug", True):
        if col and k[col].notna().any():
            cmap = plt.get_cmap(p.get("cmap", "coolwarm")).copy()
            cmap.set_bad("yellow")
            sc = ax.scatter(ages, np.full(len(ages), ry), c=k[col].astype(float), cmap=cmap, marker="|", s=260, lw=2.2,
                            norm=_norm_for(k[col], p.get("midnorm", True)), plotnonfinite=True, zorder=6, clip_on=False)
            _cbar(fig.colorbar(sc, ax=ax, pad=0.01, fraction=0.035), k[col], p.get("midnorm", True)).set_label(VARS[rv][2])
        else:
            ax.scatter(ages, np.full(len(ages), ry), marker="|", color="k", s=200, lw=1.5, zorder=6, clip_on=False)
        for r in k.itertuples():
            pts.append(dict(ax=ax, x=r.age, y=ry, gid=r.id, tag="k"))
    ax.set_ylim(-0.12 * ymax, ymax * 1.18)
    ax.axhline(0, color="0.5", lw=0.6)
    ax.set_yticks([])
    ax.set_ylabel("probability density")
    _dist_axis(ax, logx, xs[0], xs[-1])
    if p.get("legend", True):
        ax.legend(loc="upper right", fontsize=p.get("font", 10) - 1, framealpha=0.9)
    d = p.get("decimals", 1)
    ax.text(0.01, 0.97, f"n = {S['n']}\ncentral age {S['central']:.{d}f} ± {S['central_se']:.{d}f} Ma\ndisp. {S['disp']:.1f}%, p(χ²) = {S['p']:.1f}%",
            transform=ax.transAxes, ha="left", va="top", fontsize=p.get("font", 10) - 1)
    ax.set_title(p.get("title") or f"{STATE['meta'].get('Sample') or STATE['sheet']} age distribution", loc="left")
    if cad:
        ax2 = fig.add_subplot(spec[1], sharex=ax)
        yy = np.arange(1, len(ages) + 1) / len(ages)
        ax2.step(np.r_[xs[0], ages, xs[-1]], np.r_[0, yy, 1], where="post", color="k", lw=1.4)
        kk = 2 if p.get("sig", "1") == "2" else 1
        ax2.errorbar(ages, yy, xerr=kk * se, fmt="none", ecolor="0.6", lw=0.8, zorder=1)
        if fit is not None and not fit.get("min"):
            for j, ta in enumerate(fit["ages"]):
                ax2.axvline(ta, color=PEAK_COLORS[j % 4], lw=0.8, ls=":")
        ax2.axvline(S["central"], color=p.get("band_color", "cornflowerblue"), lw=1.2)
        ax2.set_ylim(0, 1.02)
        ax2.set_ylabel("cumulative\nproportion")
        ax2.grid(axis="y", alpha=0.3)
        ax2.set_xlabel("Age (Ma)")
        plt.setp(ax.get_xticklabels(), visible=False)
        for r, yv in zip(k.itertuples(), yy):
            pts.append(dict(ax=ax2, x=r.age, y=yv, gid=r.id, tag="k"))
    else:
        ax.set_xlabel("Age (Ma)")


def _plot_stack(fig, R, p):
    rows = STATE.get("stack") or []
    ax = fig.add_subplot(111)
    if not rows:
        ax.text(0.5, 0.5, "Stacked KDEs need a workbook with several samples", ha="center", va="center", transform=ax.transAxes)
        ax.axis("off")
        return
    logx = p.get("kde_log", True)
    f = np.log if logx else (lambda v: v)
    if p.get("stack_sort", True):
        rows = sorted(rows, key=lambda r: r["central"])
    allz = np.concatenate([f(np.asarray(r["ages"])) for r in rows])
    bws = [botev_bw(f(np.asarray(r["ages"]))) for r in rows if len(r["ages"]) > 2]
    bw = float(p.get("kde_bw") or 0) or (float(np.median(bws)) if bws else 0.1)   # IsoplotR samebandwidth = median
    span = allz.max() - allz.min()
    zlo, zhi = allz.min() - max(2 * bw, 0.05 * span), allz.max() + max(2 * bw, 0.05 * span)
    if not logx:
        zlo = max(zlo, 0)
    grid = np.linspace(zlo, zhi, 700)
    xs = np.exp(grid) if logx else grid
    cmap = plt.get_cmap(p.get("cmap", "coolwarm"))
    d = p.get("decimals", 1)
    n = len(rows)
    for i, r in enumerate(rows):
        z = f(np.asarray(r["ages"]))
        dens = kde_curve(z, grid, bw, adaptive=p.get("kde_adapt", True))
        dens = dens / dens.max() * 0.9
        base = n - 1 - i
        colr = cmap(i / max(n - 1, 1))
        ax.fill_between(xs, base, base + dens, color=colr, alpha=0.55, lw=0, zorder=2 * i)
        ax.plot(xs, base + dens, color="k", lw=0.9, zorder=2 * i + 1)
        ax.plot(r["ages"], np.full(len(r["ages"]), base + 0.04), "|", color="k", ms=6, alpha=0.6, zorder=2 * i + 1)
        ax.plot([r["central"]] * 2, [base, base + 0.95], color="k", lw=1.2, ls="--", zorder=2 * i + 1)
        ax.text(xs[-1], base + 0.45, f"  {r['name']}\n  {r['central']:.{d}f} ± {r['central_se']:.{d}f} Ma (n={len(r['ages'])})",
                va="center", ha="left", fontsize=p.get("font", 10) - 1, clip_on=False)
    ax.set_yticks([])
    ax.set_ylim(-0.1, n)
    for sp in ("left", "right", "top"):
        ax.spines[sp].set_visible(False)
    _dist_axis(ax, logx, xs[0], xs[-1])
    ax.set_xlabel("Age (Ma)")
    ax.set_title(p.get("title") or f"Single-grain age distributions (adaptive KDE, common bw = {bw:.3g}{' log' if logx else ' Ma'}; dashed = central age)",
                 loc="left", fontsize=p.get("font", 10))


def prepare_stack(cfg_json, excl_json):
    """Ages of every valid sheet (with its own exclusions) for the stacked KDE; current sheet restored."""
    cur = STATE["sheet"]
    cfg = json.loads(cfg_json)
    excl = json.loads(excl_json)
    rows = []
    for s_ in STATE["sheets"]:
        if not s_["ok"]:
            continue
        try:
            select_sample(s_["name"])
            cc = dict(cfg)
            cc["excluded"] = excl.get(s_["name"], STATE["grains"].loc[STATE["grains"]["bad"], "id"].tolist())
            compute(cc)
            k = STATE["res"]["g"]
            k = k[k["incl"]]
            if len(k) >= 2:
                S_ = STATE["res"]["S"]
                rows.append(dict(name=str(STATE["meta"].get("Sample") or s_["name"]), ages=k["age"].tolist(),
                                 central=S_["central"], central_se=S_["central_se"]))
        except Exception:
            pass
    if cur:
        select_sample(cur)
        cc = dict(cfg)
        cc["excluded"] = excl.get(cur, [])
        cc["lexcluded"] = cfg.get("lexcluded", [])
        compute(cc)
    STATE["stack"] = rows
    return _j(dict(n=len(rows)))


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


LVARS = {"ldpar": ("Dpar (µm)", "ldpar"), "cang": ("Angle to c-axis (°)", "cang"), "rmr0D": ("rmr0 from Dpar", "rmr0D"),
         "zdepth": ("z-depth (µm)", "zdepth"), "lc": ("lc,mod (µm)", "lc"), "true": ("Track length (µm)", "true")}


def _len_hist(fig, ax, vals, p, color, title, xlabel, stats_txt, mean, sd, cvals=None):
    """Track-length histogram in the lab's style (KA6408 figure): stepped grey bars with a dark outline, dashed
    mean line, count (left) and relative frequency (right), left-aligned sample title. Optional KDE (orange)
    and bins coloured by the mean of a track variable."""
    bw = float(p.get("lbin") or 1)
    v = np.asarray(vals, float)
    keep = np.isfinite(v)
    cv = None if cvals is None else np.asarray(cvals, float)[keep]
    v = v[keep]
    n = len(v)
    lo = min(2.0, math.floor(v.min())) if n else 2.0
    hi = max(17.0, math.ceil(v.max()) + 1) if n else 17.0
    edges = np.arange(0, hi + bw, bw)
    counts, _ = np.histogram(v, bins=edges)
    lvar = p.get("lcvar", "none")
    if lvar in LVARS and cv is not None and np.isfinite(cv).any():
        idx = np.clip(np.digitize(v, edges) - 1, 0, len(edges) - 2)
        means = np.array([np.nanmean(cv[idx == i]) if np.any((idx == i) & np.isfinite(cv)) else np.nan
                          for i in range(len(edges) - 1)])
        cmap = plt.get_cmap(p.get("lcmap", "coolwarm")).copy()
        cmap.set_bad("0.83")
        fin = cv[np.isfinite(cv)]
        norm = matplotlib.colors.Normalize(fin.min(), fin.max() if fin.max() > fin.min() else fin.min() + 1e-9)
        ax.bar(edges[:-1], counts, width=bw, align="edge", color=cmap(norm(np.ma.masked_invalid(means))), lw=0, zorder=1)
        sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
        fig.colorbar(sm, ax=ax, pad=0.13, fraction=0.06).set_label(f"mean {LVARS[lvar][0]} per bin")
    else:
        ax.bar(edges[:-1], counts, width=bw, align="edge", color=color, lw=0, zorder=1)
    ax.stairs(counts, edges, color="0.2", lw=1.5, zorder=2)          # outline only, as in the lab figure
    top = max(counts.max() if n else 1, 1)
    if p.get("lkde", True) and n > 2:
        h = float(p.get("lkde_bw") or 0) or 1.06 * max(np.std(v, ddof=1), 1e-3) * n ** -0.2   # Silverman
        xs = np.linspace(max(v.min() - 3 * h, 0), v.max() + 3 * h, 400)
        kd = np.exp(-0.5 * ((xs[:, None] - v[None, :]) / h) ** 2).sum(1) / (h * math.sqrt(2 * math.pi)) * bw
        ax.plot(xs, kd, color=p.get("kde_color", "#be5103"), lw=3, zorder=3, solid_capstyle="round")
        top = max(top, kd.max())
    ax.axvline(mean, color="0.3", lw=1.8, ls="--", zorder=4)
    if p.get("lsd_band", False):
        ax.axvspan(mean - sd, mean + sd, color="0.5", alpha=0.12, zorder=0)
    ymax = 10 * math.ceil(top * 1.45 / 10) if top > 6 else math.ceil(top * 1.45)
    ax.set_ylim(0, ymax)
    ax.set_xlim(lo, hi)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Count")
    ax2 = ax.twinx()
    ax2.set_ylim(0, ymax / n if n else 1)
    ax2.set_ylabel("Relative Frequency")
    ax2.tick_params(labelsize=max(p.get("font", 10) - 2, 6))
    ax.text(0.015, 0.985, stats_txt, transform=ax.transAxes, ha="left", va="top", zorder=5)
    ax.set_title(title, loc="left")


def _len_angle(fig, ax, L, ycol, p, ylabel, title, flat=None, pts=None):
    pts = [] if pts is None else pts
    lvar = p.get("lcvar", "none")
    key = LVARS[lvar][1] if lvar in LVARS and lvar != "cang" else "ldpar"
    lab = LVARS[lvar][0] if lvar in LVARS and lvar != "cang" else "Dpar (µm)"
    cv = L[key].astype(float) if key in L else pd.Series(np.nan, index=L.index)
    sc = ax.scatter(L["cang"], L[ycol], c=cv if cv.notna().any() else "0.5",
                    cmap=p.get("lcmap", "coolwarm") if lvar in LVARS else p.get("cmap", "coolwarm"),
                    s=30, edgecolor="k", lw=0.4)
    if cv.notna().any():
        fig.colorbar(sc, ax=ax).set_label(lab)
    if flat is not None and np.isfinite(flat):
        ax.axhline(flat, color="#BE5103", lw=1.2, ls="--", label=f"mean {flat:.2f} µm")
    Lrm = STATE["res"].get("Lrm")
    if p.get("show_excl", True) and Lrm is not None and len(Lrm):
        ok = Lrm[ycol].notna() & Lrm["cang"].notna()
        ax.scatter(Lrm.loc[ok, "cang"], Lrm.loc[ok, ycol], marker="x", color="0.55", s=30, label="removed")
        ax.legend(loc="lower left", fontsize=max(p.get("font", 10) - 2, 6))
        for r in Lrm[ok].itertuples():
            pts.append(dict(ax=ax, x=r.cang, y=getattr(r, ycol), gid=r.key, tag="l"))
    for r in L[L[ycol].notna() & L["cang"].notna()].itertuples():
        pts.append(dict(ax=ax, x=r.cang, y=getattr(r, ycol), gid=r.key, tag="l"))
    ax.set_xlim(0, 90)
    ax.set_ylim(0, 20)
    ax.set_xlabel("Angle to c-axis (°)")
    ax.set_ylabel(ylabel)
    ax.set_title(title)


def _plot_lengths(fig, R, p, pts):
    L, S = R["L"], R["S"]
    if not S.get("l_n"):
        ax = fig.add_subplot(111)
        ax.text(0.5, 0.5, "No track-length data in this sheet", ha="center", va="center", transform=ax.transAxes)
        ax.axis("off")
        return
    name = p.get("title") or STATE["meta"].get("Sample") or STATE["sheet"]
    angle = p.get("lpanel", "both") == "both" and L["cang"].notna().any()
    proj = p.get("lproj", True) and S.get("lc_n", 0) > 0
    if S.get("l_user_removed"):
        fig.suptitle(f"{S['l_user_removed']} track length(s) removed by hand", fontsize=p.get("font", 10) - 1, color="0.4")
    rows, cols = (2 if proj else 1), (2 if angle else 1)
    ld = int(p.get("ldec", 1))
    dtxt = (f"\nDpar = {S['l_dpar_mean']:.2f} µm" if p.get("ldpar_txt", False) and np.isfinite(S.get("l_dpar_mean", np.nan)) else "")
    ax = fig.add_subplot(rows, cols, 1)
    lv = LVARS.get(p.get("lcvar", "none"), (None, None))[1]
    _len_hist(fig, ax, L["true"], p, p.get("lcolor", "#d3d3d3"), name, "Track Length (µm)",
              f"MTL = {S['mtl']:.{ld}f}±{S['mtl_se']:.{ld}f} µm\nSD = {S['mtl_sd']:.{ld}f} µm\nN = {S['l_n']}" + dtxt,
              S["mtl"], S["mtl_sd"], cvals=L[lv] if lv in L else None)
    if angle:
        _len_angle(fig, fig.add_subplot(rows, cols, 2), L, "true", p, "Track length (µm)", "Length vs angle to c-axis",
                   flat=S["mtl"], pts=pts)
    if proj:
        ax = fig.add_subplot(rows, cols, cols + 1)
        l0t = f"\nlc0 (Dpar) = {S['lc0']:.1f} µm" if p.get("ldpar_txt", False) and np.isfinite(S.get("lc0", np.nan)) else ""
        _len_hist(fig, ax, L["lc"], p, p.get("lccolor", "#d3d3d3"), f"{name} c-axis projected",
                  "c-axis Projected Length (µm)",
                  f"MTLc = {S['lc_mean']:.{ld}f}±{S['lc_se']:.{ld}f} µm\nSD = {S['lc_sd']:.{ld}f} µm\nN = {S['lc_n']}" + l0t,
                  S["lc_mean"], S["lc_sd"], cvals=L[lv] if lv in L else None)
        ax.text(0.985, 0.985, f"Ketcham et al. (2007a)\n{S['cproj_label'].split(',')[0]}", transform=ax.transAxes,
                ha="right", va="top", fontsize=max(p.get("font", 10) - 3, 6), color="0.4", zorder=5)
        if angle:
            _len_angle(fig, fig.add_subplot(rows, cols, cols + 2), L, "lc", p, "lc,mod (µm)",
                       "Projected length vs angle (should be flat)", flat=S["lc_mean"], pts=pts)


PLOTS = dict(summary=_plot_summary, radial=_plot_radial, kde=_plot_kde, scatter=_plot_scatter, lengths=_plot_lengths)
DEFAULT_SIZE = dict(summary=(15, 13), radial=(8, 6.5), kde=(9, 6.5), scatter=(8, 6), lengths=(10, 8))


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
    if kind == "kde":
        if p.get("dlayout") == "stack" and not p.get("height"):
            h = max(3.0, 0.9 * len(STATE.get("stack") or []) + 1.2)
        elif not p.get("cad", True) and not p.get("height"):
            h = 4.5
    if kind == "lengths":
        two_rows = p.get("lproj", True) and R["S"].get("lc_n", 0) > 0
        two_cols = p.get("lpanel", "both") == "both"
        if not p.get("width"):
            w = 10 if two_cols else 4.6 + (1.2 if p.get("lcvar", "none") != "none" else 0)
        if not p.get("height"):
            h = (8 if two_rows else 4) if two_cols else (7.6 if two_rows else 3.8)
    fig = plt.figure(figsize=(w, h), layout="constrained")
    pts = []
    PLOTS[kind](fig, R, p, pts)
    return fig, pts


def render(plot_json, dpi=80):
    p = json.loads(plot_json)
    STATE["mix"] = None
    fig, pts = _figure(p)
    fig.set_dpi(dpi)
    fig.canvas.draw()
    W, H = fig.canvas.get_width_height()
    out, origin = [], None
    for q in pts:
        try:
            X, Y = q["ax"].transData.transform((float(q["x"]), float(q["y"])))
        except Exception:
            continue
        if not (np.isfinite(X) and np.isfinite(Y)):
            continue
        if q["tag"] == "origin":
            origin = dict(px=X / W, py=1 - Y / H)
            continue
        d = dict(gid=q["gid"], px=X / W, py=1 - Y / H, tag=q["tag"])
        if "ray" in q:
            RX, RY = q["ax"].transData.transform(q["ray"])
            d.update(rx=RX / W, ry=1 - RY / H, age=q["age"])
        out.append(d)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi)
    plt.close(fig)
    mix = STATE.get("mix") if p.get("kind") == "radial" else None
    return _j(dict(data=base64.b64encode(buf.getvalue()).decode(), w=W, h=H, points=out, origin=origin, mix=mix))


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
                         "lc_mod": L["lc"].round(3), "dpar_avg": L["ldpar"], "rmr0": L["rmr0D"].round(3)}).to_csv(index=False)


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
        "lc_no": S.get("lc_n"), "mtl_c": S.get("lc_mean"), "mtl_c_se": S.get("lc_se"), "mtl_c_sd": S.get("lc_sd"),
        "cproj_model": S.get("cproj"), "R_mode": c.get("r_mode"), "R_mean_um": S.get("R_mean"),
    }
    for kk, v in row.items():
        if isinstance(v, (float, np.floating)) and not np.isfinite(v):
            row[kk] = None
        elif isinstance(v, (np.floating,)):
            row[kk] = float(v)
        elif isinstance(v, (np.integer,)):
            row[kk] = int(v)
    return _j(row)


def calibrate_xi(std_age, std_err=0.0):
    """ξ from an age standard measured in this sheet (port of IsoplotR set.zeta for LA-ICP-MS):
    per grain ξj = U·A·(e^{λt} − 1)/(λ·Ns), combined with the Galbraith central (log) mean; zero-track grains skipped.
    Returns ξ ± 1σ (yr cm² ppm) and the 2ξ·10² ζ IsoplotR would report."""
    R = STATE["res"]
    g, c = R["g"], R["c"]
    k = g[g["incl"] & (g["ns"] > 0)]
    if len(k) < 2:
        raise ValueError("Need at least two included grains with tracks to calibrate ξ.")
    L = c["ld"]
    t = float(std_age) * 1e6
    st = float(std_err or 0) * 1e6
    e = math.exp(L * t) - 1
    xi_j = k["u"] * k["area"] * e / (L * k["ns"])
    sx = xi_j * np.sqrt((L * math.exp(L * t) * st / e) ** 2 + 1 / k["ns"] + (k["sU"] / k["u"]) ** 2)
    xi, sxi, disp, _ = central_age_galbraith(xi_j.values, sx.values)
    return _j(dict(xi=xi, xi_se=sxi, xi_rel=100 * sxi / xi, disp=disp, n=len(k), zeta_isoplotr=200 * xi,
                   R_equiv_um=xi_factor(dict(c, R=1e-4)) / xi, sheet=STATE["sheet"]))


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


def hefty_files(meta_json="{}"):
    """HeFTy v1.8 import files (manual Appendix A.4 and A.5).
    Age file, 'LAICPMS ratio' zeta mode: Pcorr = [U] (ppm) with its 1σ, zeta = 2ξ (yr cm² ppm, area in cm²), so that
    HeFTy's t ≈ ζ·ρs/(2·Pcorr) equals t ≈ ξ·ρs/[U] used here. Length file: length, angle, Dpar (5.5 M equivalent)."""
    R = STATE["res"]
    S, c, g, L = R["S"], R["c"], R["g"], R["L"]
    m = _meta(meta_json)
    name = str(m.get("Sample") or STATE["sheet"])
    k = g[g["incl"]]
    to55 = (lambda d: 0.9231 * d + 0.2515) if c["etchant"] == "5M HNO3" else (lambda d: d)
    dmean = float(np.nanmean(k["dpar"])) if k["dpar"].notna().any() else float("nan")
    zeta = 2 * S["xi"]
    szeta = zeta * c["xi_err"] / 100.0
    hdr = [name, f"FT Age Calculator {VERSION}: [U] (ppm) used as Pcorr, zeta = 2*xi; Dpar "
           + ("converted 5.0 M -> 5.5 M (0.9231*Dpar + 0.2515)" if c["etchant"] == "5M HNO3" else "5.5 M HNO3")]
    a = hdr + ["Zeta:\tLAICPMS ratio", "zeta\tsig zeta", f"{zeta:.4f}\t{szeta:.4f}",
               "Ns\tArea (cm²)\tPcorr\tsig(Pcorr)\tDpar"]
    for r in k.itertuples():
        dp = to55(r.dpar) if np.isfinite(r.dpar) else to55(dmean)
        a.append(f"{int(r.ns)}\t{r.area:.6g}\t{r.u:.6g}\t{r.sU:.6g}\t{dp:.3f}")
    lf = ""
    if len(L):
        ln = hdr + ["length\tangle\tDpar"]
        ldm = float(np.nanmean(L["ldpar"])) if L["ldpar"].notna().any() else dmean
        for r in L.itertuples():
            dp = to55(r.ldpar) if np.isfinite(r.ldpar) else to55(ldm)
            ang = f"{r.cang:.2f}" if np.isfinite(r.cang) else "0"
            ln.append(f"{r.true:.3f}\t{ang}\t{dp:.3f}")
        lf = "\n".join(ln) + "\n"
    return _j(dict(age="\n".join(a) + "\n", lengths=lf, zeta=zeta))


def qtqt_paste(meta_json="{}"):
    """QTQt v5.4 paste blocks (user guide p.11–12): ages 'Ns  age  1σ  comp' and lengths 'length  angle  comp',
    space-separated, no headers; comp = Dpar. QTQt converts LA-ICP-MS ages to equivalent Ni itself."""
    R = STATE["res"]
    c, g, L = R["c"], R["g"], R["L"]
    k = g[g["incl"]]
    dmean = float(np.nanmean(k["dpar"])) if k["dpar"].notna().any() else 0.0
    ages = "\n".join(f"{int(r.ns)} {r.age:.3f} {r.age_se:.3f} {(r.dpar if np.isfinite(r.dpar) else dmean):.3f}"
                     for r in k.itertuples()) + "\n"
    lens = ""
    if len(L):
        ldm = float(np.nanmean(L["ldpar"])) if L["ldpar"].notna().any() else dmean
        lens = "\n".join(f"{r.true:.3f} {(r.cang if np.isfinite(r.cang) else 0):.2f} {(r.ldpar if np.isfinite(r.ldpar) else ldm):.3f}"
                          for r in L.itertuples()) + "\n"
    note = ("QTQt: paste ages into the Ni/LA-ICPMS age table and tick 'Convert ICPMS to Ni_eq'; paste lengths into the "
            "length table. Etchant in QTQt: " + ("5.5 M (code 0, Donelick)" if c["etchant"] == "5.5M HNO3" else "5 M (code 1)")
            + ". Composition = Dpar.")
    return _j(dict(ages=ages, lengths=lens, note=note))


QTQT_DEFAULTS = dict(anneal=105, comp="dpar", comp_err="sd", l0_code=1, l0=16.3, proj=1, cf=0, etch="auto",
                     ptemp=20.0, dptemp=10.0, ttpts="", x=None, y=None, z=None, age="central", lcomp=True,
                     zeta=350.0, nd=1.0e9, ni_match="fit")


def qtqt_file(opts_json="{}", meta_json="{}"):
    """Complete QTQt input file (QTQt 5.4 user guide, Appendix 1) for the current sample.

    LA-ICP-MS data are written as equivalent EDM counts that reproduce every single-grain age exactly:
    Ni = K·U·A/(2ξ) with ζ·ρd = K, so QTQt's t = ln(1 + λ·ζ·ρd·Ns/(2·Ni))/λ = ln(1 + λ·ξ·ρs/U)/λ. K is set so the
    equivalent Ni match the counting precision implied by the U errors, Ni ≈ (U/σU)² (Vermeesch 2017, Eq. 16),
    in the median over grains; zero-track grains are handled by QTQt as EDM grains."""
    o = dict(QTQT_DEFAULTS)
    o.update(json.loads(opts_json) if isinstance(opts_json, str) else (opts_json or {}))
    R = STATE["res"]
    S, c, g, L = R["S"], R["c"], R["g"], R["L"]
    m = _meta(meta_json)
    k = g[g["incl"]].copy()
    if not len(k):
        raise ValueError("No grains in the age.")
    lam = c["ld"]
    # equivalent counts
    prec = (k["u"] / k["sU"]) ** 2                         # Ni equivalent from U precision
    base = k["u"] * k["area"] / (2 * k["xi"])               # Ni = K * base
    ratio = prec / base
    pos0 = (k["ns"] > 0).values
    if o.get("ni_match", "fit") == "median" or not pos0.any():
        K = float(np.median(ratio))
    else:
        # choose the single K (= ζ·ρd) whose EDM errors best match the app's single-grain errors (least squares in log)
        ns_, b_, rel_ = k["ns"].values[pos0], base.values[pos0], (k["sU"] / k["u"]).values[pos0]
        e_app_ = np.log(np.sqrt(1 / ns_ + rel_ ** 2))
        def cost(lk):
            return float(np.sum((np.log(np.sqrt(1 / ns_ + 1 / (math.exp(lk) * b_))) - e_app_) ** 2))
        lo_, hi_ = math.log(np.min(ratio)) - 3, math.log(np.max(ratio)) + 3
        gr = (math.sqrt(5) - 1) / 2
        a_, b2 = lo_, hi_
        c_, d_ = b2 - gr * (b2 - a_), a_ + gr * (b2 - a_)
        for _ in range(200):
            if cost(c_) < cost(d_):
                b2 = d_
            else:
                a_ = c_
            c_, d_ = b2 - gr * (b2 - a_), a_ + gr * (b2 - a_)
        K = math.exp(0.5 * (a_ + b2))
    k["Ni"] = K * base
    mis = k["Ni"] / prec
    zeta = float(o.get("zeta") or 350.0)                    # any ζ works: only ζ·ρd = K matters
    rho_d = K / zeta
    nd = float(o.get("nd") or 1e9)
    # check: reproduced ages
    t_chk = np.where(k["ns"] > 0, np.log(1 + lam * K * k["ns"] / (2 * k["Ni"])) / lam * 1e-6, np.nan)
    dev = np.nanmax(np.abs(t_chk / k["age"] - 1)) if (k["ns"] > 0).any() else 0.0
    # single-grain relative errors QTQt will see (EDM: 1/Ns + 1/Ni + 1/Nd) vs this app's (1/Ns + (σU/U)²)
    pos = k["ns"] > 0
    e_file = np.sqrt(1 / k.loc[pos, "ns"] + 1 / k.loc[pos, "Ni"] + 1 / nd)
    e_app = np.sqrt(1 / k.loc[pos, "ns"] + (k.loc[pos, "sU"] / k.loc[pos, "u"]) ** 2)
    edev = (e_file / e_app - 1) * 100 if pos.any() else pd.Series([0.0])
    # composition
    comp = o.get("comp", "dpar")
    if comp == "rmr0":
        vals = k["rmr0"].where(k["rmr0"].notna(), k["rmr0D"])
        ccode = 4
    elif comp == "clwt":
        vals = k["cl"]
        ccode = 3
    else:
        vals = k["dpar"]
        ccode = 0
    cval = float(np.nanmean(vals)) if vals.notna().any() else 0.0
    cerr = float(np.nanstd(vals)) if (o.get("comp_err") == "sd" and vals.notna().sum() > 1) else 0.0
    etch = o.get("etch", "auto")
    ecode = (1 if c["etchant"] == "5M HNO3" else 0) if etch == "auto" else int(etch)
    # coordinates
    def num(v, d=0.0):
        try:
            v = float(v)
            return v if np.isfinite(v) else d
        except (TypeError, ValueError):
            return d
    X = num(o.get("x") if o.get("x") not in (None, "") else m.get("Long"))
    Y = num(o.get("y") if o.get("y") not in (None, "") else m.get("Lat"))
    Z = num(o.get("z") if o.get("z") not in (None, "") else m.get("Elevation"))
    # time-temperature points
    tt = []
    for line in str(o.get("ttpts") or "").replace(",", " ").splitlines():
        v = line.split()
        if len(v) >= 4:
            tt.append([float(x) for x in v[:4]])
    # lengths
    proj = int(o.get("proj", 1))
    lrows = []
    if len(L):
        lcd = L["ldpar"] if ccode == 0 else pd.Series(np.nan, index=L.index)
        for r, cv in zip(L.itertuples(), lcd):
            cvs = (f" {cv:.3f}" if np.isfinite(cv) else f" {cval:.3f}") if (o.get("lcomp", True) and ccode == 0) else ""
            if proj == 2:
                if np.isfinite(r.lc):
                    lrows.append(f"{r.lc:.4f}{cvs}")
            elif proj == 0:
                lrows.append(f"{r.true:.4f}{cvs}")
            else:
                ang = r.cang if np.isfinite(r.cang) else 0.0
                lrows.append(f"{r.true:.4f} {ang:.2f}{cvs}")
    if proj == 2:
        lv = L["lc"].dropna()
    else:
        lv = L["true"].dropna() if len(L) else pd.Series(dtype=float)
    nl = len(lrows)
    mtl = float(lv.mean()) if nl else 0.0
    mtl_se = float(lv.std(ddof=1) / math.sqrt(nl)) if nl > 1 else 0.0
    sd = float(lv.std(ddof=1)) if nl > 1 else 0.0
    sd_se = sd / math.sqrt(2 * (nl - 1)) if nl > 1 else 0.0
    age, age_se = (S["central"], S["central_se"]) if o.get("age", "central") == "central" else (S["pooled"], S["pooled_se"])
    name = str(m.get("Sample") or STATE["sheet"]).replace(" ", "_")
    lines = [
        name,
        f"{X:g} {Y:g} {Z:g}",
        f"{len(tt)} {nl} {len(k)} {zeta:.6g} {rho_d:.6g} {nd:.6g}",
        f"{int(o.get('anneal', 105))}",
        f"{ccode} {cval:.4f} {cerr:.4f}",
        f"{int(o.get('l0_code', 1))} {float(o.get('l0') or 16.3):.4f}",
        f"{proj}",
        f"{int(o.get('cf', 0))}",
        f"{ecode}",
    ]
    lines += [f"{a:g} {b:g} {cc:g} {dd:g}" for a, b, cc, dd in tt]
    lines += [f"{float(o.get('ptemp', 20)):g} {float(o.get('dptemp', 10)):g}",
              f"{age:.3f} {age_se:.3f}",
              f"{mtl:.3f} {mtl_se:.4f}",
              f"{sd:.3f} {sd_se:.4f}"]
    lines += [f"{int(r.ns)} {r.Ni:.4f}" for r in k.itertuples()]
    lines += lrows
    lines += ["0"]                                           # no (U-Th)/He ages
    text = "\n".join(lines) + "\n"
    diag = dict(K=K, zeta=zeta, rho_d=rho_d, nd=nd, n=len(k), nl=nl, age_check_maxdev_pct=100 * dev,
                ni_ratio_median=float(np.median(mis)), ni_ratio_min=float(mis.min()), ni_ratio_max=float(mis.max()),
                err_dev_median_pct=float(np.median(np.abs(edev))), err_dev_max_pct=float(np.max(np.abs(edev))),
                etch_code=ecode, comp_code=ccode, comp_value=cval, name=name)
    return _j(dict(text=text, diag=diag))


def qtqt_zip(cfg_json, excl_json, opts_json="{}"):
    """QTQt files for every valid sheet (each with its own grain/length selection) in one zip."""
    import zipfile
    cur = STATE["sheet"]
    cfg = json.loads(cfg_json)
    excl = json.loads(excl_json)
    buf = io.BytesIO()
    names, errs = [], []
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for s_ in STATE["sheets"]:
            if not s_["ok"]:
                continue
            try:
                select_sample(s_["name"])
                cc = dict(cfg)
                cc["excluded"] = excl.get(s_["name"], STATE["grains"].loc[STATE["grains"]["bad"], "id"].tolist())
                cc["lexcluded"] = cfg.get("lex_by_sheet", {}).get(s_["name"], [])
                compute(cc)
                r = json.loads(qtqt_file(opts_json, cfg.get("meta_by_sheet", {}).get(s_["name"], {})))
                fn = f"{r['diag']['name']}_QTQt.txt"
                zf.writestr(fn, r["text"])
                names.append(fn)
            except Exception as ex:
                errs.append(f"{s_['name']}: {ex}")
    if cur:
        select_sample(cur)
        cc = dict(cfg)
        cc["excluded"] = excl.get(cur, [])
        cc["lexcluded"] = cfg.get("lex_by_sheet", {}).get(cur, [])
        compute(cc)
    return _j(dict(zip=base64.b64encode(buf.getvalue()).decode(), files=names, errors=errs))


EB_DEFAULTS = dict(lab="", analyst="", instrument="", funding="", literature="", batch="", method="Digital",
                   software="FastTracks", algorithm="", unc="1 sigma", etch_time=20.0, etch_temp=21.0,
                   track_type="Confined Track", include_removed=False, binned=True, props=True, mount="", cf=False)

# EarthBank FT field formats (FTDataPoint_Tables.xlsx): technical name -> (length, precision); precision = decimals.
EB_FMT = {
    "dp": dict(noOfGrains=(3, 0), area=(10, 9), rhod=(8, 6), nd=(4, 0), rhoS=(8, 6), ns=(4, 0), rhoi=(8, 6), ni=(4, 0),
               uCont=(8, 2), uStandardDeviation=(8, 2), uCaRatio=(6, 5), uCaRatioStandardDeviation=(6, 5),
               dPar=(3, 2), dParStandardError=(3, 2), dParNumTotal=(5, 0), dPer=(3, 2), dPerStandardError=(3, 2),
               dPerNumTotal=(5, 0), rmr0=(6, 5), rmr0StandardDeviation=(6, 5), kParameter=(6, 5),
               kParameterStandardDeviation=(6, 5), chi2pct=(4, 1), dispersion=(3, 2), meanAgeMa=(5, 1),
               meanUncertaintyMa=(5, 1), centralAgeMa=(5, 1), centralAgeUncertaintyMa=(5, 1), pooledAgeMa=(5, 1),
               pooledAgeUncertaintyMa=(5, 1), popAgeMa=(5, 1), popAgeUncertaintyMa=(5, 1), mtl=(4, 2), mtl1se=(4, 2),
               nTracks=(3, 0), stdDevMu=(3, 1), etchingTime=(6, 0), etchingTemp=(4, 1), zetaCalibration=(4, 1),
               zetaUncertainty=(3, 1), etchableRange=(4, 2), qEfficiencyFactor=(3, 2)),
    "count": dict(area=(10, 9), rhoS=(8, 6), ns=(4, 0), rhoi=(8, 6), ni=(4, 0), dPar=(3, 2), dParUncertainty=(3, 2),
                  dParNum=(5, 0), dPer=(3, 2), dPerUncertainty=(3, 2), dPerNum=(5, 0)),
    "single": dict(etchingTime=(6, 0), uCont=(8, 2), uUncertainty=(8, 2), uCaRatio=(6, 5), uCaRatioUncertainty=(6, 5),
                   rmr0=(6, 5), kParameter=(6, 5), ageMa=(5, 1), ageUncertaintyMa=(5, 1)),
    "lens": dict(etchingTime=(6, 0), apparentLength=(4, 2), correctedZDepth=(4, 2), trackLength=(4, 2), azimuth=(5, 2),
                 dip=(4, 2), cAxisAngle=(4, 2), cAxisCorrectedLength=(4, 2), dPar=(3, 2), dParUncertainty=(3, 2),
                 dParNum=(5, 0), dPer=(3, 2), dPerUncertainty=(3, 2), dPerNum=(5, 0), rmr0=(6, 5), kParameter=(6, 5)),
    "binned": dict(dict(etchingTime=(6, 0), dParAvg=(3, 2), dParError=(3, 2), dParNumTotal=(5, 0), dPer=(3, 2),
                        dPerError=(3, 2), dPerNumTotal=(5, 0)), **{f"i{i}x{i + 1}": (2, 0) for i in range(20)}),
}
# controlled vocabularies, spelled as in the upload template's Lookup Table
EB_LISTS = dict(
    unc=["1 sigma", "2 sigma", "95% confidence", "1 standard error", "2 standard error", "Other", "Unknown"],
    method=["Digital", "Manual", "Unknown"], software=["FastTracks", "Other", "Unknown"],
    algorithm=["Coincidence Mapping", "AI-Track-tive", "None", "Other", "Unknown"],
    track=["Confined Track", "TINT", "TINCLE", "Semi-track", "Unknown"],
    etchant=["10% HNO3", "2% HNO3", "2.5% HNO3", "5.5M HNO3", "5% HNO3", "5M HNO3", "6.5% HNO3", "6M HCl", "7% HNO3",
             "HF-HNO3-HCl-H2O (1:2:3:6)", "HNO3 (unknown molarity)", "NaOH", "NaOH-KOH eutectic", "Saturated NaOH",
             "Other", "Unknown"],
    mineral=["Apatite", "Zircon", "Titanite", "Monazite", "Glass"],
)
EB_TRACK_MAP = {"t": "TINT", "tint": "TINT", "c": "TINCLE", "tincle": "TINCLE", "s": "Semi-track", "semi": "Semi-track",
                "semi-track": "Semi-track", "semitrack": "Semi-track", "confined": "Confined Track",
                "confined track": "Confined Track", "unknown": "Unknown"}


def _eb_num(v):
    try:
        v = float(v)
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def _eb_first_num(v):
    """First number in a metadata string such as '20s' or '21C'."""
    import re
    m_ = re.search(r"[-+]?\d+(?:\.\d+)?", str(v or ""))
    return float(m_.group()) if m_ else None


def _eb_date(v):
    if v in (None, ""):
        return None
    try:
        return pd.to_datetime(v, dayfirst=True).to_pydatetime()
    except Exception:
        return str(v)


def _eb_format(kind, rec, warn):
    """Round each numeric field to its EarthBank precision; note values with more integer digits than length allows."""
    fmt = EB_FMT.get(kind, {})
    for k, v in list(rec.items()):
        if k not in fmt or v is None or isinstance(v, str):
            continue
        L_, P_ = fmt[k]
        v = float(v)
        rec[k] = int(round(v)) if P_ == 0 else round(v, P_)
        ndig = len(str(int(abs(round(v, P_))))) if abs(v) >= 1 else 0
        if ndig > L_ - P_:
            w = warn.setdefault(k, [0, L_, P_, v])
            w[0] += 1
            w[3] = max(w[3], abs(v))
    return rec


def _eb_lambda(c):
    ld = "Jaffey et al. (1971)" if abs(c["ld"] - 1.55125e-10) < 1e-15 else "Other"
    lf = c["lf"]
    if abs(lf - 8.46e-17) < 5e-20:
        lfn = "Spadavecchia & Hahm (1967)"
    elif 7.9e-17 <= lf <= 8.7e-17:
        lfn = "Holden & Hoffman (2000)"                      # 7.9–8.7e-17 /yr; 8.52e-17 is the usual value
    else:
        lfn = "Other"
    return ld, lfn


def _eb_sample_rows(o, meta_over=None):
    """EarthBank rows (dicts keyed by technical names) for the currently computed sample."""
    R = STATE["res"]
    S, c, g, L, Lrm = R["S"], R["c"], R["g"], R["L"], R.get("Lrm")
    m = _meta(meta_over or "{}")
    key = str(m.get("Sample") or STATE["sheet"]).strip()
    unc = o.get("unc") or "1 sigma"
    k = g[g["incl"]]
    rm = g[~g["incl"]]
    n_dp = int(k["dpar"].notna().sum())
    meas_rmr0 = k["rmr0"].notna().any()
    rmr0v = k["rmr0"].where(k["rmr0"].notna(), k["rmr0D"])
    if c["rmr0model"] == "1999":
        rmr0eq = "Carlson et al., 1999"
    else:
        rmr0eq = "Ketcham et al., 2007 (chemistry)" if meas_rmr0 else "Ketcham et al., 2007 (Dpar)"
    calibrated = c.get("xi_mode") == "calibrated" and bool(c.get("xi_cal"))
    removed_txt = "; ".join(f"{r.id} ({r.reason})" if str(r.reason or "").strip() else str(r.id) for r in rm.itertuples())
    comment = (f"LA-ICP-MS {'ζ-calibrated' if calibrated else 'absolute'} ξ method (Hasebe et al. 2004), ξ = {S['xi']:.4e} yr cm² ppm"
               + ("" if calibrated else f", R = {S['R_mean']:.3f} µm") + f"; central age {c['ca_method']}; "
               f"{len(rm)} grain(s) removed from the age" + (f": {removed_txt}" if removed_txt else "") +
               (f"; {int(S.get('l_excluded', 0))} length(s) removed" if S.get("l_excluded") else ""))
    lv = L["true"].dropna() if len(L) else pd.Series(dtype=float)
    et = _eb_first_num(m.get("Etch Time"))
    etmp = _eb_first_num(m.get("Etch Temp"))
    et = et if et is not None else _eb_num(o.get("etch_time"))
    etmp = etmp if etmp is not None else _eb_num(o.get("etch_temp"))
    lam, lamf = _eb_lambda(c)
    ages = k["age"]
    xi_err = float(c.get("xi_err") or 0)
    etch = c["etchant"] if c["etchant"] in EB_LISTS["etchant"] else "Other"
    mineral = c["mineral"] if c["mineral"] in EB_LISTS["mineral"] else None
    dp = dict(
        datapointName=key, sampleName=key, description=m.get("Rock") or None, literature=o.get("literature") or None,
        instrumentName=o.get("instrument") or None, laboratory=(o.get("lab") or m.get("Lab") or DEFAULT_LAB),
        analyst=o.get("analyst") or m.get("Analyst") or None, funding=o.get("funding") or None,
        analysisDate=_eb_date(m.get("Date")), mineral=mineral, batchID=o.get("batch") or None,
        ftCharacterisationMethod=o.get("method") or None, ftAnalyticalSoftware=o.get("software") or None,
        ftAnalyticalAlgorithm=o.get("algorithm") or None, ftUDeterminationTechnique="LA-ICP-MS",
        noOfGrains=int(S["n"]), area=_eb_num(S["area_tot"]),
        rhoS=_eb_num(S["ns_tot"] / S["area_tot"]) if S["area_tot"] else None, ns=int(S["ns_tot"]),
        uCont=_eb_num(S["U_mean"]), uStandardDeviation=_eb_num(S["U_sd"]),
        dPar=_eb_num(S["dpar_mean"]), dParStandardError=_eb_num(S["dpar_sd"] / math.sqrt(n_dp)) if n_dp > 1 else None,
        dParNumTotal=n_dp or None,
        rmr0=_eb_num(rmr0v.mean()), rmr0StandardDeviation=_eb_num(rmr0v.std(ddof=1)) if rmr0v.notna().sum() > 1 else None,
        kParameter=_eb_num(1.04 - rmr0v.mean()), kParameterStandardDeviation=_eb_num(rmr0v.std(ddof=1)) if rmr0v.notna().sum() > 1 else None,
        rmr0Equation=rmr0eq, chi2pct=_eb_num(S["p"]), dispersion=_eb_num(S["disp"] / 100),
        ftAgeEquation="Zeta-Calibration for Direct U Determination" if calibrated else "Absolute Dating via Direct U Determination",
        meanAgeMa=_eb_num(ages.mean()), meanUncertaintyMa=_eb_num(ages.std(ddof=1) / math.sqrt(len(ages))) if len(ages) > 1 else None,
        centralAgeMa=_eb_num(S["central"]), centralAgeUncertaintyMa=_eb_num(S["central_se"]),
        pooledAgeMa=_eb_num(S["pooled"]), pooledAgeUncertaintyMa=_eb_num(S["pooled_se"]),
        ageUncertaintyType="1 sigma", ageComment=comment,
        mtl=_eb_num(S["mtl"]) if len(lv) else None, mtl1se=_eb_num(S["mtl_se"]) if len(lv) > 1 else None,
        nTracks=int(len(lv)) or None, stdDevMu=_eb_num(S["mtl_sd"]) if len(lv) > 1 else None,
        etchant=etch, etchingTime=et, etchingTemp=etmp,
        # Vermeesch (2017) Eq. 7: t = ln(1 + ½λζρs/U)/λ, so ζ = 2ξ (yr cm², U in ppm)
        zetaCalibration=_eb_num(2 * S["xi"]) if calibrated else None,
        zetaUncertainty=_eb_num(2 * S["xi"] * xi_err / 100) if calibrated and xi_err > 0 else None,
        zetaUncertaintyType="1 sigma" if calibrated and xi_err > 0 else None,
        etchableRange=None if calibrated else _eb_num(S["R_mean"]), lambda_=lam,
        lambdaF=None if calibrated else lamf, qEfficiencyFactor=None if calibrated else _eb_num(c["q"]),
        cfIrradiation="Yes" if o.get("cf") else "No",
    )
    dp["lambda"] = dp.pop("lambda_")
    mount = o.get("mount") or None
    grains = pd.concat([k, rm]) if o.get("include_removed") else k
    count, single = [], []
    for r in grains.itertuples():
        out = "" if r.incl else f"Removed from the sample age{': ' + str(r.reason) if str(r.reason or '').strip() else ''}"
        note = "; ".join(x for x in (str(r.note or "").strip() if str(r.note) != "nan" else "", out) if x) or None
        count.append(dict(datapointName=key, grainName=str(r.id), area=_eb_num(r.area),
                          rhoS=_eb_num(r.ns / r.area) if r.area else None, ns=int(r.ns) if _eb_num(r.ns) is not None else None,
                          dPar=_eb_num(r.dpar), dParUncertainty=_eb_num(r.dpar_sd),
                          uncertaintyType="1 sigma" if _eb_num(r.dpar_sd) is not None else None, comment=note))
        rv = r.rmr0 if _eb_num(r.rmr0) is not None else r.rmr0D
        single.append(dict(datapointName=key, grainName=str(r.id), mountID=mount, etchingTime=et,
                           uCont=_eb_num(r.u), uUncertainty=_eb_num(r.sU),
                           uUncertaintyType=("1 standard error" if c["uerr"] in ("2se", "1se") else "1 sigma") if _eb_num(r.sU) is not None else None,
                           rmr0=_eb_num(rv), kParameter=_eb_num(1.04 - rv) if _eb_num(rv) is not None else None,
                           ageMa=_eb_num(r.age), ageUncertaintyMa=_eb_num(r.age_se),
                           ageUncertaintyType="1 sigma" if _eb_num(r.age) is not None else None, comment=note))
    lens = []
    Ls = [(L, "")]
    if o.get("include_removed") and Lrm is not None and len(Lrm):
        Ls.append((Lrm, "removed"))
    tdef = o.get("track_type") or "Confined Track"
    for LL, flag in Ls:
        for r in LL.itertuples():
            tt = EB_TRACK_MAP.get(str(r.type).strip().lower(), tdef) if o.get("track_map", True) else tdef
            rv = _eb_num(getattr(r, "rmr0D", None))
            why = str(getattr(r, "lreason", "") or "")
            cm = "; ".join(x for x in (str(r.lnote).strip() if str(r.lnote) not in ("nan", "None") else "",
                                       ("Removed from the MTL" + (f": {why}" if why and why != "nan" else "")) if flag else "") if x) or None
            lens.append(dict(datapointName=key, grainName=str(r.lid), trackID=str(int(r.lno)) if _eb_num(r.lno) is not None else None,
                             trackType=tt, mountID=mount, etchingTime=et, apparentLength=_eb_num(r.length),
                             correctedZDepth=_eb_num(r.zdepth), trackLength=_eb_num(r.true), azimuth=_eb_num(r.azimuth),
                             dip=_eb_num(r.dip), cAxisAngle=_eb_num(r.cang), cAxisCorrectedLength=_eb_num(r.lc),
                             dPar=_eb_num(r.ldpar), dParUncertainty=_eb_num(r.ldpar_sd),
                             uncertaintyType="1 sigma" if _eb_num(r.ldpar_sd) is not None else None,
                             rmr0=rv, kParameter=_eb_num(1.04 - rv) if rv is not None else None, comment=cm))
    binned = []
    if o.get("binned", True) and len(lv):
        h = np.histogram(lv.clip(0, 19.999), bins=np.arange(0, 21))[0]
        b = dict(datapointName=key, mountID=mount, etchingTime=et)
        b.update({f"i{i}x{i + 1}": int(h[i]) for i in range(20)})
        ld = L["ldpar"].dropna()
        b.update(dParAvg=_eb_num(ld.mean()) if len(ld) else None,
                 dParError=_eb_num(ld.std(ddof=1) / math.sqrt(len(ld))) if len(ld) > 1 else None,
                 dParNumTotal=int(len(ld)) or None, uncertaintyType="1 standard error" if len(ld) > 1 else None,
                 comment="Not c-axis projected")
        binned.append(b)
    props = []
    if o.get("props", True):
        for nm, v in (("IGSN", m.get("IGSN")), ("Latitude", m.get("Lat")), ("Longitude", m.get("Long")),
                      ("Elevation [m]", m.get("Elevation")), ("Rock type", m.get("Rock")),
                      ("FT age type reported", "Central" if S.get("chi_pass") is False else "Central (pooled also given)"),
                      ("c-Axis Corrected MTL [µm]", _eb_num(round(S["lc_mean"], 2)) if _eb_num(S.get("lc_mean")) else None),
                      ("c-Axis Corrected MTL Standard Error [µm]", _eb_num(round(S["lc_se"], 2)) if _eb_num(S.get("lc_se")) else None),
                      ("c-Axis Corrected MTL Standard Deviation [µm]", _eb_num(round(S["lc_sd"], 1)) if _eb_num(S.get("lc_sd")) else None),
                      ("c-Axis projection", f"Ketcham et al. (2007a), {S.get('cproj_label', '')}" if S.get("lc_n") else None),
                      ("Mean eU [ppm] (U + 0.238Th + 0.0012Sm)", _eb_num(round(S["eU_mean"], 2)) if _eb_num(S.get("eU_mean")) else None),
                      ("Mean Th [ppm]", _eb_num(round(S["Th_mean"], 2)) if _eb_num(S.get("Th_mean")) else None),
                      ("Mean Cl [wt%]", _eb_num(round(S["cl_mean"], 3)) if _eb_num(S.get("cl_mean")) else None),
                      ("ξ [yr cm² ppm]", round(S["xi"], 3)), ("ζ IsoplotR (200ξ) [Ma µm² ppm]", round(S["zeta_isoplotr"], 1)),
                      ("R [µm]", round(S["R_mean"], 3)), ("R mode", c["r_mode"]),
                      ("λd [1/yr]", c["ld"]), ("λf [1/yr]", c["lf"]), ("q", c["q"]), ("d [g/cm³]", c["d"]), ("M [g/mol]", c["M"]),
                      ("Central age method", c["ca_method"]), ("Pooled age error", c["pooled_err"]),
                      ("Input U error type", c["uerr"]), ("U standard", m.get("Primary Std.")),
                      ("Secondary U standard", m.get("Sec. Std.")), ("Spot size [µm]", m.get("Spot Size")),
                      ("Grains removed from age", removed_txt or "none"),
                      ("Lengths removed from MTL", int(S.get("l_excluded", 0)))):
            if v not in (None, "") and not (isinstance(v, float) and not np.isfinite(v)):
                props.append(dict(datapointName=key, propName=nm, propValue=v if isinstance(v, str) else float(v)))
    return dict(dp=dp, count=count, single=single, lens=lens, binned=binned, props=props)


def earthbank_xlsx(cfg_json, excl_json, opts_json="{}", template_path="", only_current=False):
    """Fill the EarthBank FT Datapoint upload template for every valid sheet (each with its own grain and length
    removals and metadata edits): one datapoint row per sample, single-grain count + age rows, length rows, binned
    lengths and props. Numbers are rounded to EarthBank's precision (FTDataPoint_Tables)."""
    import openpyxl
    o = dict(EB_DEFAULTS)
    o.update(json.loads(opts_json) if isinstance(opts_json, str) else (opts_json or {}))
    cfg = json.loads(cfg_json)
    excl = json.loads(excl_json)
    cur = STATE["sheet"]
    rows, errs, names = [], [], []
    sheets = [s for s in STATE["sheets"] if s["ok"]]
    if only_current:
        sheets = [s for s in sheets if s["name"] == cur]
    for s_ in sheets:
        try:
            select_sample(s_["name"])
            cc = dict(cfg)
            cc["excluded"] = excl.get(s_["name"], STATE["grains"].loc[STATE["grains"]["bad"], "id"].tolist())
            cc["lexcluded"] = cfg.get("lex_by_sheet", {}).get(s_["name"], [])
            compute(cc)
            r = _eb_sample_rows(o, cfg.get("meta_by_sheet", {}).get(s_["name"], {}))
            if r["dp"]["datapointName"] in names:
                r["dp"]["datapointName"] = f"{r['dp']['datapointName']}_{s_['name']}"
                for kk in ("count", "single", "lens", "binned", "props"):
                    for row in r[kk]:
                        row["datapointName"] = r["dp"]["datapointName"]
            names.append(r["dp"]["datapointName"])
            rows.append(r)
        except Exception as ex:
            errs.append(f"{s_['name']}: {ex}")
    if cur:
        select_sample(cur)
        cc = dict(cfg)
        cc["excluded"] = excl.get(cur, [])
        cc["lexcluded"] = cfg.get("lex_by_sheet", {}).get(cur, [])
        compute(cc)
    if not rows:
        raise ValueError("No samples could be calculated. " + "; ".join(errs))
    warn = {}
    for r in rows:
        _eb_format("dp", r["dp"], warn)
        for kk in ("count", "single", "lens", "binned"):
            for rec in r[kk]:
                _eb_format(kk, rec, warn)
    wb = openpyxl.load_workbook(template_path)
    plan = (("FT Datapoints", "dp", 4, 5), ("FTCountData", "count", 4, 5), ("FTSingleGrain", "single", 4, 5),
            ("FTLengthData", "lens", 4, 5), ("FTBinnedLengthData", "binned", 4, 5), ("Datapoint Props", "props", 1, 2))
    counts = {}
    for sheet, kk, hrow, first in plan:
        if sheet not in wb.sheetnames:
            continue
        ws = wb[sheet]
        cols = {ws.cell(hrow, j).value: j for j in range(1, ws.max_column + 1) if ws.cell(hrow, j).value}
        i = first
        for r in rows:
            recs = [r[kk]] if kk == "dp" else r[kk]
            for rec in recs:
                for name, v in rec.items():
                    if name in cols and v is not None:
                        cell = ws.cell(i, cols[name], v)
                        if name == "analysisDate" and not isinstance(v, str):
                            cell.number_format = "yyyy-mm-dd"
                i += 1
        counts[sheet] = i - first
    buf = io.BytesIO()
    wb.save(buf)
    warnings = [f"{k}: {v[0]} value(s) exceed EarthBank length {v[1]}, precision {v[2]} (largest {v[3]:.4g})"
                for k, v in sorted(warn.items())]
    return _j(dict(xlsx=base64.b64encode(buf.getvalue()).decode(), samples=names, counts=counts, errors=errs,
                   warnings=warnings))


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
            cc["lexcluded"] = cfg.get("lex_by_sheet", {}).get(s["name"], [])
            compute(cc)
            rows.append(json.loads(pooled_row("{}")))
        except Exception as ex:
            errs.append(f"{s['name']}: {ex}")
    if cur:
        select_sample(cur)
        cc = dict(cfg)
        cc["excluded"] = excl.get(cur, [])
        cc["lexcluded"] = cfg.get("lex_by_sheet", {}).get(cur, [])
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
        ccnt = ([""] * 7 + ["c-proj."] + S.get("lc_hist", [""] * 20) +
                ["", _fnum(S.get("lc_mean"), "{:.2f}"), _fnum(S.get("lc_se"), "{:.2f}"), _fnum(S.get("lc_sd"), "{:.2f}"),
                 S.get("lc_n", ""), "", "", ""]) if S.get("lc_n") else []
        nrow = max(len(df), len(lens))
        df = df.reindex(range(nrow)).fillna("")
        df[23] = pd.Series(lens).reindex(range(nrow)).fillna("")
        df[24] = pd.Series(cnts).reindex(range(nrow)).fillna("")
        if ccnt:
            df[25] = pd.Series(ccnt).reindex(range(nrow)).fillna("")

    var = pd.DataFrame({
        "Variable": ["M[238U]", "N₀", "d", "R", "q", "λd", "λf", "____", "ξ", "ζ (IsoplotR: ppm, µm², Ma)"],
        "Value": [c["M"], c["No"], c["d"], round(S["R_mean"], 4), c["q"], c["ld"], c["lf"], "", f"{S['xi']:.4e}", f"{S['zeta_isoplotr']:.4e}"],
        "Unit": ["g/mol", "1/mol", "g/cm³", "µm", "—", "1/yr", "1/yr", "", "yr cm² ppm", "Ma µm² ppm"],
        "Comment": ["Molar mass 238U", "Avogadro's number", "Mineral density",
                    "Etchable range of one fission fragment (≈ half the unannealed confined track length): " + S["r_note"],
                    "Detection (etching/counting) efficiency", "Total 238U decay constant", "238U spontaneous fission decay constant",
                    "", "Aggregate factor ξ = M238U/(λf·N₀·d·R·q·1e-6) (Hasebe et al., 2004)",
                    "ζ to enter in IsoplotR (LA-ICP-MS, U in ppm, A in µm², ages in Ma; U errors as 2σ → ierr=2): ζ = 200·ξ"],
    })
    notes = pd.DataFrame({"Setting": [
        "Central age method", "Pooled age 1σ", "U uncertainty column", "ξ systematic error (%)", "rmr0 from Dpar",
        "rmr0 capped at 0.84", "eCl model", "Lengths marked Bad? excluded", "[U] treated as total U (238U abundance)",
        "R", "c-axis projection", "Calculator version", "Created"],
        "Value": [
        "Galbraith (2005) eq. 6.9 (as IsoplotR)" if c["ca_method"] != "legacy" else "Legacy Newton–Raphson (original sheet)",
        "Poisson ΣNs + U errors" if c["pooled_err"] == "poisson" else "Legacy weighted scatter of single-grain ages",
        "2SE (halved)" if c["uerr"] == "2se" else "1SE", c["xi_err"], f"{c['etchant']}, {ref07}", c["cap084"],
        f"Ketcham {c['eclmodel']}", c["lbad_exclude"], bool(c.get("u_total")), S["r_note"],
        f"Ketcham et al. (2007a), {S.get('cproj_label', '–')}", VERSION, _dt.datetime.now().strftime("%Y-%m-%d %H:%M")]})

    buf = io.BytesIO()
    with pd.ExcelWriter(buf, engine="xlsxwriter",
                        engine_kwargs={"options": {"strings_to_urls": False, "strings_to_formulas": False}}) as w:
        df.to_excel(w, sheet_name="Summary", header=False, index=False)
        removed_table(R).to_excel(w, sheet_name="Removed_Grains", index=False)
        var.to_excel(w, sheet_name="Variables", index=False)
        notes.to_excel(w, sheet_name="Settings", index=False)
        single_grain_table(R, dec + 2).to_excel(w, sheet_name="Single_Grain_Body", index=False)
        if len(L):
            raw_l = L[["lid", "lno", "type", "length", "zdepth", "true", "azimuth", "dip", "cang", "lc", "ldpar", "ldpar_sd", "lnote"]].copy()
            raw_l.columns = ["Length ID", "Length No", "Type", "Length", "z-depth", "True Length", "Azimuth", "Dip", "C-angle",
                             "lc,mod (c-axis projected)", "L-Dpar", "L-Dpar_std", "L-Note"]
            raw_l.to_excel(w, sheet_name="Raw_Length_Data", index=False)
            dmq = float(np.nanmean(k["dpar"])) if k["dpar"].notna().any() else 0.0
            q = pd.DataFrame({"Ns": k["ns"].astype(int).values, "ICPMS age (Ma)": k["age"].round(3).values,
                              "1σ (Ma)": k["age_se"].round(3).values, "Dpar": k["dpar"].fillna(dmq).values})
            l2 = pd.DataFrame({"length": L["true"].values, "angle": L["cang"].fillna(0).values,
                               "Dpar ": L["ldpar"].fillna(dmq).values})
            pd.concat([q, pd.DataFrame({"": [""] * len(q)}), l2], axis=1).to_excel(w, sheet_name="QTQt_Copy_Paste", index=False)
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
