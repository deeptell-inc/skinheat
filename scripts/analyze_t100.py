"""Slope of ln(dQf/dQr) against L at kappa=0.05 from the common-grid series
(results/beyond_nn_runs/*_t100.json: dt=0.05, SVD, t<=100, no early stop).

The estimator below was fixed before any of these runs had finished:
  window        t in (40, 100]: 30 samples at spacing 2/J, the same grid for f, r and iso
  response      dQf(t) = -(ER_f - ER_iso), dQr(t) = -(EL_r - EL_iso); estimate = window mean; ln r = ln(dQf/dQr)
  statistical   standard error of ln r over 6 block means (blocks of 10/J)
  stationarity  ln r of the first half (40,70] against the second half (70,100]
  slope         weighted least squares of ln r on L = 12, 16, 20
  chi term      |slope(256) - slope(192)|; the series counts as converged in chi only if this step is smaller than
                |slope(192) - slope(128)| or lies within twice its own statistical error
  dt term       |slope(chi=192, dt=0.05) - slope(chi=192, dt=0.025)| at V=2
  calibration   |slope of the V=0 MPS series - exact slope| at chi=256
  total         quadrature of statistical, chi, dt and calibration terms
The exact slope is 2 ln|t_-/t_+|.  Writes results/beyond_nn.json["slope_t100"]; nothing in it is typed by hand."""
import json, os, sys, numpy as np

RUNS, KAP, LS, T0, T1, NB = "results/beyond_nn_runs", 0.05, [12, 16, 20], 40.0, 100.0, 6
EXACT = 2 * np.log((1 + KAP / 2) / (1 - KAP / 2))          # phi = pi/2: t_+- = -J +- kappa/2


def series(L, V, chi, dt=0.05):
    """dQf(t), dQr(t) on the common grid of the window, or None if a run is missing or unfinished."""
    T = {}
    for c in ("f", "r", "iso"):
        fn = f"{RUNS}/L{L}_V{V}_{c}_k{KAP}_chi{chi}_dt{dt}_t100.json"
        if not os.path.exists(fn): return None
        tr = json.load(open(fn))["trace"]
        if tr[-1]["t"] < T1 - 1e-6: return None
        T[c] = {round(x["t"], 6): x for x in tr if T0 + 1e-6 < x["t"] <= T1 + 1e-6}
    ts = sorted(T["f"])
    assert ts == sorted(T["r"]) == sorted(T["iso"]) and len(ts) == 30, (L, V, chi, len(ts))
    f = np.array([-(T["f"][t]["ER"] - T["iso"][t]["ER"]) for t in ts])
    r = np.array([-(T["r"][t]["EL"] - T["iso"][t]["EL"]) for t in ts])
    return f, r


def point(L, V, chi, dt=0.05):
    s = series(L, V, chi, dt)
    if s is None: return None
    f, r = s
    ln = lambda a, b: float(np.log(a.mean() / b.mean()))
    blocks = [ln(fb, rb) for fb, rb in zip(np.split(f, NB), np.split(r, NB))]
    se = float(np.std(blocks, ddof=1) / np.sqrt(NB))
    h1, h2 = ln(f[:15], r[:15]), ln(f[15:], r[15:])
    return dict(dQf=float(f.mean()), dQr=float(r.mean()), ln=ln(f, r), se=se, half1=h1, half2=h2,
                drift=h2 - h1, stationary=bool(abs(h2 - h1) < 4 * se),   # 2 sigma: each half has se*sqrt(2), their difference 2*se
                dQr_min=float(r.min()))


def slope(V, chi, dt=0.05):
    pts = {L: point(L, V, chi, dt) for L in LS}
    if any(p is None for p in pts.values()): return None
    y = np.array([pts[L]["ln"] for L in LS]); s = np.array([pts[L]["se"] for L in LS])
    (a, b), cov = np.polyfit(LS, y, 1, w=1 / s, cov="unscaled")
    chi2 = float((((y - (a * np.array(LS) + b)) / s) ** 2).sum())
    return dict(slope=float(a), slope_se=float(np.sqrt(cov[0, 0])), intercept=float(b), intercept_se=float(np.sqrt(cov[1, 1])),
                chi2_1dof=chi2, points={str(L): pts[L] for L in LS})


out = dict(exact_slope=EXACT, window=[T0, T1], blocks=NB, fits={})
for V in (0.0, 2.0):
    for chi in (128, 192, 256):
        out["fits"][f"V{V}_chi{chi}"] = slope(V, chi)
out["fits"]["V2.0_chi192_dt0.025"] = slope(2.0, 192, 0.025)
F = out["fits"]
for k, v in F.items():
    if v is None: print(f"{k}: incomplete"); continue
    print(f"{k}: slope {v['slope']:.5f} +- {v['slope_se']:.5f}  ({v['slope'] / EXACT - 1:+.2%} of exact)  chi2(1 dof) {v['chi2_1dof']:.2f}")
    for L, p in v["points"].items():
        print(f"    L={L}: ln r = {p['ln']:.4f} +- {p['se']:.4f}  halves {p['half1']:.4f} / {p['half2']:.4f}  stationary={p['stationary']}  min dQr {p['dQr_min']:.2e}")

need = ["V2.0_chi256", "V2.0_chi192", "V2.0_chi128", "V0.0_chi256", "V2.0_chi192_dt0.025"]
if all(F.get(k) for k in need):
    s256, s192, s128 = (F[f"V2.0_chi{c}"] for c in (256, 192, 128))
    stat = s256["slope_se"]
    step_hi, step_lo = abs(s256["slope"] - s192["slope"]), abs(s192["slope"] - s128["slope"])
    chi_ok = bool(step_hi < step_lo or step_hi < 2 * np.hypot(s256["slope_se"], s192["slope_se"]))
    dt_term = abs(s192["slope"] - F["V2.0_chi192_dt0.025"]["slope"])
    cal = abs(F["V0.0_chi256"]["slope"] - EXACT)
    tot = float(np.sqrt(stat ** 2 + step_hi ** 2 + dt_term ** 2 + cal ** 2))
    out["budget"] = dict(slope_V2=s256["slope"], deviation=s256["slope"] / EXACT - 1, stat=stat, chi_step=step_hi, chi_step_lower=step_lo,
                         chi_converged=chi_ok, dt_term=dt_term, calibration=cal, total=tot, total_rel=tot / EXACT,
                         all_stationary=all(p["stationary"] for p in s256["points"].values()),
                         offset_V2_minus_V0=s256["intercept"] - F["V0.0_chi256"]["intercept"])
    b = out["budget"]
    print(f"\nV=2J, chi=256: slope/exact - 1 = {b['deviation']:+.2%}; uncertainty {b['total_rel']:.2%} of the exact slope "
          f"(stat {stat / EXACT:.2%}, chi {step_hi / EXACT:.2%} [previous step {step_lo / EXACT:.2%}, converged={chi_ok}], "
          f"dt {dt_term / EXACT:.2%}, calibration {cal / EXACT:.2%}); stationary={b['all_stationary']}")
else:
    print("\nbudget: waiting for", [k for k in need if not F.get(k)])
if "--write" in sys.argv:
    res = json.load(open("results/beyond_nn.json")); res["slope_t100"] = out
    json.dump(res, open("results/beyond_nn.json", "w"), indent=1, default=float)
