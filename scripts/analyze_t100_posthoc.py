"""Post hoc diagnostics of the common-grid series (written AFTER the runs were seen; the estimator fixed
beforehand is scripts/analyze_t100.py and is not changed here).  Same window (40,100] and same responses.

  calibration   V=0: MPS forward and reverse responses against the exact Gaussian values stored in each run file
  interaction   V=2J: forward response against V=0 at the same chi, reverse response against the exact V=0 value,
                Delta_V = ln r(V=2J) - ln r(V=0) at the same chi
  increments    ln r per site between neighbouring lengths
Writes results/beyond_nn.json["t100_posthoc"]."""
import json, sys, numpy as np

RUNS, KAP, LS, CHIS = "results/beyond_nn_runs", 0.05, [12, 16, 20], [128, 192, 256]


def load(L, V, c, chi, dt=0.05):
    return json.load(open(f"{RUNS}/L{L}_V{V}_{c}_k{KAP}_chi{chi}_dt{dt}_t100.json"))


def resp(L, V, chi, dt=0.05):
    """window means of dQf and dQr"""
    T = {c: {round(x["t"], 6): x for x in load(L, V, c, chi, dt)["trace"] if 40 + 1e-6 < x["t"] <= 100 + 1e-6} for c in ("f", "r", "iso")}
    ts = sorted(T["f"]); assert len(ts) == 30
    return (float(np.mean([-(T["f"][t]["ER"] - T["iso"][t]["ER"]) for t in ts])),
            float(np.mean([-(T["r"][t]["EL"] - T["iso"][t]["EL"]) for t in ts])))


def exact(L):
    g = {c: load(L, 0.0, c, 256)["gauss"] for c in ("f", "r", "iso")}
    return -(g["f"]["R"]["E"] - g["iso"]["R"]["E"]), -(g["r"]["L"]["E"] - g["iso"]["L"]["E"])


out = dict(calibration={}, interaction={}, increments={}, dt_check={})
for L in LS:
    gf, gr = exact(L)
    out["calibration"][str(L)] = dict(exact_dQf=gf, exact_dQr=gr, exact_ln=float(np.log(gf / gr)))
    for chi in CHIS:
        f0, r0 = resp(L, 0.0, chi); f2, r2 = resp(L, 2.0, chi)
        out["calibration"][str(L)][str(chi)] = dict(dQf_rel=f0 / gf - 1, dQr_rel=r0 / gr - 1, dln=float(np.log(f0 / r0) - np.log(gf / gr)))
        out["interaction"].setdefault(str(chi), {})[str(L)] = dict(
            dQf_V2=f2, dQr_V2=r2, dQf_vs_V0=f2 / f0 - 1, dQf_vs_exact=f2 / gf - 1, dQr_vs_V0=r2 / r0 - 1, dQr_vs_exact=r2 / gr - 1,
            delta_V=float(np.log(f2 / r2) - np.log(f0 / r0)))
    f, r = resp(L, 2.0, 192); fh, rh = resp(L, 2.0, 192, 0.025)
    out["dt_check"][str(L)] = dict(dQf_rel=fh / f - 1, dQr_rel=rh / r - 1, dln=float(np.log(fh / rh) - np.log(f / r)))
for V in (0.0, 2.0):
    for chi in CHIS:
        l = {L: float(np.log(np.divide(*resp(L, V, chi)))) for L in LS}
        out["increments"][f"V{V}_chi{chi}"] = {"12-16": (l[16] - l[12]) / 4, "16-20": (l[20] - l[16]) / 4}

print("V=0 calibration (MPS/exact - 1):  L, chi, dQf, dQr, ln r - exact")
for L in LS:
    for chi in CHIS:
        c = out["calibration"][str(L)][str(chi)]; print(f"  {L:3d} {chi:4d}  {c['dQf_rel']:+.2%}  {c['dQr_rel']:+.2%}  {c['dln']:+.4f}")
print("V=2J:  chi, L, dQf vs V=0 (same chi), dQr vs exact V=0, Delta_V (same chi)")
for chi in CHIS:
    for L in LS:
        c = out["interaction"][str(chi)][str(L)]; print(f"  {chi:4d} {L:3d}  {c['dQf_vs_V0']:+.1%}  {c['dQr_vs_exact']:+.1%}  {c['delta_V']:+.3f}")
print("increments of ln r per site (exact %.4f):" % (2 * np.log((1 + KAP / 2) / (1 - KAP / 2))))
for k, v in out["increments"].items(): print(f"  {k}: 12-16 {v['12-16']:.4f}   16-20 {v['16-20']:.4f}")
if "--write" in sys.argv:
    res = json.load(open("results/beyond_nn.json")); res["t100_posthoc"] = out
    json.dump(res, open("results/beyond_nn.json", "w"), indent=1, default=float)
