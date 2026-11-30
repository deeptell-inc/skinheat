"""Check the numbers printed in paper/prb/main.tex against the result files and the package.

Every row recomputes a value from raw data (results/*.json, results/beyond_nn_runs/*.json) or from the package,
formats it with a stated rounding rule, and requires the formatted string to appear verbatim in main.tex.
No quoted value is typed into this script, there are no tolerances, and no data point is filtered out unless
the manuscript states the same restriction.  Rounding rules: `r` round to the printed digits, `up` round an
upper bound up (one significant figure, or to the next power of ten), `dn` round a lower bound down.

    python scripts/check_manuscript_numbers.py > paper/prb/number-check.md      (exit status 1 on any failure)
"""
import json, math, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from skinheat import chain_heff, delta_heat, build_chain_with_leads, lead_currents, ness_covariance, entropy_production
from skinheat.transmission import transmissions
from skinheat.model import fermi

TEXFILE = os.path.join(ROOT, "paper", "prb", "main.tex")
if not os.path.exists(TEXFILE):
    sys.exit("paper/prb/main.tex not found: the check cannot run without the manuscript source")
TEX = open(TEXFILE).read()
R = lambda f: json.load(open(os.path.join(ROOT, "results", f)))
DT, BN, TB, DS = R("deltaT_rectification.json"), R("beyond_nn.json"), R("thermal_bulk.json"), R("disorder.json")
rows, fails = [], 0


def sci(x, how="r"):
    """one significant figure in TeX: a\\times10^{b} (or 10^{b} when a = 1)"""
    b = math.floor(math.log10(abs(x))); a = abs(x) / 10 ** b
    a = {"r": round, "up": math.ceil, "dn": math.floor}[how](a - (1e-9 if how == "up" else 0) + (1e-9 if how == "dn" else 0))
    if a == 10: a, b = 1, b + 1
    return (f"10^{{{b}}}" if a == 1 else f"{a}\\times10^{{{b}}}")


def dec(x):
    """upper bound rounded up to a power of ten"""
    return f"10^{{{math.ceil(math.log10(abs(x)) - 1e-12)}}}"


def pin(sec, claim, snippet, value, src):
    """the string generated from the data must be printed in the manuscript"""
    global fails
    ok = snippet in TEX; fails += not ok
    v = ", ".join(f"{x:.6g}" for x in np.atleast_1d(np.array(value, float)))
    rows.append(f"| {sec} | {claim} | `{snippet}` | {v} | {src} | {'OK' if ok else '**FAIL**'} |")


def test(sec, claim, ok, value, src):
    """a statement of the manuscript that is an inequality or an identity"""
    global fails
    fails += not ok
    v = ", ".join(f"{x:.6g}" for x in np.atleast_1d(np.array(value, float)))
    rows.append(f"| {sec} | {claim} | (statement) | {v} | {src} | {'OK' if ok else '**FAIL**'} |")


J = 1.0
inv_xi = lambda k: np.log(abs((-1 - 0.5j * k * np.exp(-1j * np.pi / 2)) / (-1 - 0.5j * k * np.exp(1j * np.pi / 2))))
f2 = lambda xs, n=2: [f"{x:.{n}f}" for x in xs]


def meso(L, k, K, **kw):
    def E(TL, TR):
        m = build_chain_with_leads(L, kappa=k, phi=np.pi / 2, K=K, W=4.0, TL=TL, TR=TR, **kw); return lead_currents(m, ness_covariance(m))
    return E(1.0, 0.5), E(0.5, 1.0), E(0.5, 0.5)


# ================= Sec. II =================
dev = {}; lawdev = []
for K in (10, 80, 160):
    d = []
    for L in (12, 16, 20, 40):
        for k in (0.03, 0.05, 0.1, 0.2):
            f, r, i = meso(L, k, K); mf = -(f["R"]["E"] - i["R"]["E"]); mr = -(r["L"]["E"] - i["L"]["E"])
            d.append(100 * (mf / delta_heat(chain_heff(L, kappa=k), 1.0, 0.5)[0] - 1))
            lawdev.append(abs(np.log(mf / mr) - 2 * (L - 1) * inv_xi(k)))
    dev[K] = d
pin("II C", "K=10: dQf below the wide-band value, range in % over L=12..40, kappa=0.03..0.2", f"${-max(dev[10]):.0f}$--${-min(dev[10]):.0f}\\%$ below the wide-band value for $K=10$", [-max(dev[10]), -min(dev[10])], "package")
pin("II C", "K=80: largest |deviation| in %, rounded up", f"within ${math.ceil(max(abs(x) for x in dev[80]))}\\%$ of it for $K=80$", max(abs(x) for x in dev[80]), "package")
pin("II C", "K=160: dQf above the wide-band value, range in %", f"${min(dev[160]):.0f}$--${max(dev[160]):.0f}\\%$ above it for $K=160$", [min(dev[160]), max(dev[160])], "package")
test("II C / III B", "mesoscopic leads obey the law: max |ln ratio - law| over all 48 cases < 1e-3 (limited by the precision of dQr down to 1e-9)", max(lawdev) < 1e-3, max(lawdev), "package")
rt = []
for L in (10, 20, 40, 80):
    f, r, i = meso(L, 0.3, 40); qf, qr = abs(f["R"]["E"]), abs(r["L"]["E"]); rt.append((qf - qr) / (qf + qr))
pin("II D", "rectification from total currents, kappa=0.3, K=40, L=10,20,40,80", "$" + "$, $".join(f"{x:.3f}" for x in rt[:3]) + f"$ and ${rt[3]:.3f}$ for $L=10$", rt, "package")

# ================= Sec. III, Fig. 1 =================
pin("III B", "threshold (L-1)/xi for R>0.99", f"(L-1)/\\xi>{np.arctanh(0.99):.2f}", np.arctanh(0.99), "atanh(0.99)")
r07 = min(DT["kappa"], key=lambda r: abs(r["kappa"] - 0.07))
q0 = delta_heat(chain_heff(40, kappa=0.0), 1.0, 0.5)[0]
pin("III B", "R at kappa=0.07J, L=40", f"$\\R={r07['R']:.3f}$", r07["R"], "deltaT_rectification.json")
pin("III B", "dQf(kappa=0.07)/dQf(kappa=0) in %", f"${100 * r07['dQf'] / q0:.0f}\\%$ of its lossless value", 100 * r07["dQf"] / q0, "json + package")
pin("Fig. 1 caption", "same", f"still ${100 * r07['dQf'] / q0:.0f}\\%$ of its $\\kappa\\to0$ value", 100 * r07["dQf"] / q0, "json + package")
KMAX = 0.502   # the manuscript states the range kappa <= 0.5J for Fig. 1(b); the kappa sweep stored in the file extends further
pts = [(2 * (r["L"] - 1) * inv_xi(float(k)), r["lnratio"]) for k, v in DT["L"].items() for r in v] + [(78 * inv_xi(r["kappa"]), r["lnratio"]) for r in DT["kappa"] if r["kappa"] <= KMAX]
big = sorted(x for x, y in pts if x > 48)
d48 = max(abs(y - x) for x, y in pts if x <= 48.5)
pin("III B", "max |ln ratio - law| over all stored points with predicted ln ratio up to e^48", f"better than ${sci(d48, 'up')}$ in the logarithm up to $\\dQ_f/\\dQ_r=e^{{48}}$", d48, "deltaT_rectification.json")
test("III B", "stored points beyond e^48: exactly two, at 72 and 96", [round(x) for x in big] == [72, 96], big, "json")
d72 = [abs(y - x) for x, y in pts if 48.5 < x < 80][0]
pin("III B", "|ln ratio - law| at the point with predicted ln ratio 72", f"to ${sci(d72, 'up')}$ at $e^{{72}}$", d72, "json")
pin("Fig. 1 caption", "same bound for the plotted points", f"deviation below ${sci(max(d48, d72), 'up')}$", max(d48, d72), "json")
LL = [r["L"] for v in DT["L"].values() for r in v]; kk = [r["kappa"] for r in DT["kappa"] if r["kappa"] <= KMAX]
pin("III B", "ranges of L and kappa in Fig. 1(b)", f"$L={min(LL)}$--${max(LL)}$ and $\\kappa={min(kk):.3f}J$--${max(kk):.1f}J$", [min(LL), max(LL), min(kk), max(kk)], "json")

# ================= Sec. IV =================
def roots(eps, kap, t2):
    r = np.roots([t2, -J + 0.5 * kap, -1j * kap - eps, -J - 0.5 * kap, t2]); return r[np.argsort(abs(r))]
EPS = np.linspace(-4, 4, 801); Lnb = 40
inband, inband5, leadmin, leadmax, negdepth, negT = [], [], [], [], [], []
for kap in (0.1, 0.2, 0.3):
    for t2 in (0.1, 0.3, 0.5):
        kq = np.linspace(0, np.pi, 20001); eb = -2 * J * np.cos(kq) + 2 * t2 * np.cos(2 * kq)
        TRL, TLR = transmissions(chain_heff(Lnb, kappa=kap, t2=t2), EPS)
        ex = np.log(TRL / TLR); nb = np.array([2 * (Lnb - 1) * np.log(abs(np.prod(roots(e, kap, t2)[1:3]))) for e in EPS])
        ib = (EPS >= eb.min()) & (EPS <= eb.max())
        (inband5 if t2 == 0.5 else inband).append(abs(ex - nb)[ib].max()); leadmin.append(nb.min()); leadmax.append(nb[ib].max())
        if (ex < 0).any():
            test("IV", f"negative exact asymmetry (kappa={kap}, t2={t2}) occurs only below the band", EPS[ex < 0].max() < eb.min(), [EPS[ex < 0].min(), EPS[ex < 0].max(), eb.min()], "package")
            negdepth.append(-ex.min()); negT.append(max(TRL[ex < 0].max(), TLR[ex < 0].max()))
        else:
            test("IV", f"no negative asymmetry (kappa={kap}, t2={t2}); allowed only for t2 < 0.3 or as one of 'some cases'", True, ex.min(), "package")
pin("IV", "in-band remainder for t2<=0.3, max over six sets, rounded up to one decimal", f"the remainder is below ${math.ceil(10 * max(inband)) / 10:.1f}$ for $t_2\\le0.3J$", max(inband), "package, L=40, 801 energies in [-4J,4J]")
pin("IV", "largest in-band leading term (rounded to one significant figure)", f"ranges up to about ${float(f'{max(leadmax):.1g}'):.0f}$", max(leadmax), "package")
pin("IV", "in-band remainder at t2=0.5, max over three kappa", f"the remainder reaches ${max(inband5):.0f}$", max(inband5), "package")
pin("IV", "minimum of the leading term over the nine sets", f"its minimum over the nine parameter sets is ${min(leadmin):.2f}$", min(leadmin), "package")
pin("IV", "largest negative exact asymmetry", f"by up to ${max(negdepth):.1f}$", max(negdepth), "package")
pin("IV", "largest transmission (either direction) where the asymmetry is negative", f"both transmissions are below ${dec(max(negT))}$", max(negT), "package")
nn = {(r["kappa"], r["t2"]): r for r in BN["nnn"]["sweep"]}
pin("IV", "thermal ln ratio kappa=0.2: t2=0 and 0.5", f"${nn[(0.2, 0.0)]['lnratio']:.2f}\\to{nn[(0.2, 0.5)]['lnratio']:.2f}$", [nn[(0.2, 0.0)]["lnratio"], nn[(0.2, 0.5)]["lnratio"]], "beyond_nn.json nnn")
pin("IV", "smallest R over the sweep, rounded down", f"stays above ${math.floor(100 * min(r['R'] for r in nn.values())) / 100:.2f}$", min(r["R"] for r in nn.values()), "beyond_nn.json nnn")
test("IV", "all thermal ratios with t2>0 lie below the nearest-neighbour value", all(r["lnratio"] < r["pred_nn"] for r in nn.values() if r["t2"] > 0), max(r["lnratio"] - r["pred_nn"] for r in nn.values() if r["t2"] > 0), "beyond_nn.json nnn")


def wind(e0, kap, t2, nk=200001):
    k = np.linspace(-np.pi, np.pi, nk); E = -2 * J * np.cos(k) + 2 * t2 * np.cos(2 * k) - 1j * kap * (1 - np.sin(k)) - e0
    return np.sum(np.diff(np.unwrap(np.angle(E)))) / (2 * np.pi)


w = [wind(e, 0.2, t2) for t2 in (0.0, 0.1, 0.3, 0.5, 0.9) for e in np.linspace(-3.95, 3.95, 80) if abs(e + 2 * t2) > 1e-6]
test("IV", "w(eps)=0 for real eps != -2 t2 (five t2, 80 energies each)", max(abs(x) for x in w) < 1e-6, max(abs(x) for x in w), "package")
test("IV", "w(-i kappa) = -1 for t2 < J (t2 = 0, 0.3, 0.5, 0.9) and not for t2 = 1.2", all(abs(wind(-0.2j, 0.2, t) + 1) < 1e-6 for t in (0.0, 0.3, 0.5, 0.9)) and abs(wind(-0.2j, 0.2, 1.2) + 1) > 0.5, [wind(-0.2j, 0.2, t) for t in (0.0, 0.3, 0.5, 0.9, 1.2)], "package")
gg = []
for L in (40, 80):
    G = np.linalg.inv(0.0 * np.eye(L) - chain_heff(L, kappa=0.2, t2=0.3)); gg.append((np.log(abs(G[L - 1, 0])), np.log(abs(G[0, L - 1]))))
b = roots(0.0, 0.2, 0.3); rate = [(gg[1][0] - gg[0][0]) / 40, (gg[1][1] - gg[0][1]) / 40]
test("IV", "|G_L1| ~ |beta_2|^L and |G_1L| ~ |beta_3|^-L (kappa=0.2, t2=0.3, eps=0; growth rates between L=40 and 80)", abs(rate[0] - np.log(abs(b[1]))) < 1e-3 and abs(rate[1] + np.log(abs(b[2]))) < 1e-3, rate + [np.log(abs(b[1])), np.log(abs(b[2]))], "package")
w0, v0 = np.linalg.eig(chain_heff(60, kappa=0.1, Gamma=0.0)); p = abs(v0[:, 0]) ** 2
env = np.polyfit(np.arange(10, 50), np.log(np.convolve(p, np.ones(8) / 8, "same")[10:50]), 1)[0]
test("II B", "density of a right eigenvector grows as exp(j/xi) (kappa=0.1, L=60; fitted rate vs 1/xi within 2%)", abs(env / inv_xi(0.1) - 1) < 0.02, [env, inv_xi(0.1)], "package")

# ================= Sec. V (matrix-product states) =================
from skinheat.lindblad_mps import LindbladMPS, layout
import warnings; warnings.filterwarnings("ignore")
m6 = build_chain_with_leads(6, kappa=0.2, phi=np.pi / 2, K=4, TL=1.0, TR=0.5); g6 = lead_currents(m6)
c6 = LindbladMPS(m6, pos=layout(6, 4)).evolve(30, dt=0.05, chi=64).currents()
dE6 = max(abs(c6[a]["E"] - g6[a]["E"]) for a in "LR"); dN6 = max(abs(c6[a]["N"] - g6[a]["N"]) for a in "LR")
pin("V A", "MPS propagation at V=0 (L=6, K=4, kappa=0.2, t=30) against the Lyapunov solution: energy and particle currents, upper bounds",
    f"to ${sci(dE6, 'up')}J^2$ in the energy currents and to ${sci(dN6, 'up')}J$ in the particle currents", [dE6, dN6], "package (as tests/test_tebd_vs_gauss.py)")
test("V", "no placeholder XXSLOPE... left in the manuscript", "XXSLOPE" not in TEX, TEX.count("XXSLOPE"), "main.tex")
# --- t=100 series (kappa=0.05; window (40,100]), recomputed from the raw run files
RUNS = os.path.join(ROOT, "results", "beyond_nn_runs"); LS5, CH5 = (12, 16, 20), (128, 192, 256)
run5 = lambda L, V, c, chi, dt: json.load(open(f"{RUNS}/L{L}_V{V}_{c}_k0.05_chi{chi}_dt{dt}_t100.json"))


def resp5(L, V, chi, dt=0.05):
    T = {c: {round(x["t"], 6): x for x in run5(L, V, c, chi, dt)["trace"] if 40 + 1e-6 < x["t"] <= 100 + 1e-6} for c in ("f", "r", "iso")}
    ts = sorted(T["f"]); assert len(ts) == 30 and ts == sorted(T["r"]) == sorted(T["iso"])
    return np.mean([-(T["f"][t]["ER"] - T["iso"][t]["ER"]) for t in ts]), np.mean([-(T["r"][t]["EL"] - T["iso"][t]["EL"]) for t in ts])


def exact5(L):
    g = {c: run5(L, 0.0, c, 256, 0.05)["gauss"] for c in ("f", "r", "iso")}
    return -(g["f"]["R"]["E"] - g["iso"]["R"]["E"]), -(g["r"]["L"]["E"] - g["iso"]["L"]["E"])


EX = {L: exact5(L) for L in LS5}; M0 = {(L, c): resp5(L, 0.0, c) for L in LS5 for c in CH5}; M2 = {(L, c): resp5(L, 2.0, c) for L in LS5 for c in CH5}
lnr = lambda fr: float(np.log(fr[0] / fr[1])); pc = lambda x, n=1: f"${100 * x:+.{n}f}\\%$"
lst = lambda xs: ", ".join(xs[:-1]) + " and " + xs[-1]
pin("Table I", "exact ln ratio at kappa=0.05, L=12, 16, 20", "$" + "$, $".join(f"{lnr(EX[L]):.4f}" for L in LS5[:2]) + f"$ and ${lnr(EX[20]):.4f}$", [lnr(EX[L]) for L in LS5], "raw runs (gauss field)")
for L in LS5:
    for c in CH5:
        e = [M0[L, c][0] / EX[L][0] - 1, M0[L, c][1] / EX[L][1] - 1, lnr(M0[L, c]) - lnr(EX[L])]
        pin("Table I", f"V=0 calibration, L={L}, chi={c}: dQf error, dQr error, ln r - exact", f"{L} & {c} & {pc(e[0])} & {pc(e[1])} & ${e[2]:+.3f}$", e, "raw runs")
ef = max(abs(M0[k][0] / EX[k[0]][0] - 1) for k in M0)
pin("V B", "V=0: forward response error, upper bound over all L and chi", f"within ${math.ceil(1000 * ef) / 10:.1f}\\%$", ef, "raw runs")
for c in (128, 192):
    e = [M0[L, c][1] / EX[L][1] - 1 for L in LS5]
    pin("V B", f"V=0: reverse response error range at chi={c}", f"by ${100 * min(e):.0f}$--${100 * max(e):.0f}\\%$ at $\\chi={c}$", e, "raw runs")
e = [M0[L, 256][1] / EX[L][1] - 1 for L in LS5]
pin("V B", "V=0: reverse response error at chi=256, upper bound", f"within ${math.ceil(1000 * max(map(abs, e)) - 1e-6) / 10:.1f}\\%$ of the exact value at $\\chi=256$", e, "raw runs")
e = [lnr(M0[L, 256]) - lnr(EX[L]) for L in LS5]
pin("V B", "V=0: ln r - exact at chi=256", lst([f"${x:+.3f}$" for x in e]), e, "raw runs")
H = {L: resp5(L, 2.0, 192, 0.025) for L in LS5}
e = [max(abs(H[L][i] / M2[L, 192][i] - 1) for L in LS5) for i in (0, 1)] + [max(abs(lnr(H[L]) - lnr(M2[L, 192])) for L in LS5)]
pin("V B", "halving dt at chi=192, V=2J: max change of dQf, dQr, ln r (upper bounds)",
    f"by at most ${math.ceil(1000 * e[0]) / 10:.1f}\\%$, the reverse response by at most ${math.ceil(1000 * e[1]) / 10:.1f}\\%$ and the logarithmic ratio by at most ${math.ceil(1000 * e[2]) / 1000:.3f}$", e, "raw runs")
pin("V B", "exact dQr/dQf at L=20", f"at least ${EX[20][1] / EX[20][0]:.2f}$", EX[20][1] / EX[20][0], "raw runs (gauss field)")
for c in (256, 192):
    e = [M2[L, c][0] / M0[L, c][0] - 1 for L in LS5]
    pin("V C", f"forward response at V=2J against V=0, chi={c}", lst([f"${-100 * x:.1f}\\%$" for x in e]), e, "raw runs")
e = [abs(M2[L, 256][0] / M0[L, 256][0] - M2[L, 192][0] / M0[L, 192][0]) for L in LS5]
pin("V C", "forward reduction: chi=192 against chi=256, upper bound in percentage points", f"within ${math.ceil(1000 * max(e)) / 10:.1f}$ percentage points", e, "raw runs")
e = [M2[L, c][0] / M0[L, c][0] - 1 for L in LS5 for c in (192, 256)]
sn = f"lowers the forward response by ${-100 * max(e):.0f}$--${-100 * min(e):.0f}\\%$"
pin("V C", "forward reduction range over L and chi = 192, 256", sn, e, "raw runs")
test("abstract, I, IX", "the same range is printed in the abstract, the introduction and the conclusion", TEX.count(sn) == 3, TEX.count(sn), "main.tex")
for c in (256, 192):
    e = [M2[L, c][1] / EX[L][1] - 1 for L in LS5]
    pin("V C", f"reverse response at V=2J against the exact V=0 value, chi={c}", lst([pc(x) for x in e]), e, "raw runs")
DV = {c: [lnr(M2[L, c]) - lnr(M0[L, c]) for L in LS5] for c in CH5}
for c in CH5:
    pin("V C", f"Delta_V at L=12, 16, 20, chi={c}", lst([f"${x:.2f}$" for x in DV[c]]), DV[c], "raw runs")
for c in (256, 192):
    pin("V C", f"increments of Delta_V, chi={c}", f"${DV[c][1] - DV[c][0]:.2f}$ and ${DV[c][2] - DV[c][1]:.2f}$", np.diff(DV[c]), "raw runs")
inc = {c: [(lnr(M2[b, c]) - lnr(M2[a, c])) / (b - a) for a, b in ((12, 16), (16, 20), (12, 20))] for c in (192, 256)}
pin("V C", "ln r per site at V=2J, L=12-16 (chi=256, 192), L=16-20 (chi=256, 192)",
    f"${inc[256][0]:.3f}$ ($\\chi=256$) and ${inc[192][0]:.3f}$ ($\\chi=192$) per site, and between $L=16$ and $20$ by ${inc[256][1]:.3f}$ and ${inc[192][1]:.3f}$", inc[256][:2] + inc[192][:2], "raw runs")
ES = BN["slope_t100"]["exact_slope"]
pin("V C", "exact slope per site at kappa=0.05", f"against ${ES:.3f}$ per site in the free chain", ES, "law")
e = [abs(lnr(M0[20, c]) - lnr(EX[20])) for c in CH5]
test("V B", "at L=20 the error of ln r does not decrease monotonically with chi", not (e[0] > e[1] > e[2]), e, "raw runs")
pin("V C", "mean increment L=12-20 and its deficit against the exact slope (chi=256, 192)",
    f"${inc[256][2]:.3f}$ and ${inc[192][2]:.3f}$, which is ${100 * (1 - inc[256][2] / ES):.0f}\\%$ and ${100 * (1 - inc[192][2] / ES):.0f}\\%$ below", [inc[256][2], inc[192][2], ES], "raw runs")
FT = BN["slope_t100"]["fits"]; fd = [1 - FT[k]["slope"] / ES for k in ("V2.0_chi256", "V2.0_chi192", "V2.0_chi192_dt0.025")]
pin("V C", "three-point weighted fits at V=2J (estimator of scripts/analyze_t100.py): deficit of the slope, chi=256, 192, 192 with dt=0.025",
    f"${100 * fd[0]:.0f}\\%$ ($\\chi=256$), ${100 * fd[1]:.0f}\\%$ ($\\chi=192$) and ${100 * fd[2]:.0f}\\%$ ($\\chi=192$, $dt=0.025/J$)", fd, "beyond_nn.json slope_t100")
pin("V C", "chi^2 of the chi=256 fit (one degree of freedom)", f"$\\chi^2\\simeq{FT['V2.0_chi256']['chi2_1dof']:.0f}$", FT["V2.0_chi256"]["chi2_1dof"], "beyond_nn.json slope_t100")
bad = [(k, L) for k in ("V2.0_chi256", "V2.0_chi192", "V2.0_chi192_dt0.025") for L, p in FT[k]["points"].items() if not p["stationary"]]
test("V C", "of the nine V=2J points of the three fits only chi=256, L=12 fails the stationarity test, as stated", bad == [("V2.0_chi256", "12")], len(bad), "beyond_nn.json slope_t100")


def blocks5(L, V, chi):
    T = {c: {round(x["t"], 6): x for x in run5(L, V, c, chi, 0.05)["trace"] if 40 + 1e-6 < x["t"] <= 100 + 1e-6} for c in ("f", "r", "iso")}
    ts = sorted(T["f"]); f = np.array([-(T["f"][t]["ER"] - T["iso"][t]["ER"]) for t in ts]); r = np.array([-(T["r"][t]["EL"] - T["iso"][t]["EL"]) for t in ts])
    return np.array([b.mean() for b in np.split(f, 6)]), np.array([b.mean() for b in np.split(r, 6)])


B0 = {(L, c): blocks5(L, 0.0, c) for L in LS5 for c in (192, 256)}; B2 = {(L, c): blocks5(L, 2.0, c) for L in LS5 for c in (192, 256)}
e = [np.ptp(100 * (1 - B2[k][0] / B0[k][0])) for k in B2]
pin("V C", "forward reduction: spread of the six block values within the window, upper bound in percentage points (chi=192, 256)", f"vary by at most ${math.ceil(10 * max(e)) / 10:.1f}$ percentage points", e, "raw runs")
e = [np.abs(B2[k][1] / B2[k][1].mean() - 1).max() for k in B2]
pin("V C", "reverse response at V=2J: largest deviation of a block mean from the window average (chi=192, 256)", f"by up to ${math.ceil(1000 * max(e)) / 10:.1f}\\%$", e, "raw runs")
lb = np.log(B2[20, 256][0] / B2[20, 256][1])
pin("V C", "ln r of the first and last block at chi=256, L=20, V=2J", f"from ${lb[0]:.3f}$ to ${lb[-1]:.3f}$", lb, "raw runs")
test("V C", "ln r decreases from block to block at chi=256, L=20, V=2J while the point passes the stationarity test", bool(np.all(np.diff(lb) < 0)) and FT["V2.0_chi256"]["points"]["20"]["stationary"], lb, "raw runs")
pin("V C", "fitted slope at chi=128, V=2J against the exact slope", f"within ${math.ceil(100 * abs(FT['V2.0_chi128']['slope'] / ES - 1)):.0f}\\%$ of the free value", FT["V2.0_chi128"]["slope"] / ES - 1, "beyond_nn.json slope_t100")
alld = [1 - inc[c][2] / ES for c in (256, 192)] + fd
sn = f"${math.floor(100 * min(alld) + 0.5):.0f}$--${math.floor(100 * max(alld) + 0.5):.0f}\\%$ below"
pin("V C", "range of the slope deficit over the estimates above", sn, alld, "raw runs and slope_t100")
test("abstract, IX", "the same range is printed in the abstract and the conclusion", TEX.count(sn) == 2, TEX.count(sn), "main.tex")
for L in LS5:
    v = [lnr(EX[L]), lnr(M0[L, 192]), lnr(M0[L, 256]), lnr(M2[L, 192]), lnr(M2[L, 256]), DV[192][LS5.index(L)], DV[256][LS5.index(L)]]
    pin("Table II", f"L={L}: exact, MPS V=0 (192, 256), MPS V=2J (192, 256), Delta_V (192, 256)",
        f"{L} & {v[0]:.4f} & {v[1]:.3f} & {v[2]:.3f} & {v[3]:.3f} & {v[4]:.3f} & ${v[5]:.2f}$ & ${v[6]:.2f}$", v, "raw runs")

# ================= Sec. VI =================
kt = TB["kappa_Tb"]; ms = TB["mu_sweep"]; P = TB["params"]
c5 = [r for r in kt if r["bulk_bath"]["T"] == P["Tc"]]
test("VI A", "sigma >= 0 in all stored configurations", min(r[c]["sigma"] for r in kt + ms for c in ("f", "r", "iso")) > -1e-9, min(r[c]["sigma"] for r in kt + ms for c in ("f", "r", "iso")), "thermal_bulk.json")
pin("VI A", "isothermal sigma at T_b=T_c, mu_b=0 (max over kappa), upper bound", f"$\\sigma=0$ to ${dec(max(abs(r['iso']['sigma']) for r in c5))}$", max(abs(r["iso"]["sigma"]) for r in c5), "kappa_Tb")
m_ = build_chain_with_leads(16, kappa=0.2, K=6, TL=0.5, TR=0.5, bulk_bath=dict(K=6, W=4.0, T=0.5, mu=-1.0))
test("VI A", "equal temperatures but mu_b != mu give sigma > 0", entropy_production(m_, lead_currents(m_)) > 0.01, entropy_production(m_, lead_currents(m_)), "package")
pin("VI A", "parameters", f"$L={P['L']}$, $K={P['K']}$ lead modes, $K_b={c5[0]['bulk_bath']['K']}$ and $W_b={c5[0]['bulk_bath']['W']:.0f}J$", [P["L"], P["K"], c5[0]["bulk_bath"]["K"], c5[0]["bulk_bath"]["W"]], "thermal_bulk.json")
sT = max(np.ptp([r["lnratio"] for r in kt if r["kappa"] == k]) for k in (0.05, 0.1, 0.2))
pin("VI B", "spread of ln ratio over T_b for kappa <= 0.2", f"varies by less than ${dec(sT)}$ over $T_b=0.25J$--$2J$ for $\\kappa\\le0.2J$", sT, "kappa_Tb")
test("VI B", "T_b values are 0.25, 0.5, 1, 2", sorted(set(r["bulk_bath"]["T"] for r in kt)) == [0.25, 0.5, 1.0, 2.0], sorted(set(r["bulk_bath"]["T"] for r in kt)), "kappa_Tb")
sM = np.ptp([r["lnratio"] for r in ms])
pin("VI B", "spread of ln ratio over mu_b = 0..-30 at kappa=0.2", f"less than ${sci(sM, 'up')}$ over $\\mu_b=0$ to $-30J$", sM, "mu_sweep")
qr3 = max(abs(r["dQr"]) for r in kt if r["kappa"] >= 0.3)
pin("VI B", "largest |dQr| for kappa >= 0.3", f"is below ${dec(qr3)}J^2$", qr3, "kappa_Tb")
dd = {(r["bulk_bath"]["K"], r["bulk_bath"]["W"]): r["lnratio"] for r in TB["discretisation"]}
order = [(10, 4.0), (10, 6.0), (20, 4.0), (20, 6.0), (40, 6.0)]
test("VI B", "the five discretisations stored are (10,4), (10,6), (20,4), (20,6), (40,6)", sorted(dd) == sorted(order), len(dd), "discretisation")
v = [dd[o] for o in order]
pin("VI B", "ln ratio for the five discretisations and for the Lindblad loss", "=" + "$, $".join(f2(v[:4])) + f"$ and ${v[4]:.2f}$ for $(K_b,W_b/J)=(10,4)$, $(10,6)$, $(20,4)$, $(20,6)$ and $(40,6)$, against ${TB['discretisation'][0]['nn_law']:.2f}$", v + [TB["discretisation"][0]["nn_law"]], "discretisation")
pin("VI B", "ripple of the loss rate for damping = spacing: 2 exp(-pi) in %", f"about $\\pm{100 * 2 * np.exp(-np.pi):.0f}\\%$", 200 * np.exp(-np.pi), "sum of Lorentzians of width equal to their spacing")
ek = np.linspace(-4, 4, 160); dk = ek[1] - ek[0]; rp = [2 * np.sum(-np.imag(dk / (2 * np.pi) / (x - ek + 0.5j * dk))) for x in np.linspace(-1, 1, 2001)]
test("VI B", "numerical ripple at K_b=160: kappa_eff/kappa within 1 +- 0.10 and not within 1 +- 0.05", max(abs(np.array(rp) - 1)) < 0.10 and max(abs(np.array(rp) - 1)) > 0.05, [min(rp), max(rp)], "direct sum")
sg = [r["f"]["sigma"] for r in c5]; qf = [r["dQf"] for r in c5]; qb = [-r["f"]["E"]["bulk"] for r in c5]; kp = [r["kappa"] for r in c5]
db = 1 / P["Tc"] - 1 / P["Th"]
test("VI C", "kappa values are 0.05, 0.1, 0.2, 0.3, 0.5", kp == [0.05, 0.1, 0.2, 0.3, 0.5], kp, "kappa_Tb")
test("VI C", "Eq. (cost): sigma_f = (1/Tc-1/Th)(dQf+Q_B), max residual < 1e-10", max(abs(s - db * (a + b_)) for s, a, b_ in zip(sg, qf, qb)) < 1e-10, max(abs(s - db * (a + b_)) for s, a, b_ in zip(sg, qf, qb)), "kappa_Tb")
test("VI C", "isothermal currents vanish (max |E_alpha| < 1e-10)", max(abs(x) for r in c5 for x in r["iso"]["E"].values()) < 1e-10, max(abs(x) for r in c5 for x in r["iso"]["E"].values()), "kappa_Tb")
pin("VI C", "sigma_f", "$\\sigma_f=" + "$, $".join(f2(sg[:4], 3))[0:] + f"$ and ${sg[4]:.3f}\\,J$", sg, "kappa_Tb")
pin("VI C", "dQf (1e-2)", "$\\dQ_f=" + "$, $".join(f2([100 * x for x in qf[:4]])) + f"$ and ${100 * qf[4]:.2f}\\times10^{{-2}}J^2$", qf, "kappa_Tb")
pin("VI C", "Q_B at the smallest and largest kappa", f"$Q_B$ grows from ${qb[0]:.3f}$ to ${qb[-1]:.3f}\\,J^2$", [qb[0], qb[-1]], "kappa_Tb")
cost = [s / a for s, a in zip(sg, qf)]
pin("VI C", "sigma_f/dQf", "$" + "$, $".join(f2(cost[:4], 1)) + f"$ and ${cost[4]:.1f}\\,J^{{-1}}$", cost, "kappa_Tb")
pin("VI C", "lossless value 1/Tc - 1/Th", f"$1/T_c-1/T_h={db:.0f}\\,J^{{-1}}$", db, "params")
cf_ = [b_ / a / k for a, b_, k in zip(qf, qb, kp)]
pin("VI C", "Q_B/(dQf kappa), range", f"$Q_B/\\dQ_f=({min(cf_):.0f}$--${max(cf_):.0f})\\,\\kappa/J$ at $L={P['L']}$", [min(cf_), max(cf_)], "kappa_Tb")
test("VI C", "mu_b values are 0, -0.5, -1, -2, -4, -30", [r["bulk_bath"]["mu"] for r in ms] == [0, -0.5, -1, -2, -4, -30], [r["bulk_bath"]["mu"] for r in ms], "mu_sweep")
s_ = [r["f"]["sigma"] for r in ms]
pin("VI C", "sigma_f over the mu_b sweep", f"$\\sigma_f={s_[0]:.3f}$, ${s_[1]:.2f}$, ${s_[2]:.2f}$, ${s_[3]:.2f}$, ${s_[4]:.1f}$ and ${s_[5]:.1f}\\,J$", s_, "mu_sweep")
pin("VI C", "mean filling over the mu_b sweep", "$" + "$, $".join(f2([r["f"]["n_mean"] for r in ms[:5]])) + f"$ and ${ms[5]['f']['n_mean']:.2f}$ for the same ratio", [r["f"]["n_mean"] for r in ms], "mu_sweep")
pin("Fig. 4(b) caption", "sigma_f(mu_b=-30)/sigma_f(0), one significant figure", f"about ${float(f'{s_[5] / s_[0]:.1g}'):.0f}$ times", s_[5] / s_[0], "mu_sweep")
pin("Fig. 4(b) caption", "ln ratio", f"($\\ln={ms[0]['lnratio']:.2f}$)", ms[0]["lnratio"], "mu_sweep")


def sig(onsite, Tb, L=16, K=6, phi=np.pi / 3):
    m = build_chain_with_leads(L, kappa=0.2, phi=phi, K=K, TL=1.0, TR=0.5, onsite=onsite, bulk_bath=dict(K=6, W=4.0, T=Tb, mu=0.0))
    return entropy_production(m, lead_currents(m))


cl = abs(sig(0.0, 0.5) - sig(0.0, 1.0))
pin("VI D", "mirror identity, clean chain", f"agree to ${dec(cl)}J$ for the clean chain", cl, "package")
g11 = max(abs((G := np.linalg.inv(e * np.eye(30) - chain_heff(30, kappa=0.2, phi=1.1, t2=t2)))[0, 0] - G[-1, -1]) for t2 in (0.0, 0.1, 0.3, 0.5) for e in np.linspace(-3, 3, 13))
pin("VI D", "G_11 = G_LL with t2 up to 0.5", f"$G_{{11}}=G_{{LL}}$ holds to ${dec(g11)}$ for $t_2\\le0.5J$", g11, "package")
dv = []
for s in range(12):
    dis = np.random.default_rng(s).uniform(-0.5, 0.5, 16); dv.append(abs(sig(dis, 0.5) - sig(dis, 1.0)))
pin("VI D", "identity broken by on-site disorder W_d=J: min, max, median over twelve samples; sigma_f", f"between ${sci(min(dv))}J$ and ${sci(max(dv))}J$ over twelve samples (median ${sci(np.median(dv))}J$, for $\\sigma_f={sig(0.0, 0.5):.3f}J$)", [min(dv), max(dv), np.median(dv), sig(0.0, 0.5)], "package, seeds 0-11")
dis = np.random.default_rng(0).uniform(-0.5, 0.5, 16); sym = dis.copy(); sym[8:] = dis[:8][::-1]
pin("VI D", "mirror-symmetric disorder", f"Mirror-symmetric disorder restores it (${dec(abs(sig(sym, 0.5) - sig(sym, 1.0)))}J$)", abs(sig(sym, 0.5) - sig(sym, 1.0)), "package")

# ================= Sec. VII =================
on = DS["onsite"]
pin("VII A", "R for kappa = 0.05, 0.1, 0.2 (mean over all W_d)", "$\\R=" + "$, $".join(f2([np.mean([r["R_mean"] for r in on if r["kappa"] == k]) for k in (0.05, 0.1)], 4)) + f"$ and ${np.mean([r['R_mean'] for r in on if r['kappa'] == 0.2]):.4f}$", [np.mean([r["R_mean"] for r in on if r["kappa"] == k]) for k in (0.05, 0.1, 0.2)], "disorder.json onsite")
pin("VII A", "largest deviation of ln ratio from the law over all samples", f"sample independent to ${dec(max(r['ln_max_dev'] for r in on))}$", max(r["ln_max_dev"] for r in on), "onsite")
m1 = {r["Wd"]: 100 * r["Qf_median"] for r in on if r["kappa"] == 0.1}
pin("VII A", "median dQf (1e-2) at kappa=0.1", f"${m1[0]:.2f}$, ${m1[0.5]:.2f}$, ${m1[1.0]:.2f}$, ${m1[2.0]:.3f}$, ${m1[3.0]:.4f}$ and ${m1[4.0]:.6f}\\times10^{{-2}}J^2$", [m1[x] for x in (0, 0.5, 1.0, 2.0, 3.0, 4.0)], "onsite")
wmax = max(w_ for w_ in sorted(set(r["Wd"] for r in on)) if all(r["Qf_median"] >= 1e-3 for r in on if r["Wd"] == w_))
pin("VII A", "largest stored W_d with median dQf >= 1e-3 for all three kappa", f"$W_d\\lesssim{wmax:.1f}J$", wmax, "onsite")
ld = {(r["kappa"], r["Wd"], r["L"]): r["lnQf_mean"] for r in DS["Ldep"]}
rate = lambda k, w_: (ld[(k, w_, 10)] - ld[(k, w_, 80)]) / 70
for k, lab in ((0.0, "$\\kappa=0$"), (0.05, "$\\kappa=0.05J$"), (0.2, "$\\kappa=0.2J$")):
    pin("Table III", f"forward decay rates, kappa={k}", lab + " & " + " & ".join(f2([rate(k, w_) for w_ in (0.5, 1.0, 2.0)], 3)), [rate(k, w_) for w_ in (0.5, 1.0, 2.0)], "disorder.json Ldep")
clean = {k: (np.log(delta_heat(chain_heff(10, kappa=k), 1.0, 0.5)[0]) - np.log(delta_heat(chain_heff(80, kappa=k), 1.0, 0.5)[0])) / 70 for k in (0.0, 0.05, 0.2)}
exc = {w_: [100 * (rate(k, w_) / (clean[k] - clean[0.0] + rate(0.0, w_)) - 1) for k in (0.05, 0.2)] for w_ in (0.5, 1.0, 2.0)}
pin("VII A", "excess of the combined rate over loss + Anderson, in %", f"within ${math.ceil(max(abs(x) for x in exc[0.5]))}\\%$ for $W_d=0.5J$ and within ${math.ceil(max(abs(x) for x in exc[1.0]))}\\%$ for $W_d=J$; for $W_d=2J$ the combined rate exceeds their sum by ${min(exc[2.0]):.0f}$--${max(exc[2.0]):.0f}\\%$", exc[0.5] + exc[1.0] + exc[2.0], "Ldep + package")
bd = {(r["kind"], r["L"]): r for r in DS["bond"]}
pin("VII B", "sum rule: largest deviation over all samples; number of samples (9 sets of 100)", f"verified to ${sci(max(r['max_dev_from_sum_rule'] for r in DS['bond']), 'up')}$ on ${100 * len(DS['bond'])}$ random samples", max(r["max_dev_from_sum_rule"] for r in DS["bond"]), "disorder.json bond; scripts/run_disorder.py")
t3 = lambda kind, key, n=2: f2([bd[(kind, L)][key] for L in (20, 40, 80)], n)
pin("VII B", "kappa spread: means and clean values", f"(${t3('kappa', 'ln_mean')[0]}$, ${t3('kappa', 'ln_mean')[1]}$ and ${t3('kappa', 'ln_mean')[2]}$ against the clean ${t3('kappa', 'clean')[0]}$, ${t3('kappa', 'clean')[1]}$ and ${t3('kappa', 'clean')[2]}$", [bd[("kappa", L)]["ln_mean"] for L in (20, 40, 80)], "bond")
pin("VII B", "kappa spread: standard deviations", f"with standard deviations ${t3('kappa', 'ln_std')[0]}$, ${t3('kappa', 'ln_std')[1]}$ and ${t3('kappa', 'ln_std')[2]}$", [bd[("kappa", L)]["ln_std"] for L in (20, 40, 80)], "bond")
pin("VII B", "phase spread at L=40", f"(${bd[('phi', 40)]['ln_mean']:.2f}$ against ${bd[('phi', 40)]['clean']:.2f}\\times{np.sin(1):.2f}={bd[('phi', 40)]['clean'] * np.sin(1):.2f}$", bd[("phi", 40)]["ln_mean"], "bond")
ps = [bd[("phi", L)]["ln_std"] for L in (20, 40, 80)]
pin("VII B", "phase spread: standard deviations", f"with standard deviations ${min(ps):.2f}$--${max(ps):.2f}$", ps, "bond")
pin("VII B", "random chirality: means", f"The means are ${t3('sign', 'ln_mean')[0]}$, ${t3('sign', 'ln_mean')[1]}$ and ${t3('sign', 'ln_mean')[2]}$", [bd[("sign", L)]["ln_mean"] for L in (20, 40, 80)], "bond")
pin("VII B", "random chirality: standard deviations", f"the standard deviations ${t3('sign', 'ln_std')[0]}$, ${t3('sign', 'ln_std')[1]}$ and ${t3('sign', 'ln_std')[2]}$", [bd[("sign", L)]["ln_std"] for L in (20, 40, 80)], "bond")
nd = {(r["t2"], r["Wd"]): r for r in DS["nnn"]}
pin("VII C", "t2=0.3, kappa=0.2 with on-site disorder", "=" + "$, $".join(f"{nd[(0.3, w_)]['ln_mean']:.2f}\\pm{nd[(0.3, w_)]['ln_std']:.2f}" for w_ in (0.5, 1.0)) + f"$ and ${nd[(0.3, 2.0)]['ln_mean']:.2f}\\pm{nd[(0.3, 2.0)]['ln_std']:.2f}$", [nd[(0.3, w_)]["ln_mean"] for w_ in (0.5, 1.0, 2.0)], "disorder.json nnn")
pin("VII C", "clean value", f"clean value ${nd[(0.3, 0)]['ln_mean']:.2f}$", nd[(0.3, 0)]["ln_mean"], "nnn")

# ================= Sec. VIII =================
def aux_heff(L, kap, Ga, phi=np.pi / 2, Gamma=1.0):
    """chain sites 0..L-1 plus one auxiliary mode per bond, coupling g[a^dag(c_j + e^{i phi} c_{j+1}) + h.c.], kappa = 4 g^2/Ga"""
    g = np.sqrt(kap * Ga / 4); N = 2 * L - 1; h = np.zeros((N, N), complex)
    for j in range(L - 1):
        a = L + j; h[j, j + 1] = h[j + 1, j] = -J
        h[a, j] = h[j, a] = g; h[a, j + 1] = g * np.exp(1j * phi); h[j + 1, a] = g * np.exp(-1j * phi); h[a, a] = -0.5j * Ga
    h[0, 0] -= 0.5j * Gamma; h[L - 1, L - 1] -= 0.5j * Gamma
    return h


def aux_ratio(L, kap, Ga, ne=4001):
    h = aux_heff(L, kap, Ga); eps = np.linspace(-4, 4, ne); f = np.empty(ne); r = np.empty(ne)
    for n, e in enumerate(eps):
        G = np.linalg.inv(e * np.eye(len(h)) - h); f[n] = abs(G[L - 1, 0]) ** 2; r[n] = abs(G[0, L - 1]) ** 2
    w_ = eps * (fermi(eps, 1.0) - fermi(eps, 0.5))
    return np.log(np.trapezoid(w_ * f, eps) / np.trapezoid(w_ * r, eps)) / (2 * (L - 1) * inv_xi(kap))


ar = [100 * aux_ratio(28, 0.1, Ga) for Ga in (20.0, 10.0, 4.0, 1.0)]
pin("VIII", "thermal ln ratio with explicit auxiliary modes, % of the law, Gamma_a = 20J, 10J, 4J, J (kappa=0.1, L=28)", f"${ar[0]:.0f}\\%$ of the value of Eq.~(\\ref{{eq:law}}) for $\\Gamma_a=20J$, ${ar[1]:.0f}\\%$ for $\\Gamma_a=10J$, ${ar[2]:.0f}\\%$ for $\\Gamma_a=4J$ and ${ar[3]:.0f}\\%$ for $\\Gamma_a=J$", ar, "package (explicit auxiliary modes)")
G = np.linalg.inv(-aux_heff(28, 0.1, 20.0)); test("VIII", "the printed coupling gives the direction of Eq. (1): ln T_RL/T_LR > 0 at eps=0", np.log(abs(G[27, 0]) / abs(G[0, 27])) > 0, 2 * np.log(abs(G[27, 0]) / abs(G[0, 27])), "package")
need = lambda k: int(np.ceil(np.arctanh(0.99) / inv_xi(k) + 1))
pin("Table IV", "L needed for R>0.99 at kappa/J = 0.2 and 0.05", f"$L$ for $\\R>0.99$ & {need(0.2)}--{need(0.05)}", [need(0.2), need(0.05)], "law")
gmhz = [np.sqrt(k * 10 * 200 / 4) for k in (0.05, 0.2)]
pin("VIII / Table IV", "g/2pi = sqrt(kappa Gamma_a/4) in MHz for kappa/2pi = 0.5, 2 MHz and Gamma_a/2pi = 200 MHz", f"$g/2\\pi$ & {gmhz[0]:.0f}--{gmhz[1]:.0f} MHz", gmhz, "arithmetic")
pin("VIII", "same in the text", f"$g=2\\pi\\times{gmhz[0]:.0f}$--${gmhz[1]:.0f}$~MHz gives $\\kappa=2\\pi\\times{0.05 * 10:.1f}$--${0.2 * 10:.0f}$~MHz", gmhz, "arithmetic")
pin("VIII", "kappa/2pi (Hz) for J/2pi = 0.5 kHz and kappa/J = 0.05, 0.2", f"$\\kappa=2\\pi\\times{500 * 0.05:.0f}$--${500 * 0.2:.0f}$~Hz", [25, 100], "arithmetic")
pin("VIII", "L at kappa/J=0.2", f"$L\\simeq{need(0.2)}$ sites at $\\kappa/J=0.2$", need(0.2), "law")

print("| Section | Quantity | String generated from the data (must be printed in main.tex) | Recomputed value | Source | Result |\n|---|---|---|---|---|---|")
print("\n".join(rows))
print(f"\n{len(rows)} rows, {fails} failed.")
sys.exit(1 if fails else 0)
