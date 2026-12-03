"""Write paper/rational_numbers.tex: every Section-8 / abstract number for the rational calibration, from rational_coverage_v3.py
(v5 model: discrete-Gaussian samples, both convolution lemmas, key window |s| in [B/2,B]) and the converse targets. Slow (~minutes).
Run from the repository root after make_numbers.py; also rewrites paper/tab_rational.tex and paper/tab_decomp.tex."""
import math, csv
import rational_coverage_v3 as rc
from acd_model import FRODO, LAMBDA
LV = {1: "One", 3: "Three", 5: "Five"}
def write_points(best, path="results/rational_points.csv"):
    with open(path, "w") as fh:
        fh.write("level,xi,kind,pk,ct,x\n")
        for (xi, lv, kind), r in sorted(best.items(), key=lambda kv: (kv[0][1], kv[0][0], kv[0][2])):
            fh.write(f"{lv},{xi},{kind},{r['pk']},{r['ct']},{r['x']:.4f}\n")
out = {}
def M(k, v): out[k] = v
P = {(r["level"], r["xi"]): float(r["tot"]) / (FRODO[int(r["level"])]["pk"] + FRODO[int(r["level"])]["ct"]) for r in csv.DictReader(open("results/pure_acd_params.csv"))}
best = {}
for xi in ("0", "lam"):
    for lv in (1, 3, 5):
        best[(xi, lv, "cov")] = rc.best(lv, xi, True)
        best[(xi, lv, "unc")] = rc.best(lv, xi, True, cover=False)
ints = {lv: min((rc.rp_int(lv, L, mu, "0", True) for L in range(0, 11) for mu in (1, 2, 3, 4, 5, 6, 8)), key=lambda r: r["x"]) for lv in (1, 3, 5)}
intsp = {lv: min((rc.rp_int(lv, L, mu, "lam", True) for L in range(0, 11) for mu in (1, 2, 3, 4, 5, 6, 8)), key=lambda r: r["x"]) for lv in (1, 3, 5)}
def rng(vals, fmt="{:.1f}"):
    a, b = fmt.format(min(vals)), fmt.format(max(vals)); return a if a == b else f"{a}\\text{{--}}{b}"   # \text{--}: an en dash in math and text mode
unc = [best[("0", lv, "unc")]["x"] for lv in (1, 3, 5)]; cov = [best[("0", lv, "cov")]["x"] for lv in (1, 3, 5)]
uncp = [best[("lam", lv, "unc")]["x"] for lv in (1, 3, 5)]; covp = [best[("lam", lv, "cov")]["x"] for lv in (1, 3, 5)]
intf = [P[(str(lv), "0")] / u for lv, u in zip((1, 3, 5), unc)]; intfp = [P[(str(lv), "lam")] / u for lv, u in zip((1, 3, 5), uncp)]
covf = [c / u for c, u in zip(cov, unc)]; covfp = [c / u for c, u in zip(covp, uncp)]
M("ratUncOne", f"{unc[0]:.1f}"); M("ratIntFacOne", f"{intf[0]:.1f}"); M("ratCovFacOne", f"{covf[0]:.1f}")
M("ratCovOne", f"{cov[0]:.1f}"); M("ratCovProvOne", f"{covp[0]:.1f}"); M("ratUncProvOne", f"{uncp[0]:.1f}")
M("ratUncRange", rng(unc)); M("ratIntFacRange", rng(intf)); M("ratIntFacProvRange", rng(intfp)); M("ratCovFacRange", rng(covf + covfp))
M("ratCovRange", rng(cov)); M("ratUncRangeInt", f"{math.floor(min(unc))}\\text{{--}}{math.ceil(max(unc))}")
ratios = [ints[lv]["x"] / best[("0", lv, "cov")]["x"] for lv in (1, 3, 5)] + [intsp[lv]["x"] / best[("lam", lv, "cov")]["x"] for lv in (1, 3, 5)]
M("ratIntCovRatio", f"{int(math.floor(min(ratios) / 10) * 10)}\\text{{--}}{int(math.ceil(max(ratios) / 10) * 10)}")
advs = [best[("0", lv, "cov")]["adv"] for lv in (1, 3, 5)]   # the range Table 6 shows (heuristic-compression designs)
M("ratAdvLo", f"{min(advs):.0f}"); M("ratAdvHi", f"{max(advs):.0f}")
h1 = best[("0", 1, "cov")]; g1 = h1["g_t"]
M("ratAdvOne", f"{h1['adv']:.0f}"); M("ratGOne", f"{g1:.0f}"); M("ratWindowBits", f"{rc.window_bits(math.sqrt(2) * rc.SIG_SRC * math.sqrt(2 * math.pi)):.1f}")
losses = [best[("0", lv, "cov")]["loss"] for lv in (1, 3, 5)]; M("ratLossRange", rng(losses))
# converse targets with and without amplification
for lv in (1, 3, 5):
    r = best[("0", lv, "cov")]; lam = LAMBDA[lv]; k = r["k"]; g = r["eta"] - r["logsr"]; logs = r["gamma"] - r["eta"]
    logQ = logs + g + 5; n = math.ceil(2 * logQ + 2 * lam); chain = 1.5 + 0.5 * math.log2(10 * n)
    lnf = math.log(2 * n * (1 + 2.0 ** lam)); lograte1 = -g + 1.0
    M(f"convN{LV[lv]}", f"{round(n, -3):,}".replace(",", "{,}")); M(f"convLogq{LV[lv]}", f"{0.5 * math.log2(4 * lnf / (10 * math.pi)) - lograte1:.0f}")
    M(f"convRate{LV[lv]}", f"{-g + chain:.1f}"); M(f"convG{LV[lv]}", f"{g:.1f}"); M(f"convChain{LV[lv]}", f"{chain:.1f}")
    M(f"convPkRatio{LV[lv]}", f"{n / (k + 1):.0f}")
    eps = 2.0 ** -lam / (8 * k)
    ls = logs / k + 0.5 * math.log2(math.log(2 * k * (1 + 1 / eps)) / math.pi) - 0.5 * math.log2(2 * math.pi)
    amp = ls + 0.5 * math.log2(k); M(f"convAmp{LV[lv]}", f"{amp:.0f}"); M(f"convAmpRate{LV[lv]}", f"{-g + amp + chain:.1f}")
write_points(best)   # results/rational_points.csv: pk/ct of every design behind the macros (Figure 1 reads it)
with open("paper/rational_numbers.tex", "w") as fh:
    for k_, v in out.items(): fh.write(f"\\newcommand{{\\{k_}}}{{{v}}}\n")
rc.write_table(); rc.write_decomp()
for k_, v in out.items(): print(k_, v)
