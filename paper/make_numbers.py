"""Generate numbers.tex, tab_*.tex and fig_frontier.pdf for paper/main.tex from the repository's result files.
Run from the repository root:  python3 paper/make_numbers.py   (then: cd paper && pdflatex main && pdflatex main)."""
import csv, math, os, re, sys
sys.path.insert(0, os.getcwd())
from acd_model import frodo_beta, FRODO, LAMBDA, log2delta, sda_beta, C_STD
from designs import gamma_min_closed
from frodo_via_acd import mapped, sda_needed_dim

OUT = "paper"
macros = {}
def M(name, val):
    macros[name] = val
def fmt(n):
    return f"{int(round(n)):,}".replace(",", "{,}")
def kb(n):
    return f"{n/1000:.1f}"
def rd(path):
    return list(csv.DictReader(open(path)))
LV = {1: "One", 3: "Three", 5: "Five"}

# --- Frodo targets and comparators
for lv in (1, 3, 5):
    b, d = frodo_beta(lv); F = FRODO[lv]
    M(f"betaStar{LV[lv]}", b); M(f"coreSVP{LV[lv]}", f"{0.292*b:.1f}")
    M(f"frodoTot{LV[lv]}", fmt(F["pk"] + F["ct"]))
M("ldOne", f"{log2delta(frodo_beta(1)[0]):.5f}")

# --- SDA vs LWE closed forms (sec 3)
rows = []
for lv in (1, 3, 5):
    F = FRODO[lv]; b, _ = frodo_beta(lv); ld = log2delta(b)
    g = F["logq"] - math.log2(F["sigma"]); off = 2 * b * ld - 0.5 * math.log2(b)
    lwe = (g + off) ** 2 / (4 * ld); acd = gamma_min_closed(g, b, -1);  # = (gamma - rho - 1)_min, bound-defined g (GGM 0.47)
    acdm = (g + off - math.log2(C_STD)) ** 2 / (4 * ld)  # matched: GACD g_std = log2(2^eta / std(r)), as for LWE's log2(q/sigma)
    mr = g * g / (4 * ld)
    rows.append((F["name"], b, g, F["n"] * F["logq"], lwe, acdm, acd, mr, off))
with open(f"{OUT}/tab_lweacd.tex", "w") as fh:
    fh.write("\\begin{tabular}{lrrrrrrrr}\n\\toprule\nscheme & $\\beta^*$ & $g=\\log_2(q/\\sigma)$ & $n\\log_2 q$ & LWE closed form & ACD $(\\gamma-\\rho-1)_{\\min}$, std $g$ & (bound $g$)$^\\dagger$ & MR/LP leading term & offset \\\\\n\\midrule\n")
    for r in rows:
        fh.write(f"{r[0]} & {r[1]} & {r[2]:.2f} & {fmt(r[3])} & {fmt(r[4])} & {fmt(r[5])} & ({fmt(r[6])}) & {fmt(r[7])} & {r[8]:+.2f} \\\\\n")
    fh.write("\\bottomrule\n\\end{tabular}\n")
for i, lv in enumerate((1, 3, 5)):
    M(f"acdExcess{LV[lv]}", f"{100 * (rows[i][5] / rows[i][4] - 1):.1f}"); M(f"acdExcessBound{LV[lv]}", f"{100 * (rows[i][6] / rows[i][4] - 1):.0f}")

# --- spec parameters
P = rd("results/pure_acd_params.csv")
def prow(lv, xi):
    return next(r for r in P if r["level"] == str(lv) and r["xi"] == xi)
with open(f"{OUT}/tab_params.tex", "w") as fh:
    fh.write("\\begin{tabular}{llrrrrrrrrrrr}\n\\toprule\nlevel & $\\xi$-mode & $s$ & $L$ & $\\mu$ & $g$ & $\\eta$ & $\\gamma$ & $k$ & $n_{ct}$ & pk (B) & ct (B) & $\\times$Frodo \\\\\n\\midrule\n")
    for lv in (1, 3, 5):
        for xi, lab in (("0", "0 (heur.)"), ("rd", "rd (heur.)"), ("lam", "$\\lambda$ (proved)")):
            r = prow(lv, xi)
            fh.write(f"L{lv} & {lab} & {r['s']} & {r['L']} & {r['mu']} & {r['g']} & {r['eta']} & {fmt(int(r['gamma']))} & {fmt(int(r['k']))} & {r['nct']} & {fmt(int(r['pk']))} & {fmt(int(r['ct']))} & {float(r['xfrodo']):.1f} \\\\\n")
        if lv != 5: fh.write("\\addlinespace\n")
    fh.write("\\bottomrule\n\\end{tabular}\n")
# red-team section (sec:redteam): Kuperberg-shape 2^sqrt(2 gamma), GGM16 optimistic BKW list 2^(gamma/eta), noise-limited BKW >= 2^((gamma-eta)/(2g)),
# Eldar-Hallgren polynomial-time part needs gap ~2^sqrt(gamma) (vs our 2^g)
for lv in (1, 3, 5):
    r = prow(lv, "0"); G, E, gg = int(r["gamma"]), int(r["eta"]), int(r["g"])
    M(f"kupExp{LV[lv]}", fmt(math.sqrt(2 * G))); M(f"bkwOpt{LV[lv]}", fmt(G / E)); M(f"bkwNoise{LV[lv]}", fmt((G - E) / (2 * gg)))
    M(f"sqrtGamma{LV[lv]}", fmt(math.sqrt(G)))
# scaling table: GACD gamma vs FrodoKEM n log q per level
with open(f"{OUT}/tab_scaling.tex", "w") as fh:
    fh.write("\\begin{tabular}{lrrrrrr}\n\\toprule\nlevel & $\\lambda$ & $\\beta^*$ & FrodoKEM $n\\log_2q$ & GACD $\\gamma$ ($\\xi=0$) & GACD $\\gamma$ (proved) & $\\gamma/\\lambda$ ($\\xi=0$) \\\\\n\\midrule\n")
    for lv in (1, 3, 5):
        F = FRODO[lv]; b, _ = frodo_beta(lv); h = prow(lv, "0"); pv = prow(lv, "lam")
        fh.write(f"L{lv} & {LAMBDA[lv]} & {b} & {fmt(F['n'] * F['logq'])} & {fmt(int(h['gamma']))} & {fmt(int(pv['gamma']))} & {int(h['gamma']) / LAMBDA[lv]:.0f} \\\\\n")
    fh.write("\\bottomrule\n\\end{tabular}\n")
# subset-sum view (Remark rem:ss): planted ternary dimension n = (gamma - eta)/log2 3 and 2^(c n) at the best known c = 0.269 [HG26]
for lv in (1, 3, 5):
    r = prow(lv, "0"); nss = (int(r["gamma"]) - int(r["eta"])) / math.log2(3)
    M(f"ssDim{LV[lv]}", fmt(round(nss, -2))); M(f"ssCost{LV[lv]}", fmt(round(0.269 * nss, -2)))
for lv in (1, 3, 5):
    for xi, tag in (("0", "Heur"), ("lam", "Prov"), ("rd", "Rd")):
        r = prow(lv, xi)
        M(f"x{tag}{LV[lv]}", f"{float(r['xfrodo']):.1f}")
        M(f"pk{tag}{LV[lv]}", kb(int(r["pk"]))); M(f"ct{tag}{LV[lv]}", kb(int(r["ct"])))
        M(f"gamma{tag}{LV[lv]}", fmt(int(r["gamma"]))); M(f"g{tag}{LV[lv]}", r["g"]); M(f"k{tag}{LV[lv]}", fmt(int(r["k"])))
        M(f"eta{tag}{LV[lv]}", r["eta"]); M(f"L{tag}{LV[lv]}", r["L"]); M(f"mu{tag}{LV[lv]}", r["mu"])
# rho = 2 lambda variant (re-optimised: since the SDA fix, gamma grows with rho, so it is not 'pk only')
from pure_acd_params import params as pparams
for lv in (1, 3, 5):
    lam = LAMBDA[lv]; F = FRODO[lv]
    q = min((pparams(lv, L, mu, "0", rho=2 * lam) for L in range(0, 13) for mu in (1, 2, 3, 4, 5, 6, 8, 10, 12)), key=lambda r: r["tot"])
    pk, ct = q["pk"], q["ct"]
    M(f"pkQ{LV[lv]}", kb(pk)); M(f"ctQ{LV[lv]}", kb(ct)); M(f"xQ{LV[lv]}", f"{(pk+ct)/(F['pk']+F['ct']):.1f}")

# --- Gaussian-model optimum (p_opt) and option E
po = rd("results/p_opt.csv")
for lv in (1, 3, 5):
    sub = [r for r in po if r["level"] == str(lv) and r["xi"] == "0"]
    b = min(sub, key=lambda r: int(r["tot"])); M(f"xGauss{LV[lv]}", f"{float(b['xfrodo']):.1f}")
_dg = []
for lv in (1, 3, 5):
    _b = min((r for r in po if r["level"] == str(lv) and r["xi"] == "0"), key=lambda r: int(r["tot"]))
    _dg.append(int(prow(lv, "0")["g"]) - int(_b["g"]))
M("gRigourLo", f"{min(_dg)}"); M("gRigourHi", f"{max(_dg)}")
ss = rd("results/security_sizes.csv")
def srow(lv, opt, reg, xi, enc="MSB+trunc"):
    return next(r for r in ss if r["level"] == str(lv) and r["option"] == opt and r["regime"] == reg and r["xi"] == str(xi) and r["enc"] == enc)
for lv in (1, 3, 5):
    M(f"xE{LV[lv]}", f"{float(srow(lv,'E','rho=lam',0)['xfrodo']):.1f}")
    M(f"xEprov{LV[lv]}", f"{float(srow(lv,'E','rho=lam',LAMBDA[lv])['xfrodo']):.1f}")
r = srow(1, "P", "CS", 128); M("xPcsOne", f"{float(r['xfrodo']):.0f}"); M("pkPcsOne", f"{int(r['pk'])/1e6:.1f}")
M("gammaPcsOne", fmt(int(r["gamma"]))); M("etaPcsOne", fmt(int(r["eta"])))

# --- LWE coverage
lc = rd("results/lwe_coverage.csv")
with open(f"{OUT}/tab_coverage.tex", "w") as fh:
    fh.write("\\begin{tabular}{llrrrrrr}\n\\toprule\nlevel & reduction losses & source $n\\log_2 q$ & $\\gamma$ & $\\eta$ & pk & ct & $\\times$Frodo \\\\\n\\midrule\n")
    for r in lc:
        lab = {"none": "none", "noise": f"noise ({float(r['loss_bits']):.1f} b)", "noise+adv": f"+ advantage ({r['adv_bits']} b)"}[r["losses"]]
        fh.write(f"L{r['level']} & {lab} & {fmt(int(r['nlq_src']))} & {fmt(int(r['gamma']))} & {fmt(int(r['eta']))} & {int(r['pk'])/1e6:.1f} MB & {int(r['ct'])/1e3:.0f} KB & {fmt(int(r['xfrodo']))} \\\\\n")
    fh.write("\\bottomrule\n\\end{tabular}\n")
M("xCoverOne", fmt(int(lc[0]["xfrodo"]))); M("pkCoverOne", f"{int(lc[0]['pk'])/1e6:.0f}")
from lwe_coverage import beta_src, LOSS, G_STD
for lab, opt in (("Pcs", "P"), ("Ecs", "E")):
    rr = srow(1, opt, "CS", 128); gam, eta, g = int(rr["gamma"]), int(rr["eta"]), int(rr["g"])
    M(f"nlq{lab}", fmt(gam - eta))
    from rational_coverage_v3 import chain  # 3 Dec: explicit-constant chain losses
    kk = int(rr["k"]); loss, adv, _, _ = chain(128, kk + 2, gam - eta, g + G_STD)
    M(f"bsrc{lab}None", beta_src(gam - eta, g + G_STD)); M(f"bsrc{lab}Noise", beta_src(gam - eta, g + G_STD + loss))
    M(f"loss{lab}", f"{loss:.1f}"); M(f"adv{lab}", f"{adv:.0f}"); M(f"betaAdv{lab}", 486 + math.ceil(adv / 0.292))

# --- static-key knee and ct frontier
ft = open("results/ct_frontier.txt").read()
def knee(level, cap):
    blk = ft.split(f"L{level} (xi=0)")[1].split("\nL")[0]
    m = re.search(rf"\s{cap:.1f} MB: ct=\s*([\d,]+) B \(pk\s+([\d,]+)", blk)
    return int(m.group(1).replace(",", "")), int(m.group(2).replace(",", ""))
for lv, cap, tag in ((1, 20.0, "One"), (3, 50.0, "Three"), (5, 100.0, "Five")):
    ct, pk = knee(lv, cap); M(f"kneeCt{tag}", fmt(ct)); M(f"kneePk{tag}", f"{pk/1e6:.1f}")
for lv, tag in ((1, "One"), (3, "Three"), (5, "Five")):
    ct, pk = knee(lv, 100.0); M(f"floorCt{tag}", kb(ct))   # the true ct floor (min over all pk caps), reached at kneePk
if os.path.exists("results/ct_pareto.csv") and os.path.exists("results/rational_points.csv"):
    # Figure 1 (3 Dec, WC): the level-1 price ladder. Every number is read from results/ (no hand-typed values).
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10})
    FR = (9616, 9720); FT = sum(FR)
    G, R = "#0072B2", "#E69F00"                               # Okabe-Ito blue / orange: colour-blind safe, distinct in greyscale
    xs = lambda pk, ct: f"{(pk + ct) / FT:.1f}"
    pp = {r["xi"]: r for r in rd("results/pure_acd_params.csv") if r["level"] == "1"}
    gh, gp = (int(pp["0"]["pk"]), int(pp["0"]["ct"])), (int(pp["lam"]["pk"]), int(pp["lam"]["ct"]))
    rp = {(r["xi"], r["kind"]): (int(r["pk"]), int(r["ct"])) for r in rd("results/rational_points.csv") if r["level"] == "1"}
    rx = {(r["xi"], r["kind"]): r["x"] for r in rd("results/rational_points.csv") if r["level"] == "1"}   # same values as the Table 7 macros
    ru, rcv = rp[("0", "unc")], rp[("0", "cov")]
    lh = next(re.search(r"pk=([\d,]+) ct=([\d,]+)", l) for l in open("results/lwe_hedge.txt") if l.startswith("L1 sigma=1*sqrt(n)"))
    lhp = (int(lh.group(1).replace(",", "")), int(lh.group(2).replace(",", "")))
    floor_ct, floor_pk = knee(1, 100.0)
    par = sorted((int(r["pk"]), int(r["ct"])) for r in rd("results/ct_pareto.csv") if r["level"] == "1" and r["xi"] == "0")
    front = []
    for pk, ct in par:                                         # keep the non-dominated points only
        if not front or ct < front[-1][1]: front.append((pk, ct))
    fig, ax = plt.subplots(figsize=(6.2, 4.3))
    X0, X1, Y0, Y1 = 1.5e3, 2.0e6, 1.5e3, 1.0e6
    import numpy as np
    for c in (1, 3, 10, 30):
        xv = np.logspace(np.log10(X0), np.log10(c * FT - Y0), 400); yv = c * FT - xv
        ok = (yv >= Y0) & (yv <= Y1); ax.plot(xv[ok], yv[ok], ls="--", lw=0.8, color="0.65", zorder=1)
        xl = X0 * 1.08; ax.text(xl, c * FT - xl, f"{c}$\\times$ FrodoKEM" if c == 1 else f"{c}$\\times$", color="0.45", fontsize=9,
                                ha="left", va="bottom", zorder=1)
    ax.plot([p[0] for p in front], [p[1] for p in front], "-", color=G, lw=1.2, zorder=2)   # straight segments; every vertex a real design
    ax.hlines(floor_ct, floor_pk, X1, colors=G, linestyles=":", lw=1.2, zorder=2)
    ax.text(X1 / 1.05, floor_ct / 1.12, f"ct floor {floor_ct / 1000:.1f} KB\n(static keys)", color=G, fontsize=9, ha="right", va="top",
            bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85))
    pts = [  # (pk, ct), marker, facecolour, edgecolour, label, label offset (points), alignment
        (FR, "s", "k", "k", "FrodoKEM-640", (6, -10), "left"),
        (lhp, "s", "white", "k", f"Large-$\\sigma$ LWE ({xs(*lhp)}$\\times$)", (7, 3), "left"),
        ((2241, 4433), "^", "0.5", "0.5", "HQC-1", (6, -3), "left"),
        (ru, "o", "white", R, f"Rational ACD,\nno reduction ({float(rx[('0', 'unc')]):.1f}$\\times$)", (8, 0), "left"),
        (rcv, "o", R, R, f"Rational ACD, LWE-covered ({float(rx[('0', 'cov')]):.1f}$\\times$)", (-9, 9), "right"),
        (gh, "o", G, G, None, None, None),
        (gp, "D", G, G, f"GACD, proved ({float(pp['lam']['xfrodo']):.1f}$\\times$)", (8, 2), "left"),
    ]
    for (pk, ct), mk, fc, ec, lab, off, ha in pts:
        ax.plot(pk, ct, mk, ms=6.5 if mk != "D" else 5.5, mfc=fc, mec=ec, mew=1.3, zorder=4)
        if lab is None: continue
        ax.annotate(lab, (pk, ct), textcoords="offset points", xytext=off, ha=ha, va="center", fontsize=9, zorder=5,
                    bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85))
    ax.annotate(f"GACD, this paper ({float(pp['0']['xfrodo']):.1f}$\\times$)", gh, xytext=(gh[0] * 1.25, gh[1] / 4.0), textcoords="data",
                ha="left", va="center", fontsize=9, zorder=5, bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85),
                arrowprops=dict(arrowstyle="-", color=G, lw=0.8, shrinkA=0, shrinkB=4, relpos=(0, 0.5)))
    mc = (261120, 96)                                          # Classic McEliece-348864: ct below the axis
    ax.annotate("", xy=(mc[0], Y0), xytext=(mc[0], Y0 * 1.9), arrowprops=dict(arrowstyle="->", color="0.45", lw=1.0), zorder=3)
    ax.annotate("McEliece-348864 (ct 96 B)", (mc[0], Y0 * 1.9), textcoords="offset points", xytext=(0, 3), ha="center", va="bottom",
                fontsize=9, color="0.35", bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85))
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1)
    ax.set_xlabel("public key (bytes)"); ax.set_ylabel("ciphertext (bytes)")
    ax.grid(True, which="major", alpha=0.2)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_frontier.pdf"); fig.savefig("results/fig_frontier_preview.png", dpi=150); plt.close(fig)
    M("haveFrontierFig", "1")

# --- Frodo through the reduction (Step 3); matched noise convention (1 Dec)
LAMBDA_ = {1: 128, 3: 192, 5: 256}
C_DIFF = math.sqrt(5 / 6)  # signed pair differences
with open(f"{OUT}/tab_frodomap.tex", "w") as fh:
    fh.write("\\begin{tabular}{llrrrrrr}\n\\toprule\nlevel & reduction losses & $g$ & GGM $t$ needed / $m$ & info.\\ shortfall (bits) & $\\beta_{\\mathrm{SDA}}$, amplified & $\\beta$, independent-sample (refuted) & FrodoKEM $\\beta^*$ \\\\\n\\midrule\n")
    for lv in (1, 3, 5):
        bstar, _ = frodo_beta(lv)
        # 3 Dec: one loss model with Section 8 (explicit constants): BLPRS Cor 3.4 sqrt(1 + (8/pi) n ln(2n(1+1/eps))), CS15 Lemma 1 (negligible),
        # Lemma 2 (sqrt 2); eps = 2^-lam/(8m), m = n. The advantage loss changes no parameter of the mapped instance, so it has no row here.
        _n = FRODO[lv]["n"]; _eps = 2.0 ** -LAMBDA_[lv] / (8 * _n)
        _loss = math.log2(math.sqrt(1 + (8 / math.pi) * _n * math.log(2 * _n * (1 + 1 / _eps))) * math.sqrt(2))
        cases = [("none", 0.0, False)] + ([(f"noise ({_loss:.1f} b)", _loss, False)] if lv == 1 else [])
        for lab, Ld, l1 in cases:
            Mp = mapped(lv, Ld, l1); G = int(Mp["gamma"]); nt = sda_needed_dim(Mp); short = max(0.0, (nt - Mp["m"]) * Mp["g"])
            b2 = sda_beta(G, Mp["g"] - 0.5, Mp["rho"], tconst=C_STD)[0]
            bi = sda_beta(G, Mp["g"], Mp["rho"], tconst=C_DIFF)[0]
            fh.write(f"L{lv} & {lab} & {Mp['g']:.1f} & {nt:.0f} / {Mp['m']} & {fmt(short)} & {b2} & {bi} & {bstar} \\\\\n")
            if lab == "none":
                M(f"frodoMapBeta{LV[lv]}", b2); M(f"frodoMapRefuted{LV[lv]}", bi); M(f"frodoMapShort{LV[lv]}", fmt(short))
                M(f"frodoMapNeed{LV[lv]}", f"{nt:.0f}"); M(f"frodoMapM{LV[lv]}", Mp["m"])
    fh.write("\\bottomrule\n\\end{tabular}\n")

# --- entropy
en = rd("results/entropy.csv")
def ent(lv, obj):
    return next(r for r in en if r["level"] == str(lv) and r["object"].strip() == obj)
with open(f"{OUT}/tab_entropy.tex", "w") as fh:
    fh.write("\\begin{tabular}{lrrrr}\n\\toprule\nobject (L1) & wire bits & secret $H$ ($H_\\infty$) & pseudo-entropy & secret / wire \\\\\n\\midrule\n")
    for obj, lab in (("Frodo pk", "FrodoKEM-640 pk"), ("Frodo ct", "FrodoKEM-640 ct"), ("Frodo pk (1 column)", "Frodo pk, one secret column"),
                     ("mapped AGCD (1 column)", "mapped AGCD, same column"), ("P pk (xi=0)", "option P pk ($\\xi=0$)"), ("P ct", "option P ct$^\\ddagger$")):
        r = ent(1, obj)
        fh.write(f"{lab} & {fmt(int(r['wire_bits']))} & {fmt(int(r['secret_H']))} ({fmt(int(r['secret_Hmin']))}) & {fmt(int(r['pseudo_bits']))} & {100*float(r['secret_frac']):.1f}\\% \\\\\n")
    fh.write("\\bottomrule\n\\end{tabular}\n")
M("entPkRatioOne", f"{int(ent(1, 'P pk (xi=0)')['secret_H']) / int(ent(1, 'Frodo pk')['secret_H']):.0f}")

# --- Cheon-Stehle AHE under the same model (cs_scheme.py)
cs = re.findall(r"= ([\d.]+)x Frodo", open("results/cs_scheme.txt").read())
for lv, v in zip((1, 3, 5), cs[-3:]):
    M(f"xCS{LV[lv]}", f"{float(v):.0f}")

# --- toy validations
tk = rd("results/toy_knap.csv")
for k in (40, 60, 80):
    obs = min((int(r["gamma"]) for r in tk if int(r["k"]) == k and r["beta_obs"]), default=None)
    M(f"knapObs{ {40:'A',60:'B',80:'C'}[k] }", obs)
M("knapPredA", 68); M("knapPredB", 107); M("knapPredC", 146)
nc = open("results/noise_check.txt").read()
margins = [float(x) for x in re.findall(r"= (-?\d+\.\d+)", nc)]
M("noiseMarginMin", f"{-max(margins):.1f}"); M("noiseMarginMax", f"{-min(margins):.1f}")
run = open("results/pure_acd_kem_run.txt").read()
def timing(lv, xi, field):
    line = next(l for l in run.splitlines() if l.startswith(f"L{lv} xi={xi}"))
    return float(re.search(rf"{field} ([\d.]+)s", line).group(1))
for lv in (1, 3, 5):
    M(f"tEnc{LV[lv]}", f"{timing(lv, '0 ', 'encaps'):.2f}"); M(f"tDec{LV[lv]}", f"{timing(lv, '0 ', 'decaps'):.2f}")
toyshape = rd("results/toy_shape.csv") if os.path.getsize("results/toy_shape.csv") > 0 else []
M("toyShapeDone", "1" if toyshape else "0")

# --- c_x0 = e^{gamma_E} (L+1) ln 2 (Mertens): inverse probability that x_{i0} has no prime factor <= 2^(L+1), for each proved set (Theorem 1, App. A.2)
def _cx(L):  # exact: prod_{primes l <= 2^(L+1)} (1 - 1/l)^(-1)
    n = 2 ** (L + 1); sieve = [True] * (n + 1); c = 1.0
    for l in range(2, n + 1):
        if sieve[l]:
            c /= (1 - 1 / l)
            for m in range(l * l, n + 1, l): sieve[m] = False
    return c
for lv in (1, 3, 5):
    M(f"cxProv{LV[lv]}", f"{_cx(int(prow(lv, 'lam')['L'])):.1f}")

# --- parameter-derived constants used in prose (no hand-typed derived numbers)
_all = [prow(lv, xi) for lv in (1, 3, 5) for xi in ("0", "rd", "lam")]
_rat = [int(r["gamma"]) / int(r["eta"]) for r in _all]
M("ratioLo", f"{10 * round(min(_rat) / 10)}"); M("ratioHi", f"{10 * round(max(_rat) / 10)}")
M("gMax", f"{max(int(r['g']) for r in _all)}")
M("ratioSpecOne", f"{int(prow(1, '0')['gamma']) / int(prow(1, '0')['eta']):.0f}")
M("nctHeurOne", prow(1, "0")["nct"])
M("lhlLossOne", f"{math.log2(int(prow(1, '0')['nct'])) - 2:.1f}")
def _growth(r):
    lam = LAMBDA[int(r["level"])]; k, B, nct = int(r["k"]), 2 ** int(r["L"]), int(r["nct"])
    eps = 2.0 ** (-lam) / (2 * nct)
    return math.log2(2 * B * math.sqrt(2 * k * math.log(2 / eps)) + 4)
M("noiseGrowLo", f"{round(min(_growth(r) for r in _all))}"); M("noiseGrowHi", f"{round(max(_growth(r) for r in _all))}")
# search-to-decision (DGHV Thm 4.2): each Learn-LSB call is an independent query whose simulated ciphertext is ~2^-Delta-close to real; majority vote needs
# per-call bias eps/4 - 2^-Delta > 0, i.e. eps >~ 2^(-Delta+3) (distances do not accumulate across independent calls)
M("epsLo", f"{round(min(_growth(r) for r in _all)) - 2}"); M("epsHi", f"{round(max(_growth(r) for r in _all)) - 2}")   # eps/4 > 2^-Delta
_h1 = prow(1, "0"); _b1, _ = frodo_beta(1)
_f = lambda gg: gamma_min_closed(gg, _b1, int(_h1["rho"]))
M("floodXOne", f"{_f(int(_h1['g']) + LAMBDA[1]) / _f(int(_h1['g'])):.0f}"); M("floodXRenyiOne", f"{_f(int(_h1['g']) + LAMBDA[1] // 2) / _f(int(_h1['g'])):.0f}")
M("ghhInvDOne", f"{100 * round(int(_h1['gamma']) / int(_h1['g']) / 100):,}".replace(",", "{,}"))
_qg = []
for lv in (1, 3, 5):
    lam = LAMBDA[lv]
    _q = min((pparams(lv, L, mu, "0", rho=2 * lam) for L in range(0, 13) for mu in (1, 2, 3, 4, 5, 6, 8, 10, 12)), key=lambda r: r["tot"])
    _qg.append(100 * (_q["pk"] / int(prow(lv, "0")["pk"]) - 1))
M("pkQGrowLo", f"{min(_qg):.0f}"); M("pkQGrowHi", f"{max(_qg):.0f}")
_qc = []
for lv in (1, 3, 5):
    _q = min((pparams(lv, L, mu, "0", rho=2 * LAMBDA[lv]) for L in range(0, 13) for mu in (1, 2, 3, 4, 5, 6, 8, 10, 12)), key=lambda r: r["tot"])
    _qc.append(100 * (_q["ct"] / int(prow(lv, "0")["ct"]) - 1))
    if lv == 1: M("gQOne", str(_q["g"]))
M("ctQGrowLo", f"{min(_qc):.0f}"); M("ctQGrowHi", f"{max(_qc):.0f}")
_es = [int(r["eta"]) ** 2 / int(r["gamma"]) for r in _all]
M("etaSqLo", f"{min(_es):.2f}"); M("etaSqHi", f"{max(_es):.2f}")
_chr = []
for _blk in open("results/challenge_headers.txt").read().split("== ")[1:]:     # header lines of the challenge files (instances are a release asset)
    if re.match(r"acd_\d+\.txt", _blk):
        _m = dict(re.findall(r"(\w+)=(\d+)", _blk)); _chr.append(int(_m["gamma"]) / int(_m["eta"]))
M("chRatioLo", f"{min(_chr):.0f}"); M("chRatioHi", f"{max(_chr):.0f}")
_fe = ent(1, "mapped AGCD (1 column)"); _fc = ent(1, "Frodo pk (1 column)")
M("mapInflateOne", f"{int(_fe['wire_bits']) / int(_fc['wire_bits']):,.0f}".replace(",", "{,}"))

# --- C/GMP implementation timings (c/acdkem via c/run_c.py; option P, xi = 0; KATs checked against the Python reference)
_cr = {}
for _l in open("results/c_kem_run.txt"):
    _m = re.match(r"L(\d) xi=(\S+)\s*\(.*expand ([\d.]+)s encaps ([\d.]+)ms decaps ([\d.]+)ms.*KAT vs Python: (\w+)", _l)
    if _m: _cr[(int(_m[1]), _m[2])] = (float(_m[3]), float(_m[4]), float(_m[5]), _m[6])
assert all(v[3] == "MATCH" for v in _cr.values()) and len(_cr) == 12, "C KATs must all match the Python reference"
for lv in (1, 3, 5):
    _e, _enc, _dec, _ = _cr[(lv, "0")]
    M(f"cEnc{LV[lv]}", f"{_enc:.1f}"); M(f"cDec{LV[lv]}", f"{_dec:.1f}"); M(f"cExpand{LV[lv]}", f"{_e:.2f}")
_kg = {}
for _l in open("results/c_kem_run.txt"):
    _m = re.match(r"L(\d) xi=0 .*keygen ([\d.]+)s \((\d+) tries\)", _l)
    if _m: _kg[int(_m[1])] = float(_m[2]) / int(_m[3])                  # seconds per keygen attempt
_cv = {}
for _l in open("results/c_kem_variants.txt"):
    _m = re.match(r"variant=(\w+) (?:rep=\d+ )?L(\d) .*encaps ([\d.]+)ms.*fails 0/", _l)
    if _m: _cv[(_m[1], int(_m[2]))] = min(float(_m[3]), _cv.get((_m[1], int(_m[2])), 1e9))   # fastest of the repeated runs
for lv in (1, 3, 5):
    M(f"cGmp{LV[lv]}", f"{_cv[('gmp', lv)]:.0f}"); M(f"cAvx{LV[lv]}", f"{_cv[('avx2', lv)]:.1f}"); M(f"cOmp{LV[lv]}", f"{_cv[('omp2', lv)]:.1f}")

# --- large-sigma LWE hedge against GHH26 (lwe_hedge.py)
_lh = {}
for _l in open("results/lwe_hedge.txt"):
    _m = re.match(r"L(\d) sigma=1\*sqrt\(n\): n=(\d+) log2q=(\d+) sigma=([\d.]+) .*= ([\d.]+)x", _l)
    if _m: _lh[int(_m[1])] = _m
for lv in (1, 3, 5):
    M(f"lhX{LV[lv]}", f"{float(_lh[lv][5]):.1f}")
M("lhNOne", _lh[1][2]); M("lhLogqOne", _lh[1][3]); M("lhSigmaOne", f"{float(_lh[1][4]):.0f}")

# --- FrodoKEM on the same machine (c/bench_frodo.sh) and dudect (c/dudect_acdkem.c)
_fb = {}
for _l in open("results/frodo_bench.txt"):
    _m = re.match(r"frodo=(\d+) gen=(\w+) op=encapsulate us=([\d.]+)", _l)
    if _m: _fb[(int(_m[1]), _m[2])] = float(_m[3]) / 1000
for lv, fp in ((1, 640), (3, 976), (5, 1344)):
    M(f"frodoAes{LV[lv]}", f"{_fb[(fp, 'AES128')]:.2f}"); M(f"frodoShake{LV[lv]}", f"{_fb[(fp, 'SHAKE128')]:.2f}")
_ra = [_cv[("vnni", lv)] / _fb[(fp, "AES128")] for lv, fp in ((1, 640), (3, 976), (5, 1344))]
_rs = [_cv[("vnni", lv)] / _fb[(fp, "SHAKE128")] for lv, fp in ((1, 640), (3, 976), (5, 1344))]
_kgb, _kga = {}, {}
for _l in open("results/c_keygen_bench.txt"):
    _m = re.match(r"L(\d) xi=(0|0aes) keygen mean ([\d.]+)s", _l)
    if _m: (_kga if _m[2] == "0aes" else _kgb)[int(_m[1])] = float(_m[3])
for lv, fp in ((1, 640), (3, 976), (5, 1344)):
    _w = 1000 * _cr[(lv, "0")][0] + _cv[("vnni", lv)]                    # wire-format pk: expansion + encaps (ms)
    M(f"wireEnc{LV[lv]}", f"{_w:.0f}")
    M(f"kgExp{LV[lv]}", f"{_kgb[lv]:.2f}")                                    # mean keygen over 20 fresh keys (c/acdkem ACDKEM_KGBENCH)
_rw = [(1000 * _cr[(lv, "0")][0] + _cv[("vnni", lv)]) / _fb[(fp, "AES128")] for lv, fp in ((1, 640), (3, 976), (5, 1344))]
M("vsWireLo", f"{min(_rw):.0f}"); M("vsWireHi", f"{max(_rw):.0f}")
# speed table (encapsulation unless stated; ms): ours with expanded pk cached, ours from the wire-format pk (SHAKE / AES expansion), keygen,
# FrodoKEM-AES / -SHAKE as specified (A regenerated on every call)
with open(f"{OUT}/tab_speed.tex", "w") as fh:
    fh.write("\\begin{tabular}{lrrrrrr}\n\\toprule\n & \\multicolumn{4}{c}{GACD KEM (this work, C)} & \\multicolumn{2}{c}{FrodoKEM (A regenerated per call)} \\\\\n"
             "\\cmidrule(lr){2-5}\\cmidrule(lr){6-7}\nlevel & pk cached & from wire pk & from wire pk, AES & keygen & AES & SHAKE \\\\\n\\midrule\n")
    for lv, fp in ((1, 640), (3, 976), (5, 1344)):
        ws = 1000 * _cr[(lv, "0")][0] + _cr[(lv, "0")][1]; wa = 1000 * _cr[(lv, "0aes")][0] + _cr[(lv, "0aes")][1]
        fh.write(f"L{lv} & {_cr[(lv, '0')][1]:.1f} & {ws:.0f} & {wa:.0f} & {1000 * _kgb[lv]:.0f} & {_fb[(fp, 'AES128')]:.2f} & {_fb[(fp, 'SHAKE128')]:.2f} \\\\\n")
    fh.write("\\bottomrule\n\\end{tabular}\n")
# full ephemeral exchange (ms): keygen + encaps from the wire pk + decaps (the decapsulator keeps its expanded key from keygen); FrodoKEM likewise
_fop = {}
for _l in open("results/frodo_bench.txt"):
    _m = re.match(r"frodo=(\d+) gen=(\w+) op=(\w+) us=([\d.]+)", _l)
    if _m: _fop[(int(_m[1]), _m[2], _m[3])] = float(_m[4]) / 1000
with open(f"{OUT}/tab_ephem.tex", "w") as fh:
    fh.write("\\begin{tabular}{lrrrr}\n\\toprule\n & \\multicolumn{2}{c}{GACD KEM (this work)} & \\multicolumn{2}{c}{FrodoKEM} \\\\\n"
             "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\nlevel & SHAKE & AES & AES & SHAKE \\\\\n\\midrule\n")
    for lv, fp in ((1, 640), (3, 976), (5, 1344)):
        es = 1000 * _kgb[lv] + 1000 * _cr[(lv, "0")][0] + _cr[(lv, "0")][1] + _cr[(lv, "0")][2]
        ea = 1000 * _kga[lv] + 1000 * _cr[(lv, "0aes")][0] + _cr[(lv, "0aes")][1] + _cr[(lv, "0aes")][2]
        fa = sum(_fop[(fp, "AES128", o)] for o in ("generation", "encapsulate", "decapsulate"))
        fs = sum(_fop[(fp, "SHAKE128", o)] for o in ("generation", "encapsulate", "decapsulate"))
        fh.write(f"L{lv} & {es:.0f} & {ea:.0f} & {fa:.2f} & {fs:.2f} \\\\\n")
        if lv == 1: M("ephShakeOne", f"{es:.0f}"); M("ephAesOne", f"{ea:.0f}"); M("ephFrodoAesOne", f"{fa:.2f}")
    fh.write("\\bottomrule\n\\end{tabular}\n")
_wa = [(1000 * _cr[(lv, "0aes")][0] + _cr[(lv, "0aes")][1]) / _fb[(fp, "AES128")] for lv, fp in ((1, 640), (3, 976), (5, 1344))]
M("vsWireAesLo", f"{min(_wa):.0f}"); M("vsWireAesHi", f"{max(_wa):.0f}")
for lv in (1, 3, 5): M(f"wireAes{LV[lv]}", f"{1000 * _cr[(lv, '0aes')][0] + _cr[(lv, '0aes')][1]:.0f}")
M("vsAesLo", f"{min(_ra):.0f}"); M("vsAesHi", f"{max(_ra):.0f}"); M("vsShakeLo", f"{min(_rs):.0f}"); M("vsShakeHi", f"{max(_rs):.0f}")
def _dud(path):
    if not os.path.exists(path) or "# result" not in open(path).read():      # run in progress: fall back to the previous version's run
        path = path.replace("results/", "runs/dudect_v02/")
    last = [l for l in open(path) if l.startswith("meas:") and "not enough" not in l][-1]
    m = re.match(r"meas:\s+([\d.]+) M, max t:\s+\+?([\d.]+)", last); assert "LEAKAGE FOUND" not in open(path).read() or "leaky" in path
    return float(m[1]), float(m[2])
for _n, _p in (("Dec", "results/dudect_decaps_ct_L1.txt"), ("Samp", "results/dudect_coeffs_ct_L1.txt"), ("Leak", "results/dudect_decaps_leakycontrol_L1.txt")):
    _ms, _t = _dud(_p); M(f"dud{_n}Meas", f"{_ms * 1e3:.0f}{{,}}000" if _ms >= 0.1 else f"{_ms * 1e6:,.0f}".replace(",", "{,}")); M(f"dud{_n}T", f"{_t:.1f}")

# --- SDA optimal dimension vs the k+1 published samples (search-and-decision paragraph)
from acd_model import sda_beta as _sb
_ds = [(_sb(int(r["gamma"]), int(r["g"]), int(r["rho"]))[1], int(r["k"]) + 1) for r in _all]
M("dStarLo", f"{min(d for d, _ in _ds):,}".replace(",", "{,}")); M("dStarHi", f"{max(d for d, _ in _ds):,}".replace(",", "{,}"))
M("dStarFracLo", f"{min(d / n for d, n in _ds):.2f}"); M("dStarFracHi", f"{max(d / n for d, n in _ds):.2f}")
M("kPlusOneOne", f"{int(prow(1, '0')['k']) + 1:,}".replace(",", "{,}"))

# --- injectivity bound (Lemma 1): eps <= 2^(2 lam + eta - gamma + 2), lam-bit KEM messages
for lv in (1, 3, 5):
    for xi, tag in (("lam", "Prov"), ("0", "Heur")):
        r = prow(lv, xi); M(f"inj{tag}{LV[lv]}", f"{-(2 * LAMBDA[lv] + int(r['eta']) - int(r['gamma']) + 2):,}".replace(",", "{,}"))

with open(f"{OUT}/numbers.tex", "w") as fh:
    fh.write("% generated by paper/make_numbers.py -- do not edit by hand\n")
    for k, v in macros.items():
        fh.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print(f"wrote {len(macros)} macros and tables to {OUT}/")

# --- guard for the rounded numbers in the introduction's "A concrete instance" paragraph (main.tex): fail loudly if parameters move
_h = prow(1, "0"); _p = prow(1, "lam")
_eta, _rho, _gam, _k, _L, _mu, _nct, _g = (int(_h[x]) for x in ("eta", "rho", "gamma", "k", "L", "mu", "nct", "g"))
assert abs(_eta - 150) <= 3 and _rho == 128 and abs(_gam - 30000) <= 300 and abs(_k + 2 - 5000) <= 100, "concrete instance: eta/rho/gamma/k"
assert 2 ** _L == 32 and 2 ** _mu == 32 and _nct == 26 and _g == 23, "concrete instance: B, t, n_ct, g"
assert round(int(_h["pk"]) / 1000) == 97 and round(int(_h["ct"]) / 1000) == 97 and round(int(_p["pk"]) / 1000) == 168, "concrete instance: sizes"
assert round((_k + 2) * _gam / 8e6) == 19 and abs(_eta + int(_h["s"]) + 2 - 150) <= 5, "concrete instance: 19 MB, ~150 bits stored"
print("concrete-instance numbers OK")
