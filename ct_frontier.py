"""Static-key frontier (option P, xi = 0, Hoeffding-bounded): min ct per pk cap, and the (pk, ct) Pareto front, from ct_opt.point.
Writes results/ct_frontier.txt (appended after ct_opt's lines, same format make_numbers parses) and results/ct_pareto.csv.
(Recreated 1 Dec: the earlier frontier files came from an ad hoc run. Since the SDA fix, gamma >= rho + 1 + Gamma(g), so raising rho
no longer shrinks the per-integer ct gamma - rho; the 'knee' of the old frontier is gone.)"""
import csv, io, contextlib
from acd_model import LAMBDA
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import ct_opt  # runs the capped optimisation and writes results/ct_opt.csv
point = ct_opt.point
CAPS = (0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0)
lines = [buf.getvalue().rstrip("\n")]; front = []
for lv in (1, 3, 5):
    lam = LAMBDA[lv]
    pts = [point(lv, L, mu, re, "0") for L in range(0, 11) for mu in (1, 2, 3, 4, 5, 6, 8, 10, 12, 16)
           for re in [0] + [int(lam * 2 ** (j / 4)) for j in range(0, 48)]]
    lines.append(f"L{lv} (xi=0): pk cap -> min ct")
    for cap in CAPS:
        ok = [p for p in pts if p["pk"] <= cap * 1e6]
        if not ok: lines.append(f"{cap:>10.1f} MB: none"); continue
        b = min(ok, key=lambda p: (p["ct"], p["pk"]))
        lines.append(f"{cap:>10.1f} MB: ct={b['ct']:>9,} B (pk {b['pk']:>11,}, rho={b['rho']}, mu={b['mu']}, L={b['L']})")
    best = None
    for p in sorted(pts, key=lambda p: (p["pk"], p["ct"])):
        if best is None or p["ct"] < best: front.append(p); best = p["ct"]
open("results/ct_frontier.txt", "w").write("\n".join(lines) + "\n")
with open("results/ct_pareto.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(front[0].keys())); w.writeheader(); w.writerows(front)
print("\n".join(lines))
