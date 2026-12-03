"""Static-key parameter sets: minimise ct subject to pk <= cap, option P, Hoeffding-bounded delta.
rho is a free knob >= lam (SDA and the noise model depend on g only; the noise search gets harder). eta = rho + g;
gamma >= max(gamma_min(g), eta + lam) (CS guess-q attack on truncation); ct per integer = gamma - rho + 1 (CS truncation, nu = rho).
CAVEAT: CS 2016/837 App.: known attacks "do not say much" when gamma - rho is small; this corner is less studied."""
import math, csv
from acd_model import frodo_beta, FRODO, LAMBDA
from designs import gamma_min_closed

def point(level, L, mu, rho_extra, xi_mode):
    lam = LAMBDA[level]; beta, _ = frodo_beta(level); B = 2 ** L; H2 = L + 1   # v0.3: e in [-B, B-1], 2B values (was log2(2B+1))
    nct = math.ceil(lam / mu); eps = 2.0 ** (-lam) / (2 * nct); rho = lam + rho_extra
    gamma = 8000
    for _ in range(100):
        k = math.ceil((gamma + 2 * lam + 2 + 2 * math.log2(nct)) / H2)   # v0.3: LHL per chunk, union over nct (as pure_acd_params)
        g = mu + 2 + math.ceil(math.log2(2 * B * math.sqrt(2 * k * math.log(2 / eps)) + 4))
        eta = rho + g
        gn = math.ceil(max(gamma_min_closed(g, beta, rho), eta + lam))
        if gn == gamma: break
        gamma = gn
    s = {"0": 0, "lam": lam}[xi_mode]
    pk = 32 + 2 + math.ceil((k + 1) * (eta + s + 2) / 8)   # v0.3: seed, i0, k+1 deltas (was 36 + (k+2))
    ct = math.ceil(nct * (gamma - rho + 1) / 8)
    return dict(level=level, xi=xi_mode, L=L, mu=mu, rho=rho, g=g, eta=eta, gamma=gamma, k=k, nct=nct, pk=pk, ct=ct)

rows = []
for lv in (1, 3, 5):
    lam = LAMBDA[lv]
    for xm in ("0", "lam"):
        pts = [point(lv, L, mu, re, xm) for L in range(0, 11) for mu in (1, 2, 3, 4, 5, 6, 8, 10, 12, 16)
               for re in [0] + [int(lam * 2 ** (j / 4)) for j in range(0, 40)]]
        for cap in (10**6, 2 * 10**6):
            ok = [p for p in pts if p["pk"] <= cap]
            b = min(ok, key=lambda p: (p["ct"], p["pk"]))
            b["cap"] = cap; rows.append(b)
            print(f"L{lv} xi={xm:3s} pk<={cap/1e6:.0f}MB: ct={b['ct']:>7,} B  pk={b['pk']:>9,}  (L={b['L']} mu={b['mu']} rho={b['rho']} g={b['g']} "
                  f"eta={b['eta']} gamma={b['gamma']} k={b['k']} nct={b['nct']})")
with open("results/ct_opt.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
