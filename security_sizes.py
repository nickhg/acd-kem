"""T1/T4/T5 + CS-regime sizing for acd_kem_security.md (single prime only: CRT needs p-dependent slot encoders and
has no LWE reduction).

Encodings (both avoid the p-dependent X'):
  LB  (low-bit, DGHV-style): c = m + t(r + sum e_i x_i) mod x0, t = 2^mu; needs [x0]_p = 0 mod t (keygen rejection, prob 1/t).
  MSB (Cheon-Stehle-style):  c = sum e_i x_i + m*floor(x1/t) mod x0 with floor(x1/p) odd (prob 1/2); decode
       round(t (c mod p)/p) = q1*m mod t. Message in the MSBs, so CS truncation applies: ct = gamma - rho + 2.
  Same correctness gap g = mu + 2 + tail(lam) + 0.5 log2(k Var(e)/3) for both.
Options:
  E: ternary e, k = knapsack k_min (assumption: decisional AGCD + Knapsack(k, gamma, ternary)).
  P: binary e, k = gamma + 2 lam + 2 (CS Lemma 7 LHL): decisional AGCD only.
Regimes:
  rho = lam                      : ACD-only assumption, NOT covered by Cheon-Stehle's LWE reduction.
  CS ("LWE-covered")             : 2016/837 Lemma 3 needs noise >= m*B/eps with B = 2^(gamma-eta), i.e.
                                   rho >= gamma - eta + log2(m) + lam  <=>  eta >= (gamma + g + log2 m + lam)/2.
pk = (k+2) samples (k + x0 + x1) at eta + xi bits (CNT seeding); xi in {lam (ROM proof), 0 (heuristic)}.
"""
import math, csv
from acd_model import frodo_beta, FRODO, LAMBDA, tail
from designs import gamma_min_closed, k_min_knapsack

def size(level, option, mu, regime, xi, enc):
    lam = LAMBDA[level]; beta, _ = frodo_beta(level)
    var = 2 / 3 if option == "E" else 0.25
    k = 1500; gamma = 0
    for _ in range(300):  # joint fixed point in (k, gamma); in the CS regime rho tracks gamma (SDA depends on gamma - rho)
        g = math.ceil(mu + 2 + tail(lam) + 0.5 * math.log2(k * var / 3))
        rho_c = lam if regime == "rho=lam" else max(lam, math.ceil((gamma + g + math.log2(k + 2) + lam) / 2) - g)
        gn = math.ceil(gamma_min_closed(g, beta, rho_c))
        if option == "E":
            k2 = k_min_knapsack(0, gn, beta)
        else:
            k2 = gn + 2 * lam + 2
        if k2 == k and gn == gamma: break
        k, gamma = k2, gn
    if regime == "rho=lam":
        rho = lam; eta = rho + g; gamma = max(gamma, eta + lam)
    else:
        eta = math.ceil((gamma + g + math.log2(k + 2) + lam) / 2); rho = eta - g
        gamma = max(gamma, eta + lam)
    pk = ((k + 2) * (eta + xi) + 256) / 8
    nct = math.ceil(lam / mu)
    ct_int = (gamma - rho + 2) if enc == "MSB+trunc" else gamma
    ct = nct * ct_int / 8
    F = FRODO[level]
    return dict(level=level, option=option, regime=regime, xi=xi, enc=enc, mu=mu, g=g, rho=rho, eta=eta, gamma=gamma, k=k,
                nct=nct, pk=round(pk), ct=round(ct), tot=round(pk + ct), xfrodo=round((pk + ct) / (F["pk"] + F["ct"]), 2))

rows = []
for lv in (1, 3, 5):
    for opt in ("E", "P"):
        for reg in ("rho=lam", "CS"):
            for xi in (LAMBDA[lv], 0):
                for enc in ("LB", "MSB+trunc"):
                    best = min((size(lv, opt, mu, reg, xi, enc) for mu in (1, 2, 3, 4, 5, 6, 8, 10, 12, 16)), key=lambda r: r["tot"])
                    rows.append(best)
with open("results/security_sizes.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
for r in rows:
    print(f"L{r['level']} {r['option']} {r['regime']:7s} xi={r['xi']:3d} {r['enc']:9s} mu={r['mu']:2d} g={r['g']} eta={r['eta']:6d} rho={r['rho']:6d} "
          f"gamma={r['gamma']:6d} k={r['k']:6d} | pk={r['pk']:>10,} ct={r['ct']:>9,} tot={r['tot']:>10,} = {r['xfrodo']}x")
