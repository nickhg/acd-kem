"""Re-optimise option P (dAGCD only, LHL) over the coefficient distribution of e.
LHL (mod x0) needs k * H2(e) >= gamma + 2 lam + 2, where H2 = collision entropy:
  binary {0,1}: H2 = 1, Var = 1/4;  uniform [-B, B], B = 2^L: H2 = log2(2B+1), Var = ((2B+1)^2 - 1)/12;
  discrete Gaussian of std s: H2 ~ log2(2 sqrt(pi) s), Var = s^2.
Correctness g = mu + 2 + tail(lam) + 0.5 log2(k Var/3) (same model as designs.py, incl. +1 for the mod-x0 quotient).
MSB encoding with honest x1 and CS truncation: ct per integer = gamma - rho + 2. pk = (k+2)(eta + xi) + seed. rho = lam.
Caveat: the LHL for non-binary coefficients mod a composite x0 needs gcd(differences, x0) = 1 (x0 free of primes <= 2^(L+1)),
or a smoothing argument; DGHV's lemma is for binary coefficients."""
import math, csv
from acd_model import frodo_beta, FRODO, LAMBDA, tail
from designs import gamma_min_closed

def dist(kind, L):
    if kind == "bin": return 1.0, 0.25
    if kind == "unif":
        B = 2 ** L; return math.log2(2 * B + 1), ((2 * B + 1) ** 2 - 1) / 12
    s = 2 ** L / 2  # gaussian std grid
    return math.log2(2 * math.sqrt(math.pi) * s), s * s

def P(level, kind, L, mu, xi):
    lam = LAMBDA[level]; beta, _ = frodo_beta(level); H2, var = dist(kind, L)
    if H2 <= 0.5: return None
    gamma = 8000
    for _ in range(80):
        k = math.ceil((gamma + 2 * lam + 2) / H2)
        g = math.ceil(mu + 2 + tail(lam) + 0.5 * math.log2(k * var / 3))
        rho = lam; eta = rho + g
        gn = math.ceil(max(gamma_min_closed(g, beta, rho), eta + lam))
        if gn == gamma: break
        gamma = gn
    pk = ((k + 2) * (eta + xi) + 256) / 8
    nct = math.ceil(lam / mu); ct = nct * (gamma - rho + 2) / 8
    F = FRODO[level]
    return dict(level=level, kind=kind, L=L, mu=mu, xi=xi, g=g, eta=eta, gamma=gamma, k=k, pk=round(pk), ct=round(ct),
                tot=round(pk + ct), xfrodo=round((pk + ct) / (F["pk"] + F["ct"]), 2))

rows = []
for lv in (1, 3, 5):
    for xi in (LAMBDA[lv], 0):
        for kind, Ls in (("bin", [0]), ("unif", range(0, 33)), ("gauss", range(1, 34))):
            for L in Ls:
                for mu in (1, 2, 3, 4, 6, 8, 12, 16):
                    r = P(lv, kind, L, mu, xi)
                    if r: rows.append(r)
with open("results/p_opt.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
for lv in (1, 3, 5):
    for xi in (LAMBDA[lv], 0):
        sub = [r for r in rows if r["level"] == lv and r["xi"] == xi]
        best = min(sub, key=lambda r: r["tot"]); binb = min((r for r in sub if r["kind"] == "bin"), key=lambda r: r["tot"])
        print(f"L{lv} xi={xi:3d}: binary best {binb['tot']:>9,} ({binb['xfrodo']}x) | OPT {best['kind']} L={best['L']} mu={best['mu']} "
              f"g={best['g']} gamma={best['gamma']} k={best['k']} pk={best['pk']:,} ct={best['ct']:,} tot={best['tot']:,} = {best['xfrodo']}x")
# profile over L at L1 xi=0 (uniform)
print("\nL1 xi=0 uniform-e profile (best mu): L, k, g, gamma, pk, ct, tot")
for L in range(0, 33, 2):
    sub = [r for r in rows if r["level"] == 1 and r["xi"] == 0 and r["kind"] == "unif" and r["L"] == L]
    b = min(sub, key=lambda r: r["tot"]); print(f"  L={L:2d} mu={b['mu']:2d} k={b['k']:6d} g={b['g']} gamma={b['gamma']:6d} pk={b['pk']:>8,} ct={b['ct']:>7,} tot={b['tot']:>8,}")
