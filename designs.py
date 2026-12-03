"""Analytic sizing of ACD KEM designs.

Unified family (single prime = CRT with ell=1; DGHV-style ~ L=0):
  pk  : k seeded/compressed samples (ell*eta + lam bits each) + ell slot encoders (same size) + seed
  Enc : c = (sum_i e_i x_i + sum_j m_j * X'_j) mod x0, x0 = p q0 + r0 NOISY (e_i uniform in [-2^L, 2^L]).
        Reduction is needed for IND-CPA (unreduced, the shift m X' is ~2^-5 of c's spread: non-negligible SD).
        Quotient Q ~ tail*sqrt(k var_e/3) adds Q*r0 noise; modelled as Gaussian with the same std as sum e_i r_i
        times tail -> +1 bit of gap (conservative). |c| = gamma bits.
  Dec : per slot j, (c mod p_j) carries mu bits above the noise
Constraints (target: Frodo's primal beta* per level, same estimator code):
  (1) correctness: g = eta - rho >= mu + 1 + tail(lam) + log2 std(sum e_i r_i / 2^rho)
  (2) SDA on base samples (gap g): gamma >= gamma_min_sda(g)       [closed form, checked numerically]
  (3) CRT: gamma >= ell*eta + lam
  (4) knapsack hiding: lattice recovery of e from c needs beta >= beta*  -> min k
  (5) rho >= rho_min (noise search), default rho = lam
Key: K = lam transported bits (128/192/256), n_ct = ceil(K / (ell*mu)) integers.
"""
import math, csv, sys
from acd_model import (log2delta, frodo_beta, FRODO, LAMBDA, tail, knapsack_beta, sda_beta, usvp_ok)


def gamma_min_closed(g, beta, rho):
    """Smallest gamma with SDA needing BKZ-beta. The GGM16 SDA lattice has volume 2^(rho+1) x0^(d-1), so the condition depends on
    gamma - rho - 1, not gamma (fixed 1 Dec: earlier versions dropped the rho + 1 and were optimistic by rho + 1 bits of gamma; this matters
    whenever rho is a non-negligible fraction of gamma). Equivalently: dropping the low rho bits of every sample gives GACD(gamma - rho, g, ~0)."""
    ld = log2delta(beta)
    x = g + 2 * beta * ld - 0.5 * math.log2(beta) - math.log2(0.47)
    # need d* = x/(2 ld) >= beta for the closed form; otherwise d = beta is the attacker's best
    if x / (2 * ld) >= beta:
        return rho + 1 + x * x / (4 * ld)
    # d = beta: attack iff g >= gamma/beta + (beta - 2beta) ld + 0.5log beta + log .47  -> gamma_min = beta*(g + beta ld - 0.5 log beta - log .47)
    return rho + 1 + max(beta * (g + beta * ld - 0.5 * math.log2(beta) - math.log2(0.47)), 1.0)


def k_min_knapsack(L, gamma, beta):
    """Smallest k with knapsack recovery needing beta >= beta (checked at beta-1)."""
    def broken(k):
        d = k + 1
        lt = L + 0.5 * math.log2(k / 3) if L > 0 else 0.5 * math.log2(2 * k / 3)
        for b in (beta - 1,):
            if b <= d and usvp_ok(b, d, lt, gamma):
                return True
        if d < beta:  # exact SVP in dim d < beta is cheaper than the target; treat solvable if usvp at beta=d
            return usvp_ok(d, d, lt, gamma)
        return False
    lo, hi = 2, 1 << 24
    if broken(hi):
        return None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if broken(mid):
            lo = mid
        else:
            hi = mid
    return hi


def var_e(L):
    B = 1 << L if L > 0 else 1  # L=0 -> ternary {-1,0,1}
    return ((2 * B + 1) ** 2 - 1) / 12


def design(level, ell, mu, L, beta, rho=None, kbits=None, xi=None, trunc=False):
    """trunc: Cheon-Stehle ciphertext truncation (2016/837 App.): drop the low rho bits of c, ct = gamma - rho + 2 bits;
    requires gamma - eta >= lam (their guess-q attack). rho is NOT a free knob: SDA depends on gamma - rho (see gamma_min_closed).
    xi: bits of the CNT random multiple xi_i*p per stored correction (None -> lam, as in CNT12; 0 -> heuristic, Remark 2)."""
    lam = LAMBDA[level]
    rho = lam if rho is None else rho
    K = kbits or lam
    k = 1000
    for _ in range(30):  # fixed point: g depends on k, gamma on g, k on gamma
        noise = 0.5 * math.log2(k * var_e(L) / 3)  # std of sum e_i r_i, r uniform (-2^rho,2^rho)
        g = math.ceil(mu + 1 + tail(lam) + noise + 1)  # +1: quotient*r0 from the mod-x0 reduction
        eta = rho + g
        gamma = math.ceil(max(gamma_min_closed(g, beta, rho), ell * eta + lam, eta + lam))
        k2 = k_min_knapsack(L, gamma, beta)
        if k2 is None:
            return None
        if k2 == k:
            break
        k = k2
    per = ell * eta + (lam if xi is None else xi)
    pk_bits = (k + ell + 1) * per + 256  # k samples, ell slot encoders, noisy x0
    ct_int = gamma - rho + 2 if trunc else gamma
    nct = math.ceil(K / (ell * mu))
    binding = "SDA" if gamma_min_closed(g, beta, rho) >= ell * eta + lam else "CRT"
    return dict(level=level, ell=ell, mu=mu, L=L, rho=rho, g=g, eta=eta, gamma=gamma, k=k, nct=nct,
                pk=math.ceil(pk_bits / 8), ct=math.ceil(nct * ct_int / 8), binding=binding)


def sweep(level, beta, ells, mus, Ls, rho=None, xi=None, trunc=False, rhos=None):
    out = []
    for ell in ells:
        for mu in mus:
            if ell * mu > 4 * LAMBDA[level]:
                continue
            for L in Ls:
                for rh in (rhos or [rho]):
                    r = design(level, ell, mu, L, beta, rh, xi=xi, trunc=trunc)
                    if r:
                        r["tot"] = r["pk"] + r["ct"]
                        out.append(r)
    return out


def pareto(rows):
    rows = sorted(rows, key=lambda r: (r["pk"], r["ct"]))
    front, best_ct = [], math.inf
    for r in rows:
        if r["ct"] < best_ct:
            front.append(r)
            best_ct = r["ct"]
    return front


if __name__ == "__main__":
    rho_frac = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0  # rho = rho_frac * lam
    xi = int(sys.argv[2]) if len(sys.argv) > 2 else None  # CNT xi bits (default lam)
    trunc = len(sys.argv) > 3 and sys.argv[3] == 'trunc'  # CS truncation + sweep rho in lam*{1,2,4,..,256}
    ells = sorted(set([1, 2, 4, 8, 12, 16, 24, 32, 48, 64, 96, 128, 160, 192, 256, 320, 384, 512]))
    mus = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256]
    Ls = [0, 1, 2, 4, 6, 8, 10, 12, 16, 20, 24, 32, 40, 48, 64]
    allrows = []
    for lv in (1, 3, 5):
        beta, _ = frodo_beta(lv)
        rows = sweep(lv, beta, ells, mus, Ls, round(rho_frac * LAMBDA[lv]), xi, trunc,
                     [LAMBDA[lv] * f for f in (1, 2, 4, 8, 16, 32, 64, 128, 256)] if trunc else None)
        for r in rows:
            r["beta"] = beta
        allrows += rows
        F = FRODO[lv]
        print(f"\n=== L{lv}: beta*={beta}  {F['name']} pk+ct={F['pk']+F['ct']}")
        for tag, key in (("min ct", "ct"), ("min pk", "pk"), ("min pk+ct", "tot")):
            r = min(rows, key=lambda r: r[key])
            print(f"{tag:10s} {r}")
        s1 = [r for r in rows if r["ell"] == 1]
        r = min(s1, key=lambda r: r["tot"])
        print(f"{'1-prime':10s} {r}")
        print("pareto (pk, ct):")
        for r in pareto(rows):
            print(f"   pk={r['pk']:>10} ct={r['ct']:>8}  ell={r['ell']} mu={r['mu']} L={r['L']} rho={r['rho']} k={r['k']} g={r['g']} gamma={r['gamma']} {r['binding']}")
    tag = (f"_rho{rho_frac:g}lam" if rho_frac != 1.0 else "") + (f"_xi{xi}" if xi is not None else "") + ("_trunc" if trunc else "")
    with open(f"results/designs{tag}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(allrows[0].keys()))
        w.writeheader()
        w.writerows(allrows)
