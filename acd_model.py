"""Analytic cost model for ACD-based KEMs vs FrodoKEM.

Everything is in log2 unless stated otherwise.
Lattice success criterion: 2016 estimate (ADPS16/AGVW17):
    0.5*log2(beta/d) + log2||t|| <= (2*beta - d)*log2(delta_beta) + logvol/d
The same function is used for ACD (SDA, knapsack) and for Frodo (primal uSVP, Kannan embedding).
"""
import math
from functools import lru_cache

LN2 = math.log(2)


# small-beta root-Hermite factors (LLL / Gama-Nguyen / Chen-Nguyen experiments); formula from beta >= 50
_SMALL = {2: 1.0219, 20: 1.0128, 50: None}  # monotone: LLL, BKZ-20 (Gama-Nguyen), then the formula


@lru_cache(maxsize=None)
def log2delta(beta):
    b = float(beta)
    if b < 50:
        ks = sorted(_SMALL)
        lo = max(k for k in ks if k <= max(b, 2))
        hi = min(k for k in ks if k > lo)
        dlo = math.log2(_SMALL[lo])
        dhi = math.log2(_SMALL[hi]) if _SMALL[hi] else log2delta(50)
        return dlo + (dhi - dlo) * (b - lo) / (hi - lo)
    return math.log2(((math.pi * b) ** (1 / b) * b / (2 * math.pi * math.e)) ** (1 / (2 * (b - 1))))


def usvp_ok(beta, d, logt, logvol):
    return 0.5 * math.log2(beta / d) + logt <= (2 * beta - d) * log2delta(beta) + logvol / d


def min_beta_at_d(d, logt, logvol, bmin=50):
    """Smallest beta in [bmin, d] with usvp_ok, or None. Success is monotone in beta for fixed d."""
    if d < bmin or not usvp_ok(d, d, logt, logvol):
        return None
    lo, hi = bmin, d
    if usvp_ok(lo, d, logt, logvol):
        return lo
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if usvp_ok(mid, d, logt, logvol):
            hi = mid
        else:
            lo = mid
    return hi


def dgrid(dmin, dmax, ratio=1.01):
    d = dmin
    out = []
    while d <= dmax:
        out.append(int(d))
        d = max(d * ratio, d + 1)
    return sorted(set(out))


def min_beta(f, dmin, dmax):
    """f(d) -> (logt, logvol). Minimise beta over the attacker's choice of d. Returns (beta, d)."""
    best = (math.inf, None)
    for d in dgrid(dmin, dmax):
        lt, lv = f(d)
        b = min_beta_at_d(d, lt, lv)
        if b is not None and b < best[0]:
            best = (b, d)
    return best


# ---------------------------------------------------------------- Frodo
FRODO = {  # n, log2 q, sigma, (pk, ct, sk) bytes from the round-3 spec
    1: dict(name="FrodoKEM-640", n=640, logq=15, sigma=2.8, pk=9616, ct=9720, sk=19888),
    3: dict(name="FrodoKEM-976", n=976, logq=16, sigma=2.3, pk=15632, ct=15744, sk=31296),
    5: dict(name="FrodoKEM-1344", n=1344, logq=16, sigma=1.4, pk=21520, ct=21632, sk=43088),
}
LAMBDA = {1: 128, 3: 192, 5: 256}


def frodo_beta(level):
    P = FRODO[level]
    n, lq, s = P["n"], P["logq"], P["sigma"]
    best = (math.inf, None)
    for m in range(n // 4, n + 9):  # attacker uses m <= n + nbar samples
        d = m + n + 1
        b = min_beta_at_d(d, math.log2(s) + 0.5 * math.log2(d), m * lq)
        if b is not None and b < best[0]:
            best = (b, d)
    return best


# ---------------------------------------------------------------- ACD: SDA on base samples
C_UNIFORM = 0.47                # GGM16 (sqrt(2)/3 rounded; kept so earlier results are unchanged), q uniform in [0,Q), r uniform in [-2^rho, 2^rho] (rho = a BOUND)
C_STD = math.sqrt(2 / 3)        # 0.816: q uniform, r with STANDARD DEVIATION 2^rho (e.g. Gaussian; LWE/Frodo convention)


def sda_beta(gamma, g, rho, dmax=None, tconst=C_UNIFORM):
    """SDA (GGM16 §3) on GACD samples with gap g = eta - rho. Target ~ sqrt(d)*tconst*2^(gamma-g); volume 2^(rho+1) x0^(d-1).
    tconst = rms(q0 r_i - q_i r0) / (Q 2^rho): C_UNIFORM when 2^rho bounds uniform noise (our GACD designs), C_STD when 2^rho is a
    standard deviation (anything mapped from LWE). Checked empirically on CS Lemma 3 output in map_moments.py (1 Dec).
    (Fixed 1 Dec: the rho + 1 does not cancel; it was dropped before. Cross-checked against lattice-estimator's GSA, sda_estimator_check.sage.)"""
    dmax = dmax or 200000

    def f(d):
        return (gamma - g) + 0.5 * math.log2(d) + math.log2(tconst), (d - 1) * gamma + rho + 1

    return min_beta(f, 60, dmax)


def gamma_min_sda(g, beta_star, rho, dmax=None):
    """Smallest gamma such that SDA needs beta >= beta_star."""
    lo, hi = max(g + 1, 64), 1 << 26
    while hi - lo > max(1, lo // 2000):
        mid = (lo + hi) // 2
        if sda_beta(mid, g, rho, dmax)[0] >= beta_star:
            hi = mid
        else:
            lo = mid
    return hi


def gamma_formula_gn(g, beta_star):
    """Gama-Nguyen back-of-envelope: gamma = g^2 / (4 log2 delta)."""
    return g * g / (4 * log2delta(beta_star))


def gamma_formula_2016(g, beta_star):
    """Corrected back-of-envelope: gamma = (g + 2 beta log2 delta)^2 / (4 log2 delta)."""
    ld = log2delta(beta_star)
    return (g + 2 * beta_star * ld) ** 2 / (4 * ld)


# ---------------------------------------------------------------- noise headroom
def tail(lam):
    """log2 of the Gaussian tail multiplier z with Pr[|N(0,1)| > z] <= 2^-lam."""
    return math.log2(math.sqrt(2 * lam * LN2))


def knapsack_beta(k, L, gamma):
    """Lattice attack recovering small e (|e_i| <= 2^L uniform, k terms) from c = sum e_i x_i mod x0.
    Dim k+1, vol ~ 2^gamma, target ~ sqrt(k/3) 2^L. Returns beta (inf if no d <= k+1 works)."""
    d = k + 1
    return min_beta_at_d(d, L + 0.5 * math.log2(k / 3), gamma) or math.inf


if __name__ == "__main__":
    for lv in (1, 3, 5):
        b, d = frodo_beta(lv)
        print(f"{FRODO[lv]['name']}: primal beta={b} d={d} coreSVP c={0.292*b:.1f} q={0.265*b:.1f}")
