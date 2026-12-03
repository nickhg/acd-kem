"""Spec parameters for the pure-ACD KEM (option P) with a PROVED decryption-failure bound (Hoeffding).

Spec v0.3 (constant encoder A = 2^(eta-1-mu); k+1 samples): e_i uniform on [-B, B-1], B = 2^L, read as exactly L+1 bits (no rejection, constant time); H2(e) = L+1; LHL: k * H2 >= gamma + 2 lam + 2 + 2 log2(nct)
(audit A.3: union over the nct chunks gives 2^-lam total). The mean -1/2 is removed by the decryptor: mu = -1/2 sum_{i in I} r_i + r0 sum_{i in I} x_i / (2 x0)
(the second term is the shift of Q's mean), stored in sk. The centred e_i + 1/2 lie in [-(B-1/2), B-1/2], inside the Hoeffding range used below.
Noise in one chunk (c mod p minus the ideal value), given the key:
  N = sum_i e_i r_i  -  Q r0  +  m (r1/t - frac)  +  trunc,   |r_i| < 2^rho, |m (r1/t - frac)| <= 2^rho, |trunc| <= 2^(nu-1), nu = rho.
Hoeffding (e_i independent, |e_i r_i| <= B 2^rho): Pr[|sum e_i r_i| >= T] <= 2 exp(-T^2 / (2 k B^2 2^(2 rho))).
Q = floor((sum e_i x_i + m floor(x1/t)) / x0), with x_i <= x0: |Q| <= |sum e_i x_i / x0| + 2, same Hoeffding with x_i/x0 <= 1.
With eps = 2^-lam / (2 nct) for each of the two sums in each chunk (union bound over nct chunks):
  |N| <= 2^rho (2 B sqrt(2 k ln(2/eps)) + 4) =: Nmax   and correctness needs Nmax < p/(2t) <= 2^(eta-2)/t (p >= 2^(eta-1)).
So eta = rho + mu + 2 + ceil(log2(2 B sqrt(2 k ln(2/eps)) + 4)), g = eta - rho. Worst case over keys (|r_i| -> 2^rho): delta <= 2^-lam for every key.
xi variants: 0 (heuristic), s = ceil(log2(N_pk)) + 2 bits with CNT's range [0, 2^(s+eta)/p) (Renyi route, T3; N_pk = number of
compressed samples per simulated pk = k+2: DGHV-style search reductions build the pk once per run, so RD loss is per run), lam + ceil(log2(k+2)) + 2 (CNT ROM proof; audit A.1: summed over the k+2 samples gives 2^-lam).
"""
import math, csv
from acd_model import frodo_beta, FRODO, LAMBDA
from designs import gamma_min_closed

def cx0(L):
    """c_x0 = prod_{primes l <= 2^(L+1)} (1 - 1/l)^(-1): inverse density of integers free of primes <= 2^(L+1)."""
    n = 2 ** (L + 1); sieve = [True] * (n + 1); c = 1.0
    for l in range(2, n + 1):
        if sieve[l]:
            c /= 1 - 1 / l
            for m in range(l * l, n + 1, l): sieve[m] = False
    return c

def params(level, L, mu, xi_mode, rho=None):
    lam = LAMBDA[level]; beta, _ = frodo_beta(level); B = 2 ** L; H2 = L + 1
    rho = lam if rho is None else rho; nct = math.ceil(lam / mu); eps = 2.0 ** (-lam) / (2 * nct)
    gamma = 8000
    for _ in range(80):
        k = math.ceil((gamma + 2 * lam + 2 + 2 * math.log2(nct)) / H2)  # LHL per chunk, union over nct (audit A.3)
        Nb = 2 * B * math.sqrt(2 * k * math.log(2 / eps)) + 4
        g = mu + 2 + math.ceil(math.log2(Nb))
        eta = rho + g
        gn = math.ceil(max(gamma_min_closed(g, beta, rho), eta + lam))
        if gn == gamma: break
        gamma = gn
    # spec v0.3 (constant encoder): k+1 samples (x_{i0} and the k knapsack samples). Proved mode: CNT compression summed over the k+1 samples
    # (audit A.1) plus log2(2 c_x0) bits so that conditioning on key generation's acceptance event F (probability ~ 1/c_x0) keeps it <= 2^-lam.
    s = {"0": 0, "rd": math.ceil(math.log2(k + 1)) + 2,
         "lam": lam + math.ceil(math.log2(k + 1)) + 2 + math.ceil(math.log2(2 * cx0(L)))}[xi_mode]
    w = eta + s + 2  # stored delta width (offset by 2^rho)
    pk = 32 + 2 + math.ceil((k + 1) * w / 8)  # seed, i0 (2 bytes), deltas
    ct = math.ceil(nct * (gamma - rho + 1) / 8)
    F = FRODO[level]
    return dict(level=level, L=L, mu=mu, xi=xi_mode, s=s, g=g, eta=eta, rho=rho, gamma=gamma, k=k, nct=nct, pk=pk, ct=ct,
                tot=pk + ct, xfrodo=round((pk + ct) / (F["pk"] + F["ct"]), 2))

if __name__ == "__main__":
    rows = []
    for lv in (1, 3, 5):
        for xm in ("0", "rd", "lam"):
            best = min((params(lv, L, mu, xm) for L in range(0, 13) for mu in (1, 2, 3, 4, 5, 6, 8, 10, 12)), key=lambda r: r["tot"])
            rows.append(best)
            print(f"L{lv} xi={xm:3s}(s={best['s']:3d}) L={best['L']} mu={best['mu']} g={best['g']} eta={best['eta']} gamma={best['gamma']} "
                  f"k={best['k']} nct={best['nct']} | pk={best['pk']:,} ct={best['ct']:,} tot={best['tot']:,} = {best['xfrodo']}x")
    with open("results/pure_acd_params.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
