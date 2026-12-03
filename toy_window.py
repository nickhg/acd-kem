"""The planted number-balancing window.

Ternary relations u in {-1,0,1}^t \\ {0} with |sum u_i x_i| < W, W = 2^rho * sqrt(t), counted exactly by meet-in-the-middle,
for GACD(gamma, eta, rho) samples vs uniform gamma-bit samples.  Predicted:
  planted relations (u ⊥ q) appear once t > (gamma - eta)/log2 3;  random ones once t > (gamma - rho)/log2 3.
Counts are over u up to sign (u and -u counted once). Also counts u ⊥ q exactly (sum u_i q_i = 0) for the GACD samples.
A gamma of = 120 is out of reach for exact counting (3^50 at the planted threshold); we use gamma = 40, eta = 16, rho = 6.
"""
import itertools, math, random, sys
import numpy as np


def half_sums(v):
    """All ternary combinations of v (3^len(v) sums), as int64 (callers keep |sum| < 2^62)."""
    s = np.zeros(1, dtype=np.int64)
    for x in v:
        s = np.concatenate([s - x, s, s + x])
    return s


def count_window(xs, W):
    """#{u != 0 ternary : |sum u x| < W} / 2 (up to sign), by MITM."""
    h = len(xs) // 2
    A = half_sums(xs[:h]); B = np.sort(half_sums(xs[h:]))
    lo = np.searchsorted(B, -A - W, side="right")   # B > -A - W
    hi = np.searchsorted(B, -A + W, side="left")    # B < -A + W
    tot = int((hi - lo).sum()) - 1                  # remove u = 0
    return tot // 2


def count_exact_zero(qs):
    h = len(qs) // 2
    A = half_sums(qs[:h]); B = np.sort(half_sums(qs[h:]))
    lo = np.searchsorted(B, -A, side="left"); hi = np.searchsorted(B, -A, side="right")
    return (int((hi - lo).sum()) - 1) // 2


def main(gamma=40, eta=16, rho=6, tmin=10, tmax=24, seed=3):
    rnd = random.Random(seed)
    p = rnd.getrandbits(eta) | (1 << (eta - 1)) | 1
    Q = (1 << gamma) // p
    tp, tr = (gamma - eta) / math.log2(3), (gamma - rho) / math.log2(3)
    print(f"GACD(gamma={gamma}, eta={eta}, rho={rho}), g={eta-rho}. Predicted thresholds: planted t > {tp:.1f}, random t > {tr:.1f}. W = 2^rho*sqrt(t)")
    print(" t   GACD |sum|<W   of which u⊥q (all u⊥q)   uniform |sum|<W   E[random] = 3^t*2W/(2*sd)/sqrt(2pi)... (rough)")
    qs_all = [rnd.randrange(Q) for _ in range(tmax)]
    rs_all = [rnd.randrange(-(1 << rho), (1 << rho) + 1) for _ in range(tmax)]
    us_all = [rnd.getrandbits(gamma) for _ in range(tmax)]
    rows = []
    for t in range(tmin, tmax + 1):
        W = int((1 << rho) * math.sqrt(t))
        xs = [p * q + r for q, r in zip(qs_all[:t], rs_all[:t])]
        n_g = count_window(xs, W)
        n_q = count_exact_zero(qs_all[:t])
        # u ⊥ q AND |sum u r| < W: count via MITM on the pair (sum u q, sum u r) -> encode as one integer with big shift
        SH = 1 << 24
        enc = [q * SH + r for q, r in zip(qs_all[:t], rs_all[:t])]
        n_qw = count_window(enc, W) if True else 0   # |sum u q * SH + sum u r| < W with W << SH  <=>  sum u q = 0 and |sum u r| < W
        n_u = count_window(us_all[:t], W)
        sd = math.sqrt(2 * t / 3) * (1 << gamma) / math.sqrt(3)  # sd of sum u x for uniform x in [0,2^gamma), ternary u
        e_rand = (3 ** t / 2) * (2 * W) / (sd * math.sqrt(2 * math.pi))
        rows.append((t, n_g, n_qw, n_q, n_u, e_rand))
        print(f"{t:2d}  {n_g:12d}   {n_qw:10d} ({n_q:8d})   {n_u:14d}   {e_rand:12.2f}")
        sys.stdout.flush()
    return rows


if __name__ == "__main__":
    main()
