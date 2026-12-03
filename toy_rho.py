"""Check (1 Dec): does SDA depend on gamma or on gamma - rho? GGM16 SDA lattice (vol 2^(rho+1) x0^t). Instances with the same g
and gamma but large rho. Old model (acd_model.sda_beta, vol (d-1)gamma) vs corrected (vol + rho + 1, i.e. gamma -> gamma - rho - 1).
Success = first reduced vector's first coordinate / 2^(rho+1) equals +-q0."""
import random, sys, math
from fpylll import IntegerMatrix, LLL, BKZ
def trial(gamma, eta, rho, d, beta, seed):
    R = random.Random(seed); p = R.getrandbits(eta) | (1 << (eta - 1)) | 1
    qs = [R.randrange(2 ** (gamma - eta)) for _ in range(d)]; rs = [R.randrange(-2 ** rho, 2 ** rho) for _ in range(d)]
    xs = [p * q + r for q, r in zip(qs, rs)]
    A = IntegerMatrix(d, d); A[0, 0] = 2 ** (rho + 1)
    for j in range(1, d): A[0, j] = xs[j]; A[j, j] = -xs[0]
    LLL.reduction(A)
    if beta > 2: BKZ.reduction(A, BKZ.Param(block_size=beta))
    return any(abs(A[i, 0]) == qs[0] * 2 ** (rho + 1) for i in range(3))
if __name__ == "__main__":
    for gamma, eta, rho in ((600, 456, 450), (600, 206, 200), (600, 16, 10)):
        for d in (40, 80, 120):
            ok = sum(trial(gamma, eta, rho, d, 20, s) for s in range(3))
            print(f"gamma={gamma} eta={eta} rho={rho} g={eta-rho} gamma-rho={gamma-rho} d={d} BKZ-20: {ok}/3", flush=True)
