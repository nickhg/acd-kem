"""Does sample amplification help SDA when the independent samples are below GGM's necessary dimension?

GACD(gamma, eta, rho) with GGM's necessary t+1 > (gamma - rho)/(eta - rho) = need.  Cases (same d for the lattice):
  control : d independent samples                       (expected: SDA recovers q0)
  under   : m < need independent samples, no amplification
  amp     : the same m originals, amplified to d by signed pair differences x_i - x_j (dependent samples)
  amp_ok  : m > need originals amplified to d          (expected: recovers q0)
Success = LLL/BKZ first vector has |a| = q0 (a = first coordinate / 2^(rho+1)).
Also reports the expected number of spurious vectors as short as the target: ~2^(gamma-eta - g*m_indep).
"""
import math, random, sys
from fpylll import IntegerMatrix, LLL, BKZ


def sample(p, gamma, rho, rnd):
    Q = (1 << gamma) // p
    return p * rnd.randrange(Q) + rnd.randrange(-(1 << rho), (1 << rho) + 1)


def sda(xs, x0, rho, block):
    d = len(xs)
    A = IntegerMatrix(d + 1, d + 1)
    A[0, 0] = 1 << (rho + 1)
    for i, x in enumerate(xs):
        A[0, i + 1] = x
        A[i + 1, i + 1] = -x0
    LLL.reduction(A)
    if block > 2:
        BKZ.reduction(A, BKZ.Param(block_size=block))
    return abs(A[0, 0]) >> (rho + 1)


def trial(gamma, eta, rho, m, d, amp, block, rnd):
    p = rnd.getrandbits(eta) | (1 << (eta - 1)) | 1
    x0 = sample(p, gamma, rho, rnd)
    q0 = (x0 + p // 2) // p   # exact integer rounding (float x0/p loses precision at 400 bits)
    orig = [sample(p, gamma, rho, rnd) for _ in range(m)]
    if amp:
        pairs = [(i, j) for i in range(m) for j in range(i + 1, m)]
        rnd.shuffle(pairs)
        xs = orig + [orig[i] - orig[j] for i, j in pairs[: max(0, d - m)]]
    else:
        xs = orig
    return sda(xs[:d], x0, rho, block) == q0


if __name__ == "__main__":
    gamma, eta, rho = 400, 40, 10
    g = eta - rho
    need = (gamma - rho) / g
    rnd = random.Random(7)
    T = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    print(f"GACD(gamma={gamma}, eta={eta}, rho={rho}), g={g}, GGM need t+1 > {need:.1f}")
    for lab, m, d, amp in (("control (d indep)", 40, 40, False), ("under (m indep)", 10, 10, False),
                           ("amp (m indep -> d)", 10, 40, True), ("amp_ok (m>need -> d)", 16, 40, True)):
        ok = sum(trial(gamma, eta, rho, m, d, amp, 10, rnd) for _ in range(T))
        spur = (gamma - eta) - g * min(m, d)
        print(f"{lab:22s} m_indep={m:3d} d={d:3d}: recovered q0 in {ok}/{T}   log2 E[spurious] ~ {spur:+d}")
