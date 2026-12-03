"""Toy BKZ checks of the two binding lattice criteria.

knap: x_i random gamma-bit, e ternary length k, c = sum e_i x_i. Lattice rows (e_i | C x_i), (1 | -C c);
      success iff +-(e, 1) appears in the reduced basis.
sda : GACD samples (gamma, eta, rho), SDA lattice [[2^(rho+1), x_1..x_t], [0, -x_0 I]] (x_0 noisy);
      success iff the first coordinate / 2^(rho+1) = +-q_0 for some basis vector.
For each instance: smallest beta in BETAS (progressive BKZ, same basis) that succeeds, vs acd_model's prediction.
usage: python3 toy.py knap|sda OUT.csv [nproc]
"""
import sys, csv, random, time, math
from multiprocessing import Pool
from fpylll import IntegerMatrix, LLL, BKZ
from acd_model import min_beta_at_d

BETAS = [2, 10, 15, 20, 25, 30, 35, 40, 45, 50]


def run_bkz(B, check):
    LLL.reduction(B)
    if check(B):
        return 2
    for b in BETAS[1:]:
        if b > B.nrows:
            break
        BKZ.reduction(B, BKZ.Param(block_size=b, max_loops=8, strategies=BKZ.DEFAULT_STRATEGY, flags=BKZ.MAX_LOOPS))
        if check(B):
            return b
    return None


def knap(args):
    k, gamma, seed = args
    R = random.Random(seed)
    x = [R.getrandbits(gamma) | (1 << (gamma - 1)) for _ in range(k)]
    e = [R.choice((-1, 0, 1)) for _ in range(k)]
    c = sum(a * b for a, b in zip(e, x))
    C = 1 << (k // 2 + 8)
    B = IntegerMatrix(k + 1, k + 2)
    for i in range(k):
        B[i, i] = 1
        B[i, k + 1] = C * x[i]
    B[k, k] = 1
    B[k, k + 1] = -C * c
    tgt = e + [1, 0]
    neg = [-t for t in tgt]

    def check(M):
        for i in range(M.nrows):
            row = list(M[i])
            if row == tgt or row == neg:
                return True
        return False

    t = time.time()
    b = run_bkz(B, check)
    d = k + 1
    pred = min_beta_at_d(d, 0.5 * math.log2(2 * k / 3), gamma, bmin=2)
    return dict(kind="knap", k=k, gamma=gamma, seed=seed, d=d, beta_obs=b, beta_pred=pred, secs=round(time.time() - t, 1))


def sda(args):
    gamma, eta, rho, t_, seed = args
    R = random.Random(seed)
    p = R.getrandbits(eta) | (1 << (eta - 1))
    def sample():
        q = R.randrange(1 << (gamma - eta))
        r = R.randrange(-(1 << rho) + 1, 1 << rho)
        return p * q + r, q
    xs = [sample() for _ in range(t_ + 1)]
    x0, q0 = xs[0]
    d = t_ + 1
    B = IntegerMatrix(d, d)
    B[0, 0] = 1 << (rho + 1)
    for i in range(1, d):
        B[0, i] = xs[i][0]
        B[i, i] = -x0
    s = 1 << (rho + 1)

    def check(M):
        for i in range(M.nrows):
            v = M[i, 0]
            if v != 0 and v % s == 0 and abs(v // s) == q0:
                return True
        return False

    t = time.time()
    b = run_bkz(B, check)
    g = eta - rho
    pred = min_beta_at_d(d, (gamma - g) + 0.5 * math.log2(d) + math.log2(0.47), (d - 1) * gamma, bmin=2)
    return dict(kind="sda", gamma=gamma, eta=eta, rho=rho, g=g, d=d, seed=seed, beta_obs=b, beta_pred=pred,
                secs=round(time.time() - t, 1))


if __name__ == "__main__":
    kind, out = sys.argv[1], sys.argv[2]
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    if kind == "knap":
        jobs = [(k, gm, s) for k in (40, 60, 80) for gm in range(int(k * 1.2), int(k * 4.0), max(4, k // 8)) for s in range(3)]
        fn = knap
    else:
        # gap g small, rho = 30; vary gamma; attacker dim t+1 near predicted optimum
        jobs = []
        for g in (6, 8, 10, 12, 14):
            for gamma in (150, 200, 300, 400, 500):
                dopt = max(20, min(60, int(math.sqrt(gamma / 0.0125))))
                for s in range(2):
                    jobs.append((gamma, 30 + g, 30, dopt - 1, s))
        fn = sda
    random.Random(1).shuffle(jobs)
    with Pool(nproc) as P, open(out, "w", newline="") as fh:
        w = None
        for r in P.imap_unordered(fn, jobs):
            if w is None:
                w = csv.DictWriter(fh, fieldnames=list(r.keys()))
                w.writeheader()
            w.writerow(r)
            fh.flush()
            print(r, flush=True)
