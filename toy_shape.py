"""T4.4: SDA on toy GACD instances with the spec's SHAPE (gamma/eta ~ 85, small gap g), at a fixed lattice dimension d,
progressive BKZ <= 40, vs the 2016-estimate prediction at that d. usage: python3 toy_shape.py OUT.csv [nproc]"""
import sys, csv, math, random, time
from multiprocessing import Pool
from fpylll import IntegerMatrix, LLL, BKZ
from acd_model import min_beta_at_d
BETAS = [2, 10, 15, 20, 25, 30, 35, 40]
def run(args):
    try: return _run(args)
    except (MemoryError, RuntimeError) as e:
        gamma, eta, rho, d, seed = args
        return dict(gamma=gamma, eta=eta, rho=rho, g=eta - rho, ratio=round(gamma / eta, 1), d=d, seed=seed, beta_obs='ERR:' + type(e).__name__, beta_pred=None, secs=None)
def _run(args):
    gamma, eta, rho, d, seed = args
    R = random.Random(seed); p = R.getrandbits(eta) | (1 << (eta - 1)) | 1
    xs = [(p * (q := R.randrange(1 << (gamma - eta))) + R.randrange(-(1 << rho) + 1, 1 << rho), q) for _ in range(d)]
    x0, q0 = xs[0]; B = IntegerMatrix(d, d); s = 1 << (rho + 1); B[0, 0] = s
    for i in range(1, d): B[0, i] = xs[i][0]; B[i, i] = -x0
    def ok(M):
        return any(M[i, 0] != 0 and M[i, 0] % s == 0 and abs(M[i, 0] // s) == q0 for i in range(M.nrows))
    t = time.time(); LLL.reduction(B); got = 2 if ok(B) else None
    for b in BETAS[1:]:
        if got: break
        BKZ.reduction(B, BKZ.Param(block_size=b, max_loops=4, strategies=BKZ.DEFAULT_STRATEGY, flags=BKZ.MAX_LOOPS))
        if ok(B): got = b
    g = eta - rho
    pred = min_beta_at_d(d, (gamma - g) + 0.5 * math.log2(d) + math.log2(0.47), (d - 1) * gamma, bmin=2)
    return dict(gamma=gamma, eta=eta, rho=rho, g=g, ratio=round(gamma / eta, 1), d=d, seed=seed, beta_obs=got, beta_pred=pred, secs=round(time.time() - t))
if __name__ == "__main__":
    out = sys.argv[1]; nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    jobs = [(1700, 20, 20 - g, d, s) for d in (120, 180) for g in (14, 12, 10, 8) for s in range(2)]
    with Pool(nproc) as P, open(out, "w", newline="") as fh:
        w = None
        for r in P.imap_unordered(run, jobs):
            if w is None: w = csv.DictWriter(fh, fieldnames=list(r)); w.writeheader()
            w.writerow(r); fh.flush(); print(r, flush=True)
