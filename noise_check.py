"""Measured decryption noise vs the decoding threshold A/2 (spec v0.3, A = 2^(eta-1-mu)): log2(max |noise| / (A/2)) over many chunks; should be << 0
(the model allows a tail(lam) ~ 3.7-4 bit Gaussian margin, so the typical max over N chunks sits ~ -2.5 bits or lower)."""
import sys, math, gmpy2
from gmpy2 import mpz
from pure_acd_kem import spec, XOF, keygen, expand_pk, msg_from_bytes
lv = int(sys.argv[1]); N = int(sys.argv[2]) if len(sys.argv) > 2 else 200
P = spec(lv, "0"); rnd = XOF(b"noise-%d" % lv, "rng")
pk, sk = keygen(P, rnd); xs = expand_pk(P, pk); p, mu = sk[0], sk[3]; t, L, nu = P["t"], P["L"], P["nu"]
seed, i0, _ = pk; x0 = xs[i0]; others = [x for i, x in enumerate(xs) if i != i0]
A = mpz(1) << (P["eta"] - 1 - P["mu"]); worst = -1e9; B = 1 << L
for trial in range(N):
    r = XOF(b"c%d" % trial, "e"); m = int(r.bits(P["mu"]))
    acc = mpz(0)
    for x in others:  # spec v0.2: e uniform on [-B, B-1] (L+1 bits), mean removed by mu below
        acc += (int(r.bits(L + 1)) - B) * x
    c = (acc + m * A) % x0
    c = ((c >> nu) << nu) + (mpz(1) << (nu - 1))
    target = m * A  # ideal residue (spec v0.3: constant encoder)
    res = int((c - mu) % p); diff = (res - float(target)) % float(p)
    if diff > p / 2: diff -= float(p)
    worst = max(worst, math.log2(abs(diff) + 1) - math.log2(A / 2))
print(f"L{lv}: {N} chunks, worst log2(|noise| / (A/2)) = {worst:.2f}  (failure iff >= 0)")
