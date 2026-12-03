"""Reference implementation (Python + gmpy2) of the pure-ACD KEM, option P, spec v0.3.

Unoptimised and NOT constant time. Research prototype only.

IND-CPA core (security: decisional small-noise AGCD + LHL, ROM for the seeded pk):
  KeyGen: p uniform odd eta-bit. For i < k+1: chi_i = SHAKE(seed||i) (gamma bits), r_i <- [-2^rho, 2^rho), xi_i <- [0, ceil(2^(s+eta)/p)),
          delta_i = (chi_i mod p) + xi_i*p - r_i, x_i = chi_i - delta_i = p*q_i + r_i.
          i0 = argmax x_i (public; plays x0). Restart unless x0 has no prime factor <= 2^(L+1) (a public predicate of the samples).
          pk = (seed, i0, delta_0..delta_k).
  Enc(m in Z_t^nct; coins): per chunk j, e_j <- U[-2^L, 2^L - 1]^k over the k samples other than i0, read as exactly L+1 bits each
          (no rejection) from its own fixed-length stream SHAKE("acd-e" | coins | j as 2 bytes);
          c_j = (sum_i e_ji x_i + m_j * A) mod x0 with the public constant A = 2^(eta-1-mu), sent truncated: c_j >> nu (nu = rho).
  Dec: c = (c_j << nu) + 2^(nu-1); c' = (c - mu) mod p; w = floor((c' + A/2) / A); m_j = w if w < t else 0.
       (p >= 2^(eta-1) = tA, so the t message points are A apart mod p with a wrap-around gap >= A; correct when |noise| < A/2.)
       mu = round(-1/2 sum_{i in I} r_i + r0 sum_{i in I} x_i / (2 x0)) removes the mean of the noise caused by E[e_i] = -1/2 (in sk).
KEM: FO with implicit rejection (re-encryption check). (K, coins) = G(m || H(pk)); key = KDF(K || H(ct)) on success, KDF(z || H(ct)) on failure.
"""
import hashlib, os, sys, time, math
import gmpy2
from gmpy2 import mpz

from pure_acd_params import params as _spec_params

def spec(level, xi_mode, prg="shake"):
    """Spec parameters (pure_acd_params.py: Hoeffding-bounded decryption failure <= 2^-lam, symmetric e on [-2^L, 2^L])."""
    best = min((_spec_params(level, L, mu, xi_mode) for L in range(0, 13) for mu in (1, 2, 3, 4, 5, 6, 8, 10, 12)),
               key=lambda r: r["tot"])
    P = dict(lam={1: 128, 3: 192, 5: 256}[level], L=best["L"], mu=best["mu"], eta=best["eta"], rho=best["rho"],
             gamma=best["gamma"], k=best["k"], s=best["s"], xi_mode=xi_mode)
    P["t"] = 1 << P["mu"]; P["nct"] = math.ceil(P["lam"] / P["mu"]); P["nu"] = P["rho"]; P["prg"] = prg
    return P


def shake(*parts, nbytes):
    h = hashlib.shake_256()
    for x in parts:
        h.update(x if isinstance(x, bytes) else str(x).encode())
        h.update(b"|")
    return h.digest(nbytes)


class XOF:
    """Deterministic randomness stream (SHAKE-256 in counter mode)."""
    def __init__(self, seed, label):
        self.seed, self.label, self.ctr, self.buf = seed, label, 0, b""

    def bytes(self, n):
        while len(self.buf) < n:
            self.buf += shake(self.seed, self.label, self.ctr, nbytes=4096)
            self.ctr += 1
        out, self.buf = self.buf[:n], self.buf[n:]
        return out

    def bits(self, nbits):
        return mpz(int.from_bytes(self.bytes((nbits + 7) // 8), "big")) >> (8 * ((nbits + 7) // 8) - nbits)


def chi(seed, i, gamma, prg="shake"):
    """chi_i = top gamma bits of SHAKE(seed | "chi" | i), or (option "aes", as in FrodoKEM-AES) of AES-128-CTR under K = SHAKE(seed | "chi-aes")[:16]
    with initial counter block i (4 bytes BE) || 0^12 (128-bit big-endian increment)."""
    nb = (gamma + 7) // 8
    if prg == "aes":
        from cryptography.hazmat.primitives.ciphers import Cipher, algorithms, modes
        key = shake(seed, "chi-aes", nbytes=16)
        b = Cipher(algorithms.AES(key), modes.CTR(i.to_bytes(4, "big") + bytes(12))).encryptor().update(bytes(nb))
    else:
        b = shake(seed, "chi", i, nbytes=nb)
    return mpz(int.from_bytes(b, "big")) >> (8 * nb - gamma)


def expand_pk(P, pk):
    seed, i0, deltas = pk
    off = mpz(1) << P["rho"]
    return [chi(seed, i, P["gamma"], P["prg"]) - (d - off) for i, d in enumerate(deltas)]


def keygen(P, rnd):
    # Restart loop (was recursive: each rejected attempt's ~k*gamma-bit sample list stayed on the stack -> MemoryError at L3/L5).
    while True:
        out = _keygen_try(P, rnd)
        if out is not None:
            return out


def _keygen_try(P, rnd):
    eta, rho, gamma, k = P["eta"], P["rho"], P["gamma"], P["k"]
    p = rnd.bits(eta) | (mpz(1) << (eta - 1)) | 1
    seed = rnd.bytes(32)
    deltas, xs = [], []
    xi_range = ((mpz(1) << (P['s'] + eta)) + p - 1) // p  # CNT range [0, 2^(s+eta)/p)
    off = mpz(1) << rho
    for i in range(k + 1):
        c = chi(seed, i, gamma, P["prg"])
        r = rnd.bits(rho + 1) - off  # in [-2^rho, 2^rho) \ {0}: resample a zero, so no sample is an exact multiple of p
        while r == 0:
            r = rnd.bits(rho + 1) - off
        xi = uniform_below(rnd, xi_range) if P['s'] else 0
        d = c % p + xi * p - r
        deltas.append(d + off)  # stored non-negative
        xs.append(c - d)
    i0 = max(range(k + 1), key=lambda i: xs[i])
    # public acceptance predicate F (spec v0.3): every sample in [0, 2^gamma), x0 >= 2^(gamma-1), x0 the unique maximum, and
    # x0 free of primes <= 2^(L+1) (LHL universality); otherwise retry with a fresh p and seed
    if any(x < 0 or x >> gamma for x in xs) or xs[i0] >> (gamma - 1) == 0 or sum(1 for x in xs if x == xs[i0]) > 1:
        return None
    small = 1
    for q in range(2, (1 << (P["L"] + 1)) + 1):
        if gmpy2.is_prime(q):
            small *= q
    if gmpy2.gcd(xs[i0], small) != 1:
        return None
    pk = (seed, i0, deltas)
    z = rnd.bytes(32)
    return pk, (p, pk, z, noise_mean(p, xs, i0))


def noise_mean(p, xs, i0):
    """mu = round(-1/2 sum_{i in I} r_i + r0 sum_{i in I} x_i / (2 x0)): the mean of the chunk noise caused by E[e_i] = -1/2 (spec v0.2)."""
    I = [i for i in range(len(xs)) if i != i0]
    r = lambda x: x - p * ((x + p // 2) // p)
    x0, r0 = xs[i0], r(xs[i0])
    num = r0 * sum(xs[i] for i in I) - x0 * sum(r(xs[i]) for i in I)  # mu = num / (2 x0)
    return (num + x0) // (2 * x0)  # round half up


def pack(vals, width):
    """Bit-pack non-negative integers, each in exactly `width` bits (fixed-width, unambiguous)."""
    acc = mpz(0)
    for v in vals:
        assert 0 <= v < (mpz(1) << width)
        acc = (acc << width) | v
    nbits = len(vals) * width
    return int(acc).to_bytes((nbits + 7) // 8, "big")


def serialise_pk(P, pk):
    seed, i0, deltas = pk
    return seed + i0.to_bytes(2, "big") + pack(deltas, P["eta"] + P["s"] + 2)


def serialise_ct(P, ct):
    return pack([mpz(c) for c in ct], P["gamma"] - P["nu"] + 1)


def pk_bytes(P, pk):
    return len(serialise_pk(P, pk))


def hpk(P, pk):
    return hashlib.sha3_256(serialise_pk(P, pk)).digest()  # H(pk) := H(serialise(pk))


def enc_cpa(P, xs, i0, msg, coins):
    t, L, nu = P["t"], P["L"], P["nu"]
    x0 = xs[i0]
    others = [x for i, x in enumerate(xs) if i != i0]
    A = mpz(1) << (P["eta"] - 1 - P["mu"])  # public constant message encoder
    B = 1 << L
    w = L + 1
    nbytes = (P["k"] * w + 7) // 8
    mask = (1 << w) - 1
    ct = []
    for j, mj in enumerate(msg):
        stream = int.from_bytes(shake(b"acd-e", coins, j.to_bytes(2, "big"), nbytes=nbytes), "big")
        top = 8 * nbytes
        acc = mpz(0)
        for i, x in enumerate(others):  # e_i = next L+1 bits (MSB first) - B, uniform on [-B, B-1]
            e = ((stream >> (top - (i + 1) * w)) & mask) - B
            if e:
                acc += e * x
        c = (acc + mj * A) % x0
        ct.append(int(c >> nu))
    return ct


def dec_cpa(P, sk, xs, ct):
    p, pk, _, mu = sk
    t, nu = P["t"], P["nu"]
    a = P["eta"] - 1 - P["mu"]  # A = 2^a
    out = []
    for cj in ct:
        c = (mpz(cj) << nu) + (mpz(1) << (nu - 1))
        w = int((((c - mu) % p) + (mpz(1) << (a - 1))) >> a)  # round(c'/A)
        out.append(w if w < t else 0)  # c' near p (message 0, negative noise) rounds to t..2t
    return out


def msg_from_bytes(P, m):
    v = int.from_bytes(m, "big")
    return [(v >> (P["mu"] * j)) & (P["t"] - 1) for j in range(P["nct"])]


def ct_hash(P, ct):
    return hashlib.sha3_256(serialise_ct(P, ct)).digest()


def encaps(P, pk, xs, rnd):
    m = rnd.bytes(P["lam"] // 8)
    g = shake(m, hpk(P, pk), "G", nbytes=64)
    Kbar, coins = g[:32], g[32:]
    ct = enc_cpa(P, xs, pk[1], msg_from_bytes(P, m), coins)
    return ct, shake(Kbar, ct_hash(P, ct), "KDF", nbytes=P["lam"] // 8)


def decaps(P, sk, xs, ct):
    p, pk, z, _ = sk
    mw = dec_cpa(P, sk, xs, ct)
    v = sum(w << (P["mu"] * j) for j, w in enumerate(mw)) & ((1 << P["lam"]) - 1)
    m = v.to_bytes(P["lam"] // 8, "big")
    g = shake(m, hpk(P, pk), "G", nbytes=64)
    Kbar, coins = g[:32], g[32:]
    ok = enc_cpa(P, xs, pk[1], msg_from_bytes(P, m), coins) == ct
    return shake(Kbar if ok else z, ct_hash(P, ct), "KDF", nbytes=P["lam"] // 8), ok


def uniform_below(rnd, n):
    nbits = int(n - 1).bit_length() if n > 1 else 1
    while True:
        v = rnd.bits(nbits)
        if v < n:
            return v


def ct_size(P):
    return math.ceil(P["nct"] * (P["gamma"] - P["nu"] + 1) / 8)


if __name__ == "__main__":
    levels = [int(a) for a in sys.argv[1:]] or [1, 3, 5]
    trials = int(os.environ.get("TRIALS", "5"))
    for lv in levels:
        for xm, prg in (("0", "shake"), ("rd", "shake"), ("lam", "shake"), ("0", "aes")):
            P = spec(lv, xm, prg); lab = xm + ("aes" if prg == "aes" else "")
            rnd = XOF(b"kat-seed-%d-%s" % (lv, lab.encode()), "rng")
            t0 = time.time(); pk, sk = keygen(P, rnd); tk = time.time() - t0
            t0 = time.time(); xs = expand_pk(P, pk); te = time.time() - t0
            tenc = tdec = 0; fails = 0; kat = None
            for tr in range(trials):
                t0 = time.time(); ct, K = encaps(P, pk, xs, rnd); tenc += time.time() - t0
                t0 = time.time(); K2, ok = decaps(P, sk, xs, ct); tdec += time.time() - t0
                fails += (not ok) or K != K2
                if kat is None:
                    kat = (hpk(P, pk).hex()[:16], ct_hash(P, ct).hex()[:16], K.hex()[:16])
            print(f"L{lv} xi={lab:3s}(s={P['s']:3d}) L={P['L']} mu={P['mu']} k={P['k']} gamma={P['gamma']} | pk={pk_bytes(P, pk):,} B "
                  f"ct={ct_size(P):,} B | keygen {tk:.2f}s expand {te:.2f}s encaps {tenc/trials:.2f}s decaps {tdec/trials:.2f}s | "
                  f"fails {fails}/{trials} | KAT H(pk)={kat[0]} H(ct)={kat[1]} K={kat[2]}", flush=True)
