"""Second moments of the (q, r) that CS Lemma 3 actually produces, vs GGM's uniform-convention constant.

ZD-LWE sample (1-dim secret s ~ B, noise rate alpha = 2^-g as a STANDARD DEVIATION, as for Frodo's sigma):
    y = (k + e)/s mod 1,  k uniform in [0, s),  e ~ N(0, (alpha*s)^2)  [so e/s has std alpha]
Lemma 3: x = round(X y), p = round(X/s), q = k, r = x - p k  (= X e/s + k (X/s - p) + rounding).
We measure, over many samples:
  * std(r_noise) with r_noise = round(X e/s)  vs 2^rho := X alpha  (std convention)
  * rms of the SDA target coordinates q0 r_i - q_i r0, using the full r (including Lemma 3's O(B) rounding term)
  * ratios to GGM's uniform constant 0.47 Q 2^rho and to the matched constant sqrt(2/3) Q 2^rho.
"""
import math, random, sys
import gmpy2
from gmpy2 import mpz, mpfr

gmpy2.get_context().precision = 4000


def run(logB=200, g=13.0, extra=30, N=4000, seed=1):
    rnd = random.Random(seed)
    s = mpz(rnd.getrandbits(logB)) | (mpz(1) << (logB - 1))
    alpha = 2.0 ** -g
    X = mpz(1) << (2 * logB + int(g) + extra)          # X >= m B^2 / alpha (proof requirement; SDA is X-invariant)
    p = gmpy2.rint(mpfr(X) / s)
    dp = mpfr(X) / s - p                                 # fixed per instance, |dp| <= 1/2
    Q = s
    margin = mpz(gmpy2.rint(64 * alpha * s))
    two_rho = mpfr(X) * alpha                            # 2^rho, std convention
    qs, rs, rn = [], [], []
    for _ in range(N):
        k = mpz(rnd.randrange(int(s)))
        if k < margin or k > s - margin:                 # avoid the mod-1 wrap (fraction ~2^(7-g), unbiased)
            continue
        e = mpfr(rnd.gauss(0.0, 1.0)) * alpha * s
        y = (k + e) / s
        y = y - gmpy2.floor(y)
        x = mpz(gmpy2.rint(mpfr(X) * y))
        r = x - p * k
        qs.append(k); rs.append(r); rn.append(gmpy2.rint(mpfr(X) * e / s))
    n = len(qs)
    std_rn = math.sqrt(sum(float(v / two_rho) ** 2 for v in rn) / n)
    Eq2 = sum(float(mpfr(v) / Q) ** 2 for v in qs) / n
    q0, r0 = qs[0], rs[0]
    t = [float(mpfr(q0 * rs[i] - qs[i] * r0) / (Q * two_rho)) for i in range(1, n)]
    rms_full = math.sqrt(sum(v * v for v in t) / len(t))
    # population rms (q0 random too): average over several anchors
    rms_pop = []
    for a in range(0, min(n, 200), 10):
        tt = [float(mpfr(qs[a] * rs[i] - qs[i] * rs[a]) / (Q * two_rho)) for i in range(n) if i != a]
        rms_pop.append(sum(v * v for v in tt) / len(tt))
    rms_pop = math.sqrt(sum(rms_pop) / len(rms_pop))
    # same, with r replaced by the pure noise part (no Lemma-3 rounding term): should match rms_pop if the k*dp term cancels
    rms_noise = []
    for a in range(0, min(n, 200), 10):
        tt = [float(mpfr(qs[a] * rn[i] - qs[i] * rn[a]) / (Q * two_rho)) for i in range(n) if i != a]
        rms_noise.append(sum(v * v for v in tt) / len(tt))
    rms_noise = math.sqrt(sum(rms_noise) / len(rms_noise))
    return dict(n=n, std_r_over_2rho=std_rn, Eq2_over_Q2=Eq2, dp=float(dp),
                rms_t_over_Q2rho=rms_pop, rms_t_noise_only=rms_noise,
                ggm_uniform=math.sqrt(2) / 3, matched=math.sqrt(2 / 3))


if __name__ == "__main__":
    for logB, g in ((200, 13.0), (400, 13.5), (300, 20.0)):
        R = run(logB, g)
        print(f"logB={logB} g={g}: n={R['n']} std(r)/2^rho={R['std_r_over_2rho']:.3f}  E q^2/Q^2={R['Eq2_over_Q2']:.3f} (uniform 1/3)  dp={R['dp']:+.3f}")
        print(f"   rms(q0 r_i - q_i r0)/(Q 2^rho) = {R['rms_t_over_Q2rho']:.3f} (full r), {R['rms_t_noise_only']:.3f} (noise part only);"
              f"  GGM uniform 0.471, matched sqrt(2/3) = 0.816;  bits above GGM: {math.log2(R['rms_t_over_Q2rho'] / R['ggm_uniform']):+.2f}")
