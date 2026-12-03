"""The cheapest plain-LWE KEM outside GHH26's reach, sized under our cost model.
GHH26's exponent is (1/2+o(1)) n / D with D = ln(ln(q/sqrt n) / (1 + ln U)), U the absolute scale of (s, e): it is subexponential only for
polylog coefficient scales. FrodoKEM (sigma ~ 1.4-2.8) is in that family. A small secret with a large q does NOT escape: modulus switching
q -> q' maps it to a small-modulus instance with error ~ sqrt(n/12) sigma_s (back in GHH26's family, and with n log q' small). So the hedge is
secret and error both Gaussian with sigma >= sqrt(n) (Regev-style; also blocks modulus switching). LP/Frodo-style KEM, nbar = mbar = 8,
B = lam/64 bits per entry. Security: n log q >= nlq_needed(log2(q/sigma), beta*) (closed form of Table 1, same model as FrodoKEM's beta*).
Correctness: tau * sqrt(2n) * sigma^2 <= q / 2^(B+1), tau = sqrt(2 ln(2/eps)), eps = 2^-lam / 64 (per-coefficient union bound)."""
import math
from acd_model import FRODO, LAMBDA, frodo_beta
from lwe_coverage import nlq_needed

def size(level, sig_mult=1.0):
    lam = LAMBDA[level]; beta, _ = frodo_beta(level); B = lam // 64; tau = math.sqrt(2 * math.log(2 / (2.0 ** -lam / 64)))
    best = None
    for logq in range(12, 64):
        for n in range(200, 4000, 4):
            sigma = sig_mult * math.sqrt(n)
            if tau * math.sqrt(2 * n) * sigma ** 2 > 2.0 ** logq / 2 ** (B + 1): break         # correctness fails for larger n too
            if n * logq < nlq_needed(logq - math.log2(sigma), beta): continue                 # insecure
            pk = 16 + math.ceil(n * 8 * logq / 8); ct = math.ceil((8 * n + 64) * logq / 8)
            if best is None or pk + ct < best["tot"]:
                best = dict(n=n, logq=logq, sigma=round(sigma, 1), pk=pk, ct=ct, tot=pk + ct)
            break
    F = FRODO[level]; best["xfrodo"] = round(best["tot"] / (F["pk"] + F["ct"]), 2)
    return best

if __name__ == "__main__":
    with open("results/lwe_hedge.txt", "w") as fh:
        for lv in (1, 3, 5):
            for sm in (1.0, 2.0):
                r = size(lv, sm)
                line = f"L{lv} sigma={sm:g}*sqrt(n): n={r['n']} log2q={r['logq']} sigma={r['sigma']} pk={r['pk']:,} ct={r['ct']:,} = {r['xfrodo']}x FrodoKEM"
                print(line); fh.write(line + "\n")
