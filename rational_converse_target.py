"""Concrete target of the converse RACD -> LWE_{1,Q} -> binLWE_{n, q'} (BLPRS Thm 4.1 at k = 1, then Cor 3.2 with B = sqrt n), at the v4 designs.
LWE_{1,Q}: Q prime (so the -sum p^{-k-1} term is Q^{-2}), log Q ~ (gamma - eta) + g + 5 (CS15 Lemma 15: Q >= sqrt(ln) B / beta, B ~ s).
Thm 4.1: n >= (k+1) log2 Q + 2 log2(1/delta), delta = 2^-lam; needs m >= n samples; error sqrt(10 n) alpha.
Cor 3.2 (binary secret, B = sqrt n): beta^2 = 10 n alpha^2 + (4n/(pi q'^2)) ln(2n(1+1/xi)); q' chosen so both terms are equal -> beta = sqrt(20 n) alpha."""
import math
import rational_coverage_v3 as rc
from acd_model import LAMBDA
for lv in (1, 3, 5):
    r = rc.best(lv, "0", True); lam = LAMBDA[lv]
    g_att = r["eta"] - r["logsr"]
    lograte1 = -(g_att) + 0.5 + 0.5                       # converse convolution (x sqrt2) and CS15 Lemma 16 (x ~sqrt2)
    logQ = (r["gamma"] - r["eta"]) + g_att + 5
    n = math.ceil(2 * logQ + 2 * lam)
    lnf = math.log(2 * n * (1 + 2.0 ** lam))
    lograte_bin = lograte1 + 0.5 * math.log2(20 * n)
    logqp = 0.5 * math.log2(4 * lnf / (10 * math.pi)) - lograte1
    print(f"L{lv}: design gamma={r['gamma']:,} eta={r['eta']} k+1={r['k']+1:,} | LWE_1: log2 Q ~ {logQ:,.0f}, rate 2^{lograte1:.1f} | "
          f"binLWE: n ~ {n:,} (needs m >= n samples; pk has {r['k']+1:,}), log2 q' ~ {logqp:.1f}, rate 2^{lograte_bin:.1f}, advantage / (3m)")

# --- 3 Dec (Fable A1): sample amplification x' = sum_i e_i x_i mod X, e_i <- D_{Z, sigma_e} (std sigma_e), applied before the chain.
# Two lower bounds on sigma_e:
#  (LHL)  the combined quotient sum e_i k_i mod s must be 2^-lam-close to uniform: k * H(D_sigma_e) >= log2 s + 2 lam,
#         H(D_sigma) ~ log2(sigma sqrt(2 pi e)) bits (continuous-Gaussian entropy; fine for sigma >= 2);
#  (smoothing) sigma_e >= eta_eps(L_rel), L_rel = {e : sum e_i k_i = 0 mod s}, index s in Z^k:
#         heuristically eta_eps(L_rel) ~ s^(1/k) sqrt(ln(2k(1+1/eps))/pi) (parameter), std = that / sqrt(2 pi).
# Rate after amplification: 2^-g * sigma_e * sqrt(k) (the combined noise sum e_i r_i, given r, has std ~ sigma_r sigma_e sqrt k);
# then the chain: * sqrt2 (convolution) * sqrt2 (CS15 L16) * sqrt(10 n') (BLPRS Thm 4.1) * sqrt2 (Cor 3.2).
if __name__ == "__main__":
    print("== with amplification (Fable A1)")
    for lv in (1, 3, 5):
        r = rc.best(lv, "0", True); lam = LAMBDA[lv]; k = r["k"]
        g = r["eta"] - r["logsr"]; logs = r["gamma"] - r["eta"]
        H_needed = (logs + 2 * lam) / k
        log_sig_lhl = H_needed - math.log2(math.sqrt(2 * math.pi * math.e))
        eps = 2.0 ** -lam / (8 * k)
        log_sig_smooth = logs / k + 0.5 * math.log2(math.log(2 * k * (1 + 1 / eps)) / math.pi) - 0.5 * math.log2(2 * math.pi)
        logQ = logs + g + 5; n = math.ceil(2 * logQ + 2 * lam)
        chain = 1.5 + 0.5 * math.log2(10 * n)
        for lab, ls in (("LHL", log_sig_lhl), ("smoothing", log_sig_smooth)):
            amp = ls + 0.5 * math.log2(k)
            print(f"  L{lv} [{lab:9s}] log2 sigma_e >= {ls:.2f}; amplification +{amp:.1f} b; final rate 2^{-g + amp + chain:+.1f} "
                  f"(g={g:.1f}, chain +{chain:.1f})")
