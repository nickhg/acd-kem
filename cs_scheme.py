"""Cheon-Stehle 2016/837 AHE (Sec. 3) sized under our model: rho = lam, tau = gamma + 2 lam + 2 (LHL, Thm 3),
binary subset sum, 1 bit/ct, worst-case noise |r| <= (2 tau + 1/2) 2^rho (Lemma 4), decrypt iff |r| < p/4 (Lemma 6).
gamma from our SDA closed form at Frodo's beta*. pk: uncompressed (tau+1) gamma, or CNT-compressed with xi=0 (tau+1) eta.
ct: K = lam bits -> lam ciphertexts of gamma bits, or gamma - rho + 2 with truncation (App.)."""
import math
from acd_model import frodo_beta, FRODO, LAMBDA
from designs import gamma_min_closed
for lv in (1, 3, 5):
    beta, _ = frodo_beta(lv); lam = LAMBDA[lv]; rho = lam
    gamma = 10000
    for _ in range(50):
        tau = gamma + 2 * lam + 2
        g = math.ceil(math.log2(2 * tau + 0.5)) + 2
        gamma = math.ceil(max(gamma_min_closed(g, beta, rho), rho + g + lam))
    eta = rho + g; tau = gamma + 2 * lam + 2
    pk_raw = (tau + 1) * gamma / 8; pk_cnt = ((tau + 1) * eta + 256) / 8
    ct = lam * gamma / 8; ct_tr = lam * (gamma - rho + 2) / 8
    F = FRODO[lv]
    print(f"L{lv}: g={g} eta={eta} gamma={gamma} tau={tau} | pk raw={pk_raw/1e6:.1f} MB, CNT(xi=0)={pk_cnt/1e3:.1f} KB | "
          f"ct={ct/1e3:.1f} KB, truncated={ct_tr/1e3:.1f} KB | best pk+ct={(pk_cnt+ct_tr)/1e3:.1f} KB = {(pk_cnt+ct_tr)/(F['pk']+F['ct']):.1f}x Frodo")
