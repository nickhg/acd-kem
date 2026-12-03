"""Which LWE instance does Cheon-Stehle's reduction actually start from?
Source LWE (after BLPRS13 + CS Lemmas 1-3) has n*log q ~ log B = gamma - eta and noise-rate gap g_src = g + losses
(losses: Lemma 1 sqrt(ln) ~ 3.3 bits, BLPRS L_dim ~ log2(sqrt(n) sigma) ~ 6 bits; 0 = optimistic for coverage).
beta_src: smallest beta with the LWE closed form  n log q >= (g_src + 2 beta ld - 0.5 log beta)^2/(4 ld)  failing, i.e. the BKZ
block size that breaks the source LWE (same model as Frodo's beta*; ignores the sample cap, which only helps the attacker less)."""
import math, csv
from acd_model import log2delta, frodo_beta, FRODO, LAMBDA
from designs import gamma_min_closed

def nlq_needed(g, beta):
    ld = log2delta(beta); x = g + 2 * beta * ld - 0.5 * math.log2(beta)
    return x * x / (4 * ld)

def beta_src(nlq, g_src):
    """smallest beta that breaks LWE with n log q = nlq and log(q/sigma) = g_src (attack works iff nlq < nlq_needed(g_src, beta))."""
    lo, hi = 50, 20000
    if nlq < nlq_needed(g_src, lo): return lo
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if nlq < nlq_needed(g_src, mid): hi = mid
        else: lo = mid
    return hi

LOSS = {"none": 0.0, "lemma1": 3.3, "lemma1+Ldim": 3.3 + 6.0}
# Noise convention (1 Dec): our g = eta - rho bounds UNIFORM r in [-2^rho, 2^rho) (std 2^rho/sqrt 3); the source LWE's
# log(q/sigma) uses a STANDARD DEVIATION. Matched: g_src = g + log2(sqrt 3) = g + 0.79 (before the reduction losses).
G_STD = 0.5 * math.log2(3)

if __name__ == "__main__":
    print("== existing rows described as LWE-covered (L1) ==")
    rows = [("P CS-regime (1,496x)", 21116, 10636, 13), ("E CS-regime (128x)", 18317, 9234, 12),  # security_sizes.csv after the rho+1 fix
            ("static-key knee (498 B ct)", None, None, None)]
    for name, gam, eta, g in rows[:2]:
        nlq = gam - eta
        print(f"{name}: n log q ~ {nlq}, gap {g}: beta_src = " + ", ".join(f"{k} {beta_src(nlq, g + G_STD + v)}" for k, v in LOSS.items()) + f"  (Frodo-640 beta* = 486)")
    print("static-key knee: gamma - eta ~ lam + O(1) ~ 130 bits => n log q ~ 130: trivial (beta_src = minimum)")
    print("\n== meaningfully LWE-covered P (source LWE at beta >= beta*), binary e (LHL k = gamma + 2 lam + 2), CNT xi = lam, MSB + truncation ==")
    out = []
    for lv in (1, 3, 5):
        lam = LAMBDA[lv]; bstar, _ = frodo_beta(lv); F = FRODO[lv]
        from rational_coverage_v3 import chain  # 3 Dec: losses from the explicit-constant chain (BLPRS Cor 3.4, CS15 Lemmas 1-2), per design
        for lname in ("none", "noise", "noise+adv"):
            best = None
            for mu in (1, 2, 3, 4):
                gamma = 20000; loss = adv = 0.0
                for _ in range(100):
                    k = gamma + 2 * lam + 2
                    g = mu + 2 + math.ceil(math.log2(2 * math.sqrt(2 * k * math.log(2 / (2.0 ** -lam / (2 * math.ceil(lam / mu))))) + 4))
                    if lname != "none":
                        eta0 = math.ceil((gamma + g + math.log2(k + 2) + lam) / 2)
                        loss, adv, _, _ = chain(lam, k + 2, gamma - eta0, g + G_STD)
                    bsrc = bstar + (math.ceil(adv / 0.292) if lname == "noise+adv" else 0)
                    need = nlq_needed(g + G_STD + loss, bsrc)  # source n log q at Frodo-level hardness (+ advantage margin)
                    rho_c = math.ceil((gamma + g + math.log2(k + 2) + lam) / 2) - g  # CS regime: rho tracks gamma (SDA depends on gamma - rho)
                    gn = math.ceil(max(gamma_min_closed(g, bstar, rho_c), 2 * need + g + math.log2(k) + lam))
                    if gn == gamma: break
                    gamma = gn
                eta = math.ceil((gamma + g + math.log2(k + 2) + lam) / 2); rho = eta - g
                nct = math.ceil(lam / mu)
                pk = 36 + math.ceil((k + 2) * (eta + lam + 2) / 8); ct = math.ceil(nct * (gamma - rho + 2) / 8)
                r = dict(level=lv, losses=lname, loss_bits=round(loss, 1), adv_bits=round(adv), mu=mu, g=g, gamma=gamma, eta=eta, rho=rho, k=k, nlq_src=round(need), pk=pk, ct=ct,
                         tot=pk + ct, xfrodo=round((pk + ct) / (F["pk"] + F["ct"])))
                if best is None or r["tot"] < best["tot"]: best = r
            out.append(best)
            print(f"L{lv} losses={lname:12s} mu={best['mu']} g={best['g']} src n log q={best['nlq_src']:,} gamma={best['gamma']:,} eta={best['eta']:,} k={best['k']:,} | "
                  f"pk={best['pk']/1e6:.1f} MB ct={best['ct']/1e3:.1f} KB = {best['xfrodo']:,}x Frodo")
    with open("results/lwe_coverage.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
