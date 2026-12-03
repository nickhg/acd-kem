"""Step 3a: push FrodoKEM's LWE instances through the Cheon-Stehle LWE->AGCD chain (2016/837, Thm 1 = Lemmas 1-3),
preceded by the BLPRS13 modulus-dimension switch (quoted in 2016/837 Sec. 2, NOT proved there), then attack the
mapped AGCD instance with our models.

Chain (attacker applies it to real samples), all logs base 2:
  BLPRS13  : LWE_{n,q,a}  -> LWE_{1,q'>=q^n, a'<=poly(n) a}          log q' = n log q, a' = a * L_dim
  Lemma 1  : LWE_1 -> SILWE_1, noise beta' = sqrt(a'^2 + |s|^2 r^2), r = sqrt(ln(m/eps))/q'; with |s| ~ B
             the condition q' >= sqrt(ln) B / beta forces beta' >~ sqrt(ln(m/eps)) * B/q'   (L1 loss)
  Lemma 2  : SILWE_1 -> ZDLWE: guess s' with |s'-s| <= B delta', delta' ~ delta*alpha/sqrt(ln): success prob ~delta'
             (cost multiplier 1/delta'); noise O(beta)
  Lemma 3  : ZDLWE -> AGCD_{X}: x = round(X y), p = round(X/s), r = round(X e/s);
             X >= m B^2/(alpha eps)  =>  gamma = log X,  eta = gamma - log B,  rho = eta - log(1/alpha_ZD)
  So the mapped gap g = log2(1/alpha_ZD) <= log2(q/sigma) and gamma ~ 2 log B + g + log m (+ log 1/eps).
B (1-dim secret size): uniform secret mod q' (B = q') or normal form (B ~ a' q'). Both give log B ~ n log q.
m = n samples per secret column of Frodo's pk (b_j = A s_j + e_j); amplification (sums of 2) gives ~m^2/2 at g - 0.5.

Revised 1 Dec (see map_moments.py, toy_amplify.py):
 * Noise convention. rho here is set from Frodo's sigma, a STANDARD DEVIATION, and r = round(X e/s) is Gaussian; q = k is uniform.
   The SDA target constant is then sqrt(2/3) (C_STD), not GGM's sqrt(2)/3 (C_UNIFORM, uniform r bounded by 2^rho): +0.79 bits.
 * Lemma 3's O(B) rounding term is k*(X/s - p), linear in q, and cancels exactly in q0 r_i - q_i r0: proof-only, the attacker doesn't pay it.
   SDA is X-invariant (only gamma - rho = log B + g and g enter), so Lemma 3's X >= m B^2 costs the attacker nothing either.
 * Amplification. Best case is signed pair differences (E q^2 = Q^2/6, E r^2 = 2 sigma^2: target +0.16 bits). But every amplified sample
   is an integer combination of the m originals, so it adds no information: with m below GGM's necessary dimension there are
   ~2^(log B - m g) lattice vectors as short as the target (toy_amplify.py: 10 originals -> 40 by differences: 0/10 recovered;
   40 independent: 10/10). The "amplified" beta therefore is not an attack; it's reported only as a bound under a false independence assumption.
"""
import math
from acd_model import FRODO, frodo_beta, sda_beta, LN2, C_UNIFORM, C_STD
from designs import gamma_min_closed

LAM = {1: 128, 3: 192, 5: 256}


def mapped(level, Ldim_bits=0.0, lemma1_loss=True, eps_bits=0.0):
    F = FRODO[level]
    n, lq, s = F["n"], F["logq"], F["sigma"]
    m = n
    g0 = lq - math.log2(s)  # log2(q/sigma): LWE noise rate
    l1 = 0.5 * math.log2(math.log(2 ** LAM[level] * m)) if lemma1_loss else 0.0  # sqrt(ln(m/eps1)) with eps1 ~ 2^-lam? use lam
    g = g0 - Ldim_bits - l1
    logB = n * lq - (g0 - Ldim_bits)  # normal-form secret ~ a' q'
    gamma = 2 * logB + g + math.log2(m) + eps_bits
    eta = gamma - logB
    rho = eta - g
    guess_bits = g + l1  # 1/delta' ~ sqrt(ln)/alpha : extra cost of Lemma 2's guess
    return dict(n=n, m=m, g=g, gamma=gamma, eta=eta, rho=rho, logB=logB, guess_bits=guess_bits)


def sda_needed_dim(M):
    """GGM16 eq. (5): necessary t+1 > (gamma - rho)/(eta - rho)."""
    return (M["gamma"] - M["rho"]) / (M["eta"] - M["rho"])


if __name__ == "__main__":
    C_DIFF = math.sqrt(5 / 6)  # signed pair differences, std convention
    print("beta_SDA under the old (uniform 0.47) and matched (std, sqrt(2/3)) conventions; 'amp' = pairs treated as independent")
    print("level  case             g     gamma    eta      rho   need_t  m  info_short(bits)  d<=m+1   amp(0.47,g-0.5)  amp(matched,g-0.5)  amp(matched,diff)  beta*")
    for lv in (1, 3, 5):
        bstar, _ = frodo_beta(lv)
        for tag, Ld, l1 in (("optimistic", 0.0, False), ("+lemma1", 0.0, True), ("+L_dim=sqrt(n)s", None, True)):
            if Ld is None:
                Ld = math.log2(math.sqrt(FRODO[lv]["n"]) * FRODO[lv]["sigma"])
            M = mapped(lv, Ld, l1)
            gi, gg = int(M["gamma"]), M["g"]
            nt = sda_needed_dim(M)
            short = max(0.0, (nt - M["m"]) * gg)
            b1 = sda_beta(gi, gg, M["rho"], dmax=M["m"] + 1, tconst=C_STD)[0]
            b_old = sda_beta(gi, gg - 0.5, M["rho"])[0]
            b_new = sda_beta(gi, gg - 0.5, M["rho"], tconst=C_STD)[0]
            b_diff = sda_beta(gi, gg, M["rho"], tconst=C_DIFF)[0]
            print(f"L{lv}  {tag:16s} {gg:5.2f} {gi:8d} {M['eta']:8.0f} {M['rho']:8.0f} {nt:6.0f} {M['m']:4d} {short:10.0f} "
                  f"{b1!s:>12} {b_old!s:>12} {b_new!s:>16} {b_diff!s:>18}   {bstar}")
