"""Rational ACD coverage v3 (3 Dec): every constant explicit.
Smoothing: eta_eps(Z^n) <= sqrt(ln(2n(1+1/eps))/pi) [MR04 Lemma 3.3]; this is what CS15's Omega(sqrt(ln(.))) conditions (Lemmas 10-14) mean.
Gaussian parameter convention of CS15/BLPRS (density exp(-pi x^2/s^2)); ratios of noise are convention-free; std = param/sqrt(2 pi).
Chain LWE_{n,q} -> (BLPRS Cor 3.4, normal form D_{Z^n, sqrt2 alpha q}, B = sqrt2 alpha q sqrt n [Ban93])
  beta1^2 = alpha^2 (1 + (8/pi) n ln(2n(1+1/eps)))
-> (CS15 Lemma 1, r1 = eta_eps(Z)/q^n, |z| <= sqrt2 alpha q tau q^(n-1) q/(q-1))  beta2^2 = beta1^2 + 2 alpha^2 tau^2 eta_eps(Z)^2 (q/(q-1))^2
-> (CS15 Lemma 2, r2 = eta_eps(Z), delta' = delta y beta2 / r2, y = 1) beta3 = beta2 sqrt(1+y^2)/(1-x),  advantage x delta'
-> (Lemma 3, p = X/s rational) exact.
eps = 2^-lam / (4 m) per sample (total statistical loss <= 2^-lam). delta: keygen rejects a zero top digit of the secret; then
|z| in [delta B, B] with delta = 1/(1.2 sqrt2 alpha q) (B at 1.2 parameters: exp(-pi 1.44) ~ 1% tail, absorbed in eps2).
Target noise: x_i = round(X (k_i + e_i)/s), e_i Gaussian; absolute std sigma_r (free, chosen); rounding theta in [-1/2, 1/2].
Correctness: |N| <= B sqrt(k) sqrt(2 ln(2/eps_c)) sqrt(sigma_r^2 + 1/4) <= A/2 = 2^(eta-2-mu)  (Gaussian/sub-Gaussian tails, per chunk, union over chunks).
Coverage: target std rate g_t = eta - log2 sigma_r; source log2(q/sigma_src) = g_t + loss, sigma_src = 2.8 (std); n log q <= log s = gamma - eta.
Heuristic SDA on the target: attacker sees std sqrt(sigma_r^2 + 1/12): gamma >= Gamma(g_att - log2 sqrt3, beta*, ...) (GGM16 uniform-bound calibration)."""
import math
from acd_model import frodo_beta, FRODO, LAMBDA
from designs import gamma_min_closed
from lwe_coverage import nlq_needed

SIG_SRC = 2.8
SIG_MODE = "frodo"   # or "regev": source sigma = 2 sqrt(n)
ETA = lambda n, eps: math.sqrt(math.log(2 * n * (1 + 1 / eps)) / math.pi)

def window_bits(sp):
    """log2(1/pi): pi = Pr[|top digit| in [b/2+1, b-1]] for the best b (conservative for lower digits), top digit ~ D_{Z, sp}."""
    mass = lambda d: math.exp(-math.pi * d * d / (sp * sp))
    Z = sum(mass(d) for d in range(-2000, 2001)); best = 0.0
    for b in range(4, 400):
        lo, hi = math.ceil(b / 2) + 1, b - 1
        if hi >= lo: best = max(best, 2 * sum(mass(d) for d in range(lo, hi + 1)) / Z)
    return math.log2(1 / best)

def chain(lam, m, nlq, g_t):
    """noise loss (bits) and advantage loss (bits) for target std-rate gap g_t and source n log q ~ nlq."""
    eps = 2.0 ** -lam / (8 * m); loss = 10.0; n_prev = 2000
    for _ in range(50):
        sig = SIG_SRC if SIG_MODE == "frodo" else 2 * math.sqrt(n_prev)      # "regev": sigma = 2 sqrt n (Regev's worst-case condition)
        logq = math.log2(sig) + g_t + loss; q = 2.0 ** logq; n = max(1, math.ceil(nlq / logq)); n_prev = n
        b1sq = 1 + (8 / math.pi) * n * math.log(2 * n * (1 + 1 / eps))
        tau = ETA(n, eps)
        b2sq = b1sq + 2 * tau ** 2 * ETA(1, eps) ** 2 * (q / (q - 1)) ** 2
        beta2_rate = 2.0 ** -(g_t + loss) * math.sqrt(b2sq)          # relative to 1 (std; conventions cancel in ratios)
        r2 = ETA(1, eps) / math.sqrt(2 * math.pi)                      # in std units like beta2_rate
        x = beta2_rate / r2
        new = math.log2(math.sqrt(b2sq) * math.sqrt(2) / (1 - x))
        if abs(new - loss) < 1e-4: break
        loss = new
    sig_param = math.sqrt(2) * (SIG_SRC if SIG_MODE == "frodo" else 2 * math.sqrt(n)) * math.sqrt(2 * math.pi)       # normal-form secret parameter sqrt2 * alpha q
    delta = 0.5   # v5: keygen keeps |top digit| in a window so |s| in [B/2,B]: contained with delta = 1/2; costs window_bits(sig_param) in eps2
    adv = math.log2(1 / delta) + math.log2(1 / x) + 1 + window_bits(sig_param)   # delta' = delta * x ; +1 for the eps2/2 conditioning; + window
    return loss, adv, n, logq

def rp(level, L, mu, logsr, xi_s, adv_on, cover=True):
    lam = LAMBDA[level]; bstar, _ = frodo_beta(level); B = 2 ** L; sr = 2.0 ** logsr
    nct = math.ceil(lam / mu); eps_c = 2.0 ** (-lam) / (2 * nct); gamma = 8000
    for _ in range(300):
        k = math.ceil((gamma + 2 * lam + 2 + 2 * math.log2(nct)) / (L + 1))
        # v4 (3 Dec, after ChatGPT): samples x <- D_{Z, t, k p} (discrete Gaussian centred at the rational multiple), std sr = t/sqrt(2 pi).
        # Forward: randomized rounding of the continuous ZDLWE sample (BLPRS Lemma 2.10 = Pei10 Thm 3.1): t^2 = (p alpha)^2 + s_rr^2, s_rr >= eta_eps(Z).
        # Converse: add continuous D_t (BLPRS Lemma 2.8 = Reg05 Claim 3.9) with t*t/sqrt(2)t >= eta_eps(Z), i.e. t >= sqrt2 eta_eps(Z).
        eta_std = ETA(1, 2.0 ** -lam / (8 * (k + 1))) / math.sqrt(2 * math.pi)
        if sr < math.sqrt(2) * eta_std: return dict(x=math.inf)
        # v5 (3 Dec, ChatGPT item 7): p = X/|s| spreads by 1/delta over keys (|s| in [delta B, B]); the forward reduction fixes the RATE, so the
        # absolute noise scales with p. A is sized for the smallest p = X/B (eta = log2 of it), and correctness must hold for the largest noise sr/delta.
        # spread of p = X/|s| over keys: factor 2 (|s| in [B/2, B]: the window when covered; a fixed top bit when not)
        pass
        N = B * math.sqrt(k) * math.sqrt(2 * math.log(2 / eps_c)) * sr * 2   # discrete Gaussian is sub-Gaussian with this std-scale parameter
        eta = math.ceil(mu + 2 + math.log2(N))
        g_t = eta - math.log2(math.sqrt(sr * sr - eta_std * eta_std))        # continuous ZDLWE rate (the forward chain's target)
        g_att = eta - logsr
        loss, adv, n, logq = chain(lam, k + 1, gamma - eta, g_t)
        bsrc = bstar + (math.ceil(adv / 0.292) if adv_on else 0)
        gn = math.ceil(max(gamma_min_closed(g_att - 0.5 * math.log2(3), bstar, 0), (eta + nlq_needed(g_t + loss, bsrc)) if cover else 0))
        if gn == gamma: break
        gamma = gn
    s = 0 if xi_s == "0" else lam + math.ceil(math.log2(k + 1)) + 4
    w = math.ceil(eta + s + 2)
    pk = 32 + math.ceil(k * w / 8); ct = math.ceil(nct * (gamma + 1) / 8)
    return dict(x=(pk + ct) / (FRODO[level]["pk"] + FRODO[level]["ct"]), pk=pk, ct=ct, eta=eta, g_t=g_t, gamma=gamma, L=L, mu=mu, nct=nct, g_att=g_att,
                logsr=logsr, loss=loss, adv=adv, n=n, logq=logq, bsrc=bsrc, k=k)

def best(level, xi, adv_on, cover=True):
    return min((rp(level, L, mu, ls, xi, adv_on, cover) for L in range(0, 11) for mu in (1, 2, 3, 4, 5, 6, 8, 10, 12) for ls in (1.7, 2, 2.5, 3, 4, 6)),  # std >= sqrt2 * eta_eps(Z): both convolution lemmas apply
               key=lambda r: r["x"])

if __name__ == "__main__":
    ours = {("0", 1): 10.05, ("0", 3): 12.83, ("0", 5): 15.22, ("lam", 1): 14.58, ("lam", 3): 18.65, ("lam", 5): 22.16}
    for xi in ("0", "lam"):
        print(f"== compression xi={xi}")
        for lv in (1, 3, 5):
            a, b = best(lv, xi, False), best(lv, xi, True)
            print(f"  L{lv}: noise losses only {a['x']:5.1f}x | + advantage: {b['x']:5.1f}x  [loss {b['loss']:.1f} b, adv {b['adv']:.1f} b, beta_src {b['bsrc']}, "
                  f"source n={b['n']} logq={b['logq']:.1f}; L={b['L']} mu={b['mu']} sigma_r=2^{b['logsr']} eta={b['eta']} gamma={b['gamma']:,} k={b['k']:,}; "
                  f"pk {b['pk']/1e3:.0f} KB ct {b['ct']/1e3:.0f} KB] | paper 1 {ours[(xi, lv)]}x")

def rp_int(level, L, mu, xi_s, adv_on):
    """Integer GACD covered by the same chain plus CS15 Lemma 3 flooding (rho >= gamma - eta + log2 m + lam); paper 1's KEM structure."""
    lam = LAMBDA[level]; bstar, _ = frodo_beta(level); B = 2 ** L
    nct = math.ceil(lam / mu); eps = 2.0 ** (-lam) / (2 * nct); gamma = 20000
    for _ in range(400):
        k = math.ceil((gamma + 2 * lam + 2 + 2 * math.log2(nct)) / (L + 1))
        g = mu + 2 + math.ceil(math.log2(2 * B * math.sqrt(2 * k * math.log(2 / eps)) + 4))
        eta = math.ceil((gamma + g + math.log2(k + 1) + lam) / 2); rho = eta - g
        loss, adv, n, logq = chain(lam, k + 1, gamma - eta, g + 0.79)
        bsrc = bstar + (math.ceil(adv / 0.292) if adv_on else 0)
        gn = math.ceil(max(gamma_min_closed(g, bstar, rho), eta + nlq_needed(g + 0.79 + loss, bsrc)))
        if gn == gamma: break
        gamma = gn
    s = 0 if xi_s == "0" else lam + math.ceil(math.log2(k + 1)) + 4
    pk = 34 + math.ceil((k + 1) * (eta + s + 2) / 8); ct = math.ceil(nct * (gamma - rho + 1) / 8)
    return dict(x=(pk + ct) / (FRODO[level]["pk"] + FRODO[level]["ct"]), pk=pk, ct=ct, gamma=gamma, eta=eta)

if __name__ == "__main__":
    print("== integer GACD covered by the same chain + Lemma 3 flooding (paper 1 structure), vs rational covered")
    for xi in ("0", "lam"):
        for lv in (1, 3, 5):
            i = min((rp_int(lv, L, mu, xi, True) for L in range(0, 11) for mu in (1, 2, 3, 4, 5, 6, 8)), key=lambda r: r["x"])
            r = best(lv, xi, True)
            print(f"  xi={xi:3s} L{lv}: integer covered {i['x']:8.0f}x (pk {i['pk']/1e6:.1f} MB, ct {i['ct']/1e3:.0f} KB) | rational covered {r['x']:5.1f}x | ratio {i['x']/r['x']:.0f}")

def write_table(path="paper/tab_rational.tex"):
    """Paper table: covered rational design (gamma, eta, g, k, n_ct), chain losses, source; x FrodoKEM with heuristic and proved-length xi; integer."""
    LV = {1: "One", 3: "Three", 5: "Five"}
    rows = []
    for lv in (1, 3, 5):
        h = best(lv, "0", True); pr = best(lv, "lam", True)
        ih = min((rp_int(lv, L, mu, "0", True) for L in range(0, 11) for mu in (1, 2, 3, 4, 5, 6, 8)), key=lambda r: r["x"])
        rows.append(f"{lv} & {h['gamma']:,} & {h['eta']} & {h['g_att']:.0f} & {h['k']:,} & {h['nct']} & {h['loss']:.1f} & {h['adv']:.0f} & {h['n']:,} / {h['logq']:.0f} & "
                    f"{h['pk']/1e3:.0f} / {h['ct']/1e3:.0f} & {h['x']:.1f} & {pr['x']:.1f} & $\\xHeur{LV[lv]}$ / $\\xProv{LV[lv]}$ & {ih['x']:,.0f} \\\\")
    with open(path, "w") as fh:
        fh.write("\\begin{tabular}{rrrrrrrrrrrrrr}\\toprule\n")
        fh.write("& \\multicolumn{11}{c}{rational divisor, covered from LWE (heuristic-compression design)} & \\multicolumn{2}{c}{integer divisor (this paper)}\\\\\\cmidrule(lr){2-12}\\cmidrule(lr){13-14}\n")
        fh.write("level & $\\gamma$ & $\\eta$ & $g$ & $k$ & $n_{ct}$ & noise loss & adv.\\ loss & source $n$ / $\\log_2q$ & pk / ct (KB) & $\\times$F & $\\times$F, proved-length $\\xi$ & uncovered & covered \\\\\\midrule\n")
        fh.write("\n".join(rows).replace(",", "{,}") + "\n\\bottomrule\\end{tabular}\n")

if __name__ == "__main__":
    write_table(); print("wrote paper/tab_rational.tex")


def write_decomp(path="paper/tab_decomp.tex"):
    """FrodoKEM -> rational uncovered (one dimension) -> integer GACD uncovered (noise floor + noisy x0) | rational covered (reduction losses)."""
    import csv
    P = {(r["level"], r["xi"]): float(r["tot"]) / (FRODO[int(r["level"])]["pk"] + FRODO[int(r["level"])]["ct"]) for r in csv.DictReader(open("results/pure_acd_params.csv"))}
    rows = []
    for xi, lab in (("0", "heuristic"), ("lam", "proved-length $\\xi$")):
        for lv in (1, 3, 5):
            u = best(lv, xi, True, cover=False)["x"]; c = best(lv, xi, True)["x"]; i = P[(str(lv), xi)]
            rows.append(f"{lv} & {lab} & {u:.1f} & {i / u:.2f} & $\\x{'Heur' if xi == '0' else 'Prov'}{ {1: 'One', 3: 'Three', 5: 'Five'}[lv] }$ & {c / u:.2f} & {c:.1f} \\\\")
            print(f"L{lv} {lab:9s}: rational uncovered {u:.2f}x | x{i/u:.2f} -> integer {i:.2f}x | x{c/u:.2f} -> rational covered {c:.2f}x")
    with open(path, "w") as fh:
        fh.write("\\begin{tabular}{llrrrrr}\\toprule\n")
        fh.write("level & compression & one dimension & $\\times$ integer floor & = GACD (ours) & $\\times$ reduction losses & = rational, covered\\\\\\midrule\n")
        fh.write("\n".join(rows) + "\n\\bottomrule\\end{tabular}\n")

if __name__ == "__main__":
    write_decomp()
