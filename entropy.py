"""Step 3b entropy accounting (bits). Frodo chi approximated by a discrete Gaussian of std sigma (the spec's CDF tables
are close; flagged). Secret material given the public seed; 'pseudo' = wire - secret (deterministic in secrets + seed)."""
import math, csv
from acd_model import FRODO

def dg(sig, T=60):
    w = [math.exp(-x * x / (2 * sig * sig)) for x in range(-T, T + 1)]; Z = sum(w); P = [x / Z for x in w]
    return -sum(p * math.log2(p) for p in P if p > 0), -math.log2(max(P))

rows = []
native = {1: dict(k=1617, eta=142, rho=128, gamma=11990, nct=32, pk=28770, ct=47456),
          3: dict(k=2584, eta=209, rho=192, gamma=23040, nct=32, pk=67592, ct=91400),
          5: dict(k=3233, eta=273, rho=256, gamma=28845, nct=43, pk=110427, ct=153677)}
mapped_gamma = {1: 19196, 3: 31227, 5: 43003}
for lv in (1, 3, 5):
    F = FRODO[lv]; n, nb, lq = F["n"], 8, F["logq"]; H, Hm = dg(F["sigma"])
    lam = {1: 128, 3: 192, 5: 256}[lv]
    # Frodo pk: B = A S + E (n x nbar), seedA public
    w = F["pk"] * 8; sec = 2 * n * nb * H; sm = 2 * n * nb * Hm
    rows.append((lv, "Frodo pk", w, sec, sm))
    w = F["ct"] * 8; sec = (2 * n * nb + nb * nb) * H + lam; sm = (2 * n * nb + nb * nb) * Hm + lam
    rows.append((lv, "Frodo ct", w, sec, sm))
    # mapped AGCD, one secret column: m = n samples of gamma bits; secrets = s_j (n entries) + e_j (n entries)
    w = n * mapped_gamma[lv]; sec = 2 * n * H; sm = 2 * n * Hm
    rows.append((lv, "mapped AGCD (1 column)", w, sec, sm))
    rows.append((lv, "  Frodo pk (1 column)", n * lq, sec, sm))
    N = native[lv]
    w = N["pk"] * 8; sec = N["eta"] + (N["k"] + 2) * (N["rho"] + 1)  # p, r_i of k samples + x0 + slot encoder
    rows.append((lv, "native ACD pk (xi=0)", w, sec, sec))
    w = N["ct"] * 8; sec = N["nct"] * N["k"] * math.log2(3) + lam  # ternary e per integer + message
    rows.append((lv, "native ACD ct", w, sec, sec))
    # option P (the paper's scheme), balanced xi=0 set from results/pure_acd_params.csv
    R = next(r for r in csv.DictReader(open("results/pure_acd_params.csv")) if r["level"] == str(lv) and r["xi"] == "0")
    k, eta, rho, L, nct = (int(R[x]) for x in ("k", "eta", "rho", "L", "nct"))
    w = int(R["pk"]) * 8; sec = eta + (k + 2) * (rho + 1)  # p and the k+2 noises r_i (delta_i = chi_i mod p - r_i)
    rows.append((lv, "P pk (xi=0)", w, sec, sec))
    # ct: e uniform on [-B,B]^k per chunk carries more entropy than the ct (LHL); the ct is statistically uniform given pk,
    # so the secret content of the wire is capped at the wire size
    w = int(R["ct"]) * 8; raw = nct * k * math.log2(2 ** (L + 1) + 1) + lam; sec = min(raw, w)
    rows.append((lv, "P ct", w, sec, sec))
with open("results/entropy.csv", "w", newline="") as fh:
    cw = csv.writer(fh); cw.writerow(["level", "object", "wire_bits", "secret_H", "secret_Hmin", "pseudo_bits", "secret_frac"])
    for lv, name, w, s, sm in rows:
        cw.writerow([lv, name, round(w), round(s), round(sm), round(w - s), round(s / w, 4)])
        print(f"L{lv} {name:24s} wire={w:>12,.0f}  H={s:>9,.0f}  Hmin={sm:>9,.0f}  pseudo={w-s:>12,.0f}  secret/wire={s/w:6.1%}")
