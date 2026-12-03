# SDA cost on the spec sets through lattice-estimator's delta() and GSA / ZGSA profiles,
# with the 2016 condition sqrt(beta/d)*||t|| <= ||b*_{d-beta}||, vs our closed form / acd_model.sda_beta.
# SDA lattice (GGM16 s3): rows (2^(rho+1), x_1..x_t), x_0 e_i; d = t+1, n = 1 "xi" vector, q = x_0 ~ 2^gamma, homogeneous.
# Target t = q_0*(2^(rho+1), x_1..) mod x_0-rows, entries q_0 r_i - q_i r_0 (rms 0.47*2^(gamma-eta+rho), GGM16 Lemma 1), ||t|| ~ 0.47 sqrt(d) 2^(gamma-eta+rho).
# ZGSA is not used: its symmetric Z-construction assumes n ~ d-n (volume breaks for n=1), and the q-ceiling is never reached at d*
# (checked below: top GSA norm < q), so the Z-shape is irrelevant here.
import sys, csv
import os; sys.path.insert(0, os.environ.get("LATTICE_ESTIMATOR", "../lattice-estimator")); sys.path.insert(0, ".")  # run from the repo root
from estimator.reduction import delta as est_delta
from estimator.simulator import GSA, ZGSA
from acd_model import sda_beta
from sage.all import RR, log, sqrt

def ok(prof, d, beta, rho, eta, gamma):
    r = prof(d, 1, RR(2)**gamma, beta, xi=RR(2)**(rho + 1), tau=False)
    logt = RR(gamma - eta + rho) + log(sqrt(RR(d)), 2) + log(RR(0.47), 2)
    return logt + 0.5 * log(RR(beta) / d, 2) <= 0.5 * log(r[d - beta], 2)

def min_beta(prof, rho, eta, gamma):
    best = (10**9, None)
    d = 300
    while d < 6000:
        lo, hi = 60, min(d - 1, 2000)
        if ok(prof, d, hi, rho, eta, gamma):
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if ok(prof, d, mid, rho, eta, gamma): hi = mid
                else: lo = mid
            if hi < best[0]: best = (hi, d)
        d = int(d * 1.02) + 1
    return best

rows = list(csv.DictReader(open("results/pure_acd_params.csv")))
out = []
for R in rows:
    rho, eta, gamma, g = int(R["rho"]), int(R["eta"]), int(R["gamma"]), int(R["g"])
    ours = sda_beta(gamma, g, rho)
    bg = min_beta(GSA, rho, eta, gamma)
    top = 0.5 * log(GSA(bg[1], 1, RR(2)**gamma, bg[0], xi=RR(2)**(rho + 1), tau=False)[0], 2)
    line = dict(level=R["level"], xi=R["xi"], g=g, gamma=gamma, beta_ours=ours[0], d_ours=ours[1],
                beta_est_gsa=bg[0], d_gsa=bg[1], log2_top_gs_minus_log2_q=round(float(top - gamma), 1))
    print(line, flush=True); out.append(line)
with open("results/sda_estimator_check.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
