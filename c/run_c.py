"""Run the C/GMP KEM (c/acdkem) on every spec set and check its KAT hashes against the Python reference (results/pure_acd_kem_run.txt).
usage (from the repo root): python3 c/run_c.py [BENCH_TRIALS]   -> results/c_kem_run.txt"""
import os, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from pure_acd_kem import spec

bench = sys.argv[1] if len(sys.argv) > 1 else "50"
ref = {}
for line in open("results/pure_acd_kem_run.txt"):
    m = re.match(r"L(\d) xi=(\S+)\s*\(.*KAT H\(pk\)=(\w+) H\(ct\)=(\w+) K=(\w+)", line)
    if m:
        ref[(m[1], m[2])] = (m[3], m[4], m[5])
out, bad = [], 0
for lv in (1, 3, 5):
    for xm, prg in (("0", "shake"), ("rd", "shake"), ("lam", "shake"), ("0", "aes")):
        P = spec(lv, xm, prg); lab = xm + ("aes" if prg == "aes" else "")
        args = [str(v) for v in (lv, lab, P["lam"], P["L"], P["mu"], P["eta"], P["rho"], P["gamma"], P["k"], P["s"], 5, bench)]
        r = subprocess.run(["c/acdkem", *args], capture_output=True, text=True)
        line = r.stdout.strip() or r.stderr.strip()
        m = re.search(r"KAT H\(pk\)=(\w+) H\(ct\)=(\w+) K=(\w+)", line)
        match = bool(m) and ref.get((str(lv), lab)) == (m[1], m[2], m[3])
        bad += not match
        out.append(f"{line} | KAT vs Python: {'MATCH' if match else 'MISMATCH ' + str(ref.get((str(lv), lab)))}")
        print(out[-1], flush=True)
with open("results/c_kem_run.txt", "w") as fh:
    fh.write("\n".join(out) + "\n")
sys.exit(1 if bad else 0)
