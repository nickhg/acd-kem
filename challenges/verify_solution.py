#!/usr/bin/env python3
"""Verify a claimed solution to an ACD challenge (Python 3 standard library only).
Usage: python3 verify_solution.py <challenge.txt> <p>     (p as 0x-prefixed hex, or decimal)
Checks (1) SHA3-256 of the canonical string hex(p) (lowercase, '0x' prefix, no leading zeros) against the published value and
(2) that every listed sample x satisfies |x - p*round(x/p)| < 2^rho + 1. Check (1) alone decides the challenge; (2) is a sanity check."""
import sys, hashlib
def main(path, ps):
    p = int(ps, 16) if ps.lower().startswith("0x") else int(ps)
    hdr, xs = {}, []
    for line in open(path):
        if line.startswith("#"):
            for tok in line[1:].replace(",", " ").split():
                if "=" in tok and not tok.endswith("="):
                    k, v = tok.split("=", 1); hdr.setdefault(k, v)
            if "SHA3-256(p as hex) =" in line: target = line.split("= ")[1].strip()
        elif line.startswith("pk "): continue
        elif line.strip(): xs.append(int(line, 16))
    ok_hash = hashlib.sha3_256(hex(p).encode()).hexdigest() == target
    rho = int(hdr["rho"]); bad = sum(abs(x - p * ((x + p // 2) // p)) > (1 << rho) for x in xs)
    eta = int(hdr["eta"]); print(f"bit length of p: {p.bit_length()} (expected eta = {eta})")
    print(f"hash check: {'PASS' if ok_hash else 'FAIL'};  samples within 2^rho of a multiple of p: {len(xs) - bad}/{len(xs)}")
    return 0 if ok_hash else 1
if __name__ == "__main__":
    if len(sys.argv) != 3: sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
