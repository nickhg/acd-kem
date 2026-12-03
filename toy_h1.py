"""Check of the paper's Heuristic 2: 1-dim LP analogue b = a*s + e mod Q (|s| ~ 2^sigma, |e| ~ 2^rho) is recovered by
LLL on the rescaled 3-dim Kannan embedding iff sigma + rho < gamma (= log Q), i.e. exactly when the scheme is correct."""
import random, sys
from fpylll import IntegerMatrix, LLL
def trial(gamma, sigma, rho, seed):
    R = random.Random(seed)
    Q = R.getrandbits(gamma) | (1 << (gamma - 1)); a = R.randrange(Q)
    s = R.randrange(-(1 << sigma), 1 << sigma); e = R.randrange(-(1 << rho), 1 << rho)
    b = (a * s + e) % Q
    Wx, Wy, T = 1 << rho, 1 << sigma, 1 << (sigma + rho)
    B = IntegerMatrix.from_matrix([[Wx, -a * Wy, 0], [0, Q * Wy, 0], [0, b * Wy, T]])
    LLL.reduction(B)
    for i in range(3):
        v = list(B[i])
        if abs(v[2]) == T and v[0] % Wx == 0:
            x = v[0] // Wx * (1 if v[2] == T else -1)
            if x == s: return True
    return False
gamma = int(sys.argv[1]) if len(sys.argv) > 1 else 256
print("gamma =", gamma, "| sigma+rho : success rate (20 trials, sigma = rho)")
for tot in range(gamma - 40, gamma + 21, 4):
    sg = tot // 2; rh = tot - sg
    ok = sum(trial(gamma, sg, rh, t) for t in range(20))
    print(f"  {tot:4d} ({tot-gamma:+d}) : {ok}/20")
