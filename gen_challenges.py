"""T4.7: search-AGCD challenge instances with the spec's shape, at estimated 64/80/96/112/128-bit (core-SVP 0.292*beta;
noise search 2^rho with rho = bits).
Each instance: p (eta-bit odd), m = 3*ceil(gamma/g) samples x_i = p q_i + r_i, |r_i| < 2^rho, q_i < 2^(gamma-eta). Goal: find p.
Seeds are SECRET (they determine p); the published file carries SHA3-256(seed) as a commitment, to be revealed later.
Output: challenges/acd_<bits>.txt (public), challenges/secrets/acd_<bits>.seed (secret). Both gitignored."""
import os, hashlib, math, sys
from acd_model import log2delta
from designs import gamma_min_closed
G = 20  # gap, spec-like (balanced L1 has g = 23)
def xof(seed, n):
    return hashlib.shake_256(seed).digest(n)
def gen(bits, seed):
    beta = math.ceil(bits / 0.292); rho = bits; eta = rho + G
    gamma = math.ceil(gamma_min_closed(G, beta, rho)); m = 3 * math.ceil(gamma / G)
    stream = xof(seed + b"|stream", (eta + m * (gamma + rho + 2)) // 8 + 64); pos = 0
    def take(nbits):
        nonlocal pos
        nb = (nbits + 7) // 8; v = int.from_bytes(stream[pos:pos + nb], "big") >> (8 * nb - nbits); pos += nb; return v
    p = take(eta) | (1 << (eta - 1)) | 1
    xs = [p * take(gamma - eta) + take(rho + 1) - (1 << rho) for _ in range(m)]
    return dict(bits=bits, beta=beta, rho=rho, eta=eta, gamma=gamma, g=G, m=m, p=p, xs=xs)
if __name__ == "__main__":
    os.makedirs("challenges/secrets", exist_ok=True)
    for bits in [int(a) for a in sys.argv[1:]] or [64, 80, 96, 112, 128]:
        seed = os.urandom(32)
        C = gen(bits, seed)
        with open(f"challenges/secrets/acd_{bits}.seed", "w") as fh:
            fh.write(seed.hex() + "\n" + hex(C["p"]) + "\n")
        with open(f"challenges/acd_{bits}.txt", "w") as fh:
            fh.write(f"# ACD challenge v0, est. {bits}-bit (core-SVP 0.292*beta, beta={C['beta']}; noise search 2^rho)\n")
            fh.write(f"# rho={C['rho']} eta={C['eta']} gamma={C['gamma']} gap={C['g']} samples={C['m']}\n")
            fh.write(f"# commitment SHA3-256(seed) = {hashlib.sha3_256(seed).hexdigest()}\n")
            fh.write(f"# check: SHA3-256(p as hex) = {hashlib.sha3_256(hex(C['p']).encode()).hexdigest()}\n")
            for x in C["xs"]:
                fh.write(f"{x:x}\n")
        sz = os.path.getsize(f"challenges/acd_{bits}.txt")
        print(f"{bits}-bit: beta={C['beta']} rho={C['rho']} eta={C['eta']} gamma={C['gamma']} m={C['m']} file={sz/1e6:.1f} MB")


def gen_spec(level=1, xi_mode="0"):
    """A challenge that is literally a spec public key (balanced set; L1 xi=0: g=23, gamma/eta ~ 200).
    Goal: recover p from pk. Output challenges/spec_L<level>_xi<mode>.txt (public) and challenges/secrets/spec_*.seed (secret)."""
    import gmpy2
    from pure_acd_kem import spec, keygen, XOF, serialise_pk, expand_pk
    P = spec(level, xi_mode); seed = os.urandom(32)
    pk, (p, _, _, _) = keygen(P, XOF(seed, "rng"))
    xs = expand_pk(P, pk)
    assert all(abs(x - p * ((x + p // 2) // p)) < (1 << P["rho"]) + 1 for x in xs)
    tag = f"spec_L{level}_xi{xi_mode}"
    with open(f"challenges/secrets/{tag}.seed", "w") as fh:
        fh.write(seed.hex() + "\n" + hex(p) + "\n")
    with open(f"challenges/{tag}.txt", "w") as fh:
        fh.write(f"# ACD spec-key challenge v0: recover p from this pure-ACD-KEM public key (level {level}, xi-mode {xi_mode})\n")
        fh.write(f"# rho={P['rho']} eta={P['eta']} gamma={P['gamma']} gap={P['eta']-P['rho']} k+1={P['k']+1} L={P['L']} mu={P['mu']} s={P['s']}\n")
        fh.write("# pk serialisation: seed(32 B) || i0 (2 B) || delta_i packed at eta+s+2 bits; x_i = chi(seed,i) - (delta_i - 2^rho),\n")
        fh.write("# chi(seed,i) as in pure_acd_kem.py. The expanded samples x_i follow, one per line (hex), for convenience.\n")
        fh.write(f"# commitment SHA3-256(seed) = {hashlib.sha3_256(seed).hexdigest()}\n")
        fh.write(f"# check: SHA3-256(p as hex) = {hashlib.sha3_256(hex(p).encode()).hexdigest()}\n")
        fh.write("pk " + serialise_pk(P, pk).hex() + "\n")
        for x in xs:
            fh.write(f"{int(x):x}\n")
    print(f"{tag}: eta={P['eta']} gamma={P['gamma']} ratio={P['gamma']/P['eta']:.0f} pk={len(serialise_pk(P, pk)):,} B "
          f"file={os.path.getsize(f'challenges/{tag}.txt')/1e6:.1f} MB")
