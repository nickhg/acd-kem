# Approximate-GCD challenges (v0)

Search-GACD instances accompanying *"Approximate Common Divisors and Learning with Errors: The Cost and Benefit of Integrality"*.
They exist to invite cryptanalysis of the small-gap, large-γ/η regime the paper's parameters use, which has not been studied by others.

## Problem
Each file lists samples xᵢ = p·qᵢ + rᵢ, with p a secret odd η-bit integer, |rᵢ| ≤ 2^ρ and xᵢ < 2^γ. **Find p.**

| file | est. security | ρ | η | γ | gap g = η−ρ | γ/η | samples |
|---|---|---|---|---|---|---|---|
| acd_64.txt  | 64  | 64  | 84  | 12,945 | 20 | 154 | 1,944 |
| acd_80.txt  | 80  | 80  | 100 | 15,118 | 20 | 151 | 2,268 |
| acd_96.txt  | 96  | 96  | 116 | 17,278 | 20 | 149 | 2,592 |
| acd_112.txt | 112 | 112 | 132 | 19,393 | 20 | 147 | 2,910 |
| acd_128.txt | 128 | 128 | 148 | 21,471 | 20 | 145 | 3,222 |
| spec_L1_xi0.txt | level 1 (spec key) | 128 | 151 | 30,101 | 23 | 199 | 5,063 |

"Estimated security" is core-SVP 0.292·β for the SDA attack under the 2016 uSVP estimate (β = ⌈bits/0.292⌉, γ = γ_min(g, ρ, β) from the
paper's Proposition 1), with ρ = bits so that the 2^ρ noise search costs the same. The samples are 3·⌈γ/g⌉, comfortably above the SDA dimension.

`spec_L1_xi0.txt` is a real public key of the paper's level-1 balanced parameter set with ξ = 0. Recovering p breaks that key. Its `pk` line
is the wire serialisation (seed ‖ i₀ ‖ δᵢ packed at η+s+2 bits, s = 0). The expanded samples xᵢ = χ(seed, i) − (δᵢ − 2^ρ) follow it, one per line,
so solvers don't need the KEM code. Two caveats: with ξ = 0 the δᵢ themselves leak about log₂k top bits of p (paper §4, "Key compression without ξ"), and attacks may use that leak.
Also, the x_{i₀} (largest) sample was rejection-sampled to have no prime factor ≤ 2^{L+1}.

## File format
Header lines start with `#`: the parameters, `commitment SHA3-256(seed) = …` and `check: SHA3-256(p as hex) = …`. Every other line
(except `pk …`) is one sample in lowercase hex without a prefix.

## What counts as a solution
The integer p. Verify it with

    python3 verify_solution.py acd_80.txt 0x<p in hex>

which checks SHA3-256 of the canonical string `hex(p)` (Python's: lowercase, `0x` prefix, no leading zeros) against the header. It also
sanity-checks that p has η bits and that every sample is within 2^ρ of a multiple of p. A partial result (for example a lower instance
broken with less than the estimated work, or a measured BKZ block size) is just as interesting. Please report the method and the resources used, by opening an issue on the repository.

## Commitments and reveal
Each instance is a deterministic function of a secret 32-byte seed (`gen_challenges.py`: `gen(bits, seed)`, or `gen_spec` → `pure_acd_kem.keygen`
with `XOF(seed, "rng")`). The header commits to SHA3-256(seed). Seeds will be revealed later. Anyone can then regenerate each file and check that
the instance was honestly generated (uniform p, uniform noise in range).

## Files
`acd_*.txt`, `spec_L1_xi0.txt` (instances), `verify_solution.py` (standard library only), `MANIFEST.sha3` (SHA3-256 of every file),
`gen_challenges.py`, `pure_acd_kem.py` and their dependencies `pure_acd_params.py`, `designs.py`, `acd_model.py` (generators, for checking after the reveal; need gmpy2).
