# acd-kem: approximate common divisors, LWE, and a KEM

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24787601.svg)](https://doi.org/10.5281/zenodo.24787601)

Code, parameter scripts, test vectors and challenge instances for

> Nick Howgrave-Graham, *Approximate Common Divisors and Learning with Errors: The Cost and Benefit of Integrality* (2026).

The paper compares the general approximate-common-divisor problem (GACD) with LWE:
the best known lattice attacks on the two cost the same per unit of lattice volume; with a rational divisor the two problems are polynomially
equivalent (given enough samples), while for integer divisors with a noisy public multiple no reduction is known in either direction at small noise;
and the bandwidth price of that difference is measured against FrodoKEM under one cost model.

The worked example is a KEM, a variant of the DGHV public-key scheme parameterised for compactness: a ciphertext is a random knapsack of public
samples xᵢ = p·qᵢ + rᵢ plus a message times a public constant, and the secret p reduces it to small noise. It is IND-CPA in the ROM from decisional
small-noise AGCD and IND-CCA in the QROM (Bindel et al., TCC 2019) with the injectivity this needs proved, for the proved parameter sets. Its cost is
10–22× FrodoKEM's public key plus ciphertext. The concrete security of the parameters (a small-gap regime, γ/η ≈ 200–270) is conjectural pending
public cryptanalysis: **attacks on the challenges are the most useful feedback.** It is a research prototype, not for production use.

## Layout

| Path | What |
|---|---|
| `SPEC.md` | Specification v0.3 (KeyGen with the public predicate F, Enc/Dec with the constant encoder, FO, parameter tables) |
| `pure_acd_kem.py` | Python reference implementation (gmpy2); prints test-vector (KAT) hashes |
| `c/acdkem.c` | C/GMP implementation, byte-exact with the Python; `make -C c`, then `python3 c/run_c.py` checks every KAT |
| `c/dudect_acdkem.c` | dudect timing-leakage harness (needs `third_party/dudect`, see below) |
| `c/bench_frodo.sh` | builds and times FrodoKEM on the same machine (needs `third_party/PQCrypto-LWEKE`) |
| `acd_model.py`, `designs.py`, `pure_acd_params.py`, `p_opt.py`, `ct_opt.py`, `ct_frontier.py`, `security_sizes.py` | lattice cost model and parameter searches |
| `lwe_coverage.py`, `frodo_via_acd.py`, `entropy.py`, `map_moments.py`, `lwe_hedge.py`, `cs_scheme.py` | reduction and comparison experiments |
| `rational_coverage_v3.py`, `rational_converse_target.py`, `make_rational_numbers.py` | the rational-divisor calibration (paper §8): LWE coverage with explicit constants, the converse targets, the price decomposition |
| `toy*.py`, `noise_check.py` | toy lattice experiments and the decryption-noise check |
| `gen_challenges.py`, `challenges/` | challenge generation and verification |
| `paper/main.tex`, `paper/make_numbers.py` | the paper; its numbers are generated from `results/` by `make_numbers.py` and `make_rational_numbers.py` |
| `results/` | outputs of the scripts above |

## Reproducing

Python 3 with gmpy2 (fpylll for the toy lattice experiments; SageMath and the lattice-estimator for `sda_estimator_check.sage`).

```
python3 pure_acd_params.py              # parameter sets -> results/pure_acd_params.csv
python3 pure_acd_kem.py                 # Python KEM, KAT hashes -> stdout
make -C c && python3 c/run_c.py         # C KEM; checks all KATs against results/pure_acd_kem_run.txt
python3 paper/make_numbers.py && python3 make_rational_numbers.py
(cd paper && pdflatex main.tex && pdflatex main.tex)
```

The C code needs GMP and OpenSSL (SHAKE-256, SHA3-256, AES-128-CTR) and AVX2; it uses AVX-VNNI when the compiler targets it (`-march=native`).
For the dudect and FrodoKEM measurements, clone `https://github.com/oreparaz/dudect` and `https://github.com/microsoft/PQCrypto-LWEKE` into
`third_party/`.

## Challenges

The instances are attached to the GitHub release as `acd_challenges_v0.tar.gz`. The repository snapshot archived at Zenodo
([doi:10.5281/zenodo.24787601](https://doi.org/10.5281/zenodo.24787601); v0.3.1 at the time of writing) includes `challenges/MANIFEST.sha3`, which fixes the
SHA3-256 of every file in that archive (≈ 100 MB unpacked). There are search-GACD instances at estimated 64/80/96/112/128-bit security, and one
instance that is an actual level-1
public key of the paper's ξ = 0 parameter set: recover p from it. Each file's header gives the parameters, a SHA3-256 commitment to the secret seed,
and SHA3-256 of p. `challenges/verify_solution.py <challenge> <p>` checks a solution. See `challenges/README.md`.

## Licence

Code: MIT (see `LICENSE`).
