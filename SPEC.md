# Pure-ACD KEM: specification v0.3 (2 Dec 2026, research draft)

> **v0.3 changes:** the message is encoded with the public constant A = 2^(η−1−μ) instead of the sample ⌊x_{i₁}/t⌋, so there is no i₁, no
> odd-quotient condition, and IND-CPA rests on plain decisional AGCD; k+1 samples; pk = (seed, i₀, δ); decoding is a rounding shift; the proved
> mode's s gains ⌈log₂(2c_x0)⌉ bits. New KATs and spec challenge.

> **v0.2 changes (wc_to_cc_spec_v02_ct.md):** coefficients uniform on [−B, B−1] read as exactly L+1 bits (no rejection) from per-chunk
> fixed-length streams SHAKE("acd-e" | coins | j as 2 bytes); noise mean μ̂ stored in sk and subtracted in Dec; LHL entropy k·(L+1), so k
> changes slightly (L1 5,043 → 5,062). New KATs; keygen procedure unchanged but k changed, so keys (and the spec challenge) are new.
> C implementation (c/acdkem.c): encaps/decaps written for secret-independent timing (see the file header and the dudect results).
> **Options (2 Dec):** parameter sets with suffix "aes" (as FrodoKEM-AES) generate χᵢ as the top γ bits of the first ⌈γ/8⌉ bytes of AES-128-CTR under
> K = SHAKE-256(seed | "chi-aes")[:16] with initial counter block i (4 bytes BE) ‖ 0¹² (128-bit big-endian increment); everything else unchanged. In the
> ROM proof χ is a random oracle; for AES that is a heuristic, as for FrodoKEM-AES's matrix. **KeyGen implementation note:** the restart rule is unchanged
> (full restart, which keeps A.2's simulation argument), but implementations may evaluate the two restart conditions lazily: draw p, seed and all (rᵢ, ξᵢ)
> as specified, expand only the leading bytes of each χᵢ to locate the argmax (exact up to 2^(8⌈γ/8⌉−64) ≫ |δᵢ|), compute the full x_{i₀}, x_{i₁}, and expand
> all samples only for the accepted attempt. Output and random-stream consumption are identical; restart counts are independent of the accepted key.

Plan: `notes/wc_to_cc_pure_acd_kem.md`. Security: `pure_acd_kem_security.md`. Reference code: `pure_acd_kem.py` (Python + gmpy2,
unoptimised, NOT constant time; C/GMP version c/acdkem.c). Parameters: `pure_acd_params.py` → `results/pure_acd_params.csv`.

## Notation
λ ∈ {128, 192, 256}. ρ = λ (noise bits), η = ρ + g (secret bits), γ (sample bits), k (samples summed per ciphertext), B = 2^L
(coefficient bound), t = 2^μ (plaintext modulus), nct = ⌈λ/μ⌉ ciphertext integers, ν = ρ (truncated low bits), ξ-mode ∈ {0, rd, λ}
with s ∈ {0, ⌈log₂(k+1)⌉+2, λ+⌈log₂(k+1)⌉+2+⌈log₂(2c_x0)⌉} (paper App. A.1; k includes +2log₂ nct, A.3). H = SHAKE-256 (domain-separated), round(x/p) = ⌊x/p⌉.

## KeyGen
1. p ← uniform odd η-bit integer. seed ← {0,1}^256.
2. For i = 0..k: χᵢ = H(seed, "chi", i) mod 2^γ; rᵢ ← U([−2^ρ, 2^ρ) \ {0}) (resample a zero, so no sample is an exact multiple of p); ξᵢ ← U[0, ⌈2^{s+η}/p⌉) (ξᵢ = 0 if s = 0);
   δᵢ = (χᵢ mod p) + ξᵢ·p − rᵢ; xᵢ = χᵢ − δᵢ (= p·qᵢ + rᵢ).
3. i₀ = argmax xᵢ. **Reject (new seed) unless x_{i₀} has no prime factor ≤ 2^{L+1}** (LHL universality; ~7 tries at L ≈ 6).
   i₀ = argmax is public and carries no information about p beyond which sample is largest. This is the only restart condition, and it is a
   public predicate of the samples.
4. pk = (seed, i₀ (2 bytes), δ₀+2^ρ, …, δ_k+2^ρ), each δ stored in exactly η+s+2 bits (bit-packed; this fixed-width string is serialise(pk)).
   sk = (p, pk, z ← {0,1}^256, H(serialise(pk)), μ̂) with μ̂ = round(−½ Σ_{i∈I} rᵢ + r_{i₀}·Σ_{i∈I} xᵢ/(2x_{i₀})), I = indices ≠ i₀,
   rᵢ = xᵢ − p·round(xᵢ/p) (signed, |μ̂| < k·2^ρ: η+1 bits). μ̂ is the mean of the chunk noise caused by E[eᵢ] = −½ (second term: shift of Q).

## Enc_CPA(pk, m ∈ Z_t^nct; coins)
Expand xᵢ = χᵢ − δᵢ. Let X = the k samples other than i₀ (in index order), and A = 2^(η−1−μ). For each chunk j: stream_j = SHAKE-256 over the parts
"acd-e" | coins | j (2 bytes, big-endian), squeezed to exactly ⌈k(L+1)/8⌉ bytes; e_{j,i} = (bits i(L+1)..(i+1)(L+1)−1 of stream_j, MSB first) − B,
uniform on [−B, B−1]; cⱼ = (Σᵢ eⱼᵢ·Xᵢ + mⱼ·A) mod x_{i₀}. Output (cⱼ >> ν)ⱼ: γ − ν + 1 bits each; serialise(c) = the fixed-width bit-packing of the nct values.
**Memory:** the expanded pk is k·γ bits (≈ 19 MB at L1 balanced): implementations should stream/re-expand xᵢ = χᵢ − δᵢ per encapsulation
(one SHAKE squeeze + subtraction per sample) rather than store it. Constrained devices will care.

## Dec_CPA(sk, c)
For each j: c′ = ((cⱼ << ν) + 2^{ν−1} − μ̂) mod p; w = ⌊(c′ + A/2)/A⌋; mⱼ = w if w < t, else 0 (message 0 with negative noise lands just below p).
Correct whenever |noise| < A/2 = 2^(η−2−μ): p ≥ 2^(η−1) = tA, so the t points are A apart mod p with a wrap-around gap ≥ A.

## KEM (FO with implicit rejection)
All hash inputs use the fixed-width serialisations: H(pk) := H(serialise(pk)), H(c) := H(serialise(c)).
Encaps: m ← {0,1}^λ; (K̄, coins) = G(m, H(pk)); c = Enc_CPA(pk, m; coins); K = KDF(K̄, H(c)).
Decaps: m′ = Dec_CPA(sk, c); (K̄′, coins′) = G(m′, H(pk)); if Enc_CPA(pk, m′; coins′) = c then K = KDF(K̄′, H(c)) else K = KDF(z, H(c)).

## Decryption failure (proved, worst case over keys)
Chunk noise N = Σ eᵢrᵢ − Q·r₀ + m·(r₁/t − frac) + trunc, with Q = ⌊(Σ eᵢXᵢ + m⌊x₁/t⌋)/x₀⌋. With ēᵢ = eᵢ + ½ (symmetric on
[−(B−½), B−½]) N = N̄ + μ, μ as above, and Dec subtracts μ̂ = round(μ) (|μ − μ̂| ≤ ½, inside the +4 below). Hoeffding on the bounded independent ēᵢ
(|eᵢrᵢ| ≤ B·2^ρ and |eᵢXᵢ/x₀| ≤ B), with ε = 2^{−λ}/(2·nct) per sum: |N| ≤ 2^ρ·(2B·√(2k·ln(2/ε)) + 4) except with probability 2^{−λ}
over all chunks. Correctness needs this < p/(2t), so **g = μ + 2 + ⌈log₂(2B·√(2k·ln(2/ε)) + 4)⌉**. Measured (`noise_check.py`, ξ=0, 150 chunks per level):
the worst observed noise is 5.2–5.8 bits below p/(2t), against about one bit for the bound (the rest is the 2^−λ tail the bound must cover, the worst case
over keys, and Hoeffding's use of B). (A key-averaged δ, as FO actually needs, could recover ~1–2 bits: future work.)

## Parameters (Hoeffding-bounded; pk / ct in bytes; ×Frodo on pk+ct)
| Level | ξ-mode (s) | L | μ | g | η | γ | k | nct | pk | ct | ×Frodo |
|---|---|---|---|---|---|---|---|---|---|---|---|
| L1 | 0 | 5 | 5 | 23 | 151 | 30,101 | 5,062 | 26 | 96,864 | 97,416 | 10.05 |
| L1 | rd (15) | 5 | 5 | 23 | 151 | 30,101 | 5,062 | 26 | 106,357 | 97,416 | 10.54 |
| L1 | proved (148) | 7 | 5 | 25 | 153 | 35,196 | 4,433 | 26 | 167,972 | 113,975 | 14.58 |
| L3 | 0 | 6 | 6 | 26 | 218 | 50,658 | 7,294 | 32 | 200,647 | 201,868 | 12.83 |
| L3 | rd (15) | 6 | 6 | 26 | 218 | 50,658 | 7,294 | 32 | 214,325 | 201,868 | 13.26 |
| L3 | proved (212) | 8 | 6 | 28 | 220 | 58,194 | 6,510 | 32 | 353,256 | 232,012 | 18.65 |
| L5 | 0 | 7 | 8 | 29 | 285 | 77,219 | 9,718 | 32 | 348,704 | 307,856 | 15.22 |
| L5 | rd (16) | 7 | 8 | 29 | 285 | 77,219 | 9,718 | 32 | 368,142 | 307,856 | 15.67 |
| L5 | proved (276) | 8 | 6 | 28 | 284 | 72,325 | 8,095 | 43 | 568,778 | 387,377 | 22.16 |
**Quantum-conservative option ρ = 2λ** (paper §5.3; at fixed g, γ grows by ≈ λ since SDA depends on γ − ρ; re-optimised), ξ=0:
L1 pk 157,491 / ct 113,975 (14.0×, g=25); L3 pk 338,171 / ct 232,012 (18.2×, g=28); L5 pk 550,505 / ct 387,377 (21.7×, g=28). (Re-optimised at ρ = 2λ: g changes, so the ct grows too.)
For comparison, the Gaussian-tail model (`p_opt.py`) gave 7.7× / 10.0× / 12.2× (ξ=0); rigour costs 4–7 bits of g. Comparators (L1): FrodoKEM-640
9,616 / 9,720 (eFrodo; salted ct 9,752); HQC-1 2,241 / 4,433 (v5.1); Classic McEliece-348864 261,120 / 96 (2022 specification).

## Static-key parameter sets (pk fetched once; ct is the per-message cost)
Minimise ct subject to a pk cap (`ct_opt.py`, `ct_frontier.py` → `results/ct_opt.csv`, `results/ct_frontier.txt`; ξ=0, Hoeffding-bounded).
A truncated ct integer costs γ − ρ bits and SDA requires γ − ρ ≥ 1 + Γ(g) (Proposition 1, with the ρ + 1 volume term), so **raising ρ does not
shrink the ct**. The only levers are μ (fewer, wider chunks; costs g) and L. The ct floor is reached at a modest pk, and a larger pk buys nothing:
| Level | min ct (any pk) | reached at pk |
|---|---|---|
| L1 | 52.8 KB | 0.67 MB |
| L3 | 105.4 KB | 1.26 MB |
| L5 | 185.2 KB | 1.53 MB |
**Correction (1 Dec):** earlier versions showed a "knee" (L1: 498 B ct at 19.6 MB pk). The model behind it dropped the ρ + 1 in the SDA volume.
Those points have γ − ρ ≈ λ + g ≈ 150 bits and fall to SDA in dimension ≈ 10. They are withdrawn.
Versus McEliece-348864 (261 KB pk / 96 B ct; quasi-polynomial distinguisher, not practical), the best static-key set at L1 has ~2.6× larger pk and ~550× larger ct.

## Timings and test vectors
Python: `results/pure_acd_kem_run.txt` (single-threaded; 0 failures; KAT hashes per configuration from deterministic seeds). C (`c/acdkem.c`,
`c/run_c.py` checks every KAT against the Python): `results/c_kem_run.txt`, `results/c_kem_variants.txt`, `results/c_keygen_bench.txt`; FrodoKEM on the same
machine: `results/frodo_bench.txt`. Paper §10 and its speed table quote these files.

## C implementation
`c/acdkem.c` (GMP + OpenSSL; AVX2, AVX-VNNI if available). Encapsulation evaluates the n_ct × k knapsack as a small-integer matrix product on 15-bit
pieces of the samples (cut once per key), then a fixed-width reduction mod x₀ with `mpn_sec_div_r`. Encaps/decaps are written for secret-independent
timing (fixed-length coefficient streams, branch-free unpack, `mpn_sec_*` reductions, constant-time compare/select in FO); `c/dudect_acdkem.c` is the
dudect harness (with a deliberately leaky positive control, `ACDKEM_LEAKY=1`). KeyGen and pk expansion are variable-time. `ACDKEM_REF=1` selects a
plain-mpz reference path for cross-checks.
