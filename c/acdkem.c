/* C/GMP implementation of the pure-ACD KEM (option P), spec v0.2, mirroring pure_acd_kem.py exactly (same SHAKE framing, XOF stream,
 * bit packing, coefficient streams), so that its KAT hashes must equal the Python reference's.
 *
 * Encaps/decaps (default path) are written to run in time independent of secrets and of anything derived from m' in decaps:
 * fixed-length per-chunk coefficient streams with a branch-free bit unpack (no rejection), an int16/AVX2(-VNNI) matrix product with
 * no data-dependent branches, fixed-width mpn arithmetic (mpn_sec_div_r / mpn_cnd_sub_n, fixed-width shift) for the reductions modulo
 * x0 and p, a constant-time ciphertext comparison and a masked select in the FO step. KeyGen and pk expansion are variable-time
 * (allowed: restart counts are independent of the final key). The mpz reference path (ACDKEM_REF=1) is variable-time, for cross-checks.
 * Whether the binary is constant-time in practice is a measurement (dudect_acdkem.c), not a claim made here.
 *
 * Build: gcc -O2 -march=native -o acdkem acdkem.c -lgmp -lcrypto
 * Usage: acdkem LEVEL XI_MODE LAM L MU ETA RHO GAMMA K S [KAT_TRIALS [BENCH_TRIALS]]
 *        (parameters as produced by pure_acd_kem.spec(); c/run_c.py passes them)
 */
#include <gmp.h>
#include <openssl/evp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

typedef struct { int level, lam, L, mu, eta, rho, gamma, k, s, t, nct, nu; const char *xi; } params;

/* ---------- hashing: shake(*parts) = SHAKE-256 over part_1 || "|" || part_2 || "|" ...  (ints/strs as decimal/utf-8) */
typedef struct { const uint8_t *p; size_t n; } part;
static part P_(const void *p, size_t n) { part x = {p, n}; return x; }
static part S_(const char *s) { part x = {(const uint8_t *)s, strlen(s)}; return x; }

static void shake_parts(uint8_t *out, size_t outlen, int np, const part *ps) {
    EVP_MD_CTX *c = EVP_MD_CTX_new();
    EVP_DigestInit_ex(c, EVP_shake256(), NULL);
    for (int i = 0; i < np; i++) { EVP_DigestUpdate(c, ps[i].p, ps[i].n); EVP_DigestUpdate(c, "|", 1); }
    EVP_DigestFinalXOF(c, out, outlen);
    EVP_MD_CTX_free(c);
}
static void sha3_256(uint8_t out[32], const uint8_t *m, size_t n) {
    EVP_MD_CTX *c = EVP_MD_CTX_new();
    EVP_DigestInit_ex(c, EVP_sha3_256(), NULL); EVP_DigestUpdate(c, m, n);
    unsigned int ol; EVP_DigestFinal_ex(c, out, &ol); EVP_MD_CTX_free(c);
}

/* ---------- XOF: SHAKE-256 in counter mode, blocks of 4096 bytes: shake(seed, label, ctr) */
typedef struct { uint8_t seed[64]; size_t seedlen; char label[16]; unsigned long ctr; uint8_t buf[4096]; size_t pos; } xof;
static void xof_init(xof *x, const uint8_t *seed, size_t n, const char *label) {
    memcpy(x->seed, seed, n); x->seedlen = n; snprintf(x->label, sizeof x->label, "%s", label); x->ctr = 0; x->pos = 4096;
}
static void xof_bytes(xof *x, uint8_t *out, size_t n) {
    while (n) {
        if (x->pos == 4096) {
            char cs[32]; snprintf(cs, sizeof cs, "%lu", x->ctr++);
            part ps[3] = {P_(x->seed, x->seedlen), S_(x->label), S_(cs)};
            shake_parts(x->buf, 4096, 3, ps); x->pos = 0;
        }
        size_t m = 4096 - x->pos; if (m > n) m = n;
        memcpy(out, x->buf + x->pos, m); x->pos += m; out += m; n -= m;
    }
}
static void import_bits(mpz_t r, const uint8_t *b, size_t nb, int nbits) {  /* big-endian, keep top nbits */
    mpz_import(r, nb, 1, 1, 1, 0, b); mpz_fdiv_q_2exp(r, r, 8 * nb - nbits);
}
static void xof_bits(xof *x, mpz_t r, int nbits) {
    size_t nb = (nbits + 7) / 8; uint8_t *b = malloc(nb); xof_bytes(x, b, nb); import_bits(r, b, nb, nbits); free(b);
}
static void uniform_below(xof *x, mpz_t r, const mpz_t n) {
    int nbits = mpz_cmp_ui(n, 1) > 0 ? (int)mpz_sizeinbase(n, 2) : 1;
    if (mpz_cmp_ui(n, 1) > 0) { mpz_t t; mpz_init(t); mpz_sub_ui(t, n, 1); nbits = (int)mpz_sizeinbase(t, 2); mpz_clear(t); }
    do xof_bits(x, r, nbits); while (mpz_cmp(r, n) >= 0);
}
static int prg_aes;                       /* parameter-set option "aes": chi_i from AES-128-CTR (as FrodoKEM-AES), else SHAKE */
static void chi_bytes(uint8_t *b, size_t nb, const uint8_t seed[32], int i) {
    if (prg_aes) {                        /* K = SHAKE(seed | "chi-aes")[:16]; counter block = i (4 bytes BE) || 0^12, 128-bit BE increment */
        static __thread EVP_CIPHER_CTX *c; static __thread uint8_t cseed[32]; static __thread int have;   /* key schedule cached per seed and thread */
        if (!have || memcmp(cseed, seed, 32)) {
            uint8_t key[16]; part ps[2] = {P_(seed, 32), S_("chi-aes")}; shake_parts(key, 16, 2, ps);
            if (!c) c = EVP_CIPHER_CTX_new();
            EVP_EncryptInit_ex(c, EVP_aes_128_ctr(), NULL, key, NULL); memcpy(cseed, seed, 32); have = 1;
        }
        uint8_t iv[16] = {0}; int ol; memset(b, 0, nb);
        iv[0] = (uint8_t)(i >> 24); iv[1] = (uint8_t)(i >> 16); iv[2] = (uint8_t)(i >> 8); iv[3] = (uint8_t)i;
        EVP_EncryptInit_ex(c, NULL, NULL, NULL, iv); EVP_EncryptUpdate(c, b, &ol, b, (int)nb);
    } else {
        char is[16]; snprintf(is, sizeof is, "%d", i); part ps[3] = {P_(seed, 32), S_("chi"), S_(is)}; shake_parts(b, nb, 3, ps);
    }
}
static void chi(mpz_t r, const uint8_t seed[32], int i, int gamma) {
    size_t nb = (gamma + 7) / 8, n8 = (nb + 7) / 8; static __thread uint8_t *buf; static __thread size_t cap;
    if (cap < 8 * n8) { free(buf); buf = malloc(8 * n8); cap = 8 * n8; }
    memset(buf, 0, 8 * n8 - nb); chi_bytes(buf + 8 * n8 - nb, nb, seed, i);         /* right-aligned in 64-bit big-endian words */
    mpz_import(r, n8, 1, 8, 1, 0, buf); mpz_fdiv_q_2exp(r, r, 8 * nb - gamma);
}

/* ---------- fixed-width big-endian bit packing (as Python pack(): leading pad bits, then each value in exactly w bits) */
typedef struct { uint8_t *buf; size_t len; long pos; uint8_t *tmp; size_t tmplen; } bitw;
static void bw_init(bitw *bw, uint8_t *buf, size_t nvals, int w) {
    size_t nbits = nvals * (size_t)w; bw->len = (nbits + 7) / 8; bw->buf = buf; memset(buf, 0, bw->len);
    bw->pos = (long)(bw->len * 8 - nbits); bw->tmplen = (w + 7) / 8; bw->tmp = malloc(bw->tmplen);
}
static size_t nbytes_of(const mpz_t v) { return mpz_sgn(v) ? (mpz_sizeinbase(v, 2) + 7) / 8 : 0; }
static void bw_put(bitw *bw, const mpz_t v, int w) {
    size_t nb = bw->tmplen, cnt, vb = nbytes_of(v); memset(bw->tmp, 0, nb);
    if (vb > nb || mpz_sgn(v) < 0 || (mpz_sgn(v) && mpz_sizeinbase(v, 2) > (size_t)w)) { fprintf(stderr, "pack: value out of range\n"); exit(3); }
    mpz_export(bw->tmp + nb - vb, &cnt, 1, 1, 1, 0, v);
    long base = bw->pos - (long)(nb * 8 - w);            /* dst bit index of tmp's first bit (excess bits are zero) */
    for (size_t k = 0; k < nb; k++) {
        long D = base + 8 * (long)k; long idx = D >= 0 ? D / 8 : -1; int sh = (int)(((D % 8) + 8) % 8); uint8_t b = bw->tmp[k];
        if (!b) continue;
        if (idx >= 0) bw->buf[idx] |= (uint8_t)(b >> sh);
        if (sh && idx + 1 < (long)bw->len) bw->buf[idx + 1] |= (uint8_t)(b << (8 - sh));
    }
    bw->pos += w;
}

/* ---------- keys */
typedef struct { uint8_t seed[32]; int i0, i1; mpz_t *delta; uint8_t *bytes; size_t nbytes; } pkey;  /* bytes: serialised pk (as received) */

typedef struct { mpz_t p, mu; uint8_t z[32]; } skey;                  /* mu: mean of the chunk noise (spec v0.2) */

static size_t pk_serialise(const params *P, const pkey *pk, uint8_t **out) {
    int w = P->eta + P->s + 2; size_t n = P->k + 1, plen = (n * (size_t)w + 7) / 8;     /* spec v0.3: seed || i0 || deltas */
    uint8_t *b = malloc(34 + plen); memcpy(b, pk->seed, 32);
    b[32] = pk->i0 >> 8; b[33] = pk->i0 & 255;
    bitw bw; bw_init(&bw, b + 34, n, w); for (size_t i = 0; i < n; i++) bw_put(&bw, pk->delta[i], w); free(bw.tmp);
    *out = b; return 34 + plen;
}
static void hpk(const pkey *pk, uint8_t h[32]) { sha3_256(h, pk->bytes, pk->nbytes); }

/* ---------- keygen (variable time) */
static void centred_noise(mpz_t r, const mpz_t x, const mpz_t p) {          /* r = x - p*round(x/p) */
    mpz_t q; mpz_init(q); mpz_fdiv_q_2exp(q, p, 1); mpz_add(q, q, x); mpz_fdiv_q(q, q, p); mpz_mul(q, q, p); mpz_sub(r, x, q); mpz_clear(q);
}
static void noise_mean(mpz_t mu, const mpz_t p, mpz_t *xs, int n, int i0, int i1) {
    /* mu = round(-1/2 sum_I r_i + r0 sum_I x_i / (2 x0)) = floor((r0 sum x_i - x0 sum r_i + x0) / (2 x0)) */
    mpz_t sx, sr, r, num, den; mpz_inits(sx, sr, r, num, den, NULL);
    for (int i = 0; i < n; i++) { if (i == i0 || i == i1) continue; mpz_add(sx, sx, xs[i]); centred_noise(r, xs[i], p); mpz_add(sr, sr, r); }
    centred_noise(r, xs[i0], p); mpz_mul(num, r, sx); mpz_submul(num, xs[i0], sr); mpz_add(num, num, xs[i0]);
    mpz_mul_2exp(den, xs[i0], 1); mpz_fdiv_q(mu, num, den);
    mpz_clears(sx, sr, r, num, den, NULL);
}
/* KeyGen attempt with lazy evaluation (same output and same random-stream consumption as the reference): every attempt draws p, the seed
 * and all (r_i, xi_i) in order, but expands only the first 8 bytes of each chi_i (chi is big-endian, so this fixes the order up to
 * 2^(8nb-64) >> 2^(eta+s+2) >= |delta_i|), then the full x_i for the argmax candidates and for i1. All k+2 samples are expanded only
 * once the restart conditions hold. Variable-time (allowed: restart counts are independent of the accepted key). */
static uint64_t chi_top64(const uint8_t seed[32], int i) {
    uint8_t b[16]; chi_bytes(b, 16, seed, i);                       /* prefix of the full chi_i byte string */
    uint64_t v = 0; for (int q = 0; q < 8; q++) v = (v << 8) | b[q]; return v;
}
static void sample_from(const params *P, mpz_t x, mpz_t delta, const uint8_t seed[32], int i, const mpz_t r, const mpz_t xi, const mpz_t p, mpz_t c, mpz_t d) {
    chi(c, seed, i, P->gamma); mpz_fdiv_r(d, c, p); mpz_addmul(d, xi, p); mpz_sub(d, d, r);
    if (delta) { mpz_set_ui(delta, 0); mpz_setbit(delta, P->rho); mpz_add(delta, delta, d); }
    mpz_sub(x, c, d);
}
static int keygen_try(const params *P, xof *rnd, pkey *pk, skey *sk, mpz_t *xs) {
    int n = P->k + 1; static mpz_t *rr, *xx; static uint64_t *top; static int nalloc;
    if (nalloc < n) { rr = malloc(n * sizeof(mpz_t)); xx = malloc(n * sizeof(mpz_t)); top = malloc(n * sizeof(uint64_t));
                      for (int i = 0; i < n; i++) { mpz_init(rr[i]); mpz_init(xx[i]); } nalloc = n; }
    mpz_t p, xr, off, c, d, tmp, xa, xb; mpz_inits(p, xr, off, c, d, tmp, xa, xb, NULL);
    xof_bits(rnd, p, P->eta); mpz_setbit(p, P->eta - 1); mpz_setbit(p, 0);
    xof_bytes(rnd, pk->seed, 32);
    mpz_set_ui(xr, 0); mpz_setbit(xr, P->s + P->eta); mpz_add(xr, xr, p); mpz_sub_ui(xr, xr, 1); mpz_fdiv_q(xr, xr, p);
    mpz_set_ui(off, 0); mpz_setbit(off, P->rho);
    for (int i = 0; i < n; i++) {                                  /* same order as the reference: r_i then xi_i, per sample */
        do { xof_bits(rnd, rr[i], P->rho + 1); mpz_sub(rr[i], rr[i], off); } while (mpz_sgn(rr[i]) == 0);   /* r != 0: never an exact multiple of p */
        if (P->s) uniform_below(rnd, xx[i], xr); else mpz_set_ui(xx[i], 0);
    }
    uint64_t mt = 0; for (int i = 0; i < n; i++) { top[i] = chi_top64(pk->seed, i); if (top[i] > mt) mt = top[i]; }
    int i0 = -1, ok = 1, ties = 0;                                 /* exact argmax among candidates (first index wins ties, as max() does) */
    for (int i = 0; i < n; i++) {
        if (top[i] + 1 < mt) continue;
        sample_from(P, xb, NULL, pk->seed, i, rr[i], xx[i], p, c, d);
        int cmpv = i0 < 0 ? 1 : mpz_cmp(xb, xa);
        if (cmpv > 0) { i0 = i; mpz_set(xa, xb); ties = 0; } else if (cmpv == 0) ties = 1;
    }
    /* public predicate F (spec v0.3): all x_i in [0, 2^gamma), x_{i0} >= 2^(gamma-1), unique maximum, x_{i0} coprime to small primes.
     * A sample can leave [0, 2^gamma) only if its leading 8 bytes of chi are all zero or all one (|delta_i| << 2^(8nb-64)): check those exactly. */
    if (ties || mpz_sizeinbase(xa, 2) < (size_t)P->gamma) ok = 0;
    for (int i = 0; ok && i < n; i++) {
        if (top[i] != 0 && top[i] != UINT64_MAX) continue;
        sample_from(P, xb, NULL, pk->seed, i, rr[i], xx[i], p, c, d);
        if (mpz_sgn(xb) < 0 || mpz_sizeinbase(xb, 2) > (size_t)P->gamma) ok = 0;
    }
    mpz_set_ui(tmp, 1);
    for (unsigned long q = 2; q <= (1UL << (P->L + 1)); q++) { mpz_set_ui(d, q); if (mpz_probab_prime_p(d, 25)) mpz_mul_ui(tmp, tmp, q); }
    if (ok) { mpz_gcd(tmp, xa, tmp); if (mpz_cmp_ui(tmp, 1) != 0) ok = 0; }
    int i1 = -1;                                                   /* spec v0.3: no message-carrier sample, no secret-dependent condition */
    if (ok) {
        for (int i = 0; i < n; i++) sample_from(P, xs[i], pk->delta[i], pk->seed, i, rr[i], xx[i], p, c, d);
        pk->i0 = i0; pk->i1 = i1; mpz_set(sk->p, p); xof_bytes(rnd, sk->z, 32); noise_mean(sk->mu, p, xs, n, i0, i1);
    }
    mpz_clears(p, xr, off, c, d, tmp, xa, xb, NULL);
    return ok;
}
static int keygen(const params *P, xof *rnd, pkey *pk, skey *sk, mpz_t *xs) { int tries = 1; while (!keygen_try(P, rnd, pk, sk, xs)) tries++; return tries; }
static void expand_pk(const params *P, const pkey *pk, mpz_t *xs) {
    mpz_t off; mpz_init(off); mpz_setbit(off, P->rho);
    #pragma omp parallel for schedule(static)               /* samples are independent */
    for (int i = 0; i < P->k + 1; i++) { chi(xs[i], pk->seed, i, P->gamma); mpz_sub(xs[i], xs[i], pk->delta[i]); mpz_add(xs[i], xs[i], off); }
    mpz_clear(off);
}

/* ---------- timers */
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static double T_samp, T_core, T_tail; static long N_enc;

/* ---------- coefficients (spec v0.2): chunk j reads exactly ceil(k(L+1)/8) bytes of SHAKE("acd-e" | coins | j as 2 bytes);
 * e'_i = next L+1 bits (MSB first), e_i = e'_i - B uniform on [-B, B-1]. Branch-free, fixed length. */
static void coeffs(const params *P, const uint8_t coins[32], int j, uint8_t *stream, int16_t *eprime) {
    int w = P->L + 1, k = P->k; size_t nb = ((size_t)k * w + 7) / 8; uint8_t jb[2] = {(uint8_t)(j >> 8), (uint8_t)j};
    part ps[3] = {S_("acd-e"), P_(coins, 32), P_(jb, 2)}; shake_parts(stream, nb, 3, ps); stream[nb] = stream[nb + 1] = stream[nb + 2] = 0;
    uint32_t mask = (1u << w) - 1;
    for (int i = 0; i < k; i++) {
        size_t bit = (size_t)i * w, q = bit >> 3; unsigned r = bit & 7;
        uint32_t v = ((uint32_t)stream[q] << 16) | ((uint32_t)stream[q + 1] << 8) | stream[q + 2];
        eprime[i] = (int16_t)((v >> (24 - r - w)) & mask);
    }
}

/* ---------- constant-time path state (built once per key, variable time) */
#define W16 24
#ifndef KC16
#define KC16 64
#endif
#ifdef __AVXVNNI__
#define MADD(a, x, e) _mm256_dpwssd_avx_epi32(a, x, e)          /* AVX-VNNI: fused multiply-add of int16 pairs into int32 */
#else
#define MADD(a, x, e) _mm256_add_epi32(a, _mm256_madd_epi16(x, e))
#endif
#include <immintrin.h>
typedef struct {
    int NW16, NJ, NP, nx, nS, nctl, nfx;      /* pieces, padded chunks, sample pairs, limbs of x0 / accumulator / ct / fx1 */
    int16_t *x16; int64_t *A64; int32_t *eP; int16_t *ebuf; uint8_t *stream;
    mp_limb_t *x0, *off, *fx1, *S, *tp; mp_size_t tpn;
} ctstate;
typedef struct { int np; mp_limb_t *p, *mneg, *c, *v, *q, *tp; mp_size_t tpn; unsigned binv; } ctsk;

static void to_limbs(mp_limb_t *out, int n, const mpz_t v) {                /* v >= 0, fits in n limbs (checked) */
    if (mpz_sgn(v) < 0 || mpz_size(v) > (size_t)n) { fprintf(stderr, "to_limbs: value out of range\n"); exit(5); }
    memset(out, 0, n * sizeof(mp_limb_t)); size_t cnt; mpz_export(out, &cnt, -1, sizeof(mp_limb_t), 0, 0, v);
}
static void ct_setup(const params *P, mpz_t *xs, int i0, int i1, ctstate *S) {
    int k = P->k, B = 1 << P->L;
    if (KC16 * (double)(2 * B) * 32767.0 >= 2147483647.0) { fprintf(stderr, "KC16 too large for L\n"); exit(4); }
    S->NW16 = (P->gamma + 1 + 14) / 15; S->NW16 = (S->NW16 + W16 - 1) / W16 * W16; S->NJ = (P->nct + 3) / 4 * 4; S->NP = (k + 1) / 2;
    S->nx = (P->gamma + 63) / 64; S->nS = (15 * S->NW16 + 64) / 64 + 3; S->nfx = S->nx;
    S->nctl = S->nx - P->nu / 64;
    S->x16 = aligned_alloc(64, (size_t)S->NP * S->NW16 * 2 * sizeof(int16_t)); memset(S->x16, 0, (size_t)S->NP * S->NW16 * 2 * sizeof(int16_t));
    S->A64 = aligned_alloc(64, (size_t)S->NJ * S->NW16 * sizeof(int64_t)); S->eP = aligned_alloc(64, (size_t)S->NP * S->NJ * sizeof(int32_t));
    S->ebuf = calloc((size_t)S->NJ * k, sizeof(int16_t)); S->stream = malloc(((size_t)k * (P->L + 1) + 7) / 8 + 3);
    mpz_t sx, t; mpz_inits(sx, t, NULL);
    int *idx = malloc(k * sizeof(int)), ii = 0;                    /* knapsack sample indices in order */
    for (int i = 0; i < k + 1; i++) {
        if (i == i0 || i == i1) continue;
        if (mpz_sgn(xs[i]) < 0) { fprintf(stderr, "negative sample: unsupported\n"); exit(4); }
        mpz_add(sx, sx, xs[i]); idx[ii++] = i;
    }
    /* 15-bit pieces read straight from GMP's limbs, written in groups of 64 samples so each block gets a contiguous run */
    #pragma omp parallel for schedule(dynamic)
    for (int g0 = 0; g0 < k; g0 += 64) {
        int g1 = g0 + 64 < k ? g0 + 64 : k;
        for (int b = 0; b < S->NW16 / W16; b++)
            for (int jj = g0; jj < g1; jj++) {
                const mp_limb_t *l = mpz_limbs_read(xs[idx[jj]]); size_t nlimb = mpz_size(xs[idx[jj]]);
                int16_t *dst = S->x16 + ((size_t)b * S->NP + jj / 2) * W16 * 2 + (jj & 1);
                for (int w = b * W16; w < (b + 1) * W16; w++) {
                    size_t bit = (size_t)w * 15, q = bit / 64; int r = bit % 64;
                    uint64_t v = q < nlimb ? l[q] >> r : 0; if (r > 49 && q + 1 < nlimb) v |= l[q + 1] << (64 - r);
                    dst[(w - b * W16) * 2] = (int16_t)(v & 0x7fff);
                }
            }
    }
    free(idx);
    /* OFF = ceil(B sum_I x_i / x0) x0 - B sum_I x_i in [0, x0): S + Kx0 = sum e'_i x_i + m fx1 + OFF >= 0 */
    mpz_mul_ui(sx, sx, B); mpz_cdiv_q(t, sx, xs[i0]); mpz_mul(t, t, xs[i0]); mpz_sub(t, t, sx);
    S->x0 = calloc(S->nx, sizeof(mp_limb_t)); S->off = calloc(S->nS, sizeof(mp_limb_t)); S->fx1 = calloc(S->nS, sizeof(mp_limb_t));
    S->S = calloc(S->nS, sizeof(mp_limb_t));
    to_limbs(S->x0, S->nx, xs[i0]); to_limbs(S->off, S->nS, t);
    mpz_set_ui(t, 0); mpz_setbit(t, P->eta - 1 - P->mu); to_limbs(S->fx1, S->nS, t);   /* spec v0.3: public constant encoder A = 2^(eta-1-mu) */
    if (S->x0[S->nx - 1] == 0) { fprintf(stderr, "x0 top limb zero: unsupported\n"); exit(4); }
    S->tpn = mpn_sec_div_r_itch(S->nS, S->nx); S->tp = malloc(S->tpn * sizeof(mp_limb_t));
    mpz_clears(sx, t, NULL);
}
static void ct_sk_setup(const params *P, const ctstate *S, const skey *sk, mpz_t *xs, int i1, ctsk *K) {
    K->np = (P->eta + 63) / 64; int nC = S->nx + 1;
    mpz_t t, u; mpz_inits(t, u, NULL);
    K->p = calloc(K->np, sizeof(mp_limb_t)); to_limbs(K->p, K->np, sk->p);
    if (K->p[K->np - 1] == 0) { fprintf(stderr, "p top limb zero: unsupported\n"); exit(4); }
    mpz_neg(t, sk->mu); mpz_mod(t, t, sk->p); K->mneg = calloc(K->np, sizeof(mp_limb_t)); to_limbs(K->mneg, K->np, t);
    (void)xs; (void)i1; (void)u; K->binv = 1;                       /* spec v0.3: message read directly, no b^-1 */
    K->c = calloc(nC, sizeof(mp_limb_t)); K->v = calloc(K->np + 1, sizeof(mp_limb_t)); K->q = calloc(nC + 1, sizeof(mp_limb_t));
    mp_size_t a = mpn_sec_div_r_itch(nC, K->np), b = mpn_sec_div_qr_itch(K->np + 1, K->np); K->tpn = a > b ? a : b;
    K->tp = malloc(K->tpn * sizeof(mp_limb_t));
    mpz_clears(t, u, NULL);
}

/* ---------- constant-time IND-CPA encryption -> ct limbs [nct][nctl] */
static void enc_ct(const params *P, ctstate *S, const int *msg, const uint8_t coins[32], mp_limb_t *ct) {
    int k = P->k, nct = P->nct, kcp = KC16 / 2, NW16 = S->NW16, NJ = S->NJ, NP = S->NP;
    double t0 = now();
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nct; j++) {
        uint8_t *st = S->stream;
        #ifdef _OPENMP
        uint8_t stl[((size_t)16384 * 17 + 7) / 8 + 3]; st = stl;
        #endif
        coeffs(P, coins, j, st, S->ebuf + (size_t)j * k);
    }
    for (int pp = 0; pp < NP; pp++)                     /* e' pairs (e'_a, e'_b) as int32 for vpmaddwd broadcast; padding chunks/samples are 0 */
        for (int j = 0; j < NJ; j++) {
            int ea = S->ebuf[(size_t)j * k + 2 * pp], eb = 2 * pp + 1 < k ? S->ebuf[(size_t)j * k + 2 * pp + 1] : 0;
            S->eP[(size_t)pp * NJ + j] = (int32_t)(((uint32_t)(uint16_t)eb << 16) | (uint16_t)ea);
        }
    double t1 = now();
    memset(S->A64, 0, (size_t)NJ * NW16 * sizeof(int64_t));
    #pragma omp parallel for schedule(static)
    for (int b = 0; b < NW16 / W16; b++)
      for (int p0 = 0; p0 < NP; p0 += kcp) {
        int p1 = p0 + kcp < NP ? p0 + kcp : NP;
        const int16_t *X = S->x16 + ((size_t)b * NP + p0) * W16 * 2;
        for (int j0 = 0; j0 < NJ; j0 += 4) {
            __m256i a00 = _mm256_setzero_si256(), a01 = a00, a02 = a00, a10 = a00, a11 = a00, a12 = a00,
                    a20 = a00, a21 = a00, a22 = a00, a30 = a00, a31 = a00, a32 = a00;
            const int16_t *x = X; const int32_t *e = S->eP + (size_t)p0 * NJ + j0;
            for (int pp = p0; pp < p1; pp++, x += W16 * 2, e += NJ) {
                __m256i x0 = _mm256_load_si256((const __m256i *)x), x1 = _mm256_load_si256((const __m256i *)(x + 16)),
                        x2 = _mm256_load_si256((const __m256i *)(x + 32));
                __m256i e0 = _mm256_set1_epi32(e[0]), e1 = _mm256_set1_epi32(e[1]), e2 = _mm256_set1_epi32(e[2]), e3 = _mm256_set1_epi32(e[3]);
                a00 = MADD(a00, x0, e0); a01 = MADD(a01, x1, e0); a02 = MADD(a02, x2, e0);
                a10 = MADD(a10, x0, e1); a11 = MADD(a11, x1, e1); a12 = MADD(a12, x2, e1);
                a20 = MADD(a20, x0, e2); a21 = MADD(a21, x1, e2); a22 = MADD(a22, x2, e2);
                a30 = MADD(a30, x0, e3); a31 = MADD(a31, x1, e3); a32 = MADD(a32, x2, e3);
            }
            __m256i acc[4][3] = {{a00, a01, a02}, {a10, a11, a12}, {a20, a21, a22}, {a30, a31, a32}};
            for (int r = 0; r < 4; r++) {
                int64_t *A = S->A64 + (size_t)(j0 + r) * NW16 + (size_t)b * W16;
                for (int q = 0; q < 3; q++) {
                    __m256i lo = _mm256_cvtepi32_epi64(_mm256_castsi256_si128(acc[r][q])), hi = _mm256_cvtepi32_epi64(_mm256_extracti128_si256(acc[r][q], 1));
                    _mm256_storeu_si256((__m256i *)(A + 8 * q), _mm256_add_epi64(_mm256_loadu_si256((const __m256i *)(A + 8 * q)), lo));
                    _mm256_storeu_si256((__m256i *)(A + 8 * q + 4), _mm256_add_epi64(_mm256_loadu_si256((const __m256i *)(A + 8 * q + 4)), hi));
                }
            }
        }
      }
    double t2 = now();
    int q = P->nu / 64; unsigned r = P->nu % 64;
    for (int j = 0; j < nct; j++) {                       /* fixed-width tail: digits -> limbs, + OFF, + m fx1, mod x0, >> nu */
        const int64_t *A = S->A64 + (size_t)j * NW16; mp_limb_t *Sl = S->S; memset(Sl, 0, S->nS * sizeof(mp_limb_t));
        unsigned __int128 c = 0;
        for (int w = 0; w < NW16; w++) {
            c += (uint64_t)A[w]; uint64_t d = (uint64_t)c & 0x7fff; c >>= 15;
            size_t bit = (size_t)w * 15, li = bit / 64; unsigned sh = bit % 64;
            Sl[li] |= d << sh; if (sh > 49) Sl[li + 1] |= d >> (64 - sh);
        }
        { size_t bit = (size_t)NW16 * 15, li = bit / 64; unsigned sh = bit % 64; uint64_t lo = (uint64_t)c, hi = (uint64_t)(c >> 64);
          Sl[li] |= lo << sh; Sl[li + 1] |= (sh ? lo >> (64 - sh) : 0) | (hi << sh); if (sh) Sl[li + 2] |= hi >> (64 - sh); }
        mpn_add_n(Sl, Sl, S->off, S->nS);
        mpn_addmul_1(Sl, S->fx1, S->nS, (mp_limb_t)msg[j]);
        mpn_sec_div_r(Sl, S->nS, S->x0, S->nx, S->tp);    /* remainder in Sl[0..nx) */
        mp_limb_t *o = ct + (size_t)j * S->nctl;
        if (r) mpn_rshift(o, Sl + q, S->nctl, r); else memcpy(o, Sl + q, S->nctl * sizeof(mp_limb_t));
    }
    T_samp += t1 - t0; T_core += t2 - t1; T_tail += now() - t2; N_enc++;
}

/* ---------- message <-> chunks, fixed width (lam <= 256, mu <= 12) */
static void msg_from_bytes(const params *P, const uint8_t *m, int *out) {
    uint64_t v[5] = {0}; int nb = P->lam / 8;
    for (int i = 0; i < nb; i++) v[(nb - 1 - i) / 8] |= (uint64_t)m[i] << (8 * ((nb - 1 - i) % 8));
    for (int j = 0; j < P->nct; j++) {
        int bit = P->mu * j, li = bit / 64, sh = bit % 64;
        uint64_t x = v[li] >> sh; if (sh + P->mu > 64) x |= v[li + 1] << (64 - sh);
        out[j] = (int)(x & (uint64_t)(P->t - 1));
    }
}
static void bytes_from_chunks(const params *P, const int *w, uint8_t *m) {
    uint64_t v[6] = {0}; int nb = P->lam / 8;
    for (int j = 0; j < P->nct; j++) {
        int bit = P->mu * j, li = bit / 64, sh = bit % 64; uint64_t x = (uint64_t)w[j];
        v[li] |= x << sh; if (sh + P->mu > 64) v[li + 1] |= x >> (64 - sh);
    }
    for (int i = 0; i < nb; i++) m[i] = (uint8_t)(v[(nb - 1 - i) / 8] >> (8 * ((nb - 1 - i) % 8)));   /* drops bits >= lam */
}

/* ---------- ciphertext bytes (public data) */
static void ct_serialise(const params *P, const ctstate *S, const mp_limb_t *ct, uint8_t *out, size_t *len) {
    int w = P->gamma - P->nu + 1; mpz_t v; mpz_init(v); bitw bw; bw_init(&bw, out, P->nct, w);
    for (int j = 0; j < P->nct; j++) { mpz_import(v, S->nctl, -1, sizeof(mp_limb_t), 0, 0, ct + (size_t)j * S->nctl); bw_put(&bw, v, w); }
    free(bw.tmp); mpz_clear(v); *len = bw.len;
}

/* ---------- constant-time decryption of chunk limbs -> message chunks */
static void dec_ct(const params *P, const ctstate *S, ctsk *K, const mp_limb_t *ct, int *w_out) {
    int nC = S->nx + 1, np = K->np, q = P->nu / 64; unsigned r = P->nu % 64;
    for (int j = 0; j < P->nct; j++) {
        mp_limb_t *c = K->c; memset(c, 0, nC * sizeof(mp_limb_t));
        const mp_limb_t *cj = ct + (size_t)j * S->nctl;               /* c = (ct << nu) + 2^(nu-1): ct is public */
        if (r) c[q + S->nctl] = mpn_lshift(c + q, cj, S->nctl, r); else memcpy(c + q, cj, S->nctl * sizeof(mp_limb_t));
        c[(P->nu - 1) / 64] |= (mp_limb_t)1 << ((P->nu - 1) % 64);
        mpn_sec_div_r(c, nC, K->p, np, K->tp);                          /* c mod p in c[0..np) */
        mp_limb_t *v = K->v;                                            /* v = (c - mu) mod p = c + (-mu mod p), conditionally - p */
        mp_limb_t carry = mpn_add_n(v, c, K->mneg, np);
        mp_limb_t borrow = mpn_sub_n(K->q, v, K->p, np);                /* scratch: v - p */
        mpn_cnd_sub_n(carry | (borrow ^ 1), v, v, K->p, np);
        int a = P->eta - 1 - P->mu;                                     /* A = 2^a; w = floor((v + A/2) / A), then w >= t -> 0 */
        memset(K->q, 0, (np + 1) * sizeof(mp_limb_t)); K->q[(a - 1) / 64] = (mp_limb_t)1 << ((a - 1) % 64);
        v[np] = mpn_add_n(v, v, K->q, np);                              /* v + A/2 over fixed width */
        unsigned sh = a % 64; size_t li = a / 64;                       /* w < 2^(mu+2) <= 2^14: bits a .. a+mu+1 */
        uint64_t lo = v[li] >> sh; if (sh) lo |= (li + 1 <= (size_t)np ? v[li + 1] : 0) << (64 - sh);
        unsigned wv = (unsigned)(lo & ((1u << (P->mu + 2)) - 1));
        unsigned keep = 0u - (unsigned)((wv - (unsigned)P->t) >> 31);  /* all ones iff wv < t (wv <= 2t, no overflow) */
        w_out[j] = (int)(wv & keep);
    }
}

/* ---------- reference (mpz, variable-time) path, for cross-checks: same arithmetic as pure_acd_kem.py */
static void enc_ref(const params *P, mpz_t *xs, int i0, int i1, const int *msg, const uint8_t coins[32], ctstate *S, mp_limb_t *ct) {
    int k = P->k, B = 1 << P->L; mpz_t acc, fx1, t; mpz_inits(acc, fx1, t, NULL); mpz_setbit(fx1, P->eta - 1 - P->mu);   /* A */
    int16_t *e = malloc(k * sizeof(int16_t));
    for (int j = 0; j < P->nct; j++) {
        coeffs(P, coins, j, S->stream, e); mpz_set_ui(acc, 0); int ii = 0;
        for (int i = 0; i < k + 1; i++) {
            if (i == i0 || i == i1) continue;
            int ev = e[ii++] - B; if (ev > 0) mpz_addmul_ui(acc, xs[i], ev); else if (ev < 0) mpz_submul_ui(acc, xs[i], -ev);
        }
        mpz_addmul_ui(acc, fx1, msg[j]); mpz_fdiv_r(acc, acc, xs[i0]); mpz_fdiv_q_2exp(t, acc, P->nu);
        to_limbs(ct + (size_t)j * S->nctl, S->nctl, t);
    }
    free(e); mpz_clears(acc, fx1, t, NULL);
}
static void dec_ref(const params *P, const ctstate *S, const skey *sk, mpz_t *xs, int i1, const mp_limb_t *ct, int *w_out) {
    mpz_t b, c, w, tmp; mpz_inits(b, c, w, tmp, NULL);
    (void)xs; (void)i1;
    for (int j = 0; j < P->nct; j++) {
        mpz_import(c, S->nctl, -1, sizeof(mp_limb_t), 0, 0, ct + (size_t)j * S->nctl);
        mpz_mul_2exp(c, c, P->nu); mpz_setbit(c, P->nu - 1); mpz_sub(c, c, sk->mu); mpz_mod(c, c, sk->p);
        mpz_set_ui(tmp, 0); mpz_setbit(tmp, P->eta - 2 - P->mu); mpz_add(c, c, tmp); mpz_fdiv_q_2exp(w, c, P->eta - 1 - P->mu);
        unsigned long wv = mpz_get_ui(w); w_out[j] = wv < (unsigned long)P->t ? (int)wv : 0;
    }
    mpz_clears(b, c, w, tmp, NULL);
}

/* ---------- KEM */
typedef struct { const params *P; pkey *pk; skey *sk; mpz_t *xs; ctstate S; ctsk K; int ref, leaky; } kem;
static void enc_any(kem *E, const int *msg, const uint8_t coins[32], mp_limb_t *ct) {
    if (E->ref) enc_ref(E->P, E->xs, E->pk->i0, E->pk->i1, msg, coins, &E->S, ct); else enc_ct(E->P, &E->S, msg, coins, ct);
}
static void encaps(kem *E, xof *rnd, mp_limb_t *ct, uint8_t *ctb, size_t *ctlen, uint8_t *K) {
    const params *P = E->P; uint8_t m[32], h[32], g[64], ch[32]; int msg[64];
    xof_bytes(rnd, m, P->lam / 8); hpk(E->pk, h);
    part ps[3] = {P_(m, P->lam / 8), P_(h, 32), S_("G")}; shake_parts(g, 64, 3, ps);
    msg_from_bytes(P, m, msg); enc_any(E, msg, g + 32, ct);
    ct_serialise(P, &E->S, ct, ctb, ctlen); sha3_256(ch, ctb, *ctlen);
    part qs[3] = {P_(g, 32), P_(ch, 32), S_("KDF")}; shake_parts(K, P->lam / 8, 3, qs);
}
/* ct: received ciphertext as limbs (parsed from public bytes ctb); ct2: scratch */
static int decaps(kem *E, const mp_limb_t *ct, const uint8_t *ctb, size_t ctlen, mp_limb_t *ct2, uint8_t *K) {
    const params *P = E->P; int w[64]; uint8_t m[32], h[32], g[64], ch[32], kin[32];
    if (E->ref) dec_ref(P, &E->S, E->sk, E->xs, E->pk->i1, ct, w); else dec_ct(P, &E->S, &E->K, ct, w);
    bytes_from_chunks(P, w, m);
    hpk(E->pk, h); part ps[3] = {P_(m, P->lam / 8), P_(h, 32), S_("G")}; shake_parts(g, 64, 3, ps);
    int msg[64]; msg_from_bytes(P, m, msg); enc_any(E, msg, g + 32, ct2);
    mp_limb_t diff = 0; size_t n = (size_t)P->nct * E->S.nctl;
    uint8_t okm;
    if (E->leaky) {                                                              /* deliberately leaky variant: dudect positive control only */
        int d = memcmp(ct, ct2, n * sizeof(mp_limb_t)); okm = d ? 0 : 0xff;
        if (d) memcpy(kin, E->sk->z, 32); else memcpy(kin, g, 32);
    } else {
        for (size_t i = 0; i < n; i++) diff |= ct[i] ^ ct2[i];                   /* constant-time compare */
        okm = (uint8_t)(((diff | (0 - diff)) >> (GMP_NUMB_BITS - 1)) - 1);       /* 0xff iff diff == 0 */
        for (int i = 0; i < 32; i++) kin[i] = (uint8_t)((g[i] & okm) | (E->sk->z[i] & ~okm));
    }
    sha3_256(ch, ctb, ctlen); part qs[3] = {P_(kin, 32), P_(ch, 32), S_("KDF")}; shake_parts(K, P->lam / 8, 3, qs);
    return okm & 1;
}

static void kem_init(kem *E, const params *P, pkey *pk, skey *sk, mpz_t *xs) {
    E->P = P; E->pk = pk; E->sk = sk; E->xs = xs; E->ref = getenv("ACDKEM_REF") != NULL; E->leaky = getenv("ACDKEM_LEAKY") != NULL;
    ct_setup(P, xs, pk->i0, pk->i1, &E->S); ct_sk_setup(P, &E->S, sk, xs, pk->i1, &E->K);
}
static int parse_params(params *P, char **argv) {
    P->level = atoi(argv[1]); P->xi = argv[2]; P->lam = atoi(argv[3]); P->L = atoi(argv[4]); P->mu = atoi(argv[5]);
    P->eta = atoi(argv[6]); P->rho = atoi(argv[7]); P->gamma = atoi(argv[8]); P->k = atoi(argv[9]); P->s = atoi(argv[10]);
    P->t = 1 << P->mu; P->nct = (P->lam + P->mu - 1) / P->mu; P->nu = P->rho; prg_aes = strstr(P->xi, "aes") != NULL;
    if (P->nct > 64 || P->L + 1 > 15 || P->k > 16384 || P->lam > 256) { fprintf(stderr, "params out of range\n"); return 0; }
    return 1;
}
#ifndef ACDKEM_NO_MAIN
static int dcmp(const void *a, const void *b) { double x = *(const double *)a, y = *(const double *)b; return (x > y) - (x < y); }
static void hex8(const uint8_t *h, char *s) { for (int i = 0; i < 8; i++) sprintf(s + 2 * i, "%02x", h[i]); }
int main(int argc, char **argv) {
    if (argc < 11) { fprintf(stderr, "usage: %s LEVEL XI LAM L MU ETA RHO GAMMA K S [KAT_TRIALS [BENCH]]\n", argv[0]); return 2; }
    params P; if (!parse_params(&P, argv)) return 2;
    int kat = argc > 11 ? atoi(argv[11]) : 5, bench = argc > 12 ? atoi(argv[12]) : 50, n = P.k + 1;

    char seedstr[64]; snprintf(seedstr, sizeof seedstr, "kat-seed-%d-%s", P.level, P.xi);
    xof rnd; xof_init(&rnd, (const uint8_t *)seedstr, strlen(seedstr), "rng");
    pkey pk; skey sk; mpz_inits(sk.p, sk.mu, NULL); pk.delta = malloc(n * sizeof(mpz_t)); mpz_t *xs = malloc(n * sizeof(mpz_t));
    for (int i = 0; i < n; i++) { mpz_init(pk.delta[i]); mpz_init2(xs[i], P.gamma + 8); }

    if (getenv("ACDKEM_KGBENCH")) {                               /* mean keygen time over N fresh keys (restart counts vary) */
        int N = atoi(getenv("ACDKEM_KGBENCH")), tt = 0; double t1 = now();
        for (int r = 0; r < N; r++) { tt += keygen(&P, &rnd, &pk, &sk, xs); uint8_t *b; pk_serialise(&P, &pk, &b); free(b); }
        printf("L%d xi=%s keygen mean %.3fs over %d keys (mean %.1f tries)\n", P.level, P.xi, (now() - t1) / N, N, (double)tt / N);
        return 0;
    }
    double t0 = now(); int tries = keygen(&P, &rnd, &pk, &sk, xs); pk.nbytes = pk_serialise(&P, &pk, &pk.bytes); double tk = now() - t0;
    t0 = now(); expand_pk(&P, &pk, xs); double tx = now() - t0; kem E; kem_init(&E, &P, &pk, &sk, xs); double te = now() - t0;
    if (getenv("ACDKEM_PROF")) {
        double a = now(); for (int i = 0; i < n; i++) chi(xs[i], pk.seed, i, P.gamma); double tc = now() - a;
        expand_pk(&P, &pk, xs);
        fprintf(stderr, "expansion: chi/SHAKE %.1fms, expand_pk total %.1fms, ct_setup (pieces, OFF, limbs) %.1fms\n", 1e3 * tc, 1e3 * tx, 1e3 * (te - tx));
    }
    size_t nctot = (size_t)P.nct * E.S.nctl; mp_limb_t *ct = malloc(nctot * sizeof(mp_limb_t)), *ct2 = malloc(nctot * sizeof(mp_limb_t));
    uint8_t *ctb = malloc(((size_t)P.nct * (P.gamma - P.nu + 1) + 7) / 8 + 8); size_t ctlen = 0;
    uint8_t K[32], K2[32], hk[32], hc[32]; int fails = 0; char s1[17], s2[17], s3[17];
    int total = kat + bench; double *tenc = malloc(total * sizeof(double)), *tdec = malloc(total * sizeof(double));
    for (int tr = 0; tr < total; tr++) {
        t0 = now(); encaps(&E, &rnd, ct, ctb, &ctlen, K); tenc[tr] = now() - t0;
        t0 = now(); int ok = decaps(&E, ct, ctb, ctlen, ct2, K2); tdec[tr] = now() - t0;
        if (!ok || memcmp(K, K2, P.lam / 8)) fails++;
        if (tr == 0) { hpk(&pk, hk); sha3_256(hc, ctb, ctlen); hex8(hk, s1); hex8(hc, s2); hex8(K, s3); }
    }
    qsort(tenc, total, sizeof(double), dcmp); qsort(tdec, total, sizeof(double), dcmp);
    printf("L%d xi=%-3s(s=%3d) L=%d mu=%d k=%d gamma=%d | pk=%zu B ct=%zu B | keygen %.3fs (%d tries) expand %.4fs "
           "encaps %.2fms decaps %.2fms (median of %d) | fails %d/%d | KAT H(pk)=%s H(ct)=%s K=%s\n",
           P.level, P.xi, P.s, P.L, P.mu, P.k, P.gamma, pk.nbytes, ctlen, tk, tries, te,
           1e3 * tenc[total / 2], 1e3 * tdec[total / 2], total, fails, total, s1, s2, s3);
    if (getenv("ACDKEM_PROF") && N_enc)
        fprintf(stderr, "per enc call: sample %.2fms core %.2fms tail %.2fms\n", 1e3 * T_samp / N_enc, 1e3 * T_core / N_enc, 1e3 * T_tail / N_enc);
    return fails != 0;
}
#endif
