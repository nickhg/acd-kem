/* dudect (Reparaz-Balasch-Verbauwhede) timing-leakage tests for the C KEM, fixed-vs-random:
 *   decaps : class 0 = one fixed valid ciphertext, class 1 = uniformly random ciphertexts (implicit-rejection path, varying m').
 *   coeffs : coefficient streams for all chunks; class 0 = fixed coins, class 1 = random coins.
 * Ciphertexts are parsed (public data) before measurement; the measured call is decaps() on limbs + bytes.
 * usage: dudect_acdkem MODE SECONDS LEVEL XI LAM L MU ETA RHO GAMMA K S      (ACDKEM_REF=1 tests the variable-time mpz path) */
#define ACDKEM_NO_MAIN
#include "acdkem.c"
#define DUDECT_IMPLEMENTATION
#include "../third_party/dudect/src/dudect.h"

#define POOL 256
static params P; static kem E; static int mode;            /* 0 decaps, 1 coeffs */
static mp_limb_t *pool_l[2 * POOL], *ct2; static uint8_t *pool_b[2 * POOL]; static size_t ctlen; static uint8_t *stream; static int16_t *eb;

uint8_t do_one_computation(uint8_t *data) {
    uint32_t idx; memcpy(&idx, data, 4);
    if (mode == 0) { uint8_t K[32]; decaps(&E, pool_l[idx], pool_b[idx], ctlen, ct2, K); return K[0]; }
    uint8_t coins[32]; memcpy(coins, data + 4, 32);
    for (int j = 0; j < P.nct; j++) coeffs(&P, coins, j, stream, eb);
    return (uint8_t)eb[0];
}
void prepare_inputs(dudect_config_t *c, uint8_t *input_data, uint8_t *classes) {
    for (size_t i = 0; i < c->number_measurements; i++) {
        uint8_t *d = input_data + i * c->chunk_size; classes[i] = randombit();
        uint8_t r[2]; randombytes(r, 2); uint32_t idx = (r[0] | (r[1] << 8)) % POOL;       /* both classes draw from a pool of POOL buffers */
        idx = classes[i] ? POOL + idx : idx;                                                /* [0, POOL): copies of one valid ct; [POOL, 2POOL): random */
        memcpy(d, &idx, 4);
        if (classes[i]) randombytes(d + 4, 32); else memset(d + 4, 0x5a, 32);
    }
}
int main(int argc, char **argv) {
    if (argc < 13) { fprintf(stderr, "usage: %s MODE SECONDS LEVEL XI LAM L MU ETA RHO GAMMA K S\n", argv[0]); return 2; }
    mode = strcmp(argv[1], "coeffs") == 0; double secs = atof(argv[2]);
    if (!parse_params(&P, argv + 2)) return 2;
    int n = P.k + 1; char seedstr[64]; snprintf(seedstr, sizeof seedstr, "dudect-%d-%s", P.level, P.xi);
    xof rnd; xof_init(&rnd, (const uint8_t *)seedstr, strlen(seedstr), "rng");
    static pkey pk; static skey sk; mpz_inits(sk.p, sk.mu, NULL); pk.delta = malloc(n * sizeof(mpz_t)); mpz_t *xs = malloc(n * sizeof(mpz_t));
    for (int i = 0; i < n; i++) { mpz_init(pk.delta[i]); mpz_init(xs[i]); }
    keygen(&P, &rnd, &pk, &sk, xs); pk.nbytes = pk_serialise(&P, &pk, &pk.bytes); expand_pk(&P, &pk, xs); kem_init(&E, &P, &pk, &sk, xs);
    size_t nl = (size_t)P.nct * E.S.nctl, nbmax = ((size_t)P.nct * (P.gamma - P.nu + 1) + 7) / 8 + 8;
    ct2 = malloc(nl * sizeof(mp_limb_t)); stream = malloc(((size_t)P.k * (P.L + 1) + 7) / 8 + 3); eb = malloc(P.k * sizeof(int16_t));
    uint8_t K[32]; int topbits = (P.gamma - P.nu) - 64 * (E.S.nctl - 1);
    for (int a = 0; a < 2 * POOL; a++) {
        pool_l[a] = malloc(nl * sizeof(mp_limb_t)); pool_b[a] = malloc(nbmax);
        if (a == 0) encaps(&E, &rnd, pool_l[0], pool_b[0], &ctlen, K);            /* valid */
        else if (a < POOL) { memcpy(pool_l[a], pool_l[0], nl * sizeof(mp_limb_t)); memcpy(pool_b[a], pool_b[0], nbmax); }   /* separate copies */
        else {
            randombytes((uint8_t *)pool_l[a], nl * sizeof(mp_limb_t));             /* uniform ct integers < 2^(gamma-nu) */
            for (int j = 0; j < P.nct; j++) { mp_limb_t *top = pool_l[a] + (size_t)j * E.S.nctl + E.S.nctl - 1; if (topbits < 64) *top &= ((mp_limb_t)1 << topbits) - 1; }
            ct_serialise(&P, &E.S, pool_l[a], pool_b[a], &ctlen);
        }
    }
    uint8_t K2[32]; int ok = decaps(&E, pool_l[0], pool_b[0], ctlen, ct2, K2); int bad = decaps(&E, pool_l[POOL], pool_b[POOL], ctlen, ct2, K2);
    printf("# dudect %s L%d xi=%s path=%s (valid ct accepted: %d, random ct accepted: %d)\n", argv[1], P.level, P.xi, E.ref ? "mpz-ref" : (E.leaky ? "LEAKY-control" : "constant-time"), ok, bad);
    dudect_config_t config = {.chunk_size = 36, .number_measurements = mode ? 2000 : 200};
    dudect_ctx_t ctx; dudect_init(&ctx, &config);
    double t0 = now(); dudect_state_t st = DUDECT_NO_LEAKAGE_EVIDENCE_YET;
    while (now() - t0 < secs) { st = dudect_main(&ctx); fflush(stdout); if (st == DUDECT_LEAKAGE_FOUND) break; }
    printf("# result after %.0f s: %s\n", now() - t0, st == DUDECT_LEAKAGE_FOUND ? "LEAKAGE FOUND" : "no leakage evidence");
    dudect_free(&ctx);
    return 0;
}
