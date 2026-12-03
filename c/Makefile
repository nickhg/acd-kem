# C/GMP implementation of the pure-ACD KEM (option P). Needs GMP and OpenSSL (SHAKE-256, SHA3-256); the fast path needs AVX2 (AVX-VNNI if present).
CFLAGS ?= -O3 -march=native -Wall -Wextra -Wno-unknown-pragmas
LIBS = -lgmp -lcrypto -lm
acdkem: acdkem.c
	$(CC) $(CFLAGS) -o $@ $< $(LIBS)
variants: acdkem acdkem_avx2 acdkem_omp
acdkem_avx2: acdkem.c
	$(CC) $(CFLAGS) -mno-avxvnni -o $@ $< $(LIBS)
acdkem_omp: acdkem.c
	$(CC) $(CFLAGS) -fopenmp -o $@ $< $(LIBS)
clean:
	rm -f acdkem acdkem_avx2 acdkem_omp
