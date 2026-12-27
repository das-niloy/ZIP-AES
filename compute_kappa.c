#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define STATE_N 16

typedef uint8_t nibble;
typedef nibble state_t[STATE_N];

static const nibble S[16] = {
    0x6,0xB,0x5,0x4, 0x2,0xE,0x7,0xA,
    0x9,0xD,0xF,0xC, 0x3,0x1,0x0,0x8
};

static uint8_t DDT[16][16];

static inline nibble gf4_mul(nibble a, nibble b) {
    nibble p = 0;
    for (int i = 0; i < 4; i++) {
        if (b & 1u) p ^= a;
        uint8_t hi = a & 0x8u;
        a <<= 1;
        if (hi) a ^= 0x3u;
        b >>= 1;
    }
    return p & 0xFu;
}

static inline void zero_state(state_t s) { memset(s, 0, STATE_N); }
static inline void copy_state(state_t d, const state_t s) { memcpy(d, s, STATE_N); }

static inline void MixColumns(state_t s) {
    for (int c = 0; c < 4; c++) {
        nibble a0 = s[4 * c + 0], a1 = s[4 * c + 1], a2 = s[4 * c + 2], a3 = s[4 * c + 3];
        s[4 * c + 0] = (gf4_mul(0x2,a0) ^ gf4_mul(0x3,a1) ^ a2 ^ a3) & 0xF;
        s[4 * c + 1] = (a0 ^ gf4_mul(0x2,a1) ^ gf4_mul(0x3,a2) ^ a3) & 0xF;
        s[4 * c + 2] = (a0 ^ a1 ^ gf4_mul(0x2,a2) ^ gf4_mul(0x3,a3)) & 0xF;
        s[4 * c + 3] = (gf4_mul(0x3,a0) ^ a1 ^ a2 ^ gf4_mul(0x2,a3)) & 0xF;
    }
}

static inline void InvMixColumns(state_t s) {
    for (int c = 0; c < 4; c++) {
        nibble a0 = s[4 * c + 0], a1 = s[4 * c + 1], a2 = s[4 * c + 2], a3 = s[4 * c + 3];
        s[4 * c + 0] = (gf4_mul(0xE,a0) ^ gf4_mul(0xB,a1) ^ gf4_mul(0xD,a2) ^ gf4_mul(0x9,a3)) & 0xF;
        s[4 * c + 1] = (gf4_mul(0x9,a0) ^ gf4_mul(0xE,a1) ^ gf4_mul(0xB,a2) ^ gf4_mul(0xD,a3)) & 0xF;
        s[4 * c + 2] = (gf4_mul(0xD,a0) ^ gf4_mul(0x9,a1) ^ gf4_mul(0xE,a2) ^ gf4_mul(0xB,a3)) & 0xF;
        s[4 * c + 3] = (gf4_mul(0xB,a0) ^ gf4_mul(0xD,a1) ^ gf4_mul(0x9,a2) ^ gf4_mul(0xE,a3)) & 0xF;
    }
}

static inline void InvShiftRows(state_t s) {
    state_t t;
    copy_state(t, s);
    for (int row = 0; row < 4; row++) {
        for (int col = 0; col < 4; col++) {
            s[4 * ((col + row) & 3) + row] = t[4 * col + row];
        }
    }
}

static void build_ddt(void) {
    memset(DDT, 0, sizeof(DDT));
    for (int dx = 0; dx < 16; dx++) {
        for (int x = 0; x < 16; x++) {
            int dy = S[x] ^ S[x ^ dx];
            DDT[dx][dy]++;
        }
    }
}

/* -----------------------------------------------------------------
 * Function 1: Construct all Delta_in states from L-space
 * ----------------------------------------------------------------- */
static void construct_delta_in(state_t delta_in[4096]) {
    const int L_active[3] = {1, 11, 14};
    state_t L_basis[3];
    for (int i = 0; i < 3; i++) {
        zero_state(L_basis[i]);
        L_basis[i][L_active[i]] = 1;
        MixColumns(L_basis[i]);
    }

    for (uint32_t v = 0; v < 4096; v++) {
        int b0 = (v >> 0) & 0xF;
        int b1 = (v >> 4) & 0xF;
        int b2 = (v >> 8) & 0xF;
        for (int p = 0; p < STATE_N; p++) {
            delta_in[v][p] = gf4_mul(L_basis[0][p], b0) ^
                             gf4_mul(L_basis[1][p], b1) ^
                             gf4_mul(L_basis[2][p], b2);
        }
    }
}

/* -----------------------------------------------------------------
 * Function 2: Construct all Delta_out states for each column of M_Delta
 * Filters patterns where the required zero position holds after MC^{-1}.
 * ----------------------------------------------------------------- */
static void construct_delta_out(state_t delta_out_col[4][255], int pat_counts[4]) {
    const int target_MC_pos[4][2] = {
        {0, 3},   /* Column 0: active {0, 3} */
        {4, 5},   /* Column 1: active {4, 5} */
        {9, 10},  /* Column 2: active {9, 10} */
        {14, 15}  /* Column 3: active {14, 15} */
    };

    const int zero_check_pos[4] = {1, 4, 11, 14}; /* Constrained zero positions */

    for (int c = 0; c < 4; c++) {
        int count = 0;
        for (int v0 = 0; v0 < 16; v0++) {
            for (int v1 = 0; v1 < 16; v1++) {
                if (v0 == 0 && v1 == 0) continue;

                state_t target_after_mc, delta_R, delta_out;
                zero_state(target_after_mc);
                target_after_mc[target_MC_pos[c][0]] = (nibble)v0;
                target_after_mc[target_MC_pos[c][1]] = (nibble)v1;

                /* Delta_R = MC^{-1}(target) */
                copy_state(delta_R, target_after_mc);
                InvMixColumns(delta_R);

                /* Filter: check if the designated nibble is 0 */
                if (delta_R[zero_check_pos[c]] != 0) {
                    continue;
                }

                /* Delta_out = SR^{-1}(Delta_R) */
                copy_state(delta_out, delta_R);
                InvShiftRows(delta_out);

                copy_state(delta_out_col[c][count++], delta_out);
            }
        }
        pat_counts[c] = count;
    }
}


/* -----------------------------------------------------------------
 * Mirroring the structure of exact_candidate_total_fast from the paper
 * computing independent column sums to construct the total exactly.
 * ----------------------------------------------------------------- */
static unsigned long long exact_candidate_total_fast(const state_t delta_in[4096], 
                                                     const state_t delta_out_col[4][255], 
                                                     const int pat_counts[4]) {
    /* Mapped state indices per column after InvShiftRows */
    const int COL_POS[4][4] = {
        {0, 5, 10, 15},
        {4, 9, 14, 3},
        {8, 13, 2, 7},
        {12, 1, 6, 11}
    };

    unsigned long long total = 0;

    for (uint32_t v = 1; v < 4096; v++) {
        unsigned long long term = 1;
        
        for (int c = 0; c < 4; c++) {
            unsigned long long sum_c = 0;
            for (int pat = 0; pat < pat_counts[c]; pat++) {
                unsigned int prod = 1;
                for (int k = 0; k < 4; k++) {
                    int p = COL_POS[c][k];
                    nibble dx = delta_in[v][p];
                    nibble dy = delta_out_col[c][pat][p];
                    
                    /* Skip inactive S-boxes to isolate active kappa */
                    if (dx == 0 && dy == 0) continue;
                    
                    prod *= DDT[dx][dy];
                    if (prod == 0) break;
                }
                sum_c += prod;
            }
            term *= sum_c;
        }
        total += term;
    }
    return total;
}
int main(void) {
    build_ddt();

    /* 1. Generate L space */
    state_t delta_in[4096];
    construct_delta_in(delta_in);

    /* 2. Generate restricted M_Delta space */
    state_t delta_out_col[4][255];
    int pat_counts[4];
    construct_delta_out(delta_out_col, pat_counts);

    /* 3. Run exact candidate counter */
    printf("Computing exact candidate total...\n");
    unsigned long long grand_total = exact_candidate_total_fast(delta_in, delta_out_col, pat_counts);

    /* 4. Normalization */
    const long double num_L = 4095.0L; /* 2^12 - 1 */
    
    long double num_M_delta = 1.0L;
    for (int c = 0; c < 4; c++) {
        num_M_delta *= (long double)pat_counts[c];
    }

    const long double denom = num_L * num_M_delta;
    const long double kappa = (denom > 0) ? ((long double)grand_total / denom) : 0.0L;

    printf("\n================ EXACT RESULTS ================\n");
    printf("Valid patterns per col  : Col0=%d, Col1=%d, Col2=%d, Col3=%d\n",
           pat_counts[0], pat_counts[1], pat_counts[2], pat_counts[3]);
    printf("Size of M_Delta (|M_D|) : %.0Lf\n", num_M_delta);
    printf("Grand Total Candidates  : %llu\n", grand_total);
    printf("Denominator (|L|*|M_D|) : %.0Lf\n", denom);
    printf("kappa                   : %.12Lf\n", kappa);
    printf("log2(kappa)             : %.6Lf\n", log2l(kappa));
    printf("===============================================\n");

    return 0;
}
