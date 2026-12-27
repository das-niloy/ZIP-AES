#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "utility_function.h"

int main(void) {
    /* Initialize DDT using your utility function */
    build_ddt_table(); 

    /* The 4 active position groups for M_Delta */
    int G[4][4] = {
        {0, 5, 10, 15},
        {4, 9, 14, 3},
        {8, 13, 2, 7},
        {12, 1, 6, 11}
    };

    /* Define Active Basis for L */
    const int L_active[4] = {1, 4, 11, 14};
    nibble L_basis[4][R][C];
    
    for (int i = 0; i < 4; i++) {
        zero_state(L_basis[i]);
        set_pos(L_basis[i], L_active[i], 1); 
        MixColumns(L_basis[i]);
    }

    long double total_kappa = 0.0;
    const uint32_t L_DIFF_COUNT = (1u << 16) - 1; 
    const uint32_t MC_DIFF_COUNT = 15 * 15 * 15 * 15;
    long double denom = (long double)L_DIFF_COUNT * (long double)MC_DIFF_COUNT;

    printf("Computing kappa for 4 MC_Delta sets...\n\n");

    /* Loop over the 4 different MC_Delta sets */
    for (int M = 0; M < 4; M++) {
        nibble MC_basis[4][R][C];

        for (int i = 0; i < 4; i++) {
            zero_state(MC_basis[i]);
            set_pos(MC_basis[i], G[M][i], 1);
            InvMixColumns(MC_basis[i]);
            InvShiftRows(MC_basis[i]);
        }

        unsigned long long grand_total = 0;

        for (int a0 = 1; a0 < 16; a0++) {
            for (int a1 = 1; a1 < 16; a1++) {
                for (int a2 = 1; a2 < 16; a2++) {
                    for (int a3 = 1; a3 < 16; a3++) {
                        int a_vec[4] = {a0, a1, a2, a3};
                        
                        nibble dy[16];
                        for (int p = 0; p < 16; p++) {
                            dy[p] = gf4_mul(get_pos(MC_basis[0], p), a_vec[0]) ^
                                    gf4_mul(get_pos(MC_basis[1], p), a_vec[1]) ^
                                    gf4_mul(get_pos(MC_basis[2], p), a_vec[2]) ^
                                    gf4_mul(get_pos(MC_basis[3], p), a_vec[3]);
                        }

                        for (uint32_t v = 1; v < (1u << 16); v++) {
                            int b_vec[4] = {
                                (v >> 0) & 0xF,
                                (v >> 4) & 0xF,
                                (v >> 8) & 0xF,
                                (v >> 12) & 0xF
                            };

                            unsigned int prod = 1;
                            for (int p = 0; p < 16; p++) {
                                nibble dx = gf4_mul(get_pos(L_basis[0], p), b_vec[0]) ^
                                            gf4_mul(get_pos(L_basis[1], p), b_vec[1]) ^
                                            gf4_mul(get_pos(L_basis[2], p), b_vec[2]) ^
                                            gf4_mul(get_pos(L_basis[3], p), b_vec[3]);
                                
                                /* Using count_table from your utilities instead of local DDT */
                                prod *= count_table[dx][dy[p]];
                                if (prod == 0) break; 
                            }
                            grand_total += prod;
                        }
                    }
                }
            }
        }

        long double kappa_m = (long double)grand_total / denom;
        total_kappa += kappa_m;
        
        printf("Group %d Candidate Count : %llu\n", M, grand_total);
        printf("Group %d kappa           : %.12Lf (2^%.6Lf)\n\n", M, kappa_m, log2l(kappa_m));
    }

    long double avg_kappa = total_kappa / 4.0;
    
    printf("==================================================\n");
    printf("Average kappa            : %.12Lf (2^%.6Lf)\n", avg_kappa, log2l(avg_kappa));

    return 0;
}
