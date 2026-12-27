#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include <time.h>
#include <omp.h>

// ============================================================
// CONFIGURATION & DEFINES
// ============================================================
#define R 4
#define C 4
#define ROUNDS 10
#define STRUCTURES (1 << 18)
#define L_SIZE (1 << 16)
#define NUM_HASHES 4
#define HASH_SIZE (1 << 20)
#define MAX_PAIRS 65536
#define MAX_CAND 8192

typedef uint8_t nibble;

// ============================================================
// GLOBAL THREAD-SAFE READ-ONLY DATA
// ============================================================
nibble sbox[16] = {0x6,0xB,0x5,0x4, 0x2,0xE,0x7,0xA, 0x9,0xD,0xF,0xC, 0x3,0x1,0x0,0x8};
nibble inv_sbox[16] = {0xE,0xD,0x4,0xC, 0x3,0x2,0x0,0x6, 0xF,0x8,0x7,0x1, 0xB,0x9,0x5,0xA};
nibble rcon[ROUNDS] = {0x1,0x2,0x4,0x8,0x3, 0x6,0xC,0xB,0x5,0xA};
int G[4][4] = {{0, 5, 10, 15}, {4, 9, 14, 3}, {8, 13, 2, 7}, {12, 1, 6, 11}};

nibble L_space[L_SIZE][R][C];
nibble MC_State[4][4][15][R][C];
nibble table[16][16][16];
int count_table[16][16];
nibble global_roundKeys[ROUNDS+1][R][C];

// Metrics structure for professional reporting
typedef struct {
    int run_id;
    uint64_t orbit_counts[NUM_HASHES];
    uint32_t pair_count;
    uint32_t *partial_keys_per_pair[4]; // Counts for each group per pair
    
    // NEW METRICS FOR AVERAGES
    uint64_t pair_product_sum;     // Sum of G0*G1*G2*G3 per pair
    uint32_t pairpair_count;       // Number of pair-pairs evaluated
    uint32_t intersection_sum[4];  // Sum of overlaps per group across pair-pairs

    int sieve_executed;
    uint32_t survived_pairpairs;
    uint64_t total_keys;
    double exec_time;
} RunMetrics;

// ============================================================
// UTILITIES
// ============================================================
void set_pos(nibble s[R][C], int idx, nibble val) { s[idx%4][idx/4] = val & 0xF; }
nibble get_pos(nibble s[R][C], int idx) { return s[idx%4][idx/4]; }
void zero_state(nibble s[R][C]) { memset(s, 0, R*C); }
void copy_state(nibble dst[R][C], nibble src[R][C]) { memcpy(dst, src, R*C); }
void xor_state(nibble o[R][C], nibble a[R][C], nibble b[R][C]) {
    for(int i=0; i<R; i++) for(int j=0; j<C; j++) o[i][j] = a[i][j]^b[i][j];
}
void random_plaintext(nibble s[R][C]) {
    for(int i=0; i<R; i++) for(int j=0; j<C; j++) s[i][j] = rand() & 0xF;
}
nibble gf4_mul(nibble a, nibble b) {
    nibble p = 0;
    for(int i=0; i<4; i++) {
        if(b&1) p^=a;
        nibble hi = a&0x8;
        a<<=1;
        if(hi) a^=0x3;
        b>>=1;
    }
    return p&0xF;
}

// AES Core
void SubBytes(nibble s[R][C]) { for(int i=0; i<R; i++) for(int j=0; j<C; j++) s[i][j]=sbox[s[i][j]]; }
void InvSubBytes(nibble s[R][C]) { for(int i=0; i<R; i++) for(int j=0; j<C; j++) s[i][j]=inv_sbox[s[i][j]]; }
void ShiftRows(nibble s[R][C]) {
    nibble t[C];
    for(int i=1; i<R; i++) {
        for(int j=0; j<C; j++) t[j] = s[i][(j+i)%C];
        for(int j=0; j<C; j++) s[i][j] = t[j];
    }
}
void InvShiftRows(nibble s[R][C]) {
    nibble t[C];
    for(int i=1; i<R; i++) {
        for(int j=0; j<C; j++) t[(j+i)%C] = s[i][j];
        for(int j=0; j<C; j++) s[i][j] = t[j];
    }
}
void MixColumns(nibble s[R][C]) {
    nibble t[R];
    for(int j=0; j<C; j++) {
        t[0] = gf4_mul(0x2,s[0][j]) ^ gf4_mul(0x3,s[1][j]) ^ s[2][j] ^ s[3][j];
        t[1] = s[0][j] ^ gf4_mul(0x2,s[1][j]) ^ gf4_mul(0x3,s[2][j]) ^ s[3][j];
        t[2] = s[0][j] ^ s[1][j] ^ gf4_mul(0x2,s[2][j]) ^ gf4_mul(0x3,s[3][j]);
        t[3] = gf4_mul(0x3,s[0][j]) ^ s[1][j] ^ s[2][j] ^ gf4_mul(0x2,s[3][j]);
        for(int i=0; i<R; i++) s[i][j] = t[i];
    }
}
void InvMixColumns(nibble s[R][C]) {
    nibble t[R];
    for(int j=0; j<C; j++) {
        t[0] = gf4_mul(0xE,s[0][j]) ^ gf4_mul(0xB,s[1][j]) ^ gf4_mul(0xD,s[2][j]) ^ gf4_mul(0x9,s[3][j]);
        t[1] = gf4_mul(0x9,s[0][j]) ^ gf4_mul(0xE,s[1][j]) ^ gf4_mul(0xB,s[2][j]) ^ gf4_mul(0xD,s[3][j]);
        t[2] = gf4_mul(0xD,s[0][j]) ^ gf4_mul(0x9,s[1][j]) ^ gf4_mul(0xE,s[2][j]) ^ gf4_mul(0xB,s[3][j]);
        t[3] = gf4_mul(0xB,s[0][j]) ^ gf4_mul(0xD,s[1][j]) ^ gf4_mul(0x9,s[2][j]) ^ gf4_mul(0xE,s[3][j]);
        for(int i=0; i<R; i++) s[i][j] = t[i];
    }
}
void AddRoundKey(nibble s[R][C], nibble k[R][C]) {
    for(int i=0; i<R; i++) for(int j=0; j<C; j++) s[i][j]^=k[i][j];
}
void KeyExpansion(nibble k[R][C], nibble rK[ROUNDS+1][R][C]) {
    for(int i=0; i<R; i++) for(int j=0; j<C; j++) rK[0][i][j]=k[i][j];
    for(int r=1; r<=ROUNDS; r++) {
        nibble t[R];
        for(int i=0; i<R; i++) t[i] = rK[r-1][i][C-1];
        nibble temp = t[0]; for(int i=0; i<R-1; i++) t[i]=t[i+1]; t[R-1]=temp;
        for(int i=0; i<R; i++) t[i] = sbox[t[i]];
        t[0] ^= rcon[r-1];
        for(int i=0; i<R; i++) rK[r][i][0] = rK[r-1][i][0] ^ t[i];
        for(int j=1; j<C; j++) for(int i=0; i<R; i++) rK[r][i][j] = rK[r-1][i][j] ^ rK[r][i][j-1];
    }
}
void zip_aes(nibble in[R][C], nibble out[R][C], nibble rK[ROUNDS+1][R][C], int Rf, int Rb) {
    nibble F[R][C], B[R][C];
    copy_state(F, in); copy_state(B, in);
    for(int r=0; r<Rf; r++) { AddRoundKey(F, rK[r]); SubBytes(F); ShiftRows(F); MixColumns(F); }
    AddRoundKey(F, rK[Rf]);
    for(int r=1; r<=Rb; r++) { AddRoundKey(B, rK[Rf+r]); InvMixColumns(B); InvShiftRows(B); InvSubBytes(B); }
    xor_state(out, F, B);
}

// ============================================================
// HASHING & ORBIT FUNCTIONS
// ============================================================
uint64_t h1(nibble s[R][C]) { int p[]={5,6,7,8,10,11,12,13,15}; uint64_t h=0; for(int i=0;i<9;i++){h<<=4;h|=get_pos(s,p[i]);} return h; }
uint64_t h2(nibble s[R][C]) { int p[]={0,1,2,8,10,11,12,13,15}; uint64_t h=0; for(int i=0;i<9;i++){h<<=4;h|=get_pos(s,p[i]);} return h; }
uint64_t h3(nibble s[R][C]) { int p[]={0,1,2,5,6,7,12,13,15}; uint64_t h=0; for(int i=0;i<9;i++){h<<=4;h|=get_pos(s,p[i]);} return h; }
uint64_t h4(nibble s[R][C]) { int p[]={0,1,2,5,6,7,8,10,11}; uint64_t h=0; for(int i=0;i<9;i++){h<<=4;h|=get_pos(s,p[i]);} return h; }
typedef uint64_t (*HF)(nibble s[R][C]);
HF HashFunc[NUM_HASHES] = {h1, h2, h3, h4};

typedef struct Node { uint64_t hash; uint32_t index; struct Node *next; } Node;

uint32_t get_swapped_index(uint32_t i, uint32_t j, int mask) {
    uint32_t iv = 0;
    for(int c=0; c<4; c++) {
        uint32_t mc = 0xF << (4*c);
        if((mask>>c)&1) iv |= (j & mc); else iv |= (i & mc);
    }
    return iv;
}

// ============================================================
// INITIALIZATION
// ============================================================
void Init_Globals() {
    memset(count_table,0,sizeof(count_table));
    for(int dx=0; dx<16; dx++) {
        for(int x=0; x<16; x++) {
            int dy = sbox[x] ^ sbox[x^dx];
            table[dx][dy][count_table[dx][dy]++] = x;
        }
    }
    int ap[4] = {1, 4, 11, 14};
    nibble y[R][C], x[R][C];
    for(uint32_t v=0; v<L_SIZE; v++) {
        zero_state(y);
        for(int k=0; k<4; k++) set_pos(y, ap[k], (v>>(4*k))&0xF);
        copy_state(x, y); MixColumns(x); copy_state(L_space[v], x);
    }
    int ac[4][4] = {{0,5,10,15}, {3,4,9,14}, {2,7,8,13}, {1,6,11,12}};
    for(int M=0; M<4; M++) {
        for(int c=0; c<4; c++) {
            for(int a=1; a<16; a++) {
                zero_state(y); set_pos(y, ac[M][c], a);
                copy_state(x,y); InvMixColumns(x); InvShiftRows(x);
                copy_state(MC_State[M][c][a-1], x);
            }
        }
    }
}

// ============================================================
// THREAD-LOCAL PIPELINE
// ============================================================
void run_pipeline(int run_id, RunMetrics *metrics) {
    double start_time = omp_get_wtime();
    metrics->run_id = run_id;
    memset(metrics->orbit_counts, 0, sizeof(metrics->orbit_counts));
    metrics->pair_count = 0;
    metrics->sieve_executed = 0;
    metrics->survived_pairpairs = 0;
    metrics->total_keys = 0;
    
    // Initialize new metrics
    metrics->pair_product_sum = 0;
    metrics->pairpair_count = 0;
    memset(metrics->intersection_sum, 0, sizeof(metrics->intersection_sum));
    for(int i=0; i<4; i++) metrics->partial_keys_per_pair[i] = NULL;

    Node ***hashTable = malloc(NUM_HASHES * sizeof(Node**));
    for(int i=0; i<NUM_HASHES; i++) hashTable[i] = calloc(HASH_SIZE, sizeof(Node*));
    
    Node *node_pool = malloc(NUM_HASHES * L_SIZE * sizeof(Node));
    uint64_t *comp_hashes = malloc(NUM_HASHES * L_SIZE * sizeof(uint64_t));
    
    // --------------------------------------------------------
    // PHASE 1: GENERATE ORBITS
    // --------------------------------------------------------
    nibble P[R][C], plaintexts[L_SIZE][R][C], ciphertext[R][C];
    FILE *fp_out[NUM_HASHES];
    for(int h=0; h<NUM_HASHES; h++) {
        char fn[64]; sprintf(fn, "run%d_orbit_h%d.txt", run_id, h+1);
        fp_out[h] = fopen(fn, "w");
    }

    for(uint32_t s=0; s<STRUCTURES; s++) {
        random_plaintext(P);
        uint32_t node_count[NUM_HASHES] = {0};
        for(int h=0; h<NUM_HASHES; h++) memset(hashTable[h], 0, HASH_SIZE * sizeof(Node*));

        for(uint32_t i=0; i<L_SIZE; i++) {
            xor_state(plaintexts[i], P, L_space[i]);
            zip_aes(plaintexts[i], ciphertext, global_roundKeys, 2, 2);
            for(int hid=0; hid<NUM_HASHES; hid++) {
                comp_hashes[hid * L_SIZE + i] = HashFunc[hid](ciphertext);
            }
        }

        for(uint32_t i=0; i<L_SIZE; i++) {
            for(int hid=0; hid<NUM_HASHES; hid++) {
                uint64_t hash = comp_hashes[hid * L_SIZE + i];
                uint32_t bucket = hash % HASH_SIZE;
                Node *cur = hashTable[hid][bucket];

                while(cur) {
                    if(cur->hash == hash) {
                        uint32_t j = cur->index;
                        uint32_t diff = i ^ j;
                        int valid = 1;
                        for(int c=0; c<4; c++) if(((diff>>(4*c))&0xF)==0) { valid=0; break; }
                        
                        if(valid) {
                            int is_canon = 1;
                            for(int m=1; m<16; m++) if(get_swapped_index(i, j, m) < j) { is_canon=0; break; }
                            
                            if(is_canon) {
                                int orbit_pass = 1;
                                for(int m=1; m<8; m++) {
                                    if(comp_hashes[hid * L_SIZE + get_swapped_index(i,j,m)] != 
                                       comp_hashes[hid * L_SIZE + get_swapped_index(j,i,m)]) {
                                        orbit_pass = 0; break;
                                    }
                                }
                                if(orbit_pass) {
                                    metrics->orbit_counts[hid]++;
                                    fprintf(fp_out[hid], "Right Orbit Confirmed! (Structure %u, Filter Class %d)\n", s, hid+1);
                                    fprintf(fp_out[hid], "P_%u = ", j);
                                    for(int k=0; k<16; k++) fprintf(fp_out[hid],"%X", get_pos(plaintexts[j],k));
                                    fprintf(fp_out[hid], "\nP_%u = ", i);
                                    for(int k=0; k<16; k++) fprintf(fp_out[hid],"%X", get_pos(plaintexts[i],k));
                                    fprintf(fp_out[hid], "\n");
                                }
                            }
                        }
                    }
                    cur = cur->next;
                }
                Node *newNode = &node_pool[hid * L_SIZE + (node_count[hid]++)];
                newNode->hash = hash; newNode->index = i;
                newNode->next = hashTable[hid][bucket];
                hashTable[hid][bucket] = newNode;
            }
        }
    }
    for(int h=0; h<NUM_HASHES; h++) fclose(fp_out[h]);
    for(int i=0; i<NUM_HASHES; i++) free(hashTable[i]);
    free(hashTable); free(node_pool); free(comp_hashes);

    // --------------------------------------------------------
    // PHASE 2: GENERATE PARTIAL KEYS
    // --------------------------------------------------------
    typedef struct { int M_index; nibble P1[R][C]; nibble P2[R][C]; } Pair;
    Pair *pairs = malloc(MAX_PAIRS * sizeof(Pair));
    int pair_count = 0;

    for(int h=0; h<NUM_HASHES; h++) {
        char fn[64]; sprintf(fn, "run%d_orbit_h%d.txt", run_id, h+1);
        FILE *fp = fopen(fn, "r");
        if(!fp) continue;
        char line[256];
        int c_M = 2;
        while(fgets(line, sizeof(line), fp)) {
            if(strstr(line, "Filter Class")) {
                int fc = 3; sscanf(line, "Right Orbit Confirmed! (Structure %*d, Filter Class %d)", &fc);
                c_M = fc - 1;
            }
            if(strncmp(line, "P_", 2) == 0) {
                char hex1[17], hex2[17];
                sscanf(line, "P_%*d = %16s", hex1);
                
                if (fgets(line, sizeof(line), fp) == NULL) break;
                sscanf(line, "P_%*d = %16s", hex2);
                
                pairs[pair_count].M_index = c_M;
                for(int k=0; k<16; k++) {
                    int v1 = (hex1[k]>='A') ? hex1[k]-'A'+10 : hex1[k]-'0';
                    int v2 = (hex2[k]>='A') ? hex2[k]-'A'+10 : hex2[k]-'0';
                    set_pos(pairs[pair_count].P1, k, v1);
                    set_pos(pairs[pair_count].P2, k, v2);
                }
                pair_count++;
            }
        }
        fclose(fp);
    }
    metrics->pair_count = pair_count;

    // Dynamically allocate metrics array to log generated partial keys per group for every pair
    for(int i=0; i<4; i++) {
        if(pair_count > 0) metrics->partial_keys_per_pair[i] = malloc(pair_count * sizeof(uint32_t));
    }

    char pk_file[64]; sprintf(pk_file, "run%d_partialkey.txt", run_id);
    FILE *fp_pk = fopen(pk_file, "w");
    
    typedef struct { uint16_t key; } Candidate;
    Candidate ***L = malloc(pair_count * sizeof(Candidate**));
    uint32_t **L_count = malloc(pair_count * sizeof(uint32_t*));
    
    for(int m=0; m<pair_count; m++) {
        L[m] = malloc(4 * sizeof(Candidate*));
        L_count[m] = calloc(4, sizeof(uint32_t));
        
        nibble deltaSB[R][C];
        xor_state(deltaSB, pairs[m].P1, pairs[m].P2);
        int M = pairs[m].M_index;
        
        fprintf(fp_pk, "PAIR %d (Filter Class %d)\n", m, M+1);
        
        for(int c=0; c<4; c++) {
            L[m][c] = malloc(MAX_CAND * sizeof(Candidate));
            uint32_t count = 0;

            for(uint32_t t=0; t<15; t++) {
                nibble Kset[4][16]; int Kc[4] = {0}; int valid = 1;
                for(int z=0; z<4; z++) {
                    int pos = G[c][z];
                    nibble dx = get_pos(deltaSB, pos);
                    nibble dy = get_pos(MC_State[M][c][t], pos);
                    int cnt = count_table[dx][dy];
                    if(cnt==0) { valid=0; break; }
                    for(int u=0; u<cnt; u++) Kset[z][Kc[z]++] = table[dx][dy][u] ^ get_pos(pairs[m].P1, pos);
                }
                if(!valid) continue;
                for(int a=0; a<Kc[0]; a++) for(int b=0; b<Kc[1]; b++)
                for(int d=0; d<Kc[2]; d++) for(int e=0; e<Kc[3]; e++) {
                    uint16_t key = (Kset[0][a]<<12)|(Kset[1][b]<<8)|(Kset[2][d]<<4)|Kset[3][e];
                    int exists=0;
                    for(uint32_t q=0; q<count; q++) if(L[m][c][q].key == key) { exists=1; break; }
                    if(!exists && count < MAX_CAND) L[m][c][count++].key = key;
                }
            }
            L_count[m][c] = count;
            metrics->partial_keys_per_pair[c][m] = count;
            
            fprintf(fp_pk, "GROUP %d SIZE %u\n", c, count);
            for(uint32_t i=0; i<count; i++) fprintf(fp_pk, "%04X\n", L[m][c][i].key);
            fprintf(fp_pk, "\n");
        }
        
        // Calculate Cartesian product for this pair and add to metrics
        uint64_t pair_prod = (uint64_t)L_count[m][0] * L_count[m][1] * L_count[m][2] * L_count[m][3];
        metrics->pair_product_sum += pair_prod;
        fprintf(fp_pk, "TOTAL POSSIBLE KEYS (G0*G1*G2*G3) = %llu\n\n", (unsigned long long)pair_prod);
    }
    fclose(fp_pk);
    free(pairs);

    // --------------------------------------------------------
    // PHASE 3: GROUP SIEVE 
    // --------------------------------------------------------
    if(pair_count < 2) {
        metrics->sieve_executed = 0;
    } else {
        metrics->sieve_executed = 1;
        
        char fin_file[64]; sprintf(fin_file, "run%d_finalkeys.txt", run_id);
        FILE *fp_fin = fopen(fin_file, "w");
        
        for(uint32_t m1=0; m1<pair_count; m1++) {
            for(uint32_t m2=m1+1; m2<pair_count; m2++) {
                metrics->pairpair_count++;
                fprintf(fp_fin, "PAIRPAIR (%u,%u) Intersections:\n", m1, m2);
                
                uint16_t I[4][256]; uint32_t Ic[4] = {0};
                
                // Track exact intersections for each group independently
                for(int c=0; c<4; c++) {
                    for(uint32_t i=0; i<L_count[m1][c]; i++) {
                        uint16_t x = L[m1][c][i].key;
                        for(uint32_t j=0; j<L_count[m2][c]; j++) {
                            if(x == L[m2][c][j].key) {
                                int e=0; 
                                for(uint32_t t=0; t<Ic[c]; t++) if(I[c][t]==x) {e=1;break;}
                                if(!e && Ic[c]<256) I[c][Ic[c]++] = x;
                            }
                        }
                    }
                    fprintf(fp_fin, "  Group %d: %u overlaps\n", c, Ic[c]);
                    metrics->intersection_sum[c] += Ic[c]; // Accumulate for global average
                }
                
                // If the pair-pair survives all 4 groups, assemble the keys
                if(Ic[0] > 0 && Ic[1] > 0 && Ic[2] > 0 && Ic[3] > 0) {
                    metrics->survived_pairpairs++;
                    for(uint32_t a=0; a<Ic[0]; a++) for(uint32_t b=0; b<Ic[1]; b++)
                    for(uint32_t c=0; c<Ic[2]; c++) for(uint32_t d=0; d<Ic[3]; d++) {
                        uint64_t K=0; uint16_t pts[4] = {I[0][a], I[1][b], I[2][c], I[3][d]};
                        for(int grp=0; grp<4; grp++) {
                            for(int i=0; i<4; i++) K |= ((uint64_t)((pts[grp]>>(12-4*i))&0xF) << (60-4*G[grp][i]));
                        }
                        fprintf(fp_fin, "KEY = %016llX\n", (unsigned long long)K);
                        metrics->total_keys++;
                    }
                }
                fprintf(fp_fin, "\n");
            }
        }
        fclose(fp_fin);
    }
    
    // Free L matrix
    for(int m=0; m<pair_count; m++) {
        for(int c=0; c<4; c++) free(L[m][c]);
        free(L[m]); free(L_count[m]);
    }
    free(L); free(L_count);
    metrics->exec_time = omp_get_wtime() - start_time;
}

// ============================================================
// MAIN ENTRY & REPORTING
// ============================================================
int main(int argc, char *argv[]) {
    int total_runs = 2; // Default total runs
    int num_threads = 0;

    if(argc > 1) total_runs = atoi(argv[1]);
    if(argc > 2) num_threads = atoi(argv[2]);

    if(num_threads > 0) omp_set_num_threads(num_threads);
    else num_threads = omp_get_max_threads();

    srand((unsigned)time(NULL));
    
    nibble key[R][C] = {{0x0,0x1,0x2,0x3}, {0x4,0x5,0x6,0x7}, {0x8,0x9,0xA,0xB}, {0xC,0xD,0xE,0xF}};
    KeyExpansion(key, global_roundKeys);
    Init_Globals();

    printf("Starting %d AES analysis runs across %d CPU cores...\n\n", total_runs, num_threads);
    
    RunMetrics *results = malloc(total_runs * sizeof(RunMetrics));

    #pragma omp parallel for schedule(dynamic)
    for(int i=0; i<total_runs; i++) {
        run_pipeline(i, &results[i]);
    }

    // --------------------------------------------------------
    // AGGREGATION & SUMMARY GENERATION
    // --------------------------------------------------------
    FILE *f_sum = fopen("summary.txt", "w");
    if(!f_sum) {
        printf("Failed to create summary.txt!\n");
        return 1;
    }

    int runs_with_pairs = 0;
    int runs_sieve_executed = 0;
    uint64_t grand_total_keys = 0;
    
    // Global accumulators for new metrics
    uint64_t global_pair_product_sum = 0;
    uint32_t global_pair_count = 0;
    uint32_t global_pairpair_count = 0;
    uint32_t global_intersection_sum[4] = {0};

    for(int i=0; i<total_runs; i++) {
        RunMetrics *m = &results[i];
        
        if(m->pair_count > 0) runs_with_pairs++;
        if(m->sieve_executed) runs_sieve_executed++;
        grand_total_keys += m->total_keys;
        
        global_pair_product_sum += m->pair_product_sum;
        global_pair_count += m->pair_count;
        global_pairpair_count += m->pairpair_count;
        for(int c=0; c<4; c++) global_intersection_sum[c] += m->intersection_sum[c];

        fprintf(f_sum, "============================================================\n");
        fprintf(f_sum, "RUN %d SUMMARY\n", m->run_id);
        fprintf(f_sum, "============================================================\n");
        fprintf(f_sum, "Total Orbits Found: H1: %llu, H2: %llu, H3: %llu, H4: %llu\n", 
                (unsigned long long)m->orbit_counts[0], (unsigned long long)m->orbit_counts[1], 
                (unsigned long long)m->orbit_counts[2], (unsigned long long)m->orbit_counts[3]);
        fprintf(f_sum, "Total Pairs Extracted: %u\n\n", m->pair_count);

        if(m->pair_count > 0) {
            fprintf(f_sum, "--- Partial Key Counts Per Pair ---\n");
            for(uint32_t p=0; p < m->pair_count; p++) {
                fprintf(f_sum, "Pair %u: G0=%u, G1=%u, G2=%u, G3=%u\n", p,
                        m->partial_keys_per_pair[0][p], m->partial_keys_per_pair[1][p],
                        m->partial_keys_per_pair[2][p], m->partial_keys_per_pair[3][p]);
            }
            fprintf(f_sum, "\n");
        }

        fprintf(f_sum, "--- Sieve Process ---\n");
        if(m->sieve_executed) {
            fprintf(f_sum, "Sieve Executed: YES\n");
            fprintf(f_sum, "Pair-Pairs Evaluated: %u\n", m->pairpair_count);
            fprintf(f_sum, "Survived Pair-Pairs: %u\n", m->survived_pairpairs);
            fprintf(f_sum, "Total Keys Generated: %llu\n", (unsigned long long)m->total_keys);
        } else {
            fprintf(f_sum, "Sieve Executed: NO (Insufficient Pairs)\n");
        }
        fprintf(f_sum, "Execution Time: %.3f seconds\n\n", m->exec_time);

        // Free the dynamically allocated metrics arrays
        for(int c=0; c<4; c++) {
            if(m->partial_keys_per_pair[c]) free(m->partial_keys_per_pair[c]);
        }
    }

    // Calculate Probabilities
    double prob_at_least_one_pair = ((double)runs_with_pairs / total_runs) * 100.0;
    double prob_sieve_executed = ((double)runs_sieve_executed / total_runs) * 100.0;

    fprintf(f_sum, "============================================================\n");
    fprintf(f_sum, "GLOBAL PROBABILITY & SUMMARY REPORT\n");
    fprintf(f_sum, "============================================================\n");
    fprintf(f_sum, "Total Runs Executed: %d\n", total_runs);
    fprintf(f_sum, "Runs with >= 1 Pair (Orbit Found): %d (Probability: %.2f%%)\n", runs_with_pairs, prob_at_least_one_pair);
    fprintf(f_sum, "Runs with Sieve Executed (>= 2 Pairs): %d (Probability: %.2f%%)\n", runs_sieve_executed, prob_sieve_executed);
    fprintf(f_sum, "Total Keys Recovered Across All Runs: %llu\n\n", (unsigned long long)grand_total_keys);
    
    // Print the requested averages
    fprintf(f_sum, "--- Global Averages Across All Runs ---\n");
    if (global_pair_count > 0) {
        fprintf(f_sum, "Avg Possible Keys (Cartesian Product) per Survived Pair: %.2f\n", 
                (double)global_pair_product_sum / global_pair_count);
    }
    if (global_pairpair_count > 0) {
        fprintf(f_sum, "Avg Intersections per Pair-Pair:\n");
        for(int c=0; c<4; c++) {
            fprintf(f_sum, "  Group %d: %.4f overlaps\n", c, 
                    (double)global_intersection_sum[c] / global_pairpair_count);
        }
    }
    fclose(f_sum);

    printf("Analysis Complete. Comprehensive report saved to 'summary.txt'.\n");
    printf("Global Probability of >= 1 Pair: %.2f%%\n", prob_at_least_one_pair);
    printf("Global Probability Sieve Executed: %.2f%%\n", prob_sieve_executed);
    
    free(results);
    return 0;
}
