#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include <time.h>
#include "utility_function.h"

typedef uint8_t nibble;
#define STRUCTURES (1 << 10)  // How many affine spaces?


#define L_SIZE (1 << 12)
nibble L_space[L_SIZE][R][C];

void Construct_L() {

    int active_positions[3] = {1, 11, 14};

    nibble y[R][C];
    nibble x[R][C];

    for (uint32_t v = 0; v < L_SIZE; v++) {

        zero_state(y);

        for (int k = 0; k < 3; k++) {

            nibble val = (v >> (4 * k)) & 0xF;
            set_pos(y, active_positions[k], val);
        }

        copy_state(x, y);
        MixColumns(x);
        copy_state(L_space[v], x);
    }

    printf("Constructed L (%d elements).\n", L_SIZE);
}

// ============================================================
// HASH Z = {0,1,2,5,6,7,8,10,11}
// ============================================================

uint64_t extract_hash(nibble state[R][C]) {

    int Z_positions[6] = {
        8, 10, 11, 12, 13, 15
    };

    uint64_t h = 0;

    for (int i = 0; i < 6; i++) {

        h <<= 4;
        h |= get_pos(state, Z_positions[i]);
    }

    return h;
}
// ==========================================================
// HASH TABLE (Optimized with Node Pool)
// ==========================================================

typedef struct Node {

    uint32_t index;
    struct Node *next;

} Node;

#define HASH_SIZE (1 << 20)
Node *hashTable[HASH_SIZE];

// Pre-allocate exactly enough nodes for one structure
Node node_pool[L_SIZE]; 

uint32_t node_count = 0;

void clear_hash_table() {
    
    // Zero out the bucket pointers and reset the pool counter
    memset(hashTable, 0, sizeof(hashTable));
    node_count = 0;
}

void insert_hash(uint64_t hash, uint32_t index) {

    uint32_t bucket = hash % HASH_SIZE;

    // Grab a pre-allocated node from the pool instead of using malloc
    Node *newNode = &node_pool[node_count++];
    
    newNode->index = index;
    newNode->next = hashTable[bucket];
    hashTable[bucket] = newNode;
}

// ============================================================
// GENERATING SURVIVING PAIRS
// ============================================================

void Experiment(nibble roundKeys[ROUNDS+1][R][C]) {

    nibble P[R][C];
    nibble plaintexts[L_SIZE][R][C];
    nibble ciphertext[R][C];

    uint64_t hashes[L_SIZE];
    uint64_t survivors = 0;

    FILE *fp = fopen("survivingpairstosc.txt", "w");

    if (fp == NULL) {

        printf("File error.\n");
        return;
    }

    for (uint32_t s = 0; s < STRUCTURES; s++) {

        random_plaintext(P);
        clear_hash_table();

        for (uint32_t i = 0; i < L_SIZE; i++) {
           
            xor_state(plaintexts[i], P, L_space[i]);

            zip_aes(plaintexts[i], ciphertext, roundKeys, 2, 2);

            hashes[i] = extract_hash(ciphertext);

            // --------------------------------
            // Collision search
            // --------------------------------

            uint32_t bucket = hashes[i] % HASH_SIZE;

            Node *cur = hashTable[bucket];

            while (cur != NULL) {

                uint32_t j = cur->index;

                if (hashes[j] == hashes[i]) {

                    survivors++;
                    fprintf(fp, "Str. %u = ", s);
                    for (int k = 0; k < 16; k++) {
                        fprintf(fp, "%X", get_pos(P, k));
                    }
                    fprintf(fp, "\n");
                    
                    nibble delta_i[R][C];
                    xor_state(delta_i, P, plaintexts[i]);
                    fprintf(fp, "delta = ");
                    for (int k = 0; k < 16; k++) {
                        fprintf(fp, "%X", get_pos(delta_i, k));
                    }
                    fprintf(fp, "\n");
                    
                    
                    //fprintf(fp, "Pair (%u,%u)\n", j, i);
                    fprintf(fp, "P_%u = ", j);

                    for (int k = 0; k < 16; k++) {

                        fprintf(fp, "%X", get_pos(plaintexts[j], k));
                    }
                    fprintf(fp, "\n");
                    fprintf(fp, "P_%u = ", i);

                    for (int k = 0; k < 16; k++) {
                    
                        fprintf(fp, "%X", get_pos(plaintexts[i], k));
                    }
                    fprintf(fp, "\n");
                    
                    nibble delta[R][C];
                    
                    xor_state(delta, plaintexts[i], plaintexts[j]);
                    
                    fprintf(fp, "Diff. = ");

                    for (int k = 0; k < 16; k++) {
                    
                        fprintf(fp, "%X", get_pos(delta, k));
                    }
                    fprintf(fp, "\n\n");
                }
                cur = cur->next;
            }
            insert_hash(hashes[i], i);
        }
        /*
        if ((s & 0x3FF) == 0) {

            printf("Processed structures: %u\n", s);
        }
        */
    }

    fclose(fp);

    printf("\n");
    printf("Total surviving pairs = %llu\n", (unsigned long long)survivors);
}

#define MAX_PAIRS      (1 << 12)
#define MAX_CAND       4096

// ============================================================
// READ PAIRS
// ============================================================

typedef struct {

    nibble P1[R][C];
    nibble P2[R][C];

} Pair;

Pair pairs[MAX_PAIRS];
int pair_count;

void hex_to_state(const char *str, nibble s[R][C]) {

    for(int i = 0; i < 16; i++) {

        char c = str[i];

        if(c >= '0' && c <= '9')
            set_pos(s, i, c - '0');

        else if(c >= 'A' && c <= 'F')
            set_pos(s, i, c - 'A' + 10);

        else if(c >= 'a' && c <= 'f')
            set_pos(s, i, c - 'a' + 10);

        else {
            printf("Invalid hex character: %c\n", c);
            exit(1);
        }
    }
}

void read_pairs(char *filename) {

    pair_count = 0;
    FILE *fp = fopen(filename, "r");
    if(fp == NULL) {

        printf("file error\n");
        exit(0);
    }

    char line[256];

    while(fgets(line, sizeof(line), fp)) {

        if(strncmp(line, "P_", 2) == 0) {

            char hex1[17];
            char hex2[17];

            // read first plaintext
            if(sscanf(line, "P_%*d = %16s", hex1) != 1) {
                printf("parse error\n");
                exit(1);
            }

            // read second plaintext line
            if(fgets(line, sizeof(line), fp) == NULL) {
                printf("unexpected EOF\n");
                exit(1);
            }

            if(sscanf(line, "P_%*d = %16s", hex2) != 1) {
                printf("parse error\n");
                exit(1);
            }

            hex_to_state(hex1, pairs[pair_count].P1);
            hex_to_state(hex2, pairs[pair_count].P2);

            pair_count++;
        }
    }

    fclose(fp);

    printf("Loaded %d pairs\n", pair_count);
}



int main() {

    srand(time(NULL));

    nibble key[R][C] = {
        {0x0,0x1,0x2,0x3},
        {0x4,0x5,0x6,0x7},
        {0x8,0x9,0xA,0xB},
        {0xC,0xD,0xE,0xF}
    };

    nibble roundKeys[ROUNDS+1][R][C];

    KeyExpansion(key, roundKeys);

    Construct_L();
    
    int N = 1000;
    int success_count = 0;
    for (int run = 0; run < N; run++) {
        
        Experiment(roundKeys);

        read_pairs("survivingpairstosc.txt");

        int zero[8] = {1, 2, 6, 7, 8, 11, 12, 13};

        int zero_count = 0;

        for (int i = 0; i < pair_count; i++) {

            nibble o1[R][C] = {0};
            nibble o2[R][C] = {0};
            nibble d[R][C]  = {0};

            xor_state(o1, pairs[i].P1, roundKeys[0]);
            xor_state(o2, pairs[i].P2, roundKeys[0]);

            SubBytes(o1);
            SubBytes(o2);

            ShiftRows(o1);
            ShiftRows(o2);

            MixColumns(o1);
            MixColumns(o2);

            xor_state(d, o1, o2);

            int all_zero = 1;

            for (int j = 0; j < 8; j++) {
                if (get_pos(d, zero[j]) != 0) {
                    all_zero = 0;
                    break;
                }
            }

            if (all_zero) {
                zero_count++;
                //printf("Pair:%d\n", i);
                //print_vector(pairs[i].P1);
                //print_vector(pairs[i].P2);
                
                //print_state(d);
            }
        }

        printf("Run %3d: zero_count = %d\n", run + 1, zero_count);

        if (zero_count > 0)
            success_count++;
    }

    double probability = (double)success_count / N;

    printf("\nSuccessful experiments = %d / %d\n", success_count, N);
    printf("Success probability    = %.6f\n", probability);
    return 0;
}
