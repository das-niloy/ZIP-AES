#define R 4
#define C 4
#define ROUNDS 10

typedef uint8_t nibble;

// ============================================================
// GF(2^4)
// ============================================================

nibble gf4_mul(nibble a, nibble b) {

    nibble p = 0;

    for (int i = 0; i < 4; i++) {

        if (b & 1)
            p ^= a;

        nibble hi = a & 0x8;

        a <<= 1;

        if (hi)
            a ^= 0x3;

        b >>= 1;
    }

    return p & 0xF;
}

// ============================================================
// SBOX
// ============================================================

nibble sbox[16] = {
    0x6,0xB,0x5,0x4,
    0x2,0xE,0x7,0xA,
    0x9,0xD,0xF,0xC,
    0x3,0x1,0x0,0x8
};

nibble inv_sbox[16] = {
    0xE,0xD,0x4,0xC,
    0x3,0x2,0x0,0x6,
    0xF,0x8,0x7,0x1,
    0xB,0x9,0x5,0xA
};

// ============================================================
// UTILITIES
// ============================================================

void set_pos(nibble state[R][C], int idx, nibble val) {

    state[idx % 4][idx / 4] = val & 0xF;
}

nibble get_pos(nibble state[R][C], int idx) {
    
    return state[idx % 4][idx / 4];
}

void zero_state(nibble state[R][C]) {

    memset(state, 0, sizeof(nibble) * R * C);
}

void copy_state(nibble dst[R][C], nibble src[R][C]) {

    memcpy(dst, src, sizeof(nibble) * R * C);
}

void xor_state(nibble out[R][C],
               nibble a[R][C],
               nibble b[R][C]) {

    for (int i = 0; i < R; i++) {
        for (int j = 0; j < C; j++) {
            out[i][j] = a[i][j] ^ b[i][j];
        }
    }
}



void print_vector(nibble state[R][C]) {

    for (int i = 0; i < 16; i++)
        printf("%X", get_pos(state, i));

    printf("\n");
}

void print_state(nibble state[R][C]) {

    for (int i = 0; i < R; i++) {
        for(int j = 0; j < C; j++) {      
            printf("%X ", state[i][j]);
        }
        printf("\n");
    }
    printf("\n");
}

void random_plaintext(nibble state[R][C]) {

    for (int i = 0; i < R; i++) {
        for (int j = 0; j < C; j++) {
            state[i][j] = rand() & 0xF;
        }
    }
}

// ============================================================
// CORE FUNCTIONS
// ============================================================

void SubBytes(nibble state[R][C]) {

    for (int i = 0; i < R; i++)
        for (int j = 0; j < C; j++)
            state[i][j] = sbox[state[i][j]];
}

void InvSubBytes(nibble state[R][C]) {

    for (int i = 0; i < R; i++)
        for (int j = 0; j < C; j++)
            state[i][j] = inv_sbox[state[i][j]];
}

void ShiftRows(nibble state[R][C]) {

    nibble temp[C];

    for (int i = 1; i < R; i++) {

        for (int j = 0; j < C; j++)
            temp[j] = state[i][(j + i) % C];

        for (int j = 0; j < C; j++)
            state[i][j] = temp[j];
    }
}

void InvShiftRows(nibble state[R][C]) {

    nibble temp[C];

    for (int i = 1; i < R; i++) {

        for (int j = 0; j < C; j++)
            temp[(j + i) % C] = state[i][j];

        for (int j = 0; j < C; j++)
            state[i][j] = temp[j];
    }
}

void MixColumns(nibble state[R][C]) {

    nibble tmp[R];

    for (int j = 0; j < C; j++) {

        tmp[0] = gf4_mul(0x2, state[0][j]) ^
                 gf4_mul(0x3, state[1][j]) ^
                 state[2][j] ^
                 state[3][j];

        tmp[1] = state[0][j] ^
                 gf4_mul(0x2, state[1][j]) ^
                 gf4_mul(0x3, state[2][j]) ^
                 state[3][j];

        tmp[2] = state[0][j] ^
                 state[1][j] ^
                 gf4_mul(0x2, state[2][j]) ^
                 gf4_mul(0x3, state[3][j]);

        tmp[3] = gf4_mul(0x3, state[0][j]) ^
                 state[1][j] ^
                 state[2][j] ^
                 gf4_mul(0x2, state[3][j]);

        for (int i = 0; i < R; i++)
            state[i][j] = tmp[i];
    }
}

void InvMixColumns(nibble state[R][C]) {

    nibble tmp[R];

    for (int j = 0; j < C; j++) {

        tmp[0] = gf4_mul(0xE, state[0][j]) ^
                 gf4_mul(0xB, state[1][j]) ^
                 gf4_mul(0xD, state[2][j]) ^
                 gf4_mul(0x9, state[3][j]);

        tmp[1] = gf4_mul(0x9, state[0][j]) ^
                 gf4_mul(0xE, state[1][j]) ^
                 gf4_mul(0xB, state[2][j]) ^
                 gf4_mul(0xD, state[3][j]);

        tmp[2] = gf4_mul(0xD, state[0][j]) ^
                 gf4_mul(0x9, state[1][j]) ^
                 gf4_mul(0xE, state[2][j]) ^
                 gf4_mul(0xB, state[3][j]);

        tmp[3] = gf4_mul(0xB, state[0][j]) ^
                 gf4_mul(0xD, state[1][j]) ^
                 gf4_mul(0x9, state[2][j]) ^
                 gf4_mul(0xE, state[3][j]);

        for (int i = 0; i < R; i++)
            state[i][j] = tmp[i];
    }
}

void AddRoundKey(nibble state[R][C], nibble key[R][C]) {

    for (int i = 0; i < R; i++)
        for (int j = 0; j < C; j++)
            state[i][j] ^= key[i][j];
}

// ============================================================
// KEY SCHEDULE
// ============================================================

void RotWord(nibble col[R]) {

    nibble temp = col[0];

    for (int i = 0; i < R-1; i++)
        col[i] = col[i+1];

    col[R-1] = temp;
}

void SubWord(nibble col[R]) {

    for (int i = 0; i < R; i++)
        col[i] = sbox[col[i]];
}

nibble rcon[ROUNDS] = {
    0x1,0x2,0x4,0x8,0x3,
    0x6,0xC,0xB,0x5,0xA
};

void KeyExpansion(nibble key[R][C], nibble roundKeys[ROUNDS+1][R][C]) {

    for (int i = 0; i < R; i++)
        for (int j = 0; j < C; j++)
            roundKeys[0][i][j] = key[i][j];

    for (int r = 1; r <= ROUNDS; r++) {

        nibble temp[R];

        for (int i = 0; i < R; i++)
            temp[i] = roundKeys[r-1][i][C-1];

        RotWord(temp);
        SubWord(temp);
        temp[0] ^= rcon[r-1];

        for (int i = 0; i < R; i++)
            roundKeys[r][i][0] = roundKeys[r-1][i][0] ^ temp[i];

        for (int j = 1; j < C; j++) {

            for (int i = 0; i < R; i++) {

                roundKeys[r][i][j] = roundKeys[r-1][i][j] ^ roundKeys[r][i][j-1];
            }
        }
    }
}

// ============================================================
// ZIP-AES
// ============================================================

void zip_aes(nibble input[R][C],
             nibble output[R][C],
             nibble roundKeys[ROUNDS+1][R][C],
             int Rf,
             int Rb) {

    nibble F[R][C];
    nibble B[R][C];

    copy_state(F, input);
    copy_state(B, input);

    // =================================
    // Forward branch
    // =================================

    for (int r = 0; r < Rf; r++) {
        AddRoundKey(F, roundKeys[r]);
        SubBytes(F);
        ShiftRows(F);
        MixColumns(F);
    }

    AddRoundKey(F, roundKeys[Rf]);

    // =================================
    // Backward branch
    // =================================

    for (int r = 1; r <= Rb; r++) {

        AddRoundKey(B, roundKeys[Rf + r]);
        InvMixColumns(B);
        InvShiftRows(B);
        InvSubBytes(B);
    }

    // =================================
    // XOR output
    // =================================

    for (int i = 0; i < R; i++) {
        for (int j = 0; j < C; j++) {
            output[i][j] = F[i][j] ^ B[i][j];
        }
    }
}



// ============================================================
// DDT STORAGE
// ============================================================

nibble table[16][16][16];
int count_table[16][16];

void build_ddt_table() {

    memset(count_table,0,sizeof(count_table));

    for(int dx = 0; dx < 16; dx++) {
        for(int x = 0; x < 16; x++) {

            int dy = sbox[x] ^ sbox[x^dx];
            int pos = count_table[dx][dy];
            
            table[dx][dy][pos]  = x;
            
            count_table[dx][dy]++;
        }
    }
}


void print_ddt(char *filename, nibble table[16][16][16], int count_table[16][16]) {

    FILE *fp = fopen(filename, "w");
    
    for(int i = 0; i < 16; i++) {
    
        for(int j = 0; j < 16; j++) {
        
            fprintf(fp,"(%X,%X):\t", i, j);
            
            for(int c = 0; c < count_table[i][j]; c++) {
            
                fprintf(fp, "%X ", table[i][j][c]);   
            }
            fprintf(fp,"\n");
        }    
        fprintf(fp,"\n");
    }
    fclose(fp);
}

