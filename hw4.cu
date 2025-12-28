#include <iostream>
#include <fstream>
#include <string>
#include <cstdio>
#include <cstring>
#include <cassert>
#include "sha256.h"

#define BLOCK_DIM 256
#define GRID_DIM 16384
#define NONCES_PER_THREAD 1024

//=============================================================================
// OPTIMIZED GPU SHA-256 CONSTANTS & MACROS
//=============================================================================
__constant__ uint32_t K[64] = {
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2
};

#define ROR(x, n) (__funnelshift_r((x), (x), (n)))
#define Ch(x, y, z) ((z) ^ ((x) & ((y) ^ (z))))
#define Maj(x, y, z) (((x) & (y)) | ((z) & ((x) | (y))))
#define Sigma0(x) (ROR(x, 2) ^ ROR(x, 13) ^ ROR(x, 22))
#define Sigma1(x) (ROR(x, 6) ^ ROR(x, 11) ^ ROR(x, 25))
#define Sigma0_msg(x) (ROR(x, 7) ^ ROR(x, 18) ^ ((x) >> 3))
#define Sigma1_msg(x) (ROR(x, 17) ^ ROR(x, 19) ^ ((x) >> 10))

#define ROUND(a,b,c,d,e,f,g,h, w_val, k_val) \
    { \
        uint32_t t1 = h + Sigma1(e) + Ch(e, f, g) + k_val + w_val; \
        uint32_t t2 = Sigma0(a) + Maj(a, b, c); \
        d += t1; \
        h = t1 + t2; \
    }

#define BSWAP(x) (__byte_perm(x, 0, 0x0123))

typedef struct _block
{
    unsigned int version;
    unsigned char prevhash[32];
    unsigned char merkle_root[32];
    unsigned int ntime;
    unsigned int nbits;
    unsigned int nonce;
} HashBlock;

//=============================================================================
// HOST UTILS
//=============================================================================
unsigned char decode(unsigned char c) {
    switch(c) {
        case 'a': return 0x0a; case 'b': return 0x0b; case 'c': return 0x0c;
        case 'd': return 0x0d; case 'e': return 0x0e; case 'f': return 0x0f;
        case '0' ... '9': return c-'0';
    }
    return 0;
}

void convert_string_to_little_endian_bytes(unsigned char* out, char *in, size_t string_len) {
    size_t s = 0;
    size_t b = string_len/2-1;
    for(s, b; s < string_len; s+=2, --b) {
        out[b] = (unsigned char)(decode(in[s])<<4) + decode(in[s+1]);
    }
}

void print_hex(unsigned char* hex, size_t len) {
    for(int i=0;i<len;++i) printf("%02x", hex[i]);
}

void print_hex_inverse(unsigned char* hex, size_t len) {
    for(int i=len-1;i>=0;--i) printf("%02x", hex[i]);
}

void getline(char *str, size_t len, FILE *fp) {
    int i=0;
    while( i<len && (str[i] = fgetc(fp)) != EOF && str[i++] != '\n');
    str[len-1] = '\0';
}

void double_sha256(SHA256 *sha256_ctx, unsigned char *bytes, size_t len) {
    SHA256 tmp;
    sha256(&tmp, (BYTE*)bytes, len);
    sha256(sha256_ctx, (BYTE*)&tmp, sizeof(tmp));
}

void calc_merkle_root(unsigned char *root, int count, char **branch) {
    size_t total_count = count;
    unsigned char *raw_list = new unsigned char[(total_count+1)*32];
    unsigned char **list = new unsigned char*[total_count+1];
    for(int i=0;i<total_count; ++i) {
        list[i] = raw_list + i * 32;
        convert_string_to_little_endian_bytes(list[i], branch[i], 64);
    }
    list[total_count] = raw_list + total_count*32;
    while(total_count > 1) {
        int i, j;
        if(total_count % 2 == 1) memcpy(list[total_count], list[total_count-1], 32);
        for(i=0, j=0;i<total_count;i+=2, ++j) double_sha256((SHA256*)list[j], list[i], 64);
        total_count = j;
    }
    memcpy(root, list[0], 32);
    delete[] raw_list; delete[] list;
}

//=============================================================================
// OPTIMIZED MINING KERNEL
//=============================================================================

// Compares the device hash (Big Endian words h1) against target (Little Endian bytes).
// Loops from MSB (index 31) down to LSB (index 0) of the Little Endian value.
__device__ int dev_cmp(uint32_t* h1, const unsigned char *target) {
    #pragma unroll
    for (int i = 31; i >= 0; --i) {
        // Map byte index 'i' (0..31) to the corresponding byte in standard BE stream.
        // i=31 corresponds to the LAST byte of the stream (LSB of h1[7]).
        int word = i / 4;
        int shift = (3 - (i % 4)) * 8;
        unsigned char byte = (h1[word] >> shift) & 0xFF;
        
        if (byte < target[i]) return -1;
        if (byte > target[i]) return 1;
    }
    return 0;
}

__global__ void miner_kernel(
    SHA256 midstate,
    uint32_t merkle_tail,
    uint32_t ntime,
    uint32_t nbits,
    unsigned char *target,
    int *d_found,
    unsigned int *d_nonce,
    unsigned char* d_hash
)
{
    unsigned int tid = blockIdx.x * blockDim.x + threadIdx.x;
    unsigned int nonce = tid * NONCES_PER_THREAD;

    // Load midstate
    uint32_t state[8];
    state[0] = midstate.h[0]; state[1] = midstate.h[1]; state[2] = midstate.h[2]; state[3] = midstate.h[3];
    state[4] = midstate.h[4]; state[5] = midstate.h[5]; state[6] = midstate.h[6]; state[7] = midstate.h[7];

    // Pre-load immutable W-array for chunk 2
    uint32_t w_base[16];
    w_base[0] = BSWAP(merkle_tail);
    w_base[1] = BSWAP(ntime);
    w_base[2] = BSWAP(nbits);
    // w_base[3] is nonce
    w_base[4] = 0x80000000;
    #pragma unroll
    for(int i=5; i<15; ++i) w_base[i] = 0;
    w_base[15] = 0x00000280;

    for (int n_idx = 0; n_idx < NONCES_PER_THREAD; ++n_idx) {
        if ((n_idx & 0xFF) == 0 && *d_found) return;

        uint32_t w[16];
        #pragma unroll
        for(int i=0; i<16; ++i) w[i] = w_base[i];
        w[3] = BSWAP(nonce);

        // HASH 1
        uint32_t a = state[0], b = state[1], c = state[2], d = state[3];
        uint32_t e = state[4], f = state[5], g = state[6], h = state[7];
        #pragma unroll
        for (int i = 0; i < 64; i++) {
            if (i >= 16) w[i&15] = Sigma1_msg(w[(i-2)&15]) + w[(i-7)&15] + Sigma0_msg(w[(i-15)&15]) + w[(i-16)&15];
            ROUND(a, b, c, d, e, f, g, h, w[i&15], K[i]);
            uint32_t temp = h; h = g; g = f; f = e; e = d; d = c; c = b; b = a; a = temp;
        }
        uint32_t h1[8];
        h1[0] = state[0] + a; h1[1] = state[1] + b; h1[2] = state[2] + c; h1[3] = state[3] + d;
        h1[4] = state[4] + e; h1[5] = state[5] + f; h1[6] = state[6] + g; h1[7] = state[7] + h;

        // HASH 2
        a=0x6a09e667; b=0xbb67ae85; c=0x3c6ef372; d=0xa54ff53a;
        e=0x510e527f; f=0x9b05688c; g=0x1f83d9ab; h=0x5be0cd19;
        #pragma unroll
        for(int i=0; i<8; ++i) w[i] = h1[i];
        w[8] = 0x80000000;
        #pragma unroll
        for(int i=9; i<15; ++i) w[i] = 0;
        w[15] = 0x00000100;
        #pragma unroll
        for (int i = 0; i < 64; i++) {
            if (i >= 16) w[i&15] = Sigma1_msg(w[(i-2)&15]) + w[(i-7)&15] + Sigma0_msg(w[(i-15)&15]) + w[(i-16)&15];
            ROUND(a, b, c, d, e, f, g, h, w[i&15], K[i]);
            uint32_t temp = h; h = g; g = f; f = e; e = d; d = c; c = b; b = a; a = temp;
        }
        h1[0] = 0x6a09e667 + a; h1[1] = 0xbb67ae85 + b; h1[2] = 0x3c6ef372 + c; h1[3] = 0xa54ff53a + d;
        h1[4] = 0x510e527f + e; h1[5] = 0x9b05688c + f; h1[6] = 0x1f83d9ab + g; h1[7] = 0x5be0cd19 + h;

        if (dev_cmp(h1, target) < 0) {
            if (!atomicExch(d_found, 1)) {
                *d_nonce = nonce;
                #pragma unroll
                for(int i=0; i<8; ++i) ((uint32_t*)d_hash)[i] = BSWAP(h1[i]);
            }
            return;
        }
        nonce++;
    }
}

void solve(FILE *fin, FILE *fout)
{
    char version[9], prevhash[65], ntime[9], nbits[9];
    int tx;
    getline(version, 9, fin);
    getline(prevhash, 65, fin);
    getline(ntime, 9, fin);
    getline(nbits, 9, fin);
    fscanf(fin, "%d\n", &tx);
    printf("start hashing");

    char *raw_merkle_branch = new char [tx * 65];
    char **merkle_branch = new char *[tx];
    for(int i=0;i<tx;++i) {
        merkle_branch[i] = raw_merkle_branch + i * 65;
        getline(merkle_branch[i], 65, fin);
        merkle_branch[i][64] = '\0';
    }

    unsigned char merkle_root[32];
    calc_merkle_root(merkle_root, tx, merkle_branch);

    printf("merkle root(little): "); print_hex(merkle_root, 32); printf("\n");
    printf("merkle root(big):    "); print_hex_inverse(merkle_root, 32); printf("\n");

    HashBlock block;
    convert_string_to_little_endian_bytes((unsigned char *)&block.version, version, 8);
    convert_string_to_little_endian_bytes(block.prevhash, prevhash, 64);
    memcpy(block.merkle_root, merkle_root, 32);
    convert_string_to_little_endian_bytes((unsigned char *)&block.nbits, nbits, 8);
    convert_string_to_little_endian_bytes((unsigned char *)&block.ntime, ntime, 8);
    block.nonce = 0;

    SHA256 midstate;
    sha256_init(&midstate);
    sha256_transform(&midstate, (unsigned char*)&block);

    unsigned int exp = block.nbits >> 24;
    unsigned int mant = block.nbits & 0xffffff;
    unsigned char target_hex[32] = {};
    unsigned int shift = 8 * (exp - 3);
    unsigned int sb = shift / 8;
    unsigned int rb = shift % 8;
    target_hex[sb] = (mant << rb);
    target_hex[sb + 1] = (mant >> (8-rb));
    target_hex[sb + 2] = (mant >> (16-rb));
    target_hex[sb + 3] = (mant >> (24-rb));

    printf("Target value (big): "); print_hex_inverse(target_hex, 32); printf("\n");

    unsigned char *d_target, *d_hash;
    int *d_found, h_found = 0;
    unsigned int *d_nonce, h_nonce = 0;

    cudaMalloc(&d_target, 32); cudaMalloc(&d_hash, 32);
    cudaMalloc(&d_found, sizeof(int)); cudaMalloc(&d_nonce, sizeof(unsigned int));

    cudaMemcpy(d_target, target_hex, 32, cudaMemcpyHostToDevice);
    cudaMemcpy(d_found, &h_found, sizeof(int), cudaMemcpyHostToDevice);
    cudaMemset(d_hash, 0, 32);

    uint32_t h_merkle_tail;
    memcpy(&h_merkle_tail, &block.merkle_root[28], 4);

    miner_kernel<<<GRID_DIM, BLOCK_DIM>>>(midstate, h_merkle_tail, block.ntime, block.nbits, d_target, d_found, d_nonce, d_hash);
    cudaDeviceSynchronize();

    cudaMemcpy(&h_found, d_found, sizeof(int), cudaMemcpyDeviceToHost);

    if(h_found){
        unsigned char h_res_hash[32];
        cudaMemcpy(&h_nonce, d_nonce, sizeof(unsigned int), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_res_hash, d_hash, 32, cudaMemcpyDeviceToHost);
        printf("hash(little): "); print_hex(h_res_hash, 32); printf("\n");
        printf("hash(big):    "); print_hex_inverse(h_res_hash, 32); printf("\n\n");
        for(int i=0;i<4;++i) fprintf(fout, "%02x", ((unsigned char*)&h_nonce)[i]);
        fprintf(fout, "\n");
    } else {
        printf("No solution found in checked range.\n");
    }

    cudaFree(d_target); cudaFree(d_hash); cudaFree(d_found); cudaFree(d_nonce);
    delete[] merkle_branch; delete[] raw_merkle_branch;
}

int main(int argc, char **argv)
{
    setbuf(stdout, NULL); setbuf(stderr, NULL);
    if (argc != 3) { fprintf(stderr, "usage: cuda_miner <in> <out>\n"); return 1; }
    FILE *fin = fopen(argv[1], "r");
    FILE *fout = fopen(argv[2], "w");
    int totalblock;
    fscanf(fin, "%d\n", &totalblock);
    fprintf(fout, "%d\n", totalblock);
    for(int i=0;i<totalblock;++i) solve(fin, fout);
    fclose(fin); fclose(fout);
    return 0;
}