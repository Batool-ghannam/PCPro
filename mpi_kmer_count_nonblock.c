// mpi_kmer_count_nonblock.c — MPI non-blocking (Ibcast + Ireduce + Wait/Waitall)
// Compile:
//   mpicc -O3 -std=c11 mpi_kmer_count_nonblock.c -o mpi_kmer_count_nonblock.exe
//
// Run:
//   mpiexec -n <ranks> ./mpi_kmer_count_nonblock.exe file.fasta k [read_limit]

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <ctype.h>
#include <mpi.h>

#define MAX_LINE 8192

// حد القراءة (global)
static long long g_read_limit = -1;

static inline uint8_t base_code(char c) {
    switch (toupper((unsigned char)c)) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default:  return 0xFF;
    }
}

// قراءة FASTA مع احترام g_read_limit
static char* read_fasta_strip(const char* path, size_t* out_len) {
    FILE* f = fopen(path, "r");
    if (!f) { perror("fopen"); return NULL; }

    size_t cap = 1u << 20;
    char* buf = (char*)malloc(cap);
    if (!buf) { perror("malloc"); fclose(f); return NULL; }

    size_t len = 0;
    char line[MAX_LINE];

    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '>') continue;

        for (char* p = line; *p; ++p) {
            if (isspace((unsigned char)*p)) continue;

            if (g_read_limit >= 0 && (long long)len >= g_read_limit) break;

            if (len + 1 >= cap) {
                size_t nc = cap << 1;
                char* tmp = (char*)realloc(buf, nc);
                if (!tmp) { perror("realloc"); free(buf); fclose(f); return NULL; }
                buf = tmp; cap = nc;
            }
            buf[len++] = *p;
        }

        if (g_read_limit >= 0 && (long long)len >= g_read_limit) break;
    }

    fclose(f);

    if (len + 1 >= cap) {
        char* tmp = (char*)realloc(buf, len + 1);
        if (!tmp) { perror("realloc"); free(buf); return NULL; }
        buf = tmp;
    }
    buf[len] = '\0';
    *out_len = len;
    return buf;
}

typedef struct { uint64_t idx, cnt; } pair;

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank=0, ranks=1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);

    const char* fasta_path;
    int k;

    if (argc < 2) {
        fasta_path = "C:/Users/rimas alharbi/OneDrive/Parallel Project/noura/chr1.fasta";
        k = 3;
        if (rank==0) {
            printf("No args provided. Using defaults:\n%s\nk=%d ranks=%d (non-blocking)\n\n",
                   fasta_path, k, ranks);
        }
    } else {
        fasta_path = argv[1];
        k = (argc > 2) ? atoi(argv[2]) : 3;
        if (rank==0) {
            printf("File: %s\nk=%d ranks=%d (non-blocking)\n", fasta_path, k, ranks);
        }
    }

    if (k <= 0 || k > 12) {
        if (rank==0) fprintf(stderr, "k must be between 1 and 12\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // قراءة read_limit من argv[3] (اختياري)
    g_read_limit = -1;
    if (argc > 3) {
        g_read_limit = atoll(argv[3]);
        if (rank == 0) {
            if (g_read_limit > 0)
                printf("Read limit = %lld bases\n\n", g_read_limit);
            else {
                printf("Read limit disabled (full file)\n\n");
                g_read_limit = -1;
            }
        }
    } else if (rank == 0) {
        printf("Read limit not set → using full file\n\n");
    }

    double t0 = MPI_Wtime();

    size_t seq_len = 0;
    char* seq_full = NULL;

    if (rank == 0) {
        seq_full = read_fasta_strip(fasta_path, &seq_len);
        if (!seq_full) { fprintf(stderr, "Failed to read FASTA file\n"); MPI_Abort(MPI_COMM_WORLD, 1); }
    }

    // --- non-blocking broadcast of length ---
    unsigned long long len64 = (rank==0)? (unsigned long long)seq_len : 0ULL;
    MPI_Request req_len;
    MPI_Ibcast(&len64, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD, &req_len);
    MPI_Wait(&req_len, MPI_STATUS_IGNORE);
    seq_len = (size_t)len64;

    // --- non-blocking broadcast of sequence ---
    if (rank != 0) {
        seq_full = (char*)malloc(seq_len + 1);
        if (!seq_full) { fprintf(stderr, "malloc failed\n"); MPI_Abort(MPI_COMM_WORLD, 1); }
    }
    MPI_Request req_seq;
    MPI_Ibcast(seq_full, (int)seq_len, MPI_CHAR, 0, MPI_COMM_WORLD, &req_seq);
    MPI_Wait(&req_seq, MPI_STATUS_IGNORE);
    seq_full[seq_len] = '\0';

    // balanced partition with remainder
    size_t base = seq_len / (size_t)ranks;
    size_t rem  = seq_len % (size_t)ranks;
    size_t L = (size_t)rank * base + (size_t)((rank < (int)rem) ? rank : (int)rem);
    size_t len = base + (rank < (int)rem ? 1 : 0);
    size_t R = L + len;

    // overlap region for correct k-mer windows across boundaries
    size_t olL = (rank==0) ? 0 : (size_t)(k>1? k-1:0);
    size_t olR = (rank==ranks-1) ? 0 : (size_t)(k>1? k-1:0);
    size_t start = (L >= olL) ? (L - olL) : 0;
    size_t end   = ((R + olR) <= seq_len) ? (R + olR) : seq_len;

    // local base counts on [L, R)
    uint64_t cA=0,cC=0,cG=0,cT=0,cO=0;
    for (size_t i = L; i < R; ++i) {
        switch (toupper((unsigned char)seq_full[i])) {
            case 'A': cA++; break;
            case 'C': cC++; break;
            case 'G': cG++; break;
            case 'T': cT++; break;
            default:  cO++; break;
        }
    }

    // local k-mer table
    uint64_t table_size = 1ULL << (2 * k);
    uint64_t* local_table = (uint64_t*)calloc(table_size, sizeof(uint64_t));
    if (!local_table) { perror("calloc local_table"); MPI_Abort(MPI_COMM_WORLD, 1); }
    uint64_t mask = table_size - 1;
    uint64_t code = 0; int valid = 0;

    for (size_t i = start; i < end; ++i) {
        uint8_t b = base_code(seq_full[i]);
        if (b == 0xFF) { valid = 0; code = 0; continue; }
        code = ((code << 2) | b) & mask;
        valid++;
        if (valid >= k) {
            size_t win_start = i + 1 - (size_t)k;
            if (win_start >= L && win_start < R) local_table[code]++;
        }
    }

    // non-blocking reductions: counts + table
    uint64_t gA=0,gC=0,gG=0,gT=0,gO=0;
    MPI_Request req_counts[5];
    MPI_Ireduce(&cA,&gA,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_COMM_WORLD,&req_counts[0]);
    MPI_Ireduce(&cC,&gC,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_COMM_WORLD,&req_counts[1]);
    MPI_Ireduce(&cG,&gG,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_COMM_WORLD,&req_counts[2]);
    MPI_Ireduce(&cT,&gT,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_COMM_WORLD,&req_counts[3]);
    MPI_Ireduce(&cO,&gO,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_COMM_WORLD,&req_counts[4]);

    uint64_t* global_table = NULL;
    if (rank==0) {
        global_table = (uint64_t*)calloc(table_size, sizeof(uint64_t));
        if (!global_table) { perror("calloc global_table"); MPI_Abort(MPI_COMM_WORLD, 1); }
    }
    MPI_Request req_tbl;
    MPI_Ireduce(local_table, (rank==0?global_table:NULL),
                (int)table_size, MPI_UNSIGNED_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD, &req_tbl);

    MPI_Waitall(5, req_counts, MPI_STATUSES_IGNORE);
    MPI_Wait(&req_tbl, MPI_STATUS_IGNORE);

    double t1 = MPI_Wtime();

    if (rank == 0) {
        int topN = 20;
        pair* tops = (pair*)calloc(topN, sizeof(pair));
        for (uint64_t i = 0; i < table_size; ++i) {
            uint64_t cnt = global_table[i];
            if (!cnt) continue;
            for (int j = 0; j < topN; ++j) {
                if (cnt > tops[j].cnt) {
                    for (int t = topN - 1; t > j; --t) tops[t] = tops[t - 1];
                    tops[j].idx = i; tops[j].cnt = cnt; break;
                }
            }
        }

        char* kmer = (char*)malloc((size_t)k + 1); 
        kmer[k] = '\0';

        printf("===== MPI DNA k-mer Analysis (Non-Blocking) =====\n");
        printf("File: %s\n", fasta_path);
        printf("Sequence length: %zu\n", seq_len);
        printf("Ranks: %d\n", ranks);
        printf("A: %llu  C: %llu  G: %llu  T: %llu  Other: %llu\n",
               (unsigned long long)gA,(unsigned long long)gC,
               (unsigned long long)gG,(unsigned long long)gT,
               (unsigned long long)gO);

        printf("\nTop %d k-mers (k=%d):\n", topN, k);
        for (int i = 0; i < topN; ++i) {
            if (!tops[i].cnt) break;
            uint64_t tmp = tops[i].idx;
            for (int p = k - 1; p >= 0; --p) {
                uint8_t v = (uint8_t)(tmp & 0x3u); tmp >>= 2u;
                kmer[p] = (v==0?'A':(v==1?'C':(v==2?'G':'T')));
            }
            printf("%2d) %s : %llu\n", i + 1, kmer, (unsigned long long)tops[i].cnt);
        }

        printf("\nElapsed time (MPI_Wtime) = %.6f seconds\n", t1 - t0);

        free(kmer);
        free(tops);
        free(global_table);
    }

    free(local_table);
    free(seq_full);

    MPI_Finalize();
    return 0;
}
