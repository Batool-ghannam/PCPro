#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <omp.h>

#define MAX_LEN 1000000000

int base_code(char c) {
    switch (c) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default:  return 4; // أي حرف غير A,C,G,T
    }
}

int cmp_counts(const void *a, const void *b) {
    long long diff = ((long long *)b)[1] - ((long long *)a)[1];
    return (diff > 0) - (diff < 0);
}

int main(int argc, char *argv[]) {

    if (argc < 4) {
        fprintf(stderr, "Usage: %s <filename> <k> <num_threads>\n", argv[0]);
        return 1;
    }

    char *filename = argv[1];
    int k = atoi(argv[2]);
    int num_threads = atoi(argv[3]);

    // حد معقول لـ k عشان حجم المصفوفة 4^k
    if (k <= 0 || k > 12) {
        fprintf(stderr, "Error: k must be between 1 and 12\n");
        return 1;
    }

    FILE *fp = fopen(filename, "r");
    if (!fp) {
        fprintf(stderr, "Error: cannot open file %s\n", filename);
        return 1;
    }

    char *seq = (char *)malloc(MAX_LEN + 1);
    if (!seq) {
        fprintf(stderr, "Error: cannot allocate memory for sequence\n");
        fclose(fp);
        return 1;
    }

    size_t seq_len = 0;
    char line[1000000];

    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '>') continue;           // تجاهل الـ header
        for (int i = 0; line[i]; i++) {
            if (!isspace((unsigned char)line[i])) {
                seq[seq_len++] = (char)toupper((unsigned char)line[i]);
                if (seq_len >= MAX_LEN) {
                    fprintf(stderr, "Error: sequence too long (>%d)\n", MAX_LEN);
                    fclose(fp);
                    free(seq);
                    return 1;
                }
            }
        }
    }
    fclose(fp);

    printf("\nSequence length = %zu\n", seq_len);

    // لو السلسلة أقصر من k ما في أي k-mer
    if (seq_len < (size_t)k) {
        printf("Sequence shorter than k, no k-mers.\n");
        free(seq);
        return 0;
    }

    long long table_size = 1LL << (2 * k); // 4^k
    long long *count = (long long *)calloc(table_size, sizeof(long long));
    if (!count) {
        fprintf(stderr, "Error: cannot allocate memory for count table\n");
        free(seq);
        return 1;
    }

    long long A = 0, C = 0, G = 0, T = 0, O = 0;

    double start = omp_get_wtime();

    // عدّ القواعد A/C/G/T/Other مع schedule(runtime)
    #pragma omp parallel for num_threads(num_threads) schedule(runtime) reduction(+:A,C,G,T,O)
    for (long long i = 0; i < (long long)seq_len; i++) {
        int code = base_code(seq[i]);
        if      (code == 0) A++;
        else if (code == 1) C++;
        else if (code == 2) G++;
        else if (code == 3) T++;
        else O++;
    }

    // حساب k-mers (مع تجاهل أي k-mer يحتوي حرف غير A,C,G,T)
    #pragma omp parallel for num_threads(num_threads) schedule(runtime)
    for (long long i = 0; i <= (long long)seq_len - k; i++) {
        int code = 0;
        int valid = 1; // نفترض الكلمة صالحة

        for (int j = 0; j < k; j++) {
            int b = base_code(seq[i + j]);
            if (b < 0 || b > 3) { // حرف غريب
                valid = 0;
                break;
            }
            code = (code << 2) | b; // بدون &3
        }

        if (valid) {
            #pragma omp atomic
            count[code]++;
        }
    }

    double end = omp_get_wtime();

    printf("\nA = %lld  C = %lld  G = %lld  T = %lld  Other = %lld\n", A, C, G, T, O);
    printf("Elapsed Time = %.5f seconds\n\n", end - start);

    // استخراج أفضل 20 k-mer
    long long top[20][2] = {0}; // [][0]=الكود, [][1]=العدد

    for (long long i = 0; i < table_size; i++) {
        long long freq = count[i];
        if (freq == 0) continue;

        for (int j = 19; j >= 0; j--) {
            if (freq > top[j][1]) {
                if (j < 19) {
                    top[j + 1][0] = top[j][0];
                    top[j + 1][1] = top[j][1];
                }
                top[j][0] = i;
                top[j][1] = freq;
            }
        }
    }

    printf("Top 20 k-mers:\n");
    for (int t = 0; t < 20; t++) {
        long long code_val = top[t][0];
        long long freq = top[t][1];
        if (freq == 0) break;

        printf("%2d) ", t + 1);
        for (int j = k - 1; j >= 0; j--) {
            int b = (int)((code_val >> (2 * j)) & 3);
            char c = "ACGT"[b];
            printf("%c", c);
        }
        printf(" = %lld\n", freq);
    }

    free(seq);
    free(count);
    return 0;
}
