// serial_count_simple.c
// Compile: gcc -O0 -std=c11 serial_count_simple.c -o serial_count_simple.exe
// Run: ./serial_count_simple.exe [file.fasta] [k]

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <time.h>

#define MAX_LINE 8192

// قراءة ملف FASTA وإزالة الأسطر التعريفية والمسافات
char *read_fasta_strip(const char *path, size_t *out_len) {
    FILE *f = fopen(path, "r");
    if (!f) { perror("fopen"); return NULL; }

    size_t cap = 1 << 20;
    char *buf = malloc(cap);
    if (!buf) { perror("malloc"); fclose(f); return NULL; }

    size_t len = 0;
    char line[MAX_LINE];

    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '>') continue;
        for (char *p = line; *p; ++p) {
            if (isspace((unsigned char)*p)) continue;
            if (len + 1 >= cap) {
                cap <<= 1;
                buf = realloc(buf, cap);
                if (!buf) { perror("realloc"); fclose(f); return NULL; }
            }
            buf[len++] = toupper((unsigned char)*p);
        }
    }
    fclose(f);
    buf[len] = '\0';
    *out_len = len;
    return buf;
}

// هيكل لتخزين k-mer وعدد مرات الظهور
typedef struct {
    char *mer;
    unsigned long long count;
} kmer_entry;

int main(int argc, char **argv) {
    const char *path = (argc > 1) ? argv[1] : "C:/Users/rimas alharbi/OneDrive/Parallel Project/noura/chr1.fasta";
    int k = (argc > 2) ? atoi(argv[2]) : 3;

    if (k <= 0) { fprintf(stderr, "k must be > 0\n"); return 1; }

    printf("===== Simple Serial DNA k-mer Count =====\n");
    printf("File: %s\nk = %d\n\n", path, k);

    size_t seq_len;
    char *seq = read_fasta_strip(path, &seq_len);
    if (!seq) { fprintf(stderr, "Error reading sequence\n"); return 1; }

    clock_t start = clock();

    unsigned long long countA=0, countC=0, countG=0, countT=0, countOther=0;
    for (size_t i = 0; i < seq_len; i++) {
        switch (seq[i]) {
            case 'A': countA++; break;
            case 'C': countC++; break;
            case 'G': countG++; break;
            case 'T': countT++; break;
            default: countOther++; break;
        }
    }

    // مصفوفة k-mers المتكررة (بدون هاش)
    size_t cap = 1000, used = 0;
    kmer_entry *table = malloc(cap * sizeof(kmer_entry));

    for (size_t i = 0; i + k <= seq_len; i++) {
        // تخطي النوافذ التي تحتوي أحرف غريبة
        int valid = 1;
        for (int j = 0; j < k; j++) {
            char c = seq[i + j];
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T') { valid = 0; break; }
        }
        if (!valid) continue;

        // إنشاء سلسلة k-mer جديدة
        char tmp[32];
        strncpy(tmp, seq + i, k);
        tmp[k] = '\0';

        // البحث في الجدول (بشكل تسلسلي)
        size_t found = 0;
        for (size_t j = 0; j < used; j++) {
            if (strcmp(table[j].mer, tmp) == 0) {
                table[j].count++;
                found = 1;
                break;
            }
        }

        if (!found) {
            if (used >= cap) {
                cap *= 2;
                table = realloc(table, cap * sizeof(kmer_entry));
            }
            table[used].mer = strdup(tmp);
            table[used].count = 1;
            used++;
        }
    }

    // استخراج أعلى 20 k-mers (بترتيب عدّ تنازلي)
    int topN = 20;
    for (size_t i = 0; i < used; i++) {
        for (size_t j = i + 1; j < used; j++) {
            if (table[j].count > table[i].count) {
                kmer_entry tmp = table[i];
                table[i] = table[j];
                table[j] = tmp;
            }
        }
    }

    clock_t end = clock();
    double elapsed = (double)(end - start) / CLOCKS_PER_SEC;

    printf("Sequence length: %zu\n", seq_len);
    printf("A:%llu  C:%llu  G:%llu  T:%llu  Other:%llu\n\n",
           countA, countC, countG, countT, countOther);

    printf("Top %d k-mers:\n", topN);
    for (int i = 0; i < topN && i < (int)used; i++) {
        printf("%2d) %s : %llu\n", i + 1, table[i].mer, table[i].count);
    }

    printf("\nTotal runtime: %.3f seconds\n", elapsed);

    for (size_t i = 0; i < used; i++) free(table[i].mer);
    free(table);
    free(seq);
    return 0;
}
