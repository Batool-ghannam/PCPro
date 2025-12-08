# DNA Sequence Analysis — Pattern & K-mer Counting

## 👥 Team Members
- Albatool Ghannam — ID: 444006718  
- Noura Aljasser — ID: 444005293  
- Rimas Alharbi — ID: 444003863  
- Raina Alqarni — ID: 444003597  

**Instructor:** Dr. Arwa Alsubhi  
**Course:** CS4612 – Parallel & Distributed Computing  
**Semester:** 1st Semester 2025–2026, Umm Al-Qura University

---

## 📌 Project Overview
This project focuses on analyzing large-scale DNA sequences to count:
- The occurrences of nucleotides (A, C, G, T)
- The most frequent **k-mers** (patterns of length *k*, e.g., k=3)

This problem is essential in:
- Bioinformatics  
- Genome research  
- Pattern recognition  
- Genetic analysis  

The project implements **three versions** of the analysis:
1. **Serial implementation**
2. **OpenMP implementation (Static, Dynamic, Guided schedules)**
3. **MPI implementation (Blocking & Non-Blocking)**

The goal is to compare execution time, speedup, efficiency, and throughput across different parallelization strategies.

---

## 🧪 Hardware & Software Specifications
- **CPU:** Intel 64-bit @ 1.7 GHz  
- **Cores:** 10 physical / 12 logical  
- **RAM:** 16 GB  
- **OS:** Windows 11 Home 64-bit  
- **Compiler:**  
  - GCC/MinGW-w64 for OpenMP  
  - MS-MPI (mpicc) for MPI  

---

## 🧬 Dataset
- **Name:** Human Genome – Chromosome 1  
- **Source:** NCBI Genome  
- **Size:** ~248 MB (FASTA format)  
- **Link:** https://www.ncbi.nlm.nih.gov/datasets/taxonomy/9606/  
- **License:** Public domain (educational & research use)

---

## 🏗 System Design
The system processes DNA sequences using three computational models:

### ✔ Serial  
A single-threaded baseline implementation.

### ✔ OpenMP  
Parallelizes DNA sequence across multiple threads using local counters.  
Scheduling approaches tested:
- Static
- Dynamic
- Guided

**Guided** achieved the best overall performance.

### ✔ MPI  
Splits data across processes and merges results using reduction.

Two models evaluated:
- **Blocking MPI**  
- **Non-Blocking MPI** (best performance)

Non-blocking reduces waiting time by overlapping communication and computation.

---

## 📊 Performance Summary

### 🔹 Serial Runtime
- Average runtime: **~39.6 sec** (full dataset)

### 🔹 OpenMP Performance
Tested with:
- Static
- Dynamic
- Guided scheduling  
Across threads: **8, 10, 12, 14, 16**

**Guided scheduling achieved the fastest runtimes**  
(~1.81 – 1.88 seconds)

### 🔹 MPI Performance (62M, 125M, 187M, Full 250M)
- Non-blocking MPI consistently outperformed blocking MPI  
- Fastest full-file runtime: **~2.226 sec**

### 🧠 Key Findings
- **Guided OpenMP** = Best for shared-memory parallelism  
- **Non-blocking MPI** = Best for distributed-memory parallelism  
- **Non-blocking MPI** provides the highest throughput & efficiency  
- Serial implementation shows massive speedup potential through parallelization  

---

## 🚀 How to Run the Project

### ✔ Serial
```
gcc serial_count_simple.c -o serial.exe
./serial.exe chr1.fasta 3
```

### ✔ OpenMP
```
gcc -fopenmp -O2 omp_count_final.c -o omp_count_final.exe
export OMP_SCHEDULE="static"
export OMP_SCHEDULE="static,1000"
export OMP_SCHEDULE="static,10000"
export OMP_SCHEDULE="static,50000"
./omp_count_final.exe chr1.fasta 3 8
./omp_count_final.exe chr1.fasta 3 10
./omp_count_final.exe chr1.fasta 3 12
./omp_count_final.exe chr1.fasta 3 14
./omp_count_final.exe chr1.fasta 3 16
-------------------------------------------
export OMP_SCHEDULE="Dynamic,1000"
export OMP_SCHEDULE="Dynamic,10000"
export OMP_SCHEDULE="Dynamic,50000"
./omp_count_final.exe chr1.fasta 3 8
./omp_count_final.exe chr1.fasta 3 10
./omp_count_final.exe chr1.fasta 3 12
./omp_count_final.exe chr1.fasta 3 14
./omp_count_final.exe chr1.fasta 3 16
-------------------------------------------
export OMP_SCHEDULE="Guided,1000"
export OMP_SCHEDULE="Guided,10000"
export OMP_SCHEDULE="Guided,50000"
./omp_count_final.exe chr1.fasta 3 8
./omp_count_final.exe chr1.fasta 3 10
./omp_count_final.exe chr1.fasta 3 12
./omp_count_final.exe chr1.fasta 3 14
./omp_count_final.exe chr1.fasta 3 16

```

### ✔ MPI Blocking
```
gcc mpi_kmer_count_block.c -I"/c/Program Files (x86)/Microsoft SDKs/MPI/Include" -L"/c/Program Files (x86)/Microsoft SDKs/MPI/Lib/x64" -lmsmpi -lws2_32 -o mpi_kmer_count_block.exe

"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 8 mpi_kmer_count_block.exe chr1.fasta 3 62000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 8 mpi_kmer_count_block.exe chr1.fasta 3 125000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 8 mpi_kmer_count_block.exe chr1.fasta 3 187000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 8 mpi_kmer_count_block.exe chr1.fasta 3 
----------------------------------------------------------------------------------------------------------
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 10 mpi_kmer_count_block.exe chr1.fasta 3 62000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 10 mpi_kmer_count_block.exe chr1.fasta 3 125000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 10 mpi_kmer_count_block.exe chr1.fasta 3 187000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 10 mpi_kmer_count_block.exe chr1.fasta 3 
----------------------------------------------------------------------------------------------------------
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 12 mpi_kmer_count_block.exe chr1.fasta 3 62000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 12 mpi_kmer_count_block.exe chr1.fasta 3 125000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 12 mpi_kmer_count_block.exe chr1.fasta 3 187000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 12 mpi_kmer_count_block.exe chr1.fasta 3 
----------------------------------------------------------------------------------------------------------
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 14 mpi_kmer_count_block.exe chr1.fasta 3 62000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 14 mpi_kmer_count_block.exe chr1.fasta 3 125000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 14 mpi_kmer_count_block.exe chr1.fasta 3 187000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 14 mpi_kmer_count_block.exe chr1.fasta 3 
----------------------------------------------------------------------------------------------------------
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 16 mpi_kmer_count_block.exe chr1.fasta 3 62000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 16 mpi_kmer_count_block.exe chr1.fasta 3 125000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 16 mpi_kmer_count_block.exe chr1.fasta 3 187000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 16 mpi_kmer_count_block.exe chr1.fasta 3 

```

### ✔ MPI Non-Blocking
```
gcc mpi_kmer_count_nonblock.c -I"/c/Program Files (x86)/Microsoft SDKs/MPI/Include" -L"/c/Program Files (x86)/Microsoft SDKs/MPI/Lib/x64" -lmsmpi -lws2_32 -o mpi_kmer_count_nonblock.exe

"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 8 mpi_kmer_count_nonblock.exe chr1.fasta 3 62000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 8 mpi_kmer_count_nonblock.exe chr1.fasta 3 125000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 8 mpi_kmer_count_nonblock.exe chr1.fasta 3 187000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 8 mpi_kmer_count_nonblock.exe chr1.fasta 3 
----------------------------------------------------------------------------------------------------------
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 10 mpi_kmer_count_nonblock.exe chr1.fasta 3 62000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 10 mpi_kmer_count_nonblock.exe chr1.fasta 3 125000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 10 mpi_kmer_count_nonblock.exe chr1.fasta 3 187000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 10 mpi_kmer_count_nonblock.exe chr1.fasta 3 
----------------------------------------------------------------------------------------------------------
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 12 mpi_kmer_count_nonblock.exe chr1.fasta 3 62000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 12 mpi_kmer_count_nonblock.exe chr1.fasta 3 125000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 12 mpi_kmer_count_nonblock.exe chr1.fasta 3 187000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 12 mpi_kmer_count_nonblock.exe chr1.fasta 3 
----------------------------------------------------------------------------------------------------------
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 14 mpi_kmer_count_nonblock.exe chr1.fasta 3 62000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 14 mpi_kmer_count_nonblock.exe chr1.fasta 3 125000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 14 mpi_kmer_count_nonblock.exe chr1.fasta 3 187000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 14 mpi_kmer_count_nonblock.exe chr1.fasta 3 
----------------------------------------------------------------------------------------------------------
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 16 mpi_kmer_count_nonblock.exe chr1.fasta 3 62000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 16 mpi_kmer_count_nonblock.exe chr1.fasta 3 125000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 16 mpi_kmer_count_nonblock.exe chr1.fasta 3 187000000
"/c/Program Files/Microsoft MPI/Bin/mpiexec.exe" -n 16 mpi_kmer_count_nonblock.exe chr1.fasta 3 

```
---

## ⚙️ Configuration Options
Add here how you adjusted:
- Number of threads: 8,10,12,14,16
- MPI processes: 8,10,12,14,16
- Chunk size: 62M,125M,187M 
- Scheduling type: Static,Dynamic,Guided
- Dataset selection: Text: Human Genome – Chromosome 1 
---

## 📈 Results & Analysis
Summaries from the report:
- Guided scheduling outperforms Static and Dynamic
- Non-blocking MPI scales best with large data sizes
- Throughput and efficiency increase with dataset size
- Blocking MPI suffers from wait times during communication
---

## 📄 Conclusion
Parallelization significantly improves DNA sequence analysis performance.

- OpenMP Guided scheduling offered the best CPU-based performance.
- Non-blocking MPI provided the fastest distributed performance.
- Both methods demonstrated excellent scalability and efficiency.
- Serial execution is useful only as a baseline for comparison.

---

## 🤝 Contributors
All team members listed above contributed to implementation, testing, and performance analysis.


