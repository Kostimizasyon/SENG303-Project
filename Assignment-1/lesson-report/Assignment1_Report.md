# ANKARA YILDIRIM BEYAZIT UNIVERSITY
## Department of Software Engineering
### SENG303 — Design and Analysis of Algorithms (2026–2027 Fall Semester)
# Assignment I: Sorting Algorithms and Strassen's Matrix Multiplication

---

| Field | Information |
| :--- | :--- |
| **Group Name** | Tozaring |
| **Student** | Berat Kaplan (`24050911058`) |
| **Course** | SENG303 — Design and Analysis of Algorithms |

---

## 1. Executive Summary

This report presents the implementation, verification, and empirical performance evaluation of four fundamental divide-and-conquer and classical algorithms on real-world sparse matrices from the **SuiteSparse Matrix Collection**:

1. **Quick Sort** (classic Lomuto `partition`) and **Merge Sort** (classic two-subarray `merge`) applied independently to the dense first row of each matrix.
2. **Strassen's Matrix Multiplication** (with dense conversion, power-of-2 zero padding, and leaf cutoff `64`) and **Conventional Matrix Multiplication** ($O(n^3)$) computing $A \times A$.

All four algorithms were implemented from scratch in **C++17** (`g++ 16.2.1 -O2`) and benchmarked across **10 matrix sizes from $n = 64$ to $n = 1000$** using three unmodified SuiteSparse matrices (`HB/bcspwr03`, `HB/494_bus`, `HB/sherman1`) plus seven leading principal submatrices. Every configuration passed strict correctness verification (`10/10 PASS`).

**Key Findings:**
- **Sorting:** Classic Lomuto Quick Sort degraded to its theoretical **$O(n^2)$ worst case** (empirical log-log slope **`2.03`**) because $>96\%\text{–}99.7\%$ of sparse dense-row entries are duplicate zeros. By $n = 1000$, Quick Sort (`743.68 µs`) was **8.31× slower** than Merge Sort (`89.51 µs`, empirical slope **`1.10`** vs. theoretical $O(n \log n)$).
- **Matrix Multiplication:** Conventional multiplication scaled cubically (empirical slope **`2.96`** vs. theoretical `3.00`), while Strassen followed $O(n^{\log_2 7}) \approx O(n^{2.807})$ (empirical slope **`2.83`** overall for $n \ge 118$, **`2.86`** on near-power-of-2 recursive sizes). Strassen trailed Conventional on small/heavily padded sizes (`0.66×` on `HB/bcspwr03`, `0.91×` on `HB/494_bus`), then **overtook Conventional at $n = 512$ (`1.25×`) and `HB/sherman1` at $n = 1000$ (`1.29×`, `806.33 ms` vs. `1037.66 ms`)**.
- **Padding Sawtooth:** Zero-padding to $P = 2^{\lceil \log_2 n \rceil}$ caused Strassen to exhibit flat runtime plateaus inside each power-of-2 bucket—penalizing matrices just above a power of two ($n = 192, 384, 768$) and rewarding matrices near a power of two ($n = 494, 512, 1000$).

---

## 2. Selected Dataset

All matrices were obtained in Matrix Market (`.mtx`) coordinate format from the **SuiteSparse Matrix Collection** (formerly the University of Florida Sparse Matrix Collection, `https://sparse.tamu.edu`).

| Matrix Name | SuiteSparse ID | Domain / Problem | Dimensions ($n \times n$) | Stored Entries | Total NNZ (Mirrored) | Sparsity | Field / Symmetry | First-Row NNZ | Padded Size ($P$) |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`HB/bcspwr03`** | 15 | 118-bus IEEE power network (1981) | $118 \times 118$ | 297 | 476 | 96.58% | `pattern` (binary 0/1), `symmetric` | 2 (116 zeros) | $128 \times 128$ |
| **`HB/494_bus`** | 2 | 494-bus power system admittance (1985) | $494 \times 494$ | 1,080 | 1,666 | 99.32% | `real`, `symmetric`, SPD | 4 (490 zeros) | $512 \times 512$ |
| **`HB/sherman1`** | 242 | Black oil simulator, $10\times10\times10$ grid (1984) | $1000 \times 1000$ | 2,375 | 3,750 | 99.63% | `real`, `symmetric` | 3 (997 zeros) | $1024 \times 1024$ |

**Rationale for Adding a $1000 \times 1000$ Matrix:**
We initially selected smaller matrices (`HB/bcspwr03` at $118 \times 118$ and `HB/494_bus` at $494 \times 494$) to keep dense benchmark runtimes short and memory usage modest across repeated trials. However, our initial comparison revealed that Strassen's constant-factor overhead kept it behind Conventional multiplication at $n = 118$ (`0.47×`) and nearly tied at $n = 494$ (`0.93×`). To perform a meaningful asymptotic comparison and clearly observe the crossover where Strassen's $O(n^{2.807})$ complexity overtakes Conventional $O(n^3)$, we added `HB/sherman1` ($1000 \times 1000$), whose size lies just below a power of two ($P = 1024$) so zero-padding waste stays minimal.

**Notes on Matrix Market Conversion:**
- All three files use `symmetric` Matrix Market storage, storing only entries on and below the main diagonal $(r \ge c)$. When constructing the dense $n \times n$ matrix, every off-diagonal entry $(r, c)$ with $r \neq c$ is mirrored to $(c, r)$ so the full symmetric matrix is reconstructed accurately.
- `HB/bcspwr03` uses the `pattern` field format, where each coordinate pair $(r, c)$ represents an implicit value of `1.0`.
- For Task 7 (scaling across different matrix sizes), we combined these three full SuiteSparse matrices with seven leading principal $k \times k$ submatrices extracted from `HB/494_bus` ($k = 64, 128, 192, 256, 384$) and `HB/sherman1` ($k = 512, 768$), covering both exact powers of two and intermediate non-power-of-two sizes.

---

## 3. Implementation Details

All source files are organized cleanly under `lesson-code/` with a `Makefile` (`-std=c++17 -O2 -Wall -Wextra -Wpedantic`, zero compiler warnings):

- **`matrix_io.h` / `matrix_io.cpp`**: Parses `.mtx` files into a contiguous row-major `std::vector<double>` (`DenseMatrix`), handles `real`/`pattern` fields and `symmetric` mirroring, and provides `extract_first_row()` and `extract_submatrix()`.
- **`task2-3/sorting.h` / `sorting.cpp`**:
  - **Quick Sort (`quick_sort` + `partition`):** Classic recursive Quick Sort using standard Lomuto partitioning (`pivot = arr[high]`, scanning `j = low..high-1` and swapping elements `<= pivot` to the left partition). Recursion occurs directly inside `quick_sort(arr, low, high)`.
  - **Merge Sort (`merge_sort` + `merge`):** Classic top-down recursive Merge Sort splitting `[left, right]` at `mid = left + (right - left) / 2`, recursively sorting both halves, and merging them via `merge()` using temporary subarrays `L` and `R` (stable, guaranteed $\Theta(n \log n)$).
- **`task4-6/matmul.h` / `matmul.cpp`**:
  - **Strassen's Matrix Multiplication (`strassen` + `strassen_multiply`):**
    1. Computes the next power of two $P = 2^{\lceil \log_2 n \rceil}$ (`next_power_of_two`).
    2. Zero-pads the $n \times n$ dense input matrix into a $P \times P$ matrix (`pad_matrix`), preserving exact product semantics:
       $$\begin{pmatrix} A & 0 \\ 0 & 0 \end{pmatrix}\begin{pmatrix} A & 0 \\ 0 & 0 \end{pmatrix} = \begin{pmatrix} A^2 & 0 \\ 0 & 0 \end{pmatrix}$$
    3. Recursively partitions $A$ and $B$ into four $\frac{P}{2} \times \frac{P}{2}$ quadrants ($A_{11}, A_{12}, A_{21}, A_{22}$ and $B_{11}, B_{12}, B_{21}, B_{22}$), computes the 7 Strassen products ($M_1 \dots M_7$), and recombines $C_{11}, C_{12}, C_{21}, C_{22}$.
    4. Switches to dense base-case multiplication at leaf size $n \le 64$ (`cutoff = 64`) to eliminate the exponential recursion/allocation overhead of descending to $1 \times 1$ (e.g., $7^{10} \approx 2.8 \times 10^8$ leaves for $P = 1024$).
    5. Slices the top-left $n \times n$ submatrix back out (`unpad_matrix`).
  - **Conventional Matrix Multiplication (`conventional_multiply`):** Classic $O(n^3)$ triple-loop dense multiplication (`i-k-j` loop order for contiguous row-major memory access), operating directly on the unpadded $n \times n$ dense matrix without zero-skipping shortcuts so the dense complexity comparison against Strassen is completely fair.

---

## 4. Experimental Setup

### Computing Environment
Recorded directly in `lesson-results/system_info.txt`:
- **CPU:** Intel Core i5-14500HX (14 physical cores, 20 hardware threads; 544 KiB L1d, 20 MiB L2, 24 MiB shared L3 cache)
- **Memory:** 15 GiB RAM (4 GiB swap)
- **OS:** Arch Linux x86_64 (Linux kernel `7.2.11-arch1-1`)
- **Compiler & Flags:** `g++ (GCC) 16.2.1` with `-std=c++17 -O2 -Wall -Wextra -Wpedantic`
- **Visualization:** Python 3.14 + `matplotlib` (`task7-8/task8_9_plot.py`)

> **OS & Reproducibility Disclaimer:** All code and experimental benchmarks reported here were originally developed and executed on **Arch Linux (`x86_64`, `g++ 16.2.1`)**. Although the build system and C++ executables also support Windows and other platforms, re-running the benchmarks on a different operating system, compiler version, or hardware configuration may produce different execution times and speedup crossover points due to OS scheduling, memory allocation, and cache/frequency-scaling differences. All correctness verification checks remain identical across platforms.

### Timing & Repetition Methodology
- **Clock:** Monotonic high-resolution `std::chrono::steady_clock` (microseconds `µs` for sorting, milliseconds `ms` for matrix multiplication).
- **Isolation:** For sorting benchmarks, copying the original first row into a fresh working vector is performed *outside* the timed interval so only the sorting algorithm is measured.
- **Warm-up & Trials:** Every benchmark performs warm-up runs before timed measurement to stabilize CPU frequency scaling and caches.
  - **Task 3 (Standalone Sorting Comparison):** 50 warm-up runs + 1,000 timed trials per matrix.
  - **Task 5–6 (Standalone Multiplication Comparison):** 2–5 warm-up runs + 15 trials (`494_bus`) / 50 trials (`bcspwr03`).
  - **Task 7 (10-Size Suite):** Adaptive repetition counts (200–1,000 trials for sorting; 5–30 trials for matrix multiplication) reporting mean, median, and standard deviation.

---

## 5. Correctness Verification

Both verification criteria required by the assignment were tested automatically on every dataset and matrix size:

1. **Sorting Equivalence:** Quick Sort and Merge Sort were executed independently on identical copies of the original first row and checked for exact element-by-element equality (`qs_out == ms_out`) as well as exact agreement with C++'s `std::sort`.
   - **Result:** **`10 / 10 PASS`** (0 mismatches across all sizes from $n = 64$ to $n = 1000$).
   - Example sorted Row 0 of `HB/494_bus` ($n = 494$): `[-9.960159, -8.196721, -4.051864, 0.000000, ..., 0.000000, 2220.874000]`.
   - Example sorted Row 0 of `HB/bcspwr03` ($n = 118$): `[0.000000, ..., 0.000000, 1.000000, 1.000000]`.

2. **Matrix Multiplication Equivalence:** Strassen's output $C_{\text{strassen}}$ was compared against Conventional multiplication $C_{\text{conv}}$ using both maximum absolute entry error and relative Frobenius norm error:
   $$\text{Max Abs Error} = \max_{i,j} \left| C_{\text{strassen}}[i,j] - C_{\text{conv}}[i,j] \right|, \qquad \text{Rel. Frob. Error} = \frac{\| C_{\text{strassen}} - C_{\text{conv}} \|_F}{\| C_{\text{conv}} \|_F}$$
   - **Result:** **`10 / 10 PASS`** (threshold $< 10^{-9}$).
   - On binary `HB/bcspwr03`: exact `0.000e+00` error (integer arithmetic has zero rounding error; $\text{Trace}(A^2) = 476.000 = \text{nnz}(A)$).
   - On real `HB/494_bus`: `max_abs_error = 3.433e-07` (reflecting entry magnitudes $\sim 10^9$), **`rel_frob_error = 5.455e-16`** (IEEE-754 double machine epsilon).
   - On real `HB/sherman1`: `max_abs_error = 1.679e-13`, **`rel_frob_error = 1.253e-14`**.

---

## 6. Experimental Results

### 6.1 Standalone Comparisons (Tasks 3 & 5–6)

**Task 3 — First-Row Sorting Comparison (1,000 Trials):**

| Matrix | Row Length ($n$) | Quick Sort Mean (µs) | Quick Sort Median (µs) | Merge Sort Mean (µs) | Merge Sort Median (µs) | Ratio (QS / MS) | Verified |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `HB/bcspwr03` | 118 | 13.301 | 14.879 | 9.929 | 9.220 | 1.34× | PASS |
| `HB/494_bus` | 494 | 194.706 | 159.865 | 40.007 | 40.570 | 4.87× | PASS |

**Tasks 5–6 — Matrix Multiplication $A \times A$ Comparison (`cutoff = 64`):**

| Matrix | Size ($n \to P$) | Trials | Conventional Mean (ms) | Strassen Mean (ms) | Speedup (Conv / Str) | Max Abs Error | Rel. Frob. Error | Verified |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `HB/bcspwr03` | $118 \to 128$ | 50 | 0.856 | 1.812 | 0.47× | `0.000e+00` | `0.000e+00` | PASS |
| `HB/494_bus` | $494 \to 512$ | 15 | 80.265 | 86.604 | 0.93× | `3.433e-07` | `5.455e-16` | PASS |

### 6.2 Multi-Size Scaling Results (Task 7)

Full raw data stored in `lesson-results/task7_benchmark_results.csv`:

| Dataset | $n$ | Padded $P$ | Total NNZ | Row-0 NNZ | Quick Sort (µs) | Merge Sort (µs) | Conventional (ms) | Strassen (ms) | Speedup (Conv / Str) | Rel. Frob. Error | Check |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `HB/494_bus_sub64` | 64 | 64 | 118 | 3 | 2.58 | 4.39 | 0.215 | 0.195 | **1.10×** | `0.00e+00` | PASS |
| **`HB/bcspwr03`** | **118** | **128** | **476** | **2** | **8.34** | **11.14** | **1.793** | **2.727** | **0.66×** | **`0.00e+00`** | **PASS** |
| `HB/494_bus_sub128` | 128 | 128 | 280 | 3 | 17.93 | 9.34 | 2.194 | 2.136 | **1.03×** | `1.78e-16` | PASS |
| `HB/494_bus_sub192` | 192 | 256 | 480 | 3 | 35.36 | 14.61 | 7.138 | 14.659 | 0.49× | `2.00e-16` | PASS |
| `HB/494_bus_sub256` | 256 | 256 | 678 | 3 | 53.95 | 23.22 | 15.880 | 18.447 | 0.86× | `4.53e-16` | PASS |
| `HB/494_bus_sub384` | 384 | 512 | 1,170 | 4 | 123.84 | 32.93 | 52.038 | 114.438 | 0.45× | `4.78e-16` | PASS |
| **`HB/494_bus`** | **494** | **512** | **1,666** | **4** | **165.06** | **50.30** | **105.139** | **115.083** | **0.91×** | **`5.45e-16`** | **PASS** |
| `HB/sherman1_sub512` | 512 | 512 | 2,022 | 3 | 215.99 | 46.71 | 128.730 | 103.383 | **1.25×** | `3.53e-15` | PASS |
| `HB/sherman1_sub768` | 768 | 1024 | 2,904 | 3 | 503.42 | 72.29 | 453.433 | 799.201 | 0.57× | `6.94e-15` | PASS |
| **`HB/sherman1`** | **1000** | **1024** | **3,750** | **3** | **743.68** | **89.51** | **1037.663** | **806.332** | **1.29×** | **`1.25e-14`** | **PASS** |

### 6.3 Performance Graphs (Task 8)

#### Figure 1 — Quick Sort vs. Merge Sort Execution Time and Asymptotic Scaling
![Quick Sort vs. Merge Sort](figures/fig1_sorting_comparison.png)

#### Figure 2 — Conventional vs. Strassen Matrix Multiplication Scaling
![Conventional vs. Strassen Matrix Multiplication](figures/fig2_matmul_comparison.png)

#### Figure 3 — Strassen Speedup Sawtooth and Power-of-2 Padding Plateaus
![Strassen Speedup Sawtooth and Padding Plateaus](figures/fig3_strassen_padding_speedup.png)

#### Figure 4 — Unified Log-Log Overview of All Four Algorithms
![All Four Algorithms Overview](figures/fig4_all_algorithms_overview.png)

---

## 7. Theoretical vs. Empirical Analysis (Task 9)

### 7.1 Complexity Summary Table

| Algorithm | Theoretical Time Complexity | Theoretical Space Complexity | Observed Log-Log Slope | Agreement with Theory |
| :--- | :---: | :---: | :---: | :--- |
| **Quick Sort (Lomuto)** | Avg: $O(n \log n)$ / Worst: **$O(n^2)$** | $O(\log n)$ avg / $O(n)$ worst | **`2.03`** | Matches theoretical **$O(n^2)$ worst case** due to $>96\%\text{–}99.7\%$ duplicate zeros. |
| **Merge Sort** | **$\Theta(n \log n)$** (all cases) | $O(n)$ | **`1.10`** | Matches theoretical $\Theta(n \log n)$ (theoretical slope of $n \log_2 n$ on $[64, 1000]$ is `1.18`). |
| **Conventional MM** | **$\Theta(n^3)$** | $O(n^2)$ | **`2.96`** ($n \ge 118$) | Matches $\Theta(n^3)$ closely; slight cache-capacity lift at $n \ge 512$. |
| **Strassen MM (`cutoff=64`)** | **$\Theta(n^{\log_2 7}) \approx \Theta(n^{2.807})$** | $O(n^2)$ | **`2.83`** (all $n \ge 118$) / **`2.86`** (near $2^k$) | Closely matches $\Theta(n^{2.807})$; wins at $n = 512$ (`1.25×`) and $n = 1000$ (`1.29×`). |

### 7.2 Why Observed Performance Deviates from Simplified Textbook Expectations

1. **Duplicate-Heavy Sparse Rows Trigger Quick Sort's $O(n^2)$ Worst Case:**
   - Standard textbook discussions emphasize Quick Sort's average-case $O(n \log n)$ speed and low in-place constant factor. Indeed, at $n = 64$, Quick Sort (`2.58 µs`) beats Merge Sort (`4.39 µs`) because Merge Sort allocates temporary `L`/`R` vectors on every merge call.
   - However, because SuiteSparse matrices are overwhelmingly zero in dense form (only 2–4 nonzeros in Row 0), classic Lomuto `partition` (`arr[j] <= pivot`) repeatedly selects `0.0` as the pivot and places every remaining zero into the left subarray, producing maximally skewed $(k - 1, 0)$ partitions. As a result, Quick Sort's runtime scales quadratically (`2.58 µs → 743.68 µs`, a $288\times$ jump for a $15.6\times$ increase in $n$), while Merge Sort's guaranteed halving keeps it smooth (`4.39 µs → 89.51 µs`, $20.4\times$). *(In practice, 3-way Dutch National Flag partitioning eliminates this quadratic blowup on duplicates.)*

2. **Hidden Constant Factors vs. Asymptotic Exponent in Strassen's Algorithm:**
   - Each Strassen recursion level replaces 8 submatrix multiplications with 7, reducing arithmetic work by a factor of $7/8$ per level ($T(n) = 7T(n/2) + \Theta(n^2) \implies \Theta(n^{\log_2 7})$).
   - However, each level also introduces **18 submatrix additions/subtractions**, temporary heap allocations (`A11..B22`, `M1..M7`), and reduced spatial locality compared to a tight `i-k-j` triple loop.
   - Consequently, at small sizes (`HB/bcspwr03`, $n = 118$), Conventional easily wins (`1.79 ms` vs. `2.73 ms`). Once $n$ reaches $512$ (3 recursion levels above `cutoff = 64`, saving $1 - (7/8)^3 = 33\%$ of leaf multiplications) and $1000$ (4 recursion levels above `cutoff = 64`, saving $1 - (7/8)^4 = 41.4\%$ of leaf multiplications), the asymptotic savings outweigh the constant overhead, giving Strassen a **`1.25×` speedup at $n = 512$** and **`1.29×` speedup at $n = 1000$**.

3. **Power-of-2 Zero-Padding "Sawtooth" Behavior:**
   - Padding once to $P = 2^{\lceil \log_2 n \rceil}$ causes Strassen's execution time to behave like a **step function** of $n$ (Figure 3):
     - Inside the $P = 512$ bucket: $n = 384$ (`114.4 ms`), $n = 494$ (`115.1 ms`), and $n = 512$ (`103.4 ms`) all cost virtually the same time for Strassen, whereas Conventional grows smoothly from `52.0 ms → 105.1 ms → 128.7 ms`.
     - Inside the $P = 1024$ bucket: $n = 768$ (`799.2 ms`) and $n = 1000$ (`806.3 ms`) form another flat Strassen plateau while Conventional jumps from `453.4 ms → 1037.7 ms`.
   - Therefore, Strassen is penalized up to $(P/n)^3 \approx 2.37\times$ when $n$ sits just above a power of two ($n = 192, 384, 768$), and achieves its best speedups when $n$ is at or just below a power of two ($n = 494, 512, 1000$).

4. **Floating-Point Reassociation and Numerical Stability:**
   - Because Strassen adds and subtracts submatrices before multiplying, it reorders floating-point operations relative to Conventional multiplication. Since IEEE-754 floating-point addition is not strictly associative, tiny rounding differences appear on real-valued matrices (`rel_frob_error` $\sim 10^{-16}\text{–}10^{-14}$), while exact integer/binary matrices (`HB/bcspwr03`) match with `0.0` error.

---

## 8. Conclusions

This study confirmed both the power and the practical subtleties of asymptotic algorithm analysis:
1. **Worst-case inputs are not purely theoretical:** Real sparse scientific matrices naturally expose classic Lomuto Quick Sort's $O(n^2)$ worst case, making Merge Sort up to **8.31× faster** on first-row sorting at $n = 1000$.
2. **Strassen's $O(n^{2.807})$ advantage is real, but size- and padding-dependent:** Using a practical base-case cutoff (`64`), Strassen surpassed Conventional $O(n^3)$ multiplication starting at $n = 512$ (`1.25×`) and reached **`1.29×` speedup** on `HB/sherman1` ($n = 1000$), while exhibiting clear sawtooth drops whenever zero-padding significantly inflated matrix dimensions.
3. **Dense representation vs. sparsity:** Even at $n = 1000$, dense matrix multiplication required ~0.8–1.0 seconds despite >99.6% sparsity; for large sparse problems in production scientific computing, dedicated sparse formats (CSR/CSC) avoid multiplying zeros altogether.

---

## Appendix — Submission Files

- **Source Code (`lesson-code/`):** `Makefile`, `matrix_io.h/.cpp`, `task2-3/sorting.h/.cpp`, `task2-3/task2_sort.cpp`, `task2-3/task3_sort_compare.cpp`, `task4-6/matmul.h/.cpp`, `task4-6/task4_strassen.cpp`, `task4-6/task5_6_matmul_compare.cpp`, `task7-8/task7_benchmark.cpp`, `task7-8/task8_9_plot.py`.
- **Results (`lesson-results/`):** `task3_sorting_comparison.csv`, `task5_6_matmul_comparison.csv`, `task7_benchmark_results.csv`, `system_info.txt`, and `figures/fig1..fig4.png`.
- **Written Report (`lesson-report/`):** `Assignment1_Report.pdf`, `Assignment1_Report.md`, and `figures/fig1..fig4.png`.
