# SENG303 — Design and Analysis of Algorithms

**Ankara Yıldırım Beyazıt University — Department of Software Engineering (2026–2027 Fall Semester)**  
**Assignment I:** Sorting Algorithms and Strassen's Matrix Multiplication  
**Group:** Tozaring · **Student:** Berat Kaplan (`24050911058`)

> [!NOTE]
> **OS & Reproducibility Disclaimer:** All code and experimental benchmarks in this repository were originally developed, run, and recorded on **Arch Linux (`x86_64`, `g++ 16.2.1`)**. Cross-platform Windows support (`.exe` targets, static runtime linking, dynamic path resolution, and `Makefile` OS detection) was added afterward. Because OS process scheduling, heap allocators, compiler versions, and CPU frequency scaling differ across operating systems and hardware, re-running the benchmarks on **Windows**, **macOS**, or another Linux setup may yield different execution times and speedup crossover points than the Arch Linux figures recorded in `Assignment-1/lesson-results/`. Algorithmic outputs and correctness checks (`PASS`) remain identical across platforms.

---

## Repository Structure

```text
SENG303-Project/
├── .gitignore
├── README.md
└── Assignment-1/
    ├── Assignment1-Seng303-1.pdf                 # Assignment specification
    ├── lesson-code/                              # C++17 source code, Makefile & plotting script
    │   ├── Makefile                              # Cross-platform build & run targets (Linux/macOS/Windows)
    │   ├── matrix_io.h / matrix_io.cpp           # Matrix Market (.mtx) dense loader & path resolution
    │   ├── task2-3/
    │   │   ├── sorting.h / sorting.cpp           # Quick Sort (Lomuto) & Merge Sort implementations
    │   │   ├── task2_sort.cpp                    # Task 2: first-row sorting & verification
    │   │   └── task3_sort_compare.cpp            # Task 3: sorting timing comparison & CSV export
    │   ├── task4-6/
    │   │   ├── matmul.h / matmul.cpp             # Strassen (with 2^k padding & cutoff=64) & Conventional MM
    │   │   ├── task4_strassen.cpp                # Task 4: Strassen A x A execution
    │   │   └── task5_6_matmul_compare.cpp        # Tasks 5–6: correctness verification & timing comparison
    │   └── task7-8/
    │       ├── requirements.txt                  # Python plotting dependencies (matplotlib, numpy)
    │       ├── task7_benchmark.cpp               # Task 7: 10-size scaling suite (n = 64..1000)
    │       └── task8_9_plot.py                   # Tasks 8–9: figure generation & log-log slope analysis
    ├── lesson-data/                              # SuiteSparse Matrix Collection datasets (.mtx + archives)
    │   ├── bcspwr03/bcspwr03.mtx                 # 118 x 118 IEEE power network (pattern, symmetric)
    │   ├── 494_bus/494_bus.mtx                   # 494 x 494 power system admittance (real, symmetric)
    │   └── sherman1/sherman1.mtx                 # 1000 x 1000 black oil simulator (real, symmetric)
    ├── lesson-results/                           # Recorded Arch Linux CSVs, figures & system snapshot
    │   ├── README.md                             # Detailed breakdown of all result files
    │   ├── system_info.txt
    │   ├── task3_sorting_comparison.csv
    │   ├── task5_6_matmul_comparison.csv
    │   ├── task7_benchmark_results.csv
    │   └── figures/fig1..fig4.png
    └── lesson-report/                            # Written report & mirrored figures
        ├── Assignment1_Report.md
        ├── Assignment1_Report.pdf
        └── figures/fig1..fig4.png
```

---

## Tasks & Implementation Map

| Assignment Task | Implementation | `make` Target | Output |
| :--- | :--- | :--- | :--- |
| **Task 1** — Dataset selection & dense conversion | [matrix_io.h](Assignment-1/lesson-code/matrix_io.h), [matrix_io.cpp](Assignment-1/lesson-code/matrix_io.cpp) | — | Dense row-major `DenseMatrix` loader |
| **Task 2** — First-row Quick Sort & Merge Sort | [sorting.h](Assignment-1/lesson-code/task2-3/sorting.h), [sorting.cpp](Assignment-1/lesson-code/task2-3/sorting.cpp), [task2_sort.cpp](Assignment-1/lesson-code/task2-3/task2_sort.cpp) | `make run-task2` | Console preview & ascending check |
| **Task 3** — Independent sort comparison & verification | [task3_sort_compare.cpp](Assignment-1/lesson-code/task2-3/task3_sort_compare.cpp) | `make run-task3` | [task3_sorting_comparison.csv](Assignment-1/lesson-results/task3_sorting_comparison.csv) |
| **Task 4** — Strassen $A \times A$ with zero padding | [matmul.h](Assignment-1/lesson-code/task4-6/matmul.h), [matmul.cpp](Assignment-1/lesson-code/task4-6/matmul.cpp), [task4_strassen.cpp](Assignment-1/lesson-code/task4-6/task4_strassen.cpp) | `make run-task4` | Trace, Frobenius norm & preview |
| **Tasks 5–6** — Conventional MM, verification & timing | [task5_6_matmul_compare.cpp](Assignment-1/lesson-code/task4-6/task5_6_matmul_compare.cpp) | `make run-task5-6` | [task5_6_matmul_comparison.csv](Assignment-1/lesson-results/task5_6_matmul_comparison.csv) |
| **Task 7** — Multi-size scaling benchmark ($n = 64\text{–}1000$) | [task7_benchmark.cpp](Assignment-1/lesson-code/task7-8/task7_benchmark.cpp) | `make run-task7` | [task7_benchmark_results.csv](Assignment-1/lesson-results/task7_benchmark_results.csv) |
| **Tasks 8–9** — Tables, plots & complexity slopes | [task8_9_plot.py](Assignment-1/lesson-code/task7-8/task8_9_plot.py) | `make run-task8-9` | `fig1..fig4.png` + log-log slope table |
| **Task 10** — Written report | [Assignment1_Report.md](Assignment-1/lesson-report/Assignment1_Report.md), [Assignment1_Report.pdf](Assignment-1/lesson-report/Assignment1_Report.pdf) | — | Final report & figures |

---

## Dataset Summary

Three square sparse matrices from the **SuiteSparse Matrix Collection** (`symmetric` Matrix Market coordinate format, mirrored during dense loading):

| Matrix | Dimensions ($n \times n$) | Total NNZ (Mirrored) | Field / Symmetry | Padded Size ($P$) | Source |
| :--- | :---: | :---: | :--- | :---: | :--- |
| `HB/bcspwr03` | $118 \times 118$ | 476 | `pattern`, `symmetric` | $128 \times 128$ | [bcspwr03.mtx](Assignment-1/lesson-data/bcspwr03/bcspwr03.mtx) |
| `HB/494_bus` | $494 \times 494$ | 1,666 | `real`, `symmetric` | $512 \times 512$ | [494_bus.mtx](Assignment-1/lesson-data/494_bus/494_bus.mtx) |
| `HB/sherman1` | $1000 \times 1000$ | 3,750 | `real`, `symmetric` | $1024 \times 1024$ | [sherman1.mtx](Assignment-1/lesson-data/sherman1/sherman1.mtx) |

Task 7 additionally extracts seven leading principal submatrices from `HB/494_bus` ($64, 128, 192, 256, 384$) and `HB/sherman1` ($512, 768$).

---

## Building & Running

### Prerequisites
- **C++17 compiler:** `g++` (GCC on Linux/macOS, or MSYS2 UCRT64/MinGW-w64 `g++` on Windows)
- **Build tool:** GNU `make` (or `mingw32-make` on Windows)
- **Python 3.12+** (only required for Task 8–9 plotting)

### Build & Execute

From [Assignment-1/lesson-code/](Assignment-1/lesson-code/Makefile):

```sh
cd Assignment-1/lesson-code

# Compile all five C++ executables
make all

# Run individual tasks
make run-task2
make run-task3
make run-task4
make run-task5-6
make run-task7

# Generate plots and print Task 8–9 tables/slopes
make run-task8-9

# Remove object files and compiled binaries
make clean
```

### Windows Notes
- `Makefile` detects `OS == Windows_NT`, compiles `.exe` targets with `-static` (no external MSYS2 `libstdc++`/`libgcc` DLLs required), and supports both GnuWin32 `make` and `mingw32-make`.
- Executables dynamically resolve `lesson-data/` and `lesson-results/` relative to their binary path or working directory, so `.exe` files can also be run directly from `task2-3/`, `task4-6/`, `task7-8/`, or the repository root.
- To set up the Python virtual environment at the repository root for `make run-task8-9`:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r Assignment-1\lesson-code\task7-8\requirements.txt
```

---

## Results & Report

- Recorded experimental CSVs, environment info, and plots: [Assignment-1/lesson-results/README.md](Assignment-1/lesson-results/README.md)
- Full analysis and findings: [Assignment1_Report.md](Assignment-1/lesson-report/Assignment1_Report.md) · [Assignment1_Report.pdf](Assignment-1/lesson-report/Assignment1_Report.pdf)
- Assignment prompt: [Assignment1-Seng303-1.pdf](Assignment-1/Assignment1-Seng303-1.pdf)
