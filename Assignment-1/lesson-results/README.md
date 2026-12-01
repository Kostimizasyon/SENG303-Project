# Assignment 1 — Experimental Results (`lesson-results`)

> **OS & Reproducibility Disclaimer:** All recorded data in this directory ([system_info.txt](system_info.txt), all three `.csv` files, and `figures/fig1..fig4.png`) were originally generated on **Arch Linux (`x86_64`, Intel Core i5-14500HX, `g++ 16.2.1`)** so that every number and chart stays synchronized with [Assignment1_Report.md](../lesson-report/Assignment1_Report.md) and [Assignment1_Report.pdf](../lesson-report/Assignment1_Report.pdf). Although the project also builds and runs on Windows and other platforms, re-running the benchmarks on a different OS, compiler, or CPU may produce different execution timings and speedup crossover points (and will overwrite the CSVs and PNGs below). All correctness checks (`PASS`) remain identical across platforms.

## Directory Contents

| File | Description | Source / Generator |
| :--- | :--- | :--- |
| [system_info.txt](system_info.txt) | CPU, cache, RAM, kernel, and compiler snapshot of the Arch Linux environment used for the reported benchmarks | Captured on Arch Linux |
| [task3_sorting_comparison.csv](task3_sorting_comparison.csv) | Task 3 standalone first-row sorting comparison (`HB/494_bus`, `HB/bcspwr03`, 1,000 timed trials each) | [task3_sort_compare.cpp](../lesson-code/task2-3/task3_sort_compare.cpp) |
| [task5_6_matmul_comparison.csv](task5_6_matmul_comparison.csv) | Tasks 5–6 standalone $A \times A$ multiplication comparison & verification (`cutoff = 64`) | [task5_6_matmul_compare.cpp](../lesson-code/task4-6/task5_6_matmul_compare.cpp) |
| [task7_benchmark_results.csv](task7_benchmark_results.csv) | Task 7 multi-size scaling suite across 10 matrix sizes ($n = 64 \dots 1000$) covering all four algorithms | [task7_benchmark.cpp](../lesson-code/task7-8/task7_benchmark.cpp) |
| [figures/fig1_sorting_comparison.png](figures/fig1_sorting_comparison.png) | Task 8 Figure 1: Quick Sort vs. Merge Sort linear and log-log scaling | [task8_9_plot.py](../lesson-code/task7-8/task8_9_plot.py) |
| [figures/fig2_matmul_comparison.png](figures/fig2_matmul_comparison.png) | Task 8 Figure 2: Conventional vs. Strassen matrix multiplication scaling | [task8_9_plot.py](../lesson-code/task7-8/task8_9_plot.py) |
| [figures/fig3_strassen_padding_speedup.png](figures/fig3_strassen_padding_speedup.png) | Task 8 Figure 3: Strassen speedup sawtooth and power-of-2 padding plateaus | [task8_9_plot.py](../lesson-code/task7-8/task8_9_plot.py) |
| [figures/fig4_all_algorithms_overview.png](figures/fig4_all_algorithms_overview.png) | Task 8 Figure 4: Unified log-log runtime comparison across all four algorithms | [task8_9_plot.py](../lesson-code/task7-8/task8_9_plot.py) |

## Regenerating Results & Figures

Run the following from [lesson-code](../lesson-code/Makefile):

```sh
cd ../lesson-code
make run-task3 run-task5-6 run-task7 run-task8-9
```

`task8_9_plot.py` reads `task7_benchmark_results.csv`, prints the Task 8 summary table and Task 9 empirical log-log slopes, and updates the four PNGs in both `lesson-results/figures/` and `lesson-report/figures/`.
