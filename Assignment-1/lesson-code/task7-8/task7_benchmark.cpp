#include "matrix_io.h"
#include "task2-3/sorting.h"
#include "task4-6/matmul.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

struct Stats {
    double mean;
    double median;
    double stddev;
};

static Stats compute_stats(std::vector<double> samples) {
    if (samples.empty()) {
        throw std::invalid_argument("compute_stats requires at least one sample.");
    }
    std::sort(samples.begin(), samples.end());
    const size_t n = samples.size();
    double mean = std::accumulate(samples.begin(), samples.end(), 0.0) / static_cast<double>(n);

    double sq = 0.0;
    for (double v : samples) {
        double d = v - mean;
        sq += d * d;
    }
    double stddev = std::sqrt(sq / static_cast<double>(n));
    double median = (n % 2 == 1) ? samples[n / 2] : 0.5 * (samples[n / 2 - 1] + samples[n / 2]);
    return {mean, median, stddev};
}

static Stats time_sort_us(const std::vector<double>& row,
                          void (*sort_fn)(std::vector<double>&, int, int),
                          int warmup,
                          int trials) {
    const int last = static_cast<int>(row.size()) - 1;
    for (int w = 0; w < warmup; ++w) {
        std::vector<double> copy = row;
        sort_fn(copy, 0, last);
    }

    std::vector<double> times;
    times.reserve(trials);
    for (int t = 0; t < trials; ++t) {
        std::vector<double> copy = row;
        auto t0 = std::chrono::steady_clock::now();
        sort_fn(copy, 0, last);
        auto t1 = std::chrono::steady_clock::now();
        times.push_back(std::chrono::duration<double, std::micro>(t1 - t0).count());
    }
    return compute_stats(times);
}

static Stats time_conv_ms(const DenseMatrix& A, int warmup, int trials) {
    for (int w = 0; w < warmup; ++w) {
        DenseMatrix C = conventional_multiply(A, A);
        (void)C;
    }

    std::vector<double> times;
    times.reserve(trials);
    for (int t = 0; t < trials; ++t) {
        auto t0 = std::chrono::steady_clock::now();
        DenseMatrix C = conventional_multiply(A, A);
        auto t1 = std::chrono::steady_clock::now();
        (void)C;
        times.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
    }
    return compute_stats(times);
}

static Stats time_strassen_ms(const DenseMatrix& A, int cutoff, int warmup, int trials) {
    for (int w = 0; w < warmup; ++w) {
        DenseMatrix C = strassen_multiply(A, A, cutoff);
        (void)C;
    }

    std::vector<double> times;
    times.reserve(trials);
    for (int t = 0; t < trials; ++t) {
        auto t0 = std::chrono::steady_clock::now();
        DenseMatrix C = strassen_multiply(A, A, cutoff);
        auto t1 = std::chrono::steady_clock::now();
        (void)C;
        times.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
    }
    return compute_stats(times);
}

static void benchmark_case(const DenseMatrix& A, int cutoff, std::ofstream& csv) {
    const int n = A.n;
    const int padded_n = next_power_of_two(n);

    // Adaptive trial counts to keep precision high and total runtime reasonable
    const int sort_trials = (n <= 256) ? 1000 : ((n <= 512) ? 500 : 200);
    const int sort_warmup = 25;
    const int mm_trials   = (n <= 128) ? 30 : ((n <= 256) ? 15 : ((n <= 512) ? 7 : 5));
    const int mm_warmup   = (n <= 256) ? 2 : 1;

    // 1) Sorting verification & timing
    std::vector<double> row0 = extract_first_row(A);
    int row0_nnz = 0;
    for (double v : row0) {
        if (v != 0.0) ++row0_nnz;
    }

    std::vector<double> qs_out = row0;
    std::vector<double> ms_out = row0;
    std::vector<double> ref_out = row0;
    quick_sort(qs_out, 0, n - 1);
    merge_sort(ms_out, 0, n - 1);
    std::sort(ref_out.begin(), ref_out.end());
    bool sort_ok = (qs_out == ms_out) && (qs_out == ref_out);

    Stats qs_us = time_sort_us(row0, quick_sort, sort_warmup, sort_trials);
    Stats ms_us = time_sort_us(row0, merge_sort, sort_warmup, sort_trials);

    // 2) Matrix multiplication verification & timing
    DenseMatrix C_conv = conventional_multiply(A, A);
    DenseMatrix C_str  = strassen_multiply(A, A, cutoff);
    MatrixComparison mm_cmp = verify_matrices(C_str, C_conv);

    Stats conv_ms = time_conv_ms(A, mm_warmup, mm_trials);
    Stats str_ms  = time_strassen_ms(A, cutoff, mm_warmup, mm_trials);
    double mm_speedup = (str_ms.mean > 0.0) ? (conv_ms.mean / str_ms.mean) : 0.0;

    std::cout << std::left << std::setw(22) << A.name
              << " | n=" << std::right << std::setw(4) << n
              << " (P=" << std::setw(4) << padded_n << ")"
              << " | QS=" << std::fixed << std::setprecision(2) << std::setw(8) << qs_us.mean << " us"
              << " | MS=" << std::setw(7) << ms_us.mean << " us"
              << " | Conv=" << std::setprecision(3) << std::setw(8) << conv_ms.mean << " ms"
              << " | Str=" << std::setw(8) << str_ms.mean << " ms"
              << " | Spd=" << std::setprecision(2) << std::setw(5) << mm_speedup << "x"
              << " | OK=" << ((sort_ok && mm_cmp.passed) ? "PASS" : "FAIL")
              << "\n";

    csv << A.name << "," << n << "," << padded_n << "," << A.nnz << "," << row0_nnz << ","
        << sort_trials << "," << mm_trials << "," << cutoff << ","
        << std::fixed << std::setprecision(4)
        << qs_us.mean << "," << qs_us.median << "," << qs_us.stddev << ","
        << ms_us.mean << "," << ms_us.median << "," << ms_us.stddev << ","
        << conv_ms.mean << "," << conv_ms.median << "," << conv_ms.stddev << ","
        << str_ms.mean << "," << str_ms.median << "," << str_ms.stddev << ","
        << mm_speedup << ","
        << std::scientific << std::setprecision(6)
        << mm_cmp.max_abs_error << "," << mm_cmp.rel_frob_error << ","
        << (sort_ok ? "PASS" : "FAIL") << "," << (mm_cmp.passed ? "PASS" : "FAIL") << "\n";
}

int main(int argc, char* argv[]) {
    try {
        const char* argv0 = (argc > 0) ? argv[0] : nullptr;
        const int cutoff = 64;

        DenseMatrix bcspwr03 = load_mtx_dense(resolve_data_path("bcspwr03/bcspwr03.mtx", argv0), "HB/bcspwr03");
        DenseMatrix bus494   = load_mtx_dense(resolve_data_path("494_bus/494_bus.mtx", argv0),   "HB/494_bus");
        DenseMatrix sherman1 = load_mtx_dense(resolve_data_path("sherman1/sherman1.mtx", argv0), "HB/sherman1");

        // Ordered sequence of matrix sizes: real SuiteSparse matrices + leading submatrices
        std::vector<DenseMatrix> suite;
        suite.push_back(extract_submatrix(bus494, 64, "HB/494_bus_sub64"));
        suite.push_back(bcspwr03);
        suite.push_back(extract_submatrix(bus494, 128, "HB/494_bus_sub128"));
        suite.push_back(extract_submatrix(bus494, 192, "HB/494_bus_sub192"));
        suite.push_back(extract_submatrix(bus494, 256, "HB/494_bus_sub256"));
        suite.push_back(extract_submatrix(bus494, 384, "HB/494_bus_sub384"));
        suite.push_back(bus494);
        suite.push_back(extract_submatrix(sherman1, 512, "HB/sherman1_sub512"));
        suite.push_back(extract_submatrix(sherman1, 768, "HB/sherman1_sub768"));
        suite.push_back(sherman1);

        const std::string out_csv = resolve_results_path("task7_benchmark_results.csv", argv0);
        std::ofstream csv(out_csv);
        if (!csv.is_open()) {
            std::cerr << "Failed to open " << out_csv << "\n";
            return 1;
        }

        csv << "dataset,n,padded_n,nnz,row0_nnz,sort_trials,mm_trials,cutoff,"
            << "qs_mean_us,qs_median_us,qs_std_us,"
            << "ms_mean_us,ms_median_us,ms_std_us,"
            << "conv_mean_ms,conv_median_ms,conv_std_ms,"
            << "strassen_mean_ms,strassen_median_ms,strassen_std_ms,"
            << "mm_speedup,max_abs_error,rel_frob_error,sort_verified,mm_verified\n";

        std::cout << "=== Task 7: Multi-Size Benchmark (Strassen cutoff = " << cutoff << ") ===\n";
        for (const DenseMatrix& mat : suite) {
            benchmark_case(mat, cutoff, csv);
        }

        std::cout << "\nSaved Task 7 benchmark results to " << out_csv << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
}
