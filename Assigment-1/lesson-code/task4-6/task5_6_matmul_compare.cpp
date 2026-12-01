#include "matmul.h"
#include "matrix_io.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

struct TimingStats {
    double mean_ms;
    double median_ms;
    double std_ms;
    double min_ms;
    double max_ms;
};

static TimingStats compute_stats(std::vector<double> samples_ms) {
    std::sort(samples_ms.begin(), samples_ms.end());
    const size_t n = samples_ms.size();
    double sum = std::accumulate(samples_ms.begin(), samples_ms.end(), 0.0);
    double mean = sum / static_cast<double>(n);

    double sq_diff_sum = 0.0;
    for (double v : samples_ms) {
        double d = v - mean;
        sq_diff_sum += d * d;
    }
    double stddev = std::sqrt(sq_diff_sum / static_cast<double>(n));
    double median = (n % 2 == 1)
                        ? samples_ms[n / 2]
                        : 0.5 * (samples_ms[n / 2 - 1] + samples_ms[n / 2]);

    return {mean, median, stddev, samples_ms.front(), samples_ms.back()};
}

static TimingStats benchmark_conventional(const DenseMatrix& A, int warmup, int trials) {
    for (int w = 0; w < warmup; ++w) {
        DenseMatrix C = conventional_multiply(A, A);
        (void)C;
    }

    std::vector<double> times_ms;
    times_ms.reserve(trials);

    for (int t = 0; t < trials; ++t) {
        auto start = std::chrono::steady_clock::now();
        DenseMatrix C = conventional_multiply(A, A);
        auto end = std::chrono::steady_clock::now();
        (void)C;
        times_ms.push_back(std::chrono::duration<double, std::milli>(end - start).count());
    }

    return compute_stats(times_ms);
}

static TimingStats benchmark_strassen(const DenseMatrix& A, int cutoff, int warmup, int trials) {
    for (int w = 0; w < warmup; ++w) {
        DenseMatrix C = strassen_multiply(A, A, cutoff);
        (void)C;
    }

    std::vector<double> times_ms;
    times_ms.reserve(trials);

    for (int t = 0; t < trials; ++t) {
        auto start = std::chrono::steady_clock::now();
        DenseMatrix C = strassen_multiply(A, A, cutoff);
        auto end = std::chrono::steady_clock::now();
        (void)C;
        times_ms.push_back(std::chrono::duration<double, std::milli>(end - start).count());
    }

    return compute_stats(times_ms);
}

static void compare_matmul_on_matrix(const std::string& path,
                                     const std::string& name,
                                     int cutoff,
                                     int warmup,
                                     int trials,
                                     std::ofstream& csv) {
    DenseMatrix A = load_mtx_dense(path, name);
    const int padded_n = next_power_of_two(A.n);

    // Task 5: Correctness verification
    DenseMatrix C_conv = conventional_multiply(A, A);
    DenseMatrix C_strassen = strassen_multiply(A, A, cutoff);
    MatrixComparison cmp = verify_matrices(C_strassen, C_conv);

    // Task 6: Execution time comparison
    TimingStats conv_stats = benchmark_conventional(A, warmup, trials);
    TimingStats strassen_stats = benchmark_strassen(A, cutoff, warmup, trials);
    double speedup = conv_stats.mean_ms / strassen_stats.mean_ms;

    std::cout << "=== Matrix: " << name << " (" << A.n << "x" << A.n
              << ", padded=" << padded_n << "x" << padded_n
              << ", cutoff=" << cutoff << ", trials=" << trials << ") ===\n";
    std::cout << "  Task 5 Verification: " << (cmp.passed ? "PASS" : "FAIL")
              << " | max_abs_err = " << std::scientific << std::setprecision(3) << cmp.max_abs_error
              << " | rel_frob_err = " << cmp.rel_frob_error << "\n";
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "  Conventional : mean = " << std::setw(8) << conv_stats.mean_ms << " ms"
              << " | median = " << std::setw(8) << conv_stats.median_ms << " ms"
              << " | std = " << std::setw(7) << conv_stats.std_ms << " ms"
              << " | min/max = " << conv_stats.min_ms << " / " << conv_stats.max_ms << " ms\n";
    std::cout << "  Strassen     : mean = " << std::setw(8) << strassen_stats.mean_ms << " ms"
              << " | median = " << std::setw(8) << strassen_stats.median_ms << " ms"
              << " | std = " << std::setw(7) << strassen_stats.std_ms << " ms"
              << " | min/max = " << strassen_stats.min_ms << " / " << strassen_stats.max_ms << " ms\n";
    std::cout << "  Speedup (Conventional / Strassen, mean): " << speedup << "x\n\n";

    csv << name << "," << A.n << "," << padded_n << ",Conventional," << cutoff << "," << trials << ","
        << std::fixed << std::setprecision(4)
        << conv_stats.mean_ms << "," << conv_stats.median_ms << "," << conv_stats.std_ms << ","
        << conv_stats.min_ms << "," << conv_stats.max_ms << ","
        << std::scientific << std::setprecision(6)
        << cmp.max_abs_error << "," << cmp.rel_frob_error << "," << (cmp.passed ? "PASS" : "FAIL") << "\n";

    csv << name << "," << A.n << "," << padded_n << ",Strassen," << cutoff << "," << trials << ","
        << std::fixed << std::setprecision(4)
        << strassen_stats.mean_ms << "," << strassen_stats.median_ms << "," << strassen_stats.std_ms << ","
        << strassen_stats.min_ms << "," << strassen_stats.max_ms << ","
        << std::scientific << std::setprecision(6)
        << cmp.max_abs_error << "," << cmp.rel_frob_error << "," << (cmp.passed ? "PASS" : "FAIL") << "\n";
}

int main() {
    const int cutoff = 64;

    std::ofstream csv("../lesson-results/task5_6_matmul_comparison.csv");
    if (!csv.is_open()) {
        std::cerr << "Failed to open output CSV in ../lesson-results/\n";
        return 1;
    }

    csv << "matrix,n,padded_n,algorithm,cutoff,trials,mean_ms,median_ms,std_ms,min_ms,max_ms,max_abs_error,rel_frob_error,verified\n";

    compare_matmul_on_matrix("../lesson-data/494_bus/494_bus.mtx", "HB/494_bus", cutoff, 2, 15, csv);
    compare_matmul_on_matrix("../lesson-data/bcspwr03/bcspwr03.mtx", "HB/bcspwr03", cutoff, 5, 50, csv);

    std::cout << "Saved Task 5-6 results to ../lesson-results/task5_6_matmul_comparison.csv\n";
    return 0;
}
