#include "matrix_io.h"
#include "sorting.h"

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

struct TimingStats {
    double mean_us;
    double median_us;
    double std_us;
    double min_us;
    double max_us;
};

static TimingStats compute_stats(std::vector<double> samples_us) {
    if (samples_us.empty()) {
        throw std::invalid_argument("compute_stats requires at least one sample.");
    }
    std::sort(samples_us.begin(), samples_us.end());
    const size_t n = samples_us.size();
    double sum = std::accumulate(samples_us.begin(), samples_us.end(), 0.0);
    double mean = sum / static_cast<double>(n);

    double sq_diff_sum = 0.0;
    for (double v : samples_us) {
        double d = v - mean;
        sq_diff_sum += d * d;
    }
    double stddev = std::sqrt(sq_diff_sum / static_cast<double>(n));
    double median = (n % 2 == 1)
                        ? samples_us[n / 2]
                        : 0.5 * (samples_us[n / 2 - 1] + samples_us[n / 2]);

    return {mean, median, stddev, samples_us.front(), samples_us.back()};
}

static TimingStats benchmark_sort(const std::vector<double>& original_row,
                                  void (*sort_fn)(std::vector<double>&, int, int),
                                  int warmup_runs,
                                  int trials) {
    const int last = static_cast<int>(original_row.size()) - 1;

    for (int w = 0; w < warmup_runs; ++w) {
        std::vector<double> copy = original_row;
        sort_fn(copy, 0, last);
    }

    std::vector<double> times_us;
    times_us.reserve(trials);

    for (int t = 0; t < trials; ++t) {
        std::vector<double> copy = original_row;
        auto start = std::chrono::steady_clock::now();
        sort_fn(copy, 0, last);
        auto end = std::chrono::steady_clock::now();
        double elapsed_us = std::chrono::duration<double, std::micro>(end - start).count();
        times_us.push_back(elapsed_us);
    }

    return compute_stats(times_us);
}

static void compare_sorting_on_matrix(const std::string& path,
                                      const std::string& name,
                                      int warmup_runs,
                                      int trials,
                                      std::ofstream& csv) {
    DenseMatrix mat = load_mtx_dense(path, name);
    std::vector<double> original_row = extract_first_row(mat);
    const int last = static_cast<int>(original_row.size()) - 1;

    // Independent verification runs using fresh copies of the same original row
    std::vector<double> qs_out = original_row;
    std::vector<double> ms_out = original_row;
    std::vector<double> ref_out = original_row;

    quick_sort(qs_out, 0, last);
    merge_sort(ms_out, 0, last);
    std::sort(ref_out.begin(), ref_out.end());

    bool qs_equals_ms = (qs_out == ms_out);
    bool matches_std_sort = (qs_out == ref_out) && (ms_out == ref_out);

    TimingStats qs_stats = benchmark_sort(original_row, quick_sort, warmup_runs, trials);
    TimingStats ms_stats = benchmark_sort(original_row, merge_sort, warmup_runs, trials);

    std::cout << "=== Matrix: " << name << " (row length = " << original_row.size()
              << ", trials = " << trials << ") ===\n";
    std::cout << "  Verification: Quick Sort == Merge Sort: " << (qs_equals_ms ? "PASS" : "FAIL")
              << " | Matches std::sort: " << (matches_std_sort ? "PASS" : "FAIL") << "\n";
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "  Quick Sort : mean = " << std::setw(8) << qs_stats.mean_us << " us"
              << " | median = " << std::setw(8) << qs_stats.median_us << " us"
              << " | std = " << std::setw(7) << qs_stats.std_us << " us"
              << " | min/max = " << qs_stats.min_us << " / " << qs_stats.max_us << " us\n";
    std::cout << "  Merge Sort : mean = " << std::setw(8) << ms_stats.mean_us << " us"
              << " | median = " << std::setw(8) << ms_stats.median_us << " us"
              << " | std = " << std::setw(7) << ms_stats.std_us << " us"
              << " | min/max = " << ms_stats.min_us << " / " << ms_stats.max_us << " us\n";
    double ratio = (ms_stats.mean_us > 0.0) ? (qs_stats.mean_us / ms_stats.mean_us) : 0.0;
    std::cout << "  Ratio (Quick / Merge, mean): " << ratio << "x\n\n";

    csv << name << "," << original_row.size() << ",QuickSort," << trials << ","
        << qs_stats.mean_us << "," << qs_stats.median_us << "," << qs_stats.std_us << ","
        << qs_stats.min_us << "," << qs_stats.max_us << ","
        << (qs_equals_ms ? "PASS" : "FAIL") << "," << (matches_std_sort ? "PASS" : "FAIL") << "\n";

    csv << name << "," << original_row.size() << ",MergeSort," << trials << ","
        << ms_stats.mean_us << "," << ms_stats.median_us << "," << ms_stats.std_us << ","
        << ms_stats.min_us << "," << ms_stats.max_us << ","
        << (qs_equals_ms ? "PASS" : "FAIL") << "," << (matches_std_sort ? "PASS" : "FAIL") << "\n";
}

int main(int argc, char* argv[]) {
    try {
        const char* argv0 = (argc > 0) ? argv[0] : nullptr;
        const int warmup_runs = 50;
        const int trials = 1000;

        const std::string out_csv = resolve_results_path("task3_sorting_comparison.csv", argv0);
        std::ofstream csv(out_csv);
        if (!csv.is_open()) {
            std::cerr << "Failed to open output CSV: " << out_csv << "\n";
            return 1;
        }

        csv << "matrix,n,algorithm,trials,mean_us,median_us,std_us,min_us,max_us,qs_equals_ms,matches_std_sort\n";
        csv << std::fixed << std::setprecision(4);

        compare_sorting_on_matrix(resolve_data_path("494_bus/494_bus.mtx", argv0), "HB/494_bus", warmup_runs, trials, csv);
        compare_sorting_on_matrix(resolve_data_path("bcspwr03/bcspwr03.mtx", argv0), "HB/bcspwr03", warmup_runs, trials, csv);

        std::cout << "Saved Task 3 results to " << out_csv << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
}
