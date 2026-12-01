#include "matrix_io.h"
#include "sorting.h"

#include <exception>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

static void print_row_preview(const std::string& label, const std::vector<double>& row) {
    std::cout << "  " << label << " (len=" << row.size() << "): [";
    const size_t n = row.size();
    const size_t show = 5;
    if (n <= show * 2) {
        for (size_t i = 0; i < n; ++i) {
            if (i > 0) std::cout << ", ";
            std::cout << row[i];
        }
    } else {
        for (size_t i = 0; i < show; ++i) {
            if (i > 0) std::cout << ", ";
            std::cout << row[i];
        }
        std::cout << ", ..., ";
        for (size_t i = n - show; i < n; ++i) {
            if (i > n - show) std::cout << ", ";
            std::cout << row[i];
        }
    }
    std::cout << "]\n";
}

static bool is_ascending(const std::vector<double>& v) {
    for (size_t i = 1; i < v.size(); ++i) {
        if (v[i] < v[i - 1]) return false;
    }
    return true;
}

static void run_task2_on_matrix(const std::string& path, const std::string& name) {
    DenseMatrix mat = load_mtx_dense(path, name);
    std::vector<double> first_row = extract_first_row(mat);

    int nonzero_in_row0 = 0;
    for (double x : first_row) {
        if (x != 0.0) ++nonzero_in_row0;
    }

    std::vector<double> qs_row = first_row;
    std::vector<double> ms_row = first_row;

    if (!qs_row.empty()) {
        quick_sort(qs_row, 0, static_cast<int>(qs_row.size()) - 1);
        merge_sort(ms_row, 0, static_cast<int>(ms_row.size()) - 1);
    }

    std::cout << "=== Matrix: " << mat.name << " (" << mat.n << "x" << mat.n
              << ", total nnz=" << mat.nnz << ") ===\n";
    std::cout << "  First row nonzeros: " << nonzero_in_row0
              << ", zeros: " << (mat.n - nonzero_in_row0) << "\n";
    print_row_preview("Original row 0", first_row);
    print_row_preview("Quick Sort    ", qs_row);
    print_row_preview("Merge Sort    ", ms_row);
    std::cout << "  Quick Sort ascending: " << (is_ascending(qs_row) ? "YES" : "NO")
              << " | Merge Sort ascending: " << (is_ascending(ms_row) ? "YES" : "NO") << "\n\n";
}

int main(int argc, char* argv[]) {
    try {
        const char* argv0 = (argc > 0) ? argv[0] : nullptr;
        std::cout << std::fixed << std::setprecision(6);
        run_task2_on_matrix(resolve_data_path("494_bus/494_bus.mtx", argv0), "HB/494_bus");
        run_task2_on_matrix(resolve_data_path("bcspwr03/bcspwr03.mtx", argv0), "HB/bcspwr03");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
}
