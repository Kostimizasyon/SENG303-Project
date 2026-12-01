#include "matrix_io.h"
#include "matmul.h"

#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <string>

static void run_task4_on_matrix(const std::string& path, const std::string& name) {
    DenseMatrix A = load_mtx_dense(path, name);
    const int padded_n = next_power_of_two(A.n);

    DenseMatrix C = strassen_multiply(A, A);

    double trace = 0.0;
    double frob_sq = 0.0;
    for (int i = 0; i < C.n; ++i) {
        trace += C.at(i, i);
    }
    for (double v : C.data) {
        frob_sq += v * v;
    }

    std::cout << "=== Strassen A x A: " << A.name << " ===\n";
    std::cout << "  Original size : " << A.n << " x " << A.n << " (nnz=" << A.nnz << ")\n";
    std::cout << "  Padded size   : " << padded_n << " x " << padded_n << "\n";
    std::cout << "  Output size   : " << C.n << " x " << C.n << " (nnz=" << C.nnz << ")\n";
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "  C[0][0]       : " << C.at(0, 0) << "\n";
    std::cout << "  C[1][1]       : " << C.at(1, 1) << "\n";
    std::cout << "  C[2][2]       : " << C.at(2, 2) << "\n";
    std::cout << "  Trace(A x A)  : " << trace << "\n";
    std::cout << "  ||A x A||_F   : " << std::sqrt(frob_sq) << "\n\n";
}

int main(int argc, char* argv[]) {
    try {
        const char* argv0 = (argc > 0) ? argv[0] : nullptr;
        run_task4_on_matrix(resolve_data_path("494_bus/494_bus.mtx", argv0), "HB/494_bus");
        run_task4_on_matrix(resolve_data_path("bcspwr03/bcspwr03.mtx", argv0), "HB/bcspwr03");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
}
