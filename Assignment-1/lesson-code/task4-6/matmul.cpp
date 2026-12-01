#include "matmul.h"

#include <cmath>
#include <stdexcept>

int next_power_of_two(int n) {
    if (n <= 1) {
        return 1;
    }
    if (n > (1 << 30)) {
        throw std::overflow_error("Matrix dimension too large for power-of-two padding.");
    }
    int p = 1;
    while (p < n) {
        p <<= 1;
    }
    return p;
}

std::vector<double> pad_matrix(const DenseMatrix& mat, int padded_n) {
    std::vector<double> padded(static_cast<size_t>(padded_n) * padded_n, 0.0);
    for (int r = 0; r < mat.n; ++r) {
        const size_t src_row = static_cast<size_t>(r) * mat.n;
        const size_t dst_row = static_cast<size_t>(r) * padded_n;
        for (int c = 0; c < mat.n; ++c) {
            padded[dst_row + c] = mat.data[src_row + c];
        }
    }
    return padded;
}

DenseMatrix unpad_matrix(const std::vector<double>& padded, int padded_n, int orig_n, const std::string& name) {
    DenseMatrix result;
    result.n = orig_n;
    result.name = name;
    result.data.assign(static_cast<size_t>(orig_n) * orig_n, 0.0);

    int count_nnz = 0;
    for (int r = 0; r < orig_n; ++r) {
        const size_t src_row = static_cast<size_t>(r) * padded_n;
        const size_t dst_row = static_cast<size_t>(r) * orig_n;
        for (int c = 0; c < orig_n; ++c) {
            double val = padded[src_row + c];
            result.data[dst_row + c] = val;
            if (val != 0.0) {
                ++count_nnz;
            }
        }
    }
    result.nnz = count_nnz;
    return result;
}

static std::vector<double> add_matrix(const std::vector<double>& A, const std::vector<double>& B, int n) {
    const size_t total = static_cast<size_t>(n) * n;
    std::vector<double> C(total);
    for (size_t i = 0; i < total; ++i) {
        C[i] = A[i] + B[i];
    }
    return C;
}

static std::vector<double> sub_matrix(const std::vector<double>& A, const std::vector<double>& B, int n) {
    const size_t total = static_cast<size_t>(n) * n;
    std::vector<double> C(total);
    for (size_t i = 0; i < total; ++i) {
        C[i] = A[i] - B[i];
    }
    return C;
}

static std::vector<double> base_multiply(const std::vector<double>& A, const std::vector<double>& B, int n) {
    std::vector<double> C(static_cast<size_t>(n) * n, 0.0);
    for (int i = 0; i < n; ++i) {
        const size_t i_row = static_cast<size_t>(i) * n;
        for (int k = 0; k < n; ++k) {
            const double a_ik = A[i_row + k];
            const size_t k_row = static_cast<size_t>(k) * n;
            for (int j = 0; j < n; ++j) {
                C[i_row + j] += a_ik * B[k_row + j];
            }
        }
    }
    return C;
}

std::vector<double> strassen(const std::vector<double>& A, const std::vector<double>& B, int n, int cutoff) {
    if (n <= 0) {
        throw std::invalid_argument("Matrix dimension n must be positive for strassen().");
    }
    const size_t expected_size = static_cast<size_t>(n) * n;
    if (A.size() != expected_size || B.size() != expected_size) {
        throw std::invalid_argument("Input vector sizes do not match n*n in strassen().");
    }
    if (n == 1) {
        return {A[0] * B[0]};
    }
    if (n <= cutoff) {
        return base_multiply(A, B, n);
    }
    if ((n & (n - 1)) != 0) {
        throw std::invalid_argument(
            "Direct strassen() with n > cutoff requires n to be a power of two; use strassen_multiply() for arbitrary sizes.");
    }

    const int half = n / 2;
    const size_t block_size = static_cast<size_t>(half) * half;

    std::vector<double> A11(block_size), A12(block_size), A21(block_size), A22(block_size);
    std::vector<double> B11(block_size), B12(block_size), B21(block_size), B22(block_size);

    for (int r = 0; r < half; ++r) {
        const size_t dst = static_cast<size_t>(r) * half;
        const size_t src_top = static_cast<size_t>(r) * n;
        const size_t src_bot = static_cast<size_t>(r + half) * n;
        for (int c = 0; c < half; ++c) {
            A11[dst + c] = A[src_top + c];
            A12[dst + c] = A[src_top + c + half];
            A21[dst + c] = A[src_bot + c];
            A22[dst + c] = A[src_bot + c + half];

            B11[dst + c] = B[src_top + c];
            B12[dst + c] = B[src_top + c + half];
            B21[dst + c] = B[src_bot + c];
            B22[dst + c] = B[src_bot + c + half];
        }
    }

    std::vector<double> M1 = strassen(add_matrix(A11, A22, half), add_matrix(B11, B22, half), half, cutoff);
    std::vector<double> M2 = strassen(add_matrix(A21, A22, half), B11, half, cutoff);
    std::vector<double> M3 = strassen(A11, sub_matrix(B12, B22, half), half, cutoff);
    std::vector<double> M4 = strassen(A22, sub_matrix(B21, B11, half), half, cutoff);
    std::vector<double> M5 = strassen(add_matrix(A11, A12, half), B22, half, cutoff);
    std::vector<double> M6 = strassen(sub_matrix(A21, A11, half), add_matrix(B11, B12, half), half, cutoff);
    std::vector<double> M7 = strassen(sub_matrix(A12, A22, half), add_matrix(B21, B22, half), half, cutoff);

    std::vector<double> C(static_cast<size_t>(n) * n);
    for (int r = 0; r < half; ++r) {
        const size_t src = static_cast<size_t>(r) * half;
        const size_t dst_top = static_cast<size_t>(r) * n;
        const size_t dst_bot = static_cast<size_t>(r + half) * n;
        for (int c = 0; c < half; ++c) {
            const size_t idx = src + c;
            C[dst_top + c]        = M1[idx] + M4[idx] - M5[idx] + M7[idx];
            C[dst_top + c + half] = M3[idx] + M5[idx];
            C[dst_bot + c]        = M2[idx] + M4[idx];
            C[dst_bot + c + half] = M1[idx] - M2[idx] + M3[idx] + M6[idx];
        }
    }

    return C;
}

DenseMatrix strassen_multiply(const DenseMatrix& A, const DenseMatrix& B, int cutoff) {
    if (A.n != B.n) {
        throw std::runtime_error("Matrix dimensions must match for Strassen multiplication.");
    }

    const int orig_n = A.n;
    const int padded_n = next_power_of_two(orig_n);

    std::vector<double> A_pad = (padded_n == orig_n) ? A.data : pad_matrix(A, padded_n);
    std::vector<double> B_pad = (padded_n == orig_n) ? B.data : pad_matrix(B, padded_n);

    std::vector<double> C_pad = strassen(A_pad, B_pad, padded_n, cutoff);
    return unpad_matrix(C_pad, padded_n, orig_n, A.name + " * " + B.name);
}

DenseMatrix conventional_multiply(const DenseMatrix& A, const DenseMatrix& B) {
    if (A.n != B.n) {
        throw std::runtime_error("Matrix dimensions must match for conventional multiplication.");
    }

    const int n = A.n;
    DenseMatrix C;
    C.n = n;
    C.name = A.name + " * " + B.name;
    C.data.assign(static_cast<size_t>(n) * n, 0.0);

    for (int i = 0; i < n; ++i) {
        const size_t i_row = static_cast<size_t>(i) * n;
        for (int k = 0; k < n; ++k) {
            const double a_ik = A.data[i_row + k];
            const size_t k_row = static_cast<size_t>(k) * n;
            for (int j = 0; j < n; ++j) {
                C.data[i_row + j] += a_ik * B.data[k_row + j];
            }
        }
    }

    int count_nnz = 0;
    for (double val : C.data) {
        if (val != 0.0) {
            ++count_nnz;
        }
    }
    C.nnz = count_nnz;
    return C;
}

MatrixComparison verify_matrices(const DenseMatrix& C_strassen, const DenseMatrix& C_conv, double rel_tol) {
    if (C_strassen.n != C_conv.n) {
        throw std::runtime_error("Matrix dimensions do not match for verification.");
    }

    const size_t total = C_conv.data.size();
    double max_abs = 0.0;
    double diff_sq_sum = 0.0;
    double ref_sq_sum = 0.0;

    for (size_t i = 0; i < total; ++i) {
        double diff = std::abs(C_strassen.data[i] - C_conv.data[i]);
        if (diff > max_abs) {
            max_abs = diff;
        }
        diff_sq_sum += diff * diff;
        ref_sq_sum += C_conv.data[i] * C_conv.data[i];
    }

    double diff_norm = std::sqrt(diff_sq_sum);
    double ref_norm = std::sqrt(ref_sq_sum);
    double rel_frob = (ref_norm > 0.0) ? (diff_norm / ref_norm) : diff_norm;

    return {max_abs, rel_frob, rel_frob < rel_tol};
}
