#ifndef MATMUL_H
#define MATMUL_H

#include "matrix_io.h"

#include <string>
#include <vector>

struct MatrixComparison {
    double max_abs_error;
    double rel_frob_error;
    bool passed;
};

int next_power_of_two(int n);
std::vector<double> pad_matrix(const DenseMatrix& mat, int padded_n);
DenseMatrix unpad_matrix(const std::vector<double>& padded, int padded_n, int orig_n, const std::string& name = "");

std::vector<double> strassen(const std::vector<double>& A, const std::vector<double>& B, int n, int cutoff = 64);
DenseMatrix strassen_multiply(const DenseMatrix& A, const DenseMatrix& B, int cutoff = 64);

DenseMatrix conventional_multiply(const DenseMatrix& A, const DenseMatrix& B);
MatrixComparison verify_matrices(const DenseMatrix& C_strassen, const DenseMatrix& C_conv, double rel_tol = 1e-9);

#endif // MATMUL_H
