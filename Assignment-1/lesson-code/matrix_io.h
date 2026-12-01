#ifndef MATRIX_IO_H
#define MATRIX_IO_H

#include <string>
#include <vector>

struct DenseMatrix {
    int n;
    int nnz;
    std::string name;
    std::vector<double> data;

    DenseMatrix();
    double& at(int r, int c);
    double at(int r, int c) const;
};

std::string resolve_data_path(const std::string& relative_path, const char* argv0 = nullptr);
std::string resolve_results_path(const std::string& relative_path, const char* argv0 = nullptr);

DenseMatrix load_mtx_dense(const std::string& filepath, const std::string& name = "");
DenseMatrix extract_submatrix(const DenseMatrix& mat, int k, const std::string& name = "");
std::vector<double> extract_first_row(const DenseMatrix& mat);

#endif // MATRIX_IO_H
