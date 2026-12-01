#include "matrix_io.h"

#include <fstream>
#include <sstream>
#include <stdexcept>

DenseMatrix::DenseMatrix() : n(0), nnz(0) {}

double& DenseMatrix::at(int r, int c) {
    return data[static_cast<size_t>(r) * n + c];
}

double DenseMatrix::at(int r, int c) const {
    return data[static_cast<size_t>(r) * n + c];
}

DenseMatrix load_mtx_dense(const std::string& filepath, const std::string& name) {
    std::ifstream in(filepath);
    if (!in.is_open()) {
        throw std::runtime_error("Cannot open Matrix Market file: " + filepath);
    }

    std::string header;
    if (!std::getline(in, header)) {
        throw std::runtime_error("Empty Matrix Market file: " + filepath);
    }

    // Parse header: %%MatrixMarket matrix coordinate <field> <symmetry>
    std::istringstream hss(header);
    std::string banner, obj, format, field, symmetry;
    hss >> banner >> obj >> format >> field >> symmetry;
    if (banner != "%%MatrixMarket" || format != "coordinate") {
        throw std::runtime_error("Unsupported Matrix Market header: " + header);
    }

    bool is_pattern = (field == "pattern");
    bool is_symmetric = (symmetry == "symmetric");

    // Skip comment lines starting with '%'
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line[0] != '%') {
            break;
        }
    }

    int rows = 0, cols = 0, entries = 0;
    {
        std::istringstream dss(line);
        if (!(dss >> rows >> cols >> entries)) {
            throw std::runtime_error("Invalid dimension line in: " + filepath);
        }
    }

    if (rows != cols) {
        throw std::runtime_error("Matrix is not square: " + std::to_string(rows) + "x" + std::to_string(cols));
    }

    DenseMatrix mat;
    mat.n = rows;
    mat.name = name.empty() ? filepath : name;
    mat.data.assign(static_cast<size_t>(rows) * cols, 0.0);

    int total_nnz = 0;
    for (int k = 0; k < entries; ++k) {
        int r = 0, c = 0;
        double val = 1.0;
        if (is_pattern) {
            if (!(in >> r >> c)) {
                throw std::runtime_error("Unexpected EOF while reading pattern entries in: " + filepath);
            }
        } else {
            if (!(in >> r >> c >> val)) {
                throw std::runtime_error("Unexpected EOF while reading numeric entries in: " + filepath);
            }
        }

        // Convert from 1-based Matrix Market indices to 0-based C++ indices
        --r;
        --c;
        mat.at(r, c) = val;
        ++total_nnz;

        if (is_symmetric && r != c) {
            mat.at(c, r) = val;
            ++total_nnz;
        }
    }

    mat.nnz = total_nnz;
    return mat;
}

DenseMatrix extract_submatrix(const DenseMatrix& mat, int k, const std::string& name) {
    if (k <= 0 || k > mat.n) {
        throw std::runtime_error("Invalid submatrix size k=" + std::to_string(k));
    }

    DenseMatrix sub;
    sub.n = k;
    sub.name = name.empty() ? (mat.name + " [" + std::to_string(k) + "x" + std::to_string(k) + "]") : name;
    sub.data.assign(static_cast<size_t>(k) * k, 0.0);

    int count_nnz = 0;
    for (int r = 0; r < k; ++r) {
        const size_t src = static_cast<size_t>(r) * mat.n;
        const size_t dst = static_cast<size_t>(r) * k;
        for (int c = 0; c < k; ++c) {
            double v = mat.data[src + c];
            sub.data[dst + c] = v;
            if (v != 0.0) {
                ++count_nnz;
            }
        }
    }
    sub.nnz = count_nnz;
    return sub;
}

std::vector<double> extract_first_row(const DenseMatrix& mat) {
    if (mat.n <= 0) {
        return {};
    }
    return std::vector<double>(mat.data.begin(), mat.data.begin() + mat.n);
}
