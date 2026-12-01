#include "matrix_io.h"

#include <cctype>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <system_error>

namespace fs = std::filesystem;

static fs::path find_root_upward(fs::path dir) {
    std::error_code ec;
    for (int depth = 0; depth <= 6 && !dir.empty(); ++depth) {
        if (fs::is_directory(dir / "lesson-data", ec)) {
            return dir;
        }
        fs::path parent = dir.parent_path();
        if (parent == dir) {
            break;
        }
        dir = parent;
    }
    return {};
}

static fs::path resolve_assignment_root(const char* argv0) {
    std::error_code ec;

    if (argv0 != nullptr && argv0[0] != '\0') {
        fs::path exe_path = fs::absolute(fs::path(argv0), ec).lexically_normal();
        if (!ec && !exe_path.parent_path().empty()) {
            fs::path root = find_root_upward(exe_path.parent_path());
            if (!root.empty()) {
                return root;
            }
        }
    }

    ec.clear();
    fs::path cwd = fs::current_path(ec);
    if (!ec && !cwd.empty()) {
        fs::path root = find_root_upward(cwd);
        if (!root.empty()) {
            return root;
        }

        if (fs::is_directory(cwd, ec)) {
            for (const auto& entry : fs::directory_iterator(cwd, ec)) {
                if (ec) {
                    break;
                }
                std::error_code sub_ec;
                if (entry.is_directory(sub_ec) && fs::is_directory(entry.path() / "lesson-data", sub_ec)) {
                    return entry.path();
                }
            }
        }
    }

    throw std::runtime_error("Cannot locate 'lesson-data' directory relative to executable or working directory.");
}

std::string resolve_data_path(const std::string& relative_path, const char* argv0) {
    fs::path root = resolve_assignment_root(argv0);
    return (root / "lesson-data" / fs::path(relative_path)).lexically_normal().string();
}

std::string resolve_results_path(const std::string& relative_path, const char* argv0) {
    fs::path root = resolve_assignment_root(argv0);
    fs::path results_dir = root / "lesson-results";
    fs::create_directories(results_dir);
    return (results_dir / fs::path(relative_path)).lexically_normal().string();
}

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
    if (banner != "%%MatrixMarket" || obj != "matrix" || format != "coordinate") {
        throw std::runtime_error("Unsupported Matrix Market header: " + header);
    }
    if (field != "real" && field != "integer" && field != "pattern") {
        throw std::runtime_error("Unsupported Matrix Market field: " + field);
    }
    if (symmetry != "general" && symmetry != "symmetric" && symmetry != "skew-symmetric") {
        throw std::runtime_error("Unsupported Matrix Market symmetry: " + symmetry);
    }

    bool is_pattern = (field == "pattern");
    bool is_symmetric = (symmetry == "symmetric");
    bool is_skew_symmetric = (symmetry == "skew-symmetric");

    // Skip comment lines starting with '%' and whitespace-only blank lines
    std::string line;
    bool found_dims = false;
    while (std::getline(in, line)) {
        size_t pos = 0;
        while (pos < line.size() && std::isspace(static_cast<unsigned char>(line[pos]))) {
            ++pos;
        }
        if (pos == line.size() || line[pos] == '%') {
            continue;
        }
        found_dims = true;
        break;
    }
    if (!found_dims) {
        throw std::runtime_error("Missing dimension line in: " + filepath);
    }

    int rows = 0, cols = 0, entries = 0;
    {
        std::istringstream dss(line);
        if (!(dss >> rows >> cols >> entries) || rows <= 0 || cols <= 0 || entries < 0) {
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

        if (r < 1 || r > rows || c < 1 || c > cols) {
            throw std::runtime_error("Out-of-bounds Matrix Market coordinate (" +
                                     std::to_string(r) + ", " + std::to_string(c) + ") in: " + filepath);
        }

        // Convert from 1-based Matrix Market indices to 0-based C++ indices
        --r;
        --c;
        mat.at(r, c) = val;

        if (is_symmetric && r != c) {
            mat.at(c, r) = val;
        } else if (is_skew_symmetric && r != c) {
            mat.at(c, r) = -val;
        }
    }

    int total_nnz = 0;
    for (double v : mat.data) {
        if (v != 0.0) {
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
