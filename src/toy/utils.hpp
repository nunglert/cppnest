#ifndef UTILS_HPP
#define UTILS_HPP

#include <Eigen/Dense>
#include <Eigen/Core>
#include <fstream>
#include <vector>

using namespace Eigen;

template <typename T>
VectorXd convert_vector(std::vector<T> vec) {
    VectorXd vec_out(vec.size());
    for (int i = 0; i < vec.size(); ++i) {
        vec_out(i) = vec[i];
    }   
    return vec_out;
}

template <typename T>
MatrixXd convert_matrix(std::vector<std::vector<T>> vec) {
    int rows = vec.size();
    int cols = vec[0].size();
    MatrixXd mat_out(rows, cols);
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            mat_out(i, j) = vec[i][j];
        }
    }
    return mat_out;
}

void writeMatrixToCSV(
    const Eigen::MatrixXd& matrix, 
    const std::string& filename,
    const std::string& header = ""
) {
    std::ofstream file(filename);
    
    if (file.is_open()) {
        file << header << std::endl;
        for (int i = 0; i < matrix.rows(); ++i) {
            for (int j = 0; j < matrix.cols(); ++j) {
                file << matrix(i, j);
                if (j < matrix.cols() - 1) {
                    file << ",";
                }
            }
            file << "\n";
        }
        file.close();
    } else {
        std::cerr << "Unable to open file: " << filename << std::endl;
    }
}

void compute_pes(
    std::shared_ptr<ToyModel> model,
    int grid_size,
    double latt_max,
    fs::path savepath,
    std::string outmatrix_end
) {
    // Eigen::MatrixXd rr(grid_size, grid_size);
    // Eigen::MatrixXd ll(grid_size, grid_size);
    Eigen::MatrixXd pes(grid_size, grid_size);
    Eigen::VectorXd r = Eigen::VectorXd::LinSpaced(grid_size, 0, latt_max);
    Eigen::VectorXd l = Eigen::VectorXd::LinSpaced(grid_size, 0, latt_max);

    // Note: this is equivalent to `xy` indexing in np.meshgrid
    for (int i_r = 0; i_r < r.size(); ++i_r) {
        for (int i_l = 0; i_l < l.size(); ++i_l) {
            Eigen::Vector2d vec(2);
            vec << 0, r(i_r);
            pes(i_l, i_r) = model->get_potential_energy_1d(vec, l(i_l));
            // rr(i_l, i_r) = r(i_r);
            // ll(i_l, i_r) = l(i_l);
        }
    }

    std::string header = "distance " + std::to_string(0) + " " + std::to_string(latt_max);
    header += " latt_param " + std::to_string(0) + " " + std::to_string(latt_max);
    writeMatrixToCSV(pes, savepath / ("matrix_pes" + outmatrix_end), header);
}

bool doubles_similar(double a, double b, double tol) {
    return abs(a - b) < tol;
}

double pos_mod(double a, double b) {
    return fmod(fmod(a, b) + b, b);
}

#endif // UTILS_HPP