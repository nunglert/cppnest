#include <Eigen/Dense>
#include <Eigen/Core>
#include <fstream>
#include <vector>

using namespace std;
using namespace Eigen;

template <typename T>
VectorXd convert_vector(vector<T> vec) {
    VectorXd vec_out(vec.size());
    for (int i = 0; i < vec.size(); ++i) {
        vec_out(i) = vec[i];
    }   
    return vec_out;
}

template <typename T>
MatrixXd convert_matrix(vector<vector<T>> vec) {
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

bool doubles_similar(double a, double b, double tol) {
    return abs(a - b) < tol;
}

double pos_mod(double a, double b) {
    return fmod(fmod(a, b) + b, b);
}