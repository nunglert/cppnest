#include <Eigen/Dense>
#include <Eigen/Core>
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