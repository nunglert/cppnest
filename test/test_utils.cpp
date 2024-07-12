//  \file
/// \brief Test ex12::Vector::~Vector()

#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include <functional>
#include <numeric>
#include <sstream>
#include "utils.hpp"
#include <Eigen/Dense>
#include <Eigen/Core>
// #include "matplotlibcpp.h"

// namespace plt = matplotlibcpp;


int main() {

    Eigen::MatrixXd matrix(3, 3);
    matrix << 1, 2, 3,
              4, 5, 6,
              7, 8, 9;

    string header = "lattice_param " + to_string(1) + " " + to_string(1);
    header += " distance " + to_string(2) + " " + to_string(2);
    writeMatrixToCSV(matrix, "matrix_test.csv", header);

    assert(doubles_similar(pos_mod(1.2, 1.), 0.2, 1.e-12));
    assert(doubles_similar(pos_mod(-1.2, 1.), 0.8, 1.e-12));

    return 0;
}

