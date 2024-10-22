
#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include <functional>
#include <numeric>
#include <sstream>
#include "StructureUtils.hpp"
#include "utils.hpp"
#include <Eigen/Dense>
#include <Eigen/Core>

bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}

int main() {

    Eigen::DiagonalMatrix<double, 3> cubic_cell(1., 1., 1.);
    Eigen::DiagonalMatrix<double, 3> ortho_cell(2., 1., 1.);

    assert(get_volume(cubic_cell) == 1.);
    assert(get_volume(ortho_cell) == 2.);
    
    assert(min_aspect_ratio(cubic_cell) == 1.);
    assert(are_close(min_aspect_ratio(ortho_cell), 0.793701));

    return 0;
}