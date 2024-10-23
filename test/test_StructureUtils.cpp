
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

const Eigen::DiagonalMatrix<double, 3> cubic_cell(1., 1., 1.);
const Eigen::DiagonalMatrix<double, 3> ortho_cell(2., 1., 1.);
// const Eigen::DiagonalMatrix<double, 3> positions(2., 1., 1.);

const Eigen::Matrix3d skewed_cell = (Eigen::Matrix3d() << 3, 1, 1,
                                                          0, 3, 1,
                                                          0, 0, 3).finished() * 2;

const Eigen::MatrixXd positions = (Eigen::MatrixXd(4, 3) << 1, 0, 1,
                                                            2, 1, 1,
                                                            2, 0, 2,
                                                            3, 0, 3).finished() * 2;

void test_get_volume() {
    assert(get_volume(cubic_cell) == 1.);
    assert(get_volume(ortho_cell) == 2.);
}

void test_min_aspect_ratio() {
    assert(min_aspect_ratio(cubic_cell) == 1.);
    assert(are_close(min_aspect_ratio(ortho_cell), 0.793701));
}

void test_get_new_cell_positions() {

    auto new_positions = get_new_cell_positions(
        skewed_cell,
        skewed_cell,
        positions
    );
    assert(new_positions == positions);
}


int main() {

    test_get_volume();

    test_min_aspect_ratio(); 
    
    test_get_new_cell_positions();
    
    return 0;
}