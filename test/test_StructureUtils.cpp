
#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include <functional>
#include <numeric>
#include <sstream>
#include "StructureUtils.hpp"
#include "WalkerConfig.hpp"
#include <Eigen/Dense>
#include <Eigen/Core>

using namespace std;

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


void print_test_result(const std::string& test_name, bool condition) {
    if (condition) {
        std::cout << test_name << ": PASSED" << std::endl;
    } else {
        std::cout << test_name << ": FAILED" << std::endl;
    }
}

void test_min_aspect_ratio() {
    double vol = get_volume(cubic_cell);
    assert(min_aspect_ratio(cubic_cell, vol) == 1.);
    vol = get_volume(ortho_cell);
    assert(are_close(min_aspect_ratio(ortho_cell, vol), 0.793701));

    Eigen::Matrix3d cube;
    cube << 1, 0, 0,
            0, 1, 0,
            0, 0, 1;
    vol = get_volume(cube);
    double aspect_ratio = min_aspect_ratio(cube, vol);
    cout << aspect_ratio << endl;
    print_test_result("Test 1: Perfect cube", std::abs(aspect_ratio - 1.0) < 1e-6);

    // Test 2: Stretched along one axis
    Eigen::Matrix3d stretched;
    stretched << 2, 0, 0,
                 0, 1, 0,
                 0, 0, 1;
    vol = get_volume(stretched);
    aspect_ratio = min_aspect_ratio(stretched, vol);
    cout << aspect_ratio << endl;
    print_test_result("Test 2: Stretched along one axis", aspect_ratio < 1.0);

    {
        // Test 2: Stretched along one axis
        Eigen::Matrix3d stretched;
        stretched << 4, 0, 0,
                    0, 1, 0,
                    0, 0, 1;
        vol = get_volume(stretched);
        aspect_ratio = min_aspect_ratio(stretched, vol);
        cout << aspect_ratio << endl;
        print_test_result("Test 2: Stretched along one axis", aspect_ratio < 1.0);
    }

    // Test 3: Highly skewed cell
    Eigen::Matrix3d skewed;
    skewed << 1, 0.9, 0.9,
              0, 1, 0.9,
              0, 0, 1;
    vol = get_volume(skewed);
    aspect_ratio = min_aspect_ratio(skewed, vol);
    cout << aspect_ratio << endl;
    print_test_result(
        "Test 3: Highly skewed cell", 
        are_close(aspect_ratio, 0.7416365, 1.e-6)
    );

}


void test_get_cell_transformation() {
    [[maybe_unused]] auto trafo = get_cell_transformation(
        cubic_cell,
        skewed_cell
    );
}

void test_apply_transformation() {
    [[maybe_unused]] auto trafo = apply_transformation(
        positions,
        cubic_cell
    );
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

    test_get_cell_transformation();

    test_apply_transformation();
    
    test_get_new_cell_positions();

    return 0;
}