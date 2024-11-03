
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
    print_test_result("Test 3: Highly skewed cell", aspect_ratio < 0.5);

}

void test_get_new_cell_positions() {

    auto new_positions = get_new_cell_positions(
        skewed_cell,
        skewed_cell,
        positions
    );
    assert(new_positions == positions);
}

void test_walker_config_special_members() {
    using Eigen::MatrixXd;
    using Eigen::Matrix3d;
    using std::numeric_limits;

    // Initial setup for tests
    MatrixXd pos(2, 2);
    pos << 1, 2, 3, 4;
    Matrix3d cell;
    cell << 1, 0, 0, 0, 1, 0, 0, 0, 1;

    // Original WalkerConfig instance
    WalkerConfig original(pos, cell);
    original.energy = 42.0;
    original.volume = 100.0;

    // Test Copy Constructor
    WalkerConfig copyConstructed(original);
    assert(copyConstructed.positions == original.positions);
    assert(copyConstructed.cell == original.cell);
    assert(copyConstructed.energy == original.energy);
    assert(copyConstructed.volume == original.volume);

    // Test Copy Assignment Operator
    WalkerConfig copyAssigned = original;
    assert(copyAssigned.positions == original.positions);
    assert(copyAssigned.cell == original.cell);
    assert(copyAssigned.energy == original.energy);
    assert(copyAssigned.volume == original.volume);

    // Test Move Constructor
    WalkerConfig moveConstructed(std::move(original));
    assert(moveConstructed.positions == pos);
    assert(moveConstructed.cell == cell);
    assert(moveConstructed.energy == 42.0);
    assert(moveConstructed.volume == 100.0);
    // Verify moved-from object's state for move constructor
    assert(original.positions.size() == 0);  // Typically reset to an empty state
    assert(original.cell.isIdentity());      // Depending on reset behavior, often to identity or zero
    assert(original.energy == numeric_limits<double>::infinity());
    assert(original.volume == 0.0);

    // Reset original for next test
    original = WalkerConfig(pos, cell);
    original.energy = 30.0;
    original.volume = 50.0;

    // Test Move Assignment Operator
    WalkerConfig moveAssigned = std::move(original);
    assert(moveAssigned.positions == pos);
    assert(moveAssigned.cell == cell);
    assert(moveAssigned.energy == 30.0);
    assert(moveAssigned.volume == 50.0);
    // Verify moved-from object's state for move assignment
    assert(original.positions.size() == 0);  // Typically reset to an empty state
    assert(original.cell.isIdentity());      // Depending on reset behavior, often to identity or zero
    assert(original.energy == numeric_limits<double>::infinity());
    assert(original.volume == 0.0);

    std::cout << "All tests passed for WalkerConfig special member functions!" << std::endl;
}


bool areWalkersEqual(const WalkerConfig& w1, const WalkerConfig& w2) {
    return w1 == w2;  // Use the provided comparison operator
}

void testSerialization(int num_atoms) {
    // Step 1: Create a WalkerConfig object with known values
    Eigen::MatrixXd positions = Eigen::MatrixXd::Random(num_atoms, 3);
    Eigen::Matrix3d cell = Eigen::Matrix3d::Random();
    double energy = 42.0;
    double volume = 100.0;

    WalkerConfig original(positions, cell, energy, volume);

    // Step 2: Serialize the original WalkerConfig
    std::vector<double> serializedData = original.serialize();

    // Step 3: Deserialize the data into a new WalkerConfig
    WalkerConfig deserialized(num_atoms);
    deserialized.deserialize(serializedData, num_atoms);

    // Step 4: Check that the original and deserialized objects are equal
    assert(areWalkersEqual(original, deserialized) && "Serialization/Deserialization failed!");

    std::cout << "Serialization/Deserialization test passed for " << num_atoms << " atoms!" << std::endl;
}


int main() {

    test_get_volume();

    test_min_aspect_ratio(); 
    
    test_get_new_cell_positions();
    
    test_walker_config_special_members();

    testSerialization(5);  
    testSerialization(10); 
    testSerialization(20);

    return 0;
}