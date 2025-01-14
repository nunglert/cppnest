#include "WalkerConfig.hpp"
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

    test_walker_config_special_members();

    testSerialization(5);  
    testSerialization(10); 
    testSerialization(20);

    return 0;
}