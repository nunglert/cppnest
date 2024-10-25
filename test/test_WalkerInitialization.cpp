#include <iostream>
#include <Eigen/Dense>
#include "WalkerInitialization.hpp"

// Function to test InitializeWalkers
void testInitializeWalkers() {
    auto rng_engine = RNG();
    int n_atoms = 10;
    double max_volume_per_atom = 10.0;
    double min_distance = 1.5;

    // Create the initializer object
    InitializeWalkers initializer(rng_engine, max_volume_per_atom, min_distance);

    // Define the containers for the positions and cell matrix
    Eigen::MatrixXd positions;
    Eigen::Matrix3d cell;

    // Run the initialization
    bool success = initializer.initialize(n_atoms, positions, cell);

    // Check if initialization was successful
    if (!success) {
        std::cerr << "Test failed: Initialization was not successful." << std::endl;
        return;
    }

    // Output the initialized cell and positions
    std::cout << "Test passed: Initialization successful!" << std::endl;
    std::cout << "Cell matrix:" << std::endl << cell << std::endl;
    std::cout << "Positions:" << std::endl << positions << std::endl;

    // Check that the cell volume is within expected bounds
    double expected_volume = max_volume_per_atom * n_atoms;
    double cell_volume = cell.determinant();
    if (std::abs(cell_volume - expected_volume) > 1e-6) {
        std::cerr << "Test failed: Cell volume mismatch." << std::endl;
        std::cerr << "Expected volume: " << expected_volume << ", Actual volume: " << cell_volume << std::endl;
        return;
    }

    // Verify that no two atoms are closer than min_distance
    for (int i = 0; i < n_atoms; ++i) {
        for (int j = i + 1; j < n_atoms; ++j) {
            double distance = (positions.row(i) - positions.row(j)).norm();
            if (distance < min_distance) {
                std::cerr << "Test failed: Atoms are too close." << std::endl;
                std::cerr << "Distance between atoms " << i << " and " << j << " is " << distance << std::endl;
                return;
            }
        }
    }

    std::cout << "All tests passed successfully!" << std::endl;
}

// Main function to run the tests
int main() {
    std::cout << "Running InitializeWalkers tests..." << std::endl;
    testInitializeWalkers();
    return 0;
}
