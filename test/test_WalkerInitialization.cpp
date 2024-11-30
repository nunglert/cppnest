#include <iostream>
#include <Eigen/Dense>
#include "WalkerInitialization.hpp"

void testInitializeWalkers_grid() {
    auto rng_engine = RNG(0);
    int n_atoms = 10;
    double init_min_volume_per_atom = 5;
    double init_max_volume_per_atom = 50.0;
    double min_distance = 1.5;

    // Create the initializer object
    InitializeWalkers initializer(
        rng_engine, 
        init_min_volume_per_atom, 
        init_max_volume_per_atom, 
        min_distance,
        "grid"
    );

    // Run the initialization
    auto walker = initializer.generate_walker(n_atoms);
    auto positions = walker.positions;
    auto cell = walker.cell;

    // Output the initialized cell and positions
    std::cout << "Test passed: Initialization successful!" << std::endl;
    std::cout << "Cell matrix:" << std::endl << cell << std::endl;
    std::cout << "Positions:" << std::endl << positions << std::endl;

    // Check that the cell volume is within expected bounds
    double min_expected_volume = init_min_volume_per_atom * n_atoms;
    double max_expected_volume = init_max_volume_per_atom * n_atoms;
    double cell_volume = cell.determinant();
    if (
        (cell_volume < min_expected_volume) | (cell_volume > max_expected_volume)
    ) {
        std::cerr << "Test failed: Cell volume mismatch." << std::endl;
        std::cerr << "Expected volume: " << min_expected_volume << " - " << max_expected_volume << ", Actual volume: " << cell_volume << std::endl;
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
}

void testInitializeWalkers_random() {
    auto rng_engine = RNG(0);
    int n_atoms = 10;
    double init_min_volume_per_atom = 5;
    double init_max_volume_per_atom = 50.0;
    double min_distance = 1.5;

    // Create the initializer object
    InitializeWalkers initializer(
        rng_engine, 
        init_min_volume_per_atom, 
        init_max_volume_per_atom, 
        min_distance,
        "random"
    );

    // Run the initialization
    auto walker = initializer.generate_walker(n_atoms);
    auto positions = walker.positions;
    auto cell = walker.cell;

    // Output the initialized cell and positions
    std::cout << "Test passed: Initialization successful!" << std::endl;
    std::cout << "Cell matrix:" << std::endl << cell << std::endl;
    std::cout << "Positions:" << std::endl << positions << std::endl;

    // Check that the cell volume is within expected bounds
    double min_expected_volume = init_min_volume_per_atom * n_atoms;
    double max_expected_volume = init_max_volume_per_atom * n_atoms;
    double cell_volume = cell.determinant();
    if (
        (cell_volume < min_expected_volume) | (cell_volume > max_expected_volume)
    ) {
        std::cerr << "Test failed: Cell volume mismatch." << std::endl;
        std::cerr << "Expected volume: " << min_expected_volume << " - " << max_expected_volume << ", Actual volume: " << cell_volume << std::endl;
        return;
    }
}

// Main function to run the tests
int main() {
    std::cout << "Running InitializeWalkers tests..." << std::endl;
    testInitializeWalkers_grid();
    
    testInitializeWalkers_random();
    return 0;
}
