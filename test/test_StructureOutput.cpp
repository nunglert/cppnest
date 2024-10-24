#include <iostream>
#include <Eigen/Dense>
#include "StructureOutput.hpp"

void testSaveAndLoad() {
    // Create some test data
    Eigen::MatrixXd positions(3, 3);
    positions << 0.0, 0.0, 0.0,
                 1.0, 1.0, 1.0,
                 2.0, 2.0, 2.0;
    
    Eigen::Matrix3d cell;
    cell << 1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.0, 0.0, 1.0;
    
    double energy = 42.0;
    Eigen::VectorXd scalars(3);
    scalars << 1.1, 2.2, 3.3;

    Eigen::MatrixXd other_matrices(2, 2);
    other_matrices << 1.0, 2.0,
                      3.0, 4.0;

    // Save the data
    StructureOutput manager("test_configuration.txt");
    manager.saveConfiguration(positions, cell, energy, scalars, other_matrices);

    // Load the data
    Eigen::MatrixXd loaded_positions;
    Eigen::Matrix3d loaded_cell;
    double loaded_energy;
    std::optional<Eigen::VectorXd> loaded_scalars;
    std::optional<Eigen::MatrixXd> loaded_other_matrices;

    bool success = manager.loadConfiguration(loaded_positions, loaded_cell, loaded_energy, loaded_scalars, loaded_other_matrices);

    if (success) {
        // Test the loaded data
        std::cout << "Positions:\n" << loaded_positions << "\n";
        std::cout << "Cell:\n" << loaded_cell << "\n";
        std::cout << "Energy: " << loaded_energy << "\n";
        if (loaded_scalars) {
            std::cout << "Scalars:\n" << *loaded_scalars << "\n";
        }
        if (loaded_other_matrices) {
            std::cout << "Other Matrices:\n" << *loaded_other_matrices << "\n";
        }
    } else {
        std::cerr << "Failed to load configuration.\n";
    }
}


void testSaveWalker() {
    // Create some test data for WalkerConfig
    Eigen::MatrixXd positions(3, 3);
    positions << 0.0, 0.0, 0.0,
                 1.0, 1.0, 1.0,
                 2.0, 2.0, 2.0;
    
    Eigen::Matrix3d cell;
    cell << 1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.0, 0.0, 1.0;
    
    double energy = 42.0;

    // Create a WalkerConfig object
    WalkerConfig walker(positions, cell, energy);

    // Create a StructureOutput object with a test filename
    StructureOutput structure_output("test_output.txt");

    // Save the WalkerConfig to the file
    structure_output.saveWalkerConfig(walker);

    // Load the saved configuration to verify
    Eigen::MatrixXd loaded_positions;
    Eigen::Matrix3d loaded_cell;
    double loaded_energy;

    bool success = structure_output.loadConfiguration(loaded_positions, loaded_cell, loaded_energy);

    if (success) {
        // Verify that the saved and loaded configurations match
        if (loaded_positions.isApprox(positions) && loaded_cell.isApprox(cell) && loaded_energy == energy) {
            std::cout << "Test passed: WalkerConfig was saved and loaded successfully.\n";
        } else {
            std::cerr << "Test failed: Data mismatch.\n";
        }
    } else {
        std::cerr << "Test failed: Could not load configuration from file.\n";
    }
}

int main() {
    testSaveAndLoad();

    testSaveWalker();
    
    return 0;
}
