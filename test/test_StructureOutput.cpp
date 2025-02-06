#include <iostream>
#include <Eigen/Dense>
#include "StructureOutput.hpp"


#define ASSERT(condition, message) \
    do { \
        if (!(condition)) { \
            std::cerr << "Assertion failed: " << (message) << "\n"; \
            std::abort(); \
        } \
    } while (0)


// Helper function to create a test WalkerConfig.
WalkerConfig CreateTestWalkerConfig() {
    Eigen::MatrixXd positions(2, 3);
    positions << 1.0, 2.0, 3.0,
                 4.0, 5.0, 6.0;
    Eigen::Matrix3d cell;
    cell << 1.0, 2.0, 2.0,
            0.0, 1.0, 0.5,
            0.0, 0.0, 1.0;
    double energy = 10.0;
    return WalkerConfig{positions, cell, energy};
}

// Function to verify if the file content matches expectations
void verifyFileContent(const std::string& filename, int expected_lines) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Failed to open file: " + filename);
    }

    std::string line;
    int line_count = 0;
    while (std::getline(file, line)) {
        line_count++;
        std::cout << line << std::endl; // Display the file content for verification
    }

    file.close();

    // Check if the file has the expected number of lines (header + iteration data)
    assert(line_count == expected_lines);
    std::cout << "File content verification passed!" << std::endl;
}

void testEnergiesFileHandler() {
    // Define test parameters
    std::string test_filename = "test_output_data.txt";
    int n_walkers = 50;
    int n_cull = 5;
    int n_atoms = 20;
    bool flat_V_prior = false;
    int n_iterations = 5; // Number of iterations to simulate

    // Initialize the output handler with the test parameters
    EnergiesFileHandler output_handler(test_filename, n_walkers, n_cull, n_atoms, flat_V_prior);

    // Simulate iterations and write data
    for (int iteration = 0; iteration < n_iterations; ++iteration) {
        double sample_energy = 100.0 - iteration * 0.5;  // Example energy value
        double sample_volume = 50.0 + iteration * 0.2;   // Example volume value

        // Write iteration data to file
        output_handler.writeIterationData(iteration, sample_energy, sample_volume);
    }

    // Verify that the file contains the expected content
    int expected_lines = 1 + n_iterations; // Header line + column header + iteration lines
    verifyFileContent(test_filename, expected_lines);
}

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
    Eigen::MatrixXd positions(8, 3); 
    positions << 0.74029780, 1.55277327, 3.61056249,
            0.00000000, 1.55057294, 0.00000000,
            0.74029780, 3.10334622, 4.37018639,
            -0.00000000, 2.58722202, 0.00000000,
            0.74029780, 0.51612420, 3.61056249,
            1.48059560, 2.06889748, 0.75962390,
            2.22089341, 3.10334622, 0.44389694,
            -0.00000000,-0.00000000, 4.05445943;

    Eigen::MatrixXd cell(3, 3);
    cell << 1.4805956067935, 2.0688974790913504, 0.0, 
            0.0, 2.0688974790913504, 2.40704166254375, 
            1.4805956067935, 0.0, 2.40704166254375;

    double energy = -62.013516137477865;

    // Create a WalkerConfig object
    WalkerConfig walker(positions, cell);
    walker.energy = energy;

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


void testSaveAndLoadMultipleConfigs() {
    std::string filename = "test_multiple_configs.txt";
    StructureOutput output(filename);

    std::vector<WalkerConfig> walkers = {
        CreateTestWalkerConfig(), 
        CreateTestWalkerConfig()
    };
    output.saveWalkerConfigs(walkers, filename);

    std::vector<WalkerConfig> loadedConfigs = loadWalkerConfigs(filename);

    assert(loadedConfigs.size() == walkers.size());
    for (size_t i = 0; i < walkers.size(); ++i) {
        assert(loadedConfigs[i].positions.isApprox(walkers[i].positions));
        assert(loadedConfigs[i].cell.isApprox(walkers[i].cell));
        assert(loadedConfigs[i].energy == walkers[i].energy);
    }

    std::cout << "testSaveAndLoadMultipleConfigs passed." << std::endl;

    // Clean up
    // std::remove(filename.c_str());
}


void testAppendMode() {
    std::string filename = "test_append_mode.txt";
    StructureOutput output(filename);

    // Save two configurations without append (overwrite).
    std::vector<WalkerConfig> walkers = {CreateTestWalkerConfig(), CreateTestWalkerConfig()};
    output.saveWalkerConfigs(walkers, filename, /*append=*/false);

    // Save another configuration with append mode.
    WalkerConfig additionalWalker = CreateTestWalkerConfig();
    output.saveWalkerConfig(additionalWalker, filename, /*append=*/true);

    std::vector<WalkerConfig> loadedConfigs = loadWalkerConfigs(filename);

    assert(loadedConfigs.size() == 3);  // Expect 2 initial + 1 appended.
    assert(loadedConfigs[0].positions.isApprox(walkers[0].positions));
    assert(loadedConfigs[1].positions.isApprox(walkers[1].positions));
    assert(loadedConfigs[2].positions.isApprox(additionalWalker.positions));

    additionalWalker = CreateTestWalkerConfig();
    output.saveWalkerConfig(additionalWalker, filename, /*append=*/false);
    loadedConfigs = loadWalkerConfigs(filename);
    assert(loadedConfigs.size() == 1);  // Expect 2 initial + 1 appended.

    std::vector<WalkerConfig> new_walkers = {CreateTestWalkerConfig(), CreateTestWalkerConfig()};
    output.saveWalkerConfigs(new_walkers, filename, /*append=*/false);
    loadedConfigs = loadWalkerConfigs(filename);
    // std::cout << "Loaded: " << loadedConfigs.size() << std::endl;
    assert(loadedConfigs.size() == new_walkers.size());


    std::cout << "testAppendMode passed." << std::endl;

    // Clean up
    std::remove(filename.c_str());
}

int main() {
    testEnergiesFileHandler();

    testSaveAndLoad();

    testSaveWalker();

    testSaveAndLoadMultipleConfigs();
    
    testAppendMode();
    
    return 0;
}
