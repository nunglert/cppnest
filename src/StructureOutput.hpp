#ifndef STRUCTURE_OUTPUT_HPP
#define STRUCTURE_OUTPUT_HPP

#include <iostream>
#include <fstream>
#include <vector>
#include <Eigen/Dense>
#include <optional>
#include <string>
#include <stdexcept>
#include <iomanip>
#include "StructureUtils.hpp"

class EnergiesFileHandler {
public:
    std::string filename_;
    std::ofstream file_;

    // Constructor with file name and header variables
    EnergiesFileHandler(
        const std::string& filename,
        int n_walkers,
        int n_cull,
        int n_atoms,
        bool flat_V_prior
    )
        : filename_(filename),
          file_(filename, std::ios::out)
    {
        if (!file_.is_open()) {
            throw std::runtime_error("Failed to open file: " + filename_);
        }

        // Write the header line to the file
        file_ << n_walkers
              << " " << n_cull
              << " " << (n_atoms * 3)
              << " " << (flat_V_prior ? "true" : "false")
              << " " << n_atoms
              << endl;

        file_.flush(); // Ensure the header is written immediately
    }

    // Destructor to close the file
    ~EnergiesFileHandler() {
        if (file_.is_open()) {
            file_.close();
        }
    }

    // Function to write a line of data (iteration index, sample energy, sample volume)
    void writeIterationData(int iteration_index, double sample_energy, double sample_volume) {
        if (!file_.is_open()) {
            throw std::runtime_error("File not open: " + filename_);
        }

        // Write the iteration data to the file with fixed-width formatting
        file_ << std::left << std::setw(15) << iteration_index
              << std::setw(20) << std::fixed << std::setprecision(12) << sample_energy
              << std::setw(20) << sample_volume << "\n";
        file_.flush(); // Flush to ensure data is written immediately
    }
};

class StructureOutput {
public:
    // Constructor
    StructureOutput(const std::string& filename) : filename_(filename) {
        // Open the file in overwrite mode to clear previous content
        std::ofstream file(filename_, std::ios::trunc);
        if (!file.is_open()) {
            std::cerr << "Error opening file for writing: " << filename_ << std::endl;
        }
        file.close();
    }

    // Save a configuration to the file
    void saveConfiguration(
        const Eigen::MatrixXd& positions,
        const Eigen::Matrix3d& cell,
        double energy,
        const std::optional<Eigen::VectorXd> scalars = std::nullopt,
        const std::optional<Eigen::MatrixXd> other_matrices = std::nullopt,
        const std::optional<std::string> filename = std::nullopt
    );

    // Load a configuration from the file
    bool loadConfiguration(
        Eigen::MatrixXd& positions,
        Eigen::Matrix3d& cell,
        double& energy,
        std::optional<Eigen::VectorXd>scalars = std::nullopt,
        std::optional<Eigen::MatrixXd>other_matrices = std::nullopt
    );

    // Save WalkerConfig to the file using saveConfiguration
    void saveWalkerConfig(const WalkerConfig& walker, const std::optional<std::string> filename = std::nullopt);

    void saveWalkerConfigs(const std::vector<WalkerConfig>& walkers, std::string filename);

private:
    std::string filename_;
};


void StructureOutput::saveConfiguration(
    const Eigen::MatrixXd& positions,
    const Eigen::Matrix3d& cell,
    double energy,
    const std::optional<Eigen::VectorXd> scalars,
    const std::optional<Eigen::MatrixXd> other_matrices,
    const std::optional<std::string> filename
) {
    // Determine the file to use
    const std::string& file_to_use = filename.value_or(filename_);

    // Open the file in append mode
    std::ofstream file(file_to_use, std::ios::app);
    if (!file.is_open()) {
        std::cerr << "Error opening file for appending: " << file_to_use << std::endl;
        return;
    }

    // Save positions
    file << "Positions\n";
    file << positions.rows() << " " << positions.cols() << "\n";
    file << positions << "\n";

    // Save cell
    file << "Cell\n";
    file << cell << "\n";

    // Save energy
    file << "Energy\n";
    file << energy << "\n";

    // Save optional scalars
    if (scalars) {
        file << "Scalars\n";
        file << scalars->size() << "\n";
        file << *scalars << "\n";
    }

    // Save optional matrices
    if (other_matrices) {
        file << "OtherMatrices\n";
        file << other_matrices->rows() << " " << other_matrices->cols() << "\n";
        file << *other_matrices << "\n";
    }

    file.close();
}


// Load a configuration from the file
bool StructureOutput::loadConfiguration(
    Eigen::MatrixXd& positions,
    Eigen::Matrix3d& cell,
    double& energy,
    std::optional<Eigen::VectorXd>scalars,
    std::optional<Eigen::MatrixXd>other_matrices
) {
    std::ifstream file(filename_);
    if (!file.is_open()) {
        std::cerr << "Error opening file for reading: " << filename_ << std::endl;
        return false;
    }

    std::string header;
    int rows, cols;

    // Load positions
    file >> header;
    if (header == "Positions") {
        file >> rows >> cols;
        positions.resize(rows, cols);
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                file >> positions(i, j);
            }
        }
    }

    // Load cell
    file >> header;
    if (header == "Cell") {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                file >> cell(i, j);
            }
        }
    }

    // Load energy
    file >> header;
    if (header == "Energy") {
        file >> energy;
    }

    // Load optional scalars
    if (file >> header && header == "Scalars") {
        file >> rows;
        Eigen::VectorXd loaded_scalars(rows);
        for (int i = 0; i < rows; ++i) {
            file >> loaded_scalars(i);
        }
        scalars = loaded_scalars;
    }

    // Load optional matrices
    if (file >> header && header == "OtherMatrices") {
        file >> rows >> cols;
        Eigen::MatrixXd loaded_matrices(rows, cols);
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                file >> loaded_matrices(i, j);
            }
        }
        other_matrices = loaded_matrices;
    }

    file.close();
    return true;
}

// Implementation of saveWalkerConfig
void StructureOutput::saveWalkerConfig(const WalkerConfig& walker, const std::optional<std::string> filename) {
    // Use the existing saveConfiguration function with the optional filename
    saveConfiguration(walker.positions, walker.cell, walker.energy, std::nullopt, std::nullopt, filename);
}

// Implementation of saveWalkerConfig
void StructureOutput::saveWalkerConfigs(
    const std::vector<WalkerConfig>& walkers, 
    std::string filename
) {
    for (auto w : walkers) {
        saveWalkerConfig(w, filename);
    }
}

#endif // STRUCTURE_OUTPUT_HPP
