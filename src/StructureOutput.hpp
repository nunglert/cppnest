#ifndef STRUCTURE_OUTPUT_HPP
#define STRUCTURE_OUTPUT_HPP

#include <iostream>
#include <fstream>
#include <vector>
#include <Eigen/Dense>
#include <optional>
#include "StructureUtils.hpp"

class StructureOutput {
public:
    // Constructor
    StructureOutput(const std::string& filename) : filename_(filename) {}

    // Save a configuration to the file
    void saveConfiguration(
        const Eigen::MatrixXd& positions,
        const Eigen::Matrix3d& cell,
        double energy,
        const std::optional<Eigen::VectorXd>scalars = std::nullopt,
        const std::optional<Eigen::MatrixXd>other_matrices = std::nullopt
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
    void saveWalkerConfig(const WalkerConfig& walker);

private:
    std::string filename_;
};


// Save a configuration to the file
void StructureOutput::saveConfiguration(
    const Eigen::MatrixXd& positions,
    const Eigen::Matrix3d& cell,
    double energy,
    const std::optional<Eigen::VectorXd>scalars,
    const std::optional<Eigen::MatrixXd>other_matrices
) {
    std::ofstream file(filename_);
    if (!file.is_open()) {
        std::cerr << "Error opening file for writing: " << filename_ << std::endl;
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
void StructureOutput::saveWalkerConfig(const WalkerConfig& walker) {
    // Use the existing saveConfiguration function
    saveConfiguration(walker.positions, walker.cell, walker.energy);
}

#endif // STRUCTURE_OUTPUT_HPP
