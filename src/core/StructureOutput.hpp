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
#include "WalkerConfig.hpp"


class EnergiesFileHandler {
public:
    std::string filename_;
    std::ofstream file_;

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

        file_ << n_walkers
              << " " << n_cull
              << " " << (n_atoms * 3)
              << " " << (flat_V_prior ? "true" : "false")
              << " " << n_atoms
              << std::endl;

        file_.flush();
    }

    ~EnergiesFileHandler() {
        if (file_.is_open()) {
            file_.close();
        }
    }

    void writeIterationData(int iteration_index, double sample_energy, double sample_volume) {
        if (!file_.is_open()) {
            throw std::runtime_error("File not open: " + filename_);
        }

        file_ << std::left << std::setw(15) << iteration_index
              << std::setw(20) << std::fixed << std::setprecision(12) << sample_energy
              << std::setw(20) << sample_volume << "\n";
        file_.flush();
    }
};

class StructureOutput {
public:
    StructureOutput(const std::string& filename) : filename_(filename) {
        std::ofstream file(filename_, std::ios::trunc);
        if (!file.is_open()) {
            std::cerr << "Error opening file for writing: " << filename_ << std::endl;
        }
        file.close();
    }

    void saveConfiguration(
        const Eigen::MatrixXd& positions,
        const Eigen::Matrix3d& cell,
        double energy,
        const std::optional<Eigen::VectorXd> scalars = std::nullopt,
        const std::optional<Eigen::MatrixXd> other_matrices = std::nullopt,
        const std::optional<std::string> filename = std::nullopt,
        bool append = true
    );

    bool loadConfiguration(
        Eigen::MatrixXd& positions,
        Eigen::Matrix3d& cell,
        double& energy,
        std::optional<Eigen::VectorXd>scalars = std::nullopt,
        std::optional<Eigen::MatrixXd>other_matrices = std::nullopt
    );

    void saveWalkerConfig(
        const WalkerConfig& walker, 
        const std::optional<std::string> filename = std::nullopt, 
        bool append = true
    );

    void saveWalkerConfigs(
        const std::vector<WalkerConfig>& walkers, 
        const std::string& filename,
        bool append = true
    );

    // std::vector<WalkerConfig> loadWalkerConfigs();


private:
    std::string filename_;
};

void StructureOutput::saveConfiguration(
    const Eigen::MatrixXd& positions,
    const Eigen::Matrix3d& cell,
    double energy,
    const std::optional<Eigen::VectorXd> scalars,
    const std::optional<Eigen::MatrixXd> other_matrices,
    const std::optional<std::string> filename,
    bool append
) {
    const std::string& file_to_use = filename.value_or(filename_);

    std::ofstream file(file_to_use, append ? std::ios::app : std::ios::out);
    if (!file.is_open()) {
        std::cerr << "Error opening file for writing: " << file_to_use << std::endl;
        return;
    }

    file << std::setprecision(20) << std::scientific;

    file << "Positions\n";
    file << positions.rows() << " " << positions.cols() << "\n";
    file << positions << "\n";

    file << "Cell\n";
    file << cell << "\n";

    file << "Energy\n";
    file << energy << "\n";

    if (scalars) {
        file << "Scalars\n";
        file << scalars->size() << "\n";
        file << *scalars << "\n";
    }

    if (other_matrices) {
        file << "OtherMatrices\n";
        file << other_matrices->rows() << " " << other_matrices->cols() << "\n";
        file << *other_matrices << "\n";
    }

    file.close();
}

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

    file >> header;
    if (header == "Cell") {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                file >> cell(i, j);
            }
        }
    }

    file >> header;
    if (header == "Energy") {
        file >> energy;
    }

    if (file >> header && header == "Scalars") {
        file >> rows;
        Eigen::VectorXd loaded_scalars(rows);
        for (int i = 0; i < rows; ++i) {
            file >> loaded_scalars(i);
        }
        scalars = loaded_scalars;
    }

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

void StructureOutput::saveWalkerConfig(
    const WalkerConfig& walker, 
    const std::optional<std::string> filename, 
    bool append
) {
    saveConfiguration(walker.positions, walker.cell, walker.energy, std::nullopt, std::nullopt, filename, append);
}

void StructureOutput::saveWalkerConfigs(
    const std::vector<WalkerConfig>& walkers, 
    const std::string& filename,
    bool append
) {
    bool first_write = append;  // Determines if we overwrite or append

    for (const auto& w : walkers) {
        saveWalkerConfig(w, filename, first_write);  // Write the first configuration based on the append flag
        first_write = true;  // After the first write, all subsequent writes will append
    }
}


std::vector<WalkerConfig> loadWalkerConfigs(const std::string& filename_) {
    std::vector<WalkerConfig> walker_configs;

    // Open the file for reading
    std::ifstream file(filename_);
    if (!file.is_open()) {
        throw std::runtime_error("Error opening file for reading: " + filename_);
    }

    while (!file.eof()) {
        Eigen::MatrixXd positions;
        Eigen::Matrix3d cell;
        double energy;

        std::string header;
        int rows, cols;

        // Read Positions
        file >> header;
        if (header != "Positions") break;  // Exit if we can't read a valid header
        file >> rows >> cols;
        positions.resize(rows, cols);
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                file >> positions(i, j);
            }
        }

        // Read Cell
        file >> header;
        if (header != "Cell") break;  // Exit if we can't read a valid header
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                file >> cell(i, j);
            }
        }

        // Read Energy
        file >> header;
        if (header != "Energy") break;  // Exit if we can't read a valid header
        file >> energy;

        // Create a WalkerConfig object and populate it
        WalkerConfig walker(
            positions,
            cell,
            energy
        );

        // Add the walker to the vector
        walker_configs.push_back(walker);
    }

    file.close();
    return walker_configs;
}

#endif // STRUCTURE_OUTPUT_HPP
