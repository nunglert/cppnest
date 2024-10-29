#ifndef DebugNS_HPP
#define DebugNS_HPP

#include <functional>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <bitset>
#include <numeric>
#include <cstring>
#include <vector>
#include <filesystem>
#include "Logger.hpp"
#include "StructureUtils.hpp"

namespace fs = std::filesystem;

std::string create_centered_x(std::string symb, int total_width) {
    if (total_width < 1) {
        return "";  // Return an empty string if the total width is too small
    }
    
    int left_spaces = (total_width - symb.size()) / 2;
    int right_spaces = total_width - left_spaces - symb.size();
    
    return std::string(left_spaces, ' ') + symb + std::string(right_spaces, ' ');
}

std::string hash_double(double value, int hash_length) {
    std::size_t hash_value = std::hash<double>{}(value);

    // Convert the hash value to a hex string
    std::stringstream ss;
    ss << std::hex << std::setw(8) << std::setfill('0') << (hash_value & 0xFFFFFFFF);

    // Take only the first 4 characters for a 4-character hash
    std::string hash_str = ss.str().substr(0, hash_length);
    return hash_str;
}

// Hash function for Eigen::Matrix3d
std::size_t hash_Matrix3d(const Eigen::Matrix3d& matrix) {
    std::size_t seed = 0;
    std::hash<double> hasher;

    for (int i = 0; i < matrix.rows(); ++i) {
        for (int j = 0; j < matrix.cols(); ++j) {
            seed ^= hasher(matrix(i, j)) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
        }
    }
    return seed;
}

// Hash function for Eigen::MatrixXd
std::size_t hash_MatrixXd(const Eigen::MatrixXd& matrix) {
    std::size_t seed = 0;
    std::hash<double> hasher;
    std::hash<int> int_hasher;

    // Hash dimensions to distinguish matrices of different sizes
    seed ^= int_hasher(matrix.rows()) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
    seed ^= int_hasher(matrix.cols()) + 0x9e3779b9 + (seed << 6) + (seed >> 2);

    for (int i = 0; i < matrix.rows(); ++i) {
        for (int j = 0; j < matrix.cols(); ++j) {
            seed ^= hasher(matrix(i, j)) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
        }
    }
    return seed;
}

std::string hash_to_fixed_length_string(std::size_t hash_value, std::size_t length) {
    std::stringstream ss;
    ss << std::hex << hash_value;

    std::string hash_str = ss.str();
    if (hash_str.size() > length) {
        // Truncate if the hash string is longer than the requested length
        hash_str = hash_str.substr(0, length);
    } else if (hash_str.size() < length) {
        // Repeat or pad if the hash string is shorter
        hash_str.append(length - hash_str.size(), '0');  // Pad with zeros
    }

    return hash_str;
}

class DebugNS {
public:  
    Logger file_;
    Logger file_extended_;
    int n_walkers;
    int width;
    int n_walklength;

    DebugNS(
        const std::string& filename,
        const std::string& filename_extended,
        int n_walkers,
        int width,
        int n_walklength
    )
    : 
    file_(filename), 
    file_extended_(filename_extended), 
    n_walkers(n_walkers), 
    width(width), 
    n_walklength(n_walklength)
    {
        if (filename == "" && filename_extended == "") {
            throw runtime_error("Can not print both extended and short to stdout!");
        }
    }

    DebugNS() = default;  // Use default values for member variables

    // Move Constructor
    DebugNS(DebugNS&& other) noexcept
        : file_(std::move(other.file_)),
          file_extended_(std::move(other.file_extended_)),
          n_walkers(other.n_walkers),
          width(other.width),
          n_walklength(other.n_walklength) {
        // Reset other’s primitive members to safe values
        other.n_walkers = 0;
        other.width = 0;
        other.n_walklength = 0;
    }

    // Move Assignment Operator
    DebugNS& operator=(DebugNS&& other) noexcept {
        if (this != &other) {  // Self-assignment check
            file_ = std::move(other.file_);
            file_extended_ = std::move(other.file_extended_);
            n_walkers = other.n_walkers;
            width = other.width;
            n_walklength = other.n_walklength;

            // Reset other’s primitive members to safe values
            other.n_walkers = 0;
            other.width = 0;
            other.n_walklength = 0;
        }
        return *this;
    }


    template<typename T>
    void print_quantity(Logger &log, T quantity, std::string label = "") {
        log << std::left << std::setw(width) << label;
        for (int i = 0; i < n_walkers; i++) {
            log << std::left << std::setw(width) << quantity[i];
        }
        log << newline;
    }

    void print_walker_indices() {
        std::vector<int> range(n_walkers);  // 6 elements from 0 to 5
        std::iota(range.begin(), range.end(), 0);
        print_quantity(file_, range, "ind");
        print_quantity(file_extended_, range, "ind");
    }

    void print_walker_quantities(std::vector<WalkerConfig> &walkers) {
        print_walker_indices();
        std::vector<std::string> energy_hashes;
        std::vector<std::string> positions_hashes;
        std::vector<std::string> cell_hashes;
        auto hash_width = width - 2;
        for (int i = 0; i < n_walkers; i++) {
            auto w = walkers[i];
            energy_hashes.push_back(
                hash_double(walkers[i].energy, hash_width)
            );
            auto phash = hash_MatrixXd(w.positions);
            positions_hashes.push_back(
                hash_to_fixed_length_string(phash, hash_width)
            );
            auto chash = hash_Matrix3d(w.cell);
            cell_hashes.push_back(
                hash_to_fixed_length_string(chash, hash_width)
            );
        }
        print_quantity(file_, energy_hashes, "en");
        print_quantity(file_, positions_hashes, "pos");
        print_quantity(file_, cell_hashes, "cell");
        print_quantity(file_extended_, energy_hashes, "en");
        print_quantity(file_extended_, positions_hashes, "pos");
        print_quantity(file_extended_, cell_hashes, "cell");
    }

    void print_random_walks_short(std::vector<int> walk_indices) {
        std::vector<std::string> walks;
        for (int i = 0; i < n_walkers; i++) {
            if (
                std::find(walk_indices.begin(), walk_indices.end(), i) != walk_indices.end()
            ) {
                walks.push_back(create_centered_x("X", width));
            } else {
                walks.push_back("");
            }
        }
        print_quantity(file_, walks, "walk");
    }

    void print_random_walks_extended(
        std::vector<int> walk_indices, 
        std::vector<std::vector<string>> step_sequences
    ) {
        file_extended_<< "walk targets ";
        for (auto el : walk_indices) {
            file_extended_<< el << " ";
        }
        file_extended_<< newline;

        for (int j = 0; j < n_walklength; j++) {
            int k = 0;
            std::vector<std::string> walks;
            for (int i = 0; i < n_walkers; i++) {
                if (
                    std::find(walk_indices.begin(), walk_indices.end(), i) != walk_indices.end()
                ) {
                    walks.push_back(
                        create_centered_x(
                            step_sequences[k][j].substr(0, 3), 
                            width
                        )
                    );
                    k += 1;
                } else {
                    walks.push_back(" ");
                }
            }
            print_quantity(file_extended_, walks, "walk");
        }
    }

    void print_random_walks(
        std::vector<int> walk_indices, 
        std::vector<std::vector<string>> step_sequences
    ) { 
        print_random_walks_short(walk_indices);
        print_random_walks_extended(walk_indices, step_sequences);
    }




};

#endif // DebugNS_HPP