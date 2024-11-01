#ifndef DebugNS_HPP
#define DebugNS_HPP

#include <algorithm>
#include <functional>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <sstream>
#include <bitset>
#include <numeric>
#include <cstring>
#include <vector>
#include <filesystem>
#include "Logger.hpp"
#include "StructureUtils.hpp"

namespace fs = std::filesystem;

std::string create_centered_x(
    std::string symb, 
    int total_width,
    char spacing_symbol = ' '
) {
    if (total_width < 1) {
        return "";  // Return an empty string if the total width is too small
    }
    
    int left_spaces = (total_width - symb.size()) / 2;
    int right_spaces = total_width - left_spaces - symb.size();
    
    return std::string(left_spaces, spacing_symbol) + symb + std::string(right_spaces, spacing_symbol);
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


std::vector<std::string> get_relative_energy_strings(
    const std::vector<WalkerConfig>& configs, 
    int precision
) {
    // Step 1: Extract energies from WalkerConfigs
    std::vector<double> energies;
    energies.reserve(configs.size());
    
    for (const auto& config : configs) {
        energies.push_back(config.energy);
    }

    // Step 2: Find the minimum energy
    double max_energy = *std::max_element(energies.begin(), energies.end());

    // Step 3: Compute relative energies and format them as strings
    std::vector<std::string> relative_energy_strings;
    relative_energy_strings.reserve(energies.size());

    for (double energy : energies) {
        double relative_energy = std::abs(energy - max_energy);
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(precision) << relative_energy;  // Set precision for output
        relative_energy_strings.push_back(oss.str());
    }

    return relative_energy_strings;
}

std::string format_double(double value, unsigned int width) {
    std::stringstream ss;
    ss << std::fixed << std::setprecision(width - 2) << std::setw(width) << std::setfill(' ') << value;
    std::string result = ss.str();

    // If the result is longer than the specified width, truncate it
    if (result.length() > width) {
        result = result.substr(0, width);
    }
    return result;
}


std::vector<Eigen::VectorXd> initializeWithZeros(
    const std::vector<Eigen::VectorXd>& reference
) {
    std::vector<Eigen::VectorXd> tried_prev;
    tried_prev.reserve(reference.size());

    // Iterate over each VectorXd in the reference and create zero-initialized vectors of the same size
    for (const auto& vec : reference) {
        tried_prev.emplace_back(Eigen::VectorXd::Zero(vec.size()));
    }

    return tried_prev;
}

std::vector<Eigen::VectorXd> subtractVectors(const std::vector<Eigen::VectorXd>& vec_a, const std::vector<Eigen::VectorXd>& vec_b) {
    // Ensure both vectors have the same number of elements
    if (vec_a.size() != vec_b.size()) {
        throw std::invalid_argument("Vectors must have the same number of elements.");
    }

    std::vector<Eigen::VectorXd> result;
    result.reserve(vec_a.size());

    // Subtract each corresponding Eigen::VectorXd
    for (size_t i = 0; i < vec_a.size(); ++i) {
        if (vec_a[i].size() != vec_b[i].size()) {
            throw std::invalid_argument("All corresponding VectorXd elements must have the same size.");
        }
        result.push_back(vec_a[i] - vec_b[i]);  // Element-wise subtraction
    }

    return result;
}

class DebugNS {
public:  
    Logger file_;
    Logger file_extended_;
    int n_walkers;
    int width;
    int n_walklength;
    // std::vector<VectorXd> tried_prev;
    // std::vector<VectorXd> acc_prev;
    int iteration = 0;
    Eigen::MatrixXd ss;
    Eigen::MatrixXd acc;
    Eigen::MatrixXd tried;

    DebugNS(
        const std::string& filename,
        const std::string& filename_extended,
        int n_walkers,
        int width,
        int n_walklength,
        int n_steps,
        int n_parallel
    )
    : 
    file_(filename), 
    file_extended_(filename_extended), 
    n_walkers(n_walkers), 
    width(width), 
    n_walklength(n_walklength),
    ss(n_parallel, n_steps),
    acc(n_parallel, n_steps),
    tried(n_parallel, n_steps)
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

    void flush() {
        file_extended_.flush();
        file_.flush();
    }

    void print_iteration(Logger &log, int i_ns_step) {
        log << create_centered_x(to_string(i_ns_step), width * (n_walkers + 1), '-') << newline;
        iteration += 1;
    }

    template<typename T>
    void print_quantity(Logger &log, T quantity, std::string label = "") {
        log << std::left << std::setw(width + 5) << label;
        for (int i = 0; i < n_walkers; i++) {
            log << std::left << std::setw(width) << quantity[i];
        }
        log << newline;
    }

    void print_walker_indices(int i_ns_step) {
        print_iteration(file_, i_ns_step);
        print_iteration(file_extended_, i_ns_step);
        std::vector<int> range(n_walkers);  // 6 elements from 0 to 5
        std::iota(range.begin(), range.end(), 0);
        print_quantity(file_, range, "ind");
        print_quantity(file_extended_, range, "ind");
        flush();
    }

    void print_walker_quantities(std::vector<WalkerConfig> &walkers) {
        std::vector<std::string> energy_hashes;
        std::vector<std::string> positions_hashes;
        std::vector<std::string> cell_hashes;
        auto hash_width = width - 2;
        // Need -2 here fur X. of a floating point number
        auto rel_energies = get_relative_energy_strings(walkers, hash_width - 2);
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
        print_quantity(file_, rel_energies, "Erel");
        print_quantity(file_, energy_hashes, "E");
        print_quantity(file_, positions_hashes, "pos");
        print_quantity(file_, cell_hashes, "cell");
        print_quantity(file_extended_, rel_energies, "Erel");
        print_quantity(file_extended_, energy_hashes, "E");
        print_quantity(file_extended_, positions_hashes, "pos");
        print_quantity(file_extended_, cell_hashes, "cell");
        flush();
    }

    void print_random_walks_short(std::vector<int> walk_indices) {
        print_walk_indices(file_, walk_indices);
        std::vector<std::string> walks;
        for (int i = 0; i < n_walkers; i++) {
            if (
                std::find(walk_indices.begin(), walk_indices.end(), i) != walk_indices.end()
            ) {
                if (i == walk_indices.back()) {
                    walks.push_back(create_centered_x("O", width));
                } else {
                    walks.push_back(create_centered_x("X", width));
                }
            } else {
                walks.push_back("");
            }
        }
        print_quantity(file_, walks, "walk");
        flush();
    }

    void print_walk_indices(
        Logger &log,
        std::vector<int>& walk_indices
    ) {
        // std::sort(walk_indices.begin(), walk_indices.end());
        log << "walk targets ";
        for (auto el : walk_indices) {
            log << el << " ";
        }
        log << newline;
        flush();
    }

    void print_random_walks_extended(
        std::vector<int> walk_indices, 
        std::vector<std::vector<string>> step_sequences
    ) {
        print_walk_indices(file_extended_, walk_indices);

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
        flush();
    }

    void print_random_walks(
        std::vector<int> walk_indices, 
        std::vector<std::vector<string>> step_sequences
    ) { 
        print_random_walks_short(walk_indices);
        print_random_walks_extended(walk_indices, step_sequences);
    }

    // walk_property: shape (n_parallel, n_step_types)
    void print_walk_property(
        const std::vector<int>& walk_indices, 
        const Eigen::MatrixXd& walk_property,
        const std::vector<std::string>& step_names,
        const std::string& label = ""
    ) {
        for (int j = 0; j < walk_property.cols(); j++) {
            int k = 0;
            std::vector<std::string> walks;
            for (int i = 0; i < n_walkers; i++) {
                if (
                    std::find(walk_indices.begin(), walk_indices.end(), i) != walk_indices.end()
                ) {
                    walks.push_back(
                        format_double(walk_property(k, j), width - 2)
                    );
                    k += 1;
                } else {
                    walks.push_back(" ");
                }
            }
            auto step_name = step_names[j].substr(0, 3);
            print_quantity(file_extended_, walks, label + step_name);
            print_quantity(file_, walks, label + step_name);
        }
        flush();
    }


    // void print_step_sizes(
    //     std::vector<int> walk_indices, 
    //     std::vector<VectorXd> step_sizes,
    //     std::vector<std::string> step_names
    // ) {
    //     print_walk_property(
    //         walk_indices,
    //         step_sizes,
    //         step_names,
    //         "ss "
    //     );
    // }

    // void print_tried_steps(
    //     std::vector<int> walk_indices, 
    //     std::vector<VectorXd> tried_steps,
    //     std::vector<std::string> step_names
    // ) {
    //     if (iteration == 0) {
    //         tried_prev = initializeWithZeros(tried_steps);
    //     }
    //     auto tried_diff = subtractVectors(tried_steps, tried_prev);

    //     print_walk_property(
    //         walk_indices,
    //         tried_diff,
    //         step_names,
    //         "try "
    //     );
    //     tried_prev = tried
    // }

    // void print_tried_steps(
    //     std::vector<int> walk_indices, 
    //     std::vector<VectorXd> step_sizes,
    //     std::vector<std::string> step_names
    // ) {
    //     if (iteration == 0) {
    //         tried_prev = initializeWithZeros(step_sizes);
    //     }

    //     print_walk_property(
    //         walk_indices,
    //         step_sizes,
    //         step_names,
    //         "try "
    //     );
    // }

};

#endif // DebugNS_HPP