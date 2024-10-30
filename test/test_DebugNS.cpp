#include "DebugNS.hpp"
#include <iostream>
#include <fstream>
#include <string>
#include <cassert>
#include <Eigen/Dense>
#include <random>

std::vector<int> create_walk_indices(int N, int M) {
    std::vector<int> result;
    result.reserve(N);  // Reserve space for N elements

    // Random number generator
    std::random_device rd;
    std::mt19937 gen(rd());  // Seed with random_device for different results each run
    std::uniform_int_distribution<> dist(0, M);  // Range [0, M]

    for (int i = 0; i < N; ++i) {
        result.push_back(dist(gen));
    }

    return result;
}

std::vector<std::string> generate_random_strings(int N) {
    std::vector<std::string> choices = {"vol", "swe", "str", "she"};
    std::vector<std::string> result;
    result.reserve(N);

    // Random number generator for selecting an index in `choices`
    std::random_device rd;
    std::mt19937 gen(rd());  // Seed with random_device for different results each run
    std::uniform_int_distribution<> dist(0, choices.size() - 1);

    for (int i = 0; i < N; ++i) {
        result.push_back(choices[dist(gen)]);
    }

    return result;
}


std::vector<Eigen::VectorXd> generate_step_sizes(
    int n_parallel, int n_steps
) {
    std::vector<Eigen::VectorXd> step_sizes;
    step_sizes.reserve(n_parallel);

    // Random number generator setup
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dist(0.0, 1.0);

    // Generate n_parallel VectorXds, each of length n_steps
    for (int i = 0; i < n_parallel; ++i) {
        Eigen::VectorXd step_size(n_steps);
        
        // Populate each step in the VectorXd with a random value
        for (int j = 0; j < n_steps; ++j) {
            step_size(j) = dist(gen);
        }

        step_sizes.push_back(step_size);
    }

    return step_sizes;
}

std::vector<WalkerConfig> generate_walkers(int n_walkers, int num_atoms) {
    std::vector<WalkerConfig> walkers;
    walkers.reserve(n_walkers);

    // Random number generators
    std::random_device rd;
    std::mt19937 gen(rd()); // Mersenne Twister RNG
    std::uniform_real_distribution<> pos_dist(-10.0, 10.0);  // Range for position values
    std::uniform_real_distribution<> energy_dist(0.0, 100.0); // Range for energy values

    // Generate n_walkers WalkerConfig instances
    for (int i = 0; i < n_walkers; ++i) {
        // Create random positions matrix (num_atoms x 3) and random cell matrix (3x3)
        Eigen::MatrixXd positions(num_atoms, 3);
        Eigen::Matrix3d cell;

        // Fill positions matrix with random values
        for (int row = 0; row < positions.rows(); ++row) {
            for (int col = 0; col < positions.cols(); ++col) {
                positions(row, col) = pos_dist(gen);
            }
        }

        // Fill cell matrix with random values
        for (int row = 0; row < cell.rows(); ++row) {
            for (int col = 0; col < cell.cols(); ++col) {
                cell(row, col) = pos_dist(gen);
            }
        }

        // Generate a random energy value
        double energy = energy_dist(gen);

        // Create and add WalkerConfig instance to the vector
        walkers.emplace_back(positions, cell, energy);
    }

    return walkers;
}

void test_print_walker_indices() {
    // Test parameters
    std::string filename = "kek.lel";
    std::string filename_extended = "";
    int n_walkers = 10;
    int n_parallel = 3;
    int n_walklength = 10;
    int width = 6;
    auto walkers = generate_walkers(n_walkers, 4);

    // Create an instance of DebugNS
    DebugNS debugger(filename, filename_extended, n_walkers, width, n_walklength);

    // Call the method to print walker indices
    debugger.print_walker_indices(0);
    debugger.print_walker_quantities(walkers);

    auto walk_indices = create_walk_indices(n_parallel, n_walkers - 1);


    std::vector<std::vector<string>> step_sequences;
    for (int i = 0; i < n_parallel; i++) {
        step_sequences.push_back(
            generate_random_strings(n_walklength)
        );
    }

    debugger.print_random_walks(walk_indices, step_sequences);

    auto step_sizes = generate_step_sizes(n_parallel, 2);

    std::vector<std::string> names;
    names.push_back("vol");
    names.push_back("swe");

    debugger.print_walk_property(walk_indices, step_sizes, names);


}

int main() {
    test_print_walker_indices();
    return 0;
}
