#ifndef WALKER_INITIALIZATION_HPP
#define WALKER_INITIALIZATION_HPP

#include <iostream>
#include <vector>
#include <random>
#include <Eigen/Dense>
#include <algorithm>
#include "RNG.hpp"
#include "StructureUtils.hpp"
#include "WalkerConfig.hpp"

Eigen::MatrixXd fractionalToCartesian(const Eigen::MatrixXd& fractional_positions, const Eigen::Matrix3d& cell) {
    // Convert fractional coordinates to Cartesian coordinates using the cell matrix
    return fractional_positions * cell.transpose();
}

class InitializeWalkersBase {

public:

    InitializeWalkersBase() = default;

    virtual ~InitializeWalkersBase() = default;

    virtual WalkerConfig generate_walker(int n_atoms) = 0;

};

class InitializeWalkers : public InitializeWalkersBase {
public:
    InitializeWalkers(
        RNG& rng_engine, 
        double init_min_volume_per_atom, 
        double init_max_volume_per_atom, 
        double min_distance,
        std::string mode = "grid"
    )
        : 
        init_min_volume_per_atom_(init_min_volume_per_atom),
        init_max_volume_per_atom_(init_max_volume_per_atom),
        min_distance_(min_distance),
        rng_engine(rng_engine),
        mode(mode)
        {

        }

    // Move constructor
    InitializeWalkers(InitializeWalkers&& other) noexcept
        : init_min_volume_per_atom_(other.init_min_volume_per_atom_),
          init_max_volume_per_atom_(other.init_max_volume_per_atom_),
          min_distance_(other.min_distance_),
          rng_engine(other.rng_engine) {}  // Reference remains unchanged

    // Move assignment operator
    InitializeWalkers& operator=(InitializeWalkers&& other) noexcept {
        if (this != &other) {
            init_min_volume_per_atom_ = other.init_min_volume_per_atom_;
            init_max_volume_per_atom_ = other.init_max_volume_per_atom_;
            min_distance_ = other.min_distance_;
            // Note: rng_engine is a reference and remains the same
        }
        return *this;
    }

    // Function to initialize the positions and cell for the simulation box
    WalkerConfig generate_walker(int n_atoms) override {
        // Calculate the cell volume and determine the cell dimensions
        // double cell_volume = init_max_volume_per_atom_ * n_atoms / 2; // why 2 here?
        double cell_volume = rng_engine.random_float_between(
            init_min_volume_per_atom_ * n_atoms, init_max_volume_per_atom_ * n_atoms
        );
        double cell_length = std::cbrt(cell_volume); // Assume a cubic cell for simplicity
        auto cell = Eigen::Matrix3d::Identity() * cell_length; // Create a diagonal cell with equal sides

        Eigen::MatrixXd positions(n_atoms, 3);
        if (mode == "grid") {
            positions = generateGridSimulationBox(cell, n_atoms, min_distance_);
        } else if (mode == "random") {
            positions = rng_engine.random_matrix(n_atoms, 3);
            positions *= cell_length;
        } else {
            throw std::runtime_error("Unknown mode, try grid or random.");
        }

        return WalkerConfig(positions, cell);
    }

private:
    double init_min_volume_per_atom_;
    double init_max_volume_per_atom_;
    double min_distance_;
    RNG& rng_engine;
    std::string mode;

    // Generate positions on a 3D grid with spacing defined by min_distance
    Eigen::MatrixXd generateGridSimulationBox(const Eigen::Matrix3d& cell, int n_atoms, double min_distance) {
        // Get the lengths of the cell vectors
        double a_length = cell.col(0).norm();
        double b_length = cell.col(1).norm();
        double c_length = cell.col(2).norm();

        // Calculate the number of grid points per dimension based on the lengths
        int num_points_a = static_cast<int>(a_length / min_distance);
        int num_points_b = static_cast<int>(b_length / min_distance);
        int num_points_c = static_cast<int>(c_length / min_distance);

        // Generate the 3D grid of fractional positions (0 to 1)
        std::vector<double> grid_positions_a = linspace(min_distance / 2, a_length - min_distance / 2, num_points_a);
        std::vector<double> grid_positions_b = linspace(min_distance / 2, b_length - min_distance / 2, num_points_b);
        std::vector<double> grid_positions_c = linspace(min_distance / 2, c_length - min_distance / 2, num_points_c);

        std::vector<Eigen::Vector3d> grid;
        for (double x : grid_positions_a) {
            for (double y : grid_positions_b) {
                for (double z : grid_positions_c) {
                    grid.emplace_back(x, y, z); // These are fractional coordinates
                }
            }
        }

        // Ensure there are enough grid points to place the atoms
        if (grid.size() < static_cast<size_t>(n_atoms)) {
            throw std::runtime_error("Not enough space in the box to place atoms with the given minimum distance.");
        }

        // Randomly select grid points for atom positions
        rng_engine.shuffle(grid);
        Eigen::MatrixXd fractional_positions(n_atoms, 3);
        for (int i = 0; i < n_atoms; ++i) {
            fractional_positions.row(i) = grid[i]; // Store fractional coordinates
        }

        // Convert fractional coordinates to Cartesian coordinates using the cell matrix
        // Eigen::MatrixXd cartesian_positions = fractionalToCartesian(fractional_positions, cell);

        return fractional_positions;
    }


    // Utility function to create a linearly spaced vector
    std::vector<double> linspace(double start, double end, int num) {
        std::vector<double> result;
        if (num == 0) return result;
        if (num == 1) {
            result.push_back(start);
            return result;
        }

        double step = (end - start) / (num - 1);
        for (int i = 0; i < num; ++i) {
            result.push_back(start + i * step);
        }
        return result;
    }
};



class ToyInitializeWalkers : public InitializeWalkersBase {
private:
    double init_min_volume_per_atom_;
    double init_max_volume_per_atom_;
    RNG& rng_engine;
    
public:
    ToyInitializeWalkers(
        RNG& rng_engine, 
        double init_min_volume_per_atom, 
        double init_max_volume_per_atom
    )
        : 
        init_min_volume_per_atom_(init_min_volume_per_atom),
        init_max_volume_per_atom_(init_max_volume_per_atom),
        rng_engine(rng_engine)
        {

        }

    // Move constructor
    ToyInitializeWalkers(ToyInitializeWalkers&& other) noexcept
        : init_min_volume_per_atom_(other.init_min_volume_per_atom_),
          init_max_volume_per_atom_(other.init_max_volume_per_atom_),
          rng_engine(other.rng_engine) {}  // Reference remains unchanged

    // Move assignment operator
    ToyInitializeWalkers& operator=(ToyInitializeWalkers&& other) noexcept {
        if (this != &other) {
            init_min_volume_per_atom_ = other.init_min_volume_per_atom_;
            init_max_volume_per_atom_ = other.init_max_volume_per_atom_;
            // Note: rng_engine is a reference and remains the same
        }
        return *this;
    }

    WalkerConfig generate_walker(int n_atoms) override {
        // Calculate the cell volume and determine the cell dimensions
        // double cell_volume = init_max_volume_per_atom_ * n_atoms / 2; // why 2 here?
        double cell_volume = rng_engine.random_float_between(
            init_min_volume_per_atom_ * n_atoms, init_max_volume_per_atom_ * n_atoms
        );
        double cell_length = cell_volume;
        Eigen::Matrix3d cell = Eigen::Matrix3d::Identity();
        cell(0,0) = cell_length;

        Eigen::MatrixXd positions(n_atoms, 3);
        positions = rng_engine.random_matrix(n_atoms, 3);
        positions *= cell_length;

        return WalkerConfig(positions, cell);
    }
};

#endif // WALK