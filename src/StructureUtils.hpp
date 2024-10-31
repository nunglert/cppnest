#ifndef StructureUtils_HPP
#define StructureUtils_HPP

#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <algorithm>
#include <memory>
#include <fstream>
#include <Eigen/Dense>
#include <Eigen/Core>
#include <functional>
#include <optional>
#include <iomanip>
#include <tuple>
// #include "NestedSampling.hpp"

using namespace std;
using namespace Eigen;


double get_volume(const Eigen::Matrix3d& cell) {
    return cell.determinant();  // Eigen computes the determinant directly
}

Eigen::MatrixXd get_new_cell_positions(
    const Eigen::Matrix3d& new_cell, 
    const Eigen::Matrix3d& old_cell, 
    const Eigen::MatrixXd& positions
) {
    // Solve for the transformation matrix M
    Eigen::Matrix3d M = old_cell.inverse() * new_cell;

    // Scale the positions to the new cell
    Eigen::MatrixXd new_positions = positions * M;

    return new_positions;
}

double min_aspect_ratio(
    const Eigen::Matrix3d& cell,
    // double vol,
    bool is_2d = false
) {
    auto vol  = cell.determinant();
    // Compute cross products
    Eigen::Vector3d cross1 = cell.row(1).cross(cell.row(2));
    Eigen::Vector3d cross2 = cell.row(2).cross(cell.row(0));
    Eigen::Vector3d cross3 = cell.row(0).cross(cell.row(1));

    // Normalize the cross products
    cross1.normalize();
    cross2.normalize();
    cross3.normalize();

    // Calculate side aspects
    Eigen::Vector3d side_aspects;
    side_aspects(0) = std::abs(cross1.dot(cell.row(0))) / std::pow(vol, 1.0 / 3.0);
    side_aspects(1) = std::abs(cross2.dot(cell.row(1))) / std::pow(vol, 1.0 / 3.0);
    side_aspects(2) = std::abs(cross3.dot(cell.row(2))) / std::pow(vol, 1.0 / 3.0);

    // Return the minimum aspect ratio, conditionally handling the 2D case
    return is_2d ? side_aspects.head<2>().minCoeff() : side_aspects.minCoeff();
}


class WalkerConfig {
public:
    Eigen::MatrixXd positions;
    Eigen::Matrix3d cell;
    double energy = numeric_limits<double>::infinity();
    double volume = 0.;

    WalkerConfig(const MatrixXd& pos, const Matrix3d& cell)
        : positions(pos), cell(cell) {
            // cout << "walker constructor called" << endl;
        }

    WalkerConfig(const MatrixXd& pos, const Matrix3d& cell, double energy)
        : positions(pos), cell(cell), energy(energy) {
            // cout << "walker constructor called" << endl;
        }

    WalkerConfig(const MatrixXd& pos, const Matrix3d& cell, double energy, double volume)
        : positions(pos), cell(cell), energy(energy), volume(volume) {
            // cout << "walker constructor called" << endl;
        }

    // Copy constructor
    WalkerConfig(const WalkerConfig& other)
        : positions(other.positions), cell(other.cell), energy(other.energy), volume(other.volume) {
            // cout << "walker copy constructor called" << endl;
        }

    // Copy assignment constructor
    WalkerConfig& operator=(const WalkerConfig& other) {
        // Check for self-assignment (a = a)
        if (this == &other) {
            return *this;  // Return *this to allow chained assignments
        }

        // Perform a deep copy of the fields
        positions = other.positions;
        cell = other.cell;
        energy = other.energy;
        volume = other.volume;

        return *this;  // Return *this to allow chained assignments
    }

    // Move constructor
    WalkerConfig(WalkerConfig&& other) noexcept
        : positions(std::move(other.positions)),  // Transfer ownership of resources
          cell(std::move(other.cell)),
          energy(other.energy),
          volume(other.volume) {
        // Reset moved-from object to a valid but neutral state
        other.energy = std::numeric_limits<double>::infinity();
        other.volume = 0.0;
    }

    // Move assignment operator
    WalkerConfig& operator=(WalkerConfig&& other) noexcept {
        if (this != &other) {  // Avoid self-assignment
            positions = std::move(other.positions);  // Transfer ownership
            cell = std::move(other.cell);
            energy = other.energy;
            volume = other.volume;

            // Reset the moved-from object to a safe state
            other.energy = std::numeric_limits<double>::infinity();
            other.volume = 0.0;
        }
        return *this;
    }

    // Comparison operator
    bool operator==(const WalkerConfig& other) const {
        return positions.isApprox(other.positions) &&
               cell.isApprox(other.cell) &&
               energy == other.energy &&
               volume == other.volume;
    }

    bool operator!=(const WalkerConfig& other) const {
        return !(*this == other);
    }

};


#endif // StructureUtils_HPP
