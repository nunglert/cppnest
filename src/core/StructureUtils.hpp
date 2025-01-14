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
    return std::abs(cell.determinant());  // Eigen computes the determinant directly
}

Eigen::Matrix3d get_cell_transformation(
    const Eigen::Matrix3d& new_cell, 
    const Eigen::Matrix3d& old_cell
) {
    // Solve for the transformation matrix M
    Eigen::Matrix3d trafo = old_cell.inverse() * new_cell;
    return trafo;
}

Eigen::MatrixXd apply_transformation(
    const Eigen::MatrixXd& quantity,
    const Eigen::Matrix3d& transformation
) {
    return quantity * transformation;
}

/**
 * @brief [Short description of what the function does]
 * 
 * [
 * 
 * ]
 * 
 * @param [new_cell] []
 * @param [old_cell] []
 * @param [positions] []
 * @return [Description of the return value.]
 */
Eigen::MatrixXd get_new_cell_positions(
    const Eigen::Matrix3d& new_cell, 
    const Eigen::Matrix3d& old_cell, 
    const Eigen::MatrixXd& positions
) {
    // // Solve for the transformation matrix M
    // Eigen::Matrix3d M = old_cell.inverse() * new_cell;

    // // Scale the positions to the new cell
    // Eigen::MatrixXd new_positions = positions * M;
    auto M = get_cell_transformation(new_cell, old_cell);
    return apply_transformation(positions, M);
}

Eigen::MatrixXd get_scaled_from_cartesian(
    const Eigen::MatrixXd& positions,
    const Eigen::Matrix3d& cell
) {
    return positions * cell.inverse();
}

Eigen::MatrixXd get_cartesian_from_scaled(
    const Eigen::MatrixXd& scaled,
    const Eigen::Matrix3d& cell
) {
    return scaled * cell;
}

// Eigen::MatrixXd get_cartesian_from_scaled(
//     const Eigen::Vector3d& scaled,
//     const Eigen::Matrix3d& cell
// ) {
//     return scaled * cell;
// }


double min_aspect_ratio(const Eigen::Matrix3d& cell, double vol) {
    double min_aspect_ratio = std::numeric_limits<double>::infinity();
    int nD = 3;  // Handle 2D or 3D case

    for (int i = 0; i < nD; ++i) {
        Eigen::Vector3d vi = cell.row(i);
        Eigen::Vector3d vnorm_hat = cell.row((i + 1) % 3).cross(cell.row((i + 2) % 3));
        vnorm_hat.normalize();  // Normalize the cross product

        double aspect_ratio = std::abs(vnorm_hat.dot(vi));
        min_aspect_ratio = std::min(min_aspect_ratio, aspect_ratio);
    }

    min_aspect_ratio /= std::pow(vol, 1.0 / 3.0);  // Divide by the cubic root of the volume
    return min_aspect_ratio;
}

#endif // StructureUtils_HPP
