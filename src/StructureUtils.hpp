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


double get_volume(const Eigen::Matrix3d& cell) {
    return cell.determinant();  // Eigen computes the determinant directly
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



#endif // StructureUtils_HPP
