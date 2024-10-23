#ifndef TEST_DATA_HPP
#define TEST_DATA_HPP

#include <Eigen/Dense>

// Define example matrices for cells and positions

// Example skewed cell matrix (3x3)
inline Eigen::Matrix3d ex_skewed_cell() {
    Eigen::Matrix3d cell;
    cell << 3, 1, 1,
            0, 3, 1,
            0, 0, 3;
    cell *= 2;
    return cell;
}

// Example cubic cell matrix (3x3)
inline Eigen::Matrix3d ex_cubic_cell() {
    Eigen::Matrix3d cell;
    cell << 3, 0, 0,
            0, 3, 0,
            0, 0, 3;
    cell *= 2;
    return cell;
}

// Example positions matrix (n_atoms x 3)
inline Eigen::MatrixXd ex_positions() {
    Eigen::MatrixXd pos; 
    pos << 1, 0, 1,
           2, 1, 1,
           2, 0, 2,
           3, 0, 3;
    pos *= 3;
    return pos;
}


struct JaglaExampleConfig {

Eigen::MatrixXd positions;
Eigen::Matrix3d cell;

JaglaExampleConfig() {
    cell << 3, 1, 1,
            0, 3, 1,
            0, 0, 3;
    cell *= 2;

    positions.resize(4, 3);
    positions << 1, 0, 1,
                 2, 1, 1,
                 2, 0, 2,
                 3, 0, 3;
    positions *= 2;
}

};

// You can add more predefined matrices and vectors as needed
#endif // TEST_DATA_HPP