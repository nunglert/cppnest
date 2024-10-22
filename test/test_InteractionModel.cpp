#include "InteractionModel.hpp"

int main() {
    Model model;

    // Initialize the model with parameters
    std::vector<double> params = {3.5, 1.72, 3.0};
    model.ll_init_model(params.size(), params);

    // Define a cell and positions (example values)
    Eigen::MatrixXd cell(3, 3);
    cell << 1, 0, 0,
            0, 1, 0,
            0, 0, 1;

    Eigen::MatrixXd pos(3, 2);  // Positions of 2 atoms
    pos << 0.0, 0.5,
           0.0, 0.5,
           0.0, 0.5;

    Eigen::MatrixXd extra_data(1, 2);  // Extra data matrix

    // Compute the energy
    double energy = model.eval_energy(2, pos, cell, 1, extra_data);
    std::cout << "Energy: " << energy << std::endl;

    // Move atom and compute energy change
    Eigen::Vector3d d_pos(0.1, 0.1, 0.1);
    double dE = 0.0;
    int accepted = model.move_atom_1(2, pos, 1, extra_data, cell, 0, d_pos, 1.0, dE);
    std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;

    return 0;
}
