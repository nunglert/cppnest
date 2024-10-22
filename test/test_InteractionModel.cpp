#include "InteractionModel.hpp"

bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}

int main() {
    Model model;

    // Initialize the model with parameters
    std::vector<double> params = {3.5, 1.72, 3.0};
    model.ll_init_model(params.size(), params);


    {
        // Test for a cubic cell
        Eigen::MatrixXd cell(3, 3);
        cell << 3, 0, 0,
                0, 3, 0,
                0, 0, 3;
        cell *= 2;

        Eigen::MatrixXd pos(3, 3); 
        pos << 1, 0, 1,
            2, 1, 1,
            2, 0, 2;
        pos *= 2;

        double energy = model.eval_energy(pos, cell);
        std::cout << "Energy: " << energy << std::endl;
        assert(are_close(energy, -0.4021239263761164, 1.e-12));
    }

    {
        // Test for a skewed cell
        Eigen::MatrixXd cell(3, 3);
        cell << 3, 1, 1,
                0, 3, 1,
                0, 0, 3;
        cell *= 2;

        Eigen::MatrixXd pos(3, 3); 
        pos << 1, 0, 1,
            2, 1, 1,
            2, 0, 2;
        pos *= 2;

        double energy_skewed = model.eval_energy(pos, cell);
        std::cout << "Energy: " << energy_skewed << std::endl;
        assert(are_close(energy_skewed, -0.4021239263761164, 1.e-12));
    }

    {
        // Test for a skewed cell
        Eigen::MatrixXd cell(3, 3);
        cell << 3, 1, 1,
                0, 3, 1,
                0, 0, 3;
        cell *= 2;

        Eigen::MatrixXd pos(4, 3); 
        pos << 1, 0, 1,
            2, 1, 1,
            2, 0, 2,
            3, 0, 3;
        pos *= 2;

        double energy = model.eval_energy(pos, cell);
        std::cout << "Energy: " << energy << std::endl;

        // Move atom and compute energy change
        Eigen::Vector3d d_pos(0.1, 0.1, 0.1);
        {
            auto [accepted, dE] = model.move_atom_1(pos, cell, 0, d_pos, 1.0);
            std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        }
        {
            auto [accepted, dE] = model.move_atom_1(pos, cell, 1, d_pos, 1.0);
            std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        }
        {
            auto [accepted, dE] = model.move_atom_1(pos, cell, 2, d_pos, 1.0);
            std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        }
        {
            auto [accepted, dE] = model.move_atom_1(pos, cell, 3, d_pos, 1.0);
            std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        }
    }


    return 0;
}
