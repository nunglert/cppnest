#include "InteractionModel.hpp"
#include "StructureOutput.hpp"

bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}


/**
 * @brief Testing the energy evaluation against results from Fortran code.
 * 
 * This function takes two integer arguments and returns their sum.
 * 
 * @param a The first integer to add.
 * @param b The second integer to add.
 * @return The sum of a and b.
 */
void test_eval_energy() {
    JaglaModel model(0.);
    std::vector<double> params = {3.5, 1.72, 3.0};
    model.ll_init_model(params.size(), params);

    // 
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

        double energy = model.get_potential_energy(pos, cell);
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

        double energy_skewed = model.get_potential_energy(pos, cell);
        std::cout << "Energy: " << energy_skewed << std::endl;
        assert(are_close(energy_skewed, -0.4021239263761164, 1.e-12));
    }
}

/**
 * @brief Testing the single atom move energy contribution.
 * 
 * The validity of the energy contribution is checked by evaluating the energy
 * of the whole configuration before and after the single atom move. E1 - E0 
 * should be equal to dE that is returned from move_atom_1.
 */
void test_move_atom_1() {
    JaglaModel model(0.);
    std::vector<double> params = {3.5, 1.72, 3.0};
    model.ll_init_model(params.size(), params);

    // Test for a skewed cell
    Eigen::MatrixXd cell(3, 3);
    cell << 3, 1, 1,
            0, 3, 1,
            0, 0, 3;
    cell *= 2;

    Eigen::MatrixXd pos0(4, 3); 
    pos0 << 1, 0, 1,
        2, 1, 1,
        2, 0, 2,
        3, 0, 3;
    pos0 *= 2;

    double energy = model.get_potential_energy(pos0, cell);
    std::cout << "Energy: " << energy << std::endl;

    // Move atom and compute energy change
    Eigen::Vector3d d_pos(0.1, 0.1, 0.1);
    {   
        auto pos = pos0;

        auto [accepted, dE] = model.move_atom_1(pos, cell, 0, d_pos, 1.0);
        std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        double energy_moved = model.get_potential_energy(pos, cell);
        cout << energy_moved - energy << endl;
        assert(are_close(dE, energy_moved - energy, 1.e-12));
    }
    {
        auto pos = pos0;
        
        auto [accepted, dE] = model.move_atom_1(pos, cell, 1, d_pos, 1.0);
        std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        double energy_moved = model.get_potential_energy(pos, cell);
        cout << energy_moved - energy << endl;
        assert(are_close(dE, energy_moved - energy, 1.e-12));
    }
    {
        auto pos = pos0;

        auto [accepted, dE] = model.move_atom_1(pos, cell, 2, d_pos, 1.0);
        std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        double energy_moved = model.get_potential_energy(pos, cell);
        cout << energy_moved - energy << endl;
        assert(are_close(dE, energy_moved - energy, 1.e-12));
    }
    {
        auto pos = pos0;

        auto [accepted, dE] = model.move_atom_1(pos, cell, 3, d_pos, 1.0);
        std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        double energy_moved = model.get_potential_energy(pos, cell);
        cout << energy_moved - energy << endl;
        assert(are_close(dE, energy_moved - energy, 1.e-12));
    }

}

void compute_energies_file() {
    JaglaModel model(0.);
    std::vector<double> params = {3.5, 1.72, 3.0};
    model.ll_init_model(params.size(), params);

    std::string file("/home/nunglert/code/toyns/experiments/hybrid/run2/output_data/ns.0.traj");
    // StructureOutput handler(file);
    auto walkers = loadWalkerConfigs(file);

    std::vector<double> energies;
    for (auto w : walkers) {
        model.eval_energy(w);
        energies.push_back(w.energy);
        cout << w.energy << endl;
    }
}


int main() {

    test_eval_energy();

    test_move_atom_1();

    // compute_energies_file();

    return 0;
}
