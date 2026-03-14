#include "InteractionModel.hpp"
#include "StructureOutput.hpp"
#include "StructureUtils.hpp"

using namespace std;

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
void test_Jagla_eval_energy() {
    std::cout << "... test_Jagla_eval_energy: "  << std::endl;
    JaglaModel model;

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

    {
        // Test for a skewed cell
        Eigen::MatrixXd pos(8, 3); 
        pos << 0.74029780, 1.55277327, 3.61056249,
                0.00000000, 1.55057294, 0.00000000,
                0.74029780, 3.10334622, 4.37018639,
                -0.00000000, 2.58722202, 0.00000000,
                0.74029780, 0.51612420, 3.61056249,
                1.48059560, 2.06889748, 0.75962390,
                2.22089341, 3.10334622, 0.44389694,
                -0.00000000,-0.00000000, 4.05445943;

        Eigen::MatrixXd cell(3, 3);
        cell << 1.4805956067935, 2.0688974790913504, 0.0, 
                0.0, 2.0688974790913504, 2.40704166254375, 
                1.4805956067935, 0.0, 2.40704166254375;

        // cell.transposeInPlace();
        double energy_skewed = model.get_potential_energy(pos, cell);
        std::cout << "Energy: " << energy_skewed << std::endl;
        assert(are_close(energy_skewed, -62.013516137477865, 1.e-12));
    }
}


/**
 * @brief Testing the energy evaluation against results from LJ Fortran code.
 * 
 * This function takes two integer arguments and returns their sum.
 * 
 * @param a The first integer to add.
 * @param b The second integer to add.
 * @return The sum of a and b.
 */
void test_LJ_eval_energy() {
    std::cout << "... test_LJ_eval_energy: "  << std::endl;
    LennardJonesModel model(
        1.0,  // epsilon
        1.0,  // sigma
        3.0,   // cutoff
        "simple" // cutoff_type
    );

    Eigen::MatrixXd pos(4, 3); 
    pos << 1, 0, 1,
        2, 1, 1,
        2, 0, 2,
        3, 0, 3;
    pos *= 2;

    // 
    {
        // Test for a cubic cell
        Eigen::MatrixXd cell(3, 3);
        cell << 3, 0, 0,
                0, 3, 0,
                0, 0, 3;
        cell *= 1.;

        auto walker = WalkerConfig(pos, cell);
        double energy = model.eval_potential_energy(walker);
        std::cout << "Energy: " << energy << std::endl;
        assert(are_close(energy, -2.6103791378006376, 1.e-12));
    }

    {
        // Test for a skewed cell
        Eigen::MatrixXd cell(3, 3);
        cell << 3, 1, 1,
                0, 3, 1,
                0, 0, 3;
        cell *= 1.;

        auto walker = WalkerConfig(pos, cell);
        double energy_skewed = model.eval_potential_energy(walker);
        std::cout << "Energy: " << energy_skewed << std::endl;
        assert(are_close(energy_skewed, -1.5272809638050646, 1.e-12));
    }

    {
        // Test for a skewed cell
        Eigen::MatrixXd cell(3, 3);
        cell << 3, 0, 0,
                0, 3, 0,
                0, 0, 3;
        cell *= 0.5;

        auto walker = WalkerConfig(pos, cell);
        double energy_skewed = model.eval_potential_energy(walker);
        std::cout << "Energy: " << energy_skewed << std::endl;
        assert(are_close(energy_skewed, 1107.0976192202231, 1.e-12));
    }

    {
        // Test for a random cell
        Eigen::MatrixXd cell(3, 3);
        cell << 3, 1, 1,
                0, 3, 1,
                0, 0, 3;
        cell *= 0.5;

        auto walker = WalkerConfig(pos, cell);
        double energy_skewed = model.eval_potential_energy(walker);
        std::cout << "Energy: " << energy_skewed << std::endl;
        assert(are_close(energy_skewed, 17224.871695247894, 1.e-12));
    }
}

/**
 * @brief Testing the single atom move energy contribution.
 * 
 * The validity of the energy contribution is checked by evaluating the energy
 * of the whole configuration before and after the single atom move. E1 - E0 
 * should be equal to dE that is returned from move_atom_1.
 */
void test_move_atom_1(
    shared_ptr<InteractionModelBase> model,
    Eigen::MatrixXd pos0,
    Eigen::Matrix3d cell
) {
    auto walker = WalkerConfig(pos0, cell);
    double energy = model->eval_potential_energy(walker);
    std::cout << "Energy: " << energy << std::endl;

    // Move atom and compute energy change
    Eigen::Vector3d d_pos(0.1, 0.1, 0.1);
    std::cout << std::fixed << std::setprecision(12);
    {   
        auto pos = pos0;

        auto [accepted, dE] = model->move_atom_1(pos, cell, 0, d_pos, 1.0);
        std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        double energy_moved = model->eval_potential_energy(
            WalkerConfig(pos, cell)
        );
        cout << energy_moved - energy << endl;
        assert(are_close(dE, energy_moved - energy, 1.e-10));
    }
    {
        auto pos = pos0;
        
        auto [accepted, dE] = model->move_atom_1(pos, cell, 1, d_pos, 1.0);
        std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        double energy_moved = model->eval_potential_energy(
            WalkerConfig(pos, cell)
        );
        cout << energy_moved - energy << endl;
        assert(are_close(dE, energy_moved - energy, 1.e-10));
    }
    {
        auto pos = pos0;

        auto [accepted, dE] = model->move_atom_1(pos, cell, 2, d_pos, 1.0);
        std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        double energy_moved = model->eval_potential_energy(
            WalkerConfig(pos, cell)
        );
        cout << energy_moved - energy << endl;
        assert(are_close(dE, energy_moved - energy, 1.e-10));
    }
    {
        auto pos = pos0;

        auto [accepted, dE] = model->move_atom_1(pos, cell, 3, d_pos, 1.0);
        std::cout << "Move " << (accepted ? "accepted" : "rejected") << ", dE: " << dE << std::endl;
        double energy_moved = model->eval_potential_energy(
            WalkerConfig(pos, cell)
        );
        cout << energy_moved - energy << endl;
        assert(are_close(dE, energy_moved - energy, 1.e-10));
    }

}


void test_Jagla_move_atom_1() {
    std::cout << "... test_Jagla_move_atom_1: "  << std::endl;
    auto model = make_shared<JaglaModel>();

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

    test_move_atom_1(model, pos0, cell);
}

void test_LJ_move_atom_1() {
    std::cout << "... test_LJ_move_atom_1: "  << std::endl;
    auto model = make_shared<LennardJonesModel>(
        1.0,  // epsilon
        1.0,  // sigma
        3.0  // cutoff_factor
    );

    Eigen::MatrixXd pos0(4, 3); 
    pos0 << 1, 0, 1,
        2, 1, 1,
        2, 0, 2,
        3, 0, 3;
    pos0 *= 2;
    
    {
        Eigen::MatrixXd cell(3, 3);
        cell << 3, 1, 1,
                0, 3, 1,
                0, 0, 3;
        cell *= 0.5;
        test_move_atom_1(model, pos0, cell);
    }

    {
        Eigen::MatrixXd cell(3, 3);
        cell << 3, 1, 1,
                0, 3, 1,
                0, 0, 3;
        cell *= 1.;
        test_move_atom_1(model, pos0, cell);
    }
}



void test_toy() {
    std::cout << "... test_toy: "  << std::endl;
    auto model = make_shared<ToyModel>(4.);

    double cell = 5.;
    Eigen::VectorXd pos1(1);
    pos1 << 2;
    auto energy_1 = model->get_potential_energy_1d(pos1, cell);
    
    Eigen::VectorXd pos2(2);
    pos2 << 0, 2;
    auto energy_2 = model->get_potential_energy_1d(pos2, cell);
    

    std::cout << energy_1 << std::endl;
    std::cout << energy_2 << std::endl;
    assert(are_close(energy_1, energy_2));
}
// void compute_energies_file() {
//     JaglaModel model(0.);

//     std::string file("/home/nunglert/code/toyns/experiments/hybrid/run2/output_data/ns.0.traj");
//     // StructureOutput handler(file);
//     auto walkers = loadWalkerConfigs(file);

//     std::vector<double> energies;
//     for (auto w : walkers) {
//         model.eval_energy(w);
//         energies.push_back(w.energy);
//         cout << w.energy << endl;
//     }
// }


int main() {

    test_Jagla_eval_energy();
    
    test_Jagla_move_atom_1();

    test_LJ_eval_energy();

    test_LJ_move_atom_1();

    test_toy();

    return 0;
}
