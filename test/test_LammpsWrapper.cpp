#include <iostream>
#include "LammpsWrapper.hpp"
#include "InteractionModel.hpp"
#include <omp.h>

bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}

// void test_LAMMPSWrapper(MPI_Comm comm) {
//     // Initialize the wrapper with a potential file
//     std::string potential_config = 
//         "pair_style lj/cut 3.0\n"
//         "pair_modify shift yes\n"
//         "pair_coeff 1 1 1.0 1.0 3.0";
    
//     LAMMPSWrapper lmp_wrapper(
//         potential_config, comm, false
//     );

//     // Define initial configuration
//     Eigen::MatrixXd positions(2, 3);
//     positions << 0.0, 0.0, 0.0,
//                  1.0, 1.0, 1.0;

//     Eigen::Matrix3d cell;
//     cell << 10.0, 0.0, 0.0,
//             0.0, 10.0, 0.0,
//             0.0, 0.0, 10.0;

//     std::vector<double> masses = {1.0};

//     // Set up LAMMPS simulation
//     auto energy = lmp_wrapper.evaluate_energy(positions, cell, masses);
//     std::cout << "Energy:\n" << energy << std::endl;
//     energy = lmp_wrapper.evaluate_energy(positions, cell, masses);
    
//     // auto forces = lmp_wrapper._evaluate_forces();
//     // std::cout << "Forces:\n" << forces << std::endl;
    
//     // Run NVE trajectory
//     lmp_wrapper.run_nve(100, 0.00005);

//     // Retrieve updated positions
//     Eigen::MatrixXd updated_positions = lmp_wrapper.get_positions();
//     std::cout << "Updated Positions:\n" << updated_positions << std::endl;
// }

// void test_LAMMPSWrapper_vs_fortran_LJ(MPI_Comm comm) {
//     Eigen::MatrixXd positions(4, 3); 
//     positions << 1, 0, 1,
//         2, 1, 1,
//         2, 0, 2,
//         3, 0, 3;
//     positions *= 2;

//     // Test for a skewed cell
//     Eigen::Matrix3d cell(3, 3);
//     cell << 3, 1, 1,
//             0, 3, 1,
//             0, 0, 3;
//     cell *= 1.;

//     // // Test for a cubic cell
//     // Eigen::MatrixXd cell(3, 3);
//     // cell << 3, 0, 0,
//     //         0, 3, 0,
//     //         0, 0, 3;
//     // cell *= 1;

//     // Initialize the wrapper with a potential file
//     std::string potential_config = 
//         "pair_style lj/cut 3.0\n"
//         "pair_modify shift yes\n"
//         "pair_coeff 1 1 1.0 1.0 3.0";
    
//     LAMMPSWrapper lmp_wrapper(
//         potential_config, comm, false
//     );

//     std::vector<double> masses = {1.0};

//     auto energy_lmp = lmp_wrapper.evaluate_energy(positions, cell, masses);
//     std::cout << "Energy lammps:\n" << energy_lmp << std::endl;
    
//     // Define initial configuration
//     LennardJonesModel model(
//         1.0,  // epsilon
//         1.0,  // sigma
//         3.0   // cutoff
//     );

//     auto walker = WalkerConfig(positions, cell);
//     double energy_fort = model.eval_potential_energy(walker);
//     std::cout << "Energy fortran: " << energy_fort << std::endl;
//     assert(are_close(energy_fort, -1.8224776565781093, 1.e-12));
// }


// void _test_omp(MPI_Comm comm) {
//     Eigen::MatrixXd positions(4, 3); 
//     positions << 1, 0, 1,
//         2, 1, 1,
//         2, 0, 2,
//         3, 0, 3;
//     positions *= 2;

//     // Test for a skewed cell
//     Eigen::Matrix3d cell(3, 3);
//     cell << 3, 1, 1,
//             0, 3, 1,
//             0, 0, 3;
//     cell *= 1.;

//     std::vector<double> masses = {1.0};

//     // Initialize the wrapper with a potential file
//     std::string potential_config = 
//         "pair_style lj/cut 3.0\n"
//         "pair_modify shift yes\n"
//         "pair_coeff 1 1 1.0 1.0 3.0";
    
//     auto n_threads = 1;
//     int n_configs = 10000;
//     std::cout << "Running threads: " << n_threads << std::endl;

//     std::vector<unique_ptr<LAMMPSWrapper>> wrappers;
//     for (int i = 0; i < n_threads; i++) {
//         wrappers.push_back(make_unique<LAMMPSWrapper>(potential_config, comm, false));
//     }

//     std::vector<std::vector<double>> es(n_threads, std::vector<double>(n_configs, 0.0));
//     #pragma omp parallel for num_threads(n_threads) // KEK
//     for (int i = 0; i < n_threads; i++) {
//         auto e = es[i];
//         for (int j = 0; j < n_configs; j++) {
//             e[j] = wrappers[i]->evaluate_energy(positions, cell * (1 + 0.01*j), masses);
//         }
//         es[i] = e;
//     }

//     for (int i = 0; i < n_threads; i++) {
//         for (int j = 0; j < n_configs; j++) {
//             std::cout << es[i][j] << std::endl;
//         }
//     }
// }

void test_omp(MPI_Comm comm) {
    // Eigen::MatrixXd positions(4, 3); 
    // positions << 1, 0, 1,
    //     2, 1, 1,
    //     2, 0, 2,
    //     3, 0, 3;
    // positions *= 2;

    int N = 512;
    Eigen::MatrixXd positions = Eigen::MatrixXd::Random(N, 3);
    positions *= 100 * pow(N, 1/3);
    // Test for a skewed cell
    Eigen::Matrix3d cell(3, 3);
    cell << 3, 1, 1,
            0, 3, 1,
            0, 0, 3;
    cell *= 10 * pow(N, 1/3);

    std::vector<double> masses = {1.0};

    // Initialize the wrapper with a potential file
    std::string potential_config = 
        "pair_style lj/cut/omp 3.0\n"
        "pair_modify shift yes\n"
        "pair_coeff 1 1 1.0 1.0 3.0";
    
    auto n_threads = 1;
    int n_configs = 1000;
    std::cout << "Running threads: " << n_threads << std::endl;

    unique_ptr<LAMMPSWrapper> wrapper = make_unique<LAMMPSWrapper>(
        potential_config,  n_threads, comm, false
    );

    std::vector<double> es(n_configs, 0.0);
    for (int j = 0; j < n_configs; j++) {
        es[j] = wrapper->evaluate_energy(positions, cell * (1 + 0.01*j), masses);
    }

    for (int j = 0; j < n_configs; j++) {
        std::cout << es[j] << std::endl;
    }
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);

    // test_LAMMPSWrapper(MPI_COMM_WORLD);
    
    // test_LAMMPSWrapper_vs_fortran_LJ(MPI_COMM_WORLD);
    
    test_omp(MPI_COMM_WORLD);

    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Finalize();
    return 0;
}
