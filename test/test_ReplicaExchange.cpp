//  \file
/// \brief Test ex12::Vector::~Vector()

#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include <functional>
#include <numeric>
#include <sstream>
// #include <format> only available since c++20
// #include "NestedSampling.hpp"
#include "ReplicaExchange.hpp"
#include <Eigen/Dense>
#include <Eigen/Core>
// #include "matplotlibcpp.h"

// namespace plt = matplotlibcpp;

int main() {

    // Test get_swap_phase_replica_indices
    auto even_phases = get_swap_phase_replica_indices(5);

    cout << convert_matrix(even_phases[0]) << endl;
    cout << convert_matrix(even_phases[1]) << endl;

    cout << "-------------------" << endl;
    auto odd_phases = get_swap_phase_replica_indices(6);

    cout << convert_matrix(odd_phases[0]) << endl;
    cout << convert_matrix(odd_phases[1]) << endl;


    // Test swap_single_pair
    vector<double> pressures{0.,1.,2.,3.,4.,5.};
    ParallelNestedSampling parallel_ns(
      pressures,  // pressure
      100,  // n_iterations
      100,  // handle_stepsize_every
      100,  // monitor_acceptance_every
      50,  // n_walkers
      100,  // n_walklength
      20,  // latt_max
      0.1,  // latt_min
      10,  // cutoff
      10,  // sc_dim
      1,  // stepsize_atom
      1,  // stepsize_vol
      0.3,  // vol_prob
      50,  // save_walkers_every
      1.e-6  // energy_convergence
    );

    // auto run0 = parallel_ns.get_simulation(0);
    // auto run1 = parallel_ns.get_simulation(5);
    unique_ptr<NestedSampling>& run0 = parallel_ns.get_simulation(0);
    unique_ptr<NestedSampling>& run1 = parallel_ns.get_simulation(5);
    run0->initialize_walkers();
    run1->initialize_walkers();

    int replica_ind0 = 0;
    int replica_ind1 = 0;
    auto w0 = run0->get_walkers()[replica_ind0];
    auto w1 = run1->get_walkers()[replica_ind1];

    auto acc = swap_single_pair(run0, run1, replica_ind0, replica_ind1);
    cout << "Accepted: " << acc << endl;

    auto w0_swapped = run0->get_walkers()[replica_ind0];
    auto w1_swapped = run1->get_walkers()[replica_ind1];

    if (acc) {
      assert(w0.latt_param == w1_swapped.latt_param);
      assert(w1.latt_param == w0_swapped.latt_param);
      assert(w0.positions[0] == w1_swapped.positions[0]);
      assert(w1.positions[0] == w0_swapped.positions[0]);
      assert(w0.positions[1] == w1_swapped.positions[1]);
      assert(w1.positions[1] == w0_swapped.positions[1]);
    } else {
      assert(w0.latt_param == w0_swapped.latt_param);
      assert(w1.latt_param == w1_swapped.latt_param);
      assert(w0.positions[0] == w0_swapped.positions[0]);
      assert(w1.positions[0] == w1_swapped.positions[0]);
      assert(w0.positions[1] == w0_swapped.positions[1]);
      assert(w1.positions[1] == w1_swapped.positions[1]);
    }


    // test run
    // parallel_ns.run();


    // pressures = {0, .1 , .2, .3, .4, .5,};
    // pressures = {0, .01 , .02, .03, .04, .05,};
    pressures = {0, 0., 0., 0., 0., 0.};
    ReplicaExchangeNestedSampling replica_exchange(
      5, // n_configs
      1, // swap_every
      "exchange_matrix.data", // outfile_name
      pressures,  // pressure
      10000,  // n_iterations
      100,  // handle_stepsize_every
      100,  // monitor_acceptance_every
      50,  // n_walkers
      100,  // n_walklength
      10,  // latt_max
      0.1,  // latt_min
      10,  // cutoff
      10,  // sc_dim
      1,  // stepsize_atom
      1,  // stepsize_vol
      0.5,  // vol_prob
      50,  // save_walkers_every
      1.e-6  // energy_convergence
    );

    replica_exchange.run();

    return 0;
}

