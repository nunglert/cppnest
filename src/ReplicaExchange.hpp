#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <algorithm>
#include <memory>
#include <fstream>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <numeric>
// #include <Eigen/Dense>
// #include <Eigen/Core>
#include <functional>
#include <optional>
#include <iomanip>

#include "NestedSampling.hpp"

using namespace std;
// using namespace Eigen;

// vector<array<int, 2>> get_swap_phase_replica_indices(int num_replicas) {
//     vector<array<int, 2>> phase1, phase2;

//     for (int i = 0; i < num_replicas - 1; i += 2) {
//         phase1.push_back({i, i + 1});
//     }

//     for (int i = 1; i < num_replicas - 1; i += 2) {
//         phase2.push_back({i, i + 1});
//     }

//     return {phase1, phase2};
// }

// bool swap_single_pair(
//     NestedSampling& run0, 
//     NestedSampling& run1, 
//     int replica_run0, 
//     int replica_run1
// ) {
//     auto& w0 = run0.walkers[replica_run0];
//     auto& w1 = run1.walkers[replica_run1];

//     double delta_p = run1.pressure - run0.pressure;
//     double e0_new = w0.energy + delta_p * w0.latt_param;
//     double e1_new = w1.energy - delta_p * w1.latt_param;

//     bool acc = e1_new < run0.emax && e0_new < run1.emax;
//     if (acc) {
//         w0.energy = e0_new;
//         w1.energy = e1_new;
//         swap(run0.walkers[replica_run0], run1.walkers[replica_run1]);
//         run0.walker_energies[replica_run0] = e1_new;
//         run1.walker_energies[replica_run1] = e0_new;
//     }

//     return acc;
// }

void run_simulation(
    NestedSampling& simulation, 
    int num_iterations, 
    std::mutex& mtx, 
    std::condition_variable& cv, 
    std::condition_variable& cv_main, 
    std::atomic<int>& completed_iterations, 
    std::atomic<int>& completed_main_iterations, 
    int total_simulations
) {
    simulation.initialize_walkers();
    for (int i = 0; i < num_iterations; ++i) {
        simulation.ns_iteration();

        {
            std::unique_lock<std::mutex> lock(mtx);
            // partial_sums[simulation.get_id()] = simulation.get_partial_sum();
            completed_iterations++;
            // cv.notify_all();
            if (completed_iterations % total_simulations == 0) {
                cv.notify_all(); // Notify all threads only when all simulations have completed the iteration
            } else {
                cv.wait(lock, [&]() { return completed_iterations % total_simulations == 0; });
            }

            // Wait until all simulations have completed the iteration
            // cv.wait(lock, [&]() { return completed_iterations % total_simulations == 0; });

            // if (
            //     completed_iterations % total_simulations == 0 
            //     && completed_main_iterations == i
            // ) {
            if (completed_main_iterations == i) {
                // Notify main thread to proceed to the next iteration
                completed_main_iterations++;
                cv_main.notify_all();
            }
        }
    }
}
