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

class Simulation {
public:
    Simulation(int id) : id(id), iteration(0), partial_sum(0.0), total_sum(0.0), energy(0.0), latt_param(1.0) {}

    void run_iteration() {
        // Simulate computation by generating a random partial sum
        partial_sum = static_cast<double>(id + iteration);
        std::this_thread::sleep_for(std::chrono::seconds(1)); // Simulate some work by sleeping for 1 second
        iteration++;
    }

    double get_partial_sum() const {
        return partial_sum;
    }

    void set_total_sum(double sum) {
        total_sum = sum;
        std::cout << "Simulation " << id << " received total_sum " << total_sum << std::endl;
    }

    double get_energy() const {
        return energy;
    }

    void set_energy(double e) {
        energy = e;
    }

    double get_latt_param() const {
        return latt_param;
    }

    void set_latt_param(double lp) {
        latt_param = lp;
    }

    int get_id() const {
        return id;
    }

private:
    int id;
    int iteration;
    double partial_sum;
    double total_sum;
    double energy;
    double latt_param;
};

void run_simulation(Simulation& simulation, int num_iterations, std::mutex& mtx, std::condition_variable& cv, std::condition_variable& cv_main, std::atomic<int>& completed_iterations, std::atomic<int>& completed_main_iterations, int total_simulations, std::vector<double>& partial_sums, double& total_sum) {
    for (int i = 0; i < num_iterations; ++i) {
        simulation.run_iteration();

        {
            std::unique_lock<std::mutex> lock(mtx);
            partial_sums[simulation.get_id()] = simulation.get_partial_sum();
            completed_iterations++;
            cv.notify_all();

            // Wait until all simulations have completed the iteration
            cv.wait(lock, [&]() { return completed_iterations % total_simulations == 0; });

            if (completed_iterations % total_simulations == 0 && completed_main_iterations == i) {
                // Calculate the total sum
                total_sum = std::accumulate(partial_sums.begin(), partial_sums.end(), 0.0);
                // Reset partial sums for the next iteration
                std::fill(partial_sums.begin(), partial_sums.end(), 0.0);

                // Notify main thread to proceed to the next iteration
                completed_main_iterations++;
                cv_main.notify_all();
            }

            // Provide total sum to all simulations
            simulation.set_total_sum(total_sum);
        }
    }
}

void exchange_information(std::vector<Simulation>& simulations, int total_simulations) {
    for (int j = 0; j < total_simulations - 1; j += 2) {
        auto& sim_a = simulations[j];
        auto& sim_b = simulations[j + 1];

        double energy_a = sim_a.get_energy();
        double latt_param_a = sim_a.get_latt_param();
        double energy_b = sim_b.get_energy();
        double latt_param_b = sim_b.get_latt_param();

        // Example exchange logic
        sim_a.set_energy(energy_b);
        sim_a.set_latt_param(latt_param_b);
        sim_b.set_energy(energy_a);
        sim_b.set_latt_param(latt_param_a);

        std::cout << "Exchanged info between sim " << sim_a.get_id() << " and sim " << sim_b.get_id() << std::endl;
    }
}