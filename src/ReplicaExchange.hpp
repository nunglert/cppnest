#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <algorithm>
#include <memory>
#include <fstream>
#include <thread>
#include <mutex>
#include <atomic>
#include <condition_variable>
#include <numeric>
#include <Eigen/Dense>
#include <Eigen/Core>
#include <functional>
#include <optional>
#include <iomanip>
#include <string>
#include <chrono>

#include "NestedSampling.hpp"

using namespace std;
using namespace Eigen;

typedef vector<int> SwapPair;

vector<vector<SwapPair>> get_swap_phase_replica_indices(int num_replicas) {
    vector<SwapPair> phase1, phase2;

    for (int i = 0; i < num_replicas - 1; i += 2) {
        phase1.push_back({i, i + 1});
    }

    for (int i = 1; i < num_replicas - 1; i += 2) {
        phase2.push_back({i, i + 1});
    }

    return {phase1, phase2};
}

bool swap_single_pair(
    unique_ptr<NestedSampling>& run0, 
    unique_ptr<NestedSampling>& run1, 
    int replica_run0, 
    int replica_run1
) {
    auto& w0 = run0->get_walkers()[replica_run0];
    auto& w1 = run1->get_walkers()[replica_run1];

    double delta_p = run1->get_pressure() - run0->get_pressure();
    double e0_new = w0.energy + delta_p * w0.latt_param;
    double e1_new = w1.energy - delta_p * w1.latt_param;

    bool acc = e1_new < run0->get_emax() && e0_new < run1->get_emax();
    if (acc) {
        w0.energy = e0_new;
        w1.energy = e1_new;
        swap(run0->get_walkers()[replica_run0], run1->get_walkers()[replica_run1]);
        run0->get_walker_energies()[replica_run0] = e1_new;
        run1->get_walker_energies()[replica_run1] = e0_new;
    }

    return acc;
}

void log(const std::string& message) {
    auto now = std::chrono::system_clock::now();
    auto in_time_t = std::chrono::system_clock::to_time_t(now);
    std::cout << std::put_time(std::localtime(&in_time_t), "%Y-%m-%d %X") << " - " << message << std::endl;
}

void _run_simulation(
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
        // cv.notify_all();
        log("Simulation " + std::to_string(simulation.get_pressure()) + " before iteration");
        simulation.ns_iteration();
        log("Simulation " + std::to_string(simulation.get_pressure()) + " finished iteration");

        {
            std::unique_lock<std::mutex> lock(mtx);
            completed_iterations++;
            log("Simulation " + std::to_string(simulation.get_pressure()) + " incremented completed_iterations: " + std::to_string(completed_iterations));
            // cv.notify_all();
            if (completed_iterations % total_simulations == 0) {
                cv.notify_all(); // Notify all threads only when all simulations have completed the iteration
            } else {
                log("Simulation " + std::to_string(simulation.get_pressure()) + " waiting for all simulations to complete.");
                cv.wait(
                    lock, [&]() { return completed_iterations % total_simulations == 0 || completed_main_iterations == i + 1; }
                );
            }

            // Notify main thread to proceed to the next iteration
            if (completed_main_iterations == i) {
                log("Main thread proceeding to next iteration " + std::to_string(completed_main_iterations));
                completed_main_iterations++;
                cv_main.notify_all();
            }
        }
    }
}


class ParallelNestedSampling {
public:
    ParallelNestedSampling(
        vector<double> pressure,
        optional<int> n_iterations = 1000,
        optional<int> handle_stepsize_every = 100,
        optional<int> monitor_acceptance_every = 100,
        int n_walkers = 50,
        int n_walklength = 100,
        double latt_max = 20,
        double latt_min = 0.1,
        double cutoff = 10,
        int sc_dim = 10,
        double stepsize_atom = 1,
        double stepsize_vol = 1,
        double vol_prob = 0.3,
        int save_walkers_every = 50,
        double energy_convergence = 1.e-6,
        int grid_size = 500,
        vector<double> pair_potential_params = {5., 2., 5., .5, 0.5, 3., 1., 0.1},
        std::filesystem::path savepath = filesystem::current_path(),
        string outmatrix_end = ".csv"
    ) : 
        num_simulations(pressure.size()),
        completed_iterations(0), 
        completed_main_iterations(0),
        savepath(savepath)
    {
        if (n_iterations.has_value()) {
            num_iterations = n_iterations.value();
        } else {
            num_iterations = 100000;
        }

        // setup simulations
        for (int i = 0; i < num_simulations; ++i) {
            std::ostringstream oss;
            oss << "run_" << i << ".energies";
            auto run_filename = oss.str();
            oss.str("");
            oss << "run_" << i << ".walkers";
            auto run_walker_filename = oss.str();
            oss.str("");
            oss << i << outmatrix_end;
            auto run_outmatrix_end = oss.str();

            simulations.push_back(
                make_unique<NestedSampling>(
                    n_iterations,
                    handle_stepsize_every,
                    monitor_acceptance_every,
                    pressure[i],
                    n_walkers,
                    n_walklength,
                    latt_max,
                    latt_min,
                    cutoff,
                    sc_dim,
                    stepsize_atom,
                    stepsize_vol,
                    vol_prob,
                    save_walkers_every,
                    energy_convergence,
                    run_filename,
                    run_walker_filename,
                    run_outmatrix_end,
                    grid_size,
                    pair_potential_params,
                    savepath
                )
            );
        }
    }

protected:
    vector<unique_ptr<NestedSampling>> simulations;
    int num_simulations;
    int num_iterations;
    std::mutex mtx, mtx_sync;
    std::condition_variable cv, cv_main, cv_sync;
    std::atomic<int> completed_iterations;
    std::atomic<int> completed_main_iterations;
    std::vector<std::thread> threads;
    bool info_exchanged = false;
    int i_iter = 0;
    std::filesystem::path savepath;

public:

    unique_ptr<NestedSampling>& get_simulation(int index) {
        return simulations[index];
    }

    virtual void func() {

    }

    void run_simulation(
        unique_ptr<NestedSampling>& simulation
    ) {
        simulation->compute_pes();
        simulation->initialize_walkers();
        for (int i = 0; i < num_iterations; ++i) {
            {
                std::unique_lock<std::mutex> lock(mtx);
                cv.wait(
                    lock, [&]() { return i == i_iter; }
                );
                log("Simulation " + std::to_string(simulation->get_pressure()) + " before iteration " + to_string(i));
            }
            
            simulation->ns_iteration();

            {
                std::unique_lock<std::mutex> lock(mtx);
                log("Simulation " + std::to_string(simulation->get_pressure()) + " finished iteration " + to_string(i));
                completed_iterations++;
                log("Simulation " + std::to_string(simulation->get_pressure()) + " incremented completed_iterations: " + std::to_string(completed_iterations));
                cv_main.notify_all();
                cv.wait(
                    lock, [&]() { return completed_main_iterations == i + 1; }
                );

            }
        }
    }

    void run() {
        // setup threads
        for (int i = 0; i < num_simulations; ++i) {
            threads.emplace_back(
                &ParallelNestedSampling::run_simulation, 
                this,
                std::ref(simulations[i])
            );
        }

        for (int i = 0; i < num_iterations; ++i) {
            completed_iterations = 0;
            std::cout << "... Starting iteration " << i << std::endl;

            cv.notify_all();
            {
                std::unique_lock<std::mutex> lock(mtx);
                // Wait until all threads have completed their iteration
                log("Main thread waiting for iterations to finish");
                cv_main.wait(
                    lock, [&]() { return completed_iterations == num_simulations; }
                );
                log("Main thread got all iterations finished");
                completed_main_iterations++;

                func();
                cv.notify_all(); // unlock threads to proceed with next iter
            }

            // // Notify all threads to proceed to the next iteration
            i_iter += 1;
        }
        cv.notify_all();

        for (auto& t : threads) {
            t.join();
        }
    }
};


class ReplicaExchangeNestedSampling : public ParallelNestedSampling {
public:
    template <typename... Args>
    ReplicaExchangeNestedSampling(
        int n_configs, 
        int swap_every, 
        string outfile_name = "exchange_matrix.data",
        Args&&... args
    ) : 
        ParallelNestedSampling(std::forward<Args>(args)...),
        exchange_matrix(num_iterations, num_simulations - 1),
        gen(rd()),
        randint(0, simulations[0]->get_n_walkers() - 1),
        swap_inds(n_configs * (num_simulations - 1) * 2),
        outfile(savepath / outfile_name)
    {
        this->n_configs = n_configs;
        this->swap_every = swap_every;
        phases = get_swap_phase_replica_indices(num_simulations);
        // outfile.open(this->savepath / outfile_name);
    }

private:
    int n_configs;
    int swap_every;
    vector<vector<SwapPair>> phases;
    MatrixXd exchange_matrix;
    random_device rd;
    mt19937 gen;
    uniform_int_distribution<> randint;
    vector<int> swap_inds;
    ofstream outfile;

public:

    void func() override {
        auto i_iter = simulations[0]->get_i_iter();
        if (i_iter % swap_every == 0) {
            generate(
                swap_inds.begin(), 
                swap_inds.end(), 
                [&]() { return randint(gen); }
            );

            int pair_index = 0;
            int phase_index = 0;
            for (auto phase : phases) {
                for (auto swap_pair : phase) {
                    int total_acc = 0;
                    for (int i = 0; i < n_configs; ++i) {
                        // cout << "asdasd" << endl;
                        auto acc = swap_single_pair(
                            simulations[swap_pair[0]],
                            simulations[swap_pair[1]],
                            swap_inds[pair_index],
                            swap_inds[pair_index + 1]
                        );
                        total_acc += acc;
                        // exchange_matrix(i_iter, phase_index) += acc;
                        pair_index += 2;
                    }
                    outfile << total_acc << " ";
                // outfile << exchange_matrix(i_iter);
                phase_index += 1;
                }
            }
            outfile << endl;
        }
    }
};