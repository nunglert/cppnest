/// \file
/// \brief Test ex12::Vector::~Vector()

#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include <functional>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <numeric>
#include <sstream>
// #include <format> only available since c++20
// #include "NestedSampling.hpp"
#include "ReplicaExchange.hpp"
#include <Eigen/Dense>
#include <Eigen/Core>
#include "../matplotlib-cpp/matplotlibcpp.h"

namespace plt = matplotlibcpp;

int main() {
    unsigned int n_cores = std::thread::hardware_concurrency();
    if (n_cores == 0) {
        n_cores = 2; // Fallback to 2 if hardware_concurrency() returns 0
    }

    const int num_simulations = 6; // Use one simulation per core
    const int num_iterations = 10000;


    std::vector<NestedSampling> simulations;
    for (int i = 0; i < num_simulations; ++i) {
      std::ostringstream oss;
      oss << "run_" << i << ".energies";
      std::string filename = oss.str();
      simulations.emplace_back(
        10000,
        100,
        100,
        i,
        50,
        100,
        20,
        0.1,
        10,
        10,
        1,
        1,
        0.3,
        50,
        1.e-6,
        filename
      );
    }

    std::mutex mtx;
    std::condition_variable cv, cv_main;
    std::atomic<int> completed_iterations = 0;
    std::atomic<int> completed_main_iterations = 0;

    std::vector<std::thread> threads;
    for (int i = 0; i < num_simulations; ++i) {
        threads.emplace_back(
          run_simulation, 
          std::ref(simulations[i]), 
          num_iterations, 
          std::ref(mtx), 
          std::ref(cv), 
          std::ref(cv_main), 
          std::ref(completed_iterations), 
          std::ref(completed_main_iterations), 
          num_simulations
        );
    }

    for (int i = 0; i < num_iterations; ++i) {
        std::cout << "... Starting iteration " << i << std::endl;
        {
            std::unique_lock<std::mutex> lock(mtx);
            // Wait until all threads have completed their iteration
            cv_main.wait(lock, [&]() { return completed_main_iterations == i + 1; });

            if (completed_iterations % num_simulations == 0) {
                // Exchange information between neighboring pairs
                cout << "insert exchange swaps here" << endl;
                // exchange_information(simulations, num_simulations);
            }
        }

        // Notify all threads to proceed to the next iteration
        cv.notify_all();
    }

    for (auto& t : threads) {
        t.join();
    }

    return 0;
}
