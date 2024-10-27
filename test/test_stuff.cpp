#include <iostream>
#include <vector>
#include <random>
#include <chrono>
#include <omp.h>

// Simulated NestedSampler class for minimal example
class NestedSampler {
public:
    NestedSampler(double pressure, unsigned int seed)
        : pressure_(pressure), rng_(seed) {}

    // Simulate some computational work
    void run(int iterations) {
        std::uniform_real_distribution<double> dist(0.0, 1.0);
        double result = 0.0;

        for (int i = 0; i < iterations; ++i) {
            result += dist(rng_) * pressure_;
        }

        // Simulate some workload (e.g., heavy computation)
        for (volatile int j = 0; j < 1000000; ++j) {
            result += pressure_;
        }

        // Store result to prevent compiler optimization
        computation_result_ = result;
    }

private:
    double pressure_;       // Example parameter: pressure
    std::mt19937 rng_;      // Random number generator with a seed
    double computation_result_;
};

// Function to measure the execution time of parallel simulations
double measure_simulation_time(int num_samplers, int iterations) {
    std::vector<NestedSampler> samplers;

    // Initialize the NestedSampler instances with different parameters
    for (int i = 0; i < num_samplers; ++i) {
        double pressure = 1.0 + i * 0.5;  // Unique pressure for each sampler
        unsigned int seed = 42 + i;       // Unique seed for RNG
        samplers.emplace_back(pressure, seed);
    }

    // Measure the time to run simulations in parallel
    auto start = std::chrono::high_resolution_clock::now();

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < num_samplers; ++i) {
        samplers[i].run(iterations);
    }

    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> duration = end - start;

    return duration.count();  // Return the time in seconds
}

int main() {
    // Set OpenMP threads based on available resources
    int available_cores = omp_get_num_procs();
    int num_threads = std::min(available_cores, 4);
    omp_set_num_threads(num_threads);

    int max_iterations = 1000;

    // Measure the execution time for 1, 2, and 4 simulations
    double time_1_simulation = measure_simulation_time(1, max_iterations);
    double time_2_simulations = measure_simulation_time(2, max_iterations);
    double time_4_simulations = measure_simulation_time(4, max_iterations);

    // Print the results
    std::cout << "Time for 1 simulation: " << time_1_simulation << " seconds" << std::endl;
    std::cout << "Time for 2 simulations in parallel: " << time_2_simulations << " seconds" << std::endl;
    std::cout << "Time for 4 simulations in parallel: " << time_4_simulations << " seconds" << std::endl;

    // Check if parallel simulations are almost as fast
    if (time_2_simulations < (time_1_simulation * 1.1)) {
        std::cout << "2 simulations are almost as fast as 1 (within 10% margin)." << std::endl;
    } else {
        std::cout << "2 simulations are not as fast as expected." << std::endl;
    }

    if (time_4_simulations < (time_1_simulation * 1.1)) {
        std::cout << "4 simulations are almost as fast as 1 (within 10% margin)." << std::endl;
    } else {
        std::cout << "4 simulations are not as fast as expected." << std::endl;
    }

    return 0;
}
