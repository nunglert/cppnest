#include <iostream>
#include <cassert>
#include <Eigen/Dense>
#include "NestedSampler.hpp"
#include "StructureOutput.hpp"
#include "InteractionModel.hpp"
#include "WalkerInitialization.hpp"
#include "MCMCHandler.hpp"
#include "MCMoves.hpp"
#include "RNG.hpp"
#include <valgrind/callgrind.h>

// Utility function to check if two doubles are close to each other
bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}

// Test function for the NestedSampler
void testNestedSampler() {
    // Configuration parameters
    const std::string traj_file = "test_ns.traj";
    const std::string energies_file = "test_ns.energies";
    int walklength = 100;
    double pressure = 0.1;
    int step_adjust_factor = 2;
    unsigned int rng_seed = 42;

    // Volume parameters
    double min_volume_per_atom = 0.1;
    double max_volume_per_atom = 100.0;
    unsigned int n_walkers = 10;
    int n_atoms = 64;
    double min_distance = 1.5;

    // VolumeStepDriver parameters
    double volume_ncalls = 10;
    double volume_step_size = 0.001;
    double volume_step_size_max = 5.0;
    double volume_min_rate = 0.2;
    double volume_max_rate = 0.5;
    bool volume_flat_V_prior = false;

    // SweepStepDriver parameters
    double sweep_ncalls = 10;
    double sweep_step_size = 1.0;
    double sweep_step_size_max = 5.0;
    double sweep_min_rate = 0.2;
    double sweep_max_rate = 0.5;

    // Initialize the NestedSampler
    NestedSampler sampler(
        traj_file,
        energies_file,
        walklength,
        pressure,
        step_adjust_factor,
        rng_seed,
        min_volume_per_atom,
        max_volume_per_atom,
        n_walkers,
        n_atoms,
        min_distance,
        volume_ncalls,
        volume_step_size,
        volume_step_size_max,
        volume_min_rate,
        volume_max_rate,
        volume_flat_V_prior,
        sweep_ncalls,
        sweep_step_size,
        sweep_step_size_max,
        sweep_min_rate,
        sweep_max_rate
    );

    // Initialize walkers
    sampler.initializeWalkers();
    
    // Ensure walkers are initialized correctly
    std::cout << "Testing initialization of walkers..." << std::endl;
    assert(!sampler.get_walkers().empty() && "Walkers should be initialized.");
    assert(sampler.get_walkers().size() == n_walkers && "Number of walkers should match the initialization count.");

    // Run a single iteration of nested sampling
    std::cout << "Running a single iteration of NestedSampler..." << std::endl;
    sampler.nsIteration();

    // Run multiple iterations
    std::cout << "Running multiple iterations of NestedSampler..." << std::endl;
    int max_iterations = 100;

    CALLGRIND_START_INSTRUMENTATION;
    sampler.run(max_iterations);
    CALLGRIND_STOP_INSTRUMENTATION;

    // Verify convergence criteria
    bool converged = sampler.checkConvergence();
    std::cout << "Convergence status: " << (converged ? "Converged" : "Not Converged") << std::endl;

    std::cout << "All NestedSampler tests passed successfully!" << std::endl;
}

// Main function to run all tests
int main() {
    std::cout << "Running NestedSampler tests..." << std::endl;
    testNestedSampler();
    return 0;
}
