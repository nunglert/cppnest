#include <iostream>
#include <chrono>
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

namespace fs = std::filesystem;

// Utility function to check if two doubles are close to each other
bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}

// Function to find the project root by searching for a known file
fs::path find_project_root() {
    fs::path current = fs::current_path();

    // Search upwards for CMakeLists.txt
    while (!current.empty()) {
        if (fs::exists(current / "CMakeLists.txt")) {
            return current;  // Project root found
        }
        current = current.parent_path();  // Go up one directory
    }

    throw std::runtime_error("Project root not found.");
}

// Test function for the NestedSampler
// void testNestedSampler() {
//     // Configuration parameters
//     fs::path project_root = find_project_root();
//     fs::path test_dir = project_root / "build" / "test" / "temp"/ "testNestedSampler";
//     fs::create_directories(test_dir);

//     const std::string working_dir = test_dir;
//     const std::string out_file = "test_out.traj";
//     const std::string traj_file = "test_ns.traj";
//     const std::string walker_file = "test_ns.walkers";
//     const std::string energies_file = "test_ns.energies";
//     int walklength = 100;
//     double pressure = 0.1;
//     double step_adjust_factor = 1.5;
//     double n_samples_per_move_type = 10;
//     unsigned int rng_seed = 42;

//     // Volume parameters
//     double min_volume_per_atom = 0.1;
//     double max_volume_per_atom = 100.0;
//     unsigned int n_walkers = 10;
//     int n_atoms = 4;
//     int n_parallel = 1;
//     double min_distance = 1.5;
//     double cell_min_aspect_ratio = 0.9;

//     // VolumeStepDriver parameters
//     double volume_ncalls = 10;
//     double volume_step_size = 0.1;
//     double volume_step_size_max = 1.0;
//     double volume_min_rate = 0.2;
//     double volume_max_rate = 0.5;
//     bool volume_flat_V_prior = false;

//     // StretchStepDriver parameters
//     double stretch_ncalls = 10;
//     double stretch_step_size = 0.1;
//     double stretch_step_size_max = 1.0;
//     double stretch_min_rate = 0.2;
//     double stretch_max_rate = 0.5;

//     // ShearStepDriver parameters
//     double shear_ncalls = 10;
//     double shear_step_size = 0.1;
//     double shear_step_size_max = 1.0;
//     double shear_min_rate = 0.2;
//     double shear_max_rate = 0.5;

//     // SweepStepDriver parameters
//     double sweep_ncalls = 10;
//     double sweep_step_size = 1.0;
//     double sweep_step_size_max = 5.0;
//     double sweep_min_rate = 0.2;
//     double sweep_max_rate = 0.5;

//     int adjust_stepsize_interval = 100;
//     int monitor_accrates_interval = 10;
//     int traj_interval = 10;
//     int snapshot_interval = 10000;

//     // Initialize the NestedSampler
//     NestedSampler sampler(
//         working_dir,
//         out_file,
//         traj_file,
//         walker_file,
//         energies_file,
//         walklength,
//         pressure,
//         step_adjust_factor,
//         n_samples_per_move_type,
//         rng_seed,
//         min_volume_per_atom,
//         max_volume_per_atom,
//         n_walkers,
//         n_atoms,
//         n_parallel,
//         min_distance,
//         cell_min_aspect_ratio,

//         // SweepStepDriver parameters
//         sweep_ncalls,
//         sweep_step_size,
//         sweep_step_size_max,
//         sweep_min_rate,
//         sweep_max_rate,
//         // VolumeStepDriver parameters
//         volume_ncalls,
//         volume_step_size,
//         volume_step_size_max,
//         volume_min_rate,
//         volume_max_rate,
//         volume_flat_V_prior,
//         // StretchStepDriver parameters
//         stretch_ncalls,
//         stretch_step_size,
//         stretch_step_size_max,
//         stretch_min_rate,
//         stretch_max_rate,
//         // ShearStepDriver parameters
//         shear_ncalls,
//         shear_step_size,
//         shear_step_size_max,
//         shear_min_rate,
//         shear_max_rate,

//         adjust_stepsize_interval,
//         monitor_accrates_interval,
//         traj_interval,
//         snapshot_interval
//     );

//     // Initialize walkers
//     sampler.initializeWalkers();
    
//     // Ensure walkers are initialized correctly
//     std::cout << "Testing initialization of walkers..." << std::endl;
//     assert(!sampler.get_walkers().empty() && "Walkers should be initialized.");
//     assert(sampler.get_walkers().size() == n_walkers && "Number of walkers should match the initialization count.");

//     // Run a single iteration of nested sampling
//     std::cout << "Running a single iteration of NestedSampler..." << std::endl;
//     // sampler.nsIteration_serial();

//     // Run multiple iterations
//     std::cout << "Running multiple iterations of NestedSampler..." << std::endl;
//     int max_iterations = 10;

//     CALLGRIND_START_INSTRUMENTATION;
//     sampler.run(max_iterations);
//     CALLGRIND_STOP_INSTRUMENTATION;

//     // Verify convergence criteria
//     bool converged = sampler.checkConvergence();
//     std::cout << "Convergence status: " << (converged ? "Converged" : "Not Converged") << std::endl;

//     std::cout << "All NestedSampler tests passed successfully!" << std::endl;
// }

void test_timeNestedSampler(unsigned int n_parallel, int n_iterations) {
    omp_set_num_threads(n_parallel);
    // Setting up parameters for the NestedSampler
    fs::path project_root = find_project_root();
    fs::path test_dir = project_root / "build" / "test" / "temp"/ "testNestedSampler";
    fs::create_directories(test_dir);

    const std::string working_dir = test_dir;
    std::string out_file = "test_out.traj";
    std::string traj_file = "ns_test.traj";
    std::string walker_file = "ns_test.walkers";
    std::string energies_file = "ns_test.energies";
    std::string debug_file = "ns_test.debug";

    int walklength = 100;
    double pressure = 1.0;
    double step_adjust_factor = 1.5;
    int n_samples_per_move_type = 20;
    unsigned int rng_seed = 42;
    double min_volume_per_atom = 0.5;
    double max_volume_per_atom = 100.0;
    int n_walkers = 50;
    int n_atoms = 4;
    double min_distance = 1.5;
    double cell_min_aspect_ratio = 0.9;

    // VolumeStepDriver parameters
    double volume_ncalls = 10;
    double volume_step_size = 0.1;
    double volume_step_size_max = 1.0;
    double volume_min_rate = 0.2;
    double volume_max_rate = 0.5;
    bool volume_flat_V_prior = false;

    // StretchStepDriver parameters
    double stretch_ncalls = 10;
    double stretch_step_size = 0.1;
    double stretch_step_size_max = 1.0;
    double stretch_min_rate = 0.2;
    double stretch_max_rate = 0.5;

    // ShearStepDriver parameters
    double shear_ncalls = 10;
    double shear_step_size = 0.1;
    double shear_step_size_max = 1.0;
    double shear_min_rate = 0.2;
    double shear_max_rate = 0.5;

    // SweepStepDriver parameters
    double sweep_ncalls = 10;
    double sweep_step_size = 1.0;
    double sweep_step_size_max = 5.0;
    double sweep_min_rate = 0.2;
    double sweep_max_rate = 0.5;
    
    int adjust_stepsize_interval = 100;
    int monitor_accrates_interval = 10;
    int traj_interval = 5;
    int snapshot_interval = 20;

    auto model = make_shared<JaglaModel>(pressure);

    // Initialize the sampler
    NestedSampler sampler(
        false,
        working_dir,
        out_file,
        traj_file,
        walker_file,
        energies_file,
        debug_file,

        model,

        walklength,
        pressure,
        step_adjust_factor,
        n_samples_per_move_type,
        rng_seed,
        min_volume_per_atom,
        max_volume_per_atom,
        n_walkers,
        n_atoms,
        n_parallel,
        min_distance,
        cell_min_aspect_ratio,

        // SweepStepDriver parameters
        sweep_ncalls,
        sweep_step_size,
        sweep_step_size_max,
        sweep_min_rate,
        sweep_max_rate,
        // VolumeStepDriver parameters
        volume_ncalls,
        volume_step_size,
        volume_step_size_max,
        volume_min_rate,
        volume_max_rate,
        volume_flat_V_prior,
        // StretchStepDriver parameters
        stretch_ncalls,
        stretch_step_size,
        stretch_step_size_max,
        stretch_min_rate,
        stretch_max_rate,
        // ShearStepDriver parameters
        shear_ncalls,
        shear_step_size,
        shear_step_size_max,
        shear_min_rate,
        shear_max_rate,

        adjust_stepsize_interval,
        monitor_accrates_interval,
        traj_interval,
        snapshot_interval
    );

    sampler.initializeWalkers();

    auto w0 = sampler.get_walkers();
    sampler.nsIteration();
    auto w1 = sampler.get_walkers();
    assert (w0 != w1);

    // Measure time taken for the nested sampling run
    auto start_time = std::chrono::high_resolution_clock::now();
    sampler.run(n_iterations);
    auto end_time = std::chrono::high_resolution_clock::now();

    std::chrono::duration<double> duration = end_time - start_time;
    std::cout << "Nested Sampling with " << n_parallel << " cores took " << duration.count() << " seconds.\n";
}

// Main function to run all tests
int main() {
    std::cout << "Running NestedSampler tests..." << std::endl;
    // testNestedSampler();

    int n_iterations = 10;  
    test_timeNestedSampler(1, n_iterations);
    test_timeNestedSampler(2, n_iterations);
    test_timeNestedSampler(4, n_iterations);
    return 0;
}
