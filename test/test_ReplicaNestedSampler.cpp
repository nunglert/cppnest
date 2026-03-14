#include <iostream>
#include <chrono>
#include <ReplicaNestedSampler.hpp>  // Ensure you have the correct path to this header file

using namespace std;

// Function to measure the execution time of ParallelNestedSampler
double measure_simulation_time(int num_samplers, int max_iterations) {
    // Run the parallel simulations
    std::vector<double> pressures(num_samplers, 0.1);

    auto interaction_model = make_shared<JaglaModel>();

    ReplicaNestedSampler parallel_sampler(
        false, // debug
        "",  // log_file
        ".", // working_dir
        0, // seed
        max_iterations,

        interaction_model,

        500,     // Walk length (example value)
        pressures,     // Base pressure (example value)
        1.5,     // Step size adjustment factor (example value)
        20,      // Samples per move type (example value)
        0.5,     // Min volume per atom (example value)
        100.0,   // Max volume per atom (example value)
        100,     // Number of walkers (example value)
        4,      // Number of atoms (example value)
        2,       // Number of internal parallel threads per NestedSampler (example value)
        1.5,     // Minimum distance between atoms (example value)
        10.,         // init_min_volume_per_atom
        99.,       // init_max_volume_per_atom
        "grid",     // init_mode
        0.9,      // cell_min_aspect_ratio

        10.0,    // Sweep step driver parameters (ncalls) (example value)
        0.1,     // Sweep step size (example value)
        1.0,     // Sweep step size max (example value)
        0.2,     // Sweep min rate (example value)
        0.5,     // Sweep max rate (example value)
        
        10.0,    // Volume step driver parameters (ncalls) (example value)
        1.0,     // Volume step size (example value)
        1.0,     // Volume step size max (example value)
        0.2,     // Volume min rate (example value)
        0.5,     // Volume max rate (example value)
        false,   // Flat volume prior (example value)

        10.0,    // stretch step driver parameters (ncalls) (example value)
        1.0,     // stretch step size (example value)
        1.0,     // stretch step size max (example value)
        0.2,     // stretch min rate (example value)
        0.5,     // stretch max rate (example value)

        10.0,    // shear step driver parameters (ncalls) (example value)
        1.0,     // shear step size (example value)
        1.0,     // shear step size max (example value)
        0.2,     // shear min rate (example value)
        0.5,     // shear max rate (example value)

        0,      // toy_atom_ncalls
        0,      // toy_volume_ncalls
        
        20,     // max adjust_stepsize_interval (example value)
        10,     // max monitor_accrates_interval (example value)
        10,      // max traj_interval (example value)
        50,      // max snapshot_interval (example value)
        false, // append_walkers

        10, // num_exchange_cycles
        
        "Jagla" // potential_model
    );

    auto start = std::chrono::high_resolution_clock::now();
    
    // Run all simulations
    parallel_sampler.run_all();

    // Record end time
    auto end = std::chrono::high_resolution_clock::now();

    // Calculate and return the duration in seconds
    std::chrono::duration<double> duration = end - start;
    return duration.count();
}

int main() {
    int max_iterations = 10;  // Number of iterations per simulation

    // Measure the execution time for 1, 2, and 4 simulations
    double time_1_simulation = measure_simulation_time(1, max_iterations);
    double time_2_simulations = measure_simulation_time(2, max_iterations);
    double time_3_simulations = measure_simulation_time(3, max_iterations);
    double time_4_simulations = measure_simulation_time(4, max_iterations);

    // Print the results
    std::cout << "Time for 1 simulation: " << time_1_simulation << " seconds" << std::endl;
    std::cout << "Time for 2 simulations in parallel: " << time_2_simulations << " seconds" << std::endl;
    std::cout << "Time for 3 simulations in parallel: " << time_3_simulations << " seconds" << std::endl;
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
