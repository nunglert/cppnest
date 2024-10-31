#include <iostream>
#include <filesystem>
#include <string>
#include <argparse.hpp> // Include the Argparse header
#include "ReplicaNestedSampler.hpp"
#include "RNG.hpp"
#include <valgrind/callgrind.h>

// Function to parse a comma-separated string into a vector of doubles
std::vector<double> parse_pressures(const std::string& value) {
    std::vector<double> pressures;
    std::istringstream iss(value);
    std::string item;
    while (std::getline(iss, item, ',')) {
        pressures.push_back(std::stod(item));
    }
    return pressures;
}

// Function to print parsed arguments
void printAllArguments(const argparse::ArgumentParser& program, const std::vector<std::string>& argument_names) {
    std::cout << "Parsed Parameters:" << std::endl;
    std::cout << "------------------" << std::endl;

    for (const auto& arg_name : argument_names) {
        try {
            // Get the argument as a string representation
            std::string value = program.present(arg_name)
                                ? program.get<std::string>(arg_name)
                                : "Not provided";
            std::cout << std::left << std::setw(25) << arg_name << ": " << value << std::endl;
        } catch (const std::exception& e) {
            std::cerr << "Error reading argument " << arg_name << ": " << e.what() << std::endl;
        }
    }

    std::cout << "------------------" << std::endl;
}


int main(int argc, char* argv[]) {
    // Initialize argument parser
    argparse::ArgumentParser program("NestedSampler Runner");

    // Define command-line arguments
    program.add_argument("--debug")
        .help("Whether to write debug information with DebugNS")
        .default_value(false)
        .implicit_value(true);

    program.add_argument("--working_dir")
        .help("Working dir where files are written")
        .default_value(std::string(std::filesystem::current_path()))
        .required();

    program.add_argument("--walklength")
        .help("Length of the random walk")
        .default_value(100)
        .scan<'i', int>();

    program.add_argument("--pressures")
        .help("Pressures (comma-separated)")
        .default_value(std::string("0.0,1.0,2.0,3.0,4.0"));

    program.add_argument("--step_adjust_factor")
        .help("Step size adjustment factor")
        .default_value(1.5)
        .scan<'g', double>();

    program.add_argument("--n_samples_per_move_type")
        .help("Number of samples for stepsize adjustment")
        .default_value(100)
        .scan<'i', int>();

    program.add_argument("--rng_seed")
        .help("Random number generator seed")
        .default_value(static_cast<unsigned int>(42))
        .scan<'i', unsigned int>();

    program.add_argument("--min_volume_per_atom")
        .help("Minimum volume per atom")
        .default_value(0.5)
        .scan<'g', double>();

    program.add_argument("--max_volume_per_atom")
        .help("Maximum volume per atom")
        .default_value(100.0)
        .scan<'g', double>();

    program.add_argument("--n_replicas")
        .help("Number of replicas in the simulation")
        .default_value(static_cast<unsigned int>(2))
        .scan<'i', unsigned int>();

    program.add_argument("--n_walkers")
        .help("Number of walkers in the simulation")
        .default_value(static_cast<unsigned int>(100))
        .scan<'i', unsigned int>();

    program.add_argument("--n_atoms")
        .help("Number of atoms in the simulation")
        .default_value(static_cast<unsigned int>(8))
        .scan<'i', unsigned int>();

    program.add_argument("--n_parallel")
        .help("Number of atoms in the simulation")
        .default_value(static_cast<unsigned int>(1))
        .scan<'i', unsigned int>();

    program.add_argument("--min_distance")
        .help("Minimum distance between atoms")
        .default_value(1.5)
        .scan<'g', double>();

    program.add_argument("--cell_min_aspect_ratio")
        .help("Minimum cell aspect ratio for shear/stretch steps")
        .default_value(0.9)
        .scan<'g', double>();

    // Parameters specific to VolumeStepDriver
    program.add_argument("--volume_ncalls")
        .help("Number of calls for volume adjustment")
        .default_value(10)
        .scan<'i', int>();

    program.add_argument("--volume_step_size")
        .help("Step size for volume adjustment")
        .default_value(1.)
        .scan<'g', double>();

    program.add_argument("--volume_step_size_max")
        .help("Maximum step size for volume adjustment")
        .default_value(1.0)
        .scan<'g', double>();

    program.add_argument("--volume_min_rate")
        .help("Minimum acceptance rate for volume adjustment")
        .default_value(0.2)
        .scan<'g', double>();

    program.add_argument("--volume_max_rate")
        .help("Maximum acceptance rate for volume adjustment")
        .default_value(0.5)
        .scan<'g', double>();

    program.add_argument("--volume_flat_V_prior")
        .help("Flat volume prior for volume adjustment")
        .default_value(false)
        .implicit_value(true);

    // Parameters specific to StretchStepDriver
    program.add_argument("--stretch_ncalls")
        .help("Number of calls for stretch adjustment")
        .default_value(10)
        .scan<'i', int>();

    program.add_argument("--stretch_step_size")
        .help("Step size for stretch adjustment")
        .default_value(1.)
        .scan<'g', double>();

    program.add_argument("--stretch_step_size_max")
        .help("Maximum step size for stretch adjustment")
        .default_value(1.0)
        .scan<'g', double>();

    program.add_argument("--stretch_min_rate")
        .help("Minimum acceptance rate for stretch adjustment")
        .default_value(0.2)
        .scan<'g', double>();

    program.add_argument("--stretch_max_rate")
        .help("Maximum acceptance rate for stretch adjustment")
        .default_value(0.5)
        .scan<'g', double>();

    // Parameters specific to ShearStepDriver
    program.add_argument("--shear_ncalls")
        .help("Number of calls for shear adjustment")
        .default_value(10)
        .scan<'i', int>();

    program.add_argument("--shear_step_size")
        .help("Step size for shear adjustment")
        .default_value(1.)
        .scan<'g', double>();

    program.add_argument("--shear_step_size_max")
        .help("Maximum step size for shear adjustment")
        .default_value(1.0)
        .scan<'g', double>();

    program.add_argument("--shear_min_rate")
        .help("Minimum acceptance rate for shear adjustment")
        .default_value(0.2)
        .scan<'g', double>();

    program.add_argument("--shear_max_rate")
        .help("Maximum acceptance rate for shear adjustment")
        .default_value(0.5)
        .scan<'g', double>();

    // Parameters specific to SweepStepDriver
    program.add_argument("--sweep_ncalls")
        .help("Number of calls for atomic sweep")
        .default_value(10)
        .scan<'i', int>();

    program.add_argument("--sweep_step_size")
        .help("Step size for atomic sweep")
        .default_value(0.1)
        .scan<'g', double>();

    program.add_argument("--sweep_step_size_max")
        .help("Maximum step size for atomic sweep")
        .default_value(1.0)
        .scan<'g', double>();

    program.add_argument("--sweep_min_rate")
        .help("Minimum acceptance rate for atomic sweep")
        .default_value(0.2)
        .scan<'g', double>();

    program.add_argument("--sweep_max_rate")
        .help("Maximum acceptance rate for atomic sweep")
        .default_value(0.5)
        .scan<'g', double>();

    program.add_argument("--n_iterations")
        .help("Maximum number of iterations for nested sampling")
        .default_value(500)
        .scan<'i', int>();

    program.add_argument("--adjust_stepsize_interval")
        .help("Interval for stepsize adjustment")
        .default_value(100)
        .scan<'i', int>();

    program.add_argument("--monitor_accrates_interval")
        .help("Interval for printing current acceptance rates")
        .default_value(100)
        .scan<'i', int>();

    program.add_argument("--snapshot_interval")
        .help("Interval for saving current set of walkers")
        .default_value(10000)
        .scan<'i', int>();

    program.add_argument("--traj_interval")
        .help("Interval for saving samples")
        .default_value(10)
        .scan<'i', int>();

    program.add_argument("--snapshot_clean")
        .help("Clean older walker snapshot")
        .default_value(true)
        .implicit_value(true);

    program.add_argument("--num_exchange_cycles")
        .help("Number of replica exchange swaps attempted in sequence")
        .default_value(10)
        .scan<'i', int>();

    try {
        // Parse the arguments
        program.parse_args(argc, argv);
    }
    catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }

    // Extract arguments
    bool debug = program.get<bool>("--debug");
    std::string working_dir = program.get<std::string>("--working_dir");
    int walklength = program.get<int>("--walklength");
    std::vector<double> pressures = parse_pressures(program.get<std::string>("--pressures"));
    double step_adjust_factor = program.get<double>("--step_adjust_factor");
    int n_samples_per_move_type = program.get<int>("--n_samples_per_move_type");
    unsigned int rng_seed = program.get<unsigned int>("--rng_seed");
    double min_volume_per_atom = program.get<double>("--min_volume_per_atom");
    double max_volume_per_atom = program.get<double>("--max_volume_per_atom");

    // unsigned int n_replicas = program.get<unsigned int>("--n_replicas");
    unsigned int n_walkers = program.get<unsigned int>("--n_walkers");
    unsigned int n_atoms = program.get<unsigned int>("--n_atoms");
    unsigned int n_parallel = program.get<unsigned int>("--n_parallel");
    double min_distance = program.get<double>("--min_distance");
    double cell_min_aspect_ratio = program.get<double>("--cell_min_aspect_ratio");

    // VolumeStepDriver parameters
    double volume_ncalls = program.get<int>("--volume_ncalls");
    double volume_step_size = program.get<double>("--volume_step_size");
    double volume_step_size_max = program.get<double>("--volume_step_size_max");
    double volume_min_rate = program.get<double>("--volume_min_rate");
    double volume_max_rate = program.get<double>("--volume_max_rate");
    bool volume_flat_V_prior = program.get<bool>("--volume_flat_V_prior");

    // StretchStepDriver parameters
    double stretch_ncalls = program.get<int>("--stretch_ncalls");
    double stretch_step_size = program.get<double>("--stretch_step_size");
    double stretch_step_size_max = program.get<double>("--stretch_step_size_max");
    double stretch_min_rate = program.get<double>("--stretch_min_rate");
    double stretch_max_rate = program.get<double>("--stretch_max_rate");

    // ShearStepDriver parameters
    double shear_ncalls = program.get<int>("--shear_ncalls");
    double shear_step_size = program.get<double>("--shear_step_size");
    double shear_step_size_max = program.get<double>("--shear_step_size_max");
    double shear_min_rate = program.get<double>("--shear_min_rate");
    double shear_max_rate = program.get<double>("--stretch_max_rate");

    // SweepStepDriver parameters
    double sweep_ncalls = program.get<int>("--sweep_ncalls");
    double sweep_step_size = program.get<double>("--sweep_step_size");
    double sweep_step_size_max = program.get<double>("--sweep_step_size_max");
    double sweep_min_rate = program.get<double>("--sweep_min_rate");
    double sweep_max_rate = program.get<double>("--sweep_max_rate");

    int n_iterations = program.get<int>("--n_iterations");
    int adjust_stepsize_interval = program.get<int>("--adjust_stepsize_interval");
    int monitor_accrates_interval = program.get<int>("--monitor_accrates_interval");
    int traj_interval = program.get<int>("--traj_interval");
    int snapshot_interval = program.get<int>("--snapshot_interval");
    int num_exchange_cycles = program.get<int>("--num_exchange_cycles");
    
    // Initialize NestedSampler with parsed arguments
    try {
        ReplicaNestedSampler sampler(
            debug,
            working_dir,
            rng_seed,
            // n_replicas,
            n_iterations,
            walklength,
            pressures,
            step_adjust_factor,
            n_samples_per_move_type,
            min_volume_per_atom,
            max_volume_per_atom,
            n_walkers,
            n_atoms,
            n_parallel,
            min_distance,
            cell_min_aspect_ratio,

            sweep_ncalls,
            sweep_step_size,
            sweep_step_size_max,
            sweep_min_rate,
            sweep_max_rate,
            
            volume_ncalls,
            volume_step_size,
            volume_step_size_max,
            volume_min_rate,
            volume_max_rate,
            volume_flat_V_prior,

            stretch_ncalls,
            stretch_step_size,
            stretch_step_size_max,
            stretch_min_rate,
            stretch_max_rate,

            shear_ncalls,
            shear_step_size,
            shear_step_size_max,
            shear_min_rate,
            shear_max_rate,

            adjust_stepsize_interval,
            monitor_accrates_interval,
            traj_interval,
            snapshot_interval,

            num_exchange_cycles
        );

        // Run the nested sampling process
        CALLGRIND_START_INSTRUMENTATION;
        sampler.run_all();
        CALLGRIND_STOP_INSTRUMENTATION;
    }
    catch (const std::exception& e) {
        std::cerr << "Error initializing NestedSampler: " << e.what() << std::endl;
        return 1;
    }

    std::cout << "Nested sampling completed successfully!" << std::endl;
    return 0;
}
