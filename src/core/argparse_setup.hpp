// argparse_setup.hpp
#ifndef ARGPARSE_SETUP_HPP
#define ARGPARSE_SETUP_HPP

#include <filesystem>
#include <iostream>
#include <chrono>
#include <memory>
#include <vector>
#include <iostream>
#include <filesystem>
#include <string>
#include <argparse.hpp>

using namespace std;
namespace fs = filesystem;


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

void setupArgumentParser(argparse::ArgumentParser &program) {
    // Define command-line arguments
    program.add_argument("--log_file")
        .help("File to write logs. Use '' for stdout")
        .default_value("")
        .required();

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

    program.add_argument("--pressure")
        .help("Pressure for JaglaModel")
        .default_value(1.0)
        .scan<'g', double>();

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
        .default_value(static_cast<int>(42))
        .scan<'i', int>();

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
        .default_value(static_cast<int>(2))
        .scan<'i', int>();

    program.add_argument("--n_walkers")
        .help("Number of walkers in the simulation")
        .default_value(static_cast<int>(100))
        .scan<'i', int>();

    program.add_argument("--n_atoms")
        .help("Number of atoms in the simulation")
        .default_value(static_cast<int>(8))
        .scan<'i', int>();

    program.add_argument("--n_parallel")
        .help("Number of atoms in the simulation")
        .default_value(static_cast<int>(1))
        .scan<'i', int>();

    program.add_argument("--init_min_distance")
        .help("Minimum distance between atoms")
        .default_value(1.5)
        .scan<'g', double>();

    program.add_argument("--init_min_volume_per_atom")
        .help("Minimum volume of initialized cell")
        .default_value(10.)
        .scan<'g', double>();

    program.add_argument("--init_max_volume_per_atom")
        .help("Maximum volume of initialized cell")
        .default_value(100.)
        .scan<'g', double>();

    program.add_argument("--init_mode")
        .help("Controls how atoms are placed in walker initialization. Supports random and grid.")
        .default_value("grid");

    program.add_argument("--cell_min_aspect_ratio")
        .help("Minimum cell aspect ratio for shear/stretch steps")
        .default_value(0.9)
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
        .default_value(10.0)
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

    // Parameters specific to ToyStepDriver
    program.add_argument("--toy_atom_ncalls")
        .help("Number of calls for toy atom moves")
        .default_value(0)
        .scan<'i', int>();

    program.add_argument("--toy_volume_ncalls")
        .help("Number of calls for toy volume moves")
        .default_value(0)
        .scan<'i', int>();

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

    program.add_argument("--append_walkers")
        .help("Whether to apend walkers to file or overwrite")
        .default_value(false)
        .implicit_value(true);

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

    program.add_argument("--swap_pool_size")
        .help("Size of subpool to reduce MPI communications in replica exchange")
        .default_value(-1)
        .scan<'i', int>();

    program.add_argument("--swap_interval")
        .help("Perform swaps every swap_intervalth iteration")
        .default_value(-1)
        .scan<'i', int>();

    program.add_argument("--potential_model")
        .help("Type of potential used. Currently available: Jagla, LJ")
        .default_value("Jagla");

    // Define arguments for Lennard-Jones parameters with default values
    program.add_argument("--lj_epsilon")
        .help("Lennard-Jones epsilon parameter")
        .default_value(1.0)
        .scan<'g', double>();  // 'g' for general floating point, double precision

    program.add_argument("--lj_sigma")
        .help("Lennard-Jones sigma parameter")
        .default_value(1.0)
        .scan<'g', double>();

    program.add_argument("--lj_cutoff")
        .help("Lennard-Jones cutoff distance")
        .default_value(3.0)
        .scan<'g', double>();

    program.add_argument("--lj_cutoff_type")
        .help("Lennard-Jones cutoff distance")
        .default_value("simple");

    // Define arguments for Jagla potential parameters with default values
    program.add_argument("--jagla_sigma")
        .help("Jagla potential sigma parameter")
        .default_value(1.0)
        .scan<'g', double>();

    program.add_argument("--jagla_d_a")
        .help("Jagla potential d/a parameter")
        .default_value(1.72)
        .scan<'g', double>();

    program.add_argument("--jagla_w_a")
        .help("Jagla potential attractive well depth (w_a)")
        .default_value(-1.0)
        .scan<'g', double>();

    program.add_argument("--jagla_w_r")
        .help("Jagla potential repulsive width (w_r)")
        .default_value(3.5)
        .scan<'g', double>();

    program.add_argument("--jagla_cutoff")
        .help("Jagla potential cutoff distance")
        .default_value(3.0)
        .scan<'g', double>();

    program.add_argument("--toy_params")
        .help("Parmeters for 1D toy model")
        .default_value(std::string("5.0,2.0,5.0,0.5,0.5,3.0,1.0,0.1"));

    program.add_argument("--toy_cutoff")
        .help("Toy model potential cutoff distance")
        .default_value(10.0)
        .scan<'g', double>();

    program.add_argument("--max_rejection")
        .help("Max. number of trials for rejection sampling")
        .default_value(10000)
        .scan<'i', int>();

}

#endif // ARGPARSE_SETUP_HPP
