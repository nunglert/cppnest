#include "NestedSamplerRejection.hpp"
#include "ReplicaExchange.hpp"
#include "ReplicaNestedSamplerRejection.hpp"
#include <filesystem>
#include <iostream>
#include <memory>
#include <vector>
#include <mpi.h>
#include <string>
#include <argparse.hpp>
#include "RNG.hpp"

using namespace std;

// Function to parse a comma-separated string into a vector of doubles
static std::vector<double> parse_pressures_local(const std::string& value) {
    std::vector<double> pressures;
    std::istringstream iss(value);
    std::string item;
    while (std::getline(iss, item, ',')) {
        pressures.push_back(std::stod(item));
    }
    return pressures;
}


int main(int argc, char* argv[]) {

    // Initialize MPI
    MPI_Init(&argc, &argv);

    // Get the MPI rank and size
    int mpi_rank, mpi_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);

    // Initialize argument parser
    argparse::ArgumentParser program("RejectionReplicaNestedSamplerMPI Runner (Toy model)");

    program.add_argument("--log_file")
        .help("File to write logs. Use '' for stdout")
        .default_value(std::string(""));

    program.add_argument("--debug")
        .help("Whether to write debug information")
        .default_value(false)
        .implicit_value(true);

    program.add_argument("--working_dir")
        .help("Working dir where files are written")
        .default_value(std::string(std::filesystem::current_path()));

    program.add_argument("--pressures")
        .help("Pressures (comma-separated)")
        .default_value(std::string("0.0,1.0,2.0,3.0,4.0"));

    program.add_argument("--rng_seed")
        .help("Random number generator seed")
        .default_value(42)
        .scan<'i', int>();

    program.add_argument("--min_volume_per_atom")
        .help("Minimum volume per atom")
        .default_value(0.5)
        .scan<'g', double>();

    program.add_argument("--max_volume_per_atom")
        .help("Maximum volume per atom")
        .default_value(100.0)
        .scan<'g', double>();

    program.add_argument("--n_walkers")
        .help("Number of walkers in the simulation")
        .default_value(100)
        .scan<'i', int>();

    program.add_argument("--n_parallel")
        .help("Number of parallel rejection samplers")
        .default_value(1)
        .scan<'i', int>();

    program.add_argument("--init_min_volume_per_atom")
        .help("Minimum volume for walker initialization")
        .default_value(0.5)
        .scan<'g', double>();

    program.add_argument("--init_max_volume_per_atom")
        .help("Maximum volume for walker initialization")
        .default_value(100.0)
        .scan<'g', double>();

    program.add_argument("--volume_flat_V_prior")
        .help("Flat volume prior")
        .default_value(false)
        .implicit_value(true);

    program.add_argument("--n_iterations")
        .help("Maximum number of nested sampling iterations")
        .default_value(500)
        .scan<'i', int>();

    program.add_argument("--traj_interval")
        .help("Interval for saving samples")
        .default_value(10)
        .scan<'i', int>();

    program.add_argument("--snapshot_interval")
        .help("Interval for saving current set of walkers")
        .default_value(10000)
        .scan<'i', int>();

    program.add_argument("--append_walkers")
        .help("Whether to append walkers to file or overwrite")
        .default_value(false)
        .implicit_value(true);

    program.add_argument("--num_exchange_cycles")
        .help("Number of replica exchange swaps attempted in sequence")
        .default_value(10)
        .scan<'i', int>();

    program.add_argument("--swap_pool_size")
        .help("Size of subpool to reduce MPI communications")
        .default_value(-1)
        .scan<'i', int>();

    program.add_argument("--swap_interval")
        .help("Perform swaps every Nth iteration")
        .default_value(-1)
        .scan<'i', int>();

    program.add_argument("--max_rejection")
        .help("Max number of trials for rejection sampling")
        .default_value(10000)
        .scan<'i', int>();

    program.add_argument("--toy_params")
        .help("Parameters for 1D toy model potential (comma-separated)")
        .default_value(std::string("5.0,2.0,5.0,0.5,0.5,3.0,1.0,0.1"));

    program.add_argument("--toy_cutoff")
        .help("Toy model potential cutoff distance")
        .default_value(10.0)
        .scan<'g', double>();

    try {
        program.parse_args(argc, argv);
    }
    catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }

    // Extract arguments
    std::string log_file = program.get<std::string>("--log_file");
    bool debug = program.get<bool>("--debug");
    std::string working_dir = program.get<std::string>("--working_dir");
    std::vector<double> pressures = parse_pressures_local(program.get<std::string>("--pressures"));
    int rng_seed = program.get<int>("--rng_seed");
    double min_volume_per_atom = program.get<double>("--min_volume_per_atom");
    double max_volume_per_atom = program.get<double>("--max_volume_per_atom");
    int n_walkers = program.get<int>("--n_walkers");
    int n_parallel = program.get<int>("--n_parallel");
    double init_min_volume_per_atom = program.get<double>("--init_min_volume_per_atom");
    double init_max_volume_per_atom = program.get<double>("--init_max_volume_per_atom");
    bool volume_flat_V_prior = program.get<bool>("--volume_flat_V_prior");
    int n_iterations = program.get<int>("--n_iterations");
    int traj_interval = program.get<int>("--traj_interval");
    int snapshot_interval = program.get<int>("--snapshot_interval");
    bool append_walkers = program.get<bool>("--append_walkers");
    int num_exchange_cycles = program.get<int>("--num_exchange_cycles");
    int swap_pool_size = program.get<int>("--swap_pool_size");
    int swap_interval = program.get<int>("--swap_interval");
    int max_rejection = program.get<int>("--max_rejection");

    try {
        auto interaction_model = make_shared<ToyModel>(
            program.get<double>("--toy_cutoff"),
            parse_pressures_local(program.get<std::string>("--toy_params"))
        );

        RejectionReplicaNestedSamplerMPI sampler(
            debug,
            working_dir,
            log_file,
            rng_seed,
            n_iterations,

            interaction_model,

            pressures,
            min_volume_per_atom,
            max_volume_per_atom,
            n_walkers,
            n_parallel,
            init_min_volume_per_atom,
            init_max_volume_per_atom,

            volume_flat_V_prior,

            traj_interval,
            snapshot_interval,
            append_walkers,

            num_exchange_cycles,
            swap_pool_size,
            swap_interval,

            max_rejection
        );

        sampler.run_all();

    } catch (const std::exception& e) {

        if (mpi_rank == 0) {
            std::cerr << "Error running RejectionNestedSampler: " << e.what() << std::endl;
            std::cerr.flush();
        }
        MPI_Barrier(MPI_COMM_WORLD);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    if (mpi_rank == 0) {
        std::cout << "Rejection nested sampling completed successfully!" << std::endl;
    }

    // Finalize MPI
    MPI_Finalize();
    return 0;
}
