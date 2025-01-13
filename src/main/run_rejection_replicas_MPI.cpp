#include "NestedSamplerRejection.hpp"
#include "ReplicaExchange.hpp"
#include "ReplicaNestedSamplerRejection.hpp"
#include <filesystem>
#include <iostream>
#include <chrono>
#include <unistd.h>
#include <memory>
#include <vector>
#include <mpi.h>
#include <iostream>
#include <filesystem>
#include <string>
#include "argparse_setup.hpp" // Include the Argparse header
#include "RNG.hpp"
#include <valgrind/callgrind.h>


using namespace std;
namespace fs = filesystem;


int main(int argc, char* argv[]) {

    // uncomment for MPI debugging
    // {
    //     int i = 0;
    //     while (i == 0) {
    //         sleep(5);
    //     }
    // }

    // Initialize MPI
    MPI_Init(&argc, &argv);

    // Get the MPI rank and size
    int mpi_rank, mpi_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);

    // Initialize argument parser
    argparse::ArgumentParser program("ReplicaNestedSamplerMPI Runner");
    setupArgumentParser(program);

    try {
        // Parse the arguments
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
    int walklength = program.get<int>("--walklength");
    std::vector<double> pressures = parse_pressures(program.get<std::string>("--pressures"));
    double step_adjust_factor = program.get<double>("--step_adjust_factor");
    int n_samples_per_move_type = program.get<int>("--n_samples_per_move_type");
    int rng_seed = program.get<int>("--rng_seed");
    double min_volume_per_atom = program.get<double>("--min_volume_per_atom");
    double max_volume_per_atom = program.get<double>("--max_volume_per_atom");

    // unsigned int n_replicas = program.get<unsigned int>("--n_replicas");
    int n_walkers = program.get<int>("--n_walkers");
    int n_atoms = program.get<int>("--n_atoms");
    int n_parallel = program.get<int>("--n_parallel");
    double init_min_distance = program.get<double>("--init_min_distance");
    double init_min_volume_per_atom = program.get<double>("--init_min_volume_per_atom");
    double init_max_volume_per_atom = program.get<double>("--init_max_volume_per_atom");
    std::string init_mode = program.get<std::string>("--init_mode");
    double cell_min_aspect_ratio = program.get<double>("--cell_min_aspect_ratio");

    // SweepStepDriver parameters
    int sweep_ncalls = program.get<int>("--sweep_ncalls");
    double sweep_step_size = program.get<double>("--sweep_step_size");
    double sweep_step_size_max = program.get<double>("--sweep_step_size_max");
    double sweep_min_rate = program.get<double>("--sweep_min_rate");
    double sweep_max_rate = program.get<double>("--sweep_max_rate");

    // VolumeStepDriver parameters
    int volume_ncalls = program.get<int>("--volume_ncalls");
    double volume_step_size = program.get<double>("--volume_step_size");
    double volume_step_size_max = program.get<double>("--volume_step_size_max");
    double volume_min_rate = program.get<double>("--volume_min_rate");
    double volume_max_rate = program.get<double>("--volume_max_rate");
    bool volume_flat_V_prior = program.get<bool>("--volume_flat_V_prior");

    // StretchStepDriver parameters
    int stretch_ncalls = program.get<int>("--stretch_ncalls");
    double stretch_step_size = program.get<double>("--stretch_step_size");
    double stretch_step_size_max = program.get<double>("--stretch_step_size_max");
    double stretch_min_rate = program.get<double>("--stretch_min_rate");
    double stretch_max_rate = program.get<double>("--stretch_max_rate");

    // ShearStepDriver parameters
    int shear_ncalls = program.get<int>("--shear_ncalls");
    double shear_step_size = program.get<double>("--shear_step_size");
    double shear_step_size_max = program.get<double>("--shear_step_size_max");
    double shear_min_rate = program.get<double>("--shear_min_rate");
    double shear_max_rate = program.get<double>("--stretch_max_rate");
    
    // ToyStepDriver parameters
    int toy_atom_ncalls = program.get<int>("--toy_atom_ncalls");
    int toy_volume_ncalls = program.get<int>("--toy_volume_ncalls");

    int n_iterations = program.get<int>("--n_iterations");
    int adjust_stepsize_interval = program.get<int>("--adjust_stepsize_interval");
    int monitor_accrates_interval = program.get<int>("--monitor_accrates_interval");
    int traj_interval = program.get<int>("--traj_interval");
    int snapshot_interval = program.get<int>("--snapshot_interval");
    bool append_walkers = program.get<bool>("--append_walkers");
    int num_exchange_cycles = program.get<int>("--num_exchange_cycles");
    int swap_pool_size = program.get<int>("--swap_pool_size");
    int swap_interval = program.get<int>("--swap_interval");
    std::string potential_model = program.get<std::string>("--potential_model");
    int max_rejection = program.get<int>("--max_rejection");
    
    if (min_volume_per_atom > init_min_volume_per_atom) {
        throw std::runtime_error(
            "init_min_volume_per_atom should always be slightly larger than "
            "min_volume_per_atom"
        );
    }
    if (max_volume_per_atom < init_max_volume_per_atom) {
        throw std::runtime_error(
            "init_max_volume_per_atom should always be slightly smaller than "
            "max_volume_per_atom"
        );
    }


    if (
        potential_model != "Toy" && (
            (toy_atom_ncalls != 0) | (toy_volume_ncalls !=0)
        )
    ) {
        throw std::runtime_error("Toy moves are only allowed for potential_model=Toy!");
    }

    if (
        potential_model == "Toy" && (
            (sweep_ncalls != 0) | (volume_ncalls !=0) | (stretch_ncalls !=0) | (shear_ncalls !=0) 
        )
    ) {
        throw std::runtime_error("Standard 3D moves are not allowed for potential_model=Toy!");
    }
    

    // Initialize NestedSampler with parsed arguments
    try {
        
        shared_ptr<InteractionModelBase> interaction_model;
        if (potential_model == "Jagla") {
            interaction_model = make_shared<JaglaModel>(
                program.get<double>("--jagla_sigma"),
                program.get<double>("--jagla_d_a"),
                program.get<double>("--jagla_w_a"),
                program.get<double>("--jagla_w_r"),
                program.get<double>("--jagla_cutoff")
            );
        } else if (potential_model == "LJ") {
            interaction_model = make_shared<LennardJonesModel>(
                program.get<double>("--lj_epsilon"),
                program.get<double>("--lj_sigma"),
                program.get<double>("--lj_cutoff"),
                program.get<std::string>("--lj_cutoff_type")
            );
        } else if (potential_model == "LAMMPS") {
            interaction_model = make_shared<LennardJonesModelLAMMPS>(
                program.get<double>("--lj_epsilon"),
                program.get<double>("--lj_sigma"),
                program.get<double>("--lj_cutoff")
            );
        } else if (potential_model == "Toy") {
            interaction_model = make_shared<ToyModel>(
                program.get<double>("--toy_cutoff"),
                parse_pressures(program.get<std::string>("--toy_params"))
            );
        } else {
            throw runtime_error("Unknown potential_model!");
        }


        RejectionReplicaNestedSamplerMPI sampler(
            debug,
            working_dir,
            log_file,
            rng_seed,
            n_iterations,

            interaction_model,

            walklength,
            pressures,
            step_adjust_factor,
            n_samples_per_move_type,
            min_volume_per_atom,
            max_volume_per_atom,
            n_walkers,
            n_atoms,
            n_parallel,
            init_min_distance,
            init_min_volume_per_atom,
            init_max_volume_per_atom,
            init_mode,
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

            toy_atom_ncalls,
            toy_volume_ncalls,

            adjust_stepsize_interval,
            monitor_accrates_interval,
            traj_interval,
            snapshot_interval,
            append_walkers,

            num_exchange_cycles,
            swap_pool_size,
            swap_interval,

            potential_model,
            max_rejection
        );

        sampler.run_all();

    } catch (const std::exception& e) {

        if (mpi_rank == 0) {
            std::cerr << "Error running NestedSampler: " << e.what() << std::endl;
            std::cerr.flush();
        }
        MPI_Barrier(MPI_COMM_WORLD); // assert that Error msg can be printed on rank 0
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    if (mpi_rank == 0) {
        std::cout << "Nested sampling completed successfully!" << std::endl;
    }

    // Finalize MPI
    MPI_Finalize();
    return 0;
}


