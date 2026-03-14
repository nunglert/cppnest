#include <iostream>
#include <filesystem>
#include <string>
#include <argparse.hpp> // Include the Argparse header
#include "NestedSampler.hpp"
#include "argparse_setup.hpp"
#include "RNG.hpp"
#include <valgrind/callgrind.h>

using namespace std;

int main(int argc, char* argv[]) {

    // Initialize argument parser
    argparse::ArgumentParser program("NestedSampler Runner");

    program.add_argument("--out_file")
        .help("Output filename for general logging")
        .default_value(std::string("ns.out")).required();

    program.add_argument("--traj_file")
        .help("Output filename for trajectory file")
        .default_value(std::string("ns.traj")).required();

    program.add_argument("--walker_file")
        .help("Output filename for walker configurations")
        .default_value(std::string("ns.walkers")).required();

    program.add_argument("--energies_file")
        .help("Output filename for energies file")
        .default_value(std::string("ns.energies")).required();

    program.add_argument("--debug_file")
        .help("Output filename for debug file")
        .default_value(std::string("ns.debug")).required();

    setupArgumentParser(program);

    try {
        // Parse the arguments
        program.parse_args(argc, argv);
    }
    catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }


    // auto args = program.get_argument_map();

    // for (auto it = args.begin(); it != args.end(); ++it) {
    //     std::cout << it->first < << std::endl;
    // }

    // Extract arguments
    bool debug = program.get<bool>("--debug");
    std::string working_dir = program.get<std::string>("--working_dir");
    std::string out_file = program.get<std::string>("--out_file");
    std::string traj_file = program.get<std::string>("--traj_file");
    std::string walker_file = program.get<std::string>("--walker_file");
    std::string energies_file = program.get<std::string>("--energies_file");
    std::string debug_file = program.get<std::string>("--debug_file");
    int walklength = program.get<int>("--walklength");
    double pressure = program.get<double>("--pressure");
    double step_adjust_factor = program.get<double>("--step_adjust_factor");
    int n_samples_per_move_type = program.get<int>("--n_samples_per_move_type");
    int rng_seed = program.get<int>("--rng_seed");
    double min_volume_per_atom = program.get<double>("--min_volume_per_atom");
    double max_volume_per_atom = program.get<double>("--max_volume_per_atom");
    int n_walkers = program.get<int>("--n_walkers");
    int n_atoms = program.get<int>("--n_atoms");
    int n_parallel = program.get<int>("--n_parallel");
    double init_min_distance = program.get<double>("--init_min_distance");
    double init_min_volume_per_atom = program.get<double>("--init_min_volume_per_atom");
    double init_max_volume_per_atom = program.get<double>("--init_max_volume_per_atom");
    std::string init_mode = program.get<std::string>("--init_mode");
    double cell_min_aspect_ratio = program.get<double>("--cell_min_aspect_ratio");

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

    // SweepStepDriver parameters
    int sweep_ncalls = program.get<int>("--sweep_ncalls");
    double sweep_step_size = program.get<double>("--sweep_step_size");
    double sweep_step_size_max = program.get<double>("--sweep_step_size_max");
    double sweep_min_rate = program.get<double>("--sweep_min_rate");
    double sweep_max_rate = program.get<double>("--sweep_max_rate");

    // ToyStepDriver parameters
    int toy_atom_ncalls = program.get<int>("--toy_atom_ncalls");
    int toy_volume_ncalls = program.get<int>("--toy_volume_ncalls");

    int n_iterations = program.get<int>("--n_iterations");
    int adjust_stepsize_interval = program.get<int>("--adjust_stepsize_interval");
    int monitor_accrates_interval = program.get<int>("--monitor_accrates_interval");
    int traj_interval = program.get<int>("--traj_interval");
    int snapshot_interval = program.get<int>("--snapshot_interval");
    bool append_walkers = program.get<bool>("--append_walkers");
    std::string potential_model = program.get<std::string>("--potential_model");


    // Initialize NestedSampler with parsed arguments
    try {

        unsigned int requested_cores = n_parallel;
        unsigned int max_threads = std::thread::hardware_concurrency();
        if (requested_cores <= max_threads) {
            omp_set_num_threads(requested_cores);
        } else {
            std::ostringstream oss;
            oss << "Error: Not enough OpenMP threads available! "
                << "Available threads: " << max_threads 
                << ", Required threads: " << requested_cores;
            throw runtime_error(oss.str());
        }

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
        }
#ifdef USE_LAMMPS
        else if (potential_model == "LAMMPS") {
            interaction_model = make_shared<LennardJonesModelLAMMPS>(
                program.get<double>("--lj_epsilon"),
                program.get<double>("--lj_sigma"),
                program.get<double>("--lj_cutoff")
            );
        }
#endif
        else if (potential_model == "Toy") {
            interaction_model = make_shared<ToyModel>(
                program.get<double>("--toy_cutoff"),
                parse_pressures(program.get<std::string>("--toy_params"))
            );
        } else {
            throw runtime_error("Unknown potential_model!");
        }

        NestedSampler sampler(
            debug,
            working_dir,
            out_file,
            traj_file,
            walker_file,
            energies_file,
            debug_file,

            interaction_model,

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

            potential_model
        );

        // Run the nested sampling process
        CALLGRIND_START_INSTRUMENTATION;
        sampler.run(n_iterations);
        CALLGRIND_STOP_INSTRUMENTATION;
    }
    catch (const std::exception& e) {
        std::cerr << "Error initializing NestedSampler: " << e.what() << std::endl;
        return 1;
    }


    std::cout << "Nested sampling completed successfully!" << std::endl;
    return 0;
}
