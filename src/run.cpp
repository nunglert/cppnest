#include <argparse.hpp>
#include <iostream>
#include <filesystem>

#include "ReplicaExchange.hpp"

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

int main(int argc, char* argv[]) {
    argparse::ArgumentParser program("ReplicaExchangeNestedSampling");

    program.add_argument("--n_configs")
        .help("Number of configurations")
        .default_value(5)
        .scan<'i', int>();

    program.add_argument("--swap_every")
        .help("Swap every N iterations")
        .default_value(1)
        .scan<'i', int>();

    program.add_argument("--outfile_name")
        .help("Output file name")
        .default_value(std::string("exchange_matrix.data"));

    program.add_argument("--pressures")
        .help("Pressures (comma-separated)")
        .default_value(std::string("0.0,1.0,2.0,3.0,4.0"));

    program.add_argument("--n_iterations")
        .help("Number of iterations")
        .default_value(10000)
        .scan<'i', int>();

    program.add_argument("--handle_stepsize_every")
        .help("Handle stepsize every N iterations")
        .default_value(100)
        .scan<'i', int>();

    program.add_argument("--monitor_acceptance_every")
        .help("Monitor acceptance every N iterations")
        .default_value(100)
        .scan<'i', int>();

    program.add_argument("--n_walkers")
        .help("Number of walkers")
        .default_value(50)
        .scan<'i', int>();

    program.add_argument("--n_walklength")
        .help("Walk length")
        .default_value(100)
        .scan<'i', int>();

    program.add_argument("--latt_max")
        .help("Maximum lattice parameter")
        .default_value(10.0)
        .scan<'g', double>();

    program.add_argument("--latt_min")
        .help("Minimum lattice parameter")
        .default_value(0.1)
        .scan<'g', double>();

    program.add_argument("--cutoff")
        .help("Cutoff distance")
        .default_value(10.0)
        .scan<'g', double>();

    program.add_argument("--sc_dim")
        .help("Supercell dimension")
        .default_value(10)
        .scan<'i', int>();

    program.add_argument("--stepsize_atom")
        .help("Stepsize for atom moves")
        .default_value(1.0)
        .scan<'g', double>();

    program.add_argument("--stepsize_vol")
        .help("Stepsize for volume moves")
        .default_value(1.0)
        .scan<'g', double>();

    program.add_argument("--vol_prob")
        .help("Probability of volume moves")
        .default_value(0.5)
        .scan<'g', double>();

    program.add_argument("--save_walkers_every")
        .help("Save walkers every N iterations")
        .default_value(500)
        .scan<'i', int>();

    program.add_argument("--energy_convergence")
        .help("Energy convergence threshold")
        .default_value(1e-6)
        .scan<'g', double>();

    program.add_argument("--grid_size")
        .help("Grid size for PES map")
        .default_value(500)
        .scan<'i', int>();

    program.add_argument("--potential_params")
        .help("Parameters for the pair potential")
        .default_value(std::string("5.0,2.0,5.0,0.5,0.5,3.0,1.0,0.1"));

    program.add_argument("--savepath")
        .help("Path where output files are saved")
        .default_value(filesystem::current_path().string());

    try {
        program.parse_args(argc, argv);
    } catch (const std::runtime_error& err) {
        std::cerr << err.what() << std::endl;
        std::cerr << program;
        std::exit(1);
    }

    int n_configs = program.get<int>("--n_configs");
    int swap_every = program.get<int>("--swap_every");
    std::string outfile_name = program.get<std::string>("--outfile_name");
    std::vector<double> pressures = parse_pressures(program.get<std::string>("--pressures"));
    int n_iterations = program.get<int>("--n_iterations");
    int handle_stepsize_every = program.get<int>("--handle_stepsize_every");
    int monitor_acceptance_every = program.get<int>("--monitor_acceptance_every");
    int n_walkers = program.get<int>("--n_walkers");
    int n_walklength = program.get<int>("--n_walklength");
    double latt_max = program.get<double>("--latt_max");
    double latt_min = program.get<double>("--latt_min");
    double cutoff = program.get<double>("--cutoff");
    int sc_dim = program.get<int>("--sc_dim");
    double stepsize_atom = program.get<double>("--stepsize_atom");
    double stepsize_vol = program.get<double>("--stepsize_vol");
    double vol_prob = program.get<double>("--vol_prob");
    int save_walkers_every = program.get<int>("--save_walkers_every");
    double energy_convergence = program.get<double>("--energy_convergence");
    int grid_size = program.get<int>("--grid_size");
    std::vector<double> potential_params = parse_pressures(program.get<std::string>("--potential_params"));
    std::filesystem::path savepath(program.get<std::string>("--savepath"));

    ReplicaExchangeNestedSampling replica_exchange(
        n_configs,
        swap_every,
        outfile_name,
        pressures,
        n_iterations,
        handle_stepsize_every,
        monitor_acceptance_every,
        n_walkers,
        n_walklength,
        latt_max,
        latt_min,
        cutoff,
        sc_dim,
        stepsize_atom,
        stepsize_vol,
        vol_prob,
        save_walkers_every,
        energy_convergence,
        grid_size,
        potential_params,
        savepath
    );

    replica_exchange.run();

    return 0;
}