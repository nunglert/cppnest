#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <numeric>
#include "argparse.hpp"  // Include the argparse header
#include "Analyse.hpp"



int main(int argc, char **argv) {
    argparse::ArgumentParser program("Thermodynamic Analysis");

    program.add_argument("file")
        .help("Input file with energy data");

    program.add_argument("-M", "--T_min")
        .help("Minimum temperature")
        .scan<'g', double>()
        .required();

    program.add_argument("-D", "--dT")
        .help("Temperature step")
        .scan<'g', double>()
        .required();

    program.add_argument("-n", "--n_T")
        .help("Number of temperatures")
        .scan<'i', int>()
        .required();

    program.add_argument("-v", "--verbose")
        .help("Enable verbose output")
        .default_value(false)
        .implicit_value(true);

    try {
        program.parse_args(argc, argv);
    } catch (const std::runtime_error &err) {
        std::cerr << err.what() << std::endl;
        std::cerr << program;
        return 1;
    }

    double T_min = program.get<double>("--T_min");
    double dT = program.get<double>("--dT");
    int n_T = program.get<int>("--n_T");
    bool verbose = program.get<bool>("--verbose");
    std::string file = program.get<std::string>("file");

        auto [metadata, Es, Vs] = parse_energy_file(file);
    if (Es.empty() || Vs.empty()) {
        std::cerr << "Failed to parse energy data\n";
        return 1;
    }

    // Use the Analyser class
    Analyser analyser(metadata, Es, Vs);
    auto results = analyser.compute_temperature_range(T_min, dT, n_T, verbose);

    // Print results
    std::cout << std::setw(10) << "Temperature" << std::setw(15) << "log_Z" << std::setw(15)
              << "Helmholtz_F" << std::setw(15) << "U" << std::setw(15) << "Cvp" << std::setw(15)
              << "V" << std::setw(20) << "Thermal Expansion" << "\n";
    std::cout << std::string(95, '-') << "\n";

    for (const auto& result : results) {
        std::cout << std::setw(10) << result.temperature
                  << std::setw(15) << result.log_Z
                  << std::setw(15) << result.Helmholtz_F
                  << std::setw(15) << result.U
                  << std::setw(15) << result.Cvp
                  << std::setw(15) << result.V
                  << std::setw(20) << result.thermal_exp
                  << "\n";
    }

    return 0;
}