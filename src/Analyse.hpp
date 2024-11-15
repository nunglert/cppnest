#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <numeric>
#include <omp.h>


std::vector<double> calc_log_a(int n_Es, int n_walkers, int n_cull, int interval = 1) {
    std::vector<double> log_X_n_term(n_Es * interval);
    for (int i = 0; i < n_Es * interval; ++i) {
        int i_mod_n_cull = i % n_cull;
        // int i_plus_1_mod_n_cull = (i + 1) % n_cull;
        log_X_n_term[i] = std::log(n_walkers - i_mod_n_cull) - std::log(n_walkers + 1 - i_mod_n_cull);
    }

    // Cumulative sum of log_X_n_term
    std::vector<double> log_X_n(n_Es * interval);
    std::partial_sum(log_X_n_term.begin(), log_X_n_term.end(), log_X_n.begin());

    // Calculating log_a based on log_X_n
    std::vector<double> log_a(n_Es);
    for (int i = 0; i < n_Es; ++i) {
        log_a[i] = log_X_n[i * interval] - std::log(n_walkers + 1 - ((i + 1) * interval % n_cull));
    }
    return log_a;
}

std::pair<std::vector<double>, double> calc_Z_terms(
    double beta, 
    const std::vector<double>& log_a, 
    const std::vector<double>& Es,
    bool flat_V_prior = false, 
    int N_atoms = 0, 
    const std::vector<double>* Vs = nullptr
) {
    std::vector<double> log_Z_term(Es.size());
    for (size_t i = 0; i < Es.size(); ++i) {
        log_Z_term[i] = log_a[i] - beta * Es[i];
        if (flat_V_prior && Vs) {
            log_Z_term[i] += N_atoms * std::log((*Vs)[i]);
        }
    }

    double shift = *std::max_element(log_Z_term.begin(), log_Z_term.end());

    // Compute Z_term
    std::vector<double> Z_term(log_Z_term.size());
    for (size_t i = 0; i < log_Z_term.size(); ++i) {
        Z_term[i] = std::exp(log_Z_term[i] - shift);
    }
    return {Z_term, shift};
}


constexpr double k_Boltzmann = 8.6173324e-5;

struct Metadata {
    int n_walkers;
    int n_cull;
    int n_extra_dof;
    bool flat_v_prior;
    int n_atoms;
};

struct AnalysisResult {
    double temperature;
    double log_Z;
    double Helmholtz_F;
    double U;
    double Cvp;
    double V;
    double thermal_exp;
};


class Analyser {
public:
    Analyser(const Metadata& metadata, const std::vector<double>& energies, const std::vector<double>& volumes);

    std::vector<AnalysisResult> compute_temperature_range(double T_min, double dT, int n_T, bool verbose = false);

private:
    Metadata metadata_;
    std::vector<double> energies_;
    std::vector<double> volumes_;
    std::vector<double> log_a_;
    double E_min_;
};


Metadata parse_metadata(const std::string &line) {
    Metadata metadata;
    std::istringstream iss(line);
    std::string flat_v_prior_str;
    iss >> metadata.n_walkers >> metadata.n_cull >> metadata.n_extra_dof >> flat_v_prior_str >> metadata.n_atoms;
    metadata.flat_v_prior = (flat_v_prior_str == "true");
    return metadata;
}


std::tuple<Metadata, std::vector<double>, std::vector<double>>parse_energy_file(const std::string &filename) {
    std::ifstream file(filename);
    if (!file) {
        std::cerr << "Could not open file " << filename << "\n";
        return {};
    }

    std::string line;
    std::getline(file, line);
    Metadata metadata = parse_metadata(line);

    std::vector<double> energies, volumes;
    while (std::getline(file, line)) {
        double energy, volume;
        std::istringstream iss(line);
        int step;
        iss >> step >> energy >> volume;
        energies.push_back(energy);
        volumes.push_back(volume);
    }

    std::cout << "Parsed metadata: "
              << "n_walkers = " << metadata.n_walkers
              << ", n_cull = " << metadata.n_cull
              << ", dof = " << metadata.n_extra_dof
              << ", flat_v_prior = " << metadata.flat_v_prior
              << ", n_atoms = " << metadata.n_atoms << "\n";

    return {metadata, energies, volumes};
}

AnalysisResult analyse(const std::vector<double>& log_a, double T, const std::vector<double>& Es, const std::vector<double>& Vs,
                       int n_atoms, int n_extra_dof, double E_min, bool flat_v_prior, bool verbose = false) {
    double beta = 1.0 / (k_Boltzmann * T);

    // Calculate Z_term and shift
    auto [Z_term, shift] = calc_Z_terms(beta, log_a, Es, flat_v_prior, n_atoms, &Vs);

    // Calculate Z (partition function) and handle zero or small values
    double Z = std::accumulate(Z_term.begin(), Z_term.end(), 0.0);
    if (Z == 0.0) {
        std::cerr << "Warning: Partition function Z is zero at temperature " << T << "\n";
        return {T, std::nan(""), std::nan(""), std::nan(""), std::nan(""), std::nan(""), std::nan("")};
    }

    // Compute properties
    double U_pot = std::inner_product(
        Z_term.begin(), Z_term.end(), Es.begin(), 0.0
    ) / Z;

    double U = n_extra_dof / (2.0 * beta) + U_pot + E_min;

    double avg_E2 = std::inner_product(
        Z_term.begin(), Z_term.end(), Es.begin(), 0.0,
        std::plus<>(), [](double z, double e) { return z * e * e; }
    ) / Z;

    double Cvp = (
        n_extra_dof * k_Boltzmann / 2.0 
        + k_Boltzmann * beta * beta * (avg_E2 - U_pot * U_pot)
    );

    double V = Vs.empty() ? 0.0 : std::inner_product(Z_term.begin(), Z_term.end(), Vs.begin(), 0.0) / Z;
    double thermal_exp = (V != 0) ? (-1.0 / V * k_Boltzmann * beta * beta * (V * U_pot / Z - std::inner_product(Z_term.begin(), Z_term.end(), Vs.begin(), 0.0) / Z)) : 0.0;

    return {T, std::log(Z) + shift, -std::log(Z) / beta + n_extra_dof / (2.0 * beta) + E_min, U, Cvp, V, thermal_exp};
}


Analyser::Analyser(
    const Metadata& metadata, 
    const std::vector<double>& energies, 
    const std::vector<double>& volumes
)
    : metadata_(metadata), energies_(energies), volumes_(volumes) {
    // Normalize energies and compute log_a
    E_min_ = *std::min_element(energies_.begin(), energies_.end());
    std::transform(energies_.begin(), energies_.end(), energies_.begin(), [this](double E) { return E - E_min_; });

    log_a_ = calc_log_a(energies_.size(), metadata_.n_walkers, metadata_.n_cull);
}

std::vector<AnalysisResult> Analyser::compute_temperature_range(double T_min, double dT, int n_T, bool verbose) {
    std::vector<AnalysisResult> results(n_T);

    #pragma omp parallel for
    for (int i_T = 0; i_T < n_T; ++i_T) {
        double T = T_min + i_T * dT;
        results[i_T] = analyse(
            log_a_, 
            T, 
            energies_, 
            volumes_, 
            metadata_.n_atoms, 
            metadata_.n_extra_dof, 
            E_min_, 
            metadata_.flat_v_prior, 
            verbose
        );
    }

    return results;
}