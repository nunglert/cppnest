#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <algorithm>
#include <memory>
#include <fstream>
#include <Eigen/Dense>
#include <Eigen/Core>

using namespace std;
using namespace Eigen;

// Morse potential function
double morse(double r, double d = 1.0, double r_e = 1.0, double a = 1.0) {
    return d * (exp(-2 * a * (r - r_e)) - 2 * exp(-a * (r - r_e)));
}

// Morse potential with conditions
VectorXd morse_potential(const VectorXd& r, double d = 1.0, double r_e = 1.0, double a = 1.0) {
    VectorXd result(r.size());
    for (int i = 0; i < r.size(); ++i) {
        if (false) {  // r < 0.2 condition is removed
            result[i] = 10.0;
        } else {
            result[i] = morse(r[i], d, r_e, a);
        }
    }
    return result;
}

// Quadratic potential function
double quadratic_potential(double r, double center, double offset = 0, double width = 1) {
    return width * pow(r - center, 2) + offset;
}

// Dip function
double dip_function(double r, double center, double a, double sigma) {
    return -a * exp(-0.5 * pow(r - center, 2) / pow(sigma, 2));
}

// Lennard-Jones potential function
double lennard_jones(double r, double eps = 1.0, double sigma = 1.0) {
    double sigma6 = pow(sigma, 6);
    double r6 = pow(r, 6);
    double sr6 = sigma6 / r6;
    double repulsive = pow(sr6, 2);
    return 4 * eps * (repulsive - sr6);
}

// Repulsive potential function
double repulsive(double r) {
    return (r < 0.75) ? 50.0 : pow(r, -12);
}

// Repulsive Gaussian potential function
double repulsive_gauss(double r, double sigma = 1.0, double height = 1.0) {
    return height * exp(-sigma * pow(r, 2));
}

// Generate supercell
MatrixXd gen_supercell(const VectorXd& pos, double latt_param, int sc_dim) {
    MatrixXd pos_copies = pos.replicate(1, sc_dim);
    VectorXd translations = VectorXd::LinSpaced(sc_dim, 0, (sc_dim - 1) * latt_param);
    translations = translations.transpose();
    MatrixXd sc_pos = pos_copies.colwise() + translations;
    return sc_pos;
}

// Walker class
class Walker {
public:
    VectorXd positions;
    double latt_param;
    double energy;

    Walker(const VectorXd& positions, double latt_param, double energy)
        : positions(positions), latt_param(latt_param), energy(energy) {}
};

// NestedSampling class
class NestedSampling {
public:
    NestedSampling(
        double pressure = 5,
        int n_walkers = 50,
        int n_walklength = 100,
        double latt_max = 20,
        double latt_min = 0.1,
        double cutoff = 10,
        int sc_dim = 10,
        double stepsize_atom = 1,
        double stepsize_vol = 1,
        double vol_prob = 0.3
    ) : pressure(pressure), n_walkers(n_walkers), n_walklength(n_walklength), 
        latt_max(latt_max), latt_min(latt_min), cutoff(cutoff), sc_dim(sc_dim),
        stepsize_atom(stepsize_atom), stepsize_vol(stepsize_vol), vol_prob(vol_prob) {
        // Initialize other member variables and perform setup
    }

    // Define other member functions

private:
    double pressure;
    int n_walkers;
    int n_walklength;
    double latt_max;
    double latt_min;
    double cutoff;
    int sc_dim;
    double stepsize_atom;
    double stepsize_vol;
    double vol_prob;

    vector<Walker> walkers;
    vector<Walker> samples;
    vector<double> walker_energies;
    // Other member variables
};

// Define energy function
double potential_energy(const VectorXd& x, double latt_param, function<VectorXd(const VectorXd&)> energy_fn, double pressure = 0, double cutoff = 5, int sc_dim = 10) {
    MatrixXd sc_x = gen_supercell(x, latt_param, sc_dim);
    MatrixXd distances = sc_x.rowwise() - x.transpose();
    VectorXd d_mapped = distances.array() / (sc_dim * latt_param);
    VectorXd flip = round(d_mapped.array()) * (sc_dim * latt_param);
    distances -= flip;
    VectorXd interaction_dists = distances.array().abs();
    interaction_dists = interaction_dists.array() < cutoff;
    return energy_fn(interaction_dists).sum() + pressure * latt_param;
}

// Define step functions and other necessary member functions

// int main() {
//     NestedSampling ns;
//     // Add initialization and execution steps
//     return 0;
// }
