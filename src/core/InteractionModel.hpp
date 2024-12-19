#ifndef InteractionModel_HPP
#define InteractionModel_HPP

#include <iostream>
#include <vector>
#include <Eigen/Dense>
#include <cmath>
#include <limits>
#include <random>
#include <algorithm>
#include "StructureUtils.hpp"
#include "LammpsWrapper.hpp"
// #include <numbers> c++20...
#include <math.h>

using namespace std;


class InteractionModelBase {

public:
    virtual ~InteractionModelBase() = default;

    InteractionModelBase() {}
    
    virtual tuple<int, double> move_atom_1(
        Eigen::MatrixXd& pos, 
        const Eigen::Matrix3d& cell, 
        int d_i, 
        const Eigen::Vector3d& d_pos, 
        double dEmax
    ) {
        throw runtime_error("move_atom_1 is not implemented!");
        return make_tuple(10, 0.);
    };

    virtual Eigen::MatrixXd eval_forces(
        const WalkerConfig &walker
    ) const {
        throw runtime_error("eval_forces is not implemented!");
        return Eigen::MatrixXd();
    };

    // eval_potential_energy needs to be specified by derived class
    virtual double eval_potential_energy(const WalkerConfig &walker) const = 0;

};


class LikelihoodModel {
private:
    std::shared_ptr<InteractionModelBase> interactionModel_;
    double pressure_;
    std::string ensemble_type;

    bool do_PV;
    bool do_muN;  // For future SGC simulations

public:
    LikelihoodModel(
        std::shared_ptr<InteractionModelBase> interactionModel, 
        double pressure,
        std::string ensemble_type = "NPT"
    )
        : interactionModel_(interactionModel), pressure_(pressure) {
            if (ensemble_type == "NPT") {
                do_PV = true;
            }
        }


    // Evaluate total energy including pV term
    void eval_energy(WalkerConfig &walker) const {
        double energy = interactionModel_->eval_potential_energy(walker);
        if (do_PV > 0) {
            walker.volume = get_volume(walker.cell);
            energy += pressure_ * walker.volume;
        }
        walker.energy = energy;
    }

    // Wrapper for move_atom_1 from InteractionModel
    std::tuple<int, double> move_atom_1(Eigen::MatrixXd& pos,
                                        const Eigen::Matrix3d& cell,
                                        int d_i,
                                        const Eigen::Vector3d& d_pos,
                                        double dEmax) {
        return interactionModel_->move_atom_1(pos, cell, d_i, d_pos, dEmax);
    }

};

// Define the Model class to encapsulate all functions and parameters.
class JaglaModel : public InteractionModelBase {
public:
    // Parameters related to the Jagla potential
    double sigma;
    double d_a;
    double w_a;
    double w_r;
    double cutoff;
    double cutoff_sq;

    // Constructor to initialize the default parameters
    JaglaModel(
        double sigma = 1.0,
        double d_a = 1.72,
        double w_a = -1.0,
        double w_r = 3.5,
        double cutoff = 3.0
    ) 
    : 
    sigma(sigma), 
    d_a(d_a), 
    w_a(w_a), 
    w_r(w_r), 
    cutoff(cutoff)
    {
        cutoff_sq = cutoff * cutoff;
    }

    // Move constructor
    JaglaModel(JaglaModel&& other) noexcept
        : InteractionModelBase(std::move(other)),
          sigma(other.sigma),
          d_a(other.d_a),
          w_a(other.w_a),
          w_r(other.w_r),
          cutoff(other.cutoff),
          cutoff_sq(other.cutoff_sq) {}

    // Move assignment operator
    JaglaModel& operator=(JaglaModel&& other) noexcept {
        if (this != &other) {
            InteractionModelBase::operator=(std::move(other));
            sigma = other.sigma;
            d_a = other.d_a;
            w_a = other.w_a;
            w_r = other.w_r;
            cutoff = other.cutoff;
            cutoff_sq = other.cutoff_sq;
        }
        return *this;
    }

    // Method to evaluate the energy of the configuration
    double eval_potential_energy(
        const WalkerConfig &walker
    ) const override  {
        return get_potential_energy(walker.positions, walker.cell);
    }

    double get_potential_energy(
        const Eigen::MatrixXd& pos, 
        const Eigen::Matrix3d& cell
    ) const {
        
        int N = pos.rows();
        Eigen::Matrix3d cell_inv = cell.inverse();  // Inverse of the cell matrix

        // Transform positions into lattice coordinates (row-wise transformation)
        Eigen::MatrixXd pos_l = pos * cell_inv.transpose();  // N x 3 positions in lattice coordinates

        // Compute the number of periodic images based on the cutoff distance and cell height
        Eigen::Vector3d cell_height;
        Eigen::Vector3d v_norm_hat;

        for (int i = 0; i < 3; ++i) {
            v_norm_hat = cell.row((i + 1) % 3).cross(cell.row((i + 2) % 3)).normalized();  // Update for row-wise storage
            cell_height(i) = std::abs(cell.row(i).dot(v_norm_hat));
        }

        int n_images = static_cast<int>(std::ceil(cutoff / cell_height.minCoeff()));
        if (n_images > 10) {
            cout << "WARNING: n_images (epot): " << n_images << endl;
        }
        double total_energy = 0.0;

        // Iterate over all atom pairs and compute interaction energies
        for (int i = 0; i < N; ++i) {
            for (int j = i; j < N; ++j) {
                Eigen::Vector3d dr_l0 = pos_l.row(i) - pos_l.row(j);  // Row-wise difference
                dr_l0 = dr_l0.array() - (dr_l0.array() + 0.5).floor();        // Apply floor function for periodic boundary

                for (int dj1 = -n_images; dj1 <= n_images; ++dj1) {
                    for (int dj2 = -n_images; dj2 <= n_images; ++dj2) {
                        for (int dj3 = -n_images; dj3 <= n_images; ++dj3) {
                            if (i == j && dj1 == 0 && dj2 == 0 && dj3 == 0) continue;

                            Eigen::Vector3d dr_l = dr_l0;
                            dr_l(0) += static_cast<double>(dj1);
                            dr_l(1) += static_cast<double>(dj2);
                            dr_l(2) += static_cast<double>(dj3);

                            Eigen::Vector3d dr = cell * dr_l;  // Real-space displacement
                            double dr_mag_sq = dr.squaredNorm();

                            if (dr_mag_sq < cutoff_sq) {
                                double dr_mag = std::sqrt(dr_mag_sq);
                                double E_term;

                                if (dr_mag >= d_a) {
                                    E_term = w_a - w_a * ((dr_mag - d_a) / (cutoff - d_a));
                                } else if (dr_mag >= sigma) {
                                    E_term = w_r - (w_r - w_a) * (dr_mag - sigma) / (d_a - sigma);
                                } else {
                                    // E_term = std::numeric_limits<double>::max();
                                    return std::numeric_limits<double>::max();
                                }

                                if (i == j) E_term *= 0.5;
                                total_energy += E_term;
                            }
                        }
                    }
                }
            }
        }
        return total_energy;
    }


    tuple<int, double> move_atom_1(
        Eigen::MatrixXd& pos, 
        const Eigen::Matrix3d& cell, 
        int d_i, 
        const Eigen::Vector3d& d_pos, 
        double dEmax
    ) override {
        int N = pos.rows();
        Eigen::Matrix3d cell_inv = cell.inverse();  // Inverse of the cell matrix
        Eigen::MatrixXd pos_l = pos * cell_inv.transpose();  // Transform positions into lattice coordinates
        Eigen::Vector3d d_pos_l = cell_inv * d_pos;  // Transform displacement into lattice coordinates

        // Set up periodic boundary conditions
        Eigen::Vector3d cell_height;
        Eigen::Vector3d v_norm_hat;
        for (int i = 0; i < 3; ++i) {
            v_norm_hat = cell.row((i + 1) % 3).cross(cell.row((i + 2) % 3)).normalized();  // Update for row-wise storage
            cell_height(i) = std::abs(cell.row(i).dot(v_norm_hat));
        }

        int n_images = static_cast<int>(std::ceil(cutoff / cell_height.minCoeff()));
        // cout << "n_images (move): " << n_images << endl;

        if (n_images > 10) {
            cout << "WARNING: n_images (move): " << n_images << endl;
        }

        double dE = 0.0;
        int i = d_i;

        // Iterate over all atoms to compute energy changes for the move
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;

            Eigen::Vector3d dr_l0 = pos_l.row(i) - pos_l.row(j);  // Row-wise difference
            Eigen::Vector3d drp_l0 = (pos_l.row(i) + d_pos_l.transpose()) - pos_l.row(j);
            dr_l0 = dr_l0.array() - (dr_l0.array() + 0.5).floor();
            drp_l0 = drp_l0.array() - (drp_l0.array() + 0.5).floor();

            for (int dj1 = -n_images; dj1 <= n_images; ++dj1) {
                for (int dj2 = -n_images; dj2 <= n_images; ++dj2) {
                    for (int dj3 = -n_images; dj3 <= n_images; ++dj3) {
                        // Compute distances in real space
                        Eigen::Vector3d dr_l = dr_l0;
                        Eigen::Vector3d drp_l = drp_l0;
                        dr_l(0) += static_cast<double>(dj1);
                        dr_l(1) += static_cast<double>(dj2);
                        dr_l(2) += static_cast<double>(dj3);
                        drp_l(0) += static_cast<double>(dj1);
                        drp_l(1) += static_cast<double>(dj2);
                        drp_l(2) += static_cast<double>(dj3);

                        Eigen::Vector3d dr = cell * dr_l;   // Real-space displacement
                        Eigen::Vector3d drp = cell * drp_l; // Real-space displacement after perturbation

                        double dr_mag_sq = dr.squaredNorm();
                        double drp_mag_sq = drp.squaredNorm();

                        // Energy calculation for old and new positions
                        if (dr_mag_sq < cutoff_sq) {
                            double dr_mag = std::sqrt(dr_mag_sq);
                            if (dr_mag <= sigma) {
                                dE = dEmax + 1.0;
                                return make_tuple(0, dE);  // Reject the move
                            }

                            if (dr_mag >= d_a) {
                                dE -= (w_a - w_a * ((dr_mag - d_a) / (cutoff - d_a)));
                            } else {
                                dE -= (w_r - (w_r - w_a) * (dr_mag - sigma) / (d_a - sigma));
                            }
                        }

                        if (drp_mag_sq < cutoff_sq) {
                            double drp_mag = std::sqrt(drp_mag_sq);
                            if (drp_mag <= sigma) {
                                dE = dEmax + 1.0;
                                return make_tuple(0, dE);  // Reject the move
                            }

                            if (drp_mag >= d_a) {
                                dE += (w_a - w_a * ((drp_mag - d_a) / (cutoff - d_a)));
                            } else {
                                dE += (w_r - (w_r - w_a) * (drp_mag - sigma) / (d_a - sigma));
                            }
                        }
                    }
                }
            }
        }

        // Accept the move if the energy change is within the limit
        if (dE < dEmax) {
            pos.row(i) += d_pos.transpose();
            return make_tuple(1, dE); 
        } else {
            dE = 0.0;
            return make_tuple(0, dE);
        }
    }

};


class LennardJonesModelLAMMPS : public InteractionModelBase {
public:

    unique_ptr<LAMMPSWrapper> pot;

    // Constructor
    LennardJonesModelLAMMPS(
        double epsilon = 1.0, 
        double sigma = 1.0, 
        double cutoff = 3.0,
        MPI_Comm comm = MPI_COMM_WORLD
    ) 
    {
        std::ostringstream potential_str;
        potential_str   << "pair_style lj/cut 3.0\n"
                        << "pair_modify shift yes\n"
                        << "pair_coeff 1 1 " << epsilon << " " << sigma << " " << cutoff;
        pot = make_unique<LAMMPSWrapper>(potential_str.str(), comm, false);
    }

    double eval_potential_energy(const WalkerConfig &walker) const override {
        return get_potential_energy(walker.positions, walker.cell);
    }

private:
    double get_potential_energy(const Eigen::MatrixXd& pos, const Eigen::Matrix3d& cell) const {
        std::vector<double> masses(1, 1.);
        return pot->evaluate_energy(pos, cell, masses);
    }

    

};

class LennardJonesModel : public InteractionModelBase {
public:
    double epsilon;
    double sigma;
    double cutoff;
    double cutoff_sq;
    double E_offset;
    double mean_field_corr;
    bool apply_mean_field;

    // Constructor
    LennardJonesModel(
        double eps = 1.0, 
        double sig = 1.0, 
        double cut = 3.0,
        std::string cutoff_type = "simple"
    )
    : 
    epsilon(4 * eps),  // include the factor 4 from LJ energy in epsilon
    sigma(sig), 
    cutoff(cut),
    cutoff_sq(cut * cut),
    E_offset(
        std::pow(sig / cut, 12) -  std::pow(sig / cut, 6)
    ),
    mean_field_corr(
        8 / 3 * M_PI * eps * std::pow(sig, 3) * (
            1 / 3 * std::pow(sig / cut, 9) -  std::pow(sig / cut, 3)
        )
    )
    {
        if (cutoff_type == "mean_field") {
            this->apply_mean_field = true;
            this->E_offset = 0;
        }
        else if (cutoff_type == "simple") {
            this->apply_mean_field = false;
        }
        else {
            throw std::runtime_error("Unkown cutoff_type!");
        }
    }

    double eval_potential_energy(const WalkerConfig &walker) const override {
        return get_potential_energy(walker.positions, walker.cell);
    }

private:
    double get_potential_energy(const Eigen::MatrixXd& pos, const Eigen::Matrix3d& cell) const {
        int N = pos.rows();
        Eigen::Matrix3d cell_inv = cell.inverse();
        Eigen::MatrixXd pos_l = pos * cell_inv.transpose();

        // Compute number of periodic images based on cutoff
        Eigen::Vector3d cell_height;
        Eigen::Vector3d v_norm_hat;

        for (int i = 0; i < 3; ++i) {
            v_norm_hat = cell.row((i + 1) % 3).cross(cell.row((i + 2) % 3)).normalized();  // Update for row-wise storage
            cell_height(i) = std::abs(cell.row(i).dot(v_norm_hat));
        }
        int n_images = static_cast<int>(
            std::ceil(cutoff / cell_height.minCoeff())
        );
        if (n_images > 10) {
            cout << "WARNING: n_images (epot): " << n_images << endl;
        }
        double total_energy = 0.0;

        // Compute LJ interactions with periodic boundary conditions
        for (int i = 0; i < N; ++i) {
            for (int j = i; j < N; ++j) {
                Eigen::Vector3d dr_l0 = pos_l.row(i) - pos_l.row(j);
                dr_l0 = dr_l0.array() - (dr_l0.array() + 0.5).floor();

                for (int dj1 = -n_images; dj1 <= n_images; ++dj1) {
                    for (int dj2 = -n_images; dj2 <= n_images; ++dj2) {
                        for (int dj3 = -n_images; dj3 <= n_images; ++dj3) {
                            if (i == j && dj1 == 0 && dj2 == 0 && dj3 == 0) continue;

                            Eigen::Vector3d dr_l = dr_l0;
                            dr_l(0) += static_cast<double>(dj1);
                            dr_l(1) += static_cast<double>(dj2);
                            dr_l(2) += static_cast<double>(dj3);
                            Eigen::Vector3d dr = cell * dr_l;
                            double dr_mag_sq = dr.squaredNorm();

                            if (dr_mag_sq < cutoff_sq) {
                                double dr_mag = std::sqrt(dr_mag_sq);
                                double inv_r6 = std::pow(sigma / dr_mag, 6);
                                double E_term = epsilon * (inv_r6 * inv_r6 - inv_r6 - E_offset);
                                if (i == j) E_term *= 0.5;
                                total_energy += E_term;
                            }
                        }
                    }
                }
            }
        }

        if (apply_mean_field) {
            total_energy += mean_field_corr * N * N / get_volume(cell);
        }
        return total_energy;
    }
    
    Eigen::MatrixXd eval_forces(const WalkerConfig &walker) const override {
        int N = walker.positions.rows();
        Eigen::MatrixXd forces = Eigen::MatrixXd::Zero(N, 3);  // N x 3 matrix for forces on each atom
        Eigen::Matrix3d cell_inv = walker.cell.inverse();
        Eigen::MatrixXd pos_l = walker.positions * cell_inv.transpose();

        // Compute periodic images based on cutoff
        Eigen::Vector3d cell_height;
        for (int i = 0; i < 3; ++i) {
            Eigen::Vector3d v_norm_hat = walker.cell.row((i + 1) % 3).cross(walker.cell.row((i + 2) % 3)).normalized();
            cell_height(i) = std::abs(walker.cell.row(i).dot(v_norm_hat));
        }
        int n_images = std::ceil(cutoff / cell_height.minCoeff());

        // Compute forces
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                Eigen::Vector3d dr_l0 = pos_l.row(i) - pos_l.row(j);
                dr_l0 = dr_l0.array() - (dr_l0.array() + 0.5).floor();

                for (int dj1 = -n_images; dj1 <= n_images; ++dj1) {
                    for (int dj2 = -n_images; dj2 <= n_images; ++dj2) {
                        for (int dj3 = -n_images; dj3 <= n_images; ++dj3) {
                            Eigen::Vector3d dr_l = dr_l0;
                            dr_l(0) += dj1;
                            dr_l(1) += dj2;
                            dr_l(2) += dj3;
                            Eigen::Vector3d dr = walker.cell * dr_l;
                            double dr_mag_sq = dr.squaredNorm();

                            if (dr_mag_sq < cutoff_sq) {
                                double dr_mag = std::sqrt(dr_mag_sq);
                                double inv_r6 = std::pow(sigma / dr_mag, 6);
                                double force_magnitude = 24 * epsilon * (2 * inv_r6 * inv_r6 - inv_r6) / dr_mag_sq;

                                Eigen::Vector3d force_ij = force_magnitude * dr;
                                forces.row(i) -= force_ij.transpose();  // Force on atom i
                                forces.row(j) += force_ij.transpose();  // Newton's third law: equal and opposite force on atom j
                            }
                        }
                    }
                }
            }
        }
        return forces;
    }

    std::tuple<int, double> move_atom_1(
        Eigen::MatrixXd& pos,                     // Positions of atoms
        const Eigen::Matrix3d& cell,               // Cell matrix
        int d_i,                                   // Index of atom to move
        const Eigen::Vector3d& d_pos,              // Displacement vector
        double dEmax                               // Maximum allowed energy change for move acceptance
    ) override {
        int N = pos.rows();
        Eigen::Matrix3d cell_inv = cell.inverse();
        Eigen::MatrixXd pos_l = pos * cell_inv.transpose();  // Convert to lattice coordinates
        Eigen::Vector3d d_pos_l = cell_inv * d_pos;          // Displacement in lattice coordinates

        // Determine the number of periodic images
        Eigen::Vector3d cell_height;
        Eigen::Vector3d v_norm_hat;
        for (int i = 0; i < 3; ++i) {
            v_norm_hat = cell.row((i + 1) % 3).cross(cell.row((i + 2) % 3)).normalized();  // Update for row-wise storage
            cell_height(i) = std::abs(cell.row(i).dot(v_norm_hat));
        }

        int n_images = static_cast<int>(std::ceil(cutoff / cell_height.minCoeff()));

        if (n_images > 10) {
            cout << "WARNING: n_images (move): " << n_images << endl;
        }


        double dE = 0.0;
        int i = d_i;

        // Compute initial energy contribution of the atom d_i with others
        for (int j = 0; j < N; ++j) {
            if (j == d_i) continue;

            Eigen::Vector3d dr_l0 = pos_l.row(i) - pos_l.row(j);  // Row-wise difference
            Eigen::Vector3d drp_l0 = (pos_l.row(i) + d_pos_l.transpose()) - pos_l.row(j);
            dr_l0 = dr_l0.array() - (dr_l0.array() + 0.5).floor();
            drp_l0 = drp_l0.array() - (drp_l0.array() + 0.5).floor();

            for (int dj1 = -n_images; dj1 <= n_images; ++dj1) {
                for (int dj2 = -n_images; dj2 <= n_images; ++dj2) {
                    for (int dj3 = -n_images; dj3 <= n_images; ++dj3) {
                        // Compute the displacement vector for current and proposed positions
                        Eigen::Vector3d dr_l = dr_l0;
                        Eigen::Vector3d drp_l = drp_l0;
                        dr_l(0) += static_cast<double>(dj1);
                        dr_l(1) += static_cast<double>(dj2);
                        dr_l(2) += static_cast<double>(dj3);
                        drp_l(0) += static_cast<double>(dj1);
                        drp_l(1) += static_cast<double>(dj2);
                        drp_l(2) += static_cast<double>(dj3);

                        Eigen::Vector3d dr = cell * dr_l;
                        Eigen::Vector3d drp = cell * drp_l;
                        double dr_mag_sq = dr.squaredNorm();
                        double drp_mag_sq = drp.squaredNorm();

                        // Original energy term
                        if (dr_mag_sq < cutoff_sq) {
                            double dr_mag = std::sqrt(dr_mag_sq);
                            double inv_r6 = std::pow(sigma / dr_mag, 6);
                            dE -= epsilon * (inv_r6 * inv_r6 - inv_r6 - E_offset);  // Subtract original energy

                            if (dr_mag_sq == 0.0) {
                                dE = dEmax + 1; // Prevent division by zero in original energy
                                return std::make_tuple(0, dE);
                            }
                        }

                        // New energy term
                        if (drp_mag_sq < cutoff_sq) {
                            double drp_mag = std::sqrt(drp_mag_sq);
                            double inv_r6_p = std::pow(sigma / drp_mag, 6);
                            dE += epsilon * (inv_r6_p * inv_r6_p - inv_r6_p - E_offset);  // Add new energy

                            if (drp_mag_sq == 0.0) {
                                dE = dEmax + 1;  // Prevent division by zero in proposed energy
                                return std::make_tuple(0, dE); // Reject the move
                            }
                        }
                    }
                }
            }
        }

        // Check if energy change is within the acceptable range
        if (dE < dEmax) {
            // Accept move
            pos.row(d_i) += d_pos.transpose();
            return std::make_tuple(1, dE);  // Move accepted
        } else {
            // Reject move
            dE = 0.0;
            return std::make_tuple(0, dE);  // Move rejected
        }
    }

};


// Dip function
double dip_function(double r, double center, double a, double sigma) {
    return -a * exp(-0.5 * pow(r - center, 2) / pow(sigma, 2));
}

// Repulsive Gaussian potential function
double repulsive_gauss(double r, double sigma = 1.0, double height = 1.0) {
    return height * exp(-sigma * pow(r, 2));
}

MatrixXd gen_supercell(const VectorXd& positions, double latt_param, int sc_dim) {
    VectorXd sc_positions(sc_dim * positions.size());
    for (int i = 0; i < sc_dim; ++i) {
        for (int j = 0; j < positions.size(); ++j) {
            sc_positions(i * positions.size() + j) = positions(j) + i * latt_param;
        }
    }
    return sc_positions;
}

VectorXd center_at_atoms(
    const VectorXd& positions, double latt_param, double cutoff = 10, int sc_dim = 10
) {

    auto sc_positions = gen_supercell(positions, latt_param, sc_dim);
    double sc_latt_param = sc_dim * latt_param;
    vector<double> distances;
    for (int i = 0; i < positions.size(); ++i) {
        for (int j = 0; j < sc_positions.size(); ++j) {
            if (i != j) {
                auto dist = positions(i) - sc_positions(j);
                auto flip = round(dist / sc_latt_param) * sc_latt_param;
                dist -= flip; 
                if (abs(dist) < cutoff) {
                    distances.push_back(dist);
                }
            }
        }
    }
    return VectorXd::Map(distances.data(), distances.size());
}

double potential_energy(
    const VectorXd& x, 
    double latt_param, 
    function<VectorXd(const VectorXd&)> energy_fn, 
    double pressure = 0, 
    double cutoff = 5, 
    int sc_dim = 10
) {
    VectorXd interaction_dists = center_at_atoms(x, latt_param, cutoff, sc_dim);
    VectorXd abs_dists = interaction_dists.cwiseAbs();
    double energy_sum = energy_fn(abs_dists).sum();
    return energy_sum + pressure * latt_param;
}

class ToyModel : public InteractionModelBase {
private:
    double cutoff;
    double cutoff_sq;
    vector<double> pair_potential_params;
    int sc_dim = 10;

public:
    ToyModel(
        double cutoff,
        vector<double> pair_potential_params = {5., 2., 5., .5, 0.5, 3., 1., 0.1}
    )
    :
    cutoff{cutoff},
    cutoff_sq{cutoff * cutoff},
    pair_potential_params{pair_potential_params}
    {

    }

    double eval_potential_energy(const WalkerConfig &walker) const override {
        return get_potential_energy(walker.positions, walker.cell);
    }

    double pair_potential(double r) const {
        return (
            repulsive_gauss(
                r, 
                pair_potential_params[0],  // 5, 
                pair_potential_params[1]  // 2
            ) 
            + dip_function(
                r, 
                pair_potential_params[2],  // 5, 
                pair_potential_params[3],  // .5, 
                pair_potential_params[4]  // 0.5
            ) 
            + dip_function(
                r, 
                pair_potential_params[5],  // 3, 
                pair_potential_params[6],  // 1., 
                pair_potential_params[7]  // 0.1
            ) 
        );
    }

    VectorXd pair_potential_range(
        const VectorXd& r
    ) {
        VectorXd result(r.size());
        for (int i = 0; i < r.size(); ++i) {
            result[i] = pair_potential(r[i]);
        }
        return result;
    }

    // double get_potential_energy_(
    //     const Eigen::MatrixXd& pos, const Eigen::Matrix3d& cell
    // ) {
    //     auto latt_param = cell(0,0);
    //     Eigen::VectorXd positions = pos.col(0);
    //     VectorXd interaction_dists = center_at_atoms(
    //         positions, latt_param, cutoff, sc_dim
    //     );
    //     VectorXd abs_dists = interaction_dists.cwiseAbs();
    //     double energy_sum = pair_potential_range(abs_dists).sum();
    //     return energy_sum;
    // }

    double get_potential_energy(
        const Eigen::MatrixXd& pos, 
        const Eigen::Matrix3d& cell3d
    ) const {
        // Convert 3D quantities to 1D 
        double cell = cell3d(0, 0);
        Eigen::VectorXd positions = pos.col(0);

        return get_potential_energy_1d(positions, cell);
    }

    double get_potential_energy_1d(
        const Eigen::VectorXd& pos, 
        double cell
    ) const {
        
        int N = pos.size();
        Eigen::VectorXd positions = pos.col(0);

        double cell_inv = 1. / cell;  // Inverse of the cell matrix
        Eigen::VectorXd pos_l = positions * cell_inv;  // N x 3 positions in lattice coordinates

        double cell_height = cell;

        int n_images = static_cast<int>(std::ceil(cutoff / cell_height));
        if (n_images > 10) {
            cout << "WARNING: n_images (epot): " << n_images << endl;
        }
        double total_energy = 0.0;

        // Iterate over all atom pairs and compute interaction energies
        for (int i = 0; i < N; ++i) {
            for (int j = i; j < N; ++j) {
                double dr_l0 = pos_l(i) - pos_l(j);
                dr_l0 = dr_l0 - std::floor(dr_l0 + 0.5); 

                for (int dj1 = -n_images; dj1 <= n_images; ++dj1) {
                    if (i == j && dj1 == 0) continue;

                        double dr_l = dr_l0;
                        dr_l += static_cast<double>(dj1);

                        double dr = cell * dr_l;  // Real-space displacement
                        double dr_mag_sq = dr * dr;

                        if (dr_mag_sq < cutoff_sq) {
                            double dr_mag = std::sqrt(dr_mag_sq);
                            double E_term = pair_potential(dr_mag);

                            if (i == j) E_term *= 0.5;
                            total_energy += E_term;
                        }
                    }
            }
        }
        return total_energy;
    }

};

#endif // InteractionModel_HPP
