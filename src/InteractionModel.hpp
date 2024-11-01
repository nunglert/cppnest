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

using namespace std;

class InteractionModelBase {

public:
    double pressure;

    virtual ~InteractionModelBase() = default;

    InteractionModelBase(
        double pressure
    )
    : pressure(pressure)
    {
        if (pressure < 0) {
            throw runtime_error("Need pressure >= 0");
        }
    }
    
    void eval_energy(WalkerConfig &walker) {
        double energy = 0;
        if (pressure > 0) {
            walker.volume = get_volume(walker.cell);
            energy += pressure * walker.volume;
        }
        energy += eval_potential_energy(walker);
        walker.energy = energy;
    }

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

protected:

    // eval_potential_energy needs to be specified by derived class
    virtual double eval_potential_energy(const WalkerConfig &walker) const = 0;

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
    double pressure;

    // Constructor to initialize the default parameters
    JaglaModel(
        double pressure
    ) 
    : 
    InteractionModelBase(pressure),
    sigma(1.0), 
    d_a(1.72), 
    w_a(-1.0), 
    w_r(3.5), 
    cutoff(3.0)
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
          cutoff_sq(other.cutoff_sq),
          pressure(other.pressure) {}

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
            pressure = other.pressure;
        }
        return *this;
    }

    // Method to initialize the model with parameters
    void ll_init_model(
        int N_params, 
        const std::vector<double>& params
    ) {
        if (N_params == 1) {
            std::cout << "No Jagla parameters found, the default will be used:\n";
            sigma = 1.0;
            d_a = 1.72;
            w_a = -1.0;
            w_r = 3.5;
            cutoff = 3.0;
            cutoff_sq = cutoff * cutoff;
        } else {
            std::cout << "The following Jagla parameters will be used:\n";
            sigma = 1.0;
            d_a = params[1];
            w_a = -1.0;
            w_r = params[0];
            cutoff = params[2];
            cutoff_sq = cutoff * cutoff;
        }

        std::cout << "Hard sphere " << sigma << " minimum energy " << w_a << "\n";
        std::cout << "minimum location " << d_a << " cutoff " << cutoff << "\n";
        std::cout << "repulsive max " << w_r << "\n";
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
    // for (int i = 0; i < 3; ++i) {
    //     v_norm_hat = cell.col((i % 3) + 1).cross(cell.col((i + 1) % 3 + 1)).normalized();
    //     // v_norm_hat = cell.row((i + 1) % 3).cross(cell.row((i + 2) % 3)).normalized();
    //     // cell_height(i) = std::abs(cell.row(i).dot(v_norm_hat));
    //     cell_height(i) = std::abs(v_norm_hat.dot(cell.col(i)));
    // }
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

#endif // InteractionModel_HPP
