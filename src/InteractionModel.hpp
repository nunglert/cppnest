#include <iostream>
#include <vector>
#include <Eigen/Dense>
#include <cmath>
#include <limits>

// Define the Model class to encapsulate all functions and parameters.
class Model {
public:
    // Parameters related to the Jagla potential
    double sigma;
    double d_a;
    double w_a;
    double w_r;
    double cutoff;
    double cutoff_sq;

    // Constructor to initialize the default parameters
    Model() : sigma(1.0), d_a(1.72), w_a(-1.0), w_r(3.5), cutoff(3.0) {
        cutoff_sq = cutoff * cutoff;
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
    double eval_energy(
        int N, 
        const Eigen::MatrixXd& pos, 
        const Eigen::Matrix3d& cell, 
        int n_extra_data, 
        Eigen::MatrixXd& extra_data
    ) {
        Eigen::Matrix3d cell_inv = cell.inverse();  // Inverse of the cell matrix
        Eigen::MatrixXd pos_l = cell_inv * pos;     // Convert positions to lattice coordinates
        extra_data.setZero();                       // Initialize extra_data to zero

        // Compute the number of periodic images based on the cutoff distance and cell height
        Eigen::Vector3d cell_height;
        Eigen::Vector3d v_norm_hat;
        for (int i = 0; i < 3; ++i) {
            v_norm_hat = cell.col((i + 1) % 3).cross(cell.col((i + 2) % 3)).normalized();
            cell_height(i) = std::abs(cell.col(i).dot(v_norm_hat));
        }

        int n_images = static_cast<int>(std::ceil(cutoff / cell_height.minCoeff()));
        double total_energy = 0.0;

        // Iterate over all atom pairs and compute the interaction energies
        for (int i = 0; i < N; ++i) {
            for (int j = i; j < N; ++j) {
                Eigen::Vector3d dr_l0 = pos_l.col(i) - pos_l.col(j);
                dr_l0 = dr_l0.array() - dr_l0.array().floor();  // Apply floor function for periodic boundary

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
                                double E_term;

                                if (dr_mag >= d_a) {
                                    E_term = w_a - w_a * ((dr_mag - d_a) / (cutoff - d_a));
                                } else if (dr_mag >= sigma) {
                                    E_term = w_r - (w_r - w_a) * (dr_mag - sigma) / (d_a - sigma);
                                } else {
                                    E_term = std::numeric_limits<double>::max();
                                }

                                if (i == j) E_term *= 0.5;
                                total_energy += E_term;

                                if (n_extra_data == 1) {
                                    extra_data(0, i) += 0.5 * E_term;
                                    extra_data(0, j) += 0.5 * E_term;
                                }
                            }
                        }
                    }
                }
            }
        }
        return total_energy;
    }

    // // Method to move an atom and evaluate the energy change
    int move_atom_1(
        int N, 
        Eigen::MatrixXd& pos, 
        int n_extra_data, 
        Eigen::MatrixXd& extra_data, 
        const Eigen::Matrix3d& cell, 
        int d_i, 
        const Eigen::Vector3d& d_pos, 
        double dEmax, 
        double& dE
    ) {

        Eigen::Matrix3d cell_inv = cell.inverse();  // Inverse of the cell matrix
        Eigen::MatrixXd pos_l = cell_inv * pos;     // Convert positions to lattice coordinates
        Eigen::Vector3d d_pos_l = cell_inv * d_pos; // Convert displacement to lattice coordinates

        // Set up the periodic boundary conditions
        Eigen::Vector3d cell_height;
        Eigen::Vector3d v_norm_hat;
        for (int i = 0; i < 3; ++i) {
            v_norm_hat = cell.col((i + 1) % 3).cross(cell.col((i + 2) % 3)).normalized();
            cell_height(i) = std::abs(cell.col(i).dot(v_norm_hat));
        }

        int n_images = static_cast<int>(std::ceil(cutoff / cell_height.minCoeff()));

        dE = 0.0;
        int i = d_i;

        // Loop over all atoms and compute energy changes for the move
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;

            Eigen::Vector3d dr_l0 = pos_l.col(i) - pos_l.col(j);
            Eigen::Vector3d drp_l0 = pos_l.col(i) + d_pos_l - pos_l.col(j);
            dr_l0 = dr_l0.array() - dr_l0.array().floor();
            drp_l0 = drp_l0.array() - drp_l0.array().floor();

            for (int dj1 = -n_images; dj1 <= n_images; ++dj1) {
                for (int dj2 = -n_images; dj2 <= n_images; ++dj2) {
                    for (int dj3 = -n_images; dj3 <= n_images; ++dj3) {
                        // Compute distances in real space
                        Eigen::Vector3d dr_l = dr_l0;
                        Eigen::Vector3d drp_l = drp_l0;
                        dr_l(0) += dj1;
                        dr_l(1) += dj2;
                        dr_l(2) += dj3;
                        drp_l(0) += dj1;
                        drp_l(1) += dj2;
                        drp_l(2) += dj3;

                        Eigen::Vector3d dr = cell * dr_l;
                        Eigen::Vector3d drp = cell * drp_l;

                        double dr_mag_sq = dr.squaredNorm();
                        double drp_mag_sq = drp.squaredNorm();

                        // Energy calculation for old and new positions
                        if (dr_mag_sq < cutoff_sq) {
                            double dr_mag = std::sqrt(dr_mag_sq);
                            if (dr_mag <= sigma) {
                                dE = dEmax + 1.0;
                                return 0;  // Reject the move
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
                                return 0;  // Reject the move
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
            pos.col(i) += d_pos;
            return 1;  // Move accepted
        } else {
            dE = 0.0;
            return 0;  // Move rejected
        }
    }
};


