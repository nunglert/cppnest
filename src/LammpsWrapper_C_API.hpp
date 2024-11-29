#ifndef LAMMPS_WRAPPER_HPP
#define LAMMPS_WRAPPER_HPP

#include "lammps.h"
#include "library.h"
#include <Eigen/Dense>
#include <mpi.h>
#include <vector>
#include <string>
#include <sstream>
#include <iostream>


using namespace LAMMPS_NS;

// Helper function to check if a value is near zero
bool near_zero(double x, double tolerance = 1e-5) {
    return std::abs(x) < tolerance;
}

// Check if the matrix is upper triangular
bool is_upper_triangular(const Eigen::Matrix3d &mat) {
    return near_zero(mat(1, 0)) && near_zero(mat(2, 0)) && near_zero(mat(2, 1));
}

// Convert the cell matrix to a lower triangular matrix
std::pair<Eigen::Matrix3d, Eigen::Matrix3d> convert_cell(const Eigen::Matrix3d &ase_cell) {
    // Transpose the cell matrix to treat columns as basis vectors
    Eigen::Matrix3d cell = ase_cell.transpose();

    // Check if the matrix is already upper triangular and valid
    if (is_upper_triangular(cell) && cell(0, 0) > 0.0 && cell(1, 1) > 0.0 && cell(2, 2) > 0.0) {
        return {cell, Eigen::Matrix3d::Identity()}; // No transformation needed
    }

    // Decompose into lower triangular form
    Eigen::Matrix3d tri_mat = Eigen::Matrix3d::Zero();
    Eigen::Vector3d A = cell.col(0);
    Eigen::Vector3d B = cell.col(1);
    Eigen::Vector3d C = cell.col(2);

    tri_mat(0, 0) = A.norm();
    Eigen::Vector3d Ahat = A / tri_mat(0, 0);
    Eigen::Vector3d AxBhat = A.cross(B).normalized();
    tri_mat(0, 1) = B.dot(Ahat);
    tri_mat(1, 1) = (B - tri_mat(0, 1) * Ahat).norm();
    tri_mat(0, 2) = C.dot(Ahat);
    tri_mat(1, 2) = C.dot(AxBhat.cross(Ahat));
    tri_mat(2, 2) = AxBhat.dot(C);

    // Compute the transformation for positions
    double volume = cell.determinant();
    Eigen::Matrix3d trans;
    trans.col(0) = B.cross(C) / volume;
    trans.col(1) = C.cross(A) / volume;
    trans.col(2) = A.cross(B) / volume;

    Eigen::Matrix3d coord_transform = tri_mat * trans;
    return {tri_mat, coord_transform};
}

Eigen::MatrixXd transform_positions(
    const Eigen::MatrixXd &positions, 
    const Eigen::Matrix3d &coord_transform
) {
    Eigen::MatrixXd transformed_positions = positions * coord_transform.transpose();
    return transformed_positions;
}


void wrap_positions(Eigen::MatrixXd &positions, const Eigen::Matrix3d &cell) {
    // Inverse of the cell matrix
    Eigen::Matrix3d inv_cell = cell.inverse();

    for (int i = 0; i < positions.rows(); ++i) {
        // Map position to fractional coordinates
        Eigen::Vector3d frac_pos = inv_cell * positions.row(i).transpose();

        // Wrap fractional coordinates to [0, 1)
        for (int j = 0; j < 3; ++j) {
            frac_pos[j] -= std::floor(frac_pos[j]);
        }

        // Map back to Cartesian coordinates
        positions.row(i) = (cell * frac_pos).transpose();
    }
}

class LAMMPSWrapper {
private:
    void *lmp;  // Pointer to LAMMPS instance
    std::string potential_str;
    bool is_file;

public:
    LAMMPSWrapper(
        const std::string &potential_str, 
        MPI_Comm comm = MPI_COMM_WORLD, 
        bool is_file = true
    )
        : potential_str(potential_str), is_file(is_file) {
        initialize();
    }

    ~LAMMPSWrapper() {
        if (lmp) {
            lammps_close(lmp);
            lmp = nullptr;
        }
    }

    void initialize() {
        const char *lmpargv[] = {
            "liblammps", "-log", "none" 
            // , "-echo", "log", "-log", "none", "-screen", "none", "-nocite" 
        };
        int lmpargc = sizeof(lmpargv) / sizeof(const char *);

        // Initialize LAMMPS instance
        lmp = lammps_open_no_mpi(lmpargc, (char **)lmpargv, NULL);

        // Set LAMMPS units and atom style
        lammps_command(lmp, "units metal");
        lammps_command(lmp, "atom_style atomic");
        lammps_command(lmp, "dimension 3");
        lammps_command(lmp, "boundary p p p");
        lammps_command(lmp, "region box prism 0 10 0 10 0 10 0 0 0");
        lammps_command(lmp, "create_box 1 box");

        if (is_file) {
            std::ostringstream command;
            command << "include " << potential_str;
            lammps_command(lmp, command.str().c_str());
        } else {
            load_potential_from_string(potential_str);
        }

        lammps_command(lmp, "variable pe equal pe");
    }

    void load_potential_from_string(const std::string &potential) {
        std::istringstream stream(potential);
        std::string line;
        while (std::getline(stream, line)) {
            if (!line.empty()) {
                lammps_command(lmp, line.c_str());
            }
        }
    }

    void setup(const Eigen::MatrixXd &positions, const Eigen::Matrix3d &cell, const std::vector<double> &masses) {
        if (positions.cols() != 3) {
            throw std::runtime_error("Positions matrix must have 3 columns.");
        }

        auto [lower_triangular_cell, coord_transform] = convert_cell(cell.transpose());
        Eigen::MatrixXd transformed_positions = transform_positions(positions, coord_transform);

        wrap_positions(transformed_positions, lower_triangular_cell);
        set_cell(lower_triangular_cell);
        set_positions(transformed_positions);
        set_masses(masses);

        // Run to initialize LAMMPS data structures
        lammps_command(lmp, "run 0");
    }

    void set_cell(const Eigen::Matrix3d &cell) {
        double xhi = cell(0, 0);
        double yhi = cell(1, 1);
        double zhi = cell(2, 2);
        double xy = cell(0, 1);
        double xz = cell(0, 2);
        double yz = cell(1, 2);

        std::ostringstream command;
        command << "change_box all triclinic "
                << "x final 0 " << xhi << " "
                << "y final 0 " << yhi << " "
                << "z final 0 " << zhi << " "
                << "xy final " << xy << " xz final " << xz << " yz final " << yz;
        lammps_command(lmp, command.str().c_str());
    }

    void set_positions(const Eigen::MatrixXd &positions) {
        lammps_command(lmp, "delete_atoms group all");
        for (int i = 0; i < positions.rows(); ++i) {
            std::ostringstream command;
            command << "create_atoms 1 single "
                    << positions(i, 0) << " "
                    << positions(i, 1) << " "
                    << positions(i, 2);
            lammps_command(lmp, command.str().c_str());
        }
    }

    void set_masses(const std::vector<double> &masses) {
        for (size_t i = 0; i < masses.size(); ++i) {
            std::ostringstream command;
            command << "mass " << (i + 1) << " " << masses[i];
            lammps_command(lmp, command.str().c_str());
        }
    }

    double evaluate_energy(const Eigen::MatrixXd &positions, const Eigen::Matrix3d &cell, const std::vector<double> &masses) {
        setup(positions, cell, masses);
        lammps_command(lmp, "compute pe all pe");
        double energy = lammps_get_thermo(lmp, "pe");
        lammps_command(lmp, "uncompute pe");
        return energy;
    }

    Eigen::MatrixXd evaluate_forces() {
        lammps_command(lmp, "compute forces all property/atom fx fy fz");
        int num_atoms = lammps_get_natoms(lmp);
        Eigen::MatrixXd forces(num_atoms, 3);

        double **f = (double **)lammps_extract_compute(lmp, "forces", 1, 2);
        for (int i = 0; i < num_atoms; ++i) {
            forces(i, 0) = f[i][0];
            forces(i, 1) = f[i][1];
            forces(i, 2) = f[i][2];
        }

        lammps_command(lmp, "uncompute forces");
        return forces;
    }

    Eigen::MatrixXd get_positions() const {
        // Get the number of local atoms
        int num_atoms = lammps_get_natoms(lmp);

        // Initialize an Eigen matrix to store positions
        Eigen::MatrixXd positions(num_atoms, 3);

        // Extract the array of positions (x-coordinates, y-coordinates, z-coordinates)
        double **x = (double **)lammps_extract_atom(lmp, "x");
        if (!x) {
            throw std::runtime_error("Failed to extract atom positions from LAMMPS.");
        }

        // Fill the Eigen matrix with position data
        for (int i = 0; i < num_atoms; ++i) {
            positions(i, 0) = x[i][0]; // x-coordinate
            positions(i, 1) = x[i][1]; // y-coordinate
            positions(i, 2) = x[i][2]; // z-coordinate
        }

        return positions;
    }

    void run_nve(int steps, double timestep) {
        // Set the timestep for the simulation
        std::ostringstream timestep_cmd;
        timestep_cmd << "timestep " << timestep;
        lammps_command(lmp, timestep_cmd.str().c_str());

        // Set up the NVE integration fix
        lammps_command(lmp, "fix 1 all nve");

        // Run the simulation for the specified number of steps
        std::ostringstream run_cmd;
        run_cmd << "run " << steps;
        lammps_command(lmp, run_cmd.str().c_str());

        // Remove the NVE fix
        lammps_command(lmp, "unfix 1");
    }

};

#endif // LAMMPS_WRAPPER_HPP
