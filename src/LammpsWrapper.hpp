#ifndef LammpsWrapper_HPP
#define LammpsWrapper_HPP

#include "lammps.h"
#include "input.h"
#include "atom.h"
#include "library.h"
#include <Eigen/Dense>
#include <mpi.h>
#include <vector>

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
    LAMMPS *lmp;
    MPI_Comm lmp_comm;  // Store communicator for potential reuse
    std::string potential_str;
    int n_threads;
    bool is_file;

public:
    LAMMPSWrapper(
        const std::string &potential_str, 
        int n_threads,
        MPI_Comm comm = MPI_COMM_WORLD,
        bool is_file = true
    ) {
        initialize(potential_str, comm, n_threads, is_file);
    }

    // Copy constructor with color parameter
    LAMMPSWrapper(const LAMMPSWrapper &other, int color) {
        int rank;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);

        // Create a new communicator with the provided color
        MPI_Comm new_comm;
        MPI_Comm_split(other.lmp_comm, color, rank, &new_comm);

        // Initialize LAMMPS with the new communicator
        initialize(other.potential_str, new_comm, n_threads, other.is_file);

        // Free the new communicator
        // MPI_Comm_free(&new_comm);
    }

    ~LAMMPSWrapper()
    {
        if (lmp) {
            delete lmp;  // Ensures LAMMPS internal cleanup
            lmp = nullptr;
        }
        if (lmp_comm != MPI_COMM_WORLD && lmp_comm != MPI_COMM_NULL) {
            MPI_Comm_free(&lmp_comm);  // Release MPI communicator
        }
    }

    // void initialize(const std::string &potential, MPI_Comm comm, bool is_file) {
    void initialize(const std::string &potential, MPI_Comm comm, int n_threads, bool is_file) {
        lmp_comm = comm;
        potential_str = potential;
        is_file = is_file;

        const char *lmpargv[] = {
            "liblammps", "-log", "none" 
            // , "-echo", "log", "-log", "none", "-screen", "none", "-nocite" 
        };
        int lmpargc = sizeof(lmpargv) / sizeof(const char *);
        lmp = new LAMMPS(lmpargc, (char **)lmpargv, MPI_COMM_SELF);

        // lmp->input->one("package omp 4");
        std::ostringstream omp_cmd;
        omp_cmd << "package omp " << 0;
        lmp->input->one(omp_cmd.str().c_str());
        
        lmp->input->one("units metal");
        lmp->input->one("atom_style atomic");
        lmp->input->one("dimension 3");
        lmp->input->one("boundary p p p");
        lmp->input->one("region box prism 0 10 0 10 0 10 0 0 0");
        lmp->input->one("create_box 1 box");

        if (is_file) {
            lmp->input->file(potential_str.c_str());
        } else {
            load_potential_from_string(potential_str);
        }

        lmp->input->one("variable pe equal pe");
    }

    void load_potential_from_string(const std::string &potential_str) {
        std::istringstream potential_stream(potential_str);
        std::string line;

        // Split string into lines and pass each line to LAMMPS
        while (std::getline(potential_stream, line)) {
            if (!line.empty()) {
                lmp->input->one(line.c_str());
            }
        }
    }

    void setup(
        const Eigen::MatrixXd &positions, 
        const Eigen::Matrix3d &cell, 
        const std::vector<double> &masses
    )
    {
        if (positions.cols() != 3) {
            throw std::runtime_error("Positions matrix must have 3 columns (x, y, z).");
        }

        // Convert cell to upper triangular matrix
        auto [lower_triangular_cell, coord_transform] = convert_cell(cell.transpose());
        // std::cout << "KEK: " << lower_triangular_cell << std::endl;

        auto transformed_positions = positions;
        wrap_positions(transformed_positions, lower_triangular_cell);
        // std::cout << "POS: " << transformed_positions << std::endl;

        set_cell(lower_triangular_cell);
        set_positions(transformed_positions);
        set_masses(masses);

        // seems to be required to 'tolly'
        lmp->input->one("run 0");

         // Add dump command to save the structure
        std::ostringstream dump_cmd;
        dump_cmd << "dump mydump all custom 1 " << "after.dump" << " id type x y z";
        lmp->input->one(dump_cmd.str().c_str());

        // Dump structure immediately
        lmp->input->one("run 0");

        // Remove dump to clean up
        lmp->input->one("undump mydump");
    }

    void set_cell(const Eigen::Matrix3d &cell) {
        // Extract dimensions and tilt factors from the cell matrix
        double xhi = cell(0, 0);
        double yhi = cell(1, 1);
        double zhi = cell(2, 2);
        double xy = cell(0, 1);
        double xz = cell(0, 2);
        double yz = cell(1, 2);

        // Change box dimensions
        std::ostringstream triclinic_cmd;
        triclinic_cmd << "change_box all triclinic "
                    << "x final " << 0. << " " << xhi << " "
                    << "y final " << 0. << " " << yhi << " "
                    << "z final " << 0. << " " << zhi << " "
                    << "xy final " << xy << " xz final " << xz << " yz final " << yz;
        lmp->input->one(triclinic_cmd.str().c_str());
    }

    void set_positions(const Eigen::MatrixXd &positions) {
        int num_atoms = positions.rows();
        lmp->input->one("delete_atoms group all");
        for (int i = 0; i < num_atoms; ++i) {
            std::ostringstream create_atom_cmd;
            create_atom_cmd << "create_atoms 1 single "
                            << positions(i, 0) << " "
                            << positions(i, 1) << " "
                            << positions(i, 2);
            lmp->input->one(create_atom_cmd.str().c_str());
        }
    }

    void set_masses(const std::vector<double> &masses) {
        for (size_t i = 0; i < masses.size(); ++i) {
            std::ostringstream mass_cmd;
            mass_cmd << "mass " << (i + 1) << " " << masses[i];
            lmp->input->one(mass_cmd.str().c_str());
        }
    }

    void run_nve(int steps, double timestep)
    {
        lmp->input->one("timestep " + std::to_string(timestep));
        lmp->input->one("fix 1 all nve");
        lmp->input->one("run " + std::to_string(steps));
        lmp->input->one("unfix 1");
    }

    Eigen::MatrixXd get_positions() const
    {
        int num_atoms = lmp->atom->nlocal;
        Eigen::MatrixXd positions(num_atoms, 3);

        double **x = lmp->atom->x;  // LAMMPS array of positions
        for (int i = 0; i < num_atoms; ++i) {
            positions(i, 0) = x[i][0];
            positions(i, 1) = x[i][1];
            positions(i, 2) = x[i][2];
        }

        return positions;
    }

    double _evaluate_energy() 
    {
        lmp->input->one("compute pe all pe");
        // lmp->input->one("run 0");
        double *energy = (double *) lammps_extract_variable(lmp, "pe", NULL);
        if (energy == nullptr) {
            throw std::runtime_error("Failed to extract potential energy.");
        }
        lmp->input->one("uncompute pe");
        return *energy;
    }

    double evaluate_energy(
        const Eigen::MatrixXd &positions, 
        const Eigen::Matrix3d &cell, 
        const std::vector<double> &masses
    ) {
        setup(positions, cell, masses);
        return _evaluate_energy();
        // double energy = 0.0;
        // #pragma omp critical
        // {
        //     setup(positions, cell, masses);
        //     energy = _evaluate_energy();
        // }
        // return energy;
    }

    Eigen::MatrixXd _evaluate_forces()
    {
        lmp->input->one("compute fs all property/atom fx fy fz");
        int num_atoms = lmp->atom->nlocal;
        Eigen::MatrixXd forces(num_atoms, 3);

        // double **f = lmp->atom->f;
        for (int i = 0; i < num_atoms; ++i) {
            // double **f = (double **) lammps_extract_atom(lmp, "fs");
            double **f = (double **) lammps_extract_atom(lmp, "f");
            forces(i, 0) = f[i][0];
            forces(i, 1) = f[i][1];
            forces(i, 2) = f[i][2];
        }

        return forces;
    }

};

#endif // LammpsWrapper_HPP
