#ifndef MCMC_HPP
#define MCMC_HPP

#include <cassert>
#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <algorithm>
#include <memory>
#include <fstream>
#include <Eigen/Dense>
#include <Eigen/Core>
#include <functional>
#include <optional>
#include <iomanip>
// #include "NestedSampling.hpp"
#include "InteractionModel.hpp"
#include "StructureUtils.hpp"
#include "WalkerConfig.hpp"
#include "RNG.hpp"
#include <type_traits>
#include <stdexcept>

using namespace std;

bool check_cell_shape_criteria(
    const Eigen::Matrix3d& new_cell,
    double min_volume_per_atom,
    double max_volume_per_atom,
    double MC_cell_min_aspect_ratio,
    int n_atoms
) {
    double new_vol = get_volume(new_cell);

    bool maxvol_crit = new_vol > (max_volume_per_atom * n_atoms);
    bool minvol_crit = new_vol < (min_volume_per_atom * n_atoms);
    bool min_aspect_crit = min_aspect_ratio(new_cell, new_vol) < MC_cell_min_aspect_ratio;

    return maxvol_crit || minvol_crit || min_aspect_crit;
}


// Utility structs for compile-time checks
template <typename, typename = std::void_t<>>
struct has_eval_energy : false_type {};
template <typename T>
struct has_eval_energy<T, void_t<decltype(declval<T>().eval_energy())>> : true_type {};
template <typename T>
bool check_has_eval_energy(T& obj) {
    return has_eval_energy<T>::value;
}

template <typename, typename = std::void_t<>>
struct has_move_atom_1 : false_type {};
template <typename T>
struct has_move_atom_1<T, void_t<decltype(declval<T>().move_atom_1())>> : true_type {};
template <typename T>
bool check_has_move_atom_1(T& obj) {
    return has_move_atom_1<T>::value;
}

// Base class for Monte Carlo step drivers
class StepDriverBase {
public:
    int n_calls;              // Number of calls to make per move
    int tries_per_call;       // Number of tries per call
    double step_size;         // Current step size
    double step_size_max;     // Maximum step size
    double min_rate;          // Minimum acceptance rate
    double max_rate;          // Maximum acceptance rate
    shared_ptr<RNG> rng_engine;          // Random number generator
    std::string name;         // Name of the step driver

protected:
    int accepted_steps;       // Number of accepted steps
    int tried_steps;          // Number of attempted steps

public:
    // Constructor
    StepDriverBase(
        int n_calls,
        int tries_per_call,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        shared_ptr<RNG> rng_engine,
        const std::string& name // Add name parameter
    )
    : n_calls(n_calls),
      tries_per_call(tries_per_call),
      step_size(step_size),
      step_size_max(step_size_max),
      min_rate(min_rate),
      max_rate(max_rate),
      rng_engine(rng_engine),
      name(name),
      accepted_steps(0),
      tried_steps(0) 
    {

    }

    virtual ~StepDriverBase() = default;

    // Getter for the name
    const std::string& get_name() const {
        return name;
    }

    // Reset the acceptance statistics
    void reset_statistics() {
        accepted_steps = 0;
        tried_steps = 0;
    }

    // Calculate acceptance rate
    double calculate_acceptance_rate() const {
        return tried_steps > 0 ? static_cast<double>(accepted_steps) / tried_steps : 0.0;
    }

    // Accessor methods for accepted and tried steps
    int get_accepted_steps() const { return accepted_steps; }
    int get_tried_steps() const { return tried_steps; }

    // Update acceptance statistics
    void update_statistics(int accepted, int tried) {
        accepted_steps += accepted;
        tried_steps += tried;
    }

    // Pure virtual function to be overridden by derived classes
    virtual int run(WalkerConfig& walker, double step_size, double Emax) = 0;
};


// Derived class for atomic sweep moves
class SweepStepDriver : public StepDriverBase {
private:
    int n_atoms;
    shared_ptr<LikelihoodModel> model;

public:
    SweepStepDriver(
        shared_ptr<LikelihoodModel> model,
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        shared_ptr<RNG> rng_engine,
        int n_atoms
    )
    : StepDriverBase(
        n_calls,
        n_atoms,
        step_size,
        step_size_max,
        min_rate,
        max_rate,
        rng_engine,
        "sweep"
    ),
    n_atoms(n_atoms),
    model(model) {}

    // Overridden run method to perform the sweep step
    int run(WalkerConfig& walker, double step_size, double Emax) override {
        int accepted_count = 0;
        int tried_count = 0;

        // Sweep through all atoms
        for (int atom_index = 0; atom_index < n_atoms; ++atom_index) {
            Eigen::Vector3d displacement = Eigen::Vector3d::Random() * step_size;

            auto [acc, dE] = model->move_atom_1(
                walker.positions, 
                walker.cell, 
                atom_index, 
                displacement,
                Emax - walker.energy
            );

            // positions are already updated in move_atom_1 if accepted
            if (acc == 1) walker.energy += dE;

            // auto en = walker.energy;
            // model->eval_energy(walker);
            // if (not ((walker.energy - en) < 1.e-8)) {
            //     [[maybe_unused]] auto lel = isinf(en);
            //     throw runtime_error("Energy not conserved!");
            // }

            tried_count++;
            accepted_count += acc;
            
        }

        // Update acceptance statistics
        update_statistics(accepted_count, tried_count);
        return accepted_count;
    }
};


// Derived class for volume adjustment moves
class VolumeStepDriver : public StepDriverBase {
private:
    bool MC_cell_flat_V_prior;
    double min_volume_per_atom;
    double max_volume_per_atom;
    shared_ptr<LikelihoodModel> model;

public:
    VolumeStepDriver(
        shared_ptr<LikelihoodModel> model,
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        shared_ptr<RNG> rng_engine,
        bool MC_cell_flat_V_prior,
        double min_volume_per_atom,
        double max_volume_per_atom
    )
    : StepDriverBase(
        n_calls,
        1,
        step_size,
        step_size_max,
        min_rate,
        max_rate,
        rng_engine,
        "volume"
    ),
    MC_cell_flat_V_prior(MC_cell_flat_V_prior),
    min_volume_per_atom(min_volume_per_atom),
    max_volume_per_atom(max_volume_per_atom),
    model(model) {

    }

    // Helper function to propose a volume step
    std::tuple<double, Eigen::Matrix3d> propose_volume_step(
        const Eigen::MatrixXd& positions,
        double step_size,
        const Eigen::Matrix3d& cell
    ) const {
        double dV = step_size * positions.rows() * (rng_engine->random_normal());
        double orig_V = get_volume(cell);
        double new_V = std::abs(orig_V + dV);
        double vol_ratio = new_V / orig_V;

        Eigen::Matrix3d transform = Eigen::Matrix3d::Identity() * std::pow(vol_ratio, 1.0 / 3.0);

        double p_accept = MC_cell_flat_V_prior ? 1.0 : std::min(1.0, std::pow(vol_ratio, positions.rows()));
        return std::make_tuple(p_accept, transform);
    }

    // Overridden run method to perform the volume step
    int run(WalkerConfig& walker, double step_size, double Emax) override {
        auto [p_accept, transform] = propose_volume_step(walker.positions, step_size, walker.cell);
        if (p_accept < rng_engine->random_float()) {
            update_statistics(0, 1);
            return 0;
        }

        double old_energy = walker.energy;
        auto old_cell = walker.cell;
        auto old_positions = walker.positions;
        auto old_volume = walker.volume;

        walker.cell = apply_transformation(walker.cell, transform);
        // walker.cell = transform * walker.cell;

        double new_vol = get_volume(walker.cell);
        bool maxvol_crit = new_vol > (max_volume_per_atom * walker.positions.rows());
        bool minvol_crit = new_vol < (min_volume_per_atom * walker.positions.rows());

        auto reject_shape = maxvol_crit || minvol_crit;

        if (reject_shape) {
            walker.cell = old_cell;
            update_statistics(0, 1);
            return 0;
        }

        walker.positions = get_new_cell_positions(
            walker.cell, old_cell, walker.positions
        );
        model->eval_energy(walker);

        if (walker.energy >= Emax) {
            walker.positions = old_positions;
            walker.cell = old_cell;
            walker.energy = old_energy;
            walker.volume = old_volume;
            update_statistics(0, 1);
            return 0;
        } else {
            update_statistics(1, 1);
            return 1;
        }
    }
};

class StretchStepDriver : public StepDriverBase {
private:
    shared_ptr<LikelihoodModel> model;
    double cell_min_aspect_ratio;

public:
    StretchStepDriver(
        shared_ptr<LikelihoodModel> model,
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        shared_ptr<RNG> rng_engine,
        double cell_min_aspect_ratio
    )
    : StepDriverBase(
        n_calls,
        1,
        step_size,
        step_size_max,
        min_rate,
        max_rate,
        rng_engine,
        "stretch"
    ),
    model(model),
    cell_min_aspect_ratio(cell_min_aspect_ratio) {
    }

    // Helper function to propose a stretch step
    Eigen::Matrix3d propose_stretch_step(
        const Eigen::Matrix3d& cell,
        double step_size
    ) {
        // Randomly pick two indices
        int rnd_v1_ind = rng_engine->random_int(0, 2);
        int rnd_v2_ind;
        do {
            rnd_v2_ind = rng_engine->random_int(0, 2);
        } while (rnd_v2_ind == rnd_v1_ind);

        // Generate random scaling factor
        double rv = step_size * rng_engine->random_normal();

        // Create transformation matrix
        Eigen::Matrix3d transform = Eigen::Matrix3d::Identity();
        transform(rnd_v1_ind, rnd_v1_ind) = std::exp(rv);
        transform(rnd_v2_ind, rnd_v2_ind) = std::exp(-rv);

        return transform;
    }

    // Overridden run method to perform the stretch step
    int run(WalkerConfig& walker, double step_size, double Emax) override {
        auto transform = propose_stretch_step(walker.cell, step_size);

        double old_energy = walker.energy;
        auto old_cell = walker.cell;
        auto old_positions = walker.positions;
        auto old_volume = walker.volume;

        // Apply the stretch transformation
        walker.cell = apply_transformation(walker.cell, transform);
        // walker.cell = transform * walker.cell;

        double new_vol = get_volume(walker.cell);
        bool min_aspect_crit = min_aspect_ratio(walker.cell, new_vol) < cell_min_aspect_ratio;
        if (min_aspect_crit) {
            walker.cell = old_cell;
            update_statistics(0, 1);
            return 0;
        }

        walker.positions = get_new_cell_positions(walker.cell, old_cell, walker.positions);

        model->eval_energy(walker);

        if (walker.energy >= Emax) {
            walker.positions = old_positions;
            walker.cell = old_cell;
            walker.energy = old_energy;
            walker.volume = old_volume;
            update_statistics(0, 1);
            return 0;
        } else {
            update_statistics(1, 1);
            return 1;
        }
    }
};



class ShearStepDriver : public StepDriverBase {
private:
    shared_ptr<LikelihoodModel> model;
    double cell_min_aspect_ratio;

public:
    ShearStepDriver(
        shared_ptr<LikelihoodModel> model,
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        shared_ptr<RNG> rng_engine,
        double cell_min_aspect_ratio
    )
    : StepDriverBase(
        n_calls,
        1,
        step_size,
        step_size_max,
        min_rate,
        max_rate,
        rng_engine,
        "shear"
    ),
    model(model),
    cell_min_aspect_ratio(cell_min_aspect_ratio) {
    }

    // Helper function to propose a shear step
    Eigen::Matrix3d propose_shear_step(
        const Eigen::Matrix3d& cell,
        double step_size
    ) {
        // Randomly choose three indices
        std::vector<int> indices = {0, 1, 2};
        rng_engine->shuffle(indices);
        int other_vec_ind_1 = indices[0];
        int other_vec_ind_2 = indices[1];
        int rnd_vec_ind = indices[2];

        // Normalized vectors
        Eigen::Vector3d v1 = cell.row(other_vec_ind_1);
        v1.normalize();
        Eigen::Vector3d v2 = cell.row(other_vec_ind_2);
        v2 -= v1 * v1.dot(v2);
        v2.normalize();

        // Random magnitudes
        double rv1 = step_size * rng_engine->random_normal();
        double rv2 = step_size * rng_engine->random_normal();

        // Update the random vector in the cell
        Eigen::Matrix3d new_cell = cell;
        new_cell.row(rnd_vec_ind) += rv1 * v1 + rv2 * v2;

        // Compute the transformation matrix
        // Eigen::Matrix3d transform = new_cell * cell.inverse();
        auto transform = get_cell_transformation(new_cell, cell);

        return transform;
    }

    // Overridden run method to perform the shear step
    int run(WalkerConfig& walker, double step_size, double Emax) override {
        auto transform = propose_shear_step(walker.cell, step_size);

        double old_energy = walker.energy;
        auto old_cell = walker.cell;
        auto old_positions = walker.positions;
        auto old_volume = walker.volume;

        // walker.cell = transform * walker.cell;
        walker.cell = apply_transformation(walker.cell, transform);

        double new_vol = get_volume(walker.cell);
        bool min_aspect_crit = min_aspect_ratio(walker.cell, new_vol) < cell_min_aspect_ratio;
        if (min_aspect_crit) {
            walker.cell = old_cell;
            update_statistics(0, 1);
            return 0;
        }

        walker.positions = get_new_cell_positions(walker.cell, old_cell, walker.positions);

        model->eval_energy(walker);

        if (walker.energy >= Emax) {
            walker.positions = old_positions;
            walker.cell = old_cell;
            walker.energy = old_energy;
            walker.volume = old_volume;
            update_statistics(0, 1);
            return 0;
        } else {
            update_statistics(1, 1);
            return 1;
        }
    }
};


// Derived class for atomic sweep moves
class ToyAtomStepDriver : public StepDriverBase {
private:
    int n_atoms;
    shared_ptr<LikelihoodModel> model;

public:
    ToyAtomStepDriver(
        shared_ptr<LikelihoodModel> model,
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        shared_ptr<RNG> rng_engine,
        int n_atoms
    )
    : StepDriverBase(
        n_calls,
        1,
        step_size,
        step_size_max,
        min_rate,
        max_rate,
        rng_engine,
        "atom"
    ),
    n_atoms(n_atoms),
    model(model) {}

    // Overridden run method to perform the sweep step
    // Evolves both coordinates and not only one. So this is not exploiting translation invariance
    // int run(WalkerConfig& walker, double step_size, double Emax) override {
    //     double old_energy = walker.energy;
    //     auto old_positions = walker.positions;

    //     VectorXd shift = VectorXd::NullaryExpr(
    //         walker.positions.rows(), 
    //         [&](int) { return rng_engine->random_normal() * step_size; }
    //     );
    //     walker.positions.col(0) += shift;

    //     model->eval_energy(walker);

    //     if (walker.energy >= Emax) {
    //         walker.positions = old_positions;
    //         walker.energy = old_energy;
    //         update_statistics(0, 1);
    //         return 0;
    //     } else {
    //         update_statistics(1, 1);
    //         return 1;
    //     }

    // }

    // Overridden run method to perform the sweep step
    int run(WalkerConfig& walker, double step_size, double Emax) override {
        double old_energy = walker.energy;
        auto old_positions = walker.positions;

        VectorXd shift = VectorXd::NullaryExpr(
            walker.positions.rows(), 
            [&](int) { return rng_engine->random_normal() * step_size; }
        );
        walker.positions.col(0) += shift;

        model->eval_energy(walker);

        if (walker.energy >= Emax) {
            walker.positions = old_positions;
            walker.energy = old_energy;
            update_statistics(0, 1);
            return 0;
        } else {
            update_statistics(1, 1);
            return 1;
        }

    }
};

// Derived class for volume adjustment moves
class ToyVolumeStepDriver : public StepDriverBase {
private:
    bool MC_cell_flat_V_prior;
    double min_volume_per_atom;
    double max_volume_per_atom;
    shared_ptr<LikelihoodModel> model;

public:
    ToyVolumeStepDriver(
        shared_ptr<LikelihoodModel> model,
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        shared_ptr<RNG> rng_engine,
        bool MC_cell_flat_V_prior,
        double min_volume_per_atom,
        double max_volume_per_atom
    )
    : StepDriverBase(
        n_calls,
        1,
        step_size,
        step_size_max,
        min_rate,
        max_rate,
        rng_engine,
        "volume"
    ),
    MC_cell_flat_V_prior(MC_cell_flat_V_prior),
    min_volume_per_atom(min_volume_per_atom),
    max_volume_per_atom(max_volume_per_atom),
    model(model) {

    }

    double get_volume_toy(const Eigen::Matrix3d& cell) const {
        return cell(0, 0);
    }

    Eigen::MatrixXd get_new_cell_positions_toy(
        const Eigen::MatrixXd& positions,
        double transform
    ) const {
        return positions * transform; 
    }

    // Helper function to propose a volume step
    std::tuple<double, double> propose_volume_step(
        const Eigen::MatrixXd& positions,
        double step_size,
        const Eigen::Matrix3d& cell
    ) const {
        double dV = step_size * positions.rows() * (rng_engine->random_normal());
        double orig_V = get_volume_toy(cell);
        double new_V = std::abs(orig_V + dV);
        double vol_ratio = new_V / orig_V;

        double transform = std::pow(vol_ratio, 1.0 / 1.);

        double p_accept = MC_cell_flat_V_prior ? 1.0 : std::min(1.0, std::pow(vol_ratio, positions.rows()));
        return std::make_tuple(p_accept, transform);
    }

    // Overridden run method to perform the volume step
    int run(WalkerConfig& walker, double step_size, double Emax) override {
        auto [p_accept, transform] = propose_volume_step(walker.positions, step_size, walker.cell);
        if (p_accept < rng_engine->random_float()) {
            update_statistics(0, 1);
            return 0;
        }

        double old_energy = walker.energy;
        auto old_cell = walker.cell;
        auto old_positions = walker.positions;
        auto old_volume = walker.volume;

        walker.cell(0,0) *= transform;

        double new_vol = get_volume_toy(walker.cell);
        bool maxvol_crit = new_vol > (max_volume_per_atom * walker.positions.rows());
        bool minvol_crit = new_vol < (min_volume_per_atom * walker.positions.rows());

        auto reject_shape = maxvol_crit || minvol_crit;

        if (reject_shape) {
            walker.cell = old_cell;
            update_statistics(0, 1);
            return 0;
        }

        walker.positions = get_new_cell_positions_toy(walker.positions, transform);
        model->eval_energy(walker);

        if (walker.energy >= Emax) {
            walker.positions = old_positions;
            walker.cell = old_cell;
            walker.energy = old_energy;
            walker.volume = old_volume;
            update_statistics(0, 1);
            return 0;
        } else {
            update_statistics(1, 1);
            return 1;
        }
    }
};

// Derived class for volume adjustment moves
// class ToyRejectionSampleDriver : public StepDriverBase {
// private:
//     bool MC_cell_flat_V_prior;
//     double min_volume_per_atom;
//     double max_volume_per_atom;
//     shared_ptr<LikelihoodModel> model;

// public:
//     ToyRejectionSampleDriver(
//         shared_ptr<LikelihoodModel> model,
//         int n_calls,
//         double step_size,
//         double step_size_max,
//         double min_rate,
//         double max_rate,
//         shared_ptr<RNG> rng_engine,
//         bool MC_cell_flat_V_prior,
//         double min_volume_per_atom,
//         double max_volume_per_atom
//     )
//     : StepDriverBase(
//         n_calls,
//         1,
//         step_size,
//         step_size_max,
//         min_rate,
//         max_rate,
//         rng_engine,
//         "volume"
//     ),
//     MC_cell_flat_V_prior(MC_cell_flat_V_prior),
//     min_volume_per_atom(min_volume_per_atom),
//     max_volume_per_atom(max_volume_per_atom),
//     model(model) {

//     }

//     double get_volume_toy(const Eigen::Matrix3d& cell) const {
//         return cell(0, 0);
//     }

//     Eigen::MatrixXd get_new_cell_positions_toy(
//         const Eigen::MatrixXd& positions,
//         double transform
//     ) const {
//         return positions * transform; 
//     }

//     // Helper function to propose a volume step
//     std::tuple<double, double> propose_volume_step(
//         const Eigen::MatrixXd& positions,
//         double step_size,
//         const Eigen::Matrix3d& cell
//     ) const {
//         double dV = step_size * positions.rows() * (rng_engine->random_normal());
//         double orig_V = get_volume_toy(cell);
//         double new_V = std::abs(orig_V + dV);
//         double vol_ratio = new_V / orig_V;

//         double transform = std::pow(vol_ratio, 1.0 / 1.);

//         double p_accept = MC_cell_flat_V_prior ? 1.0 : std::min(1.0, std::pow(vol_ratio, positions.rows()));
//         return std::make_tuple(p_accept, transform);
//     }

//     // Overridden run method to perform the volume step
//     int run(WalkerConfig& walker, double step_size, double Emax) override {
//         auto [p_accept, transform] = propose_volume_step(walker.positions, step_size, walker.cell);
//         if (p_accept < rng_engine->random_float()) {
//             update_statistics(0, 1);
//             return 0;
//         }

//         double old_energy = walker.energy;
//         auto old_cell = walker.cell;
//         auto old_positions = walker.positions;
//         auto old_volume = walker.volume;

//         walker.cell(0,0) *= transform;

//         double new_vol = get_volume_toy(walker.cell);
//         bool maxvol_crit = new_vol > (max_volume_per_atom * walker.positions.rows());
//         bool minvol_crit = new_vol < (min_volume_per_atom * walker.positions.rows());

//         auto reject_shape = maxvol_crit || minvol_crit;

//         if (reject_shape) {
//             walker.cell = old_cell;
//             update_statistics(0, 1);
//             return 0;
//         }

//         walker.positions = get_new_cell_positions_toy(walker.positions, transform);
//         model->eval_energy(walker);

//         if (walker.energy >= Emax) {
//             walker.positions = old_positions;
//             walker.cell = old_cell;
//             walker.energy = old_energy;
//             walker.volume = old_volume;
//             update_statistics(0, 1);
//             return 0;
//         } else {
//             update_statistics(1, 1);
//             return 1;
//         }
//     }
// };

#endif // MCMC_HPP