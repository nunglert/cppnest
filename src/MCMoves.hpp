#ifndef MCMC_HPP
#define MCMC_HPP

#include <cassert>  // assert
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
#include "NestedSampling.hpp"
#include "InteractionModel.hpp"
#include "StructureUtils.hpp"
#include "RNG.hpp"
#include <type_traits>
#include <stdexcept>

using namespace std;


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

class StepDriverBase {
public:
    // string name;
    int n_calls;
    int tries_per_call;
    double step_size;
    double step_size_max;
    double min_rate;
    double max_rate;
    RNG& rng_engine;
    
    // Virtual destructor to ensure proper cleanup of derived objects
    StepDriverBase(
        // string name,
        int n_calls,
        int tries_per_call,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        RNG& rng_engine
    )
    : 
    // name{name},
    n_calls{n_calls},
    tries_per_call{tries_per_call},
    step_size{step_size},
    step_size_max{step_size_max},
    min_rate{min_rate},
    max_rate{max_rate},
    rng_engine{rng_engine}
    {

    }
    virtual ~StepDriverBase() = default;

    /**
    * @brief Function to run the MC move.
    * 
    * @param walker
    * @param step_size
    * @param Emax
    * 
    * @return tuple containing acceptance rate of step and resulting 
    *   WalkerConfig. 
    */
    virtual int run(
        WalkerConfig& walker,
        double step_size,
        double Emax
    ) const = 0;

};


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


class VolumeStepDriver : public StepDriverBase {
private:
    // string name = "volume";
    bool MC_cell_flat_V_prior;
    double min_volume_per_atom;
    double max_volume_per_atom;
    // function<double(WalkerConfig, double)> energy_fn;
    shared_ptr<InteractionModelBase> model;

public:
    VolumeStepDriver(
        // function<double(WalkerConfig, double)> energy_fn,
        shared_ptr<InteractionModelBase> model,
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        RNG& rng_engine,
        bool MC_cell_flat_V_prior,
        double min_volume_per_atom, 
        double max_volume_per_atom
    )
    :
    StepDriverBase(
        // name,
        n_calls,
        1,
        step_size,
        step_size_max,
        min_rate,
        max_rate,
        rng_engine
    ),
    MC_cell_flat_V_prior{MC_cell_flat_V_prior},
    min_volume_per_atom{min_volume_per_atom},
    max_volume_per_atom{max_volume_per_atom},
    model{model}
    {
        // if (not check_has_eval_energy(*model)) {
        //     throw std::runtime_error("InteractionModel needs a eval_energy member function!");
        // }
    }

std::tuple<double, Eigen::Matrix3d> propose_volume_step(
    const Eigen::MatrixXd& positions,  // positions is (n_atoms, 3)
    double step_size,
    const Eigen::Matrix3d& cell
) const {
    // Random volume perturbation (use a proper random number generator in real code)
    double dV = step_size * positions.rows() * (rng_engine.random_normal());

    double orig_V = get_volume(cell);
    double new_V = std::abs(orig_V + dV);
    double vol_ratio = new_V / orig_V;

    // Create transformation matrix (scales each axis)
    Eigen::Matrix3d transform = Eigen::Matrix3d::Identity() * std::pow(vol_ratio, 1.0 / 3.0);

    // Acceptance probability calculation
    double p_accept;
    if (MC_cell_flat_V_prior) {
        p_accept = 1.0;
    } else {
        p_accept = std::min(1.0, std::pow(vol_ratio, positions.rows()));
    }

    return std::make_tuple(p_accept, transform);
}

int run(
    WalkerConfig& walker,
    double step_size,
    double Emax
) const override {
    // Propose a volume step using the positions and the current cell
    auto [p_accept, transform] = propose_volume_step(
        walker.positions,  // positions is Eigen::MatrixXd
        step_size,
        walker.cell       // cell is Eigen::Matrix3d
    );
    // auto walker_save = walker;

    auto old_cell = walker.cell;
    auto old_positions = walker.positions;
    // Apply the transformation to the cell
    walker.cell = walker.cell * transform;

    // Check if the new cell meets the shape criteria
    auto reject_shape = check_cell_shape_criteria(
        walker.cell, 
        min_volume_per_atom, 
        max_volume_per_atom, 
        0., 
        walker.positions.rows()
    );
    if (reject_shape) {
        // If criteria are violated, reject the step
        return 0;
    }

    walker.positions = get_new_cell_positions(walker.cell, old_cell, walker.positions);

    // Evaluate the new walker (you would define evaluate_energy elsewhere)
    model->eval_energy(walker);

    // If the energy exceeds Emax, reject the step
    if (walker.energy >= Emax) {
        walker.positions = old_positions;
        walker.cell = old_cell;
        return 0;
    }
    else {
        return 1;
    }
}

};




class SweepStepDriver : public StepDriverBase {
private:
    // string name = "volume";
    int n_atoms;
    double min_volume_per_atom;
    double max_volume_per_atom;
    // function<double(WalkerConfig, double)> contrib_fn;
    shared_ptr<InteractionModelBase> model;

public:
    SweepStepDriver(
        // function<double(WalkerConfig, double)> contrib_fn,
        shared_ptr<InteractionModelBase> model,
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        RNG& rng_engine,
        int n_atoms
    )
    :
    StepDriverBase(
        // name,
        n_calls,
        n_atoms,
        step_size,
        step_size_max,
        min_rate,
        max_rate,
        rng_engine
    ),
    n_atoms{n_atoms},
    model{model}
    {
    }

int run(
    WalkerConfig& walker,
    double step_size,
    double Emax
) const override {

    auto& pos = walker.positions;
    auto dEmax = Emax - walker.energy;
    int total_acc = 0;
    for (int i_at = 0; i_at < n_atoms; i_at++) {
        auto d_pos = rng_engine.random_normal_vector3d();
        auto [acc, dE] = model->move_atom_1(pos, walker.cell, i_at, d_pos, dEmax);
        if (acc) {
            walker.energy += dE;
        }
        total_acc += acc;
    }

    return total_acc;
}


};


#endif // MCMC_HPP
