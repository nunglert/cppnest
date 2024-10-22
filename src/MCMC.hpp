#ifndef MCMC_HPP
#define MCMC_HPP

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
#include "StructureUtils.hpp"

using namespace std;

class WalkerConfig {
public:
    Eigen::Matrix3d positions;
    Eigen::Matrix3d cell;
    double energy;

    WalkerConfig(const Matrix3d& pos, const Matrix3d& cell, double en)
        : positions(pos), cell(cell), energy(en) {
            // cout << "walker constructor called" << endl;
        }

    // Copy constructor
    WalkerConfig(const WalkerConfig& other)
        : positions(other.positions), cell(other.cell), energy(other.energy) {
            // cout << "walker copy constructor called" << endl;
        }

    // Copy assignment constructor
    WalkerConfig& operator=(const WalkerConfig& other) {
        // Check for self-assignment (a = a)
        cout << "walker copy assignment constructor called" << endl;
        if (this == &other) {
            return *this;  // Return *this to allow chained assignments
        }

        // Perform a deep copy of the fields
        positions = other.positions;
        cell = other.cell;
        energy = other.energy;

        return *this;  // Return *this to allow chained assignments
    }

};

class StepDriverBase {
public:
    virtual void print() const {
        std::cout << "Base class\n";
    }
    
    // Virtual destructor to ensure proper cleanup of derived objects
    StepDriverBase(
        // string name,
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate
    )
    : 
    // name{name},
    n_calls{n_calls},
    step_size{step_size},
    step_size_max{step_size_max},
    min_rate{min_rate},
    max_rate{max_rate}
    {

    }
    virtual ~StepDriverBase() = default;

    virtual tuple<int, WalkerConfig> run(
        WalkerConfig walker,
        double step_size,
        double Emax,
        double pressure
    ) const = 0;

    // string name;
    int n_calls;
    double step_size;
    double step_size_max;
    double min_rate;
    double max_rate;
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
    function<double(WalkerConfig, double)> energy_fn;

public:
    VolumeStepDriver(
        function<double(WalkerConfig, double)> energy_fn,
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        bool MC_cell_flat_V_prior,
        double min_volume_per_atom, 
        double max_volume_per_atom 
    )
    :
    StepDriverBase(
        // name,
        n_calls,
        step_size,
        step_size_max,
        min_rate,
        max_rate
    ),
    MC_cell_flat_V_prior{MC_cell_flat_V_prior},
    min_volume_per_atom{min_volume_per_atom},
    max_volume_per_atom{max_volume_per_atom},
    energy_fn{energy_fn}
    {

    }

std::tuple<double, Eigen::Matrix3d> propose_volume_step(
    const Eigen::MatrixXd& positions,  // positions is (n_atoms, 3)
    double step_size,
    const Eigen::Matrix3d& cell
) const {
    // Random volume perturbation (use a proper random number generator in real code)
    double dV = step_size * positions.rows() * ((rand() / (double)RAND_MAX) - 0.5);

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

std::tuple<int, WalkerConfig> run(
    WalkerConfig walker,
    double step_size,
    double Emax,
    double pressure
) const override {
    // Propose a volume step using the positions and the current cell
    auto [p_accept, transform] = propose_volume_step(
        walker.positions,  // positions is Eigen::MatrixXd
        step_size,
        walker.cell       // cell is Eigen::Matrix3d
    );
    auto walker_save = walker;

    // Apply the transformation to the cell
    walker.cell = walker.cell * transform;

    // Check if the new cell meets the shape criteria
    auto reject_shape = check_cell_shape_criteria(
        walker.cell, 
        min_volume_per_atom, 
        max_volume_per_atom, 
        1., 
        walker.positions.rows()
    );
    if (reject_shape) {
        // If criteria are violated, reject the step
        return std::make_tuple(0, walker_save);
    }

    // Evaluate the new walker (you would define evaluate_energy elsewhere)
    double new_energy = energy_fn(walker, pressure);

    // If the energy exceeds Emax, reject the step
    if (new_energy >= Emax) {
        return std::make_tuple(0, walker_save);
    }
    else {
        walker.energy = new_energy;
        return std::make_tuple(1, walker);
    }
}

};



class MCMCHandler {

public:
    MCMCHandler(
        vector<shared_ptr<StepDriverBase>> step_drivers
    ) 
    : 
    step_drivers{step_drivers}
    {
        
    }

vector<shared_ptr<StepDriverBase>> step_drivers;

};

#endif // MCMC_HPP
