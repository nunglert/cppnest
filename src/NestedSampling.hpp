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
#include <filesystem>
#include "utils.hpp"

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


class Walker {
public:
    VectorXd positions;
    double latt_param;
    double energy;

    Walker(const VectorXd& pos, double latt, double en)
        : positions(pos), latt_param(latt), energy(en) {}

    // Copy constructor
    Walker(const Walker& other)
        : positions(other.positions), latt_param(other.latt_param), energy(other.energy) {}
};


class NestedSampling {
public:
    NestedSampling(
        // function<VectorXd(const VectorXd&)> energy_fn, 
        optional<int> n_iterations = 1000,
        optional<int> handle_stepsize_every = 100,
        optional<int> monitor_acceptance_every = 100,
        double pressure = 5,
        int n_walkers = 50,
        int n_walklength = 100,
        double latt_max = 20,
        double latt_min = 0.1,
        double cutoff = 10,
        int sc_dim = 10,
        double stepsize_atom = 1,
        double stepsize_vol = 1,
        double vol_prob = 0.3,
        int save_walkers_every = 50,
        double energy_convergence = 1.e-6,
        string outfile_name = "ns.energies",
        string walker_outfile_name = "ns.walkers",
        string outmatrix_end = ".csv",
        int grid_size = 500,
        vector<double> pair_potential_params = {5., 2., 5., .5, 0.5, 3., 1., 0.1},
        std::filesystem::path savepath = filesystem::current_path()
    ) : 
    pressure{pressure}, 
    n_walkers{n_walkers}, 
    n_walklength{n_walklength}, 
    latt_max{latt_max}, 
    latt_min{latt_min}, 
    cutoff{cutoff}, 
    sc_dim{sc_dim},
    stepsize_atom{stepsize_atom}, 
    stepsize_vol{stepsize_vol}, 
    vol_prob{vol_prob}, 
    save_walkers_every{save_walkers_every}, 
    energy_convergence{energy_convergence}, 
    savepath{savepath},
    outfile(savepath / outfile_name),
    walker_outfile(savepath / walker_outfile_name),
    outmatrix_end{outmatrix_end},
    grid_size{grid_size},
    pair_potential_params{pair_potential_params},
    gen{rd()},
    randfloat{0.0, 1.0},
    randint{0, n_walkers - 1}
    {
        i_iter = 0;
        all_vol_tried = 0;
        all_atom_tried = 0;
        all_vol_acc = 0;
        all_atom_acc = 0;
        shape_rej = 0;

        // cout << "RUNNING DEFAULT CONSTRUCTOR";

        if (handle_stepsize_every.has_value()) {
            this->handle_stepsize_every = handle_stepsize_every.value();
        } else {
            this->handle_stepsize_every = n_walkers;
        }

        if (n_iterations.has_value()) {
            this->n_iterations = n_iterations.value();
        } else {
            this->n_iterations = 100000;
        }

        if (monitor_acceptance_every.has_value()) {
            this->monitor_acceptance_every = monitor_acceptance_every.value();
        } else {
            this->monitor_acceptance_every = 100000;
        }

        // if (outfile_name.has_value()) {
        //     this->outfile_name = outfile_name.value();
        // } else {
        //     this->outfile_name = "run_" + to_string(pressure) + ".energies";
        // }

        // this->outfile.open(this->outfile_name);
        outfile << "# iter, energy, lattice parameter, distance" << endl;
        walker_outfile << "# n_walkers " + to_string(n_walkers) << " save_every " + to_string(save_walkers_every)  << endl;
        
        cout << "constructor" << pressure << savepath << endl;
    }
    
    // Custom move constructor
    NestedSampling(NestedSampling&& other) noexcept :
        pressure{other.pressure}, 
        n_walkers{other.n_walkers}, 
        n_walklength{other.n_walklength}, 
        latt_max{other.latt_max}, 
        latt_min{other.latt_min}, 
        cutoff{other.cutoff}, 
        sc_dim{other.sc_dim},
        stepsize_atom{other.stepsize_atom}, 
        stepsize_vol{other.stepsize_vol}, 
        vol_prob{other.vol_prob}, 
        save_walkers_every{other.save_walkers_every}, 
        energy_convergence{other.energy_convergence},
        savepath{std::move(savepath)},
        outmatrix_end{other.outmatrix_end},
        grid_size{other.grid_size},
        pair_potential_params{other.pair_potential_params},

        gen(std::move(other.gen)), 
        randfloat(std::move(other.randfloat)), 
        randint(std::move(other.randint)),

        n_iterations{other.n_iterations},
        handle_stepsize_every{other.handle_stepsize_every},
        monitor_acceptance_every{other.monitor_acceptance_every},
        walkers(std::move(other.walkers)),
        samples(std::move(other.samples)),
        walker_saves(std::move(other.walker_saves)),
        walker_energies(std::move(other.walker_energies)),
        sample_energies(std::move(other.sample_energies))
    {
        i_iter = other.i_iter;
        all_vol_tried = other.all_vol_tried;
        all_atom_tried = other.all_atom_tried;
        all_vol_acc = other.all_vol_acc;
        all_atom_acc = other.all_atom_acc;
        shape_rej = other.shape_rej;
        // handle_stepsize_every = other.handle_stepsize_every;
        // monitor_acceptance_every = other.monitor_acceptance_every;

        // Move the file stream
        outfile = std::move(other.outfile);
        other.outfile.close();
        walker_outfile = std::move(other.walker_outfile);
        other.walker_outfile.close();

        cout << "move constructor" << pressure << savepath << endl;
    }

    // Custom copy constructor
    // NestedSampling(const NestedSampling& other) :
    //     pressure{other.pressure}, 
    //     n_walkers{other.n_walkers}, 
    //     n_walklength{other.n_walklength}, 
    //     latt_max{other.latt_max}, 
    //     latt_min{other.latt_min}, 
    //     cutoff{other.cutoff}, 
    //     sc_dim{other.sc_dim},
    //     stepsize_atom{other.stepsize_atom}, 
    //     stepsize_vol{other.stepsize_vol}, 
    //     vol_prob{other.vol_prob}, 
    //     save_walkers_every{other.save_walkers_every}, 
    //     energy_convergence{other.energy_convergence},
    //     gen(other.gen), 
    //     randfloat(0.0, 1.0), 
    //     randint(0, other.n_walkers - 1),
    //     walkers(other.walkers),
    //     samples(other.samples),
    //     walker_saves(other.walker_saves),
    //     walker_energies(other.walker_energies),
    //     sample_energies(other.sample_energies)
    // {
    //     i_iter = other.i_iter;
    //     all_vol_tried = other.all_vol_tried;
    //     all_atom_tried = other.all_atom_tried;
    //     all_vol_acc = other.all_vol_acc;
    //     all_atom_acc = other.all_atom_acc;
    //     shape_rej = other.shape_rej;
    //     handle_stepsize_every = other.handle_stepsize_every;
    //     monitor_acceptance_every = other.monitor_acceptance_every;

    //     // Reopen the output file
    //     outfile.open(other.outfile.is_open() ? other.outfile_name : "ns.energies");
    // }

    ~NestedSampling() {
        if (outfile.is_open()) {
            outfile.close();
        }
        if (walker_outfile.is_open()) {
            walker_outfile.close();
        }
    }

private:
    // variables initialized in initializer list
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
    int save_walkers_every;
    double energy_convergence;
    std::filesystem::path savepath;
    ofstream outfile;
    ofstream walker_outfile;
    string outfile_name;
    string walker_outfile_name;
    string outmatrix_end;
    int grid_size;
    vector<double> pair_potential_params;
    random_device rd;
    mt19937 gen;
    uniform_real_distribution<> randfloat;
    uniform_int_distribution<> randint;

    // other variables
    int n_iterations;
    int i_iter;
    int all_vol_tried;
    int all_atom_tried;
    int all_vol_acc;
    int all_atom_acc;
    int shape_rej;
    int handle_stepsize_every;
    int monitor_acceptance_every;
    double emax;
    

    vector<Walker> walkers;
    vector<Walker> samples;
    vector<vector<Walker>> walker_saves;
    vector<double> walker_energies;
    vector<double> sample_energies;
    // Other member variables

public:

    int get_i_iter() {
        return i_iter;
    }

    double get_n_walkers() {
        return n_walkers;
    }

    double get_pressure() {
        return pressure;
    }

    vector<Walker>& get_walkers() {
        return walkers;
    }

    vector<double>& get_walker_energies() {
        return walker_energies;
    }

    double get_emax() {
        return emax;
    }

    void compute_pes() {
        Eigen::MatrixXd rr(grid_size, grid_size);
        Eigen::MatrixXd ll(grid_size, grid_size);
        Eigen::MatrixXd pes(grid_size, grid_size);
        Eigen::VectorXd r = Eigen::VectorXd::LinSpaced(grid_size, 0, latt_max);
        Eigen::VectorXd l = Eigen::VectorXd::LinSpaced(grid_size, 0, latt_max);

        // Note: this is equivalent to `xy` indexing in np.meshgrid
        for (int i_r = 0; i_r < r.size(); ++i_r) {
            for (int i_l = 0; i_l < l.size(); ++i_l) {
                Eigen::Vector2d vec(2);
                vec << 0, r(i_r);
                pes(i_l, i_r) = potential_energy(vec, l(i_l));
                rr(i_l, i_r) = r(i_r);
                ll(i_l, i_r) = l(i_l);
            }
        }

        string header = "distance " + to_string(0) + " " + to_string(latt_max);
        header += " latt_param " + to_string(0) + " " + to_string(latt_max);
        writeMatrixToCSV(pes, savepath / ("matrix_pes" + outmatrix_end), header);
        // writeMatrixToCSV(rr, savepath / ("matrix_rr" + outmatrix_end), header);
        // writeMatrixToCSV(ll, savepath / ("matrix_ll" + outmatrix_end), header);
    }

    VectorXd pair_potential(
        const VectorXd& r, double d = 1.0, double r_e = 1.0, double a = 1.0
    ) {
        VectorXd result(r.size());
        for (int i = 0; i < r.size(); ++i) {
            result[i] = (
                repulsive_gauss(
                    r[i], 
                    pair_potential_params[0],  // 5, 
                    pair_potential_params[1]  // 2
                ) 
                + dip_function(r[i], 
                    pair_potential_params[2],  // 5, 
                    pair_potential_params[3],  // .5, 
                    pair_potential_params[4]  // 0.5
                ) 
                + dip_function(
                    r[i], 
                    pair_potential_params[5],  // 3, 
                    pair_potential_params[6],  // 1., 
                    pair_potential_params[7]  // 0.1
                ) 
            );
        }
        return result;
    }

    double potential_energy(
        const VectorXd& positions, 
        double latt_param
    ) {
        VectorXd interaction_dists = center_at_atoms(positions, latt_param, cutoff, sc_dim);
        VectorXd abs_dists = interaction_dists.cwiseAbs();
        double energy_sum = pair_potential(abs_dists).sum();
        return energy_sum + pressure * latt_param;
    }

    tuple<bool, Walker, bool> volume_step(
        Walker &walker,
        double stepsize
    ) {
        Walker new_walker = walker;

        double scaling = 1 + randfloat(gen) * stepsize;
        double new_latt_param = new_walker.latt_param * scaling;
        if (new_latt_param < latt_min || new_latt_param > latt_max) {
            return {false, new_walker, true};
        }
        VectorXd new_pos = new_walker.positions * scaling;
        double energy = potential_energy(new_pos, new_latt_param);

        bool acc = energy < emax;
        if (acc) {
            new_walker.positions = new_pos;
            new_walker.latt_param = new_latt_param;
            new_walker.energy = energy;
        }

        return {acc, new_walker, false};
    }


    tuple<bool, Walker, bool> atom_step(
        Walker &walker,
        double stepsize
    ) {
        Walker new_walker = walker;
        VectorXd shift = VectorXd::NullaryExpr(
            walker.positions.size(), 
            [&](int) { return randfloat(gen) * stepsize; }
        );
        VectorXd new_pos = walker.positions + shift;
        double energy = potential_energy(new_pos, walker.latt_param);

        bool acc = energy < emax;
        if (acc) {
            // new_walker.positions = new_pos.array().fmod(new_walker.latt_param);
            auto K = new_walker.latt_param;
            new_walker.positions = new_pos.unaryExpr([K](double v) { return fmod(v, K); });
            new_walker.energy = energy;
        }

        return {acc, new_walker, false};
    }
    
    double stepsize_handler(
        vector<Walker>& walkers,
        function<tuple<bool, Walker, bool>(Walker&, double)> step_fn,
        // function<tuple<bool, Walker, bool>(Walker&, double, double)> step_fn,
        double emax,
        double stepsize,
        int n_configs = 50,
        double mod_factor = 1.5,
        pair<double, double> target_range = {0.5, 0.8},
        double stepsize_max = 10,
        double stepsize_min = 1.e-12
    ) {
        vector<int> walk_inds(n_configs);
        generate(
            walk_inds.begin(), 
            walk_inds.end(), 
            [&]() { return randint(gen); }
        );
        int n_step = 0;
        while (true) {
            double stepsize_save = stepsize;
            int acc = 0;
            for (int w_ind : walk_inds) {
                auto [a, x_, x__] = step_fn(walkers[w_ind], stepsize);
                if (a) acc += 1;
            }

            double rate = static_cast<double>(acc) / n_configs;
            if (rate < target_range.first) {
                stepsize /= mod_factor;
            } else if (rate > target_range.second) {
                stepsize *= mod_factor;
            } else {
                break;
            }

            if (stepsize > stepsize_max || stepsize < stepsize_min) {
                return stepsize_save;
            }

            n_step += 1;

            if (n_step > 50) {
                cout << "WARNING: Stepsize handler failed after " << n_step << " cycles" << endl;
                cout << "stepsize=" << stepsize << ", step_fn=" << &step_fn << endl;
                throw exception();
            }
        }

        return stepsize;
    }

    void print_acceptance() {
        cout << "Vol acceptance:  " << static_cast<double>(all_vol_acc) / all_vol_tried << endl;
        cout << "Atom acceptance: " << static_cast<double>(all_atom_acc) / all_atom_tried << endl;
    }

    tuple<vector<double>, vector<double>, vector<double>> get_samples() {
        auto n_samples = samples.size();
        vector<double> distances;
        vector<double> latt_params;
        for (long unsigned int i; i < n_samples; ++i) {
            distances.push_back(abs(samples[i].positions[0] - samples[i].positions[1]));
            latt_params.push_back(samples[i].latt_param);
        }
        return {sample_energies, distances, latt_params};
    }

    void ns_iteration() {
        if (i_iter % save_walkers_every == 0) {
            for (auto w : walkers) {
                auto a = w.latt_param;
                auto d = abs(w.positions[1] - w.positions[0]);
                walker_outfile << setw(12) << setprecision(6) << fixed << a << " " << d << endl;
            }

        }

        int cull_ind = distance(
            walker_energies.begin(), 
            max_element(walker_energies.begin(), walker_energies.end())
        );
        emax = walker_energies[cull_ind];
        samples.push_back(walkers[cull_ind]);
        sample_energies.push_back(emax);

        vector<int> indices(n_walkers);
        iota(indices.begin(), indices.end(), 0);
        indices.erase(indices.begin() + cull_ind);
        uniform_int_distribution<> dis(0, indices.size() - 1);
        int clone_ind = indices[dis(gen)];
        Walker walker_to_walk = walkers[clone_ind];

        if (i_iter % handle_stepsize_every == 0) {
            cout << "... Adjusting stepsizes" << endl;
            stepsize_atom = stepsize_handler(
                walkers, 
                bind(&NestedSampling::atom_step, this, std::placeholders::_1, std::placeholders::_2),
                // &NestedSampling::atom_step,
                emax, 
                stepsize_atom
            );
            stepsize_vol = stepsize_handler(
                walkers, 
                bind(&NestedSampling::volume_step, this, std::placeholders::_1, std::placeholders::_2),
                // &NestedSampling::volume_step,
                emax, 
                stepsize_vol
            );
            cout << "Adjusted atom stepsize to: " << stepsize_atom << endl;
            cout << "Adjusted vol stepsize to: " << stepsize_vol << endl;
        }

        for (int i_walk_step = 0; i_walk_step < n_walklength; ++i_walk_step) {
            uniform_real_distribution<> dis(0.0, 1.0);
            double rand_val = dis(gen);

            if (rand_val < 0.3) {
                auto [acc, new_walker, shape_crit] = volume_step(walker_to_walk, stepsize_vol);
                all_vol_tried += 1;
                all_vol_acc += acc;
                shape_rej += shape_crit;
                walker_to_walk = new_walker;
            } else {
                auto [acc, new_walker, _] = atom_step(walker_to_walk, stepsize_atom);
                all_atom_tried += 1;
                all_atom_acc += acc;
                walker_to_walk = new_walker;
            }
        }

        if (i_iter % monitor_acceptance_every == 0) {
            cout << "... Monitoring acceptance rates" << endl;
            print_acceptance();
        }

        walker_energies[cull_ind] = walker_to_walk.energy;
        walkers[cull_ind] = walker_to_walk;

        auto a = samples[i_iter].latt_param;
        auto d = abs(samples[i_iter].positions[1] - samples[i_iter].positions[0]);
        outfile << setw(12) << setprecision(6) << fixed << i_iter << " " << emax << " " << a << " " << d << endl;

        i_iter += 1;
    }

    void initialize_walkers() {
        // Generate random lattice parameters
        VectorXd walker_latt(n_walkers);
        for (int i = 0; i < n_walkers; ++i) {
            walker_latt(i) = latt_min + randfloat(gen) * (latt_max - latt_min);
        }

        // Generate random positions
        MatrixXd walker_pos(n_walkers, 2);
        for (int i = 0; i < n_walkers; ++i) {
            for (int j = 0; j < 2; ++j) {
                walker_pos(i, j) = randfloat(gen) * walker_latt(i);
            }
        }

        // Initialize walkers
        walkers.clear();
        for (int i = 0; i < n_walkers; ++i) {
            walkers.emplace_back(walker_pos.row(i), walker_latt(i), numeric_limits<double>::infinity());
        }

        // Calculate energies
        walker_energies.clear();
        for (auto& w : walkers) {
            w.energy = potential_energy(w.positions, w.latt_param);
            walker_energies.push_back(w.energy);
        }

        int cull_ind = distance(
            walker_energies.begin(), 
            max_element(walker_energies.begin(), walker_energies.end())
        );
        emax = walker_energies[cull_ind];
    }

    bool checkConvergence() {
        if (sample_energies.size() < 101) {
            std::cerr << "Not enough samples to check convergence." << std::endl;
            return false;
        }
        
        // Take the last 100 elements
        auto start = sample_energies.end() - 100;
        auto end = sample_energies.end();

        // Calculate the mean of the last 100 elements
        double sum = std::accumulate(start, end, 0.0);
        double mean = sum / 100.0;

        // Check convergence
        return std::abs(sample_energies[-1] - mean) < energy_convergence;
    }

    void run() {
        for (int i = 0; i < n_iterations; ++i) {
            ns_iteration();

            // if (i > 1000) {
            //     if (checkConvergence()) {
            //         break;
            //     }
            // }
        }
        outfile.close();

    }

};


class Test {
public:
    Test(
        int a = 1,
        double b = 2,
        optional<double> c = 2
    ) : a(a), b(b) {
        if (c.has_value()) {
            this->c = c.value();
        } else {
            this->c = 1000;
        }
    }


private:
    int a;
    double b;
    double c;

public:

    void print() {
        cout << a << endl;
        cout << b << endl;
        cout << c << endl;
    }
};
