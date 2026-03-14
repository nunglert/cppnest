#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/eigen.h>

#include "InteractionModel.hpp"
#include "WalkerConfig.hpp"
#include "NestedSampler.hpp"
#include "NestedSamplerRejection.hpp"

namespace py = pybind11;

PYBIND11_MODULE(_pybind_simulation, m) {
    m.doc() = "Pybind11 wrapper for nested sampling simulation classes";

    // --- WalkerConfig ---
    py::class_<WalkerConfig>(m, "WalkerConfig")
        .def(py::init<const Eigen::MatrixXd&, const Eigen::Matrix3d&>(),
             py::arg("positions"), py::arg("cell"))
        .def(py::init<const Eigen::MatrixXd&, const Eigen::Matrix3d&, double>(),
             py::arg("positions"), py::arg("cell"), py::arg("energy"))
        .def(py::init<const Eigen::MatrixXd&, const Eigen::Matrix3d&, double, double>(),
             py::arg("positions"), py::arg("cell"), py::arg("energy"), py::arg("volume"))
        .def(py::init<double, double>(),
             py::arg("latt_param"), py::arg("distance"),
             "Create a toy system walker (2 atoms, 1D)")
        .def_readwrite("positions", &WalkerConfig::positions)
        .def_readwrite("cell", &WalkerConfig::cell)
        .def_readwrite("energy", &WalkerConfig::energy)
        .def_readwrite("volume", &WalkerConfig::volume)
        .def("serialize", &WalkerConfig::serialize)
        .def("__repr__", [](const WalkerConfig& w) {
            std::ostringstream oss;
            oss << "WalkerConfig(energy=" << w.energy
                << ", volume=" << w.volume
                << ", n_atoms=" << w.positions.rows() << ")";
            return oss.str();
        });

    // --- InteractionModelBase ---
    py::class_<InteractionModelBase, std::shared_ptr<InteractionModelBase>>(m, "InteractionModelBase");

    // --- JaglaModel ---
    py::class_<JaglaModel, InteractionModelBase, std::shared_ptr<JaglaModel>>(m, "JaglaModel")
        .def(py::init<double, double, double, double, double>(),
             py::arg("sigma") = 1.0,
             py::arg("d_a") = 1.72,
             py::arg("w_a") = -1.0,
             py::arg("w_r") = 3.5,
             py::arg("cutoff") = 3.0)
        .def("eval_potential_energy", &JaglaModel::eval_potential_energy)
        .def_readonly("sigma", &JaglaModel::sigma)
        .def_readonly("d_a", &JaglaModel::d_a)
        .def_readonly("w_a", &JaglaModel::w_a)
        .def_readonly("w_r", &JaglaModel::w_r)
        .def_readonly("cutoff", &JaglaModel::cutoff);

    // --- LennardJonesModel ---
    py::class_<LennardJonesModel, InteractionModelBase, std::shared_ptr<LennardJonesModel>>(m, "LennardJonesModel")
        .def(py::init<double, double, double, std::string>(),
             py::arg("eps") = 1.0,
             py::arg("sig") = 1.0,
             py::arg("cut") = 3.0,
             py::arg("cutoff_type") = "simple")
        .def("eval_potential_energy", &LennardJonesModel::eval_potential_energy)
        .def_readonly("epsilon", &LennardJonesModel::epsilon)
        .def_readonly("sigma", &LennardJonesModel::sigma)
        .def_readonly("cutoff", &LennardJonesModel::cutoff);

    // --- ToyModel ---
    py::class_<ToyModel, InteractionModelBase, std::shared_ptr<ToyModel>>(m, "ToyModel")
        .def(py::init<double, std::vector<double>>(),
             py::arg("cutoff") = 10.0,
             py::arg("pair_potential_params") = std::vector<double>{5., 2., 5., .5, 0.5, 3., 1., 0.1})
        .def("eval_potential_energy", &ToyModel::eval_potential_energy)
        .def("pair_potential", &ToyModel::pair_potential)
        .def("pair_potential_range", &ToyModel::pair_potential_range);

    // --- NestedSampler ---
    py::class_<NestedSampler>(m, "NestedSampler")
        .def(py::init<
                bool, std::string, const std::string&, const std::string&,
                const std::string&, const std::string&, const std::string&,
                std::shared_ptr<InteractionModelBase>,
                int, double, double, double, unsigned int, double, double,
                unsigned int, unsigned int, unsigned int,
                double, double, double, std::string, double,
                int, double, double, double, double,
                int, double, double, double, double, bool,
                int, double, double, double, double,
                int, double, double, double, double,
                int, int, int, int, int, int, int, std::string
             >(),
             py::arg("debug") = false,
             py::arg("working_dir") = ".",
             py::arg("out_file") = "ns.out",
             py::arg("traj_file") = "ns.traj",
             py::arg("walker_file") = "ns.walkers",
             py::arg("energies_file") = "ns.energies",
             py::arg("debug_file") = "ns.debug",
             py::arg("interaction_model"),
             py::arg("walklength") = 10,
             py::arg("pressure") = 0.0,
             py::arg("step_adjust_factor") = 1.05,
             py::arg("n_samples_per_move_type") = 5.0,
             py::arg("rng_seed") = 42,
             py::arg("min_volume_per_atom") = 0.5,
             py::arg("max_volume_per_atom") = 100.0,
             py::arg("n_walkers") = 100,
             py::arg("n_atoms") = 16,
             py::arg("n_parallel") = 1,
             py::arg("init_min_distance") = 0.5,
             py::arg("init_min_volume_per_atom") = 0.5,
             py::arg("init_max_volume_per_atom") = 100.0,
             py::arg("init_mode") = "random",
             py::arg("cell_min_aspect_ratio") = 0.5,
             // Sweep
             py::arg("sweep_ncalls") = 1,
             py::arg("sweep_step_size") = 0.1,
             py::arg("sweep_step_size_max") = 1.0,
             py::arg("sweep_min_rate") = 0.2,
             py::arg("sweep_max_rate") = 0.5,
             // Volume
             py::arg("volume_ncalls") = 1,
             py::arg("volume_step_size") = 0.1,
             py::arg("volume_step_size_max") = 1.0,
             py::arg("volume_min_rate") = 0.2,
             py::arg("volume_max_rate") = 0.5,
             py::arg("volume_flat_V_prior") = false,
             // Stretch
             py::arg("stretch_ncalls") = 1,
             py::arg("stretch_step_size") = 0.1,
             py::arg("stretch_step_size_max") = 1.0,
             py::arg("stretch_min_rate") = 0.2,
             py::arg("stretch_max_rate") = 0.5,
             // Shear
             py::arg("shear_ncalls") = 1,
             py::arg("shear_step_size") = 0.1,
             py::arg("shear_step_size_max") = 1.0,
             py::arg("shear_min_rate") = 0.2,
             py::arg("shear_max_rate") = 0.5,
             // Toy
             py::arg("toy_atom_ncalls") = 0,
             py::arg("toy_volume_ncalls") = 0,
             py::arg("adjust_stepsize_interval") = 10,
             py::arg("monitor_accrates_interval") = 100,
             py::arg("traj_interval") = 10,
             py::arg("snapshot_interval") = 10000,
             py::arg("append_walkers") = 0,
             py::arg("potential_model") = "Jagla")
        .def("run", &NestedSampler::run, py::arg("max_iterations"))
        .def("get_walkers", &NestedSampler::get_walkers, py::return_value_policy::reference_internal)
        .def_readonly("iterations_", &NestedSampler::iterations_)
        .def_readonly("emax_", &NestedSampler::emax_)
        .def_readonly("n_walkers", &NestedSampler::n_walkers)
        .def_readonly("n_atoms", &NestedSampler::n_atoms)
        .def_readonly("sample_energies_", &NestedSampler::sample_energies_);

    // --- RejectionNestedSampler (toy model only) ---
    py::class_<RejectionNestedSampler>(m, "RejectionNestedSampler")
        .def(py::init<
                bool, std::string, const std::string&, const std::string&,
                const std::string&, const std::string&, const std::string&,
                std::shared_ptr<InteractionModelBase>,
                double, unsigned int, double, double,
                unsigned int, unsigned int,
                double, double, bool,
                int, int, int, int
             >(),
             py::arg("debug") = false,
             py::arg("working_dir") = ".",
             py::arg("out_file") = "ns.out",
             py::arg("traj_file") = "ns.traj",
             py::arg("walker_file") = "ns.walkers",
             py::arg("energies_file") = "ns.energies",
             py::arg("debug_file") = "ns.debug",
             py::arg("interaction_model"),
             py::arg("pressure") = 0.0,
             py::arg("rng_seed") = 42,
             py::arg("min_volume_per_atom") = 0.5,
             py::arg("max_volume_per_atom") = 100.0,
             py::arg("n_walkers") = 100,
             py::arg("n_parallel") = 1,
             py::arg("init_min_volume_per_atom") = 0.5,
             py::arg("init_max_volume_per_atom") = 100.0,
             py::arg("volume_flat_V_prior") = false,
             py::arg("traj_interval") = 10,
             py::arg("snapshot_interval") = 10000,
             py::arg("append_walkers") = 0,
             py::arg("max_rejection") = 10000)
        .def("run", &RejectionNestedSampler::run, py::arg("max_iterations"))
        .def("get_walkers", &RejectionNestedSampler::get_walkers, py::return_value_policy::reference_internal)
        .def_readonly("iterations_", &RejectionNestedSampler::iterations_)
        .def_readonly("emax_", &RejectionNestedSampler::emax_)
        .def_readonly("n_walkers", &RejectionNestedSampler::n_walkers)
        .def_readonly("n_atoms", &RejectionNestedSampler::n_atoms)
        .def_readonly("sample_energies_", &RejectionNestedSampler::sample_energies_);
}
