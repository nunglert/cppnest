#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "Analyse.hpp"

namespace py = pybind11;

// Single PYBIND11_MODULE block
PYBIND11_MODULE(_pybind_analyse, m) {
    m.doc() = "Pybind11 wrapper for the Analyse module";

    // Expose the Metadata struct
    py::class_<Metadata>(m, "Metadata")
        .def(py::init<>())
        .def_readwrite("n_walkers", &Metadata::n_walkers)
        .def_readwrite("n_cull", &Metadata::n_cull)
        .def_readwrite("n_extra_dof", &Metadata::n_extra_dof)
        .def_readwrite("flat_v_prior", &Metadata::flat_v_prior)
        .def_readwrite("n_atoms", &Metadata::n_atoms);

    // Expose the AnalysisResult struct
    py::class_<AnalysisResult>(m, "AnalysisResult")
        .def_readwrite("temperature", &AnalysisResult::temperature)
        .def_readwrite("log_Z", &AnalysisResult::log_Z)
        .def_readwrite("Helmholtz_F", &AnalysisResult::Helmholtz_F)
        .def_readwrite("U", &AnalysisResult::U)
        .def_readwrite("Cvp", &AnalysisResult::Cvp)
        .def_readwrite("V", &AnalysisResult::V)
        .def_readwrite("thermal_exp", &AnalysisResult::thermal_exp);

    // Expose the Analyser class
    py::class_<Analyser>(m, "Analyser")
        .def(py::init<const Metadata&, const std::vector<double>&, const std::vector<double>&>())
        .def("compute_temperature_range", &Analyser::compute_temperature_range,
             py::arg("T_min"), py::arg("dT"), py::arg("n_T"), py::arg("verbose") = false);

    // Expose free functions
    m.def("parse_energy_file", &parse_energy_file, "Parse an energy file and return metadata, energies, and volumes.");
}
