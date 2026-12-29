// SPDX-License-Identifier: GPL-3.0-only
#include "et_instrument/newtonian.hpp"
#include "et_instrument/witness_covariance.hpp"
#include <pybind11/complex.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py=pybind11;
PYBIND11_MODULE(et_instrument_native,m) {
    m.def("body_wave",&et::instrument::body_wave,py::call_guard<py::gil_scoped_release>());
    m.def("rayleigh",&et::instrument::rayleigh,py::call_guard<py::gil_scoped_release>());
    m.def("isotropic_triangle",&et::instrument::isotropic_triangle,py::call_guard<py::gil_scoped_release>());
    m.def("body_wave_network",&et::instrument::body_wave_network,py::call_guard<py::gil_scoped_release>());
    m.def("rayleigh_network",&et::instrument::rayleigh_network,py::call_guard<py::gil_scoped_release>());
}
