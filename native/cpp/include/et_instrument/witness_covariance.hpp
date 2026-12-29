// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include "et_instrument/newtonian.hpp"

namespace et::instrument {
// Frequency-major. modes[f][witness][independent_mode] in (m/s)/sqrt(Hz);
// projection[f][detector][witness] dimensionless complex calibrated coupling.
// A common single-mass scalar response is used across witness positions.
// The caller owns orientation, signed phase, geometry and calibration.
using ComplexRows = std::vector<std::vector<Complex>>;
using FrequencyRows = std::vector<ComplexRows>;
using ComplexMatrix = std::array<Complex,9>;

std::vector<ComplexMatrix> body_wave_network(const std::vector<double>& f,
    const FrequencyRows& modes,const FrequencyRows& projection,
    double density,double p_fraction,double arm);
std::vector<ComplexMatrix> rayleigh_network(const std::vector<double>& f,
    const FrequencyRows& modes,const FrequencyRows& projection,
    double depth,double density,double arm,double surface_coupling);
}
