// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <array>
#include <complex>
#include <vector>

namespace et::instrument {
using Complex = std::complex<double>;
using Csd = std::vector<Complex>;
using Matrix = std::array<double,9>;

// Positive strictly increasing f [Hz]; velocity CSD [(m/s)^2/Hz].
// Output strain CSD [1/Hz]. Single-mass couplings, not site covariance.
Csd body_wave(const std::vector<double>& f, const Csd& velocity,
              double density_kg_m3, double p_fraction, double arm_length_m);
Csd rayleigh(const std::vector<double>& f, const Csd& vertical_velocity,
             double depth_m, double density_kg_m3, double arm_length_m,
             double surface_coupling);

// Physical (not normalized-ORF) co-located 60-degree cyclic SGWB matrix,
// one-sided strain CSD, row-major ET1/ET2/ET3.
std::vector<Matrix> isotropic_triangle(const std::vector<double>& f,
                                      const std::vector<double>& omega_gw,
                                      double hubble_s_inv);
}
