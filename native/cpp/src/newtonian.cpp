// SPDX-License-Identifier: GPL-3.0-only
#include "et_instrument/newtonian.hpp"
#include <gw_constants/constants.hpp>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace et::instrument {
namespace {
constexpr double pi = std::numbers::pi_v<double>;
constexpr double G = gw::constants::G_M3_KG_S2;

bool positive(double x) { return std::isfinite(x) && x>0.; }
void validate_grid(const std::vector<double>& f, std::size_t n) {
    if (f.empty() || f.size()!=n) throw std::invalid_argument("invalid frequency grid length");
    for (std::size_t i=0;i<f.size();++i)
        if (!positive(f[i]) || (i && f[i]<=f[i-1]))
            throw std::invalid_argument("expected positive increasing frequencies");
}
bool finite(Complex x) { return std::isfinite(x.real()) && std::isfinite(x.imag()); }
void validate_velocity(const std::vector<double>& f,const Csd& velocity,
                       double density,double arm) {
    validate_grid(f,velocity.size());
    if (!positive(density) || !positive(arm))
        throw std::invalid_argument("invalid density or arm length");
    for (const auto& c:velocity)
        if (!finite(c)) throw std::invalid_argument("nonfinite velocity CSD");
}
Complex scaled(Complex c,double factor) {
    Complex result=c*factor;
    if (!finite(result)) throw std::invalid_argument("strain CSD outside numerical range");
    return result;
}
}

Csd body_wave(const std::vector<double>& f,const Csd& velocity,double density,
              double p_fraction,double arm) {
    validate_velocity(f,velocity,density,arm);
    if (!std::isfinite(p_fraction) || p_fraction<0. || p_fraction>1.)
        throw std::invalid_argument("invalid P-wave fraction");
    const double amplitude=4.*pi*G*density/(3.*arm);
    const double factor=amplitude*amplitude*(3.*p_fraction+1.);
    Csd result;
    result.reserve(f.size());
    for (std::size_t i=0;i<f.size();++i)
        result.push_back(scaled(velocity[i],factor/std::pow(2.*pi*f[i],6)));
    return result;
}

Csd rayleigh(const std::vector<double>& f,const Csd& velocity,double depth,
             double density,double arm,double surface_coupling) {
    validate_velocity(f,velocity,density,arm);
    if (!std::isfinite(depth) || depth<0. || !positive(surface_coupling)
        || f.front()<1. || f.back()>100.)
        throw std::invalid_argument("outside Terziet reference domain, 1-100 Hz");
    Csd result;
    result.reserve(f.size());
    // Published reference model coefficients, not universal constants.
    constexpr double v_p=4050.,v_s=2400.;
    const double amplitude=std::sqrt(2.)*pi*G*surface_coupling*density/arm;
    for (std::size_t i=0;i<f.size();++i) {
        const double vr=2000.*std::exp(-f[i]/4.)+300.;
        const double k=2.*pi*f[i]/vr;
        const double qp=std::sqrt(1.-std::pow(vr/v_p,2));
        const double qs=std::sqrt(1.-std::pow(vr/v_s,2));
        const double zeta=std::sqrt(qp/qs);
        // Algebraically cancel k before arithmetic; use normalized q/k.
        const double depth_k=k*depth;
        const double transfer=(-(1.+zeta)*std::exp(-depth_k)
            +(2./3.)*(2.*std::exp(-qp*depth_k)+zeta*qs*std::exp(-qs*depth_k)))
            /(1.-zeta);
        const double a=amplitude*transfer;
        result.push_back(scaled(velocity[i],a*a/std::pow(2.*pi*f[i],6)));
    }
    return result;
}

std::vector<Matrix> isotropic_triangle(const std::vector<double>& f,
                                      const std::vector<double>& omega,double hubble) {
    validate_grid(f,omega.size());
    if (!positive(hubble)) throw std::invalid_argument("invalid Hubble rate");
    std::vector<Matrix> result;
    result.reserve(f.size());
    for (std::size_t i=0;i<f.size();++i) {
        if (!std::isfinite(omega[i]) || omega[i]<0.)
            throw std::invalid_argument("invalid Omega_GW");
        const double scale=9.*hubble*hubble*omega[i]/(40.*pi*pi*std::pow(f[i],3));
        if (!std::isfinite(scale)) throw std::invalid_argument("strain CSD outside numerical range");
        const double cross=-.5*scale;
        result.push_back({scale,cross,cross,cross,scale,cross,cross,cross,scale});
    }
    return result;
}
}
