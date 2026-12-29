// SPDX-License-Identifier: GPL-3.0-only
#include "et_instrument/newtonian.hpp"
#include "et_instrument/witness_covariance.hpp"
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

namespace {
void require(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}
template <typename F> void rejects(F f) {
    try {f();} catch (const std::invalid_argument&) {return;}
    throw std::runtime_error("invalid input accepted");
}
}
int main() {
    using namespace et::instrument;
    constexpr double pi=std::numbers::pi_v<double>;
    const Complex c=1e-16*Complex(-1.,2.);
    const auto body=body_wave({1.,2.},{c,c},2800.,1./3.,10000.);
    // Independent historical reference values (not generated header).
    const double expected=std::pow(4.*pi*6.67430e-11*2800./3.,2)*2./(1e8*std::pow(2.*pi,6));
    require(std::abs(body[0]/(c*expected)-1.)<2e-14,"body normalization");
    require(std::abs(body[0]/body[1]-64.)<1e-12,"body frequency scaling");
    const auto ray_surface=rayleigh({3.,10.},{c,c},0.,2800.,10000.,.87);
    const auto ray_depth=rayleigh({3.,10.},{c,c},300.,2800.,10000.,.87);
    for (std::size_t i=0;i<ray_surface.size();++i) {
        require(std::abs(ray_depth[i])<std::abs(ray_surface[i]),"Rayleigh depth fixture");
        require(std::abs(std::arg(ray_surface[i])-std::arg(c))<1e-14,"Rayleigh CSD phase");
    }
    const auto matrix=isotropic_triangle({10.,20.},{1e-9,1e-9},2.2e-18);
    // 60-degree tensor norm: sin^2(60)/2; isotropic tensor average 2/5.
    const double diag=3.*std::pow(2.2e-18,2)*1e-9/(2.*pi*pi*1000.)*(2./5.)*(3./8.);
    require(std::abs(matrix[0][0]/diag-1.)<2e-14,"physical SGWB normalization");
    require(matrix[0][0]+matrix[0][1]+matrix[0][2]==0.,"null eigenvector");
    require(matrix[0][0]/matrix[1][0]==8.,"SGWB frequency scaling");
    rejects([&]{body_wave({1.},{c},2800.,-1.,10000.);});
    rejects([&]{body_wave({2.,1.},{c,c},2800.,.5,10000.);});
    rejects([&]{rayleigh({.5},{c},0.,2800.,10000.,.87);});
    rejects([&]{isotropic_triangle({10.},{-1.},2.2e-18);});
    // Two witness rows, one shared mode. The supplied projection preserves
    // complex phase, coherent cancellation and cross-spectrum sign.
    const FrequencyRows b{{{1.},{Complex(0.,2.)}}};
    const FrequencyRows w{{{1.,0.},{0.,1.},{1.,Complex(0.,.5)}}};
    const double gain=body_wave({1.},{1.},2800.,1./3.,10000.)[0].real();
    const auto full=body_wave_network({1.},b,w,2800.,1./3.,10000.)[0];
    require(std::abs(full[0]/gain-1.)<2e-14,"witness power");
    require(std::abs(full[1]/gain-Complex(0.,-2.))<2e-14,"complex witness cross phase");
    require(full[2]==Complex(0.,0.) && full[8]==Complex(0.,0.),"coherent cancellation");
    require(full[3]==std::conj(full[1]),"Hermitian witness covariance");
    rejects([&]{body_wave_network({1.},b,{{{1.},{1.},{1.}}},2800.,.5,10000.);});
    std::cout<<"Native Newtonian and SGWB qualification passed\n";
}
