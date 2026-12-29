// SPDX-License-Identifier: GPL-3.0-only
#include "et_instrument/witness_covariance.hpp"
#include <cmath>
#include <stdexcept>

namespace et::instrument {
namespace {
bool finite(Complex z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

std::vector<ComplexMatrix> project(const Csd& response,const FrequencyRows& modes,
                                  const FrequencyRows& projection) {
    if (response.empty() || response.size()!=modes.size() || modes.size()!=projection.size())
        throw std::invalid_argument("mismatched frequency rows");
    if (modes.front().empty() || modes.front().front().empty())
        throw std::invalid_argument("nonempty witness and independent mode axes required");
    const auto witnesses=modes.front().size();
    const auto independent=modes.front().front().size();
    std::vector<ComplexMatrix> result;
    result.reserve(response.size());
    for (std::size_t k=0;k<response.size();++k) {
        const auto& b=modes[k];
        const auto& m=projection[k];
        if (b.size()!=witnesses || m.size()!=3)
            throw std::invalid_argument("mismatched witness or detector axis");
        for (const auto& row:b) {
            if (row.size()!=independent) throw std::invalid_argument("ragged mode axis");
            for (auto v:row) if (!finite(v)) throw std::invalid_argument("nonfinite witness factor");
        }
        for (const auto& row:m) {
            if (row.size()!=witnesses) throw std::invalid_argument("ragged projection");
            for (auto v:row) if (!finite(v)) throw std::invalid_argument("nonfinite projection");
        }
        const double amplitude=std::sqrt(response[k].real());
        if (!std::isfinite(amplitude)) throw std::invalid_argument("invalid scalar transfer");
        ComplexMatrix c{};
        // Accumulate one independent mode at a time; no intermediate
        // witness covariance or detector-by-mode tensor is allocated.
        for (std::size_t q=0;q<independent;++q) {
            std::array<Complex,3> column{};
            for (std::size_t i=0;i<3;++i) {
                for (std::size_t w=0;w<witnesses;++w)
                    column[i]+=m[i][w]*(amplitude*b[w][q]);
                if (!finite(column[i])) throw std::invalid_argument("projected mode outside numerical range");
            }
            for (std::size_t i=0;i<3;++i) {
                c[i*3+i]+=std::norm(column[i]);
                for (std::size_t j=0;j<i;++j) c[i*3+j]+=column[i]*std::conj(column[j]);
            }
        }
        for (std::size_t i=0;i<3;++i)
            for (std::size_t j=0;j<i;++j) c[j*3+i]=std::conj(c[i*3+j]);
        for (auto z:c) if (!finite(z)) throw std::invalid_argument("strain CSD outside numerical range");
        result.push_back(c);
    }
    return result;
}
}

std::vector<ComplexMatrix> body_wave_network(const std::vector<double>& f,
    const FrequencyRows& modes,const FrequencyRows& projection,
    double density,double fraction,double arm) {
    return project(body_wave(f,Csd(f.size(),Complex(1.,0.)),density,fraction,arm),modes,projection);
}
std::vector<ComplexMatrix> rayleigh_network(const std::vector<double>& f,
    const FrequencyRows& modes,const FrequencyRows& projection,
    double depth,double density,double arm,double gamma) {
    return project(rayleigh(f,Csd(f.size(),Complex(1.,0.)),depth,density,arm,gamma),modes,projection);
}
}
