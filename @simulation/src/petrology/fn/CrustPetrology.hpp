#pragma once

namespace derivean::petrology {

inline constexpr double MaximumFelsicMelt = 0.4; // extractable mass fraction, Rapp (1995), credits/planet.md

struct CrustMelt {
    double solidusKelvin;       // onset of melting of the hydrated basalt mixture
    double felsicMassFraction; // extractable TTG mass per unit mass of fertile basalt
};

CrustMelt crustMelt(double pressurePa, double kelvin, double waterMassFraction);

} // namespace derivean::petrology
