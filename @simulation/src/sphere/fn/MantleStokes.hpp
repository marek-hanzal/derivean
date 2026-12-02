#pragma once

#include <span>

namespace derivean::sim {

// Dimensionless coefficient of the unit-sphere gradient for each spherical-harmonic degree
// in a 2-layer mantle (η_lower / η_upper = 20 at 660 km; Hager 1984; Kramer, Davies & Wilson 2021).
std::span<const double> mantleStokesTangentialGains();

// Dimensionless buoyancy-weighted convective work W_l = (1 / (1 - a)) ∫ f_b(x) u_r(x) dx per degree l.
std::span<const double> mantleStokesModalWork();

} // namespace derivean::sim
