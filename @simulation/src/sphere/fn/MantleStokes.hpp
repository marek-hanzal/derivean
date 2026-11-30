#pragma once

#include <span>

namespace derivean::sim {

// Dimensionless coefficient of the unit-sphere gradient for each spherical-harmonic degree.
// Evaluated at the base of the asthenospheric shear channel (Kramer, Davies & Wilson 2021).
std::span<const double> mantleStokesTangentialGains();

} // namespace derivean::sim
