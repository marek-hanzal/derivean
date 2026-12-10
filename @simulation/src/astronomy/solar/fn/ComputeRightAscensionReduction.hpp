#pragma once

#include <cmath>

namespace derivean::simulation::astronomy {

inline double computeRightAscensionReduction(double sineOrbitalLongitude, double cosineOrbitalLongitude,
                                             double axialObliquityRadians) noexcept {
    const double cosineObliquity = std::cos(axialObliquityRadians);
    return std::atan2((cosineObliquity - 1.0) * sineOrbitalLongitude * cosineOrbitalLongitude,
                      cosineOrbitalLongitude * cosineOrbitalLongitude +
                          cosineObliquity * sineOrbitalLongitude * sineOrbitalLongitude);
}

} // namespace derivean::simulation::astronomy
