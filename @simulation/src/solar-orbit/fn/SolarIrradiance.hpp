#pragma once

#include "solar-orbit/constant/AstronomicalUnit.hpp"

namespace derivean::simulation::astronomy {

// The evolving stellar reference already includes dilution to one astronomical unit.
[[nodiscard]] inline double solarIrradianceAtDistance(double referenceWattsPerSquareMeter,
                                                      double distanceMeters) noexcept {
    const double ratio = astronomicalUnitMeters / distanceMeters;
    return referenceWattsPerSquareMeter * ratio * ratio;
}

} // namespace derivean::simulation::astronomy
