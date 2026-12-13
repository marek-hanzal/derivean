#pragma once

#include <array>

namespace derivean::simulation::planet {

struct CirculationBalance {
    double volumeRateCubicMetersPerSecond{};
    // Viscous plus inertial secant resistance, finite even at rest.
    double resistancePascalsPerVolumeRate{};
    // Local departures from hydrostatic pressure, starting and ending at the same point.
    std::array<double, 5> pressurePascals{};
};

} // namespace derivean::simulation::planet
