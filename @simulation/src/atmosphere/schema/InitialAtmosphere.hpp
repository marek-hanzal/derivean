#pragma once

#include "chemistry/schema/ElementMasses.hpp"

#include <array>
#include <cstddef>

namespace derivean::simulation::atmosphere {

enum Gas : std::size_t {
    molecularHydrogen,
    water,
    carbonMonoxide,
    carbonDioxide,
    molecularNitrogen,
    molecularOxygen,
    gasCount
};

inline constexpr std::array gasNames{"molecularHydrogen", "water",          "carbonMonoxide", "carbonDioxide",
                                     "molecularNitrogen", "molecularOxygen"};
static_assert(gasNames.size() == gasCount);

struct InitialAtmosphere {
    chemistry::ElementMasses elements{};
    std::array<double, gasCount> partialPressuresPascals{};
    double surfacePressurePascals = 0.0;
    double meanMolarMassKilogramsPerMole = 0.0;
    // Conditions of the inherited chemical partition. No live surface temperature.
    double equilibrationTemperatureKelvin = 0.0;
    double oxygenFugacityOffsetLog10 = 0.0;
};

} // namespace derivean::simulation::atmosphere
