#pragma once

#include "chemistry/schema/ElementMasses.hpp"
#include "math/schema/Vector3Double.hpp"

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
    atomicHydrogen,
    atomicOxygen,
    hydroxyl,
    atomicNitrogen,
    nitrogenMonoxide,
    gasCount
};

inline constexpr std::array gasNames{"molecularHydrogen", "water",           "carbonMonoxide",  "carbonDioxide",
                                     "molecularNitrogen", "molecularOxygen", "atomicHydrogen",  "atomicOxygen",
                                     "hydroxyl",          "atomicNitrogen",  "nitrogenMonoxide"};
static_assert(gasNames.size() == gasCount);

using GasAmounts = std::array<double, gasCount>;

struct AtmosphereColumn {
    GasAmounts gasMoles{};
    math::Vector3Double momentumKilogramMetersPerSecond{};
    // Congruent dry vapor has a mass recipe, not eleven more molecular inventories.
    chemistry::ElementMasses vaporElements{};
    double contactTemperatureKelvin{};
    double surfacePressurePascals{};
    double gasEnthalpyJoules{};
    double dissolvedCorrectionChangeJoules{};
    double energyFromRockJoules{};
    double massFromRockKilograms{};
    double energyResidualJoules{};
};

} // namespace derivean::simulation::atmosphere
