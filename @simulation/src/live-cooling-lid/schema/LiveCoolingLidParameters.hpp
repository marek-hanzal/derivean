#pragma once

#include <array>
#include <cstddef>

namespace derivean::simulation::liveCoolingLid {

struct LiveCoolingLidParameters {
    double sectionLengthMeters;
    double totalWidthMeters;
    double youngModulusPascals;
    double cleavageEnergyPerFaceJoulesPerSquareMeter;
    double initialFlawDepthFraction;
    std::size_t cutSectionIndex;
    std::array<double, 2> tensileStrengthPascals{};
};

} // namespace derivean::simulation::liveCoolingLid
