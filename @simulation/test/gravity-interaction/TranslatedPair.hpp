#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"

namespace derivean::simulation::test::gravityInteraction {
inline constexpr world::MaterialVolume skew{
    {world::Vector3Double{}, {1.5, 0.25, -0.5}, {-0.25, 1, 0.125}, {0.5, -0.25, 1}}};
inline constexpr double firstKilograms = 20'000;
inline constexpr double secondKilograms = 50'000;

struct TranslatedPair {
    double selfEnergyJoules{};
    double mutualEnergyJoules{};
    world::Vector3Double forceNewtons;
    world::Vector3Double firstTorqueNewtonMeters;
    world::Vector3Double secondTorqueNewtonMeters;
};

TranslatedPair translatedPair(world::Vector3Double translationMeters, unsigned divisions);
} // namespace derivean::simulation::test::gravityInteraction
