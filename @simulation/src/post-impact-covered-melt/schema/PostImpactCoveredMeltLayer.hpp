#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::postImpact {

struct PostImpactCoveredMeltLayer {
    std::size_t edgeIndex;
    std::array<std::uint32_t, 2> regions;
    double shallowDepthMeters;
    double deepDepthMeters;
    double crossSectionSquareMeters;
    double centerDistanceMeters;
    double referenceDensityKilogramsPerCubicMeter;
    double referencePressurePascals;
    std::array<double, 2> massesKilograms;
    std::array<double, 2> enthalpiesJoules;
    std::array<double, 2> surfaceAreasSquareMeters;
    double gravityMetersPerSecondSquared;
    double referencePressureDifferencePascals = 0.0;
};

} // namespace derivean::simulation::postImpact
