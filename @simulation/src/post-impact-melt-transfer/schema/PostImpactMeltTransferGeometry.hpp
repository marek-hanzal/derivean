#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::postImpact {

struct PostImpactMeltTransferGeometry {
    std::size_t edgeIndex;
    std::array<std::uint32_t, 2> regions;
    std::array<double, 2> regionAreasSquareMeters;
    double edgeLengthMeters;
    double centerDistanceMeters;
    double referenceDepthMeters;
    double densityKilogramsPerCubicMeter;
    double gravityMetersPerSecondSquared;
    double temperatureKelvin;
    double specificEnthalpyJoulesPerKilogram;
};

} // namespace derivean::simulation::postImpact
