#pragma once

#include <cstdint>
#include <limits>

namespace derivean::simulation::mantleConvection {

inline constexpr std::uint32_t invalidVoronoiEdgeIndex = std::numeric_limits<std::uint32_t>::max();

struct ConvectionFace {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    std::uint32_t layerIndex = 0U;
    std::uint32_t voronoiEdgeIndex = invalidVoronoiEdgeIndex;
    bool isRadialFace = false;
    double faceAreaSquareMeters = 0.0;
    double centerDistanceMeters = 0.0;
    double referenceDensityKilogramsPerCubicMeter = 0.0;
    double faceViscosityPascalSeconds = 0.0;
    double mobilityMetersSquaredPerPascalSecond = 0.0;
    double pressureConductanceKilogramsPerPascalSecond = 0.0;
    double adiabaticWorkCoefficientJoulesPerKilogramKelvin = 0.0;
    double preliminaryVelocityMetersPerSecond = 0.0;
    double projectedMassFluxKilogramsPerSecond = 0.0;
};

} // namespace derivean::simulation::mantleConvection
