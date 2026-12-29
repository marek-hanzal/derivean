#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalHorizon.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Fixed-capacity, stack-allocated column-hoisted geological profile built once per 2D column and shared across inner
// 19^3 Dual Contouring and Band B evaluations with zero heap allocations.
struct PreparedGeologicalColumnStack {
    std::array<PreparedGeologicalHorizon, maximumPreparedGeologicalHorizons> horizons{};
    std::uint8_t horizonCount = 0U;
    core::Vector3Double strikeAxisUnit{1.0, 0.0, 0.0};
    core::Vector3Double dipAxisUnit{0.0, 0.0, 1.0};
    core::Vector3Double radialUpUnit{0.0, 1.0, 0.0};
    std::array<core::Vector3Double, 3U> constantDipAxes{{{0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}}};
    std::array<core::Vector3Double, 3U> constantStrikeAxes{{{1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}}};
    std::array<double, 3U> constantDipAxisWeights{{1.0, 0.0, 0.0}};
    std::uint8_t constantDipAxisCount = 0U;
    core::Vector3Double fabricAnisotropyAxisUnit{1.0, 0.0, 0.0};
    core::Vector3Double fabricCrossAxisUnit{0.0, 0.0, 1.0};
    double fabricAnisotropyStrength = 0.0;
    core::Vector3Double prevailingWindAxisUnit{1.0, 0.0, 0.0};
    core::Vector3Double windCrossAxisUnit{0.0, 0.0, 1.0};
    double prevailingWindSpeedMetersPerSecond = 0.0;
    double windAnisotropyStrength = 0.0;
    double planetRadiusMeters = defaultPlanetRadiusMeters;
    double baseMacroElevationMeters = 0.0;
    double effectiveStrainIntensity = 0.0;
    double signedConvergenceDirection = 1.0;
    double effectiveBrittleDamage = 0.0;
    double localSlopeGradient = 0.0;
    double soilThicknessMeters = 0.0;
    double poreMoistureFraction = 0.0;
    double liveWetnessFraction = 0.0;
    double snowThicknessMeters = 0.0;
    double glacialErosionDepthMeters = 0.0;
    double vegetationCoverFactor = 0.0;
    double surfaceTemperatureKelvin = defaultSurfaceTemperatureKelvin;
    double erosionExposureIntensity = 0.0;
    double localMacroReliefMeters = 0.0;
    double localSurfaceFluidMask = 0.0;
    double localSurfaceFluidWetness = 0.0;
    double localSurfaceDebrisCoverFraction = 0.0;
    double localCryosphereIceMask = 1.0;
    double localCryosphereCrevasseStrain = 0.0;
    double localSoilMantleRetentionFactor = 1.0;
    double localDifferentialCarvingGate = 1.0;
    std::uint64_t planetSeed = 0U;
    std::uint32_t columnIndex = 0U;

    bool operator==(const PreparedGeologicalColumnStack&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
