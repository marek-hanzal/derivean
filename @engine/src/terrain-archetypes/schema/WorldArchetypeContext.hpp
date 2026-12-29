#pragma once

#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// World layer (Layer 1): read-only snapshot of authoritative simulation column state plus live DayTime surficial
// state for a single coordinate or planetary column.
struct WorldArchetypeContext {
    core::Vector3Double unitDirection{0.0, 1.0, 0.0};
    core::Vector3Double worldPositionMeters{0.0, 6'371'000.0, 0.0};
    double planetRadiusMeters = 6'371'000.0;
    double elevationMeters = 0.0;
    double solidSeabedElevationMeters = 0.0;
    double surfaceTemperatureKelvin = 288.15;
    double surfaceLiquidFraction = 0.0;
    double waterDepthMeters = 0.0;
    double waterSurfaceReferenceElevationMeters = 0.0;
    double surfaceIceFraction = 0.0;
    double seaIceFreeboardDeltaMeters = 0.0;
    float seaIceBlendWeight = 0.0f;
    float oceanSignificantWaveHeightMeters = 0.0f;
    float oceanPeakWavePeriodSeconds = 0.0f;
    core::Vector3Double oceanDominantWaveDirectionUnit{0.0, 0.0, 0.0};
    bool hasWater = false;
    bool hasNearbyWaterSurface = false;
    double snowMassKilogramsPerSquareMeter = 0.0;
    double soilThicknessMeters = 0.0;
    double poreMoistureFraction = 0.0;
    double lithosphereThicknessMeters = 0.0;
    double crustalTotalThicknessMeters = 0.0;
    double basaltFraction = 0.0;
    double felsicFraction = 0.0;
    double carbonateFraction = 0.0;
    double biogenicCarbonateFraction = 0.0;
    double brittleDamage = 0.0;
    double strainRatePerSecond = 0.0;
    double localSlopeGradient = 0.0;
    double coarseSiliciclasticThicknessMeters = 0.0;
    double fineSiliciclasticThicknessMeters = 0.0;
    double carbonateThicknessMeters = 0.0;
    double evaporiteThicknessMeters = 0.0;
    double sedimentLithificationFraction = 0.0;
    double glacialErosionDepthMeters = 0.0;
    double vegetationCarbonKilogramsPerSquareMeter = 0.0;
    double volcanicEdificeThicknessMeters = 0.0;
    double signedConvergencePerSecond = 0.0;
    double budykoAridityIndex = 1.0;
    double runoffDischargeCubicMetersPerSecond = 0.0;
    core::Vector3Double tectonicStrikeWorldUnit{1.0, 0.0, 0.0};
    double lithosphereFabricStrength = 0.0;
    core::Vector3Double prevailingWindWorldVectorMetersPerSecond{0.0, 0.0, 0.0};
    bool hasGeologicalStackRecipeOverride = false;
    GeologicalStackRecipe geologicalStackRecipeOverride{};
    double livePrecipitationRateMetersPerSecond = 0.0;
    double liveDepositedThicknessMeters = 0.0;
    double liveThermalFluxWattsPerSquareMeter = 0.0;
    double liveFlowVelocityMetersPerSecond = 0.0;
    bool hasLiveDepositedMaterialOverride = false;
    glm::vec3 liveDepositedLinearAlbedoRgb{0.0f, 0.0f, 0.0f};
    float liveDepositedRoughness = 0.85f;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRevision = 0U;
    std::uint32_t columnIndex = 0U;

    bool operator==(const WorldArchetypeContext&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
