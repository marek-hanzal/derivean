#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalColumnProvenanceHelpers.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::terrain::sparseSdf::detail {

// Lightweight clipmap column stack summary matching PrepareGeologicalColumnStack bit-for-bit on every field consumed by
// GpuColumnContextCell and fluid resolution while skipping unused 20-axis icosahedral dip/strike frame selection.
[[nodiscard]] inline engine::terrainArchetypes::PreparedGeologicalColumnStack prepareClipmapColumnStackSummary(
    const engine::terrainArchetypes::WorldArchetypeContext& worldContext,
    const engine::terrainArchetypes::SharedColumnHorizonProfile* horizonProfile) noexcept {
    using namespace engine::terrainArchetypes;
    PreparedGeologicalColumnStack summary{};
    summary.horizonProfile = horizonProfile;
    summary.radialUpUnit = engine::terrainArchetypes::detail::sanitizeUnitDirectionVector(worldContext.unitDirection);
    summary.strikeAxisUnit = engine::terrainArchetypes::detail::orthonormalizeTangentUnitVector(
        summary.radialUpUnit, worldContext.tectonicStrikeWorldUnit);

    const core::Vector3Double rawWind = worldContext.prevailingWindWorldVectorMetersPerSecond;
    const core::Vector3Double tangentWind =
        core::finitePosition(rawWind)
            ? core::subtractVectors(rawWind, core::scaleVector(summary.radialUpUnit,
                                                               core::computeDotProduct(rawWind, summary.radialUpUnit)))
            : core::Vector3Double{0.0, 0.0, 0.0};
    const double tangentWindSpeed = core::computeVectorLength(tangentWind);
    if (std::isfinite(tangentWindSpeed) && tangentWindSpeed > 1.0e-4) {
        summary.prevailingWindAxisUnit = core::scaleVector(tangentWind, 1.0 / tangentWindSpeed);
        summary.windAnisotropyStrength = static_cast<float>(
            engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(1.5, 14.0, std::min(tangentWindSpeed, 120.0)));
    } else {
        summary.prevailingWindAxisUnit = summary.strikeAxisUnit;
        summary.windAnisotropyStrength = 0.0f;
    }

    summary.baseMacroElevationMeters =
        engine::terrainArchetypes::detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double strainNormalized =
        std::clamp(engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(worldContext.strainRatePerSecond) /
                       geologicalStackReferenceStrainRatePerSecond,
                   0.0, geologicalStackMaximumNormalizedStrain);
    summary.effectiveStrainIntensity = static_cast<float>(strainNormalized);
    summary.signedConvergenceDirection =
        engine::terrainArchetypes::detail::sanitizeFiniteDouble(worldContext.signedConvergencePerSecond, 0.0) < -1.0e-18
            ? -1.0f
            : 1.0f;
    const double brittleDamage =
        engine::terrainArchetypes::detail::sanitizeClampedUnitDouble(worldContext.brittleDamage);
    summary.effectiveBrittleDamage = static_cast<float>(brittleDamage);
    const double explicitFabric =
        engine::terrainArchetypes::detail::sanitizeClampedUnitDouble(worldContext.lithosphereFabricStrength);
    const double strainFabric =
        engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(0.15, 1.5, strainNormalized) * 0.65;
    summary.fabricAnisotropyStrength = static_cast<float>(std::clamp(std::max(explicitFabric, strainFabric), 0.0, 1.0));

    const double localSlope =
        engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(worldContext.localSlopeGradient);
    summary.localSlopeGradient = static_cast<float>(localSlope);
    summary.soilThicknessMeters = static_cast<float>(
        engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(worldContext.soilThicknessMeters));
    const double poreMoisture =
        engine::terrainArchetypes::detail::sanitizeClampedUnitDouble(worldContext.poreMoistureFraction);
    const double rainfallWetness = engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(
        0.0, livePrecipitationFullWetnessRateMetersPerSecond,
        engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(
            worldContext.livePrecipitationRateMetersPerSecond));
    const double snowFromMass =
        engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter) /
        snowPackBulkDensityKilogramsPerCubicMeter;
    const double iceFromSurface =
        (engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(worldContext.waterDepthMeters) <
         liquidWaterMinimumDepthMeters)
            ? (engine::terrainArchetypes::detail::sanitizeClampedUnitDouble(worldContext.surfaceIceFraction) *
               terrestrialIceCapThicknessScaleMeters)
            : 0.0;
    summary.snowThicknessMeters =
        static_cast<float>(std::clamp(std::max(snowFromMass, iceFromSurface), 0.0, maximumSnowCapThicknessMeters));
    const double glacialDepth =
        engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(worldContext.glacialErosionDepthMeters);
    summary.vegetationCoverFactor = static_cast<float>(engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(
        0.05, geologicalStackVegetationFullCarbonKilogramsPerSquareMeter,
        engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(
            worldContext.vegetationCarbonKilogramsPerSquareMeter)));
    const double humicRetentionMask =
        (1.0 - engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(0.18, 0.38, localSlope)) *
        engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(0.08, 0.28,
                                                                     static_cast<double>(summary.soilThicknessMeters)) *
        engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(
            0.18, 0.45, static_cast<double>(summary.vegetationCoverFactor));
    summary.liveWetnessFraction =
        static_cast<float>(std::clamp(std::max(rainfallWetness, poreMoisture * humicRetentionMask * 0.34), 0.0, 1.0));
    const double sanitizedTemperature = engine::terrainArchetypes::detail::sanitizeFiniteDouble(
        worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    summary.surfaceTemperatureKelvin =
        static_cast<float>(sanitizedTemperature > 0.0 ? sanitizedTemperature : defaultSurfaceTemperatureKelvin);
    summary.erosionExposureIntensity = static_cast<float>(
        std::clamp(std::max({engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(0.15, 0.85, localSlope),
                             engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(
                                 1.0, 120.0,
                                 engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(
                                     worldContext.runoffDischargeCubicMetersPerSecond)),
                             engine::terrainArchetypes::detail::evaluateHermiteSmoothStep(0.5, 40.0, glacialDepth),
                             0.60 * brittleDamage}),
                   0.0, 1.0));
    summary.strataSeed =
        engine::terrainArchetypes::detail::mixSplitMix64Bits(worldContext.planetSeed ^ 0x53545241544132ULL);
    summary.strataPhasePrimary =
        (2.0 * std::numbers::pi) * engine::terrainArchetypes::detail::convertBitsToUnitDouble(summary.strataSeed);
    return summary;
}

} // namespace derivean::terrain::sparseSdf::detail
